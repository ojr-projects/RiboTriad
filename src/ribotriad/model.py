"""Hierarchical conditional-binomial log-ratio model, overdispersion cap, and family bootstrap."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit

from .encoding import (
    AA_20,
    AA_TO_IDX,
    CODONS_61,
    CODON_TO_AA,
    CODON_TO_IDX,
    SparseAAPairEncoder,
    SparseAATriadEncoder,
    SparseCodonO1Encoder,
    _validate_discrete_matrix,
)

# Map each amino acid index -> tuple of sense-codon indices for O1 amino-acid averaging
_AA_CODON_GROUPS: Tuple[Tuple[int, ...], ...] = tuple(
    tuple(c_idx for c_idx in range(len(CODONS_61)) if int(CODON_TO_AA[c_idx]) == aa_idx)
    for aa_idx in range(len(AA_20))
)


def _index_groups(ids: Sequence, name: str = "gene_id") -> Tuple[np.ndarray, np.ndarray]:
    """Map arbitrary group identifiers cleanly to contiguous 0..G-1 integers."""
    arr = np.asarray(ids)
    if arr.ndim != 1:
        raise ValueError(f"Expected 1D {name} vector, got shape {arr.shape}")
    unique_ids, inv = np.unique(arr, return_inverse=True)
    return inv.astype(np.int32), unique_ids


def make_position_basis(dist_start: np.ndarray, dist_stop: np.ndarray) -> sparse.csr_matrix:
    """Build gene-shared smooth basis over absolute codon distances from start and stop."""
    ds = np.asarray(dist_start, dtype=np.float64)
    de = np.asarray(dist_stop, dtype=np.float64)
    if ds.ndim != 1 or de.ndim != 1 or len(ds) == 0 or len(ds) != len(de):
        raise ValueError(
            f"dist_start and dist_stop must be non-empty 1D arrays of equal length, got {ds.shape} and {de.shape}"
        )
    if not (np.all(np.isfinite(ds)) and np.all(np.isfinite(de))):
        raise ValueError("dist_start and dist_stop must be finite")
    if np.any(ds < 0.0) or np.any(de < 0.0):
        raise ValueError("dist_start and dist_stop must be >= 0.0 codons")
    cols = [
        np.exp(-ds / 15.0),
        np.exp(-ds / 60.0),
        np.log1p(ds) / np.log1p(500.0),
        np.exp(-de / 15.0),
        np.exp(-de / 60.0),
    ]
    return sparse.csr_matrix(np.column_stack(cols))


def _validate_pos_coords(
    pos_coords: Tuple[np.ndarray, np.ndarray], n_sites: int
) -> Tuple[np.ndarray, np.ndarray]:
    """Validate paired absolute (dist_start, dist_stop) codon coordinate vectors."""
    if not isinstance(pos_coords, (tuple, list)) or len(pos_coords) != 2:
        raise ValueError("pos_coords must be a 2-tuple of (dist_start, dist_stop) arrays")
    ds = np.asarray(pos_coords[0], dtype=np.float64)
    de = np.asarray(pos_coords[1], dtype=np.float64)
    if ds.ndim != 1 or de.ndim != 1 or len(ds) != n_sites or len(de) != n_sites:
        raise ValueError(
            f"dist_start and dist_stop must be 1D arrays of length {n_sites}, got {ds.shape} and {de.shape}"
        )
    if not (np.all(np.isfinite(ds)) and np.all(np.isfinite(de))):
        raise ValueError("pos_coords values must be finite")
    if np.any(ds < 0.0) or np.any(de < 0.0):
        raise ValueError("pos_coords values must be >= 0.0 codons")
    return ds, de


_MISSING = object()


def _resolve_family_ids(
    family_id: Optional[Union[Sequence, Mapping[Any, Any]]],
    gene_id: Sequence,
    n_sites: int,
) -> Tuple[np.ndarray, np.ndarray]:
    """Resolve family identifiers per site and verify no gene spans multiple families."""
    if family_id is None:
        fam_arr: Sequence = gene_id
    elif isinstance(family_id, Mapping):
        fam_arr = [family_id[g] for g in gene_id]
    else:
        fam_arr = family_id
        if len(fam_arr) != n_sites:
            raise ValueError(f"family_id length {len(fam_arr)} does not match site count {n_sites}")
        gene_to_fam: Dict[Any, Any] = {}
        for g, fam in zip(gene_id, fam_arr):
            prev = gene_to_fam.get(g, _MISSING)
            if prev is not _MISSING and prev != fam:
                raise ValueError(f"Gene {g!r} spans multiple families ({prev!r} vs {fam!r})")
            gene_to_fam[g] = fam
    return _index_groups(fam_arr, name="family_id")


def estimate_qb_weights(k_treat: np.ndarray, n_tot: np.ndarray, p_hat: np.ndarray) -> Tuple[np.ndarray, float]:
    """Estimate winsorized Beta-Binomial overdispersion rho_hat and capped site weights."""
    k_arr = np.asarray(k_treat, dtype=np.float64)
    n_arr = np.asarray(n_tot, dtype=np.float64)
    p_arr = np.asarray(p_hat, dtype=np.float64)
    var_bin = np.maximum(n_arr * p_arr * (1.0 - p_arr), 1e-6)
    chi2_s = ((k_arr - n_arr * p_arr) ** 2) / var_bin
    chi2_w = np.minimum(chi2_s, np.quantile(chi2_s, 0.99))
    num = float(np.mean(chi2_w) - 1.0)
    den = max(float(np.mean(n_arr - 1.0)), 1.0)
    rho_hat = float(np.clip(num / den, 0.0, 0.5))
    w_qb = n_arr / (1.0 + rho_hat * np.maximum(n_arr - 1.0, 0.0))
    return w_qb, rho_hat


def fit_cond_binomial_lbfgs(
    Z_csr: sparse.csr_matrix,
    k_treat: np.ndarray,
    n_tot: np.ndarray,
    fe_id: np.ndarray,
    n_fe: int,
    w_site: np.ndarray,
    ridge_vec: Union[float, np.ndarray] = 40.0,
    max_iter: int = 2500,
    alpha_ridge: float = 1e-6,
    init_alpha: Optional[np.ndarray] = None,
    init_beta: Optional[np.ndarray] = None,
) -> Dict:
    """Fit weighted ridge-penalized conditional-binomial logistic model via L-BFGS-B."""
    n_obs, p_dim = Z_csr.shape
    if n_obs == 0:
        raise ValueError("Cannot fit with empty design matrix")
    k_arr = np.asarray(k_treat, dtype=np.float64)
    n_arr = np.asarray(n_tot, dtype=np.float64)
    fe_arr = np.asarray(fe_id, dtype=np.int64)
    w_arr = np.asarray(w_site, dtype=np.float64)
    for arr_name, arr in (("k_treat", k_arr), ("n_tot", n_arr), ("fe_id", fe_arr), ("w_site", w_arr)):
        if arr.ndim != 1 or len(arr) != n_obs:
            raise ValueError(f"{arr_name} must be 1D of length {n_obs}, got shape {arr.shape}")
    if np.any(fe_arr < 0) or np.any(fe_arr >= n_fe):
        raise ValueError(f"fe_id indices must lie in [0, {n_fe - 1}]")
    if np.any(n_arr <= 0) or np.any(k_arr < 0) or np.any(k_arr > n_arr):
        raise ValueError("Require 0 <= k_treat <= n_tot and n_tot > 0 at every site")
    y_rate = k_arr / n_arr
    r_vec = (
        np.full(p_dim, float(ridge_vec), dtype=np.float64)
        if np.ndim(ridge_vec) == 0
        else np.asarray(ridge_vec, dtype=np.float64)
    )
    if r_vec.ndim != 1 or len(r_vec) != p_dim:
        raise ValueError(f"ridge_vec length does not match Z_csr columns {p_dim}")

    if init_alpha is not None:
        alpha0 = np.asarray(init_alpha, dtype=np.float64).copy()
    else:
        w_g = np.bincount(fe_arr, weights=w_arr, minlength=n_fe)
        wy_g = np.bincount(fe_arr, weights=w_arr * y_rate, minlength=n_fe)
        p0 = np.clip((wy_g + 0.5) / (w_g + 1.0), 0.02, 0.98)
        alpha0 = np.log(p0 / (1.0 - p0))

    b0 = np.zeros(p_dim, dtype=np.float64)
    if init_beta is not None and p_dim > 0:
        copy_n = min(len(init_beta), p_dim)
        b0[:copy_n] = init_beta[:copy_n]

    theta0 = np.concatenate([alpha0, b0])
    Zt = Z_csr.T.tocsr()

    def loss_and_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
        a = theta[:n_fe]
        b = theta[n_fe:]
        lin = Z_csr.dot(b) if p_dim > 0 else 0.0
        eta = np.clip(a[fe_arr] + lin, -25.0, 25.0)
        p = expit(eta)
        loss = (
            float(np.sum(w_arr * (np.logaddexp(0.0, eta) - y_rate * eta)))
            + (0.5 * float(np.sum(r_vec * (b * b))) if p_dim > 0 else 0.0)
            + 0.5 * alpha_ridge * float(np.sum(a * a))
        )
        rw = w_arr * (p - y_rate)
        g_a = np.bincount(fe_arr, weights=rw, minlength=n_fe) + alpha_ridge * a
        g_b = (Zt.dot(rw) + r_vec * b) if p_dim > 0 else np.empty(0, dtype=np.float64)
        return loss, np.concatenate([g_a, g_b])

    res = minimize(
        loss_and_grad,
        theta0,
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": max_iter, "ftol": 1e-10, "gtol": 1e-5},
    )
    a_hat = res.x[:n_fe]
    b_hat = res.x[n_fe:]
    lin_hat = Z_csr.dot(b_hat) if p_dim > 0 else 0.0
    eta_hat = np.clip(a_hat[fe_arr] + lin_hat, -12.0, 12.0)
    return {
        "alpha_g": a_hat,
        "beta": b_hat,
        "p": expit(eta_hat),
        "nit": int(res.nit),
        "success": bool(res.success),
        "status": int(res.status),
    }


def _profile_gene_qll(
    off: np.ndarray, y: np.ndarray, w: np.ndarray, gid: np.ndarray, ng: int, n_newton: int
) -> Tuple[np.ndarray, np.ndarray]:
    """Profile per-gene intercepts via Newton steps and return (gene_qll, alpha_g)."""
    a_te = np.zeros(ng, dtype=np.float64)
    for _ in range(n_newton):
        p = expit(np.clip(a_te[gid] + off, -12.0, 12.0))
        v = w * np.maximum(p * (1.0 - p), 1e-5)
        r = w * (y - p)
        a_te += np.clip(
            np.bincount(gid, weights=r, minlength=ng)
            / np.maximum(np.bincount(gid, weights=v, minlength=ng) + 1e-4, 1e-12),
            -2.0,
            2.0,
        )
    p = np.clip(expit(np.clip(a_te[gid] + off, -12.0, 12.0)), 1e-7, 1.0 - 1e-7)
    ll_site = w * (y * np.log(p) + (1.0 - y) * np.log(1.0 - p))
    return np.bincount(gid, weights=ll_site, minlength=ng), a_te


def eval_heldout_qll(
    offset: np.ndarray,
    k_treat: np.ndarray,
    n_tot: np.ndarray,
    gene_id: Sequence,
    rho_hat: float,
    n_newton: int = 10,
) -> Dict:
    """Profile per-gene intercepts on held-out ORFs; gene_qll is ordered by sorted gene_ids."""
    k_arr = np.asarray(k_treat, dtype=np.float64)
    n_arr = np.asarray(n_tot, dtype=np.float64)
    off = np.asarray(offset, dtype=np.float64)
    gid, unique_ids = _index_groups(gene_id)
    n_sites = len(off)
    if n_sites == 0:
        raise ValueError("Empty held-out input")
    for arr_name, arr in (("offset", off), ("k_treat", k_arr), ("n_tot", n_arr), ("gene_id", gid)):
        if arr.ndim != 1 or len(arr) != n_sites:
            raise ValueError(f"{arr_name} must be 1D of length {n_sites}, got shape {arr.shape}")
    if np.any(n_arr <= 0) or np.any(k_arr < 0) or np.any(k_arr > n_arr):
        raise ValueError("Require 0 <= k_treat <= n_tot and n_tot > 0 at every held-out site")
    if not (np.all(np.isfinite(off)) and np.all(np.isfinite(k_arr)) and np.all(np.isfinite(n_arr))):
        raise ValueError("Non-finite held-out values encountered")
    if not np.isfinite(rho_hat) or float(rho_hat) < 0.0:
        raise ValueError(f"rho_hat must be finite and >= 0, got {rho_hat}")

    ng = len(unique_ids)
    y = k_arr / n_arr
    w = n_arr / (1.0 + float(rho_hat) * np.maximum(n_arr - 1.0, 0.0))

    gene_qll, a_te = _profile_gene_qll(off, y, w, gid, ng, n_newton)
    total_qll = float(np.sum(gene_qll))

    null_gene_qll, _ = _profile_gene_qll(np.zeros_like(off), y, w, gid, ng, n_newton)
    null_qll = float(np.sum(null_gene_qll))

    interior = (y > 0.0) & (y < 1.0)
    sat_site = np.zeros_like(y)
    sat_site[interior] = w[interior] * (
        y[interior] * np.log(y[interior]) + (1.0 - y[interior]) * np.log(1.0 - y[interior])
    )
    saturated_qll = float(np.sum(sat_site))
    denom = saturated_qll - null_qll
    deviance_explained = float((total_qll - null_qll) / denom) if denom > 1e-12 else 0.0

    # Per-gene within-transcript Pearson r between predicted offset and empirical logit(k+0.5 / n+1)
    logit_emp = np.log((k_arr + 0.5) / (n_arr - k_arr + 0.5))
    gene_rs: List[float] = []
    gene_weights: List[float] = []
    order_g = np.argsort(gid, kind="mergesort")
    gid_sorted = gid[order_g]
    off_sorted = off[order_g]
    emp_sorted = logit_emp[order_g]
    splits = np.flatnonzero(np.diff(gid_sorted)) + 1
    bounds = np.concatenate(([0], splits, [n_sites]))
    for b_idx in range(len(bounds) - 1):
        s_lo, s_hi = int(bounds[b_idx]), int(bounds[b_idx + 1])
        if s_hi - s_lo < 10:
            continue
        x_g = off_sorted[s_lo:s_hi]
        y_g = emp_sorted[s_lo:s_hi]
        xc = x_g - float(np.mean(x_g))
        yc = y_g - float(np.mean(y_g))
        norm_xy = float(np.sqrt(np.sum(xc * xc) * np.sum(yc * yc)))
        if norm_xy > 1e-12:
            gene_rs.append(float(np.sum(xc * yc) / norm_xy))
            gene_weights.append(float(s_hi - s_lo))

    gene_pearson_r_median = float(np.median(gene_rs)) if gene_rs else 0.0
    gene_pearson_r_weighted = (
        float(np.average(gene_rs, weights=gene_weights)) if gene_rs else 0.0
    )

    return {
        "total_qll": total_qll,
        "null_qll": null_qll,
        "saturated_qll": saturated_qll,
        "deviance_explained": deviance_explained,
        "gene_pearson_r_median": gene_pearson_r_median,
        "gene_pearson_r_weighted": gene_pearson_r_weighted,
        "n_corr_genes": len(gene_rs),
        "gene_qll": gene_qll,
        "gene_ids": unique_ids,
        "alpha_g": a_te,
        "n_genes": int(ng),
        "n_sites": int(n_sites),
    }


def bootstrap_family_contrasts(
    gene_qll_by_model: Dict[str, np.ndarray],
    eval_gene_fams: Union[Sequence[str], Mapping[Any, str]],
    contrasts: Sequence[Tuple[str, str, str]],
    gene_keep_mask: Optional[np.ndarray] = None,
    gene_ids: Optional[Sequence] = None,
    n_boot: int = 2000,
    seed: int = 202606,
) -> Dict[str, Dict]:
    """Compute paralog-family cluster-bootstrap 95% CIs on per-gene held-out QLL differences.

    Pass either a sequence `eval_gene_fams` aligned with sorted `score_heldout()["gene_ids"]`,
    or a mapping `{gene_id: family_id}` paired with `gene_ids=result["gene_ids"]`.
    """
    if not gene_qll_by_model:
        raise ValueError("gene_qll_by_model cannot be empty")
    if n_boot < 1:
        raise ValueError(f"n_boot must be >= 1, got {n_boot}")

    if isinstance(eval_gene_fams, Mapping):
        if gene_ids is None:
            raise ValueError("gene_ids is required when eval_gene_fams is a mapping")
        fam_seq = [eval_gene_fams[g] for g in gene_ids]
    else:
        fam_seq = list(eval_gene_fams)
        if gene_ids is not None and len(fam_seq) != len(gene_ids):
            raise ValueError(f"eval_gene_fams length {len(fam_seq)} != gene_ids length {len(gene_ids)}")

    n_g = len(fam_seq)
    if n_g == 0:
        raise ValueError("eval_gene_fams cannot be empty")

    validated_qll: Dict[str, np.ndarray] = {}
    for name, vec in gene_qll_by_model.items():
        arr = np.asarray(vec, dtype=np.float64)
        if arr.ndim != 1 or len(arr) != n_g:
            raise ValueError(f"gene_qll vector {name!r} must be 1D of length {n_g}, got shape {arr.shape}")
        validated_qll[name] = arr

    if gene_keep_mask is None:
        keep_idx = np.arange(n_g, dtype=np.int32)
    else:
        mask = np.asarray(gene_keep_mask, dtype=bool)
        if mask.ndim != 1 or len(mask) != n_g:
            raise ValueError(f"gene_keep_mask must be 1D of length {n_g}, got shape {mask.shape}")
        keep_idx = np.flatnonzero(mask)
    if len(keep_idx) == 0:
        raise ValueError("Cannot bootstrap with zero retained genes")

    sub_fams = [fam_seq[int(g)] for g in keep_idx]
    u_fams = sorted(set(sub_fams))
    f_to_i = {f: i for i, f in enumerate(u_fams)}
    gf_local = np.array([f_to_i[f] for f in sub_fams], dtype=np.int32)
    n_f = len(u_fams)

    fam_qll = {
        name: np.bincount(gf_local, weights=vec[keep_idx], minlength=n_f)
        for name, vec in validated_qll.items()
    }
    rng = np.random.default_rng(seed)
    idx_boot = rng.integers(0, n_f, size=(n_boot, n_f))

    out: Dict[str, Dict] = {}
    for label, model_a, model_b in contrasts:
        diff_f = fam_qll[model_a] - fam_qll[model_b]
        obs = float(np.sum(diff_f))
        boots = np.sum(diff_f[idx_boot], axis=1)
        ci_lo, ci_hi = np.percentile(boots, [2.5, 97.5])
        out[label] = {
            "dLL": round(obs, 2),
            "ci95": [round(float(ci_lo), 2), round(float(ci_hi), 2)],
            "ci_strictly_pos": bool(ci_lo > 0.0),
            "n_eval_genes": int(len(keep_idx)),
            "n_eval_families": int(n_f),
        }
    return out


@dataclass
class RiboTriadConfig:
    """Hyperparameters for RiboTriad's block-wise ridge decomposition (v0.6 frozen defaults)."""

    ridge_o1: float = 40.0
    ridge_o2: float = 200.0
    ridge_tri2: float = 50.0
    ridge_pos: float = 10.0
    min_o1_count: int = 5
    min_o2_count: int = 15
    min_tri2_count: int = 1
    triads: Tuple[Tuple[int, int, int], ...] = ((4, 5, 6), (3, 4, 5))
    alpha_ridge: float = 1e-6
    max_iter: int = 2500
    init_cap: float = 25.0
    init_ridge: float = 20.0
    init_max_iter: int = 2500


@dataclass
class RiboTriadModel:
    """Interpretable additive conditional-binomial decomposition (O1 -> all-pairs -> double-triad)."""

    config: RiboTriadConfig = field(default_factory=RiboTriadConfig)
    rho_hat_: float = field(default=0.0, init=False)
    has_pos_: bool = field(default=False, init=False)
    o1_encoder_: SparseCodonO1Encoder = field(init=False)
    pair_encoder_: SparseAAPairEncoder = field(init=False)
    triad_encoder_: SparseAATriadEncoder = field(init=False)
    p_o1_: int = field(default=0, init=False)
    p_pos_: int = field(default=0, init=False)
    p_pairs_: int = field(default=0, init=False)
    p_tri2_: int = field(default=0, init=False)
    beta_o1_: np.ndarray = field(init=False)
    beta_all_pairs_: np.ndarray = field(init=False)
    beta_ribotriad_: np.ndarray = field(init=False)
    lbfgs_status_: Dict[str, Dict] = field(default_factory=dict, init=False)
    cv_scores_: Dict[str, Any] = field(default_factory=dict, init=False)

    def _validate_inputs(
        self,
        X_codons: np.ndarray,
        k_treat: np.ndarray,
        n_tot: np.ndarray,
        gene_id: Sequence,
        pos_coords: Optional[Tuple[np.ndarray, np.ndarray]] = None,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Optional[Tuple[np.ndarray, np.ndarray]]]:
        X = _validate_discrete_matrix(X_codons, 61, "X_codons")
        k = np.asarray(k_treat, dtype=np.float64)
        n = np.asarray(n_tot, dtype=np.float64)
        n_sites = len(X)
        if n_sites == 0:
            raise ValueError("Empty input array")
        if k.ndim != 1 or len(k) != n_sites or n.ndim != 1 or len(n) != n_sites:
            raise ValueError(f"k_treat and n_tot must be 1D of length {n_sites}")
        if len(gene_id) != n_sites:
            raise ValueError(f"gene_id length {len(gene_id)} does not match site count {n_sites}")
        if not (np.all(np.isfinite(k)) and np.all(np.isfinite(n))):
            raise ValueError("k_treat and n_tot must be finite")
        if np.any(n <= 0) or np.any(k < 0) or np.any(k > n):
            raise ValueError("Require 0 <= k_treat <= n_tot and n_tot > 0 at every site")
        validated_pos = None if pos_coords is None else _validate_pos_coords(pos_coords, n_sites)
        return X, k, n, validated_pos

    def fit(
        self,
        X_codons: np.ndarray,
        k_treat: np.ndarray,
        n_tot: np.ndarray,
        gene_id: Sequence,
        pos_coords: Optional[Tuple[np.ndarray, np.ndarray]] = None,
    ) -> "RiboTriadModel":
        """Fit O1, all-pairs, and full double-triad models sequentially with warm starts."""
        cfg = self.config
        X, k, n, validated_pos = self._validate_inputs(
            X_codons, k_treat, n_tot, gene_id, pos_coords=pos_coords
        )
        gid, u_genes = _index_groups(gene_id)
        ng = len(u_genes)
        Xa = CODON_TO_AA[X]

        self.o1_encoder_ = SparseCodonO1Encoder(min_count=cfg.min_o1_count)
        Z_o1 = self.o1_encoder_.fit_transform(X)
        self.p_o1_ = int(Z_o1.shape[1])

        if validated_pos is not None:
            P_pos = make_position_basis(validated_pos[0], validated_pos[1])
            self.has_pos_ = True
            self.p_pos_ = int(P_pos.shape[1])
            Z1 = sparse.hstack([Z_o1, P_pos], format="csr")
            r1 = np.concatenate([np.full(self.p_o1_, cfg.ridge_o1), np.full(self.p_pos_, cfg.ridge_pos)])
        else:
            self.has_pos_ = False
            self.p_pos_ = 0
            Z1 = Z_o1
            r1 = np.full(self.p_o1_, cfg.ridge_o1)

        r_init = (
            np.concatenate([np.full(self.p_o1_, cfg.init_ridge), np.full(self.p_pos_, cfg.ridge_pos)])
            if self.has_pos_
            else cfg.init_ridge
        )
        m_init = fit_cond_binomial_lbfgs(
            Z1, k, n, gid, ng, np.minimum(n, cfg.init_cap),
            ridge_vec=r_init, max_iter=cfg.init_max_iter, alpha_ridge=cfg.alpha_ridge,
        )
        w_tr, rho_hat = estimate_qb_weights(k, n, m_init["p"])
        self.rho_hat_ = rho_hat

        m_o1 = fit_cond_binomial_lbfgs(
            Z1, k, n, gid, ng, w_tr,
            ridge_vec=r1, max_iter=cfg.max_iter, alpha_ridge=cfg.alpha_ridge,
            init_alpha=m_init["alpha_g"], init_beta=m_init["beta"],
        )
        self.beta_o1_ = m_o1["beta"]

        self.pair_encoder_ = SparseAAPairEncoder(min_count=cfg.min_o2_count)
        D21 = self.pair_encoder_.fit_transform(Xa)
        self.p_pairs_ = int(D21.shape[1])
        Z_d21 = sparse.hstack([Z1, D21], format="csr")
        r_d21 = np.concatenate([r1, np.full(self.p_pairs_, cfg.ridge_o2)])
        m_d21 = fit_cond_binomial_lbfgs(
            Z_d21, k, n, gid, ng, w_tr,
            ridge_vec=r_d21, max_iter=cfg.max_iter, alpha_ridge=cfg.alpha_ridge,
            init_alpha=m_o1["alpha_g"],
            init_beta=np.concatenate([m_o1["beta"], np.zeros(self.p_pairs_, dtype=np.float64)]),
        )
        self.beta_all_pairs_ = m_d21["beta"]

        self.triad_encoder_ = SparseAATriadEncoder(triads=cfg.triads, min_count=cfg.min_tri2_count)
        D_tri2 = self.triad_encoder_.fit_transform(Xa)
        self.p_tri2_ = int(D_tri2.shape[1])
        Z_tri2 = sparse.hstack([Z_d21, D_tri2], format="csr")
        r_tri2 = np.concatenate([r_d21, np.full(self.p_tri2_, cfg.ridge_tri2)])
        m_tri2 = fit_cond_binomial_lbfgs(
            Z_tri2, k, n, gid, ng, w_tr,
            ridge_vec=r_tri2, max_iter=cfg.max_iter, alpha_ridge=cfg.alpha_ridge,
            init_alpha=m_d21["alpha_g"],
            init_beta=np.concatenate([m_d21["beta"], np.zeros(self.p_tri2_, dtype=np.float64)]),
        )
        self.beta_ribotriad_ = m_tri2["beta"]

        self.lbfgs_status_ = {
            "init": {"nit": m_init["nit"], "success": m_init["success"], "status": m_init["status"]},
            "o1": {"nit": m_o1["nit"], "success": m_o1["success"], "status": m_o1["status"]},
            "all_pairs": {"nit": m_d21["nit"], "success": m_d21["success"], "status": m_d21["status"]},
            "ribotriad": {"nit": m_tri2["nit"], "success": m_tri2["success"], "status": m_tri2["status"]},
        }
        return self

    def fit_cv(
        self,
        X_codons: np.ndarray,
        k_treat: np.ndarray,
        n_tot: np.ndarray,
        gene_id: Sequence,
        family_id: Optional[Union[Sequence, Mapping[Any, Any]]] = None,
        pos_coords: Optional[Tuple[np.ndarray, np.ndarray]] = None,
        ridge_o2_grid: Sequence[float] = (50.0, 200.0, 800.0, 3200.0),
        ridge_tri2_grid: Sequence[float] = (12.5, 50.0, 200.0, 800.0),
        n_folds: int = 5,
        seed: int = 202606,
    ) -> "RiboTriadModel":
        """Select (ridge_o2, ridge_tri2) by family-grouped inner CV on training genes, then fit.

        `family_id` may be a per-site sequence of length N, a `{gene_id: family_id}` mapping, or None.
        `pos_coords`, when provided, is a `(dist_start, dist_stop)` tuple of 1D codon distance arrays.
        """
        if n_folds < 2:
            raise ValueError(f"n_folds must be >= 2, got {n_folds}")
        if len(ridge_o2_grid) == 0 or len(ridge_tri2_grid) == 0:
            raise ValueError("ridge_o2_grid and ridge_tri2_grid must be non-empty")
        for gname, grid in (("ridge_o2_grid", ridge_o2_grid), ("ridge_tri2_grid", ridge_tri2_grid)):
            arr_g = np.asarray(grid, dtype=np.float64)
            if not np.all(np.isfinite(arr_g)) or np.any(arr_g < 0.0):
                raise ValueError(f"{gname} entries must be finite and >= 0")

        X, k, n, validated_pos = self._validate_inputs(
            X_codons, k_treat, n_tot, gene_id, pos_coords=pos_coords
        )
        fidx, u_fams = _resolve_family_ids(family_id, gene_id, len(X))
        n_f = len(u_fams)
        if n_f < n_folds:
            raise ValueError(f"Need at least n_folds={n_folds} distinct families, got {n_f}")

        rng = np.random.default_rng(seed)
        perm = rng.permutation(n_f)
        fam_fold = np.empty(n_f, dtype=np.int32)
        for rank, fi in enumerate(perm):
            fam_fold[fi] = rank % n_folds
        site_fold = fam_fold[fidx]

        ds, de = (None, None) if validated_pos is None else validated_pos
        gid_all = np.asarray(gene_id)
        cv_max_iter = min(self.config.max_iter, 600)
        cfg = self.config
        o2_desc = sorted({float(r2) for r2 in ridge_o2_grid}, reverse=True)
        tri2_desc = sorted({float(r3) for r3 in ridge_tri2_grid}, reverse=True)

        # Cache per-(fold, r2) warm-start states (rho_hat, alpha_g, beta) without holding matrices in RAM
        o2_scores = {float(r2): 0.0 for r2 in ridge_o2_grid}
        fold_d21_cache: Dict[Tuple[int, float], Tuple[float, np.ndarray, np.ndarray]] = {}
        for f in range(n_folds):
            tr = site_fold != f
            te = site_fold == f
            X_tr, k_tr, n_tr, g_tr = X[tr], k[tr], n[tr], gid_all[tr]
            X_te, k_te, n_te, g_te = X[te], k[te], n[te], gid_all[te]
            gid_tr, u_tr = _index_groups(g_tr)
            ng_tr = len(u_tr)

            o1_enc = SparseCodonO1Encoder(min_count=cfg.min_o1_count)
            Z_o1_tr = o1_enc.fit_transform(X_tr)
            Z_o1_te = o1_enc.transform(X_te)
            p_o1 = int(Z_o1_tr.shape[1])
            if ds is not None and de is not None:
                P_tr = make_position_basis(ds[tr], de[tr])
                P_te = make_position_basis(ds[te], de[te])
                p_pos = int(P_tr.shape[1])
                Z1_tr = sparse.hstack([Z_o1_tr, P_tr], format="csr")
                Z1_te = sparse.hstack([Z_o1_te, P_te], format="csr")
                r1 = np.concatenate([np.full(p_o1, cfg.ridge_o1), np.full(p_pos, cfg.ridge_pos)])
                r_init = np.concatenate([np.full(p_o1, cfg.init_ridge), np.full(p_pos, cfg.ridge_pos)])
            else:
                Z1_tr, Z1_te = Z_o1_tr, Z_o1_te
                r1 = np.full(p_o1, cfg.ridge_o1)
                r_init = cfg.init_ridge

            m_init = fit_cond_binomial_lbfgs(
                Z1_tr, k_tr, n_tr, gid_tr, ng_tr, np.minimum(n_tr, cfg.init_cap),
                ridge_vec=r_init, max_iter=cfg.init_max_iter, alpha_ridge=cfg.alpha_ridge,
            )
            w_tr, rho_hat = estimate_qb_weights(k_tr, n_tr, m_init["p"])
            m_o1 = fit_cond_binomial_lbfgs(
                Z1_tr, k_tr, n_tr, gid_tr, ng_tr, w_tr,
                ridge_vec=r1, max_iter=cv_max_iter, alpha_ridge=cfg.alpha_ridge,
                init_alpha=m_init["alpha_g"], init_beta=m_init["beta"],
            )

            pair_enc = SparseAAPairEncoder(min_count=cfg.min_o2_count)
            D21_tr = pair_enc.fit_transform(CODON_TO_AA[X_tr])
            D21_te = pair_enc.transform(CODON_TO_AA[X_te])
            p_pairs = int(D21_tr.shape[1])
            Z_d21_tr = sparse.hstack([Z1_tr, D21_tr], format="csr")
            Z_d21_te = sparse.hstack([Z1_te, D21_te], format="csr")

            cur_alpha = m_o1["alpha_g"]
            cur_beta = np.concatenate([m_o1["beta"], np.zeros(p_pairs, dtype=np.float64)])
            for r2 in o2_desc:
                r_d21 = np.concatenate([r1, np.full(p_pairs, r2)])
                m_d21 = fit_cond_binomial_lbfgs(
                    Z_d21_tr, k_tr, n_tr, gid_tr, ng_tr, w_tr,
                    ridge_vec=r_d21, max_iter=cv_max_iter, alpha_ridge=cfg.alpha_ridge,
                    init_alpha=cur_alpha, init_beta=cur_beta,
                )
                cur_alpha, cur_beta = m_d21["alpha_g"], m_d21["beta"]
                fold_d21_cache[(f, r2)] = (rho_hat, cur_alpha.copy(), cur_beta.copy())
                off_te = Z_d21_te.dot(cur_beta) if Z_d21_te.shape[1] > 0 else np.zeros(len(X_te), dtype=np.float64)
                s_f = eval_heldout_qll(off_te, k_te, n_te, g_te, rho_hat=rho_hat)
                o2_scores[r2] += float(s_f["total_qll"])
        best_r2 = max(o2_scores, key=lambda key: o2_scores[key])

        tri2_scores = {float(r3): 0.0 for r3 in ridge_tri2_grid}
        for f in range(n_folds):
            tr = site_fold != f
            te = site_fold == f
            X_tr, k_tr, n_tr, g_tr = X[tr], k[tr], n[tr], gid_all[tr]
            X_te, k_te, n_te, g_te = X[te], k[te], n[te], gid_all[te]
            gid_tr, u_tr = _index_groups(g_tr)
            ng_tr = len(u_tr)

            o1_enc = SparseCodonO1Encoder(min_count=cfg.min_o1_count)
            Z_o1_tr = o1_enc.fit_transform(X_tr)
            Z_o1_te = o1_enc.transform(X_te)
            p_o1 = int(Z_o1_tr.shape[1])
            if ds is not None and de is not None:
                P_tr = make_position_basis(ds[tr], de[tr])
                P_te = make_position_basis(ds[te], de[te])
                p_pos = int(P_tr.shape[1])
                Z1_tr = sparse.hstack([Z_o1_tr, P_tr], format="csr")
                Z1_te = sparse.hstack([Z_o1_te, P_te], format="csr")
                r1 = np.concatenate([np.full(p_o1, cfg.ridge_o1), np.full(p_pos, cfg.ridge_pos)])
            else:
                Z1_tr, Z1_te = Z_o1_tr, Z_o1_te
                r1 = np.full(p_o1, cfg.ridge_o1)

            Xa_tr = CODON_TO_AA[X_tr]
            Xa_te = CODON_TO_AA[X_te]
            pair_enc = SparseAAPairEncoder(min_count=cfg.min_o2_count)
            D21_tr = pair_enc.fit_transform(Xa_tr)
            D21_te = pair_enc.transform(Xa_te)
            p_pairs = int(D21_tr.shape[1])
            tri_enc = SparseAATriadEncoder(triads=cfg.triads, min_count=cfg.min_tri2_count)
            D3_tr = tri_enc.fit_transform(Xa_tr)
            D3_te = tri_enc.transform(Xa_te)
            p_tri2 = int(D3_tr.shape[1])

            Z_tri2_tr = sparse.hstack([Z1_tr, D21_tr, D3_tr], format="csr")
            Z_tri2_te = sparse.hstack([Z1_te, D21_te, D3_te], format="csr")
            r_d21 = np.concatenate([r1, np.full(p_pairs, best_r2)])

            rho_hat, cur_alpha, beta_d21 = fold_d21_cache[(f, best_r2)]
            w_tr = n_tr / (1.0 + rho_hat * np.maximum(n_tr - 1.0, 0.0))
            cur_beta = np.concatenate([beta_d21, np.zeros(p_tri2, dtype=np.float64)])
            for r3 in tri2_desc:
                r_tri2 = np.concatenate([r_d21, np.full(p_tri2, r3)])
                m_tri2 = fit_cond_binomial_lbfgs(
                    Z_tri2_tr, k_tr, n_tr, gid_tr, ng_tr, w_tr,
                    ridge_vec=r_tri2, max_iter=cv_max_iter, alpha_ridge=cfg.alpha_ridge,
                    init_alpha=cur_alpha, init_beta=cur_beta,
                )
                cur_alpha, cur_beta = m_tri2["alpha_g"], m_tri2["beta"]
                off_te = Z_tri2_te.dot(cur_beta) if Z_tri2_te.shape[1] > 0 else np.zeros(len(X_te), dtype=np.float64)
                s_f = eval_heldout_qll(off_te, k_te, n_te, g_te, rho_hat=rho_hat)
                tri2_scores[r3] += float(s_f["total_qll"])
        best_r3 = max(tri2_scores, key=lambda key: tri2_scores[key])

        self.config = replace(self.config, ridge_o2=best_r2, ridge_tri2=best_r3)
        self.cv_scores_ = {
            "ridge_o2": best_r2,
            "ridge_tri2": best_r3,
            "o2_grid_qll": {str(k_v): round(v, 2) for k_v, v in o2_scores.items()},
            "tri2_grid_qll": {str(k_v): round(v, 2) for k_v, v in tri2_scores.items()},
            "n_folds": int(n_folds),
            "n_families": int(n_f),
        }
        return self.fit(X, k, n, gene_id, pos_coords=validated_pos)

    def _check_fitted(self) -> None:
        if not self.lbfgs_status_:
            raise RuntimeError("Model has not been fitted yet; call .fit() first")

    def predict_offset(
        self,
        X_codons: np.ndarray,
        level: str = "ribotriad",
        pos_coords: Optional[Tuple[np.ndarray, np.ndarray]] = None,
    ) -> np.ndarray:
        """Compute additive linear log-odds offset at the requested hierarchy level."""
        self._check_fitted()
        X = _validate_discrete_matrix(X_codons, 61, "X_codons")
        if self.has_pos_ and pos_coords is None:
            raise ValueError("Model was fitted with pos_coords; pass pos_coords to predict_offset/score_heldout")
        if not self.has_pos_ and pos_coords is not None:
            raise ValueError("Model was fitted without pos_coords; do not pass pos_coords here")

        Z_o1 = self.o1_encoder_.transform(X)
        if self.has_pos_:
            ds, de = _validate_pos_coords(pos_coords, len(X))
            if len(X) == 0:
                return np.zeros(0, dtype=np.float64)
            P_pos = make_position_basis(ds, de)
            Z1 = sparse.hstack([Z_o1, P_pos], format="csr")
        else:
            if len(X) == 0:
                return np.zeros(0, dtype=np.float64)
            Z1 = Z_o1

        if level == "o1":
            return Z1.dot(self.beta_o1_) if Z1.shape[1] > 0 else np.zeros(len(X), dtype=np.float64)
        Xa = CODON_TO_AA[X]
        D21 = self.pair_encoder_.transform(Xa)
        Z_d21 = sparse.hstack([Z1, D21], format="csr")
        if level == "all_pairs":
            return Z_d21.dot(self.beta_all_pairs_) if Z_d21.shape[1] > 0 else np.zeros(len(X), dtype=np.float64)
        if level == "ribotriad":
            D_tri2 = self.triad_encoder_.transform(Xa)
            Z_tri2 = sparse.hstack([Z_d21, D_tri2], format="csr")
            return Z_tri2.dot(self.beta_ribotriad_) if Z_tri2.shape[1] > 0 else np.zeros(len(X), dtype=np.float64)
        raise ValueError(f"Unknown level {level!r}; expected 'o1', 'all_pairs', or 'ribotriad'")

    def score_heldout(
        self,
        X_codons: np.ndarray,
        k_treat: np.ndarray,
        n_tot: np.ndarray,
        gene_id: Sequence,
        level: str = "ribotriad",
        pos_coords: Optional[Tuple[np.ndarray, np.ndarray]] = None,
    ) -> Dict:
        """Evaluate held-out QLL, deviance explained, and per-gene correlation on unseen genes."""
        off = self.predict_offset(X_codons, level=level, pos_coords=pos_coords)
        return eval_heldout_qll(off, k_treat, n_tot, gene_id, rho_hat=self.rho_hat_)

    def top_motifs(self, block: str = "tri2", top_k: int = 20) -> List[Dict[str, Union[str, float]]]:
        """Return the largest weights by magnitude from the full joint fit for block in {'o1', 'pairs', 'tri2'}."""
        self._check_fitted()
        if top_k < 0:
            raise ValueError(f"top_k must be >= 0, got {top_k}")
        if top_k == 0:
            return []
        o1_end = self.p_o1_
        pair_start = self.p_o1_ + self.p_pos_
        pair_end = pair_start + self.p_pairs_
        if block == "o1":
            labels = self.o1_encoder_.labels_
            weights = self.beta_ribotriad_[:o1_end]
        elif block == "pairs":
            labels = self.pair_encoder_.labels_
            weights = self.beta_ribotriad_[pair_start:pair_end]
        elif block == "tri2":
            labels = self.triad_encoder_.labels_
            weights = self.beta_ribotriad_[pair_end:]
        else:
            raise ValueError(f"Unknown block {block!r}; expected 'o1', 'pairs', or 'tri2'")
        if len(weights) == 0:
            return []
        order = np.argsort(-np.abs(weights))[:top_k]
        return [{"label": labels[int(idx)], "weight": float(weights[int(idx)])} for idx in order]

    def motif_effect_table(
        self,
        triad: str = "epa",
        sort_by: str = "total",
        top_k: int = 50,
    ) -> List[Dict[str, Union[str, float, bool]]]:
        """Decompose active tripeptides into ridge-shrunken O1 AA-mean, O2 pair sum, and O3 residual."""
        self._check_fitted()
        if top_k < 0:
            raise ValueError(f"top_k must be >= 0, got {top_k}")
        if top_k == 0:
            return []
        triad_map = {"epa": (-2, -1, 0), "proximal": (-3, -2, -1)}
        if triad not in triad_map:
            raise ValueError(f"Unknown triad {triad!r}; expected 'epa' or 'proximal'")
        p0, p1, p2 = triad_map[triad]
        if sort_by not in ("total", "o3"):
            raise ValueError(f"sort_by must be 'total' or 'o3', got {sort_by!r}")

        # 1. Map O1 codon weights to per-(pos, AA) average over synonymous sense codons
        o1_codon_w = np.zeros((7, 61), dtype=np.float64)
        beta_o1 = self.beta_ribotriad_[: self.p_o1_]
        for lbl, w in zip(self.o1_encoder_.labels_, beta_o1):
            pos_s, cod_s = lbl.split(":")
            j = int(pos_s.strip("()")) + 6
            o1_codon_w[j, CODON_TO_IDX[cod_s]] = float(w)
        o1_aa = np.zeros((7, 20), dtype=np.float64)
        for j in range(7):
            for aa_idx, cods in enumerate(_AA_CODON_GROUPS):
                o1_aa[j, aa_idx] = float(np.mean(o1_codon_w[j, list(cods)]))

        # 2. Map O2 pairwise weights
        pair_start = self.p_o1_ + self.p_pos_
        pair_end = pair_start + self.p_pairs_
        pair_w: Dict[Tuple[int, int, int, int], float] = {}
        for lbl, w in zip(self.pair_encoder_.labels_, self.beta_ribotriad_[pair_start:pair_end]):
            pos_s, aa_s = lbl.split(":")
            pi_s, pj_s = pos_s.strip("()").split(",")
            a_i, a_j = aa_s.split("-")
            pair_w[(int(pi_s), int(pj_s), AA_TO_IDX[a_i], AA_TO_IDX[a_j])] = float(w)

        # 3. Evaluate every active O3 tripeptide in the requested triad window
        prefix = f"({p0},{p1},{p2}):"
        rows: List[Dict[str, Union[str, float, bool]]] = []
        for lbl, w3 in zip(self.triad_encoder_.labels_, self.beta_ribotriad_[pair_end:]):
            if not lbl.startswith(prefix):
                continue
            motif = lbl.split(":", 1)[1]
            a1_s, a2_s, a3_s = motif.split("-")
            a1, a2, a3 = AA_TO_IDX[a1_s], AA_TO_IDX[a2_s], AA_TO_IDX[a3_s]
            o1_term = float(o1_aa[p0 + 6, a1] + o1_aa[p1 + 6, a2] + o1_aa[p2 + 6, a3])
            o2_term = (
                pair_w.get((p0, p1, a1, a2), 0.0)
                + pair_w.get((p1, p2, a2, a3), 0.0)
                + pair_w.get((p0, p2, a1, a3), 0.0)
            )
            o3_res = float(w3)
            tot_lo = o1_term + o2_term + o3_res
            rows.append({
                "label": lbl,
                "motif": motif,
                "is_shrunken": True,
                "shrunken_o1_aa_mean": round(o1_term, 4),
                "shrunken_o2_pair_sum": round(o2_term, 4),
                "shrunken_o3_residual": round(o3_res, 4),
                "shrunken_total_log_odds": round(tot_lo, 4),
                "shrunken_total_fold_change": round(float(np.exp(np.clip(tot_lo, -25.0, 25.0))), 4),
                "shrunken_o3_fold_change": round(float(np.exp(np.clip(o3_res, -25.0, 25.0))), 4),
            })

        rows.sort(
            key=lambda r: -abs(
                float(r["shrunken_total_log_odds"] if sort_by == "total" else r["shrunken_o3_residual"])
            )
        )
        return rows[:top_k]

    def refit_motifs_heldout(
        self,
        motifs: Sequence[str],
        X_codons: np.ndarray,
        k_treat: np.ndarray,
        n_tot: np.ndarray,
        gene_id: Sequence,
        family_id: Optional[Union[Sequence, Mapping[Any, Any]]] = None,
        triad: str = "epa",
        pos_coords: Optional[Tuple[np.ndarray, np.ndarray]] = None,
        motif_ridge: float = 1e-4,
        n_boot: int = 200,
        max_dropped_frac: float = 0.05,
        seed: int = 202606,
    ) -> List[Dict[str, Any]]:
        """Estimate unshrunken total motif fold-changes and family-bootstrap 95% CIs on held-out genes."""
        self._check_fitted()
        if not motifs:
            raise ValueError("motifs must be non-empty")
        triad_cols = {"epa": (4, 5, 6), "proximal": (3, 4, 5)}
        if triad not in triad_cols:
            raise ValueError(f"Unknown triad {triad!r}; expected 'epa' or 'proximal'")
        if motif_ridge < 0.0 or not np.isfinite(motif_ridge):
            raise ValueError(f"motif_ridge must be finite and >= 0, got {motif_ridge}")
        if n_boot < 1:
            raise ValueError(f"n_boot must be >= 1, got {n_boot}")
        if not np.isfinite(max_dropped_frac) or max_dropped_frac < 0.0 or max_dropped_frac > 1.0:
            raise ValueError(f"max_dropped_frac must lie in [0.0, 1.0], got {max_dropped_frac}")
        if self.has_pos_ and pos_coords is None:
            raise ValueError("Model was fitted with pos_coords; pass pos_coords to refit_motifs_heldout")
        if not self.has_pos_ and pos_coords is not None:
            raise ValueError("Model was fitted without pos_coords; do not pass pos_coords here")

        motif_list = list(motifs)
        if len(set(motif_list)) != len(motif_list):
            raise ValueError("motifs must contain unique tripeptide strings")
        parsed: List[Tuple[int, int, int]] = []
        for m in motif_list:
            parts = m.split("-")
            if len(parts) != 3 or any(p not in AA_TO_IDX for p in parts):
                raise ValueError(f"Invalid tripeptide motif {m!r}; expected 'A-B-C' over standard 20 AAs")
            parsed.append((AA_TO_IDX[parts[0]], AA_TO_IDX[parts[1]], AA_TO_IDX[parts[2]]))

        X, k, n, validated_pos = self._validate_inputs(
            X_codons, k_treat, n_tot, gene_id, pos_coords=pos_coords
        )
        gid, u_genes = _index_groups(gene_id)
        ng = len(u_genes)
        fidx, u_fams = _resolve_family_ids(family_id, gene_id, len(X))
        n_f = len(u_fams)

        c0, c1, c2 = triad_cols[triad]
        Xa = CODON_TO_AA[X]
        cols = [
            sparse.csr_matrix(
                ((Xa[:, c0] == a0) & (Xa[:, c1] == a1) & (Xa[:, c2] == a2)).astype(np.float64)[:, None]
            )
            for a0, a1, a2 in parsed
        ]
        Z_m = sparse.hstack(cols, format="csr")
        n_motifs = len(motif_list)
        r_m = np.full(n_motifs, float(motif_ridge), dtype=np.float64)

        if validated_pos is not None:
            P_pos = make_position_basis(validated_pos[0], validated_pos[1])
            Z_fit = sparse.hstack([Z_m, P_pos], format="csr")
            r_fit = np.concatenate([r_m, np.full(P_pos.shape[1], self.config.ridge_pos, dtype=np.float64)])
        else:
            Z_fit = Z_m
            r_fit = r_m

        w_te = n / (1.0 + self.rho_hat_ * np.maximum(n - 1.0, 0.0))
        mle = fit_cond_binomial_lbfgs(
            Z_fit, k, n, gid, ng, w_te,
            ridge_vec=r_fit, max_iter=self.config.max_iter, alpha_ridge=self.config.alpha_ridge,
        )
        alpha_hat = mle["alpha_g"]
        beta_hat = mle["beta"]

        # Precompute within-gene contrast genes and families per motif so bootstrap draws
        # without contrast support or failed optimizations do not freeze at init_beta
        site_counts_g = np.bincount(gid, minlength=ng)
        gene_fam = np.zeros(ng, dtype=np.int32)
        gene_fam[gid] = fidx
        Z_csc = Z_m.tocsc()
        motif_stats: List[Tuple[int, int, int, np.ndarray]] = []
        for j in range(n_motifs):
            site_idx = Z_csc.indices[Z_csc.indptr[j] : Z_csc.indptr[j + 1]]
            n_sites_m = int(len(site_idx))
            if n_sites_m == 0:
                motif_stats.append((0, 0, 0, np.empty(0, dtype=np.int32)))
                continue
            motif_counts_g = np.bincount(gid[site_idx], minlength=ng)
            n_genes_m = int(np.sum(motif_counts_g > 0))
            contrast_mask_g = (motif_counts_g > 0) & (motif_counts_g < site_counts_g)
            n_contrast_g = int(np.sum(contrast_mask_g))
            contrast_fams = np.unique(gene_fam[contrast_mask_g])
            motif_stats.append((n_sites_m, n_genes_m, n_contrast_g, contrast_fams))

        rng = np.random.default_rng(seed)
        boot_betas = np.full((n_boot, n_motifs), np.nan, dtype=np.float64)
        boot_ok = np.empty(n_boot, dtype=bool)
        for b_idx in range(n_boot):
            mult = np.bincount(rng.integers(0, n_f, size=n_f), minlength=n_f)
            active = mult[fidx] > 0
            gid_b, u_g_b = _index_groups(gid[active], name="gene_id")
            w_boot = w_te[active] * mult[fidx[active]]
            res_b = fit_cond_binomial_lbfgs(
                Z_fit[active], k[active], n[active], gid_b, len(u_g_b), w_boot,
                ridge_vec=r_fit, max_iter=max(1000, self.config.max_iter), alpha_ridge=self.config.alpha_ridge,
                init_alpha=alpha_hat[u_g_b], init_beta=beta_hat,
            )
            ok_b = bool(res_b["success"])
            boot_ok[b_idx] = ok_b
            if not ok_b:
                continue
            for j, (_, _, n_contrast_g, contrast_fams) in enumerate(motif_stats):
                if n_contrast_g > 0 and np.any(mult[contrast_fams] > 0):
                    boot_betas[b_idx, j] = res_b["beta"][j]

        succ_rate = round(float(np.mean(boot_ok)), 4)
        out: List[Dict[str, Any]] = []
        for j, m_str in enumerate(motif_list):
            n_sites_m, n_genes_m, n_contrast_g, _ = motif_stats[j]
            valid_draws = boot_betas[:, j][np.isfinite(boot_betas[:, j])]
            n_boot_valid = int(len(valid_draws))
            dropped_frac = round(1.0 - (n_boot_valid / float(n_boot)), 4)
            ci_reliable = bool(n_contrast_g > 0 and n_boot_valid >= 2 and dropped_frac <= float(max_dropped_frac))
            if n_contrast_g == 0:
                est_out: Optional[float] = None
                fc_out: Optional[float] = None
                ci_out: List[Optional[float]] = [None, None]
                fc_ci_out: List[Optional[float]] = [None, None]
            else:
                est = float(beta_hat[j])
                est_out = round(est, 4)
                fc_out = round(float(np.exp(np.clip(est, -25.0, 25.0))), 4)
                if n_boot_valid >= 2:
                    ci_lo, ci_hi = np.percentile(valid_draws, [2.5, 97.5])
                    ci_out = [round(float(ci_lo), 4), round(float(ci_hi), 4)]
                    fc_ci_out = [
                        round(float(np.exp(np.clip(ci_lo, -25.0, 25.0))), 4),
                        round(float(np.exp(np.clip(ci_hi, -25.0, 25.0))), 4),
                    ]
                else:
                    ci_out = [None, None]
                    fc_ci_out = [None, None]
            out.append({
                "motif": m_str,
                "triad": triad,
                "is_shrunken": False,
                "n_heldout_sites": n_sites_m,
                "n_heldout_genes": n_genes_m,
                "n_contrast_genes": n_contrast_g,
                "n_boot_valid": n_boot_valid,
                "boot_dropped_frac": dropped_frac,
                "boot_ci_reliable": ci_reliable,
                "unshrunken_log_odds": est_out,
                "log_odds_ci95": ci_out,
                "unshrunken_fold_change": fc_out,
                "fold_change_ci95": fc_ci_out,
                "boot_success_rate": succ_rate,
            })
        return out
