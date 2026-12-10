"""Hierarchical conditional-binomial log-ratio model, overdispersion cap, and family bootstrap."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit

from .encoding import (
    CODON_TO_AA,
    SparseAAPairEncoder,
    SparseAATriadEncoder,
    SparseCodonO1Encoder,
    _validate_discrete_matrix,
)


def _index_groups(ids: Sequence) -> Tuple[np.ndarray, np.ndarray]:
    """Map arbitrary gene identifiers cleanly to contiguous 0..G-1 integers."""
    arr = np.asarray(ids)
    if arr.ndim != 1:
        raise ValueError(f"Expected 1D gene_id vector, got shape {arr.shape}")
    unique_ids, inv = np.unique(arr, return_inverse=True)
    return inv.astype(np.int32), unique_ids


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

    ng = len(unique_ids)
    y = k_arr / n_arr
    w = n_arr / (1.0 + float(rho_hat) * np.maximum(n_arr - 1.0, 0.0))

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
    gene_qll = np.bincount(gid, weights=ll_site, minlength=ng)
    return {
        "total_qll": float(np.sum(gene_qll)),
        "gene_qll": gene_qll,
        "gene_ids": unique_ids,
        "alpha_g": a_te,
        "n_genes": int(ng),
        "n_sites": int(len(n_arr)),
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
    """Frozen v0.6 hyperparameters for RiboTriad's hierarchical ridge decomposition."""

    ridge_o1: float = 40.0
    ridge_o2: float = 200.0
    ridge_tri2: float = 50.0
    min_o1_count: int = 5
    min_o2_count: int = 15
    min_tri2_count: int = 1
    triads: Tuple[Tuple[int, int, int], ...] = ((4, 5, 6), (3, 4, 5))
    alpha_ridge: float = 1e-6
    max_iter: int = 2500
    init_cap: float = 25.0
    init_ridge: float = 20.0
    init_max_iter: int = 500


@dataclass
class RiboTriadModel:
    """Interpretable additive conditional-binomial decomposition (O1 -> all-pairs -> double-triad)."""

    config: RiboTriadConfig = field(default_factory=RiboTriadConfig)
    rho_hat_: float = field(default=0.0, init=False)
    o1_encoder_: SparseCodonO1Encoder = field(init=False)
    pair_encoder_: SparseAAPairEncoder = field(init=False)
    triad_encoder_: SparseAATriadEncoder = field(init=False)
    beta_o1_: np.ndarray = field(init=False)
    beta_all_pairs_: np.ndarray = field(init=False)
    beta_ribotriad_: np.ndarray = field(init=False)
    lbfgs_status_: Dict[str, Dict] = field(default_factory=dict, init=False)

    def _validate_inputs(
        self, X_codons: np.ndarray, k_treat: np.ndarray, n_tot: np.ndarray, gene_id: Sequence
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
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
        return X, k, n

    def fit(
        self,
        X_codons: np.ndarray,
        k_treat: np.ndarray,
        n_tot: np.ndarray,
        gene_id: Sequence,
    ) -> "RiboTriadModel":
        """Fit O1, all-pairs, and full double-triad models sequentially with warm starts."""
        cfg = self.config
        X, k, n = self._validate_inputs(X_codons, k_treat, n_tot, gene_id)
        gid, u_genes = _index_groups(gene_id)
        ng = len(u_genes)
        Xa = CODON_TO_AA[X]

        self.o1_encoder_ = SparseCodonO1Encoder(min_count=cfg.min_o1_count)
        Z1 = self.o1_encoder_.fit_transform(X)
        p1 = Z1.shape[1]

        m_init = fit_cond_binomial_lbfgs(
            Z1, k, n, gid, ng, np.minimum(n, cfg.init_cap),
            ridge_vec=cfg.init_ridge, max_iter=cfg.init_max_iter, alpha_ridge=cfg.alpha_ridge,
        )
        w_tr, rho_hat = estimate_qb_weights(k, n, m_init["p"])
        self.rho_hat_ = rho_hat

        m_o1 = fit_cond_binomial_lbfgs(
            Z1, k, n, gid, ng, w_tr,
            ridge_vec=cfg.ridge_o1, max_iter=cfg.max_iter, alpha_ridge=cfg.alpha_ridge,
            init_alpha=m_init["alpha_g"], init_beta=m_init["beta"],
        )
        self.beta_o1_ = m_o1["beta"]

        self.pair_encoder_ = SparseAAPairEncoder(min_count=cfg.min_o2_count)
        D21 = self.pair_encoder_.fit_transform(Xa)
        p21 = D21.shape[1]
        Z_d21 = sparse.hstack([Z1, D21], format="csr")
        r_d21 = np.concatenate([np.full(p1, cfg.ridge_o1), np.full(p21, cfg.ridge_o2)])
        m_d21 = fit_cond_binomial_lbfgs(
            Z_d21, k, n, gid, ng, w_tr,
            ridge_vec=r_d21, max_iter=cfg.max_iter, alpha_ridge=cfg.alpha_ridge,
            init_alpha=m_o1["alpha_g"],
            init_beta=np.concatenate([m_o1["beta"], np.zeros(p21, dtype=np.float64)]),
        )
        self.beta_all_pairs_ = m_d21["beta"]

        self.triad_encoder_ = SparseAATriadEncoder(triads=cfg.triads, min_count=cfg.min_tri2_count)
        D_tri2 = self.triad_encoder_.fit_transform(Xa)
        p_tri2 = D_tri2.shape[1]
        Z_tri2 = sparse.hstack([Z_d21, D_tri2], format="csr")
        r_tri2 = np.concatenate([r_d21, np.full(p_tri2, cfg.ridge_tri2)])
        m_tri2 = fit_cond_binomial_lbfgs(
            Z_tri2, k, n, gid, ng, w_tr,
            ridge_vec=r_tri2, max_iter=cfg.max_iter, alpha_ridge=cfg.alpha_ridge,
            init_alpha=m_d21["alpha_g"],
            init_beta=np.concatenate([m_d21["beta"], np.zeros(p_tri2, dtype=np.float64)]),
        )
        self.beta_ribotriad_ = m_tri2["beta"]

        self.lbfgs_status_ = {
            "init": {"nit": m_init["nit"], "success": m_init["success"], "status": m_init["status"]},
            "o1": {"nit": m_o1["nit"], "success": m_o1["success"], "status": m_o1["status"]},
            "all_pairs": {"nit": m_d21["nit"], "success": m_d21["success"], "status": m_d21["status"]},
            "ribotriad": {"nit": m_tri2["nit"], "success": m_tri2["success"], "status": m_tri2["status"]},
        }
        return self

    def _check_fitted(self) -> None:
        if not self.lbfgs_status_:
            raise RuntimeError("Model has not been fitted yet; call .fit() first")

    def predict_offset(self, X_codons: np.ndarray, level: str = "ribotriad") -> np.ndarray:
        """Compute additive linear log-odds offset at the requested hierarchy level."""
        self._check_fitted()
        X = _validate_discrete_matrix(X_codons, 61, "X_codons")
        Z1 = self.o1_encoder_.transform(X)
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
    ) -> Dict:
        """Evaluate held-out quasi-log-likelihood on unseen genes; gene_qll aligns with sorted gene_ids."""
        off = self.predict_offset(X_codons, level=level)
        return eval_heldout_qll(off, k_treat, n_tot, gene_id, rho_hat=self.rho_hat_)

    def top_motifs(self, block: str = "tri2", top_k: int = 20) -> List[Dict[str, Union[str, float]]]:
        """Return the largest weights by magnitude from the full joint fit for block in {'o1', 'pairs', 'tri2'}."""
        self._check_fitted()
        if top_k < 0:
            raise ValueError(f"top_k must be >= 0, got {top_k}")
        if top_k == 0:
            return []
        p1 = len(self.o1_encoder_.labels_)
        p21 = len(self.pair_encoder_.labels_)
        if block == "o1":
            labels = self.o1_encoder_.labels_
            weights = self.beta_ribotriad_[:p1]
        elif block == "pairs":
            labels = self.pair_encoder_.labels_
            weights = self.beta_ribotriad_[p1: p1 + p21]
        elif block == "tri2":
            labels = self.triad_encoder_.labels_
            weights = self.beta_ribotriad_[p1 + p21:]
        else:
            raise ValueError(f"Unknown block {block!r}; expected 'o1', 'pairs', or 'tri2'")
        if len(weights) == 0:
            return []
        order = np.argsort(-np.abs(weights))[:top_k]
        return [{"label": labels[int(idx)], "weight": float(weights[int(idx)])} for idx in order]
