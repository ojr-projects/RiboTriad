#!/usr/bin/env python3
"""Leak-Free Published & Matched Comparator Benchmarks on Locked VAULT_FINAL (P2.3d).

Evaluates held-out VAULT_FINAL paralog-purged performance uniformly across:
  1. RiboTriad (`o1`, `all_pairs`, `ribotriad`)
  2. From-scratch Riboformer (`riboformer_xrep` on cross-replicate cohorts; `riboformer_qll` on all)
     - ZERO pretrained weights loaded; initialized randomly and trained strictly on DEV + VAL_DEV
  3. Ribo-DT-style quasi-Poisson log-linear GLM (`ribo_dt_glm`, O1 + O2 + gene depth offset)
  4. 3-seed PyTorch Sequence+Position MLP (`mlp_3seed`, matched QLL objective)
  5. Matched-objective Regularized GBDT (`gbdt`, HistGradientBoostingClassifier with family-grouped early stopping)

Cohorts evaluated:
  - GSE89704 pooled (eIF5Ad vs WT) [technical illustration]
  - GSE89704 disjoint cross-replicate (WT1HS input -> eIF5Ad2HS vs WT2HS target)
  - GSE115161 CHX+TIG pooled (3-AT vs WT, Order-1 specificity control)
  - GSE115161 CHX+TIG disjoint cross-replicate (WT_CHXTIG_1 input -> 3AT_CHXTIG_1+2 vs WT_CHXTIG_2+4)
  - GSE132007 human EIF5A-/- vs NT (guide batch factor + pre-specified sparsity fallback)
  - GSE132007 human DOHH-/- vs NT (guide batch factor + pre-specified sparsity fallback)

Writes:
  results/v10_comparators_benchmark.json
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import logit
from sklearn.ensemble import HistGradientBoostingClassifier

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
SCRIPTS_DIR = REPO_ROOT / "scripts"
for p in (SRC_DIR, SCRIPTS_DIR):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from ribotriad import (  # noqa: E402
    CODON_TO_AA,
    RiboTriadConfig,
    RiboTriadModel,
    SparseAAPairEncoder,
    SparseCodonO1Encoder,
    bootstrap_family_contrasts,
    eval_heldout_qll,
    make_position_basis,
)

SPLICEAI_PY = "/home/oliver/micromamba/envs/spliceai/bin/python3"
GPU_WORKER = SCRIPTS_DIR / "v10_gpu_comparators_worker.py"
OUT_JSON = REPO_ROOT / "results" / "v10_comparators_benchmark.json"


def make_inner_family_mask(gid: np.ndarray, fams: Sequence[str], val_frac: float = 0.2, seed: int = 202630) -> np.ndarray:
    """Create a strict paralog-family-grouped inner train/val boolean mask on training sites."""
    unique_fams = sorted(set(fams))
    rng = np.random.default_rng(seed)
    perm_fams = list(rng.permutation(unique_fams))
    n_val_fams = max(1, int(round(val_frac * len(perm_fams))))
    val_fams = set(perm_fams[:n_val_fams])
    gene_is_tr = np.array([f not in val_fams for f in fams], dtype=bool)
    mask = gene_is_tr[gid]
    if np.all(mask) or not np.any(mask):
        raise RuntimeError("Degenerate inner family split")
    return mask


def extract_40codon_windows(
    ds_sub: Dict,
    id_key: str,
    meta_info: Dict,
    pad_nt: int,
    cat_codons: np.ndarray,
    cod_offsets: np.ndarray,
    nt_offsets: np.ndarray,
    n_codons: np.ndarray,
    id_to_gi: Dict[str, int],
    track_exp: Optional[np.ndarray] = None,
    track_t2: Optional[np.ndarray] = None,
    track_c2: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray, Optional[np.ndarray], Optional[np.ndarray]]:
    """Build 40-codon windows [pos-20 .. pos+20) + gene-normalized WT replicate-1 occupancy."""
    gid = ds_sub["gid"]
    pos_arr = ds_sub["ds"].astype(np.int32)
    comp_ids = ds_sub[id_key]
    N = len(pos_arr)

    X40 = np.full((N, 40), 61, dtype=np.int32)  # 61 = OOB pad token (< vocab_size=64)
    has_prof = track_exp is not None
    exp40 = np.ones((N, 40), dtype=np.float32) if not has_prof else np.zeros((N, 40), dtype=np.float32)
    yt2 = np.zeros(N, dtype=np.float32) if track_t2 is not None else None
    yc2 = np.zeros(N, dtype=np.float32) if track_c2 is not None else None

    # Pre-compute normalized log1p per-codon track once per unique gene
    norm_exp_by_gi: Dict[int, np.ndarray] = {}
    norm_t2_by_gi: Dict[int, np.ndarray] = {}
    norm_c2_by_gi: Dict[int, np.ndarray] = {}
    if has_prof:
        seen_gis = set()
        for cid in comp_ids:
            gname = str(cid).split("__")[0]
            seen_gis.add(id_to_gi[gname])
        for gi in seen_gis:
            nc = int(n_codons[gi])
            b = int(nt_offsets[gi]) + pad_nt
            lo, hi = 15, nc - 5
            if hi <= lo:
                lo, hi = 0, nc
            e_raw = track_exp[b : b + 3 * nc].reshape(nc, 3).sum(axis=1).astype(np.float64)
            m_e = max(float(np.mean(e_raw[lo:hi])), 0.1)
            norm_exp_by_gi[gi] = np.log1p(e_raw / m_e).astype(np.float32)
            if track_t2 is not None and track_c2 is not None:
                t_raw = track_t2[b : b + 3 * nc].reshape(nc, 3).sum(axis=1).astype(np.float64)
                c_raw = track_c2[b : b + 3 * nc].reshape(nc, 3).sum(axis=1).astype(np.float64)
                m_t = max(float(np.mean(t_raw[lo:hi])), 0.1)
                m_c = max(float(np.mean(c_raw[lo:hi])), 0.1)
                norm_t2_by_gi[gi] = np.log1p(t_raw / m_t).astype(np.float32)
                norm_c2_by_gi[gi] = np.log1p(c_raw / m_c).astype(np.float32)

    # Group sites by gid for fast vectorized slice assembly
    order = np.argsort(gid, kind="mergesort")
    g_sorted = gid[order]
    splits = np.flatnonzero(np.diff(g_sorted)) + 1
    bounds = np.concatenate(([0], splits, [N]))
    rel = np.arange(-20, 20, dtype=np.int32)[None, :]  # (1, 40)

    for b_idx in range(len(bounds) - 1):
        s_lo, s_hi = int(bounds[b_idx]), int(bounds[b_idx + 1])
        rows = order[s_lo:s_hi]
        g_local = int(g_sorted[s_lo])
        gname = str(comp_ids[g_local]).split("__")[0]
        gi = id_to_gi[gname]
        nc = int(n_codons[gi])
        cods = cat_codons[int(cod_offsets[gi]) : int(cod_offsets[gi + 1])]
        p_vec = pos_arr[rows]
        idx_mat = p_vec[:, None] + rel
        valid = (idx_mat >= 0) & (idx_mat < nc)
        safe_idx = np.clip(idx_mat, 0, nc - 1)
        x_blk = cods[safe_idx].astype(np.int32)
        x_blk[~valid] = 61
        X40[rows] = x_blk
        if has_prof:
            ev = norm_exp_by_gi[gi]
            e_blk = ev[safe_idx]
            e_blk[~valid] = 0.0
            exp40[rows] = e_blk
            if yt2 is not None and yc2 is not None:
                yt2[rows] = norm_t2_by_gi[gi][p_vec]
                yc2[rows] = norm_c2_by_gi[gi][p_vec]

    return X40, exp40, yt2, yc2


def fit_ribodt_quasipoisson_glm(
    X_tr: np.ndarray,
    k_tr: np.ndarray,
    n_tr: np.ndarray,
    gid_tr: np.ndarray,
    ng_tr: int,
    X_te: np.ndarray,
    ridge_o1: float = 40.0,
    ridge_o2: float = 200.0,
    nb_theta: float = 10.0,
) -> np.ndarray:
    """Fit separate Ribo-DT log-linear NB2 GLMs on treat & ctrl counts with O1+O2+gene offset."""
    enc1 = SparseCodonO1Encoder().fit(X_tr)
    enc2 = SparseAAPairEncoder(min_count=15).fit(CODON_TO_AA[X_tr])
    M_tr = sparse.hstack([enc1.transform(X_tr), enc2.transform(CODON_TO_AA[X_tr])], format="csr")
    M_te = sparse.hstack([enc1.transform(X_te), enc2.transform(CODON_TO_AA[X_te])], format="csr")
    p1 = len(enc1.labels_)
    p_tot = M_tr.shape[1]
    pen = np.empty(p_tot, dtype=np.float64)
    pen[:p1] = ridge_o1
    pen[p1:] = ridge_o2

    c_tr = (n_tr - k_tr).astype(np.float64)
    y_t = k_tr.astype(np.float64)
    gene_cnt = np.maximum(np.bincount(gid_tr, minlength=ng_tr), 1.0)
    theta = float(nb_theta)

    def fit_one_arm(y: np.ndarray) -> Tuple[float, np.ndarray]:
        g_mean = np.bincount(gid_tr, weights=y, minlength=ng_tr) / gene_cnt
        off_i = np.log(g_mean[gid_tr] + 0.5)
        n_obs = float(len(y))
        theta0 = np.zeros(1 + p_tot, dtype=np.float64)
        theta0[0] = math.log(max(float(np.mean(y)), 0.1)) - float(np.mean(off_i))

        def obj_and_grad(th: np.ndarray) -> Tuple[float, np.ndarray]:
            b0 = float(th[0])
            b = th[1:]
            lp = np.clip(off_i + b0 + M_tr @ b, -15.0, 10.0)
            mu = np.exp(lp)
            site_nll = (y + theta) * np.log(mu + theta) - y * lp
            d_lp = theta * (mu - y) / (mu + theta)
            nll = float(np.sum(site_nll) + 0.5 * np.sum(pen * (b * b))) / n_obs
            g0 = float(np.sum(d_lp)) / n_obs
            gb = (np.asarray(M_tr.T @ d_lp).ravel() + pen * b) / n_obs
            return nll, np.concatenate(([g0], gb))

        res = minimize(obj_and_grad, theta0, method="L-BFGS-B", jac=True, options={"maxiter": 400, "ftol": 1e-9})
        return float(res.x[0]), res.x[1:].copy()

    b0_t, b_t = fit_one_arm(y_t)
    b0_c, b_c = fit_one_arm(c_tr)
    return np.asarray((b0_t + M_te @ b_t) - (b0_c + M_te @ b_c), dtype=np.float64)


def fit_gbdt_matched(
    X_tr: np.ndarray,
    ds_tr: np.ndarray,
    de_tr: np.ndarray,
    k_tr: np.ndarray,
    n_tr: np.ndarray,
    gid_tr: np.ndarray,
    inner_tr_mask: np.ndarray,
    rho_hat: float,
    X_te: np.ndarray,
    ds_te: np.ndarray,
    de_te: np.ndarray,
    seed: int = 202641,
) -> Tuple[np.ndarray, int, float]:
    """Fit matched-objective HistGradientBoostingClassifier with w_qb weights & family-grouped QLL early stopping."""
    pos_tr = make_position_basis(ds_tr, de_tr).toarray().astype(np.float32)
    pos_te = make_position_basis(ds_te, de_te).toarray().astype(np.float32)
    F_tr = np.hstack([X_tr.astype(np.float32), pos_tr])
    F_te = np.hstack([X_te.astype(np.float32), pos_te])

    # Expand binomial counts into w_qb-weighted {0, 1} rows strictly on inner_tr
    in_idx = np.flatnonzero(inner_tr_mask)
    k_in = k_tr[in_idx].astype(np.float64)
    n_in = n_tr[in_idx].astype(np.float64)
    c_in = n_in - k_in
    w_in = n_in / (1.0 + rho_hat * np.maximum(n_in - 1.0, 0.0))
    k_w = w_in * (k_in / np.maximum(n_in, 1.0))
    c_w = w_in - k_w
    pos_mask = k_in > 0
    neg_mask = c_in > 0
    X_fit = np.vstack([F_tr[in_idx[pos_mask]], F_tr[in_idx[neg_mask]]])
    y_fit = np.concatenate([np.ones(int(np.sum(pos_mask)), dtype=np.int32), np.zeros(int(np.sum(neg_mask)), dtype=np.int32)])
    w_fit = np.concatenate([k_w[pos_mask], c_w[neg_mask]])

    val_mask = ~inner_tr_mask
    F_val = F_tr[val_mask]
    k_val = k_tr[val_mask]
    n_val = n_tr[val_mask]
    gid_val = gid_tr[val_mask]

    gbdt = HistGradientBoostingClassifier(
        max_iter=15,
        warm_start=True,
        learning_rate=0.05,
        max_leaf_nodes=31,
        min_samples_leaf=50,
        l2_regularization=10.0,
        categorical_features=list(range(7)),
        early_stopping=False,
        random_state=seed,
    )
    best_qll = -float("inf")
    best_iter = 15
    best_te = np.zeros(len(F_te), dtype=np.float64)
    stale = 0
    for iters in range(15, 421, 15):
        gbdt.set_params(max_iter=iters)
        gbdt.fit(X_fit, y_fit, sample_weight=w_fit)
        pv = np.clip(gbdt.predict_proba(F_val)[:, 1], 1e-6, 1.0 - 1e-6)
        eta_val = logit(pv)
        vq = float(eval_heldout_qll(eta_val, k_val, n_val, gid_val, rho_hat=rho_hat)["total_qll"])
        if vq > best_qll + 1e-4:
            best_qll = vq
            best_iter = iters
            pt = np.clip(gbdt.predict_proba(F_te)[:, 1], 1e-6, 1.0 - 1e-6)
            best_te = logit(pt)
            stale = 0
        else:
            stale += 1
            if stale >= 3:
                break
    return best_te, best_iter, best_qll


def evaluate_all_comparators_on_dataset(
    name: str,
    ds: Dict,
    id_key: str,
    meta_info: Dict,
    pad_nt: int,
    cat_codons: np.ndarray,
    cod_offsets: np.ndarray,
    nt_offsets: np.ndarray,
    n_codons: np.ndarray,
    id_to_gi: Dict[str, int],
    is_human: bool = False,
    has_xrep: bool = False,
    track_exp: Optional[np.ndarray] = None,
    track_t2: Optional[np.ndarray] = None,
    track_c2: Optional[np.ndarray] = None,
    rt_cfg: Optional[RiboTriadConfig] = None,
    rt_cv_seed: int = 202606,
) -> Dict:
    t0 = time.time()
    print(f"[P2.3d] === Benchmarking {name} (has_xrep={has_xrep}) ===", flush=True)
    tr, te = ds["train"], ds["eval_primary"]
    pos_tr, pos_te = (tr["ds"], tr["de"]), (te["ds"], te["de"])
    fam_dict = {g: tr["fams"][g] for g in range(len(tr[id_key]))}
    inner_tr_mask = make_inner_family_mask(tr["gid"], tr["fams"], val_frac=0.2, seed=202630)

    # 1. RiboTriad hierarchy (O1, all_pairs, ribotriad)
    if is_human:
        from v10_conf_gse132007 import fit_human_with_prereg_fallback
        model, hmeta = fit_human_with_prereg_fallback(ds, n_folds=5, search_sparsity=True, n_boot=2000)
        primary_rt_level = str(hmeta["primary_human_model"])
    else:
        cfg = rt_cfg if rt_cfg is not None else RiboTriadConfig(init_max_iter=2500)
        model = RiboTriadModel(cfg).fit_cv(
            tr["X"], tr["k"], tr["n"], tr["gid"],
            family_id=fam_dict, pos_coords=pos_tr, n_folds=5, seed=rt_cv_seed,
        )
        primary_rt_level = "ribotriad"
        hmeta = {"primary_human_model": "ribotriad", "fallback_to_all_pairs_triggered": False}

    # Test arrays & weights
    k_te = te["k"]
    n_te = te["n"]
    gid_te = te["gid"]
    ng_te = len(te[id_key])
    rho_hat = float(model.rho_hat_)

    preds: Dict[str, np.ndarray] = {
        "null": np.zeros(len(te["X"]), dtype=np.float64),
        "o1": model.predict_offset(te["X"], level="o1", pos_coords=pos_te),
        "all_pairs": model.predict_offset(te["X"], level="all_pairs", pos_coords=pos_te),
        "ribotriad": model.predict_offset(te["X"], level="ribotriad", pos_coords=pos_te),
    }

    # 2. Ribo-DT quasi-Poisson GLM (O1 + O2 + gene depth offset)
    ng_tr = len(tr[id_key])
    preds["ribo_dt_glm"] = fit_ribodt_quasipoisson_glm(
        tr["X"], tr["k"], tr["n"], tr["gid"], ng_tr, te["X"],
    )

    # 3. Matched Regularized GBDT
    preds["gbdt"], gbdt_iters, gbdt_val_qll = fit_gbdt_matched(
        tr["X"], tr["ds"], tr["de"], tr["k"], tr["n"], tr["gid"],
        inner_tr_mask, rho_hat, te["X"], te["ds"], te["de"],
    )

    # 4. GPU Comparators (From-scratch Riboformer xrep/QLL + 3-seed MLP)
    X40_tr, exp_tr, yt2_tr, yc2_tr = extract_40codon_windows(
        tr, id_key, meta_info, pad_nt, cat_codons, cod_offsets, nt_offsets, n_codons, id_to_gi,
        track_exp=track_exp, track_t2=track_t2, track_c2=track_c2,
    )
    X40_te, exp_te, _, _ = extract_40codon_windows(
        te, id_key, meta_info, pad_nt, cat_codons, cod_offsets, nt_offsets, n_codons, id_to_gi,
        track_exp=track_exp, track_t2=None, track_c2=None,
    )
    y_tr = (tr["k"] / np.maximum(tr["n"], 1)).astype(np.float32)
    w_tr = (tr["n"] / (1.0 + rho_hat * np.maximum(tr["n"] - 1.0, 0.0))).astype(np.float32)

    tmp_dir = REPO_ROOT / "scratch" / "v10_cache" / "tmp_bench"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=tmp_dir, prefix=f"{name}_in_", suffix=".npz", delete=False) as f_in:
        in_npz = Path(f_in.name)
    out_npz = in_npz.with_name(in_npz.name.replace("_in_", "_out_"))

    try:
        np.savez_compressed(
            in_npz,
            X40_tr=X40_tr,
            exp_tr=exp_tr,
            X40_te=X40_te,
            exp_te=exp_te,
            has_xrep=np.array([1 if has_xrep else 0], dtype=np.int32),
            yt2_tr=yt2_tr if yt2_tr is not None else np.zeros(1, dtype=np.float32),
            yc2_tr=yc2_tr if yc2_tr is not None else np.zeros(1, dtype=np.float32),
            X7_tr=tr["X"].astype(np.int32),
            ds_tr=tr["ds"].astype(np.float32),
            de_tr=tr["de"].astype(np.float32),
            X7_te=te["X"].astype(np.int32),
            ds_te=te["ds"].astype(np.float32),
            de_te=te["de"].astype(np.float32),
            y_tr=y_tr,
            w_tr=w_tr,
            gid_tr=tr["gid"].astype(np.int32),
            inner_tr_mask=inner_tr_mask,
        )
        subprocess.run(
            [SPLICEAI_PY, "-B", str(GPU_WORKER), "--in-npz", str(in_npz), "--out-npz", str(out_npz)],
            check=True,
        )
        out_d = np.load(out_npz, allow_pickle=False)
        gpu_meta = json.loads(str(out_d["meta_json"][0]))
        preds["mlp_3seed"] = out_d["eta_mlp_3seed"].astype(np.float64)
        preds["riboformer_qll"] = out_d["eta_riboformer_qll"].astype(np.float64)
        if has_xrep:
            preds["riboformer_xrep"] = out_d["eta_riboformer_xrep"].astype(np.float64)
    finally:
        in_npz.unlink(missing_ok=True)
        out_npz.unlink(missing_ok=True)

    # Evaluate uniform QLL, quasi-deviance explained, and median within-gene Pearson r via ribotriad.eval_heldout_qll
    model_metrics = {}
    qll_by_model: Dict[str, np.ndarray] = {}
    eval_cache: Dict[str, Dict] = {}
    for mname, eta in preds.items():
        if not np.all(np.isfinite(eta)):
            raise FloatingPointError(f"Non-finite prediction in {name}::{mname}")
        sc = eval_heldout_qll(eta, k_te, n_te, gid_te, rho_hat=rho_hat)
        eval_cache[mname] = sc
        qll_by_model[mname] = sc["gene_qll"]

    qll_o1 = float(eval_cache["o1"]["total_qll"])
    for mname, sc in eval_cache.items():
        model_metrics[mname] = {
            "total_qll": round(float(sc["total_qll"]), 2),
            "dll_vs_null": round(float(sc["total_qll"] - sc["null_qll"]), 2),
            "dll_vs_o1": round(float(sc["total_qll"] - qll_o1), 2),
            "deviance_explained": round(float(sc["deviance_explained"]), 6),
            "gene_pearson_r_median": round(float(sc["gene_pearson_r_median"]), 4),
            "n_corr_genes": int(sc["n_corr_genes"]),
        }

    # Family cluster bootstrap comparing RiboTriad (and primary human model) vs every comparator
    comp_list = [k for k in preds.keys() if k not in ("null",)]
    contrasts = []
    for k in comp_list:
        if k != "ribotriad":
            contrasts.append((f"ribotriad_minus_{k}", "ribotriad", k))
        if primary_rt_level != "ribotriad" and k != primary_rt_level:
            contrasts.append((f"{primary_rt_level}_minus_{k}", primary_rt_level, k))
    boot = bootstrap_family_contrasts(
        qll_by_model, te["fams"], contrasts, n_boot=2000, seed=202631,
    )

    elapsed = round(time.time() - t0, 2)
    print(
        f"[P2.3d]   Done {name} in {elapsed}s: "
        + ", ".join(f"{m}={model_metrics[m]['dll_vs_o1']:+.2f}" for m in model_metrics if m != "null"),
        flush=True,
    )
    return {
        "benchmark_name": name,
        "has_xrep": has_xrep,
        "primary_rt_level": primary_rt_level,
        "human_meta": hmeta if is_human else None,
        "n_train_sites": int(len(tr["k"])),
        "n_test_sites": int(len(te["k"])),
        "n_test_genes": int(ng_te),
        "rho_hat": round(rho_hat, 4),
        "gbdt_best_iter": gbdt_iters,
        "gbdt_inner_val_qll": round(gbdt_val_qll, 2),
        "gpu_meta": gpu_meta,
        "model_metrics": model_metrics,
        "family_bootstrap_contrasts": boot,
        "elapsed_sec": elapsed,
    }


def main() -> None:
    t0 = time.time()
    from v10_tech_gse89704 import calibrate_per_length_offsets_on_dev, extract_dataset_for_offsets, load_cached_orfs_and_counts
    from v10_conf_gse115162 import calibrate_dev_offsets as cal_3at_dev, extract_dataset as extract_3at, load_cache as load_3at_cache
    from v10_conf_gse132007 import calibrate_human_dev_offsets, extract_paired_guide_dataset, load_human_cache

    results: Dict[str, Dict] = {}

    # ------------------------------------------------------------------
    # 1. Yeast GSE89704 (Pooled + Disjoint WT1HS -> eIF5Ad2HS vs WT2HS)
    # ------------------------------------------------------------------
    y_orf_info, y_counts = load_cached_orfs_and_counts()
    y_par = json.loads((REPO_ROOT / "splits" / "yeast_paralog_clusters.json").read_text(encoding="utf-8"))
    y_vf = json.loads((REPO_ROOT / "splits" / "vault_final_paralog_purge.json").read_text(encoding="utf-8"))
    y_fam = {oid: rec["family_id"] for oid, rec in y_par["orfs"].items()}
    for oid, rec in y_vf["vault_final_orfs"].items():
        y_fam[oid] = rec["family_id"]
    y_orf_ids = y_orf_info["orf_id"]
    y_splits = y_orf_info["split"]
    y_train_set = {str(y_orf_ids[i]) for i in range(len(y_orf_ids)) if y_splits[i] in ("DEV", "VAL_DEV")}
    y_eval_prim = {oid for oid, r in y_vf["vault_final_orfs"].items() if not r["vault_final_paralog_purged"]}
    y_eval_aa7 = {
        oid for oid, r in y_vf["vault_final_orfs"].items()
        if not r["vault_final_paralog_purged"] and not r["aa7mer_ge_020_purged"]
    }
    y_id_to_gi = {str(y_orf_ids[i]): i for i in range(len(y_orf_ids))}

    y_cal = calibrate_per_length_offsets_on_dev(y_orf_info, y_counts)
    y_off_3p = {int(L): ("3p", int(d)) for L, d in y_cal["periodic_3p_offsets"].items()}

    ds_89704_pool = extract_dataset_for_offsets(
        y_orf_info, y_counts, y_off_3p, y_train_set, y_eval_prim, y_eval_aa7, y_fam,
        ("eIF5Ad1HS", "eIF5Ad2HS"), ("WT1HS", "WT2HS"), min_tot_reads=20,
    )
    results["GSE89704_pooled"] = evaluate_all_comparators_on_dataset(
        "GSE89704_pooled", ds_89704_pool, "orf_ids", y_orf_info,
        int(y_orf_info["pad_nt"][0]), y_orf_info["cat_codons"], y_orf_info["cod_offset"],
        y_orf_info["nt_offset"], y_orf_info["n_codons"], y_id_to_gi,
        is_human=False, has_xrep=False,
        rt_cfg=RiboTriadConfig(init_max_iter=1500), rt_cv_seed=202606,
    )

    # Helper for shifted single/summed yeast tracks
    def shift_3p_track(counts_dict, labels, periodic_3p_map, l_min):
        m0 = next(iter(counts_dict.values()))[0]
        total_len = m0.shape[0]
        acc = np.zeros(total_len, dtype=np.int32)
        for lbl in labels:
            m3 = counts_dict[lbl][0]
            for L, delta in periodic_3p_map.items():
                li = int(L) - l_min
                src = m3[:, li].toarray().ravel()
                sh = int(delta) - 1
                if sh == 0:
                    acc += src
                elif sh > 0:
                    acc[: total_len - sh] += src[sh:]
                else:
                    acc[-sh:] += src[: total_len + sh]
        return acc

    y_lmin = int(y_orf_info["len_min"][0])
    y_off_int = {int(L): int(d) for L, d in y_cal["periodic_3p_offsets"].items()}
    tr_wt1 = shift_3p_track(y_counts, ("WT1HS",), y_off_int, y_lmin)
    tr_eif2 = shift_3p_track(y_counts, ("eIF5Ad2HS",), y_off_int, y_lmin)
    tr_wt2 = shift_3p_track(y_counts, ("WT2HS",), y_off_int, y_lmin)
    ds_89704_xrep = extract_dataset_for_offsets(
        y_orf_info, y_counts, y_off_3p, y_train_set, y_eval_prim, y_eval_aa7, y_fam,
        ("eIF5Ad2HS",), ("WT2HS",), min_tot_reads=10,
    )
    results["GSE89704_xrep"] = evaluate_all_comparators_on_dataset(
        "GSE89704_xrep", ds_89704_xrep, "orf_ids", y_orf_info,
        int(y_orf_info["pad_nt"][0]), y_orf_info["cat_codons"], y_orf_info["cod_offset"],
        y_orf_info["nt_offset"], y_orf_info["n_codons"], y_id_to_gi,
        is_human=False, has_xrep=True, track_exp=tr_wt1, track_t2=tr_eif2, track_c2=tr_wt2,
        rt_cfg=RiboTriadConfig(init_max_iter=1500), rt_cv_seed=202606,
    )

    # ------------------------------------------------------------------
    # 2. Yeast GSE115161 (3-AT CHX+TIG Pooled + Disjoint Cross-Replicate)
    # ------------------------------------------------------------------
    chxtig_lbls = ("WT_CHXTIG_1", "WT_CHXTIG_2", "WT_CHXTIG_4", "3AT_CHXTIG_1", "3AT_CHXTIG_2")
    at_orf_info, at_counts = load_3at_cache(chxtig_lbls)
    at_cal = cal_3at_dev(at_orf_info, at_counts, chxtig_lbls)
    at_off = at_cal["periodic_3p_offsets"]
    at_orf_ids = at_orf_info["orf_id"]
    at_splits = at_orf_info["split"]
    at_train_set = {str(at_orf_ids[i]) for i in range(len(at_orf_ids)) if str(at_splits[i]) in ("DEV", "VAL_DEV")}
    at_id_to_gi = {str(at_orf_ids[i]): i for i in range(len(at_orf_ids))}

    ds_3at_pool = extract_3at(
        at_orf_info, at_counts, at_off, at_train_set, y_eval_prim, y_eval_aa7, y_fam,
        ("3AT_CHXTIG_1", "3AT_CHXTIG_2"), ("WT_CHXTIG_1", "WT_CHXTIG_2", "WT_CHXTIG_4"), min_tot_reads=20,
    )
    results["GSE115161_chxtig_pooled"] = evaluate_all_comparators_on_dataset(
        "GSE115161_chxtig_pooled", ds_3at_pool, "orf_ids", at_orf_info,
        int(at_orf_info["pad_nt"][0]), at_orf_info["codons_concat"], at_orf_info["codon_offsets"],
        at_orf_info["offset"], at_orf_info["n_codons"], at_id_to_gi,
        is_human=False, has_xrep=False,
        rt_cfg=RiboTriadConfig(init_max_iter=2500), rt_cv_seed=202611,
    )

    at_lmin = int(at_orf_info["len_min"][0])
    tr_at_wt1 = shift_3p_track(at_counts, ("WT_CHXTIG_1",), at_off, at_lmin)
    tr_at_t = shift_3p_track(at_counts, ("3AT_CHXTIG_1", "3AT_CHXTIG_2"), at_off, at_lmin)
    tr_at_c24 = shift_3p_track(at_counts, ("WT_CHXTIG_2", "WT_CHXTIG_4"), at_off, at_lmin)
    ds_3at_xrep = extract_3at(
        at_orf_info, at_counts, at_off, at_train_set, y_eval_prim, y_eval_aa7, y_fam,
        ("3AT_CHXTIG_1", "3AT_CHXTIG_2"), ("WT_CHXTIG_2", "WT_CHXTIG_4"), min_tot_reads=15,
    )
    results["GSE115161_chxtig_xrep"] = evaluate_all_comparators_on_dataset(
        "GSE115161_chxtig_xrep", ds_3at_xrep, "orf_ids", at_orf_info,
        int(at_orf_info["pad_nt"][0]), at_orf_info["codons_concat"], at_orf_info["codon_offsets"],
        at_orf_info["offset"], at_orf_info["n_codons"], at_id_to_gi,
        is_human=False, has_xrep=True, track_exp=tr_at_wt1, track_t2=tr_at_t, track_c2=tr_at_c24,
        rt_cfg=RiboTriadConfig(init_max_iter=2500), rt_cv_seed=202611,
    )

    # ------------------------------------------------------------------
    # 3. Human GSE132007 (EIF5A KO & DOHH KO vs NT, uniform baseline)
    # ------------------------------------------------------------------
    manifest = json.loads((REPO_ROOT / "splits" / "v10_cohort_manifest.json").read_text(encoding="utf-8-sig"))
    h_names = [s["label"] for s in manifest["samples"] if s["cohort"] == "GSE132010"]
    h_info, h_counts = load_human_cache(h_names)
    h_par = json.loads((REPO_ROOT / "splits" / "v10_human_paralog_clusters.json").read_text(encoding="utf-8"))["genes"]
    h_fam = {gid: info["family_id"] for gid, info in h_par.items()}
    h_train = {gid for gid, info in h_par.items() if info["split"] in ("DEV", "VAL_DEV")}
    h_eval_prim = {gid for gid, info in h_par.items() if info["split"] == "VAULT_FINAL"}
    h_eval_aa7 = {gid for gid, info in h_par.items() if info["split"] == "VAULT_FINAL" and not info["vault_final_aa7_ge020_purged"]}
    h_ids = h_info["gene_id"]
    h_id_to_gi = {str(h_ids[i]): i for i in range(len(h_ids))}
    h_cal = calibrate_human_dev_offsets(h_info, h_counts, h_names)
    h_off = h_cal["periodic_3p_offsets"]

    for tag, pairs in (
        ("GSE132007_EIF5A_KO", [("g1", "EIF5A_g1", "NT_g1"), ("g2", "EIF5A_g2", "NT_g2")]),
        ("GSE132007_DOHH_KO", [("g1", "DOHH_g1", "NT_g1"), ("g2", "DOHH_g2", "NT_g2")]),
    ):
        ds_h = extract_paired_guide_dataset(h_info, h_counts, h_off, h_train, h_eval_prim, h_eval_aa7, h_fam, pairs)
        results[tag] = evaluate_all_comparators_on_dataset(
            tag, ds_h, "comp_ids", h_info,
            int(h_info["pad_nt"][0]), h_info["codons_concat"], h_info["codon_offsets"],
            h_info["offset"], h_info["n_codons"], h_id_to_gi,
            is_human=True, has_xrep=False,
        )

    payload = {
        "benchmark": "VAULT_FINAL_LEAK_FREE_COMPARATORS_V10",
        "note": "Zero pretrained Riboformer weights loaded; all comparators trained strictly from scratch on DEV + VAL_DEV with family-grouped early stopping.",
        "datasets": results,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[P2.3d] Complete in {payload['elapsed_sec']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
