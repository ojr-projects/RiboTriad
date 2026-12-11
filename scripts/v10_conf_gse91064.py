#!/usr/bin/env python3
"""Confirmatory Analysis of GSE91064 Yeast 5PSeq Cohort (P2.3a).

Follows locked splits/V10_EXTERNAL_PREREGISTRATION.md Section 5.1:
  - Calibrates exact 5'-end-to-A-site offset d* in [14, 20] nt strictly on DEV ORFs
    (d_stop peak in [-20, -14], shifting by sh = -d* - 1 for [d*-1, d*, d*+1] codon bin).
  - Selects (ridge_o2, ridge_tri2) strictly via 5-fold paralog-family-grouped inner CV
    on DEV + VAL_DEV with shared (dist_start, dist_stop) position basis.
  - Evaluates locked VAULT_FINAL (1,264 primary & 1,234 AA7-strict sensitivity ORFs)
    across:
      * hyp2-1 vs BY4741 (pooled rep1..3 vs rep2..3 + depth-matched rep1..2 sensitivity)
      * hyp2-3 vs BY4741 (pooled rep1..3 vs rep2..3)
      * Negative controls (BY4741_rep2 vs BY4741_rep3, hyp2-3_rep1 vs hyp2-3_rep2)
      * Cross-replicate transfer (rep1+2 -> rep3)
      * 16-point 2D penalty-sweep stability audit
      * Training-locked total motif table + unshrunken held-out refits (boot_dropped <= 0.05)
      * Cross-assay correlation vs GSE89704 Ribo-seq + Pelechano/Schuller benchmarks
      * Explicit Reportable Null Clause check on Order-3 (ribotriad - all_pairs).

Writes:
  results/v10_gse91064_confirmatory.json
"""

from __future__ import annotations

import copy
import json
import os
import sys
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
from scipy import sparse
from scipy.stats import mannwhitneyu, pearsonr, spearmanr

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from ribotriad import (  # noqa: E402
    AA_20,
    CODON_TO_AA,
    RiboTriadConfig,
    RiboTriadModel,
    bootstrap_family_contrasts,
    eval_heldout_qll,
)

CACHE_DIR = REPO_ROOT / "scratch" / "v10_cache" / "gse91064"
SPLITS_DIR = REPO_ROOT / "splits"
RESULTS_DIR = REPO_ROOT / "results"
OUT_JSON = RESULTS_DIR / "v10_gse91064_confirmatory.json"

CONTRASTS = [
    ("o1_vs_null", "o1", "null"),
    ("o2_vs_o1", "all_pairs", "o1"),
    ("o3_vs_o2", "ribotriad", "all_pairs"),
    ("ribotriad_vs_o1", "ribotriad", "o1"),
]


def load_cache(samples: Sequence[str]) -> Tuple[Dict, Dict[str, np.ndarray]]:
    meta = np.load(CACHE_DIR / "orfs_meta.npz", allow_pickle=False)
    orf_ids = meta["orf_id"]
    n_orfs = len(orf_ids)
    total_len = int(np.sum(meta["seq_len"] + 2 * int(meta["pad_nt"][0])))
    expected_offs = np.concatenate(([0], np.cumsum(meta["seq_len"][:-1] + 2 * int(meta["pad_nt"][0]))))
    if not np.array_equal(meta["offset"], expected_offs):
        raise ValueError("ORF offsets in orfs_meta.npz are non-contiguous")
    counts = {}
    for lbl in samples:
        vec = sparse.load_npz(CACHE_DIR / f"{lbl}_5p.npz").toarray().ravel()
        assert len(vec) == total_len, f"Length mismatch for {lbl}"
        counts[lbl] = vec
    orf_info = {k: meta[k] for k in meta.files}
    return orf_info, counts


def calibrate_5p_offset_on_dev(orf_info: Dict, counts: Dict[str, np.ndarray], samples: Sequence[str]) -> Dict:
    """Strictly inspect DEV ORFs only to calibrate 5'-end-to-A-site distance d* in [14, 20]."""
    splits = orf_info["split"]
    offsets = orf_info["offset"]
    seq_lens = orf_info["seq_len"]
    pad = int(orf_info["pad_nt"][0])

    agg_vec = np.zeros_like(next(iter(counts.values())), dtype=np.int64)
    for lbl in samples:
        agg_vec += counts[lbl]

    stop_prof = np.zeros(31, dtype=np.int64)  # d_stop in [-25..+5]
    frame_cnt = np.zeros(3, dtype=np.int64)
    for oi in range(len(splits)):
        if str(splits[oi]) != "DEV":
            continue
        base = int(offsets[oi])
        slen = int(seq_lens[oi])
        ec = base + pad + slen - 3
        stop_prof += agg_vec[ec - 25 : ec + 6]
        body_lo = base + pad + 45
        body_len = ((slen - 21 - 45) // 3) * 3
        if body_len >= 30:
            frame_cnt += agg_vec[body_lo : body_lo + body_len].reshape(-1, 3).sum(axis=0)

    # Search d_stop in [-20, -14] -> indices 5..11 inclusive (corresponding to d* = 20..14)
    win = stop_prof[5:12]
    best_idx = int(np.argmax(win))
    peak_rel = (5 + best_idx) - 25  # in [-20, -14]
    d_star = -int(peak_rel)
    dom_frame = int(np.argmax(frame_cnt))
    return {
        "dev_total_interior_reads": int(np.sum(frame_cnt)),
        "dev_frame_counts": frame_cnt.tolist(),
        "dev_dom_frame": dom_frame,
        "dev_periodicity": round(float(frame_cnt[dom_frame] / max(int(np.sum(frame_cnt)), 1)), 4),
        "dev_stop_5p_profile_-25_to_-10": stop_prof[0:16].tolist(),
        "calibrated_peak_rel_nt": int(peak_rel),
        "calibrated_d_star_5p_to_asite_nt": int(d_star),
        "delta_shift_nt": -int(d_star),
        "expected_frame_from_d_star": (-int(d_star)) % 3,
    }


def build_5p_track(counts: Dict[str, np.ndarray], labels: Sequence[str], delta_5p: int) -> np.ndarray:
    """Shift exact 5'-end vector once by sh = delta_5p - 1 so codon p sums [delta-1, delta, delta+1]."""
    acc: Optional[np.ndarray] = None
    raw_sum = 0
    sh = int(delta_5p) - 1
    for lbl in labels:
        src = counts[lbl]
        total_len = len(src)
        raw_sum += int(src.sum())
        if acc is None:
            acc = np.zeros(total_len, dtype=np.int32)
        if sh == 0:
            acc += src
        elif sh > 0:
            acc[: total_len - sh] += src[sh:]
        else:
            acc[-sh:] += src[: total_len + sh]
    assert acc is not None
    if int(acc.sum()) > raw_sum:
        raise AssertionError(f"5PSeq read conservation violated: acc={int(acc.sum())} > raw={raw_sum}")
    return acc


def select_dev_min_tot_reads(
    orf_info: Dict, track_treat: np.ndarray, track_ctrl: np.ndarray,
    thresholds: Sequence[int] = (20, 10, 5), target_min_dev_sites: int = 25000,
) -> int:
    """Choose min_tot_reads strictly from DEV ORF site coverage without inspecting VAL_DEV/VAULT_FINAL."""
    splits = orf_info["split"]
    offsets = orf_info["offset"]
    n_cods = orf_info["n_codons"]
    pad = int(orf_info["pad_nt"][0])
    dev_tots: List[np.ndarray] = []
    for oi in range(len(splits)):
        if str(splits[oi]) != "DEV":
            continue
        nc = int(n_cods[oi])
        lo, hi = 15, nc - 5
        if hi <= lo:
            continue
        b_nt = int(offsets[oi]) + pad
        tot = (
            track_treat[b_nt : b_nt + 3 * nc].reshape(nc, 3).sum(axis=1)
            + track_ctrl[b_nt : b_nt + 3 * nc].reshape(nc, 3).sum(axis=1)
        )
        dev_tots.append(tot[lo:hi])
    all_dev = np.concatenate(dev_tots) if dev_tots else np.empty(0, dtype=np.int32)
    for thr in thresholds:
        if int(np.sum(all_dev >= thr)) >= target_min_dev_sites:
            return int(thr)
    return int(thresholds[-1])


def extract_dataset(
    orf_info: Dict,
    counts: Dict[str, np.ndarray],
    delta_5p: int,
    train_set: Set[str],
    eval_primary_set: Set[str],
    eval_aa7_set: Set[str],
    fam_map: Dict[str, str],
    treat_labels: Sequence[str],
    ctrl_labels: Sequence[str],
    min_tot_reads: Optional[int] = None,
) -> Dict:
    track_treat = build_5p_track(counts, treat_labels, delta_5p)
    track_ctrl = build_5p_track(counts, ctrl_labels, delta_5p)
    if min_tot_reads is None:
        min_tot_reads = select_dev_min_tot_reads(orf_info, track_treat, track_ctrl)

    orf_ids = orf_info["orf_id"]
    n_cods = orf_info["n_codons"]
    offsets = orf_info["offset"]
    pad = int(orf_info["pad_nt"][0])
    cat_codons = orf_info["codons_concat"]
    cod_off = orf_info["codon_offsets"]

    def extract_subset(target_ids: Set[str]) -> Dict:
        X_rows, gid_rows, fams, orf_list = [], [], [], []
        k_rows, n_rows, ds_rows, de_rows = [], [], [], []
        for oi in range(len(orf_ids)):
            oid = str(orf_ids[oi])
            if oid not in target_ids:
                continue
            nc = int(n_cods[oi])
            lo, hi = 15, nc - 5
            if hi <= lo:
                continue
            cods = cat_codons[int(cod_off[oi]) : int(cod_off[oi + 1])]
            b_nt = int(offsets[oi]) + pad
            k_orf = track_treat[b_nt : b_nt + 3 * nc].reshape(nc, 3).sum(axis=1)
            c_orf = track_ctrl[b_nt : b_nt + 3 * nc].reshape(nc, 3).sum(axis=1)
            tot_orf = k_orf + c_orf
            keep = np.zeros(nc, dtype=bool)
            keep[lo:hi] = tot_orf[lo:hi] >= min_tot_reads
            pos_idx = np.flatnonzero(keep)
            if len(pos_idx) < 5:
                continue
            wins = np.stack([cods[pos_idx - 6 + j] for j in range(7)], axis=1)
            cur_g = len(orf_list)
            orf_list.append(oid)
            fams.append(fam_map[oid])
            X_rows.append(wins)
            gid_rows.append(np.full(len(pos_idx), cur_g, dtype=np.int32))
            k_rows.append(k_orf[pos_idx].astype(np.int32))
            n_rows.append(tot_orf[pos_idx].astype(np.int32))
            ds_rows.append(pos_idx.astype(np.float64))
            de_rows.append(((nc - 1) - pos_idx).astype(np.float64))
        return {
            "X": np.vstack(X_rows).astype(np.int32),
            "gid": np.concatenate(gid_rows),
            "k": np.concatenate(k_rows),
            "n": np.concatenate(n_rows),
            "ds": np.concatenate(ds_rows),
            "de": np.concatenate(de_rows),
            "orf_ids": orf_list,
            "fams": fams,
        }

    tr = extract_subset(train_set)
    te_prim = extract_subset(eval_primary_set)
    aa7_mask = np.array([oid in eval_aa7_set for oid in te_prim["orf_ids"]], dtype=bool)
    return {
        "min_tot_reads": int(min_tot_reads),
        "train": tr,
        "eval_primary": te_prim,
        "eval_aa7_mask": aa7_mask,
    }


def evaluate_fit(
    ds: Dict,
    n_folds: int = 5,
    n_boot: int = 2000,
) -> Tuple[RiboTriadModel, Dict]:
    tr = ds["train"]
    te = ds["eval_primary"]
    aa7_mask = ds["eval_aa7_mask"]
    pos_tr = (tr["ds"], tr["de"])
    pos_te = (te["ds"], te["de"])

    model = RiboTriadModel(RiboTriadConfig(init_max_iter=2500)).fit_cv(
        tr["X"], tr["k"], tr["n"], tr["gid"],
        family_id={g: tr["fams"][g] for g in range(len(tr["orf_ids"]))},
        pos_coords=pos_tr,
        ridge_o2_grid=(50.0, 200.0, 800.0, 3200.0),
        ridge_tri2_grid=(12.5, 50.0, 200.0, 800.0),
        n_folds=n_folds,
        seed=202609,
    )

    scores: Dict[str, Dict] = {}
    qll_by_lvl: Dict[str, np.ndarray] = {}
    for lvl in ("null", "o1", "all_pairs", "ribotriad"):
        if lvl == "null":
            sc = eval_heldout_qll(
                np.zeros(len(te["X"]), dtype=np.float64), te["k"], te["n"], te["gid"], rho_hat=model.rho_hat_
            )
        else:
            sc = model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level=lvl, pos_coords=pos_te)
        qll_by_lvl[lvl] = sc["gene_qll"]
        scores[lvl] = {
            "total_qll": round(sc["total_qll"], 2),
            "deviance_explained": round(sc["deviance_explained"], 5),
            "gene_pearson_r_median": round(sc["gene_pearson_r_median"], 5),
            "gene_pearson_r_weighted": round(sc["gene_pearson_r_weighted"], 5),
            "n_corr_genes": sc["n_corr_genes"],
        }

    aa7_site_mask = aa7_mask[te["gid"]]
    sc_aa7_o3 = model.score_heldout(
        te["X"][aa7_site_mask], te["k"][aa7_site_mask], te["n"][aa7_site_mask],
        te["gid"][aa7_site_mask], level="ribotriad", pos_coords=(te["ds"][aa7_site_mask], te["de"][aa7_site_mask]),
    )
    scores["aa7_ribotriad"] = {
        "total_qll": round(sc_aa7_o3["total_qll"], 2),
        "deviance_explained": round(sc_aa7_o3["deviance_explained"], 5),
        "gene_pearson_r_median": round(sc_aa7_o3["gene_pearson_r_median"], 5),
        "gene_pearson_r_weighted": round(sc_aa7_o3["gene_pearson_r_weighted"], 5),
        "n_corr_genes": sc_aa7_o3["n_corr_genes"],
    }

    boot_prim = bootstrap_family_contrasts(qll_by_lvl, te["fams"], CONTRASTS, n_boot=n_boot, seed=202609)
    boot_aa7 = bootstrap_family_contrasts(
        qll_by_lvl, te["fams"], CONTRASTS, gene_keep_mask=aa7_mask, n_boot=n_boot, seed=202609
    )

    o3_pass = bool(boot_prim["o3_vs_o2"]["ci_strictly_pos"])
    summary = {
        "min_tot_reads": ds["min_tot_reads"],
        "n_train_genes": len(tr["orf_ids"]),
        "n_train_sites": int(len(tr["X"])),
        "n_eval_primary_genes": len(te["orf_ids"]),
        "n_eval_primary_sites": int(len(te["X"])),
        "n_eval_aa7_genes": int(np.sum(aa7_mask)),
        "rho_hat": round(model.rho_hat_, 5),
        "cv_scores": model.cv_scores_,
        "lbfgs_all_success": bool(all(v["success"] for v in model.lbfgs_status_.values())),
        "lbfgs_status": model.lbfgs_status_,
        "level_metrics": scores,
        "contrasts_primary": boot_prim,
        "contrasts_aa7": boot_aa7,
        "reportable_order3_outcome": (
            "CONFIRMED_ORDER3_GAIN" if o3_pass else "REPORTABLE_ORDER3_NULL_ON_5PSEQ"
        ),
    }
    return model, summary


def penalty_sweep_audit(model_ref: RiboTriadModel, ds: Dict) -> Dict:
    """Run 16-point (ridge_o2, ridge_tri2) sensitivity sweep on total effect vs O3 residual."""
    from ribotriad.model import _index_groups, estimate_qb_weights, fit_cond_binomial_lbfgs, make_position_basis

    tr, te = ds["train"], ds["eval_primary"]
    cfg_d = model_ref.config
    gid_tr, u_tr = _index_groups(tr["gid"])
    ng_tr = len(u_tr)

    Xa_tr = CODON_TO_AA[tr["X"]]
    Xa_te = CODON_TO_AA[te["X"]]
    Z_o1_tr = sparse.hstack([model_ref.o1_encoder_.transform(tr["X"]), make_position_basis(tr["ds"], tr["de"])], format="csr")
    Z_o1_te = sparse.hstack([model_ref.o1_encoder_.transform(te["X"]), make_position_basis(te["ds"], te["de"])], format="csr")
    Z_d21_tr = sparse.hstack([Z_o1_tr, model_ref.pair_encoder_.transform(Xa_tr)], format="csr")
    Z_d21_te = sparse.hstack([Z_o1_te, model_ref.pair_encoder_.transform(Xa_te)], format="csr")
    Z_tri2_tr = sparse.hstack([Z_d21_tr, model_ref.triad_encoder_.transform(Xa_tr)], format="csr")
    Z_tri2_te = sparse.hstack([Z_d21_te, model_ref.triad_encoder_.transform(Xa_te)], format="csr")

    r_o1 = np.concatenate([
        np.full(model_ref.p_o1_, cfg_d.ridge_o1),
        np.full(model_ref.p_pos_, cfg_d.ridge_pos),
    ])
    r_init = np.concatenate([
        np.full(model_ref.p_o1_, cfg_d.init_ridge),
        np.full(model_ref.p_pos_, cfg_d.ridge_pos),
    ])
    m_init = fit_cond_binomial_lbfgs(
        Z_o1_tr, tr["k"], tr["n"], gid_tr, ng_tr, np.minimum(tr["n"], cfg_d.init_cap),
        ridge_vec=r_init, max_iter=cfg_d.init_max_iter, alpha_ridge=cfg_d.alpha_ridge,
    )
    w_tr_d, rho_d = estimate_qb_weights(tr["k"], tr["n"], m_init["p"])
    m_o1_d = fit_cond_binomial_lbfgs(
        Z_o1_tr, tr["k"], tr["n"], gid_tr, ng_tr, w_tr_d,
        ridge_vec=r_o1, max_iter=cfg_d.max_iter, alpha_ridge=cfg_d.alpha_ridge,
        init_alpha=m_init["alpha_g"], init_beta=m_init["beta"],
    )

    sweep_rows: List[Dict] = []
    tot_vecs: List[np.ndarray] = []
    o3_vecs: List[np.ndarray] = []
    common_labels: Optional[List[str]] = None
    m_view = copy.copy(model_ref)
    cur_a3, cur_b3 = None, None
    for r2 in (3200.0, 800.0, 200.0, 50.0):
        r_d21 = np.concatenate([r_o1, np.full(model_ref.p_pairs_, r2)])
        m_d21 = fit_cond_binomial_lbfgs(
            Z_d21_tr, tr["k"], tr["n"], gid_tr, ng_tr, w_tr_d,
            ridge_vec=r_d21, max_iter=cfg_d.max_iter, alpha_ridge=cfg_d.alpha_ridge,
            init_alpha=m_o1_d["alpha_g"], init_beta=m_o1_d["beta"],
        )
        sc2 = eval_heldout_qll(Z_d21_te.dot(m_d21["beta"]), te["k"], te["n"], te["gid"], rho_hat=rho_d)
        if cur_a3 is None:
            cur_a3, cur_b3 = m_d21["alpha_g"], m_d21["beta"]
        for r3 in (800.0, 200.0, 50.0, 12.5):
            r_tri2 = np.concatenate([r_d21, np.full(model_ref.p_tri2_, r3)])
            m_tri2 = fit_cond_binomial_lbfgs(
                Z_tri2_tr, tr["k"], tr["n"], gid_tr, ng_tr, w_tr_d,
                ridge_vec=r_tri2, max_iter=cfg_d.max_iter, alpha_ridge=cfg_d.alpha_ridge,
                init_alpha=cur_a3, init_beta=cur_b3,
            )
            cur_a3, cur_b3 = m_tri2["alpha_g"], m_tri2["beta"]
            sc3 = eval_heldout_qll(Z_tri2_te.dot(cur_b3), te["k"], te["n"], te["gid"], rho_hat=rho_d)
            m_view.beta_ribotriad_ = cur_b3
            tbl = m_view.motif_effect_table(triad="epa", sort_by="total", top_k=10000)
            by_lbl = {r["motif"]: r for r in tbl}
            if common_labels is None:
                common_labels = sorted(by_lbl.keys())
            tot_vecs.append(np.array([float(by_lbl[m]["shrunken_total_log_odds"]) for m in common_labels]))
            o3_vecs.append(np.array([float(by_lbl[m]["shrunken_o3_residual"]) for m in common_labels]))
            sweep_rows.append({
                "ridge_o2": r2,
                "ridge_tri2": r3,
                "o3_vs_o2_dLL": round(sc3["total_qll"] - sc2["total_qll"], 2),
                "deviance_explained_o3": round(sc3["deviance_explained"], 5),
                "l2_norm_o3_block": round(float(np.linalg.norm(cur_b3[model_ref.p_o1_ + model_ref.p_pos_ + model_ref.p_pairs_ :])), 3),
                "lbfgs_success": bool(m_tri2["success"]),
            })

    sweep_rows.sort(key=lambda r: (r["ridge_o2"], r["ridge_tri2"]))
    tot_rhos = [float(spearmanr(tot_vecs[i], tot_vecs[j]).statistic) for i, j in combinations(range(len(tot_vecs)), 2)]
    o3_rhos = [float(spearmanr(o3_vecs[i], o3_vecs[j]).statistic) for i, j in combinations(range(len(o3_vecs)), 2)]
    return {
        "grid_results": sweep_rows,
        "n_shared_epa_motifs": len(common_labels or ()),
        "total_log_odds_pairwise_spearman": {
            "min": round(min(tot_rhos), 4),
            "median": round(float(np.median(tot_rhos)), 4),
            "max": round(max(tot_rhos), 4),
        },
        "o3_residual_pairwise_spearman": {
            "min": round(min(o3_rhos), 4),
            "median": round(float(np.median(o3_rhos)), 4),
            "max": round(max(o3_rhos), 4),
        },
    }


def extract_motif_tables_and_lit(model: RiboTriadModel, ds: Dict, bench_data: Dict, seed: int) -> Dict:
    """Compute training-locked unshrunken held-out refits, full motif vector, and literature AUROCs."""
    te = ds["eval_primary"]
    train_epa = model.motif_effect_table(triad="epa", sort_by="total", top_k=10000)
    train_prox = model.motif_effect_table(triad="proximal", sort_by="total", top_k=10000)
    epa_map = {r["motif"]: r for r in train_epa}
    prox_map = {r["motif"]: r for r in train_prox}

    curated = [
        "P-P-P", "P-D-I", "D-D-I", "F-F-F", "D-P-P", "P-P-D", "P-P-G", "G-P-P",
        "A-P-P", "E-P-P", "L-P-P", "P-P-Q", "P-P-R", "P-P-W", "P-P-N", "D-D-P",
        "R-Y-K", "P-I-Y", "S-K-E", "S-N-E", "S-P-E", "S-R-E",
    ]
    ordered, seen = [], set()
    for r in train_epa[:25]:
        if r["motif"] not in seen:
            ordered.append(r["motif"]); seen.add(r["motif"])
    for m in curated:
        if m not in seen:
            ordered.append(m); seen.add(m)

    te_fams = {g: te["fams"][g] for g in range(len(te["orf_ids"]))}
    refit_rows = model.refit_motifs_heldout(
        ordered, te["X"], te["k"], te["n"], te["gid"],
        family_id=te_fams, triad="epa", pos_coords=(te["ds"], te["de"]),
        n_boot=200, max_dropped_frac=0.05, seed=seed,
    )
    prim_tbl, excl_tbl = [], []
    for row in refit_rows:
        sh = epa_map.get(row["motif"], {})
        merged = {
            **row,
            "train_shrunken_total_log_odds": sh.get("shrunken_total_log_odds"),
            "train_shrunken_o2_pair_sum": sh.get("shrunken_o2_pair_sum"),
            "train_shrunken_o3_residual": sh.get("shrunken_o3_residual"),
        }
        if row["boot_ci_reliable"] and row["n_contrast_genes"] >= 10:
            prim_tbl.append(merged)
        else:
            excl_tbl.append(merged)

    # Max across (-2,-1,0) and (-3,-2,-1) windows + held-out site counts per EPA motif
    epa_te_codes = te["X"][:, 4:7]
    te_aa = CODON_TO_AA[epa_te_codes]
    epa_te_counts: Dict[str, int] = {}
    unique_tri, tri_cnts = np.unique(
        te_aa[:, 0] * 400 + te_aa[:, 1] * 20 + te_aa[:, 2], return_counts=True
    )
    for code, cnt in zip(unique_tri.tolist(), tri_cnts.tolist()):
        a0 = AA_20[code // 400]
        a1 = AA_20[(code % 400) // 20]
        a2 = AA_20[code % 20]
        epa_te_counts[f"{a0}-{a1}-{a2}"] = int(cnt)

    max_tot: Dict[str, float] = {}
    for md in (epa_map, prox_map):
        for m, r in md.items():
            v = float(r["shrunken_total_log_odds"])
            if m not in max_tot or v > max_tot[m]:
                max_tot[m] = v

    def auroc_set(pos_list: List[str], neg_list: Optional[List[str]] = None) -> Dict:
        pv = [max_tot[m] for m in pos_list if m in max_tot]
        if neg_list is None:
            pset = set(pos_list)
            nv = [v for m, v in max_tot.items() if m not in pset]
        else:
            nv = [max_tot[m] for m in neg_list if m in max_tot]
        if not pv or not nv:
            return {"n_pos": len(pv), "n_neg": len(nv), "auroc": None, "mwu_p": None}
        u, p = mannwhitneyu(pv, nv, alternative="greater")
        return {
            "n_pos": len(pv),
            "n_neg": len(nv),
            "pos_mean": round(float(np.mean(pv)), 4),
            "neg_mean": round(float(np.mean(nv)), 4),
            "auroc": round(float(u / (len(pv) * len(nv))), 4),
            "mwu_p": float(f"{p:.4e}"),
        }

    return {
        "epa_primary_table": prim_tbl,
        "epa_excluded_sparse": excl_tbl,
        "pelechano_named_vs_bg": auroc_set(bench_data["pelechano_2017_5pseq_named"]["stalling_positive"]),
        "pelechano_named_vs_sxe_ctrl": auroc_set(
            bench_data["pelechano_2017_5pseq_named"]["stalling_positive"],
            bench_data["pelechano_2017_5pseq_named"]["wt_higher_control"],
        ),
        "schuller_in_vitro_vs_bg": auroc_set(bench_data["schuller_2017_in_vitro_tripeptides"]["stalling_positive"]),
        "epa_shrunken_total_scores": {m: round(float(r["shrunken_total_log_odds"]), 5) for m, r in epa_map.items()},
        "epa_heldout_counts": epa_te_counts,
    }


def perm_spearman_test(x: np.ndarray, y: np.ndarray, n_perm: int = 10000, seed: int = 202609) -> Dict:
    """Two-metric correlation + 10,000 permutation p-value between two aligned motif vectors."""
    rng = np.random.default_rng(seed)
    rho = float(spearmanr(x, y).statistic)
    r_p = float(pearsonr(x, y).statistic)
    rx = np.argsort(np.argsort(x)).astype(np.float64)
    ry = np.argsort(np.argsort(y)).astype(np.float64)
    rx -= rx.mean()
    ry -= ry.mean()
    denom = np.sqrt(np.sum(rx * rx) * np.sum(ry * ry))
    obs_r = float(np.sum(rx * ry) / denom)
    ge = 0
    for _ in range(n_perm):
        perm = rng.permutation(ry)
        if float(np.sum(rx * perm) / denom) >= obs_r:
            ge += 1
    p_perm = (ge + 1.0) / (n_perm + 1.0)
    return {
        "n_shared": int(len(x)),
        "spearman_rho": round(rho, 4),
        "pearson_r": round(r_p, 4),
        "one_sided_perm_p_10k": float(f"{p_perm:.4e}"),
    }


def cross_replicate_eval(
    orf_info: Dict, counts: Dict[str, np.ndarray], delta_5p: int,
    train_set: Set[str], eval_prim_set: Set[str], fam_map: Dict[str, str],
    tr_treat: Sequence[str], tr_ctrl: Sequence[str],
    ev_treat: Sequence[str], ev_ctrl: Sequence[str],
) -> Dict:
    """Fit on replicate A (DEV+VAL_DEV) and score replicate B (VAULT_FINAL)."""
    ds_tr = extract_dataset(orf_info, counts, delta_5p, train_set, eval_prim_set, eval_prim_set, fam_map, tr_treat, tr_ctrl, min_tot_reads=5)
    ds_ev = extract_dataset(orf_info, counts, delta_5p, train_set, eval_prim_set, eval_prim_set, fam_map, ev_treat, ev_ctrl, min_tot_reads=5)
    tr = ds_tr["train"]
    te = ds_ev["eval_primary"]
    model = RiboTriadModel(RiboTriadConfig(init_max_iter=2500)).fit_cv(
        tr["X"], tr["k"], tr["n"], tr["gid"],
        family_id={g: tr["fams"][g] for g in range(len(tr["orf_ids"]))},
        pos_coords=(tr["ds"], tr["de"]),
        n_folds=3, seed=202609,
    )
    pos_te = (te["ds"], te["de"])
    qlls = {
        "null": eval_heldout_qll(
            np.zeros(len(te["X"]), dtype=np.float64), te["k"], te["n"], te["gid"], rho_hat=model.rho_hat_
        )["gene_qll"]
    }
    for lvl in ("o1", "all_pairs", "ribotriad"):
        qlls[lvl] = model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level=lvl, pos_coords=pos_te)["gene_qll"]
    sc_o3 = model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="ribotriad", pos_coords=pos_te)
    boot = bootstrap_family_contrasts(qlls, te["fams"], CONTRASTS, n_boot=2000, seed=202609)
    return {
        "n_train_sites": int(len(tr["X"])),
        "n_eval_sites": int(len(te["X"])),
        "deviance_explained_ribotriad": round(sc_o3["deviance_explained"], 5),
        "gene_pearson_r_median": round(sc_o3["gene_pearson_r_median"], 5),
        "contrasts": boot,
    }


def main() -> None:
    t0 = time.time()
    manifest = json.loads((REPO_ROOT / "splits" / "v10_cohort_manifest.json").read_text(encoding="utf-8-sig"))
    sample_names = [s["label"] for s in manifest["samples"] if s["cohort"] == "GSE91064"]
    orf_info, counts = load_cache(sample_names)

    paralog_data = json.loads((SPLITS_DIR / "yeast_paralog_clusters.json").read_text(encoding="utf-8"))
    fam_map = {oid: info["family_id"] for oid, info in paralog_data["orfs"].items()}
    vf_purge = json.loads((SPLITS_DIR / "vault_final_paralog_purge.json").read_text(encoding="utf-8"))
    for oid, info in vf_purge["vault_final_orfs"].items():
        fam_map[oid] = info["family_id"]
    bench_data = json.loads((SPLITS_DIR / "v10_external_motif_benchmarks.json").read_text(encoding="utf-8"))["benchmarks"]

    train_set = {str(orf_info["orf_id"][i]) for i in range(len(orf_info["orf_id"])) if str(orf_info["split"][i]) in ("DEV", "VAL_DEV")}
    eval_primary_set = {oid for oid, info in vf_purge["vault_final_orfs"].items() if not info["vault_final_paralog_purged"]}
    eval_aa7_set = {oid for oid, info in vf_purge["vault_final_orfs"].items() if not info["vault_final_paralog_purged"] and not info["aa7mer_ge_020_purged"]}

    # 1. Strict DEV-only 5'-end offset calibration
    cal = calibrate_5p_offset_on_dev(orf_info, counts, sample_names)
    delta_5p = int(cal["delta_shift_nt"])
    print(
        f"[P2.3a] DEV-calibrated 5PSeq offset: d*={cal['calibrated_d_star_5p_to_asite_nt']} nt "
        f"(delta={delta_5p}, dom_frame={cal['dev_dom_frame']}, per={cal['dev_periodicity']})",
        flush=True,
    )

    # 2. Primary contrasts & negative controls
    print("[P2.3a] Fitting hyp2-1 vs BY4741 (pooled)...", flush=True)
    ds_h1 = extract_dataset(
        orf_info, counts, delta_5p, train_set, eval_primary_set, eval_aa7_set, fam_map,
        ("hyp2-1_rep1", "hyp2-1_rep2", "hyp2-1_rep3"), ("BY4741_rep2", "BY4741_rep3"),
    )
    m_h1, res_h1 = evaluate_fit(ds_h1)
    res_h1["penalty_sweep"] = penalty_sweep_audit(m_h1, ds_h1)
    res_h1["motif_tables_and_lit"] = extract_motif_tables_and_lit(m_h1, ds_h1, bench_data, seed=202611)

    print("[P2.3a] Fitting hyp2-1 depth-balanced sensitivity (rep1+rep2 vs BY4741)...", flush=True)
    ds_h1_bal = extract_dataset(
        orf_info, counts, delta_5p, train_set, eval_primary_set, eval_aa7_set, fam_map,
        ("hyp2-1_rep1", "hyp2-1_rep2"), ("BY4741_rep2", "BY4741_rep3"),
    )
    _, res_h1_bal = evaluate_fit(ds_h1_bal)

    print("[P2.3a] Fitting hyp2-3 vs BY4741 (pooled)...", flush=True)
    ds_h3 = extract_dataset(
        orf_info, counts, delta_5p, train_set, eval_primary_set, eval_aa7_set, fam_map,
        ("hyp2-3_rep1", "hyp2-3_rep2", "hyp2-3_rep3"), ("BY4741_rep2", "BY4741_rep3"),
    )
    m_h3, res_h3 = evaluate_fit(ds_h3)
    res_h3["penalty_sweep"] = penalty_sweep_audit(m_h3, ds_h3)
    res_h3["motif_tables_and_lit"] = extract_motif_tables_and_lit(m_h3, ds_h3, bench_data, seed=202612)

    print("[P2.3a] Fitting negative controls & cross-replicate checks...", flush=True)
    ds_wt_null = extract_dataset(
        orf_info, counts, delta_5p, train_set, eval_primary_set, eval_aa7_set, fam_map,
        ("BY4741_rep2",), ("BY4741_rep3",),
    )
    m_wt_null, res_wt_null = evaluate_fit(ds_wt_null, n_folds=3)
    tbl_wt_null = {r["motif"]: float(r["shrunken_total_log_odds"]) for r in m_wt_null.motif_effect_table(triad="epa", sort_by="total", top_k=10000)}

    ds_h3_null = extract_dataset(
        orf_info, counts, delta_5p, train_set, eval_primary_set, eval_aa7_set, fam_map,
        ("hyp2-3_rep1",), ("hyp2-3_rep2",),
    )
    m_h3_null, res_h3_null = evaluate_fit(ds_h3_null, n_folds=3)
    tbl_h3_null = {r["motif"]: float(r["shrunken_total_log_odds"]) for r in m_h3_null.motif_effect_table(triad="epa", sort_by="total", top_k=10000)}

    cross_rep = {
        "hyp2_1_rep12_to_rep3": cross_replicate_eval(
            orf_info, counts, delta_5p, train_set, eval_primary_set, fam_map,
            ("hyp2-1_rep1", "hyp2-1_rep2"), ("BY4741_rep2",),
            ("hyp2-1_rep3",), ("BY4741_rep3",),
        ),
        "hyp2_3_rep12_to_rep3": cross_replicate_eval(
            orf_info, counts, delta_5p, train_set, eval_primary_set, fam_map,
            ("hyp2-3_rep1", "hyp2-3_rep2"), ("BY4741_rep2",),
            ("hyp2-3_rep3",), ("BY4741_rep3",),
        ),
    }

    # 3. Cross-assay correlation vs GSE89704 Ribo-seq across ALL shared (>= 20 held-out sites) EPA motifs
    sys.path.insert(0, str(REPO_ROOT / "scripts"))
    from v10_tech_gse89704 import extract_dataset_for_offsets, load_cached_orfs_and_counts  # noqa: E402

    gse89_data = json.loads((RESULTS_DIR / "v10_gse89704_tech.json").read_text(encoding="utf-8"))
    gse89_cv = gse89_data["test_a_length_stratification_and_nulls"]["all_calibrated"]["cv_scores"]
    gse89_off = {int(L): ("3p", int(d)) for L, d in gse89_data["dev_offset_calibration"]["periodic_3p_offsets"].items()}
    orf89, cnt89 = load_cached_orfs_and_counts()
    ds89 = extract_dataset_for_offsets(
        orf89, cnt89, gse89_off, train_set, eval_primary_set, eval_aa7_set,
        fam_map, ("eIF5Ad1HS", "eIF5Ad2HS"), ("WT1HS", "WT2HS"), min_tot_reads=20,
    )
    m89 = RiboTriadModel(
        RiboTriadConfig(ridge_o2=float(gse89_cv["ridge_o2"]), ridge_tri2=float(gse89_cv["ridge_tri2"]), init_max_iter=2500)
    ).fit(
        ds89["train"]["X"], ds89["train"]["k"], ds89["train"]["n"], ds89["train"]["gid"],
        pos_coords=(ds89["train"]["ds"], ds89["train"]["de"]),
    )
    gse89_scores = {
        r["motif"]: float(r["shrunken_total_log_odds"])
        for r in m89.motif_effect_table(triad="epa", sort_by="total", top_k=10000)
    }
    te89_aa = CODON_TO_AA[ds89["eval_primary"]["X"][:, 4:7]]
    u89, c89 = np.unique(te89_aa[:, 0] * 400 + te89_aa[:, 1] * 20 + te89_aa[:, 2], return_counts=True)
    gse89_te_cnts = {f"{AA_20[cd // 400]}-{AA_20[(cd % 400) // 20]}-{AA_20[cd % 20]}": int(cnt) for cd, cnt in zip(u89.tolist(), c89.tolist())}

    cross_assay = {}
    for cname, m_map, cnt_map in (
        ("hyp2_1_vs_GSE89704", res_h1["motif_tables_and_lit"]["epa_shrunken_total_scores"], res_h1["motif_tables_and_lit"]["epa_heldout_counts"]),
        ("hyp2_3_vs_GSE89704", res_h3["motif_tables_and_lit"]["epa_shrunken_total_scores"], res_h3["motif_tables_and_lit"]["epa_heldout_counts"]),
        ("BY4741_null_vs_GSE89704", tbl_wt_null, res_h1["motif_tables_and_lit"]["epa_heldout_counts"]),
        ("hyp2_3_null_vs_GSE89704", tbl_h3_null, res_h3["motif_tables_and_lit"]["epa_heldout_counts"]),
    ):
        shared = sorted(
            m for m in m_map
            if m in gse89_scores and cnt_map.get(m, 0) >= 20 and gse89_te_cnts.get(m, 0) >= 20
        )
        if len(shared) >= 5:
            x = np.array([gse89_scores[m] for m in shared])
            y = np.array([m_map[m] for m in shared])
            cross_assay[cname] = perm_spearman_test(x, y, n_perm=10000, seed=202609)
        else:
            cross_assay[cname] = {"n_shared": len(shared), "note": "insufficient shared motifs"}

    # Also cross-check hyp2-1 vs hyp2-3 concordance directly within GSE91064 (>= 20 held-out sites)
    h1_scores = res_h1["motif_tables_and_lit"]["epa_shrunken_total_scores"]
    h3_scores = res_h3["motif_tables_and_lit"]["epa_shrunken_total_scores"]
    h1_cnts = res_h1["motif_tables_and_lit"]["epa_heldout_counts"]
    h3_cnts = res_h3["motif_tables_and_lit"]["epa_heldout_counts"]
    shared_13 = sorted(m for m in h1_scores if m in h3_scores and min(h1_cnts.get(m, 0), h3_cnts.get(m, 0)) >= 20)
    cross_assay["hyp2_1_vs_hyp2_3_within_gse91064"] = perm_spearman_test(
        np.array([h1_scores[m] for m in shared_13]),
        np.array([h3_scores[m] for m in shared_13]),
        n_perm=10000,
        seed=202610,
    )

    payload = {
        "cohort": "GSE91064",
        "status": "CONFIRMATORY_V10_LOCKED_PREREG",
        "strain_and_protocol_note": "All 8 strains shifted identically 25C->37C 4h; BY4741 is S288C vs hyp2-1/3 W303.",
        "dev_5p_offset_calibration": cal,
        "contrasts": {
            "hyp2_1_vs_BY4741_pooled": res_h1,
            "hyp2_1_vs_BY4741_balanced_rep12": res_h1_bal,
            "hyp2_3_vs_BY4741_pooled": res_h3,
            "neg_ctrl_BY4741_rep2_vs_rep3": res_wt_null,
            "neg_ctrl_hyp2_3_rep1_vs_rep2": res_h3_null,
        },
        "cross_replicate_transfer": cross_rep,
        "cross_assay_concordance": cross_assay,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[P2.3a] Complete in {payload['elapsed_sec']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
