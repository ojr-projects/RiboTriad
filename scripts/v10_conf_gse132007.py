#!/usr/bin/env python3
"""Confirmatory Analysis of GSE132007 Human HCT116 EIF5A & DOHH KO Ribo-seq (P2.3c).

Follows locked splits/V10_EXTERNAL_PREREGISTRATION.md Section 5.2:
  - Strict DEV-only (9,778 genes) per-length A-site offset calibration.
  - Explicit guide-as-batch-factor intercepts `(gene_id, guide)` in pooled contrasts
    (`EIF5A_g1/g2 vs NT_g1/g2` and `DOHH_g1/g2 vs NT_g1/g2`), grouped by locked human
    paralog `family_id` during 5-fold inner CV and 2,000-rep family cluster bootstrap.
  - Pre-specified joint inner-CV over `min_tri2_count in {1, 5, 15}` x `(ridge_o2, ridge_tri2)`
    with automatic fallback to `all_pairs` as primary human model whenever
    `n_active_tri2_at_15 < 500` OR inner-CV `dLL(ribotriad - all_pairs) <= 0`.
  - Evaluates locked human VAULT_FINAL (`4,746` primary, `4,745` unfiltered-AA7-strict):
      * Pooled EIF5A-/- vs NT and DOHH-/- vs NT
      * Between-guide transfer (g1 -> g2, g2 -> g1; explicitly n=2 independent sgRNAs)
      * Same-genotype negative controls (NT_g1 vs NT_g2, EIF5A_g1 vs g2, DOHH_g1 vs g2)
      * 16-point 2D penalty-sweep stability audit
      * Training-locked total motif table + unshrunken held-out refits (boot_dropped <= 0.05)
      * Full exported EPA + O2 pair log-odds & held-out counts for `v10_conservation.py`.

Writes:
  results/v10_gse132007_confirmatory.json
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
from scipy.stats import spearmanr

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from ribotriad import (  # noqa: E402
    AA_20,
    CODON_TO_AA,
    RiboTriadConfig,
    RiboTriadModel,
    SparseAATriadEncoder,
    bootstrap_family_contrasts,
    eval_heldout_qll,
)
from ribotriad.model import _index_groups, estimate_qb_weights, fit_cond_binomial_lbfgs, make_position_basis  # noqa: E402

CACHE_DIR = REPO_ROOT / "scratch" / "v10_cache" / "gse132007"
PARALOG_PATH = REPO_ROOT / "splits" / "v10_human_paralog_clusters.json"
OUT_JSON = REPO_ROOT / "results" / "v10_gse132007_confirmatory.json"

CONTRASTS = [
    ("o1_vs_null", "o1", "null"),
    ("o2_vs_o1", "all_pairs", "o1"),
    ("o3_vs_o2", "ribotriad", "all_pairs"),
    ("ribotriad_vs_o1", "ribotriad", "o1"),
]


def load_human_cache(sample_names: Sequence[str]) -> Tuple[Dict, Dict[str, Tuple[sparse.csc_matrix, sparse.csc_matrix]]]:
    meta = np.load(CACHE_DIR / "genes_meta.npz", allow_pickle=False)
    gene_info = {k: meta[k] for k in meta.files}
    counts = {}
    for lbl in sample_names:
        m3 = sparse.load_npz(CACHE_DIR / f"{lbl}_3p.npz").tocsc()
        m5 = sparse.load_npz(CACHE_DIR / f"{lbl}_5p.npz").tocsc()
        counts[lbl] = (m3, m5)
    return gene_info, counts


def calibrate_human_dev_offsets(
    gene_info: Dict,
    counts: Dict[str, Tuple[sparse.csc_matrix, sparse.csc_matrix]],
    sample_names: Sequence[str],
) -> Dict:
    """Calibrate per-length A-site offsets strictly on human DEV genes (9,778 genes)."""
    splits = gene_info["split"]
    offsets = gene_info["offset"]
    cds_lens = gene_info["cds_len_nt"]
    pad = int(gene_info["pad_nt"][0])
    l_min = int(gene_info["len_min"][0])
    l_max = int(gene_info["len_max"][0])
    n_lens = l_max - l_min + 1

    sum_3p = sum((counts[lbl][0] for lbl in sample_names)).tocsr()
    dev_idx = np.flatnonzero(splits == "DEV")
    start_3 = np.zeros((50, n_lens), dtype=np.int64)
    stop_3 = np.zeros((45, n_lens), dtype=np.int64)
    frame_3 = np.zeros((3, n_lens), dtype=np.int64)

    for gi in dev_idx:
        b = int(offsets[gi])
        clen = int(cds_lens[gi])
        start_3 += sum_3p[b + pad - 20 : b + pad + 30].toarray()
        ec = b + pad + clen - 3
        stop_3 += sum_3p[ec - 20 : ec + 25].toarray()
        body_lo = b + pad + 45
        body_len = ((clen - 18 - 45) // 3) * 3
        if body_len >= 30:
            frame_3 += sum_3p[body_lo : body_lo + body_len].toarray().reshape(-1, 3, n_lens).sum(axis=0)

    per_len = {}
    periodic_3p: Dict[int, int] = {}
    for L in range(l_min, l_max + 1):
        li = L - l_min
        f3 = frame_3[:, li]
        tot3 = int(np.sum(f3))
        dom3 = int(np.argmax(f3))
        per3 = float(f3[dom3] / max(tot3, 1))
        stop_pk_post = int(np.argmax(stop_3[22:38, li])) + 2
        mx_s = max(int(np.max(start_3[20:49, li])), 1)
        onset3 = next((k for k in range(0, 29) if (k % 3) == dom3 and start_3[k + 20, li] >= 0.25 * mx_s), -99)
        if onset3 >= 6:
            delta3 = int(onset3 - 3)
        else:
            delta3 = round((stop_pk_post - dom3) / 3.0) * 3 + dom3
        per_len[L] = {
            "total_dev_interior_reads": tot3,
            "3p_periodicity": round(per3, 4),
            "3p_dom_frame": dom3,
            "3p_stop_post_peak_nt": stop_pk_post,
            "3p_start_asite_est_nt": (onset3 - 3) if onset3 >= 0 else None,
            "3p_calibrated_delta_nt": int(delta3),
        }
        if L >= 19 and tot3 >= 100000 and per3 >= 0.42 and 3 <= delta3 <= 18:
            periodic_3p[L] = int(delta3)

    return {"per_length": per_len, "periodic_3p_offsets": periodic_3p}


def build_sample_track(
    counts: Dict[str, Tuple[sparse.csc_matrix, sparse.csc_matrix]],
    label: str,
    periodic_3p: Dict[int, int],
    l_min: int,
) -> np.ndarray:
    """Shift exact 3'-end read vector once per periodic length with read-conservation guard."""
    m3 = counts[label][0]
    total_len = m3.shape[0]
    acc = np.zeros(total_len, dtype=np.int32)
    raw_sum = 0
    for L, delta in periodic_3p.items():
        li = L - l_min
        src = m3[:, li].toarray().ravel()
        raw_sum += int(src.sum())
        sh = int(delta) - 1
        if sh == 0:
            acc += src
        elif sh > 0:
            acc[: total_len - sh] += src[sh:]
        else:
            acc[-sh:] += src[: total_len + sh]
    if int(acc.sum()) > raw_sum:
        raise AssertionError(f"Human track conservation violated for {label}")
    return acc


def select_dev_min_reads(
    gene_info: Dict,
    pair_tracks: Sequence[Tuple[np.ndarray, np.ndarray]],
    thresholds: Sequence[int] = (20, 10, 5),
    target_dev_sites: int = 50000,
) -> int:
    """Select min_tot_reads strictly from DEV gene-guide site depth."""
    splits = gene_info["split"]
    offsets = gene_info["offset"]
    n_cods = gene_info["n_codons"]
    pad = int(gene_info["pad_nt"][0])
    cnt_by_thr = {thr: 0 for thr in thresholds}
    for gi in range(len(splits)):
        if str(splits[gi]) != "DEV":
            continue
        nc = int(n_cods[gi])
        lo, hi = 15, nc - 5
        if hi <= lo:
            continue
        b_nt = int(offsets[gi]) + pad
        for tt, tc in pair_tracks:
            tot = (
                tt[b_nt : b_nt + 3 * nc].reshape(nc, 3).sum(axis=1)[lo:hi]
                + tc[b_nt : b_nt + 3 * nc].reshape(nc, 3).sum(axis=1)[lo:hi]
            )
            for thr in thresholds:
                cnt_by_thr[thr] += int(np.sum(tot >= thr))
    for thr in thresholds:
        if cnt_by_thr[thr] >= target_dev_sites:
            return int(thr)
    return int(thresholds[-1])


def extract_paired_guide_dataset(
    gene_info: Dict,
    counts: Dict[str, Tuple[sparse.csc_matrix, sparse.csc_matrix]],
    periodic_3p: Dict[int, int],
    train_set: Set[str],
    eval_primary_set: Set[str],
    eval_aa7_set: Set[str],
    fam_map: Dict[str, str],
    guide_pairs: Sequence[Tuple[str, str, str]],  # [(guide_tag, treat_label, ctrl_label), ...]
    min_tot_reads: Optional[int] = None,
) -> Dict:
    """Extract site matrices with explicit `(gene_id, guide_tag)` batch intercepts."""
    l_min = int(gene_info["len_min"][0])
    pair_tracks = [
        (tag, build_sample_track(counts, tl, periodic_3p, l_min), build_sample_track(counts, cl, periodic_3p, l_min))
        for tag, tl, cl in guide_pairs
    ]
    if min_tot_reads is None:
        min_tot_reads = select_dev_min_reads(gene_info, [(t, c) for _, t, c in pair_tracks])

    gene_ids = gene_info["gene_id"]
    n_cods = gene_info["n_codons"]
    offsets = gene_info["offset"]
    pad = int(gene_info["pad_nt"][0])
    cat_codons = gene_info["codons_concat"]
    cod_off = gene_info["codon_offsets"]

    def extract_subset(target_ids: Set[str]) -> Dict:
        X_rows, gid_rows, comp_ids, fams = [], [], [], []
        k_rows, n_rows, ds_rows, de_rows = [], [], [], []
        unique_eval_genes: Set[str] = set()
        for gi in range(len(gene_ids)):
            gid = str(gene_ids[gi])
            if gid not in target_ids:
                continue
            nc = int(n_cods[gi])
            lo, hi = 15, nc - 5
            if hi <= lo:
                continue
            cods = cat_codons[int(cod_off[gi]) : int(cod_off[gi + 1])]
            b_nt = int(offsets[gi]) + pad
            for tag, tr_t, tr_c in pair_tracks:
                k_orf = tr_t[b_nt : b_nt + 3 * nc].reshape(nc, 3).sum(axis=1)
                c_orf = tr_c[b_nt : b_nt + 3 * nc].reshape(nc, 3).sum(axis=1)
                tot_orf = k_orf + c_orf
                keep = np.zeros(nc, dtype=bool)
                keep[lo:hi] = tot_orf[lo:hi] >= min_tot_reads
                pos_idx = np.flatnonzero(keep)
                if len(pos_idx) < 5:
                    continue
                wins = np.stack([cods[pos_idx - 6 + j] for j in range(7)], axis=1)
                comp_idx = len(comp_ids)
                comp_id = f"{gid}__{tag}"
                comp_ids.append(comp_id)
                fams.append(fam_map[gid])
                unique_eval_genes.add(gid)
                X_rows.append(wins)
                gid_rows.append(np.full(len(pos_idx), comp_idx, dtype=np.int32))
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
            "comp_ids": comp_ids,
            "fams": fams,
            "n_unique_genes": len(unique_eval_genes),
        }

    tr = extract_subset(train_set)
    te = extract_subset(eval_primary_set)
    aa7_mask = np.array([cid.split("__")[0] in eval_aa7_set for cid in te["comp_ids"]], dtype=bool)
    return {"min_tot_reads": int(min_tot_reads), "train": tr, "eval_primary": te, "eval_aa7_mask": aa7_mask}


def fit_human_with_prereg_fallback(
    ds: Dict,
    n_folds: int = 5,
    search_sparsity: bool = True,
    n_boot: int = 2000,
) -> Tuple[RiboTriadModel, Dict]:
    """Select (min_tri2_count, ridge_o2, ridge_tri2) jointly via family CV & apply §5.2 fallback."""
    tr, te = ds["train"], ds["eval_primary"]
    aa7_mask = ds["eval_aa7_mask"]
    pos_tr, pos_te = (tr["ds"], tr["de"]), (te["ds"], te["de"])
    fam_dict = {g: tr["fams"][g] for g in range(len(tr["comp_ids"]))}

    Xa_tr = CODON_TO_AA[tr["X"]]
    tri_at_15 = SparseAATriadEncoder(min_count=15).fit(Xa_tr)
    n_tri_at_15 = len(tri_at_15.labels_)

    mc_grid = (1, 5, 15) if search_sparsity else (5,)
    best_model: Optional[RiboTriadModel] = None
    best_o3_cv = -np.inf
    sparsity_log = {}

    for mc in mc_grid:
        m = RiboTriadModel(RiboTriadConfig(min_tri2_count=mc, init_max_iter=2500)).fit_cv(
            tr["X"], tr["k"], tr["n"], tr["gid"],
            family_id=fam_dict, pos_coords=pos_tr,
            ridge_o2_grid=(50.0, 200.0, 800.0, 3200.0),
            ridge_tri2_grid=(12.5, 50.0, 200.0, 800.0),
            n_folds=n_folds, seed=202612,
        )
        r2_best = str(float(m.cv_scores_["ridge_o2"]))
        r3_best = str(float(m.cv_scores_["ridge_tri2"]))
        o2_cv = float(m.cv_scores_["o2_grid_qll"][r2_best])
        o3_cv = float(m.cv_scores_["tri2_grid_qll"][r3_best])
        sparsity_log[str(mc)] = {
            "ridge_o2": float(r2_best),
            "ridge_tri2": float(r3_best),
            "n_active_tri2_cols": int(m.p_tri2_),
            "inner_cv_o2_qll": round(o2_cv, 2),
            "inner_cv_o3_qll": round(o3_cv, 2),
            "inner_cv_o3_vs_o2_dLL": round(o3_cv - o2_cv, 2),
        }
        print(
            f"[P2.3c]   mc={mc}: ridge=({r2_best},{r3_best}), active_tri2={m.p_tri2_}, "
            f"inner_cv_o3_dLL={o3_cv - o2_cv:.2f}",
            flush=True,
        )
        if o3_cv > best_o3_cv:
            best_o3_cv = o3_cv
            best_model = m

    assert best_model is not None
    sel_mc = str(best_model.config.min_tri2_count)
    inner_dll = sparsity_log[sel_mc]["inner_cv_o3_vs_o2_dLL"]
    fallback_triggered = bool((n_tri_at_15 < 500) or (inner_dll <= 0.0))
    primary_level = "all_pairs" if fallback_triggered else "ribotriad"

    scores, qll_by_lvl = {}, {}
    for lvl in ("null", "o1", "all_pairs", "ribotriad"):
        if lvl == "null":
            sc = eval_heldout_qll(
                np.zeros(len(te["X"]), dtype=np.float64), te["k"], te["n"], te["gid"], rho_hat=best_model.rho_hat_
            )
        else:
            sc = best_model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level=lvl, pos_coords=pos_te)
        qll_by_lvl[lvl] = sc["gene_qll"]
        scores[lvl] = {
            "total_qll": round(sc["total_qll"], 2),
            "deviance_explained": round(sc["deviance_explained"], 5),
            "gene_pearson_r_median": round(sc["gene_pearson_r_median"], 5),
            "n_corr_blocks": sc["n_corr_genes"],
        }

    aa7_site_mask = aa7_mask[te["gid"]]
    sc_aa7 = best_model.score_heldout(
        te["X"][aa7_site_mask], te["k"][aa7_site_mask], te["n"][aa7_site_mask],
        te["gid"][aa7_site_mask], level=primary_level,
        pos_coords=(te["ds"][aa7_site_mask], te["de"][aa7_site_mask]),
    )
    scores[f"aa7_{primary_level}"] = {
        "total_qll": round(sc_aa7["total_qll"], 2),
        "deviance_explained": round(sc_aa7["deviance_explained"], 5),
        "gene_pearson_r_median": round(sc_aa7["gene_pearson_r_median"], 5),
    }

    boot_prim = bootstrap_family_contrasts(qll_by_lvl, te["fams"], CONTRASTS, n_boot=n_boot, seed=202612)
    boot_aa7 = bootstrap_family_contrasts(
        qll_by_lvl, te["fams"], CONTRASTS, gene_keep_mask=aa7_mask, n_boot=n_boot, seed=202612
    )

    summary = {
        "min_tot_reads": ds["min_tot_reads"],
        "n_train_unique_genes": tr["n_unique_genes"],
        "n_train_gene_guide_blocks": len(tr["comp_ids"]),
        "n_train_sites": int(len(tr["X"])),
        "n_eval_unique_genes": te["n_unique_genes"],
        "n_eval_gene_guide_blocks": len(te["comp_ids"]),
        "n_eval_sites": int(len(te["X"])),
        "n_eval_aa7_blocks": int(np.sum(aa7_mask)),
        "rho_hat": round(best_model.rho_hat_, 5),
        "selected_min_tri2_count": int(best_model.config.min_tri2_count),
        "n_active_tri2_at_min15": int(n_tri_at_15),
        "fallback_to_all_pairs_triggered": fallback_triggered,
        "primary_human_model": primary_level,
        "sparsity_cv_grid": sparsity_log,
        "cv_scores": best_model.cv_scores_,
        "lbfgs_all_success": bool(all(v["success"] for v in best_model.lbfgs_status_.values())),
        "lbfgs_status": best_model.lbfgs_status_,
        "level_metrics": scores,
        "contrasts_primary": boot_prim,
        "contrasts_aa7": boot_aa7,
    }
    return best_model, summary


def export_human_motifs_and_refits(model: RiboTriadModel, ds: Dict, seed: int) -> Dict:
    """Export training-locked unshrunken held-out refits + full EPA/O2 weights & counts."""
    te = ds["eval_primary"]
    train_epa = model.motif_effect_table(triad="epa", sort_by="total", top_k=10000)
    epa_map = {r["motif"]: r for r in train_epa}
    curated = ["P-P-P", "P-D-I", "D-P-P", "P-G-P", "D-D-P", "P-P-D", "P-P-G", "P-P-I", "P-P-N", "V-P-I"]
    ordered, seen = [], set()
    for r in train_epa[:25]:
        if r["motif"] not in seen:
            ordered.append(r["motif"]); seen.add(r["motif"])
    for m in curated:
        if m not in seen:
            ordered.append(m); seen.add(m)

    te_fams = {g: te["fams"][g] for g in range(len(te["comp_ids"]))}
    refits = model.refit_motifs_heldout(
        ordered, te["X"], te["k"], te["n"], te["gid"],
        family_id=te_fams, triad="epa", pos_coords=(te["ds"], te["de"]),
        n_boot=200, max_dropped_frac=0.05, seed=seed,
    )
    prim_tbl, excl_tbl = [], []
    for row in refits:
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

    def _count_triads(cols_3: np.ndarray) -> Dict[str, int]:
        aa3 = CODON_TO_AA[cols_3]
        u3, c3 = np.unique(aa3[:, 0] * 400 + aa3[:, 1] * 20 + aa3[:, 2], return_counts=True)
        return {f"{AA_20[cd // 400]}-{AA_20[(cd % 400) // 20]}-{AA_20[cd % 20]}": int(cnt) for cd, cnt in zip(u3.tolist(), c3.tolist())}

    def _count_pairs(cols_2: np.ndarray, prefix: str) -> Dict[str, int]:
        aa2 = CODON_TO_AA[cols_2]
        u2, c2 = np.unique(aa2[:, 0] * 20 + aa2[:, 1], return_counts=True)
        return {f"{prefix}:{AA_20[cd // 20]}-{AA_20[cd % 20]}": int(cnt) for cd, cnt in zip(u2.tolist(), c2.tolist())}

    train_prox = model.motif_effect_table(triad="proximal", sort_by="total", top_k=10000)
    te_counts = _count_triads(te["X"][:, 4:7])
    prox_counts = _count_triads(te["X"][:, 3:6])
    o2_counts: Dict[str, int] = {}
    o2_counts.update(_count_pairs(te["X"][:, 3:5], "(-3,-2)"))
    o2_counts.update(_count_pairs(te["X"][:, 4:6], "(-2,-1)"))
    o2_counts.update(_count_pairs(te["X"][:, 5:7], "(-1,0)"))

    p_start = model.p_o1_ + model.p_pos_
    p_end = p_start + model.p_pairs_
    o2_scores = {
        lbl: round(float(w), 5)
        for lbl, w in zip(model.pair_encoder_.labels_, model.beta_all_pairs_[p_start:p_end])
        if lbl.startswith("(-3,-2):") or lbl.startswith("(-2,-1):") or lbl.startswith("(-1,0):")
    }
    return {
        "epa_primary_table": prim_tbl,
        "epa_excluded_sparse": excl_tbl,
        "epa_shrunken_total_scores": {m: round(float(r["shrunken_total_log_odds"]), 5) for m, r in epa_map.items()},
        "epa_heldout_counts": te_counts,
        "prox_shrunken_total_scores": {r["motif"]: round(float(r["shrunken_total_log_odds"]), 5) for r in train_prox},
        "prox_heldout_counts": prox_counts,
        "o2_all_pairs_epa_weights": o2_scores,
        "o2_heldout_counts": o2_counts,
    }


def guide_transfer_eval(
    gene_info: Dict, counts: Dict, periodic_3p: Dict[int, int],
    train_set: Set[str], eval_prim_set: Set[str], fam_map: Dict[str, str],
    tr_pair: Tuple[str, str, str], ev_pair: Tuple[str, str, str],
) -> Dict:
    """Fit on sgRNA #1 (DEV+VAL_DEV) and test strictly on sgRNA #2 (VAULT_FINAL)."""
    ds_tr = extract_paired_guide_dataset(gene_info, counts, periodic_3p, train_set, eval_prim_set, eval_prim_set, fam_map, [tr_pair], min_tot_reads=5)
    ds_ev = extract_paired_guide_dataset(gene_info, counts, periodic_3p, train_set, eval_prim_set, eval_prim_set, fam_map, [ev_pair], min_tot_reads=5)
    tr, te = ds_tr["train"], ds_ev["eval_primary"]
    m = RiboTriadModel(RiboTriadConfig(min_tri2_count=5, init_max_iter=2500)).fit_cv(
        tr["X"], tr["k"], tr["n"], tr["gid"],
        family_id={g: tr["fams"][g] for g in range(len(tr["comp_ids"]))},
        pos_coords=(tr["ds"], tr["de"]), n_folds=3, seed=202612,
    )
    pos_te = (te["ds"], te["de"])
    qlls = {
        "null": eval_heldout_qll(np.zeros(len(te["X"])), te["k"], te["n"], te["gid"], rho_hat=m.rho_hat_)["gene_qll"]
    }
    for lvl in ("o1", "all_pairs", "ribotriad"):
        qlls[lvl] = m.score_heldout(te["X"], te["k"], te["n"], te["gid"], level=lvl, pos_coords=pos_te)["gene_qll"]
    sc_o2 = m.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="all_pairs", pos_coords=pos_te)
    sc_o3 = m.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="ribotriad", pos_coords=pos_te)
    return {
        "note": "Between-guide transfer across n=2 independent sgRNAs",
        "n_train_sites": int(len(tr["X"])),
        "n_eval_sites": int(len(te["X"])),
        "deviance_explained_all_pairs": round(sc_o2["deviance_explained"], 5),
        "deviance_explained_ribotriad": round(sc_o3["deviance_explained"], 5),
        "gene_pearson_r_median_ribotriad": round(sc_o3["gene_pearson_r_median"], 5),
        "contrasts": bootstrap_family_contrasts(qlls, te["fams"], CONTRASTS, n_boot=2000, seed=202612),
    }


def main() -> None:
    t0 = time.time()
    manifest = json.loads((REPO_ROOT / "splits" / "v10_cohort_manifest.json").read_text(encoding="utf-8-sig"))
    sample_names = [s["label"] for s in manifest["samples"] if s["cohort"] == "GSE132010"]
    gene_info, counts = load_human_cache(sample_names)

    paralog_genes = json.loads(PARALOG_PATH.read_text(encoding="utf-8"))["genes"]
    fam_map = {gid: info["family_id"] for gid, info in paralog_genes.items()}
    train_set = {gid for gid, info in paralog_genes.items() if info["split"] in ("DEV", "VAL_DEV")}
    eval_primary_set = {gid for gid, info in paralog_genes.items() if info["split"] == "VAULT_FINAL"}
    eval_aa7_set = {
        gid for gid, info in paralog_genes.items()
        if info["split"] == "VAULT_FINAL" and not info["vault_final_aa7_ge020_purged"]
    }

    cal = calibrate_human_dev_offsets(gene_info, counts, sample_names)
    off = cal["periodic_3p_offsets"]
    print(f"[P2.3c] Human DEV periodic 3p offsets: {off}", flush=True)

    # Pooled Primary Contrasts (sgRNA treated explicitly as batch factor (gene_id, guide))
    from v10_conf_gse91064 import penalty_sweep_audit

    print("[P2.3c] Fitting EIF5A_KO vs NT (g1+g2 batch intercepts, sparsity CV)...", flush=True)
    ds_eif = extract_paired_guide_dataset(
        gene_info, counts, off, train_set, eval_primary_set, eval_aa7_set, fam_map,
        [("g1", "EIF5A_g1", "NT_g1"), ("g2", "EIF5A_g2", "NT_g2")],
    )
    m_eif, res_eif = fit_human_with_prereg_fallback(ds_eif, n_folds=5, search_sparsity=True)
    res_eif["penalty_sweep"] = penalty_sweep_audit(m_eif, ds_eif)
    res_eif["motif_tables"] = export_human_motifs_and_refits(m_eif, ds_eif, seed=202612)

    print("[P2.3c] Fitting DOHH_KO vs NT (g1+g2 batch intercepts, sparsity CV)...", flush=True)
    ds_dohh = extract_paired_guide_dataset(
        gene_info, counts, off, train_set, eval_primary_set, eval_aa7_set, fam_map,
        [("g1", "DOHH_g1", "NT_g1"), ("g2", "DOHH_g2", "NT_g2")],
    )
    m_dohh, res_dohh = fit_human_with_prereg_fallback(ds_dohh, n_folds=5, search_sparsity=True)
    res_dohh["penalty_sweep"] = penalty_sweep_audit(m_dohh, ds_dohh)
    res_dohh["motif_tables"] = export_human_motifs_and_refits(m_dohh, ds_dohh, seed=202613)

    print("[P2.3c] Fitting negative controls & between-guide transfers (n=2 sgRNAs)...", flush=True)
    neg_ctrls = {}
    for cname, pair in (
        ("NT_g1_vs_NT_g2", ("ng", "NT_g1", "NT_g2")),
        ("EIF5A_g1_vs_EIF5A_g2", ("eg", "EIF5A_g1", "EIF5A_g2")),
        ("DOHH_g1_vs_DOHH_g2", ("dg", "DOHH_g1", "DOHH_g2")),
    ):
        ds_nc = extract_paired_guide_dataset(
            gene_info, counts, off, train_set, eval_primary_set, eval_aa7_set, fam_map, [pair],
        )
        m_nc, res_nc = fit_human_with_prereg_fallback(ds_nc, n_folds=3, search_sparsity=False)
        res_nc["motif_tables"] = export_human_motifs_and_refits(m_nc, ds_nc, seed=202614)
        neg_ctrls[cname] = res_nc

    between_guides = {
        "EIF5A_g1_to_g2": guide_transfer_eval(gene_info, counts, off, train_set, eval_primary_set, fam_map, ("g1", "EIF5A_g1", "NT_g1"), ("g2", "EIF5A_g2", "NT_g2")),
        "EIF5A_g2_to_g1": guide_transfer_eval(gene_info, counts, off, train_set, eval_primary_set, fam_map, ("g2", "EIF5A_g2", "NT_g2"), ("g1", "EIF5A_g1", "NT_g1")),
        "DOHH_g1_to_g2": guide_transfer_eval(gene_info, counts, off, train_set, eval_primary_set, fam_map, ("g1", "DOHH_g1", "NT_g1"), ("g2", "DOHH_g2", "NT_g2")),
        "DOHH_g2_to_g1": guide_transfer_eval(gene_info, counts, off, train_set, eval_primary_set, fam_map, ("g2", "DOHH_g2", "NT_g2"), ("g1", "DOHH_g1", "NT_g1")),
    }

    payload = {
        "cohort": "GSE132007 (GSE132010)",
        "status": "CONFIRMATORY_V10_LOCKED_PREREG",
        "guide_batch_design_note": "g1 and g2 are n=2 independent CRISPR sgRNAs per genotype modeled with (gene_id, guide) intercepts and paralog-family clustering.",
        "dev_offset_calibration": cal,
        "contrasts": {
            "EIF5A_KO_vs_NT": res_eif,
            "DOHH_KO_vs_NT": res_dohh,
            **neg_ctrls,
        },
        "between_guide_transfer_n2": between_guides,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[P2.3c] Human confirmatory complete in {payload['elapsed_sec']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
