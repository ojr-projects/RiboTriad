#!/usr/bin/env python3
"""GSE89704 Non-Confirmatory Technical Illustration & Stress-Test Suite (P2.1).

IMPORTANT EVIDENTIARY LABEL:
  All outputs from this script are NON-CONFIRMATORY / TECHNICAL ILLUSTRATION ONLY
  because GSE89704 VAULT_FINAL was unsealed under v0.6 prior to FASTQ reprocessing,
  absolute start/stop position basis addition, and inner-CV penalty selection.
  All v1.0 confirmatory claims rest strictly on GSE91064, GSE132010, and GSE115162.

Runs:
  - Strict DEV-only per-length offset & end calibration (18-35 nt, 3'-end vs 5'-end)
  - Test A: Length stratification (all periodic, 27-30 nt long, 20-22 nt short) + WT/KO rep nulls
  - Test B: Absolute (dist_start, dist_stop) shared position basis ablation
  - Test C: Anti-circular upstream queue masking ([-13, -7] & [-15, -5] upstream of DEV/external pauses)
  - Test D: 16-point 2D penalty-sweep stability audit (total effect vs O3 residual)
  - Test E: Training-locked total motif table + unshrunken held-out refit (dropped <= 0.05 gate)
            + Schuller in vitro/in vivo and Pelechano 5PSeq benchmark evaluation

Writes:
  results/v10_gse89704_tech.json
"""

from __future__ import annotations

import copy
import os

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import json
import sys
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy import sparse
from scipy.stats import mannwhitneyu, spearmanr

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from ribotriad import (  # noqa: E402
    AA_TO_IDX,
    CODON_TO_AA,
    RiboTriadConfig,
    RiboTriadModel,
    bootstrap_family_contrasts,
    estimate_qb_weights,
    eval_heldout_qll,
    fit_cond_binomial_lbfgs,
    make_position_basis,
)
from ribotriad.model import _index_groups  # noqa: E402

CACHE_DIR = REPO_ROOT / "scratch" / "v10_cache" / "gse89704"
PARALOG_PATH = REPO_ROOT / "splits" / "yeast_paralog_clusters.json"
PURGE_PATH = REPO_ROOT / "splits" / "vault_final_paralog_purge.json"
BENCH_PATH = REPO_ROOT / "splits" / "v10_external_motif_benchmarks.json"
QC_PATH = REPO_ROOT / "results" / "v10_gse89704_fastq_qc.json"
OUT_PATH = REPO_ROOT / "results" / "v10_gse89704_tech.json"

CONTRASTS = [
    ("o2_vs_o1", "all_pairs", "o1"),
    ("o3_vs_o2", "ribotriad", "all_pairs"),
    ("o3_vs_o1", "ribotriad", "o1"),
]


def load_cached_orfs_and_counts() -> Tuple[Dict, Dict[str, Tuple[sparse.csc_matrix, sparse.csc_matrix]]]:
    """Load cached ORF metadata and sparse CSC 3p/5p matrices across the 4 HS samples."""
    meta = np.load(CACHE_DIR / "orfs_meta.npz", allow_pickle=False)
    orf_info = {k: meta[k] for k in meta.files}
    counts: Dict[str, Tuple[sparse.csc_matrix, sparse.csc_matrix]] = {}
    for label in ("WT1HS", "WT2HS", "eIF5Ad1HS", "eIF5Ad2HS"):
        m3 = sparse.load_npz(CACHE_DIR / f"{label}_3p.npz").tocsc()
        m5 = sparse.load_npz(CACHE_DIR / f"{label}_5p.npz").tocsc()
        counts[label] = (m3, m5)
    return orf_info, counts


def calibrate_per_length_offsets_on_dev(
    orf_info: Dict, counts: Dict[str, Tuple[sparse.csc_matrix, sparse.csc_matrix]]
) -> Dict:
    """Calibrate per-length A-site offsets strictly on DEV ORFs for 3'-end and 5'-end tracks."""
    splits = orf_info["split"]
    nt_off = orf_info["nt_offset"]
    seq_len = orf_info["seq_len"]
    pad = int(orf_info["pad_nt"][0])
    l_min = int(orf_info["len_min"][0])
    l_max = int(orf_info["len_max"][0])
    n_lens = l_max - l_min + 1

    dev_idx = np.flatnonzero(splits == "DEV")
    sum_3p_csr = sum((m3 for m3, _ in counts.values())).tocsr()
    sum_5p_csr = sum((m5 for _, m5 in counts.values())).tocsr()

    # Accumulate interior frame sums (frame 0,1,2 relative to ATG=0), stop peaks [-25..+25), start peaks [-20..+30)
    frame_3p = np.zeros((3, n_lens), dtype=np.int64)
    frame_5p = np.zeros((3, n_lens), dtype=np.int64)
    stop_3p = np.zeros((50, n_lens), dtype=np.int64)
    stop_5p = np.zeros((50, n_lens), dtype=np.int64)
    start_3p = np.zeros((50, n_lens), dtype=np.int64)
    start_5p = np.zeros((50, n_lens), dtype=np.int64)

    for oi in dev_idx:
        b = int(nt_off[oi])
        slen = int(seq_len[oi])
        start_3p += sum_3p_csr[b + pad - 20 : b + pad + 30].toarray()
        start_5p += sum_5p_csr[b + pad - 20 : b + pad + 30].toarray()
        stop_3p += sum_3p_csr[b + pad + slen - 3 - 25 : b + pad + slen - 3 + 25].toarray()
        stop_5p += sum_5p_csr[b + pad + slen - 3 - 25 : b + pad + slen - 3 + 25].toarray()
        # Interior coding body aligned cleanly to codon multiples [45 .. slen - 18]
        body_lo = b + pad + 45
        body_len = ((slen - 18 - 45) // 3) * 3
        if body_len >= 30:
            frame_3p += sum_3p_csr[body_lo : body_lo + body_len].toarray().reshape(-1, 3, n_lens).sum(axis=0)
            frame_5p += sum_5p_csr[body_lo : body_lo + body_len].toarray().reshape(-1, 3, n_lens).sum(axis=0)

    cal: Dict[int, Dict] = {}
    periodic_3p: Dict[int, int] = {}
    periodic_optimal: Dict[int, Tuple[str, int]] = {}
    for li in range(n_lens):
        L = l_min + li
        f3 = frame_3p[:, li]
        f5 = frame_5p[:, li]
        tot3 = int(np.sum(f3))
        tot5 = int(np.sum(f5))
        per3 = float(np.max(f3) / max(tot3, 1))
        per5 = float(np.max(f5) / max(tot5, 1))
        dom3 = int(np.argmax(f3))
        dom5 = int(np.argmax(f5))

        # Stop-codon termination peak in [+2..+16) covers BOTH short open-A-site (+4..+5) and canonical (+12..+13)
        stop_pk3_post = int(np.argmax(stop_3p[27:41, li])) + 2
        stop_pk5 = int(np.argmax(stop_5p[:, li])) - 25
        # Start-codon onset cliff on dominant frame (P-site=0 -> A-site=+3)
        s3_max = float(np.max(start_3p[20:49, li])) if tot3 > 0 else 0.0
        onset3 = stop_pk3_post + 3
        for k in range(0, 29):
            if (k % 3) == dom3 and start_3p[k + 20, li] >= 0.25 * s3_max and s3_max > 0:
                onset3 = k
                break
        # Use start-cliff A-site (+12 for 23-32 nt) when frame-0 periodic, and stop-codon peak (+4/+5) for short 19-22 nt
        if L <= 22:
            delta3 = stop_pk3_post
        else:
            delta3 = onset3 - 3
            if (delta3 % 3) != dom3:
                delta3 = stop_pk3_post

        delta5 = stop_pk5
        if (delta5 % 3) != dom5 and tot5 >= 10000:
            for cand in (delta5 - 1, delta5 + 1):
                if (cand % 3) == dom5 and stop_5p[cand + 25, li] >= 0.7 * stop_5p[stop_pk5 + 25, li]:
                    delta5 = cand
                    break

        use_end = "3p" if per3 >= per5 else "5p"
        use_per = per3 if use_end == "3p" else per5
        use_delta = delta3 if use_end == "3p" else delta5

        cal[L] = {
            "total_dev_interior_reads": tot3,
            "3p_periodicity": round(per3, 4),
            "3p_dom_frame": dom3,
            "3p_stop_post_peak_nt": stop_pk3_post,
            "3p_start_asite_est_nt": onset3 - 3,
            "3p_calibrated_delta_nt": int(delta3),
            "5p_periodicity": round(per5, 4),
            "5p_dom_frame": dom5,
            "5p_stop_peak_nt": stop_pk5,
            "5p_calibrated_delta_nt": int(delta5),
            "selected_end": use_end,
            "selected_delta_nt": int(use_delta),
        }
        if L >= 19 and tot3 >= 50000 and per3 >= 0.50:
            periodic_3p[L] = int(delta3)
        if L >= 19 and max(tot3, tot5) >= 50000 and use_per >= 0.50:
            periodic_optimal[L] = (use_end, int(use_delta))

    return {
        "per_length": cal,
        "periodic_3p_offsets": periodic_3p,
        "periodic_optimal_offsets": {str(k): list(v) for k, v in periodic_optimal.items()},
    }


def extract_dataset_for_offsets(
    orf_info: Dict,
    counts: Dict[str, Tuple[np.ndarray, np.ndarray]],
    length_offsets: Dict[int, Tuple[str, int]],
    train_orfs_set: Set[str],
    eval_primary_set: Set[str],
    eval_aa7_set: Set[str],
    fam_map: Dict[str, str],
    treat_labels: Tuple[str, ...],
    ctrl_labels: Tuple[str, ...],
    min_tot_reads: int = 20,
    queue_pause_motifs: Optional[Set[str]] = None,
    queue_mask_range: Tuple[int, int] = (7, 13),
) -> Dict:
    """Build train & VAULT_FINAL arrays for a given footprint length/end specification."""
    orf_ids = orf_info["orf_id"]
    splits = orf_info["split"]
    nt_off = orf_info["nt_offset"]
    n_cods = orf_info["n_codons"]
    cod_off = orf_info["cod_offset"]
    cat_codons = orf_info["cat_codons"]
    pad = int(orf_info["pad_nt"][0])
    l_min = int(orf_info["len_min"][0])

    # Pre-slice sparse CSC sample matrices cleanly onto requested (L, end, delta)
    def build_sample_track(label: str) -> np.ndarray:
        m3, m5 = counts[label]
        total_len = m3.shape[0]
        # Shift each read ONCE by sh = delta - 1 so codon p's [0, 1, 2] triplet sums exact frame-0..2 reads at A-site delta
        acc = np.zeros(total_len, dtype=np.int32)
        raw_bin_sum = 0
        for L, (end_mode, delta) in length_offsets.items():
            li = L - l_min
            src = (m3[:, li] if end_mode == "3p" else m5[:, li]).toarray().ravel()
            raw_bin_sum += int(src.sum())
            sh = int(delta) - 1
            if sh == 0:
                acc += src
            elif sh > 0:
                acc[: total_len - sh] += src[sh:]
            else:
                acc[-sh:] += src[: total_len + sh]
        if int(acc.sum()) > raw_bin_sum:
            raise AssertionError(
                f"Track conservation violated for {label}: acc.sum()={int(acc.sum())} > raw={raw_bin_sum}"
            )
        return acc

    t_tracks = [build_sample_track(lbl) for lbl in treat_labels]
    c_tracks = [build_sample_track(lbl) for lbl in ctrl_labels]
    track_treat = sum(t_tracks[1:], t_tracks[0])
    track_ctrl = sum(c_tracks[1:], c_tracks[0])

    # Convert AA pause strings like "P-P-P" -> integer tuple (p, p, p)
    pause_tuples: Set[Tuple[int, int, int]] = set()
    if queue_pause_motifs:
        for m in queue_pause_motifs:
            a0, a1, a2 = m.split("-")
            pause_tuples.add((AA_TO_IDX[a0], AA_TO_IDX[a1], AA_TO_IDX[a2]))

    def extract_subset(target_ids: Set[str]) -> Dict:
        X_rows, gid_rows, fams, orf_list = [], [], [], []
        k_rows, n_rows, ds_rows, de_rows = [], [], [], []
        n_masked_sites = 0
        n_total_candidates = 0
        for oi in range(len(orf_ids)):
            oid = str(orf_ids[oi])
            if oid not in target_ids:
                continue
            nc = int(n_cods[oi])
            lo, hi = 15, nc - 5
            if hi <= lo:
                continue
            cods = cat_codons[int(cod_off[oi]) : int(cod_off[oi + 1])]
            b_nt = int(nt_off[oi]) + pad
            # First base of codon p is at b_nt + 3*p; sum the 3 bases [0, 1, 2] of already-shifted track
            k_orf = track_treat[b_nt : b_nt + 3 * nc].reshape(nc, 3).sum(axis=1)
            c_orf = track_ctrl[b_nt : b_nt + 3 * nc].reshape(nc, 3).sum(axis=1)
            tot_orf = k_orf + c_orf

            keep = np.zeros(nc, dtype=bool)
            keep[lo:hi] = tot_orf[lo:hi] >= min_tot_reads
            n_total_candidates += int(np.sum(keep[lo:hi]))

            if pause_tuples:
                aa_orf = CODON_TO_AA[cods]
                q_lo, q_hi = queue_mask_range
                # Find every interior/coding pause site (pos >= 3) matching E-P-A (-2,-1,0) pause motif
                is_pause = np.zeros(nc, dtype=bool)
                for p in range(2, nc):
                    if (int(aa_orf[p - 2]), int(aa_orf[p - 1]), int(aa_orf[p])) in pause_tuples:
                        is_pause[p] = True
                for p in np.flatnonzero(is_pause):
                    m_start = max(lo, int(p) - q_hi)
                    m_end = min(hi, int(p) - q_lo + 1)
                    if m_end > m_start:
                        n_masked_sites += int(np.sum(keep[m_start:m_end]))
                        keep[m_start:m_end] = False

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
            "n_sites_masked_queue": int(n_masked_sites),
            "n_sites_before_queue_mask": int(n_total_candidates),
        }

    tr = extract_subset(train_orfs_set)
    te_prim = extract_subset(eval_primary_set)
    aa7_mask = np.array([oid in eval_aa7_set for oid in te_prim["orf_ids"]], dtype=bool)
    return {"train": tr, "eval_primary": te_prim, "eval_aa7_mask": aa7_mask}


def evaluate_fit_and_bootstrap(
    ds: Dict,
    use_pos: bool = True,
    ridge_o2_grid: Sequence[float] = (50.0, 200.0, 800.0, 3200.0),
    ridge_tri2_grid: Sequence[float] = (12.5, 50.0, 200.0, 800.0),
    n_folds: int = 5,
    fixed_penalties: Optional[Tuple[float, float]] = None,
    n_boot: int = 2000,
) -> Tuple[RiboTriadModel, Dict]:
    """Fit (via fit_cv or fixed penalties) on train genes and score VAULT_FINAL primary + aa7."""
    tr = ds["train"]
    te = ds["eval_primary"]
    aa7_mask = ds["eval_aa7_mask"]

    pos_tr = (tr["ds"], tr["de"]) if use_pos else None
    pos_te = (te["ds"], te["de"]) if use_pos else None

    if fixed_penalties is not None:
        r2, r3 = fixed_penalties
        model = RiboTriadModel(RiboTriadConfig(ridge_o2=r2, ridge_tri2=r3, init_max_iter=1500)).fit(
            tr["X"], tr["k"], tr["n"], tr["gid"], pos_coords=pos_tr
        )
        model.cv_scores_ = {"ridge_o2": float(r2), "ridge_tri2": float(r3), "mode": "reused_all_calibrated"}
    else:
        model = RiboTriadModel(RiboTriadConfig(init_max_iter=1500)).fit_cv(
            tr["X"], tr["k"], tr["n"], tr["gid"],
            family_id={g: tr["fams"][g] for g in range(len(tr["orf_ids"]))},
            pos_coords=pos_tr,
            ridge_o2_grid=ridge_o2_grid,
            ridge_tri2_grid=ridge_tri2_grid,
            n_folds=n_folds,
            seed=202606,
        )

    scores = {}
    qll_by_lvl = {}
    for lvl in ("o1", "all_pairs", "ribotriad"):
        sc = model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level=lvl, pos_coords=pos_te)
        qll_by_lvl[lvl] = sc["gene_qll"]
        scores[lvl] = {
            "total_qll": round(sc["total_qll"], 2),
            "deviance_explained": round(sc["deviance_explained"], 5),
            "gene_pearson_r_median": round(sc["gene_pearson_r_median"], 5),
            "gene_pearson_r_weighted": round(sc["gene_pearson_r_weighted"], 5),
            "n_corr_genes": sc["n_corr_genes"],
        }

    # AA7 deviance & per-gene r directly on AA7 subset
    aa7_site_mask = aa7_mask[te["gid"]]
    pos_aa7 = (te["ds"][aa7_site_mask], te["de"][aa7_site_mask]) if use_pos else None
    sc_aa7_o3 = model.score_heldout(
        te["X"][aa7_site_mask], te["k"][aa7_site_mask], te["n"][aa7_site_mask],
        te["gid"][aa7_site_mask], level="ribotriad", pos_coords=pos_aa7,
    )
    scores["aa7_ribotriad"] = {
        "total_qll": round(sc_aa7_o3["total_qll"], 2),
        "deviance_explained": round(sc_aa7_o3["deviance_explained"], 5),
        "gene_pearson_r_median": round(sc_aa7_o3["gene_pearson_r_median"], 5),
        "gene_pearson_r_weighted": round(sc_aa7_o3["gene_pearson_r_weighted"], 5),
        "n_corr_genes": sc_aa7_o3["n_corr_genes"],
    }

    boot_prim = bootstrap_family_contrasts(qll_by_lvl, te["fams"], CONTRASTS, n_boot=n_boot, seed=202606)
    boot_aa7 = bootstrap_family_contrasts(
        qll_by_lvl, te["fams"], CONTRASTS, gene_keep_mask=aa7_mask, n_boot=n_boot, seed=202606
    )

    summary = {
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
    }
    return model, summary


def auroc_and_mwu(pos_vals: List[float], neg_vals: List[float]) -> Dict:
    """Compute exact Mann-Whitney U p-value and AUROC comparing positive vs negative scores."""
    if not pos_vals or not neg_vals:
        return {"n_pos": len(pos_vals), "n_neg": len(neg_vals), "auroc": None, "mwu_p": None}
    u_stat, p_val = mannwhitneyu(pos_vals, neg_vals, alternative="greater")
    auroc = float(u_stat / (len(pos_vals) * len(neg_vals)))
    return {
        "n_pos": len(pos_vals),
        "n_neg": len(neg_vals),
        "pos_mean": round(float(np.mean(pos_vals)), 4),
        "neg_mean": round(float(np.mean(neg_vals)), 4),
        "auroc": round(auroc, 4),
        "mwu_p": float(f"{p_val:.4e}"),
    }


def main() -> None:
    t0 = time.time()
    orf_info, counts = load_cached_orfs_and_counts()
    qc_data = json.loads(QC_PATH.read_text(encoding="utf-8"))
    paralog_data = json.loads(PARALOG_PATH.read_text(encoding="utf-8"))
    purge_data = json.loads(PURGE_PATH.read_text(encoding="utf-8"))
    bench_data = json.loads(BENCH_PATH.read_text(encoding="utf-8"))["benchmarks"]

    # Family map across DEV + VAL_DEV + VAULT_FINAL
    fam_map: Dict[str, str] = {oid: rec["family_id"] for oid, rec in paralog_data["orfs"].items()}
    for oid, rec in purge_data["vault_final_orfs"].items():
        fam_map[oid] = rec["family_id"]

    orf_ids = orf_info["orf_id"]
    splits = orf_info["split"]
    train_set = {str(orf_ids[i]) for i in range(len(orf_ids)) if splits[i] in ("DEV", "VAL_DEV")}
    eval_primary_set = {
        oid for oid, rec in purge_data["vault_final_orfs"].items()
        if not rec["vault_final_paralog_purged"]
    }
    eval_aa7_set = {
        oid for oid, rec in purge_data["vault_final_orfs"].items()
        if not rec["aa7mer_ge_020_purged"]
    }

    # 1. Read-length distribution shift (20-22 vs 27-30) across WT and eIF5Ad samples
    len_shift = {}
    for lbl, s_rec in qc_data["samples"].items():
        h = {int(k): int(v) for k, v in s_rec["len_hist_sense_cds"].items()}
        tot = max(sum(h.values()), 1)
        s_20_22 = sum(h.get(L, 0) for L in (20, 21, 22))
        s_27_30 = sum(h.get(L, 0) for L in (27, 28, 29, 30))
        len_shift[lbl] = {
            "total_sense_cds_reads": tot,
            "frac_20_22": round(s_20_22 / tot, 4),
            "frac_27_30": round(s_27_30 / tot, 4),
            "ratio_short_to_long": round(s_20_22 / max(s_27_30, 1), 4),
        }

    # 2. Strict DEV-only offset calibration (18-35 nt, 3'-end vs 5'-end periodicity)
    dev_cal = calibrate_per_length_offsets_on_dev(orf_info, counts)
    # Build track length maps: primary uses DEV-calibrated 3'-end periodic lengths
    off_all_3p: Dict[int, Tuple[str, int]] = {
        int(L): ("3p", int(delta)) for L, delta in dev_cal["periodic_3p_offsets"].items()
    }
    off_long = {L: v for L, v in off_all_3p.items() if 27 <= L <= 30}
    # For 20-22 nt short footprints, use DEV stop-calibrated 3'-end open-A-site offsets (+4/+5)
    off_short = {
        L: ("3p", int(dev_cal["per_length"][L]["3p_calibrated_delta_nt"]))
        for L in (20, 21, 22)
    }

    # 3. Test A: Footprint-length stratification & replicate negative controls
    print("[P2.1] Running Test A: all_calibrated (5-fold CV)...", flush=True)
    ds_all = extract_dataset_for_offsets(
        orf_info, counts, off_all_3p, train_set, eval_primary_set, eval_aa7_set,
        fam_map, ("eIF5Ad1HS", "eIF5Ad2HS"), ("WT1HS", "WT2HS"), min_tot_reads=20,
    )
    model_all, res_all = evaluate_fit_and_bootstrap(ds_all, use_pos=True, n_folds=5)
    best_pens = (float(model_all.config.ridge_o2), float(model_all.config.ridge_tri2))
    print(f"[P2.1]   all_calibrated CV={best_pens}, o3_vs_o2 dLL={res_all['contrasts_primary']['o3_vs_o2']['dLL']}", flush=True)

    ds_long = extract_dataset_for_offsets(
        orf_info, counts, off_long, train_set, eval_primary_set, eval_aa7_set,
        fam_map, ("eIF5Ad1HS", "eIF5Ad2HS"), ("WT1HS", "WT2HS"), min_tot_reads=20,
    )
    _, res_long = evaluate_fit_and_bootstrap(ds_long, use_pos=True, n_folds=3)
    print(f"[P2.1]   long_27_30 o3_vs_o2 dLL={res_long['contrasts_primary']['o3_vs_o2']['dLL']}", flush=True)

    ds_short = extract_dataset_for_offsets(
        orf_info, counts, off_short, train_set, eval_primary_set, eval_aa7_set,
        fam_map, ("eIF5Ad1HS", "eIF5Ad2HS"), ("WT1HS", "WT2HS"), min_tot_reads=10,
    )
    _, res_short = evaluate_fit_and_bootstrap(ds_short, use_pos=True, n_folds=3)
    print(f"[P2.1]   short_20_22 o3_vs_o2 dLL={res_short['contrasts_primary']['o3_vs_o2']['dLL']}", flush=True)

    ds_wt_null = extract_dataset_for_offsets(
        orf_info, counts, off_all_3p, train_set, eval_primary_set, eval_aa7_set,
        fam_map, ("WT1HS",), ("WT2HS",), min_tot_reads=10,
    )
    _, res_wt_null = evaluate_fit_and_bootstrap(ds_wt_null, use_pos=True, n_folds=3)
    print(f"[P2.1]   wt_rep_null o3_vs_o2 dLL={res_wt_null['contrasts_primary']['o3_vs_o2']['dLL']}", flush=True)

    ds_ko_null = extract_dataset_for_offsets(
        orf_info, counts, off_all_3p, train_set, eval_primary_set, eval_aa7_set,
        fam_map, ("eIF5Ad1HS",), ("eIF5Ad2HS",), min_tot_reads=10,
    )
    _, res_ko_null = evaluate_fit_and_bootstrap(ds_ko_null, use_pos=True, n_folds=3)
    print(f"[P2.1]   ko_rep_null o3_vs_o2 dLL={res_ko_null['contrasts_primary']['o3_vs_o2']['dLL']}", flush=True)
    print("[P2.1] Test A complete; running Test B (position ablation) & Test C (queue masking)...", flush=True)

    # 4. Test B: Position-basis ablation (no_pos vs pos_coords at both own rho_hat and matched rho_hat)
    model_nopos, res_nopos = evaluate_fit_and_bootstrap(ds_all, use_pos=False, fixed_penalties=best_pens)
    te_all = ds_all["eval_primary"]
    matched_nopos = eval_heldout_qll(
        model_nopos.predict_offset(te_all["X"], level="ribotriad"),
        te_all["k"], te_all["n"], te_all["gid"], rho_hat=model_all.rho_hat_,
    )
    matched_pos = eval_heldout_qll(
        model_all.predict_offset(te_all["X"], level="ribotriad", pos_coords=(te_all["ds"], te_all["de"])),
        te_all["k"], te_all["n"], te_all["gid"], rho_hat=model_all.rho_hat_,
    )
    boot_pos_vs_nopos = bootstrap_family_contrasts(
        {"pos": matched_pos["gene_qll"], "nopos": matched_nopos["gene_qll"]},
        te_all["fams"],
        [("pos_vs_nopos_matched_rho", "pos", "nopos")],
        n_boot=2000,
        seed=202606,
    )

    # 5. Test C: Anti-circular upstream queue masking (top-50 DEV+VAL_DEV motifs + external Pelechano/Schuller in vitro)
    train_epa_all = model_all.motif_effect_table(triad="epa", sort_by="total", top_k=8000)
    train_pos_top50 = [
        r["motif"] for r in train_epa_all if float(r["shrunken_total_log_odds"]) > 0
    ][:50]
    ext_pause_motifs = (
        set(train_pos_top50)
        | set(bench_data["pelechano_2017_5pseq_named"]["stalling_positive"])
        | set(bench_data["schuller_2017_in_vitro_tripeptides"]["stalling_positive"])
    )

    ds_q_7_13 = extract_dataset_for_offsets(
        orf_info, counts, off_all_3p, train_set, eval_primary_set, eval_aa7_set,
        fam_map, ("eIF5Ad1HS", "eIF5Ad2HS"), ("WT1HS", "WT2HS"), min_tot_reads=20,
        queue_pause_motifs=ext_pause_motifs, queue_mask_range=(7, 13),
    )
    _, res_q_7_13 = evaluate_fit_and_bootstrap(ds_q_7_13, use_pos=True, fixed_penalties=best_pens)
    res_q_7_13["n_train_sites_masked_queue"] = ds_q_7_13["train"]["n_sites_masked_queue"]
    res_q_7_13["n_eval_sites_masked_queue"] = ds_q_7_13["eval_primary"]["n_sites_masked_queue"]

    ds_q_5_15 = extract_dataset_for_offsets(
        orf_info, counts, off_all_3p, train_set, eval_primary_set, eval_aa7_set,
        fam_map, ("eIF5Ad1HS", "eIF5Ad2HS"), ("WT1HS", "WT2HS"), min_tot_reads=20,
        queue_pause_motifs=ext_pause_motifs, queue_mask_range=(5, 15),
    )
    _, res_q_5_15 = evaluate_fit_and_bootstrap(ds_q_5_15, use_pos=True, fixed_penalties=best_pens)
    res_q_5_15["n_train_sites_masked_queue"] = ds_q_5_15["train"]["n_sites_masked_queue"]
    res_q_5_15["n_eval_sites_masked_queue"] = ds_q_5_15["eval_primary"]["n_sites_masked_queue"]

    print("[P2.1] Running Test D: 16-point 2D penalty-sweep stability audit...", flush=True)

    # 6. Test D: 16-point 2D penalty-sweep stability audit (warm-started once per r2, descending r3)
    sweep_grid_rows = []
    sweep_tot_vecs: List[np.ndarray] = []
    sweep_o3_vecs: List[np.ndarray] = []
    common_labels: Optional[List[str]] = None
    tr_all = ds_all["train"]
    cfg_d = model_all.config
    gid_tr_all, u_tr_all = _index_groups(tr_all["gid"])
    ng_tr_all = len(u_tr_all)
    Xa_tr_all = CODON_TO_AA[tr_all["X"]]
    Xa_te_all = CODON_TO_AA[te_all["X"]]

    Z1_tr = sparse.hstack(
        [model_all.o1_encoder_.transform(tr_all["X"]), make_position_basis(tr_all["ds"], tr_all["de"])],
        format="csr",
    )
    Z1_te = sparse.hstack(
        [model_all.o1_encoder_.transform(te_all["X"]), make_position_basis(te_all["ds"], te_all["de"])],
        format="csr",
    )
    D21_tr = model_all.pair_encoder_.transform(Xa_tr_all)
    D21_te = model_all.pair_encoder_.transform(Xa_te_all)
    D3_tr = model_all.triad_encoder_.transform(Xa_tr_all)
    D3_te = model_all.triad_encoder_.transform(Xa_te_all)
    Z_d21_tr = sparse.hstack([Z1_tr, D21_tr], format="csr")
    Z_d21_te = sparse.hstack([Z1_te, D21_te], format="csr")
    Z_tri2_tr = sparse.hstack([Z_d21_tr, D3_tr], format="csr")
    Z_tri2_te = sparse.hstack([Z_d21_te, D3_te], format="csr")

    r1_d = np.concatenate([np.full(model_all.p_o1_, cfg_d.ridge_o1), np.full(model_all.p_pos_, cfg_d.ridge_pos)])
    r_init_d = np.concatenate([np.full(model_all.p_o1_, cfg_d.init_ridge), np.full(model_all.p_pos_, cfg_d.ridge_pos)])
    m_init_d = fit_cond_binomial_lbfgs(
        Z1_tr, tr_all["k"], tr_all["n"], gid_tr_all, ng_tr_all, np.minimum(tr_all["n"], cfg_d.init_cap),
        ridge_vec=r_init_d, max_iter=cfg_d.init_max_iter, alpha_ridge=cfg_d.alpha_ridge,
    )
    w_tr_d, rho_d = estimate_qb_weights(tr_all["k"], tr_all["n"], m_init_d["p"])
    m_o1_d = fit_cond_binomial_lbfgs(
        Z1_tr, tr_all["k"], tr_all["n"], gid_tr_all, ng_tr_all, w_tr_d,
        ridge_vec=r1_d, max_iter=cfg_d.max_iter, alpha_ridge=cfg_d.alpha_ridge,
        init_alpha=m_init_d["alpha_g"], init_beta=m_init_d["beta"],
    )

    m_view = copy.copy(model_all)
    cur_a2 = m_o1_d["alpha_g"]
    cur_b2 = np.concatenate([m_o1_d["beta"], np.zeros(model_all.p_pairs_, dtype=np.float64)])
    for r2 in (3200.0, 800.0, 200.0, 50.0):
        r_d21 = np.concatenate([r1_d, np.full(model_all.p_pairs_, r2)])
        m_d21_d = fit_cond_binomial_lbfgs(
            Z_d21_tr, tr_all["k"], tr_all["n"], gid_tr_all, ng_tr_all, w_tr_d,
            ridge_vec=r_d21, max_iter=cfg_d.max_iter, alpha_ridge=cfg_d.alpha_ridge,
            init_alpha=cur_a2, init_beta=cur_b2,
        )
        cur_a2, cur_b2 = m_d21_d["alpha_g"], m_d21_d["beta"]
        sc2 = eval_heldout_qll(Z_d21_te.dot(cur_b2), te_all["k"], te_all["n"], te_all["gid"], rho_hat=rho_d)

        cur_a3 = cur_a2
        cur_b3 = np.concatenate([cur_b2, np.zeros(model_all.p_tri2_, dtype=np.float64)])
        for r3 in (800.0, 200.0, 50.0, 12.5):
            r_tri2 = np.concatenate([r_d21, np.full(model_all.p_tri2_, r3)])
            m_tri2_d = fit_cond_binomial_lbfgs(
                Z_tri2_tr, tr_all["k"], tr_all["n"], gid_tr_all, ng_tr_all, w_tr_d,
                ridge_vec=r_tri2, max_iter=cfg_d.max_iter, alpha_ridge=cfg_d.alpha_ridge,
                init_alpha=cur_a3, init_beta=cur_b3,
            )
            cur_a3, cur_b3 = m_tri2_d["alpha_g"], m_tri2_d["beta"]
            sc3 = eval_heldout_qll(Z_tri2_te.dot(cur_b3), te_all["k"], te_all["n"], te_all["gid"], rho_hat=rho_d)
            m_view.beta_ribotriad_ = cur_b3
            tbl_g = m_view.motif_effect_table(triad="epa", sort_by="total", top_k=10000)
            by_lbl = {r["motif"]: r for r in tbl_g}
            if common_labels is None:
                common_labels = sorted(by_lbl.keys())
            sweep_tot_vecs.append(np.array([float(by_lbl[lbl]["shrunken_total_log_odds"]) for lbl in common_labels]))
            sweep_o3_vecs.append(np.array([float(by_lbl[lbl]["shrunken_o3_residual"]) for lbl in common_labels]))
            sweep_grid_rows.append({
                "ridge_o2": r2,
                "ridge_tri2": r3,
                "o3_vs_o2_dLL": round(sc3["total_qll"] - sc2["total_qll"], 2),
                "deviance_explained_o3": round(sc3["deviance_explained"], 5),
                "gene_pearson_r_median_o3": round(sc3["gene_pearson_r_median"], 5),
                "l2_norm_o3_block": round(float(np.linalg.norm(cur_b3[model_all.p_o1_ + model_all.p_pos_ + model_all.p_pairs_ :])), 3),
                "lbfgs_success": bool(m_tri2_d["success"]),
            })

    sweep_grid_rows.sort(key=lambda r: (r["ridge_o2"], r["ridge_tri2"]))
    tot_rhos = [float(spearmanr(sweep_tot_vecs[i], sweep_tot_vecs[j]).statistic) for i, j in combinations(range(len(sweep_tot_vecs)), 2)]
    o3_rhos = [float(spearmanr(sweep_o3_vecs[i], sweep_o3_vecs[j]).statistic) for i, j in combinations(range(len(sweep_o3_vecs)), 2)]
    penalty_sweep = {
        "grid_results": sweep_grid_rows,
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

    # 7. Test E: Training-locked total motif table + unshrunken held-out refit + literature benchmark
    curated_lit = [
        "P-P-P", "P-D-I", "D-D-I", "F-F-F",
        "D-P-P", "P-P-D", "P-P-G", "G-P-P", "A-P-P", "E-P-P", "L-P-P",
        "P-P-Q", "P-P-R", "P-P-W", "P-P-N",
        "D-V-G", "D-D-G", "G-G-T", "R-D-K",
        "D-D-P", "R-Y-K", "P-I-Y",
        "S-K-E", "S-N-E", "S-P-E", "S-R-E",
    ]
    train_prox_all = model_all.motif_effect_table(triad="proximal", sort_by="total", top_k=8000)
    epa_map = {r["motif"]: r for r in train_epa_all}
    prox_map = {r["motif"]: r for r in train_prox_all}

    def build_training_locked_list(top_rows: List[Dict], extra: List[str], n_top: int = 25) -> List[str]:
        ordered: List[str] = []
        seen = set()
        for r in top_rows[:n_top]:
            m = str(r["motif"])
            if m not in seen:
                ordered.append(m)
                seen.add(m)
        for m in extra:
            if m not in seen:
                ordered.append(m)
                seen.add(m)
        return ordered

    epa_panel = build_training_locked_list(train_epa_all, curated_lit, n_top=25)
    prox_panel = build_training_locked_list(train_prox_all, curated_lit, n_top=25)
    te_fams = {g: te_all["fams"][g] for g in range(len(te_all["orf_ids"]))}

    print("[P2.1] Running Test E: unshrunken held-out refits (n_boot=200)...", flush=True)
    epa_refit = model_all.refit_motifs_heldout(
        epa_panel, te_all["X"], te_all["k"], te_all["n"], te_all["gid"],
        family_id=te_fams, triad="epa", pos_coords=(te_all["ds"], te_all["de"]),
        n_boot=200, max_dropped_frac=0.05, seed=202606,
    )
    prox_refit = model_all.refit_motifs_heldout(
        prox_panel, te_all["X"], te_all["k"], te_all["n"], te_all["gid"],
        family_id=te_fams, triad="proximal", pos_coords=(te_all["ds"], te_all["de"]),
        n_boot=200, max_dropped_frac=0.05, seed=202607,
    )

    def split_reliable_table(refit_rows: List[Dict], shrunk_src: Dict[str, Dict]) -> Tuple[List[Dict], List[Dict]]:
        primary_rows, excluded_rows = [], []
        for row in refit_rows:
            m = row["motif"]
            sh = shrunk_src.get(m, {})
            merged = {
                **row,
                "train_shrunken_total_log_odds": sh.get("shrunken_total_log_odds"),
                "train_shrunken_o1_aa_mean": sh.get("shrunken_o1_aa_mean"),
                "train_shrunken_o2_pair_sum": sh.get("shrunken_o2_pair_sum"),
                "train_shrunken_o3_residual": sh.get("shrunken_o3_residual"),
            }
            if row["boot_ci_reliable"] and row["n_contrast_genes"] >= 10:
                primary_rows.append(merged)
            else:
                excluded_rows.append(merged)
        return primary_rows, excluded_rows

    epa_primary, epa_excluded = split_reliable_table(epa_refit, epa_map)
    prox_primary, prox_excluded = split_reliable_table(prox_refit, prox_map)

    # Evaluate training-ranked total vs O3 scores against Schuller & Pelechano motif benchmarks
    # Max across (-2,-1,0) and (-3,-2,-1) window per tripeptide (since stalling tripeptides act at E-P-A or P-E-exit)
    max_tot_by_m: Dict[str, float] = {}
    max_o3_by_m: Dict[str, float] = {}
    for m_dict in (epa_map, prox_map):
        for m, r in m_dict.items():
            t_val = float(r["shrunken_total_log_odds"])
            o3_val = float(r["shrunken_o3_residual"])
            if m not in max_tot_by_m or t_val > max_tot_by_m[m]:
                max_tot_by_m[m] = t_val
            if m not in max_o3_by_m or o3_val > max_o3_by_m[m]:
                max_o3_by_m[m] = o3_val

    all_bg_tot = list(max_tot_by_m.values())
    all_bg_o3 = list(max_o3_by_m.values())

    def score_benchmark(pos_motifs: List[str], neg_motifs: Optional[List[str]] = None) -> Dict:
        p_tot = [max_tot_by_m[m] for m in pos_motifs if m in max_tot_by_m]
        p_o3 = [max_o3_by_m[m] for m in pos_motifs if m in max_o3_by_m]
        if neg_motifs is None:
            pos_set = set(pos_motifs)
            n_tot = [v for m, v in max_tot_by_m.items() if m not in pos_set]
            n_o3 = [v for m, v in max_o3_by_m.items() if m not in pos_set]
        else:
            n_tot = [max_tot_by_m[m] for m in neg_motifs if m in max_tot_by_m]
            n_o3 = [max_o3_by_m[m] for m in neg_motifs if m in max_o3_by_m]
        return {
            "total_effect_vs_ctrl": auroc_and_mwu(p_tot, n_tot),
            "o3_residual_vs_ctrl": auroc_and_mwu(p_o3, n_o3),
            "per_motif_shrunken_scores": {
                m: {"total_log_odds": max_tot_by_m.get(m), "o3_residual": max_o3_by_m.get(m)}
                for m in pos_motifs + (neg_motifs or [])
            },
        }

    # Dipeptide pair weights in (-1, 0) [P-A] and (-2, -1) [E-P]
    p_start = model_all.p_o1_ + model_all.p_pos_
    p_end = p_start + model_all.p_pairs_
    pair_epa_max: Dict[str, float] = {}
    for lbl, w in zip(model_all.pair_encoder_.labels_, model_all.beta_ribotriad_[p_start:p_end]):
        pos_s, dp = lbl.split(":")
        if pos_s in ("(-1,0)", "(-2,-1)"):
            if dp not in pair_epa_max or float(w) > pair_epa_max[dp]:
                pair_epa_max[dp] = float(w)
    di_pos = [pair_epa_max[d] for d in bench_data["schuller_2017_in_vitro_dipeptides"]["stalling_positive"] if d in pair_epa_max]
    di_neg = [pair_epa_max[d] for d in bench_data["schuller_2017_in_vitro_dipeptides"]["non_stalling_control"] if d in pair_epa_max]

    lit_eval = {
        "pelechano_2017_5pseq_vs_bg": score_benchmark(bench_data["pelechano_2017_5pseq_named"]["stalling_positive"], None),
        "pelechano_2017_5pseq_vs_sxe_ctrl": score_benchmark(
            bench_data["pelechano_2017_5pseq_named"]["stalling_positive"],
            bench_data["pelechano_2017_5pseq_named"]["wt_higher_control"],
        ),
        "schuller_2017_in_vitro_tripeptides_vs_bg": score_benchmark(
            bench_data["schuller_2017_in_vitro_tripeptides"]["stalling_positive"], None
        ),
        "schuller_2017_in_vitro_dipeptides_vs_ctrl": {
            **auroc_and_mwu(di_pos, di_neg),
            "per_dipeptide_max_pa_ep_weight": {
                d: round(pair_epa_max[d], 4)
                for d in bench_data["schuller_2017_in_vitro_dipeptides"]["stalling_positive"]
                + bench_data["schuller_2017_in_vitro_dipeptides"]["non_stalling_control"]
                if d in pair_epa_max
            },
        },
        "schuller_2017_in_vivo_named_internal_consistency_only": score_benchmark(
            bench_data["schuller_2017_in_vivo_named"]["stalling_positive"], None
        ),
    }

    payload = {
        "status": "NON_CONFIRMATORY_TECHNICAL_ILLUSTRATION",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "note": "All GSE89704 v1.0 analyses are non-confirmatory development/illustration because VAULT_FINAL was unsealed under v0.6.",
        "read_length_shift": len_shift,
        "dev_offset_calibration": dev_cal,
        "test_a_length_stratification_and_nulls": {
            "all_calibrated_lengths": sorted(off_all_3p.keys()),
            "all_calibrated": res_all,
            "long_27_30_lengths": sorted(off_long.keys()),
            "long_27_30": res_long,
            "short_20_22_offsets": {str(k): list(v) for k, v in off_short.items()},
            "short_20_22_min10": res_short,
            "neg_ctrl_WT1_vs_WT2_min10": res_wt_null,
            "neg_ctrl_eIF5Ad1_vs_eIF5Ad2_min10": res_ko_null,
        },
        "test_b_position_basis_ablation": {
            "with_abs_start_stop_pos": res_all,
            "without_pos": res_nopos,
            "matched_rho_hat_comparison": {
                "common_rho_hat": round(model_all.rho_hat_, 5),
                "pos_deviance_explained": round(matched_pos["deviance_explained"], 5),
                "nopos_deviance_explained": round(matched_nopos["deviance_explained"], 5),
                "pos_gene_pearson_r_median": round(matched_pos["gene_pearson_r_median"], 5),
                "nopos_gene_pearson_r_median": round(matched_nopos["gene_pearson_r_median"], 5),
                "bootstrap": boot_pos_vs_nopos,
            },
        },
        "test_c_anticircular_queue_masking": {
            "n_pause_motifs_from_train_plus_external": len(ext_pause_motifs),
            "mask_upstream_7_to_13": res_q_7_13,
            "mask_upstream_5_to_15": res_q_5_15,
        },
        "test_d_penalty_sweep_stability": penalty_sweep,
        "test_e_primary_motif_tables_and_literature": {
            "epa_primary_table": epa_primary,
            "epa_excluded_sparse": epa_excluded,
            "proximal_primary_table": prox_primary,
            "proximal_excluded_sparse": prox_excluded,
            "literature_benchmarks": lit_eval,
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }

    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"GSE89704 P2.1 technical illustration suite complete in {payload['elapsed_sec']:.1f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
