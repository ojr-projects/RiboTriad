#!/usr/bin/env python3
"""Confirmatory Analysis of GSE115162 Yeast 3-AT Specificity Control (P2.3b).

Follows locked splits/V10_EXTERNAL_PREREGISTRATION.md Section 5.4:
  - Strict within-protocol separation:
      * PRIMARY arm:   GSE115161 (CHX+TIG: 3AT_CHXTIG_1/2 vs WT_CHXTIG_1/2/4; neg ctrl WT_CHXTIG_1 vs 2)
      * SECONDARY arm: GSE115160 (CHX:     3AT_CHX_1/2 vs WT_CHX_1/2;         neg ctrl WT_CHX_1 vs 2)
  - Strict DEV-only per-length 3'-end A-site calibration per arm (L >= 19).
  - Pre-registered Order-1 Histidine A-site specificity readout:
      * Massive O1_vs_null gain driven by A-site Histidine codons CAT and CAC (rank #1/#2).
      * Incremental Order-3 ratio dLL(ribotriad - all_pairs) / dLL(o1 - null) < 0.05
        and/or Order-3 95% CI_lo <= 0.
  - Exports full training-locked EPA total motif log-odds from primary CHX+TIG arm for H_novel.

Writes:
  results/v10_gse115162_confirmatory.json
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
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import mannwhitneyu, spearmanr

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
SCRIPTS_DIR = REPO_ROOT / "scripts"
for p in (SRC_DIR, SCRIPTS_DIR):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from ribotriad import (  # noqa: E402
    AA_20,
    CODON_TO_AA,
    RiboTriadConfig,
    RiboTriadModel,
    bootstrap_family_contrasts,
    eval_heldout_qll,
)
from ribotriad.model import make_position_basis  # noqa: E402

CACHE_DIR = REPO_ROOT / "scratch" / "v10_cache" / "gse115162"
SPLITS_DIR = REPO_ROOT / "splits"
OUT_JSON = REPO_ROOT / "results" / "v10_gse115162_confirmatory.json"

CONTRASTS = [
    ("o1_vs_null", "o1", "null"),
    ("o2_vs_o1", "all_pairs", "o1"),
    ("o3_vs_o2", "ribotriad", "all_pairs"),
    ("ribotriad_vs_o1", "ribotriad", "o1"),
]


def load_cache(sample_names: Sequence[str]) -> Tuple[Dict, Dict[str, Tuple[sparse.csc_matrix, sparse.csc_matrix]]]:
    meta = np.load(CACHE_DIR / "orfs_meta.npz", allow_pickle=False)
    orf_info = {k: meta[k] for k in meta.files}
    counts = {}
    for lbl in sample_names:
        m3 = sparse.load_npz(CACHE_DIR / f"{lbl}_3p.npz").tocsc()
        m5 = sparse.load_npz(CACHE_DIR / f"{lbl}_5p.npz").tocsc()
        counts[lbl] = (m3, m5)
    return orf_info, counts


def calibrate_dev_offsets(
    orf_info: Dict,
    counts: Dict[str, Tuple[sparse.csc_matrix, sparse.csc_matrix]],
    sample_names: Sequence[str],
) -> Dict:
    """Strict DEV-only per-length 3'-end A-site offset calibration (L >= 19)."""
    splits = orf_info["split"]
    offsets = orf_info["offset"]
    seq_lens = orf_info["seq_len"]
    pad = int(orf_info["pad_nt"][0])
    l_min = int(orf_info["len_min"][0])
    l_max = int(orf_info["len_max"][0])
    n_lens = l_max - l_min + 1

    agg_3p = None
    for lbl in sample_names:
        m3 = counts[lbl][0].toarray()
        agg_3p = m3.astype(np.int64) if agg_3p is None else (agg_3p + m3)
    assert agg_3p is not None

    stop_3 = np.zeros((45, n_lens), dtype=np.int64)  # d_stop in -20..+24
    start_3 = np.zeros((50, n_lens), dtype=np.int64)  # d_start in -20..+29
    frame_3 = np.zeros((3, n_lens), dtype=np.int64)

    for oi in range(len(splits)):
        if str(splits[oi]) != "DEV":
            continue
        base = int(offsets[oi])
        slen = int(seq_lens[oi])
        ec = base + pad + slen - 3
        stop_3 += agg_3p[ec - 20 : ec + 25]
        start_3 += agg_3p[base + pad - 20 : base + pad + 30]
        body_lo = base + pad + 45
        body_len = ((slen - 18 - 45) // 3) * 3
        if body_len >= 30:
            frame_3 += agg_3p[body_lo : body_lo + body_len].reshape(-1, 3, n_lens).sum(axis=0)

    per_len = {}
    periodic_3p: Dict[int, int] = {}
    for L in range(l_min, l_max + 1):
        li = L - l_min
        f3 = frame_3[:, li]
        tot3 = int(np.sum(f3))
        dom3 = int(np.argmax(f3))
        per3 = float(f3[dom3] / max(tot3, 1))
        stop_pk_post = int(np.argmax(stop_3[22:38, li])) + 2  # +2..+17 relative to stop codon first base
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
            "3p_start_asite_est_nt": onset3 - 3 if onset3 >= 0 else None,
            "3p_calibrated_delta_nt": int(delta3),
        }
        if L >= 19 and tot3 >= 25000 and per3 >= 0.50 and 3 <= delta3 <= 16:
            periodic_3p[L] = int(delta3)

    return {"per_length": per_len, "periodic_3p_offsets": periodic_3p}


def extract_dataset(
    orf_info: Dict,
    counts: Dict[str, Tuple[sparse.csc_matrix, sparse.csc_matrix]],
    periodic_3p: Dict[int, int],
    train_set: Set[str],
    eval_primary_set: Set[str],
    eval_aa7_set: Set[str],
    fam_map: Dict[str, str],
    treat_labels: Sequence[str],
    ctrl_labels: Sequence[str],
    min_tot_reads: int = 20,
) -> Dict:
    orf_ids = orf_info["orf_id"]
    n_cods = orf_info["n_codons"]
    offsets = orf_info["offset"]
    cat_codons = orf_info["codons_concat"]
    cod_off = orf_info["codon_offsets"]
    pad = int(orf_info["pad_nt"][0])
    l_min = int(orf_info["len_min"][0])

    def build_sample_track(lbl: str) -> np.ndarray:
        m3 = counts[lbl][0]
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
            raise AssertionError(f"Track conservation violated for {lbl}")
        return acc

    t_tracks = [build_sample_track(lbl) for lbl in treat_labels]
    c_tracks = [build_sample_track(lbl) for lbl in ctrl_labels]
    track_treat = sum(t_tracks[1:], t_tracks[0])
    track_ctrl = sum(c_tracks[1:], c_tracks[0])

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
    return {"train": tr, "eval_primary": te_prim, "eval_aa7_mask": aa7_mask}


def asite_histidine_specificity(model: RiboTriadModel, ds: Dict, n_boot: int = 200) -> Dict:
    """Extract A-site (pos0) O1 codon weights + unshrunken held-out CAT/CAC refit."""
    from ribotriad.encoding import CODONS_61, CODON_TABLE

    o1_labels = model.o1_encoder_.labels_
    o1_betas = model.beta_o1_[: model.p_o1_]
    lbl_to_w = dict(zip(o1_labels, o1_betas))
    asite_rows = []
    for cod in CODONS_61:
        w = float(lbl_to_w.get(f"(0):{cod}", 0.0))
        asite_rows.append({"codon": cod, "aa": CODON_TABLE[cod], "shrunken_o1_log_odds": round(w, 5)})
    asite_rows.sort(key=lambda r: -r["shrunken_o1_log_odds"])
    his_ranks = {r["codon"]: idx + 1 for idx, r in enumerate(asite_rows) if r["codon"] in ("CAT", "CAC")}
    his_vals = [r["shrunken_o1_log_odds"] for r in asite_rows if r["codon"] in ("CAT", "CAC")]
    other_vals = [r["shrunken_o1_log_odds"] for r in asite_rows if r["codon"] not in ("CAT", "CAC")]
    u_stat, mwu_p = mannwhitneyu(his_vals, other_vals, alternative="greater")

    # Unshrunken held-out refit at VAULT_FINAL specifically for A-site CAT and CAC vs background
    te = ds["eval_primary"]
    cat_idx = CODONS_61.index("CAT")
    cac_idx = CODONS_61.index("CAC")
    a_cod = te["X"][:, 6]
    is_cat = (a_cod == cat_idx).astype(np.float64)
    is_cac = (a_cod == cac_idx).astype(np.float64)
    pos_m = make_position_basis(te["ds"], te["de"]).toarray()
    X_ref = np.column_stack([is_cat, is_cac, pos_m])
    # Fit unshrunken conditional binomial on CAT, CAC + pos_m + gene intercepts
    gid = te["gid"]
    ng = len(te["orf_ids"])
    w = (te["n"] / (1.0 + model.rho_hat_ * np.maximum(te["n"] - 1.0, 0.0))).astype(np.float64)
    y = (te["k"] / np.maximum(te["n"], 1.0)).astype(np.float64)
    r_vec = np.array([1e-4, 1e-4] + [10.0] * pos_m.shape[1], dtype=np.float64)

    def fit_unsh(w_arr: np.ndarray) -> np.ndarray:
        theta0 = np.zeros(ng + X_ref.shape[1], dtype=np.float64)
        def lg(th: np.ndarray):
            a, b = th[:ng], th[ng:]
            eta = np.clip(a[gid] + X_ref @ b, -25.0, 25.0)
            p = expit(eta)
            loss = float(np.sum(w_arr * (np.logaddexp(0.0, eta) - y * eta))) + 0.5 * float(np.sum(r_vec * b * b)) + 0.5 * 1e-6 * float(np.sum(a * a))
            rw = w_arr * (p - y)
            ga = np.bincount(gid, weights=rw, minlength=ng) + 1e-6 * a
            gb = X_ref.T @ rw + r_vec * b
            return loss, np.concatenate([ga, gb])
        res = minimize(lg, theta0, method="L-BFGS-B", jac=True, options={"maxiter": 1000, "ftol": 1e-10, "gtol": 1e-5})
        return res.x[ng : ng + 2]

    b_hat = fit_unsh(w)
    fams = np.asarray(te["fams"])
    u_fams = np.unique(fams)
    fam_genes = [np.flatnonzero(fams == uf) for uf in u_fams]
    rng = np.random.default_rng(202611)
    cat_b, cac_b = [], []
    for _ in range(n_boot):
        pick = rng.integers(0, len(fam_genes), size=len(fam_genes))
        g_counts = np.zeros(ng, dtype=np.float64)
        for fi in pick:
            g_counts[fam_genes[int(fi)]] += 1.0
        wb = w * g_counts[gid]
        bb = fit_unsh(wb)
        cat_b.append(float(bb[0]))
        cac_b.append(float(bb[1]))

    def ci_dict(val: float, arr: List[float]) -> Dict:
        lo, hi = np.percentile(arr, [2.5, 97.5])
        return {
            "unshrunken_log_odds": round(float(val), 4),
            "unshrunken_fold_change": round(float(np.exp(val)), 4),
            "fold_change_ci95": [round(float(np.exp(lo)), 4), round(float(np.exp(hi)), 4)],
        }

    return {
        "top_10_asite_o1_codons": asite_rows[:10],
        "his_codon_ranks_out_of_61": his_ranks,
        "his_vs_other59_o1_auroc": round(float(u_stat / (len(his_vals) * len(other_vals))), 4),
        "his_vs_other59_mwu_p": float(f"{mwu_p:.4e}"),
        "vault_final_unshrunken_asite_refit": {
            "CAT_His": ci_dict(b_hat[0], cat_b),
            "CAC_His": ci_dict(b_hat[1], cac_b),
        },
    }


def evaluate_arm(
    ds: Dict, n_folds: int = 5, n_boot: int = 2000, run_sweep: bool = False
) -> Tuple[RiboTriadModel, Dict]:
    tr, te = ds["train"], ds["eval_primary"]
    aa7_mask = ds["eval_aa7_mask"]
    pos_tr, pos_te = (tr["ds"], tr["de"]), (te["ds"], te["de"])

    model = RiboTriadModel(RiboTriadConfig(init_max_iter=2500)).fit_cv(
        tr["X"], tr["k"], tr["n"], tr["gid"],
        family_id={g: tr["fams"][g] for g in range(len(tr["orf_ids"]))},
        pos_coords=pos_tr,
        ridge_o2_grid=(50.0, 200.0, 800.0, 3200.0),
        ridge_tri2_grid=(12.5, 50.0, 200.0, 800.0),
        n_folds=n_folds, seed=202611,
    )

    scores, qll_by_lvl = {}, {}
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
            "n_corr_genes": sc["n_corr_genes"],
        }

    aa7_site_mask = aa7_mask[te["gid"]]
    sc_aa7 = model.score_heldout(
        te["X"][aa7_site_mask], te["k"][aa7_site_mask], te["n"][aa7_site_mask],
        te["gid"][aa7_site_mask], level="o1", pos_coords=(te["ds"][aa7_site_mask], te["de"][aa7_site_mask]),
    )
    scores["aa7_o1"] = {
        "total_qll": round(sc_aa7["total_qll"], 2),
        "deviance_explained": round(sc_aa7["deviance_explained"], 5),
        "gene_pearson_r_median": round(sc_aa7["gene_pearson_r_median"], 5),
    }

    boot_prim = bootstrap_family_contrasts(qll_by_lvl, te["fams"], CONTRASTS, n_boot=n_boot, seed=202611)
    boot_aa7 = bootstrap_family_contrasts(qll_by_lvl, te["fams"], CONTRASTS, gene_keep_mask=aa7_mask, n_boot=n_boot, seed=202611)

    o1_dll = float(boot_prim["o1_vs_null"]["dLL"])
    o3_dll = float(boot_prim["o3_vs_o2"]["dLL"])
    ratio = round(o3_dll / max(abs(o1_dll), 1e-6), 5)
    passes_spec = bool((ratio < 0.05) or (not boot_prim["o3_vs_o2"]["ci_strictly_pos"]))

    out = {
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
        "order1_specificity_metrics": {
            "o3_vs_o2_over_o1_vs_null_ratio": ratio,
            "passes_prereg_order1_control": passes_spec,
        },
        "histidine_asite_analysis": asite_histidine_specificity(model, ds),
    }

    if run_sweep:
        from v10_conf_gse91064 import penalty_sweep_audit
        out["penalty_sweep"] = penalty_sweep_audit(model, ds)
        epa_tbl = model.motif_effect_table(triad="epa", sort_by="total", top_k=10000)
        te_aa = CODON_TO_AA[te["X"][:, 4:7]]
        u3, c3 = np.unique(te_aa[:, 0] * 400 + te_aa[:, 1] * 20 + te_aa[:, 2], return_counts=True)
        out["epa_shrunken_total_scores"] = {r["motif"]: round(float(r["shrunken_total_log_odds"]), 5) for r in epa_tbl}
        out["epa_heldout_counts"] = {f"{AA_20[cd // 400]}-{AA_20[(cd % 400) // 20]}-{AA_20[cd % 20]}": int(cnt) for cd, cnt in zip(u3.tolist(), c3.tolist())}

    return model, out


def main() -> None:
    t0 = time.time()
    manifest = json.loads((REPO_ROOT / "splits" / "v10_cohort_manifest.json").read_text(encoding="utf-8-sig"))
    all_names = [s["label"] for s in manifest["samples"] if s["cohort"] == "GSE115162"]
    orf_info, counts = load_cache(all_names)

    paralog_data = json.loads((SPLITS_DIR / "yeast_paralog_clusters.json").read_text(encoding="utf-8"))
    fam_map = {oid: info["family_id"] for oid, info in paralog_data["orfs"].items()}
    vf_purge = json.loads((SPLITS_DIR / "vault_final_paralog_purge.json").read_text(encoding="utf-8"))
    for oid, info in vf_purge["vault_final_orfs"].items():
        fam_map[oid] = info["family_id"]

    train_set = {str(orf_info["orf_id"][i]) for i in range(len(orf_info["orf_id"])) if str(orf_info["split"][i]) in ("DEV", "VAL_DEV")}
    eval_primary_set = {oid for oid, info in vf_purge["vault_final_orfs"].items() if not info["vault_final_paralog_purged"]}
    eval_aa7_set = {oid for oid, info in vf_purge["vault_final_orfs"].items() if not info["vault_final_paralog_purged"] and not info["aa7mer_ge_020_purged"]}

    # Primary Arm: GSE115161 (CHX+TIG)
    chxtig_samples = ("WT_CHXTIG_1", "WT_CHXTIG_2", "WT_CHXTIG_4", "3AT_CHXTIG_1", "3AT_CHXTIG_2")
    cal_chxtig = calibrate_dev_offsets(orf_info, counts, chxtig_samples)
    off_chxtig = cal_chxtig["periodic_3p_offsets"]
    print(f"[P2.3b] PRIMARY CHX+TIG DEV periodic offsets: {off_chxtig}", flush=True)

    ds_chxtig = extract_dataset(
        orf_info, counts, off_chxtig, train_set, eval_primary_set, eval_aa7_set, fam_map,
        ("3AT_CHXTIG_1", "3AT_CHXTIG_2"), ("WT_CHXTIG_1", "WT_CHXTIG_2", "WT_CHXTIG_4"), min_tot_reads=20,
    )
    _, res_chxtig = evaluate_arm(ds_chxtig, n_folds=5, run_sweep=True)

    ds_chxtig_null = extract_dataset(
        orf_info, counts, off_chxtig, train_set, eval_primary_set, eval_aa7_set, fam_map,
        ("WT_CHXTIG_1",), ("WT_CHXTIG_2",), min_tot_reads=10,
    )
    _, res_chxtig_null = evaluate_arm(ds_chxtig_null, n_folds=3, run_sweep=False)

    # Secondary Arm: GSE115160 (CHX)
    chx_samples = ("WT_CHX_1", "WT_CHX_2", "3AT_CHX_1", "3AT_CHX_2")
    cal_chx = calibrate_dev_offsets(orf_info, counts, chx_samples)
    off_chx = cal_chx["periodic_3p_offsets"]
    print(f"[P2.3b] SECONDARY CHX DEV periodic offsets: {off_chx}", flush=True)

    ds_chx = extract_dataset(
        orf_info, counts, off_chx, train_set, eval_primary_set, eval_aa7_set, fam_map,
        ("3AT_CHX_1", "3AT_CHX_2"), ("WT_CHX_1", "WT_CHX_2"), min_tot_reads=20,
    )
    _, res_chx = evaluate_arm(ds_chx, n_folds=5, run_sweep=False)

    ds_chx_null = extract_dataset(
        orf_info, counts, off_chx, train_set, eval_primary_set, eval_aa7_set, fam_map,
        ("WT_CHX_1",), ("WT_CHX_2",), min_tot_reads=10,
    )
    _, res_chx_null = evaluate_arm(ds_chx_null, n_folds=3, run_sweep=False)

    payload = {
        "cohort": "GSE115162",
        "status": "CONFIRMATORY_V10_LOCKED_PREREG",
        "preregistered_role": "Order-1 Histidine A-site specificity control (NOT Order-3 success)",
        "primary_arm_chxtig": {
            "subseries": "GSE115161",
            "dev_offset_calibration": cal_chxtig,
            "contrast_3AT_vs_WT": res_chxtig,
            "neg_ctrl_WT1_vs_WT2": res_chxtig_null,
        },
        "secondary_arm_chx": {
            "subseries": "GSE115160",
            "dev_offset_calibration": cal_chx,
            "contrast_3AT_vs_WT": res_chx,
            "neg_ctrl_WT1_vs_WT2": res_chx_null,
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[P2.3b] Complete in {payload['elapsed_sec']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
