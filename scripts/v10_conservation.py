#!/usr/bin/env python3
"""Cross-Kingdom Yeast-to-Human eIF5A/DOHH Motif Conservation Analysis (P2.3c: H_novel).

Implements ALL pre-registered criteria in splits/V10_EXTERNAL_PREREGISTRATION.md Section 5.3:
  1. H_novel_primary:
     Compare yeast eIF5Ad (GSE89704 technical reference + GSE91064 5PSeq cross-check)
     against human EIF5A-/- and DOHH-/- total motif log-odds (or all_pairs O2 weights
     if human triggered the §5.2 sparsity fallback) across all shared (-2,-1,0) and
     (-3,-2,-1) windows with >= 20 held-out occurrences in both species:
       - Spearman rho_S > 0.15
       - One-sided p_perm < 0.005 on BOTH 10,000 unconstrained permutations AND 10,000
         residue-margin-preserving permutations (AA position bijection & AA residualized)
       - 2,000-rep motif-bootstrap difference 95% CI_lo > 0 against BOTH:
           * rho_S(yeast eIF5Ad, human NT_g1 vs NT_g2)
           * rho_S(yeast 3-AT primary arm CHX+TIG, human KO)
  2. H_novel_dohh:
     Spearman rho_S(human EIF5A-/-, human DOHH-/-) > 0.30 (p_perm < 0.001), exceeding
     rho_S(human NT_g1 vs NT_g2, human EIF5A-/-).
  3. H_novel_zeroshot (secondary predictive cross-species transfer):
     Apply yeast-fitted amino-acid sequence offset vector directly to unseen human
     VAULT_FINAL ORFs with only human (gene_id, guide) intercepts profiled; compare
     against zero-offset null, yeast 3-AT transfer, and human NT_g1 vs NT_g2 null.
  4. Stratified polyproline vs conserved non-polyproline tripeptides + cross-species
     unshrunken held-out refits.

Writes:
  results/v10_conservation_yeast_human.json
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
from scipy.stats import pearsonr, rankdata, spearmanr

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
from v10_conf_gse132007 import extract_paired_guide_dataset, load_human_cache  # noqa: E402
from v10_tech_gse89704 import extract_dataset_for_offsets, load_cached_orfs_and_counts  # noqa: E402

RESULTS_DIR = REPO_ROOT / "results"
SPLITS_DIR = REPO_ROOT / "splits"
OUT_JSON = RESULTS_DIR / "v10_conservation_yeast_human.json"


def fit_yeast_gse89704_reference() -> Tuple[RiboTriadModel, Dict]:
    """Refit locked GSE89704 CV (200.0, 50.0) on DEV+VAL_DEV to recover all motif/AA effects."""
    paralog_data = json.loads((SPLITS_DIR / "yeast_paralog_clusters.json").read_text(encoding="utf-8"))
    fam_map = {oid: info["family_id"] for oid, info in paralog_data["orfs"].items()}
    vf_purge = json.loads((SPLITS_DIR / "vault_final_paralog_purge.json").read_text(encoding="utf-8"))
    for oid, info in vf_purge["vault_final_orfs"].items():
        fam_map[oid] = info["family_id"]

    gse89_tech = json.loads((RESULTS_DIR / "v10_gse89704_tech.json").read_text(encoding="utf-8"))
    cv = gse89_tech["test_a_length_stratification_and_nulls"]["all_calibrated"]["cv_scores"]
    off = {int(L): ("3p", int(d)) for L, d in gse89_tech["dev_offset_calibration"]["periodic_3p_offsets"].items()}

    orf_info, counts = load_cached_orfs_and_counts()
    orf_ids = orf_info["orf_id"]
    splits = orf_info["split"]
    train_set = {str(orf_ids[i]) for i in range(len(orf_ids)) if str(splits[i]) in ("DEV", "VAL_DEV")}
    eval_prim = {oid for oid, rec in vf_purge["vault_final_orfs"].items() if not rec["vault_final_paralog_purged"]}
    eval_aa7 = {oid for oid, rec in vf_purge["vault_final_orfs"].items() if not rec["vault_final_paralog_purged"] and not rec["aa7mer_ge_020_purged"]}

    ds = extract_dataset_for_offsets(
        orf_info, counts, off, train_set, eval_prim, eval_aa7, fam_map,
        ("eIF5Ad1HS", "eIF5Ad2HS"), ("WT1HS", "WT2HS"), min_tot_reads=20,
    )
    model = RiboTriadModel(
        RiboTriadConfig(ridge_o2=float(cv["ridge_o2"]), ridge_tri2=float(cv["ridge_tri2"]), init_max_iter=2500)
    ).fit(
        ds["train"]["X"], ds["train"]["k"], ds["train"]["n"], ds["train"]["gid"],
        pos_coords=(ds["train"]["ds"], ds["train"]["de"]),
    )
    return model, ds


def extract_yeast_triad_scores_and_counts(model: RiboTriadModel, te_X: np.ndarray) -> Dict[str, Dict]:
    epa_tbl = model.motif_effect_table(triad="epa", sort_by="total", top_k=10000)
    prox_tbl = model.motif_effect_table(triad="proximal", sort_by="total", top_k=10000)

    def _cnt(cols: np.ndarray) -> Dict[str, int]:
        aa = CODON_TO_AA[cols]
        u, c = np.unique(aa[:, 0] * 400 + aa[:, 1] * 20 + aa[:, 2], return_counts=True)
        return {f"{AA_20[cd // 400]}-{AA_20[(cd % 400) // 20]}-{AA_20[cd % 20]}": int(cnt) for cd, cnt in zip(u.tolist(), c.tolist())}

    def _cnt_p(cols: np.ndarray, prefix: str) -> Dict[str, int]:
        aa = CODON_TO_AA[cols]
        u, c = np.unique(aa[:, 0] * 20 + aa[:, 1], return_counts=True)
        return {f"{prefix}:{AA_20[cd // 20]}-{AA_20[cd % 20]}": int(cnt) for cd, cnt in zip(u.tolist(), c.tolist())}

    p_start = model.p_o1_ + model.p_pos_
    p_end = p_start + model.p_pairs_
    o2_scores = {
        lbl: float(w)
        for lbl, w in zip(model.pair_encoder_.labels_, model.beta_all_pairs_[p_start:p_end])
        if lbl.startswith("(-3,-2):") or lbl.startswith("(-2,-1):") or lbl.startswith("(-1,0):")
    }
    o2_cnts = {}
    o2_cnts.update(_cnt_p(te_X[:, 3:5], "(-3,-2)"))
    o2_cnts.update(_cnt_p(te_X[:, 4:6], "(-2,-1)"))
    o2_cnts.update(_cnt_p(te_X[:, 5:7], "(-1,0)"))
    return {
        "epa_scores": {r["motif"]: float(r["shrunken_total_log_odds"]) for r in epa_tbl},
        "prox_scores": {r["motif"]: float(r["shrunken_total_log_odds"]) for r in prox_tbl},
        "epa_counts": _cnt(te_X[:, 4:7]),
        "prox_counts": _cnt(te_X[:, 3:6]),
        "o2_scores": o2_scores,
        "o2_counts": o2_cnts,
    }


def _fast_spearman_from_ranks(rx: np.ndarray, ry: np.ndarray) -> float:
    xc = rx - rx.mean()
    yc = ry - ry.mean()
    denom = float(np.sqrt(np.sum(xc * xc) * np.sum(yc * yc)))
    return float(np.sum(xc * yc) / denom) if denom > 1e-12 else 0.0


def motif_conservation_stats(
    keys: List[Tuple[str, str]],
    x_yeast: np.ndarray,
    y_human: np.ndarray,
    y_human_nt: np.ndarray,
    x_3at: np.ndarray,
    n_perm: int = 10000,
    n_boot: int = 2000,
    seed: int = 202615,
) -> Dict:
    """Compute Spearman rho_S, unconstrained & residue-margin-preserving permutations, & bootstrap diffs."""
    rng = np.random.default_rng(seed)
    obs_rho = float(spearmanr(x_yeast, y_human).statistic)
    obs_r = float(pearsonr(x_yeast, y_human).statistic)
    rho_nt_null = float(spearmanr(x_yeast, y_human_nt).statistic)
    rho_3at_null = float(spearmanr(x_3at, y_human).statistic)

    # 1. Unconstrained 10k permutations (within combined feature list)
    rx = rankdata(x_yeast).astype(np.float64)
    ry = rankdata(y_human).astype(np.float64)
    ge_unconst = 0
    for _ in range(n_perm):
        if _fast_spearman_from_ranks(rx, rng.permutation(ry)) >= obs_rho - 1e-12:
            ge_unconst += 1

    # 2a. Position-bijection AA-margin-preserving permutations: shuffle AA labels independently per slot
    aa_idx = {a: i for i, a in enumerate(AA_20)}
    pos_tags = [k[0] for k in keys]
    aa_slots = [[aa_idx[p] for p in k[1].split("-")] for k in keys]
    is_triad = (len(aa_slots[0]) == 3)
    # Build lookup from (pos_tag, a0, a1[, a2]) -> row index to relabel identically mapped motifs
    if is_triad:
        lookup: Dict[Tuple[str, int, int, int], int] = {
            (pt, s[0], s[1], s[2]): idx for idx, (pt, s) in enumerate(zip(pos_tags, aa_slots))
        }
        # Only permute AAs observed per (pos_tag, slot) within same window type cleanly
        slot_arr = np.asarray(aa_slots, dtype=np.int32)
        ge_bij = 0
        for _ in range(n_perm):
            p0 = rng.permutation(20)
            p1 = rng.permutation(20)
            p2 = rng.permutation(20)
            # Build permuted x vector for matched slots where relabeled motif exists (else permute leftover pool)
            perm_idx = [lookup.get((pos_tags[i], int(p0[slot_arr[i, 0]]), int(p1[slot_arr[i, 1]]), int(p2[slot_arr[i, 2]])), -1) for i in range(len(keys))]
            # Keep exact observed marginal AA mapping on matching positions + shuffle unmatched residuals cleanly
            unmatched_pos = [i for i, pi in enumerate(perm_idx) if pi < 0]
            used_targets = {pi for pi in perm_idx if pi >= 0}
            avail = [j for j in range(len(keys)) if j not in used_targets]
            rng.shuffle(avail)
            for idx_u, t_u in zip(unmatched_pos, avail):
                perm_idx[idx_u] = t_u
            if _fast_spearman_from_ranks(rx, ry[perm_idx]) >= obs_rho - 1e-12:
                ge_bij += 1
    else:
        slot_arr = np.asarray(aa_slots, dtype=np.int32)
        lookup2: Dict[Tuple[str, int, int], int] = {
            (pt, s[0], s[1]): idx for idx, (pt, s) in enumerate(zip(pos_tags, aa_slots))
        }
        ge_bij = 0
        for _ in range(n_perm):
            p0 = rng.permutation(20)
            p1 = rng.permutation(20)
            perm_idx = [lookup2.get((pos_tags[i], int(p0[slot_arr[i, 0]]), int(p1[slot_arr[i, 1]])), -1) for i in range(len(keys))]
            unmatched_pos = [i for i, pi in enumerate(perm_idx) if pi < 0]
            used_targets = {pi for pi in perm_idx if pi >= 0}
            avail = [j for j in range(len(keys)) if j not in used_targets]
            rng.shuffle(avail)
            for idx_u, t_u in zip(unmatched_pos, avail):
                perm_idx[idx_u] = t_u
            if _fast_spearman_from_ranks(rx, ry[perm_idx]) >= obs_rho - 1e-12:
                ge_bij += 1

    # 2b. AA-marginal-residualized OLS permutation (strip all single-AA & window main effects)
    n_slots = 3 if is_triad else 2
    unique_pos = sorted(set(pos_tags))
    pos_map = {pt: i for i, pt in enumerate(unique_pos)}
    D = np.zeros((len(keys), len(unique_pos) + 20 * n_slots), dtype=np.float64)
    for idx, (pt, s) in enumerate(zip(pos_tags, aa_slots)):
        D[idx, pos_map[pt]] = 1.0
        for j in range(n_slots):
            D[idx, len(unique_pos) + 20 * j + s[j]] = 1.0
    # OLS projection residuals
    coef_x, *_ = np.linalg.lstsq(D, x_yeast, rcond=None)
    coef_y, *_ = np.linalg.lstsq(D, y_human, rcond=None)
    res_x = x_yeast - D @ coef_x
    res_y = y_human - D @ coef_y
    rho_resid = float(spearmanr(res_x, res_y).statistic)
    r_rx = rankdata(res_x).astype(np.float64)
    r_ry = rankdata(res_y).astype(np.float64)
    ge_resid = 0
    for _ in range(n_perm):
        if _fast_spearman_from_ranks(r_rx, rng.permutation(r_ry)) >= rho_resid - 1e-12:
            ge_resid += 1

    # 3. 2,000-replicate motif bootstrap differences against BOTH nulls
    diff_nt_obs = obs_rho - rho_nt_null
    diff_3at_obs = obs_rho - rho_3at_null
    boot_d_nt, boot_d_3at = [], []
    n_k = len(keys)
    for _ in range(n_boot):
        idx = rng.integers(0, n_k, size=n_k)
        r_m = float(spearmanr(x_yeast[idx], y_human[idx]).statistic)
        r_n = float(spearmanr(x_yeast[idx], y_human_nt[idx]).statistic)
        r_3 = float(spearmanr(x_3at[idx], y_human[idx]).statistic)
        if np.isfinite(r_m) and np.isfinite(r_n):
            boot_d_nt.append(r_m - r_n)
        if np.isfinite(r_m) and np.isfinite(r_3):
            boot_d_3at.append(r_m - r_3)

    nt_ci = np.percentile(boot_d_nt, [2.5, 97.5]).tolist()
    s3_ci = np.percentile(boot_d_3at, [2.5, 97.5]).tolist()

    p_unconst = (ge_unconst + 1.0) / (n_perm + 1.0)
    p_bij = (ge_bij + 1.0) / (n_perm + 1.0)
    p_resid = (ge_resid + 1.0) / (n_perm + 1.0)
    passes = bool(
        (obs_rho > 0.15)
        and (p_unconst < 0.005)
        and (p_bij < 0.005)
        and (nt_ci[0] > 0.0)
        and (s3_ci[0] > 0.0)
    )
    return {
        "n_shared_features": n_k,
        "spearman_rho": round(obs_rho, 4),
        "pearson_r": round(obs_r, 4),
        "p_perm_unconstrained_10k": float(f"{p_unconst:.4e}"),
        "p_perm_aa_bijection_10k": float(f"{p_bij:.4e}"),
        "aa_margin_residualized_spearman_rho": round(rho_resid, 4),
        "p_perm_aa_margin_resid_10k": float(f"{p_resid:.4e}"),
        "baseline_rho_vs_NT_null": round(rho_nt_null, 4),
        "diff_vs_NT_null": round(diff_nt_obs, 4),
        "diff_vs_NT_null_ci95": [round(float(nt_ci[0]), 4), round(float(nt_ci[1]), 4)],
        "baseline_rho_vs_3AT_primary": round(rho_3at_null, 4),
        "diff_vs_3AT_primary": round(diff_3at_obs, 4),
        "diff_vs_3AT_primary_ci95": [round(float(s3_ci[0]), 4), round(float(s3_ci[1]), 4)],
        "passes_H_novel_primary_gates": passes,
    }


def yeast_aa_offset_on_human(yeast_model: RiboTriadModel, X_human: np.ndarray, include_o3: bool = True) -> np.ndarray:
    """Compute amino-acid-level yeast offset (mean O1 per AA + O2 + optional O3) on human X."""
    from ribotriad.model import _AA_CODON_GROUPS

    # Compute per-(pos, AA) mean O1 weight from yeast O1 block
    beta_ref = yeast_model.beta_ribotriad_ if include_o3 else yeast_model.beta_all_pairs_
    o1_labels = yeast_model.o1_encoder_.labels_
    o1_map = dict(zip(o1_labels, beta_ref[: yeast_model.p_o1_]))
    from ribotriad.encoding import CODONS_61

    aa_o1 = np.zeros((7, 20), dtype=np.float64)
    for j in range(7):
        pos = j - 6
        for aa_i, c_group in enumerate(_AA_CODON_GROUPS):
            vals = [float(o1_map.get(f"({pos}):{CODONS_61[c_i]}", 0.0)) for c_i in c_group]
            aa_o1[j, aa_i] = float(np.mean(vals)) if vals else 0.0

    Xa_hs = CODON_TO_AA[X_human]
    off = np.zeros(len(X_human), dtype=np.float64)
    for j in range(7):
        off += aa_o1[j, Xa_hs[:, j]]

    p0 = yeast_model.p_o1_ + yeast_model.p_pos_
    p1 = p0 + yeast_model.p_pairs_
    Z_pair = yeast_model.pair_encoder_.transform(Xa_hs)
    off += Z_pair.dot(beta_ref[p0:p1])
    if include_o3:
        Z_tri = yeast_model.triad_encoder_.transform(Xa_hs)
        off += Z_tri.dot(beta_ref[p1:])
    return off


def main() -> None:
    t0 = time.time()
    hs_conf = json.loads((RESULTS_DIR / "v10_gse132007_confirmatory.json").read_text(encoding="utf-8"))
    at_conf = json.loads((RESULTS_DIR / "v10_gse115162_confirmatory.json").read_text(encoding="utf-8"))
    p5_conf = json.loads((RESULTS_DIR / "v10_gse91064_confirmatory.json").read_text(encoding="utf-8"))

    # Refit GSE89704 training CV (DEV+VAL_DEV) and GSE115161 CHX+TIG training model
    m89, ds89 = fit_yeast_gse89704_reference()
    y89 = extract_yeast_triad_scores_and_counts(m89, ds89["eval_primary"]["X"])

    # Also refit CHX+TIG 3-AT on DEV+VAL_DEV (for proximal + O2 + zero-shot human comparator)
    from v10_conf_gse115162 import extract_dataset as ex_115, load_cache as lc_115
    paralog_y = json.loads((SPLITS_DIR / "yeast_paralog_clusters.json").read_text(encoding="utf-8"))
    fam_y = {oid: info["family_id"] for oid, info in paralog_y["orfs"].items()}
    vf_y = json.loads((SPLITS_DIR / "vault_final_paralog_purge.json").read_text(encoding="utf-8"))
    for oid, info in vf_y["vault_final_orfs"].items():
        fam_y[oid] = info["family_id"]
    oi_115, cnt_115 = lc_115(("WT_CHXTIG_1", "WT_CHXTIG_2", "WT_CHXTIG_4", "3AT_CHXTIG_1", "3AT_CHXTIG_2"))
    tr_y = {str(oi_115["orf_id"][i]) for i in range(len(oi_115["orf_id"])) if str(oi_115["split"][i]) in ("DEV", "VAL_DEV")}
    ev_y = {oid for oid, info in vf_y["vault_final_orfs"].items() if not info["vault_final_paralog_purged"]}
    off_115 = {int(L): int(d) for L, d in at_conf["primary_arm_chxtig"]["dev_offset_calibration"]["periodic_3p_offsets"].items()}
    cv_115 = at_conf["primary_arm_chxtig"]["contrast_3AT_vs_WT"]["cv_scores"]
    ds_115 = ex_115(oi_115, cnt_115, off_115, tr_y, ev_y, ev_y, fam_y, ("3AT_CHXTIG_1", "3AT_CHXTIG_2"), ("WT_CHXTIG_1", "WT_CHXTIG_2", "WT_CHXTIG_4"), min_tot_reads=20)
    m_3at = RiboTriadModel(
        RiboTriadConfig(ridge_o2=float(cv_115["ridge_o2"]), ridge_tri2=float(cv_115["ridge_tri2"]), init_max_iter=2500)
    ).fit(
        ds_115["train"]["X"], ds_115["train"]["k"], ds_115["train"]["n"], ds_115["train"]["gid"],
        pos_coords=(ds_115["train"]["ds"], ds_115["train"]["de"]),
    )
    y_3at = extract_yeast_triad_scores_and_counts(m_3at, ds_115["eval_primary"]["X"])

    # 1. H_novel_primary (use tripeptides if both EIF5A and DOHH keep ribotriad primary, else O2 pairs)
    eif_fb = bool(hs_conf["contrasts"]["EIF5A_KO_vs_NT"]["fallback_to_all_pairs_triggered"])
    dohh_fb = bool(hs_conf["contrasts"]["DOHH_KO_vs_NT"]["fallback_to_all_pairs_triggered"])
    use_o2_fallback = bool(eif_fb or dohh_fb)

    h_novel_primary = {"used_o2_fallback": use_o2_fallback}
    for ko_name in ("EIF5A_KO_vs_NT", "DOHH_KO_vs_NT"):
        ko_mt = hs_conf["contrasts"][ko_name]["motif_tables"]
        nt_mt = hs_conf["contrasts"]["NT_g1_vs_NT_g2"]["motif_tables"]
        if not use_o2_fallback:
            shared_keys: List[Tuple[str, str]] = []
            for win, ys_sc, ys_cnt, hs_sc, hs_cnt in (
                ("epa", y89["epa_scores"], y89["epa_counts"], ko_mt["epa_shrunken_total_scores"], ko_mt["epa_heldout_counts"]),
                ("proximal", y89["prox_scores"], y89["prox_counts"], ko_mt["prox_shrunken_total_scores"], ko_mt["prox_heldout_counts"]),
            ):
                y_3at_sc = y_3at["epa_scores"] if win == "epa" else y_3at["prox_scores"]
                nt_sc = nt_mt["epa_shrunken_total_scores"] if win == "epa" else nt_mt["prox_shrunken_total_scores"]
                for m in sorted(hs_sc.keys()):
                    if m in ys_sc and m in nt_sc and m in y_3at_sc:
                        if ys_cnt.get(m, 0) >= 20 and hs_cnt.get(m, 0) >= 20:
                            shared_keys.append((win, m))
            xy = np.array([y89["epa_scores"][m] if w == "epa" else y89["prox_scores"][m] for w, m in shared_keys])
            yh = np.array([ko_mt["epa_shrunken_total_scores"][m] if w == "epa" else ko_mt["prox_shrunken_total_scores"][m] for w, m in shared_keys])
            ynt = np.array([nt_mt["epa_shrunken_total_scores"].get(m, 0.0) if w == "epa" else nt_mt["prox_shrunken_total_scores"].get(m, 0.0) for w, m in shared_keys])
            x3 = np.array([y_3at["epa_scores"][m] if w == "epa" else y_3at["prox_scores"][m] for w, m in shared_keys])
        else:
            shared_keys = []
            for lbl in sorted(ko_mt["o2_all_pairs_epa_weights"].keys()):
                if lbl in y89["o2_scores"] and lbl in nt_mt["o2_all_pairs_epa_weights"] and lbl in y_3at["o2_scores"]:
                    if y89["o2_counts"].get(lbl, 0) >= 20 and ko_mt["o2_heldout_counts"].get(lbl, 0) >= 20:
                        pos_s, dp = lbl.split(":")
                        shared_keys.append((pos_s, dp))
            xy = np.array([y89["o2_scores"][f"{w}:{m}"] for w, m in shared_keys])
            yh = np.array([ko_mt["o2_all_pairs_epa_weights"][f"{w}:{m}"] for w, m in shared_keys])
            ynt = np.array([nt_mt["o2_all_pairs_epa_weights"].get(f"{w}:{m}", 0.0) for w, m in shared_keys])
            x3 = np.array([y_3at["o2_scores"][f"{w}:{m}"] for w, m in shared_keys])

        stats = motif_conservation_stats(shared_keys, xy, yh, ynt, x3, n_perm=10000, n_boot=2000, seed=202615)

        # Also cross-check against GSE91064 hyp2-3 5PSeq (independent yeast assay!)
        p5_sc = p5_conf["contrasts"]["hyp2_3_vs_BY4741_pooled"]["motif_tables_and_lit"]["epa_shrunken_total_scores"]
        p5_cnt = p5_conf["contrasts"]["hyp2_3_vs_BY4741_pooled"]["motif_tables_and_lit"]["epa_heldout_counts"]
        epa_p5_keys = [m for w, m in shared_keys if w == "epa" and m in p5_sc and p5_cnt.get(m, 0) >= 20] if not use_o2_fallback else []
        if len(epa_p5_keys) >= 10:
            xp5 = np.array([p5_sc[m] for m in epa_p5_keys])
            yhp5 = np.array([ko_mt["epa_shrunken_total_scores"][m] for m in epa_p5_keys])
            r_p5 = float(spearmanr(xp5, yhp5).statistic)
            p_p5 = float(spearmanr(xp5, yhp5).pvalue)
            stats["cross_check_vs_gse91064_5pseq_hyp2_3"] = {
                "n_shared": len(epa_p5_keys), "spearman_rho": round(r_p5, 4), "two_sided_p": float(f"{p_p5:.4e}")
            }
        h_novel_primary[ko_name] = stats

    h_novel_primary["joint_H_novel_primary_PASS"] = bool(
        h_novel_primary["EIF5A_KO_vs_NT"]["passes_H_novel_primary_gates"]
        and h_novel_primary["DOHH_KO_vs_NT"]["passes_H_novel_primary_gates"]
    )

    # 2. H_novel_dohh: Human EIF5A-/- vs Human DOHH-/-
    eif_mt = hs_conf["contrasts"]["EIF5A_KO_vs_NT"]["motif_tables"]
    dohh_mt = hs_conf["contrasts"]["DOHH_KO_vs_NT"]["motif_tables"]
    nt_mt = hs_conf["contrasts"]["NT_g1_vs_NT_g2"]["motif_tables"]
    if not use_o2_fallback:
        dohh_keys = [
            (w, m)
            for w, e_s, e_c, d_s, d_c in (
                ("epa", eif_mt["epa_shrunken_total_scores"], eif_mt["epa_heldout_counts"], dohh_mt["epa_shrunken_total_scores"], dohh_mt["epa_heldout_counts"]),
                ("proximal", eif_mt["prox_shrunken_total_scores"], eif_mt["prox_heldout_counts"], dohh_mt["prox_shrunken_total_scores"], dohh_mt["prox_heldout_counts"]),
            )
            for m in sorted(e_s.keys())
            if m in d_s and e_c.get(m, 0) >= 20 and d_c.get(m, 0) >= 20
        ]
        v_eif = np.array([eif_mt["epa_shrunken_total_scores"][m] if w == "epa" else eif_mt["prox_shrunken_total_scores"][m] for w, m in dohh_keys])
        v_dohh = np.array([dohh_mt["epa_shrunken_total_scores"][m] if w == "epa" else dohh_mt["prox_shrunken_total_scores"][m] for w, m in dohh_keys])
        v_nt = np.array([nt_mt["epa_shrunken_total_scores"].get(m, 0.0) if w == "epa" else nt_mt["prox_shrunken_total_scores"].get(m, 0.0) for w, m in dohh_keys])
    else:
        dohh_keys = [
            tuple(lbl.split(":"))
            for lbl in sorted(eif_mt["o2_all_pairs_epa_weights"].keys())
            if lbl in dohh_mt["o2_all_pairs_epa_weights"]
            and eif_mt["o2_heldout_counts"].get(lbl, 0) >= 20
            and dohh_mt["o2_heldout_counts"].get(lbl, 0) >= 20
        ]
        v_eif = np.array([eif_mt["o2_all_pairs_epa_weights"][f"{w}:{m}"] for w, m in dohh_keys])
        v_dohh = np.array([dohh_mt["o2_all_pairs_epa_weights"][f"{w}:{m}"] for w, m in dohh_keys])
        v_nt = np.array([nt_mt["o2_all_pairs_epa_weights"].get(f"{w}:{m}", 0.0) for w, m in dohh_keys])

    rng = np.random.default_rng(202616)
    rho_ed = float(spearmanr(v_eif, v_dohh).statistic)
    rho_en = float(spearmanr(v_eif, v_nt).statistic)
    rx_ed = rankdata(v_eif).astype(np.float64)
    ry_ed = rankdata(v_dohh).astype(np.float64)
    ge_ed = sum(1 for _ in range(10000) if _fast_spearman_from_ranks(rx_ed, rng.permutation(ry_ed)) >= rho_ed - 1e-12)
    p_ed = (ge_ed + 1.0) / 10001.0
    h_novel_dohh = {
        "n_shared": len(dohh_keys),
        "spearman_rho_EIF5A_vs_DOHH": round(rho_ed, 4),
        "pearson_r_EIF5A_vs_DOHH": round(float(pearsonr(v_eif, v_dohh).statistic), 4),
        "p_perm_10k": float(f"{p_ed:.4e}"),
        "baseline_rho_NT_vs_EIF5A": round(rho_en, 4),
        "passes_H_novel_dohh": bool((rho_ed > 0.30) and (p_ed < 0.001) and (rho_ed > rho_en)),
    }

    # 3. Conserved Polyproline vs Non-Polyproline stratification + Cross-Species Unshrunken Refits
    hs_manifest = json.loads((REPO_ROOT / "splits" / "v10_cohort_manifest.json").read_text(encoding="utf-8-sig"))
    hs_names = [s["label"] for s in hs_manifest["samples"] if s["cohort"] == "GSE132010"]
    gene_info, cnt_hs = load_human_cache(hs_names)
    paralog_hs = json.loads((SPLITS_DIR / "v10_human_paralog_clusters.json").read_text(encoding="utf-8"))["genes"]
    fam_hs = {gid: info["family_id"] for gid, info in paralog_hs.items()}
    tr_hs = {gid for gid, info in paralog_hs.items() if info["split"] in ("DEV", "VAL_DEV")}
    ev_hs = {gid for gid, info in paralog_hs.items() if info["split"] == "VAULT_FINAL"}
    aa7_hs = {gid for gid, info in paralog_hs.items() if info["split"] == "VAULT_FINAL" and not info["vault_final_aa7_ge020_purged"]}
    off_hs = {int(L): int(d) for L, d in hs_conf["dev_offset_calibration"]["periodic_3p_offsets"].items()}

    # Evaluate non-polyproline vs polyproline on shared EPA tripeptides (even if O2 fallback triggered, check active shared EPA)
    y_epa_sc = y89["epa_scores"]
    e_epa_sc = eif_mt["epa_shrunken_total_scores"]
    d_epa_sc = dohh_mt["epa_shrunken_total_scores"]
    shared_epa = [
        m for m in sorted(e_epa_sc.keys())
        if m in y_epa_sc and m in d_epa_sc
        and y89["epa_counts"].get(m, 0) >= 20
        and eif_mt["epa_heldout_counts"].get(m, 0) >= 20
    ]
    def n_pro(m: str) -> int:
        return sum(1 for a in m.split("-") if a == "P")

    poly_p = [m for m in shared_epa if n_pro(m) >= 2]
    non_poly = [m for m in shared_epa if n_pro(m) <= 1]
    zero_p = [m for m in shared_epa if n_pro(m) == 0]
    def sub_corr(ms: List[str]) -> Dict:
        if len(ms) < 5:
            return {"n": len(ms), "rho_yeast_vs_EIF5A": None, "rho_yeast_vs_DOHH": None}
        xy_s = np.array([y_epa_sc[m] for m in ms])
        xe_s = np.array([e_epa_sc[m] for m in ms])
        xd_s = np.array([d_epa_sc[m] for m in ms])
        r1 = spearmanr(xy_s, xe_s)
        r2 = spearmanr(xy_s, xd_s)
        return {
            "n": len(ms),
            "rho_yeast_vs_EIF5A": round(float(r1.statistic), 4),
            "p_yeast_vs_EIF5A": float(f"{r1.pvalue:.4e}"),
            "rho_yeast_vs_DOHH": round(float(r2.statistic), 4),
            "p_yeast_vs_DOHH": float(f"{r2.pvalue:.4e}"),
        }

    # Select top mutually positive non-polyproline motifs strictly from training-shrunken averages (Yeast + Human)
    non_poly_ranked = sorted(
        [m for m in shared_epa if n_pro(m) <= 1 and y_epa_sc[m] > 0.0 and e_epa_sc[m] > 0.0],
        key=lambda m: -(y_epa_sc[m] + e_epa_sc[m]),
    )
    panel_conserved = ["P-P-P", "D-P-P", "P-D-I", "P-G-P", "D-D-P"] + non_poly_ranked[:10]
    # Deduplicate preserving order
    panel_conserved = list(dict.fromkeys(panel_conserved))

    # Held-out unshrunken refit in BOTH species for those motifs
    ds_eif = extract_paired_guide_dataset(gene_info, counts=cnt_hs, periodic_3p=off_hs, train_set=tr_hs, eval_primary_set=ev_hs, eval_aa7_set=aa7_hs, fam_map=fam_hs, guide_pairs=[("g1", "EIF5A_g1", "NT_g1"), ("g2", "EIF5A_g2", "NT_g2")], min_tot_reads=hs_conf["contrasts"]["EIF5A_KO_vs_NT"]["min_tot_reads"])
    ds_dohh = extract_paired_guide_dataset(gene_info, counts=cnt_hs, periodic_3p=off_hs, train_set=tr_hs, eval_primary_set=ev_hs, eval_aa7_set=aa7_hs, fam_map=fam_hs, guide_pairs=[("g1", "DOHH_g1", "NT_g1"), ("g2", "DOHH_g2", "NT_g2")], min_tot_reads=hs_conf["contrasts"]["DOHH_KO_vs_NT"]["min_tot_reads"])
    ds_nt = extract_paired_guide_dataset(gene_info, counts=cnt_hs, periodic_3p=off_hs, train_set=tr_hs, eval_primary_set=ev_hs, eval_aa7_set=aa7_hs, fam_map=fam_hs, guide_pairs=[("ng", "NT_g1", "NT_g2")], min_tot_reads=hs_conf["contrasts"]["NT_g1_vs_NT_g2"]["min_tot_reads"])

    te89 = ds89["eval_primary"]
    ref_yeast = m89.refit_motifs_heldout(
        panel_conserved, te89["X"], te89["k"], te89["n"], te89["gid"],
        family_id={g: te89["fams"][g] for g in range(len(te89["orf_ids"]))},
        triad="epa", pos_coords=(te89["ds"], te89["de"]), n_boot=200, max_dropped_frac=0.05, seed=202617,
    )
    # Build human refit using EIF5A rho_hat & trained EIF5A model on human VAULT_FINAL
    eif_cv = hs_conf["contrasts"]["EIF5A_KO_vs_NT"]["cv_scores"]
    m_hs_eif = RiboTriadModel(
        RiboTriadConfig(
            ridge_o2=float(eif_cv["ridge_o2"]), ridge_tri2=float(eif_cv["ridge_tri2"]),
            min_tri2_count=int(hs_conf["contrasts"]["EIF5A_KO_vs_NT"]["selected_min_tri2_count"]),
            init_max_iter=2500,
        )
    ).fit(
        ds_eif["train"]["X"], ds_eif["train"]["k"], ds_eif["train"]["n"], ds_eif["train"]["gid"],
        pos_coords=(ds_eif["train"]["ds"], ds_eif["train"]["de"]),
    )
    te_hs_e = ds_eif["eval_primary"]
    ref_hs_e = m_hs_eif.refit_motifs_heldout(
        panel_conserved, te_hs_e["X"], te_hs_e["k"], te_hs_e["n"], te_hs_e["gid"],
        family_id={g: te_hs_e["fams"][g] for g in range(len(te_hs_e["comp_ids"]))},
        triad="epa", pos_coords=(te_hs_e["ds"], te_hs_e["de"]), n_boot=200, max_dropped_frac=0.05, seed=202617,
    )
    by_y_ref = {r["motif"]: r for r in ref_yeast}
    by_h_ref = {r["motif"]: r for r in ref_hs_e}
    conserved_panel_rows = [
        {"motif": m, "n_prolines": n_pro(m), "yeast_vault_final": by_y_ref[m], "human_eif5a_vault_final": by_h_ref[m]}
        for m in panel_conserved
    ]

    # 4. H_novel_zeroshot (Secondary predictive cross-species transfer)
    zeroshot_out = {}
    for target_name, ds_targ, rho_targ in (
        ("EIF5A_KO_vs_NT", ds_eif, float(hs_conf["contrasts"]["EIF5A_KO_vs_NT"]["rho_hat"])),
        ("DOHH_KO_vs_NT", ds_dohh, float(hs_conf["contrasts"]["DOHH_KO_vs_NT"]["rho_hat"])),
        ("NT_g1_vs_NT_g2_null", ds_nt, float(hs_conf["contrasts"]["NT_g1_vs_NT_g2"]["rho_hat"])),
    ):
        te_t = ds_targ["eval_primary"]
        off_y_eif = yeast_aa_offset_on_human(m89, te_t["X"], include_o3=not use_o2_fallback)
        off_y_3at = yeast_aa_offset_on_human(m_3at, te_t["X"], include_o3=not use_o2_fallback)
        q_null = eval_heldout_qll(np.zeros(len(te_t["X"])), te_t["k"], te_t["n"], te_t["gid"], rho_hat=rho_targ)
        q_y = eval_heldout_qll(off_y_eif, te_t["k"], te_t["n"], te_t["gid"], rho_hat=rho_targ)
        q_3 = eval_heldout_qll(off_y_3at, te_t["k"], te_t["n"], te_t["gid"], rho_hat=rho_targ)
        boot = bootstrap_family_contrasts(
            {"yeast_eif5a": q_y["gene_qll"], "yeast_3at": q_3["gene_qll"], "null": q_null["gene_qll"]},
            te_t["fams"],
            [("yeast_eif5a_vs_null", "yeast_eif5a", "null"), ("yeast_3at_vs_null", "yeast_3at", "null"), ("yeast_eif5a_vs_yeast_3at", "yeast_eif5a", "yeast_3at")],
            n_boot=2000, seed=202617,
        )
        zeroshot_out[target_name] = {
            "n_eval_blocks": len(te_t["comp_ids"]),
            "deviance_explained_yeast_eif5a": round(q_y["deviance_explained"], 6),
            "gene_pearson_r_median_yeast_eif5a": round(q_y["gene_pearson_r_median"], 5),
            "contrasts": boot,
        }

    zs_pass = bool(
        zeroshot_out["EIF5A_KO_vs_NT"]["contrasts"]["yeast_eif5a_vs_null"]["ci_strictly_pos"]
        and zeroshot_out["DOHH_KO_vs_NT"]["contrasts"]["yeast_eif5a_vs_null"]["ci_strictly_pos"]
        and zeroshot_out["EIF5A_KO_vs_NT"]["contrasts"]["yeast_eif5a_vs_yeast_3at"]["ci_strictly_pos"]
        and zeroshot_out["DOHH_KO_vs_NT"]["contrasts"]["yeast_eif5a_vs_yeast_3at"]["ci_strictly_pos"]
    )
    zeroshot_out["H_novel_zeroshot_PASS"] = zs_pass
    zeroshot_out["note"] = "Per §5.3.3, secondary predictive zero-shot outcome is reported transparently alongside primary motif conservation H_novel_primary."

    payload = {
        "cohort": "Yeast (GSE89704 + GSE91064 + GSE115161) <-> Human (GSE132007)",
        "status": "CONFIRMATORY_V10_LOCKED_PREREG",
        "H_novel_primary": h_novel_primary,
        "H_novel_dohh": h_novel_dohh,
        "H_novel_zeroshot": zeroshot_out,
        "polyproline_vs_nonpolyproline_stratification": {
            "polyproline_ge2P": sub_corr(poly_p),
            "non_polyproline_le1P": sub_corr(non_poly),
            "zero_proline_0P": sub_corr(zero_p),
            "conserved_panel_unshrunken_refits": conserved_panel_rows,
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[P2.3c] Conservation complete in {payload['elapsed_sec']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
