#!/usr/bin/env python3
"""Master Programmatic Summary Aggregator for RiboTriad v1.0 Phase 2 (P2.4).

Reads ALL verified v1.0 Phase 2 JSON artifacts programmatically (zero hard-coded numbers):
  1. results/v10_gse89704_tech.json         (non-confirmatory technical illustration)
  2. results/v10_gse91064_confirmatory.json (Cohort 2: yeast 5PSeq + reportable O3 null)
  3. results/v10_gse115162_confirmatory.json(Cohort 4: yeast 3-AT Order-1 specificity control)
  4. results/v10_gse132007_confirmatory.json(Cohort 3: human HCT116 EIF5A & DOHH KO + guides)
  5. results/v10_conservation_yeast_human.json (Headline H_novel yeast<->human conservation)
  6. results/v10_comparators_benchmark.json (VAULT_FINAL NB2 Ribo-DT, GBDT, MLP, Riboformer)

Writes:
  results/v10_phase2_master_summary.json
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results"
OUT_JSON = RESULTS_DIR / "v10_phase2_master_summary.json"


def _assert_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _assert_finite(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _assert_finite(v, f"{path}[{i}]")


def _load(name: str) -> Dict[str, Any]:
    data = json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))
    _assert_finite(data, name)
    return data


def main() -> None:
    g89_qc = _load("v10_gse89704_fastq_qc.json")
    g89_tech = _load("v10_gse89704_tech.json")
    g91_qc = _load("v10_gse91064_fastq_qc.json")
    g91_conf = _load("v10_gse91064_confirmatory.json")
    g115_qc = _load("v10_gse115162_fastq_qc.json")
    g115_conf = _load("v10_gse115162_confirmatory.json")
    g132_qc = _load("v10_gse132007_fastq_qc.json")
    g132_conf = _load("v10_gse132007_confirmatory.json")
    cons = _load("v10_conservation_yeast_human.json")
    comp = _load("v10_comparators_benchmark.json")

    ta = g89_tech["test_a_length_stratification_and_nulls"]
    tb = g89_tech["test_b_position_basis_ablation"]["matched_rho_hat_comparison"]
    tc = g89_tech["test_c_anticircular_queue_masking"]
    lit = g89_tech["test_e_primary_motif_tables_and_literature"]["literature_benchmarks"]

    g89_summary = {
        "evidentiary_status": g89_tech["status"],
        "fastq_samples_n": len(g89_qc["samples"]),
        "dev_periodic_3p_lengths": list(g89_tech["dev_offset_calibration"]["periodic_3p_offsets"].keys()),
        "read_length_shift": g89_tech["read_length_shift"],
        "all_calibrated": {
            "n_eval_primary_genes": ta["all_calibrated"]["n_eval_primary_genes"],
            "n_eval_aa7_genes": ta["all_calibrated"]["n_eval_aa7_genes"],
            "cv_scores": ta["all_calibrated"]["cv_scores"],
            "level_metrics": ta["all_calibrated"]["level_metrics"],
            "contrasts_primary": ta["all_calibrated"]["contrasts_primary"],
            "contrasts_aa7": ta["all_calibrated"]["contrasts_aa7"],
        },
        "long_27_30_o3_vs_o2": ta["long_27_30"]["contrasts_primary"]["o3_vs_o2"],
        "short_20_22_o3_vs_o2": ta["short_20_22_min10"]["contrasts_primary"]["o3_vs_o2"],
        "neg_ctrl_wt1_vs_wt2_o3_vs_o2": ta["neg_ctrl_WT1_vs_WT2_min10"]["contrasts_primary"]["o3_vs_o2"],
        "neg_ctrl_ko1_vs_ko2_o3_vs_o2": ta["neg_ctrl_eIF5Ad1_vs_eIF5Ad2_min10"]["contrasts_primary"]["o3_vs_o2"],
        "position_basis_ablation": tb,
        "queue_masking_o3_vs_o2": {
            "n_pause_motifs": tc["n_pause_motifs_from_train_plus_external"],
            "mask_7_to_13": tc["mask_upstream_7_to_13"]["contrasts_primary"]["o3_vs_o2"],
            "mask_5_to_15": tc["mask_upstream_5_to_15"]["contrasts_primary"]["o3_vs_o2"],
        },
        "external_benchmarks_vs_schuller_in_vivo": {
            "pelechano_2017_5pseq_vs_bg_auroc": lit["pelechano_2017_5pseq_vs_bg"]["total_effect_vs_ctrl"]["auroc"],
            "pelechano_2017_5pseq_vs_sxe_auroc": lit["pelechano_2017_5pseq_vs_sxe_ctrl"]["total_effect_vs_ctrl"]["auroc"],
            "schuller_2017_in_vitro_tripeptides_auroc": lit["schuller_2017_in_vitro_tripeptides_vs_bg"]["total_effect_vs_ctrl"]["auroc"],
            "schuller_2017_in_vitro_dipeptides_auroc": lit["schuller_2017_in_vitro_dipeptides_vs_ctrl"]["auroc"],
            "schuller_2017_in_vivo_internal_consistency_auroc": lit["schuller_2017_in_vivo_named_internal_consistency_only"]["total_effect_vs_ctrl"]["auroc"],
        },
        "top_unshrunken_epa_vault_final": g89_tech["test_e_primary_motif_tables_and_literature"]["epa_primary_table"][:10],
    }

    g91_summary = {
        "evidentiary_status": g91_conf["status"],
        "strain_and_protocol_note": g91_conf["strain_and_protocol_note"],
        "fastq_samples_n": len(g91_qc["samples"]),
        "dev_5p_calibrated_d_star_nt": g91_conf["dev_5p_offset_calibration"]["calibrated_d_star_nt"]
        if "calibrated_d_star_nt" in g91_conf["dev_5p_offset_calibration"]
        else g91_conf["dev_5p_offset_calibration"]["calibrated_d_star_5p_to_asite_nt"],
        "contrasts": {
            cname: {
                "n_eval_primary_genes": cval["n_eval_primary_genes"],
                "n_eval_aa7_genes": cval["n_eval_aa7_genes"],
                "lbfgs_all_success": cval["lbfgs_all_success"],
                "contrasts_primary": cval["contrasts_primary"],
                "contrasts_aa7": cval["contrasts_aa7"],
                "reportable_order3_outcome": cval["reportable_order3_outcome"],
            }
            for cname, cval in g91_conf["contrasts"].items()
        },
        "cross_replicate_transfer": g91_conf["cross_replicate_transfer"],
        "cross_assay_concordance": g91_conf["cross_assay_concordance"],
    }

    def _arm_3at(arm: Dict[str, Any]) -> Dict[str, Any]:
        c = arm["contrast_3AT_vs_WT"]
        nc = arm["neg_ctrl_WT1_vs_WT2"]
        return {
            "subseries": arm["subseries"],
            "dev_periodic_3p_offsets": arm["dev_offset_calibration"]["periodic_3p_offsets"],
            "n_eval_primary_genes": c["n_eval_primary_genes"],
            "lbfgs_all_success": c["lbfgs_all_success"],
            "contrasts_primary": c["contrasts_primary"],
            "contrasts_aa7": c["contrasts_aa7"],
            "order1_specificity_metrics": c["order1_specificity_metrics"],
            "histidine_top5": c["histidine_asite_analysis"]["top_10_asite_o1_codons"][:5],
            "histidine_auroc": c["histidine_asite_analysis"]["his_vs_other59_o1_auroc"],
            "his_codon_ranks": c["histidine_asite_analysis"]["his_codon_ranks_out_of_61"],
            "histidine_unshrunken_refit": c["histidine_asite_analysis"]["vault_final_unshrunken_asite_refit"],
            "neg_ctrl_wt1_vs_wt2": {
                "contrasts_primary": nc["contrasts_primary"],
                "order1_specificity_metrics": nc["order1_specificity_metrics"],
            },
        }

    g115_summary = {
        "evidentiary_status": g115_conf["status"],
        "preregistered_role": g115_conf["preregistered_role"],
        "fastq_samples_n": len(g115_qc["samples"]),
        "primary_arm_chxtig": _arm_3at(g115_conf["primary_arm_chxtig"]),
        "secondary_arm_chx": _arm_3at(g115_conf["secondary_arm_chx"]),
    }

    g132_summary = {
        "evidentiary_status": g132_conf["status"],
        "guide_batch_design_note": g132_conf["guide_batch_design_note"],
        "fastq_samples_n": len(g132_qc["samples"]),
        "dev_periodic_3p_offsets": g132_conf["dev_offset_calibration"]["periodic_3p_offsets"],
        "contrasts": {
            cname: {
                "n_eval_unique_genes": cval["n_eval_unique_genes"],
                "n_eval_gene_guide_blocks": cval["n_eval_gene_guide_blocks"],
                "primary_human_model": cval["primary_human_model"],
                "fallback_to_all_pairs_triggered": cval["fallback_to_all_pairs_triggered"],
                "n_active_tri2_at_min15": cval["n_active_tri2_at_min15"],
                "selected_min_tri2_count": cval["selected_min_tri2_count"],
                "lbfgs_all_success": cval["lbfgs_all_success"],
                "lbfgs_status": cval["lbfgs_status"],
                "level_metrics": cval["level_metrics"],
                "contrasts_primary": cval["contrasts_primary"],
                "contrasts_aa7": cval["contrasts_aa7"],
                "top_unshrunken_epa": cval["motif_tables"]["epa_primary_table"][:10],
            }
            for cname, cval in g132_conf["contrasts"].items()
        },
        "between_guide_transfer_n2": g132_conf["between_guide_transfer_n2"],
    }

    comp_summary = {
        "benchmark": comp["benchmark"],
        "note": comp["note"],
        "datasets": {
            dname: {
                "has_xrep": dval["has_xrep"],
                "primary_rt_level": dval["primary_rt_level"],
                "n_train_sites": dval["n_train_sites"],
                "n_test_sites": dval["n_test_sites"],
                "n_test_genes": dval["n_test_genes"],
                "rho_hat": dval["rho_hat"],
                "gpu_device": dval["gpu_meta"]["device"],
                "gbdt_best_iter": dval["gbdt_best_iter"],
                "model_metrics": dval["model_metrics"],
                "family_bootstrap_contrasts": dval["family_bootstrap_contrasts"],
            }
            for dname, dval in comp["datasets"].items()
        },
    }

    master = {
        "version": "v1.0-phase2",
        "preregistration": "splits/V10_EXTERNAL_PREREGISTRATION.md (tag v1.0-prereg)",
        "frozen_v06_confirmatory_intact": "results/v06_vault_final_confirmatory.json (audited prior to Phase 2)",
        "gse89704_technical_illustration": g89_summary,
        "gse91064_yeast_5pseq_confirmatory": g91_summary,
        "gse115162_yeast_3at_specificity_control": g115_summary,
        "gse132007_human_ko_confirmatory": g132_summary,
        "cross_kingdom_conservation_H_novel": {
            "evidentiary_status": cons["status"],
            "H_novel_primary": cons["H_novel_primary"],
            "H_novel_dohh": cons["H_novel_dohh"],
            "H_novel_zeroshot": cons["H_novel_zeroshot"],
            "polyproline_vs_nonpolyproline_stratification": {
                k: v for k, v in cons["polyproline_vs_nonpolyproline_stratification"].items()
                if k != "conserved_panel_unshrunken_refits"
            },
            "conserved_panel_unshrunken_refits": cons["polyproline_vs_nonpolyproline_stratification"]["conserved_panel_unshrunken_refits"],
        },
        "vault_final_comparators_benchmark": comp_summary,
    }
    _assert_finite(master, "master")
    OUT_JSON.write_text(json.dumps(master, indent=2), encoding="utf-8")
    print(f"[P2.4] Master summary written cleanly -> {OUT_JSON} ({OUT_JSON.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
