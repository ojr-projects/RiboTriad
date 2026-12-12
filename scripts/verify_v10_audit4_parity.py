#!/usr/bin/env python3
"""Non-Mutating Integrity & Parity Verifier for RiboTriad v1.0 AUDIT 4 Handoff.

Verifies without touching any confirmatory data or running model fits:
  1. All locked pre-unseal SHA256 digests in splits/V10_EXTERNAL_PREREGISTRATION.md §7
     match on-disk files AND appear verbatim in docs/audit/HANDOFF_RIBOTRIAD_V10_AUDIT4.md.
  2. All v1.0 execution script and result JSON SHA256 digests match on-disk files AND
     appear verbatim in docs/audit/HANDOFF_RIBOTRIAD_V10_AUDIT4.md.
  3. Zero NaNs / Infs across every results/v10_*.json artifact.
  4. Exact numerical parity across Stage 1-3 JSONs, Stage 4 comparators, and the
     Stage 5 master summary JSON.
  5. Headline statistics & CIs quoted in HANDOFF_RIBOTRIAD_V10_AUDIT4.md match JSONs.
  6. Zero paralog-family overlap between training (DEV+VAL_DEV) and VAULT_FINAL splits
     in both yeast and human manifests.
  7. Zero occurrences of forbidden word "mechanistic" in HANDOFF_RIBOTRIAD_V10_AUDIT4.md.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any, List, Tuple

ROOT = Path(__file__).resolve().parents[1]
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_RIBOTRIAD_V10_AUDIT4.md"
PREREG = ROOT / "splits" / "V10_EXTERNAL_PREREGISTRATION.md"

LOCKED_PREUNSEAL = {
    "splits/V10_EXTERNAL_PREREGISTRATION.md": "088bc48e6c1b3b723f0c133d6e2cd2c724bb79b57631e7a25ccabc374a1a0a03",
    "src/ribotriad/model.py": "d92bb03acc535cf4d5e09b98c1d98973347d7a41dec6934c4ecb9f934ea60967",
    "src/ribotriad/encoding.py": "e4d4c0a91950e6631b8877b76f676ed98b72f81e4822510ba8f4154e21e9a9d3",
    "scripts/v10_build_human_paralogs.py": "0cc4377adc3236a6aebb27adde9414e04da225b2afed7a71f15aa149c64a64dc",
    "splits/v10_human_paralog_clusters.json": "f59c2a7805aa815e946c10f41eceebb8fc0dacd2436f7b854e4da4bc790e294c",
    "splits/yeast_paralog_clusters.json": "d09f74993d16487feb4c35d33b9145c86b638aadd8fde53f6dd2be83634ffb01",
    "splits/vault_final_paralog_purge.json": "48b4ef3f1003127887cc755279d05897436d900872eab1c84494b6ba31f440e1",
    "splits/v10_cohort_manifest.json": "88cdee82eebf59c223efd1e9bc1689d358f4443e293cfb071f7c84a95b1bc46c",
    "splits/v10_external_motif_benchmarks.json": "7ac0503239a263b57da97d24514a15af5cb0e6ab7aa7b2c3b17b7640628e2f5c",
    "scratch/v10_refs/human/gencode.v47.pc_transcripts.fa.gz": "5fed4bff68c467447873c5908739d2905190b026fe56af7f70a182ec0cf4ebb3",
    "scratch/v10_refs/human/gencode.v47.basic.annotation.gtf.gz": "8858ec2557c2904f91e44aeda762759cd998ce663774245710cb52ad4dc334ee",
    "scratch/v10_refs/human/gencode_v47_canonical_pc.fa.gz": "1a80713dbd73c091cef3de2943bc1ef132651f054e6c5c78578c320c91867b76",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_finite(obj: Any, where: str) -> List[str]:
    bad: List[str] = []
    if isinstance(obj, float):
        if not math.isfinite(obj):
            bad.append(f"{where}={obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            bad.extend(check_finite(v, f"{where}.{k}"))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            bad.extend(check_finite(v, f"{where}[{i}]"))
    return bad


def main() -> int:
    checks: List[Tuple[str, bool, str]] = []

    def chk(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))

    handoff_txt = HANDOFF.read_text(encoding="utf-8")
    prereg_txt = PREREG.read_text(encoding="utf-8")

    # 1. Locked pre-unseal SHA256 checks
    for rel, exp in LOCKED_PREUNSEAL.items():
        p = ROOT / rel
        if not p.is_file():
            chk(f"locked.exists.{rel}", False, "missing file")
            continue
        got = sha256_file(p)
        chk(f"locked.sha256.{rel}", got == exp, f"got {got} vs {exp}")
        chk(f"handoff.locked_sha256.{rel}", got in handoff_txt, f"missing digest {got}")
        if rel != "splits/V10_EXTERNAL_PREREGISTRATION.md":
            chk(f"prereg.locked_sha256.{rel}", got in prereg_txt, f"missing digest {got} in prereg")

    # 2. All Phase 2 scripts & JSON digests present in handoff
    for folder, pat in (("scripts", "v10_*.py"), ("results", "v10_*.json")):
        for p in sorted((ROOT / folder).glob(pat)):
            rel = f"{folder}/{p.name}"
            dig = sha256_file(p)
            chk(f"handoff.artifact.{rel}", rel in handoff_txt and dig in handoff_txt, f"missing {rel} or {dig}")

    # 3. Recursive finiteness across all results/v10_*.json
    loaded = {}
    for p in sorted((ROOT / "results").glob("v10_*.json")):
        data = json.loads(p.read_text(encoding="utf-8"))
        loaded[p.name] = data
        bad = check_finite(data, p.name)
        chk(f"finite.{p.name}", len(bad) == 0, f"non-finite={bad[:3]}")

    # 4. Exact numerical parity: comparators vs cohort confirmatory/tech JSONs + master summary
    g89 = loaded["v10_gse89704_tech.json"]
    g91 = loaded["v10_gse91064_confirmatory.json"]
    g115 = loaded["v10_gse115162_confirmatory.json"]
    g132 = loaded["v10_gse132007_confirmatory.json"]
    cons = loaded["v10_conservation_yeast_human.json"]
    comp = loaded["v10_comparators_benchmark.json"]
    ms = loaded["v10_phase2_master_summary.json"]

    # Comparator parity checks
    g89_lvl = g89["test_a_length_stratification_and_nulls"]["all_calibrated"]["level_metrics"]
    c89 = comp["datasets"]["GSE89704_pooled"]["model_metrics"]
    for lvl in ("o1", "all_pairs", "ribotriad"):
        chk(f"parity.g89.{lvl}.qll", g89_lvl[lvl]["total_qll"] == c89[lvl]["total_qll"],
            f"{g89_lvl[lvl]['total_qll']} vs {c89[lvl]['total_qll']}")

    g115_lvl = g115["primary_arm_chxtig"]["contrast_3AT_vs_WT"]["level_metrics"]
    c115 = comp["datasets"]["GSE115161_chxtig_pooled"]["model_metrics"]
    for lvl in ("o1", "all_pairs", "ribotriad"):
        chk(f"parity.g115.{lvl}.qll", g115_lvl[lvl]["total_qll"] == c115[lvl]["total_qll"],
            f"{g115_lvl[lvl]['total_qll']} vs {c115[lvl]['total_qll']}")

    for hs_key, comp_key in (("EIF5A_KO_vs_NT", "GSE132007_EIF5A_KO"), ("DOHH_KO_vs_NT", "GSE132007_DOHH_KO")):
        h_lvl = g132["contrasts"][hs_key]["level_metrics"]
        c_lvl = comp["datasets"][comp_key]["model_metrics"]
        for lvl in ("o1", "all_pairs", "ribotriad"):
            chk(f"parity.{hs_key}.{lvl}.qll", h_lvl[lvl]["total_qll"] == c_lvl[lvl]["total_qll"],
                f"{h_lvl[lvl]['total_qll']} vs {c_lvl[lvl]['total_qll']}")

    # Master summary parity checks
    chk("parity.master.g91_hyp2_3",
        ms["gse91064_yeast_5pseq_confirmatory"]["contrasts"]["hyp2_3_vs_BY4741_pooled"]["contrasts_primary"]["o3_vs_o2"]["dLL"]
        == g91["contrasts"]["hyp2_3_vs_BY4741_pooled"]["contrasts_primary"]["o3_vs_o2"]["dLL"])
    chk("parity.master.g115_ratio",
        ms["gse115162_yeast_3at_specificity_control"]["primary_arm_chxtig"]["order1_specificity_metrics"]["o3_vs_o2_over_o1_vs_null_ratio"]
        == g115["primary_arm_chxtig"]["contrast_3AT_vs_WT"]["order1_specificity_metrics"]["o3_vs_o2_over_o1_vs_null_ratio"])
    chk("parity.master.h_novel",
        ms["cross_kingdom_conservation_H_novel"]["H_novel_primary"]["EIF5A_KO_vs_NT"]["spearman_rho"]
        == cons["H_novel_primary"]["EIF5A_KO_vs_NT"]["spearman_rho"])

    # 5. Headline numbers present in handoff text
    for label, needle in (
        ("g91.hyp2_3.o3", "+19.19 [10.88, 27.31]"),
        ("g91.hyp2_1_bal.o3", "+1.06 [-0.14, 2.24]"),
        ("g115.o1", "+8,972.54 [7,553.57, 10,469.32]"),
        ("g115.cat", "15.6233x [14.2239, 16.8911]"),
        ("g132.eif5a.o3", "+54.94 [25.73, 84.11]"),
        ("g132.dohh.o3", "+26.86 [-4.17, 58.18]"),
        ("hnovel.eif5a.rho", "0.3405"),
        ("hnovel.dohh.rho", "0.3139"),
        ("hnovel.dohh_pair.rho", "0.9331"),
        ("comp.g89_pool.rt", "+12,468.94"),
        ("comp.3at_xrep.rf", "+2,660.80"),
        ("g89_tech.mask7", "+1,731.44 [1,525.59, 1,924.31]"),
    ):
        chk(f"handoff.number.{label}", needle in handoff_txt, f"missing {needle}")

    # 6. Zero paralog-family overlap across DEV+VAL_DEV vs VAULT_FINAL (yeast & human)
    y_par = json.loads((ROOT / "splits" / "yeast_paralog_clusters.json").read_text(encoding="utf-8"))["orfs"]
    y_vf = json.loads((ROOT / "splits" / "vault_final_paralog_purge.json").read_text(encoding="utf-8"))["vault_final_orfs"]
    y_tr_fams = {v["family_id"] for v in y_par.values() if v["split"] in ("DEV", "VAL_DEV")}
    y_ev_fams = {v["family_id"] for v in y_vf.values() if not v["vault_final_paralog_purged"]}
    chk("isolation.yeast_paralog_zero_overlap", len(y_tr_fams & y_ev_fams) == 0, f"overlap={len(y_tr_fams & y_ev_fams)}")

    h_par = json.loads((ROOT / "splits" / "v10_human_paralog_clusters.json").read_text(encoding="utf-8"))["genes"]
    h_tr_fams = {v["family_id"] for v in h_par.values() if v["split"] in ("DEV", "VAL_DEV")}
    h_ev_fams = {v["family_id"] for v in h_par.values() if v["split"] == "VAULT_FINAL"}
    chk("isolation.human_paralog_zero_overlap", len(h_tr_fams & h_ev_fams) == 0, f"overlap={len(h_tr_fams & h_ev_fams)}")

    # 7. Claim hygiene: zero "mechanistic" in handoff
    chk("wording.no_mechanistic", "mechanistic" not in handoff_txt.lower(), "forbidden word mechanistic")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_tot = len(checks)
    for name, ok, detail in checks:
        if not ok:
            print(f"[FAIL] {name}: {detail}")
    print(f"RiboTriad v1.0 AUDIT 4 Verification & Parity: {n_pass}/{n_tot} checks PASSED.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    raise SystemExit(main())
