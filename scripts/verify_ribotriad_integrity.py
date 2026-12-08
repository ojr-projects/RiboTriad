#!/usr/bin/env python3
"""Standalone non-mutating integrity verifier for RiboTriad (promoted from Track 05 AUDIT 3)."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
SCRIPTS = ROOT / "scripts"
SPLITS = ROOT / "splits"
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_05_WEFT_RIBO_AUDIT_3.md"
PREREG = SPLITS / "VAULT_FINAL_PREREGISTRATION.md"

PRIM = "primary_multi_mapping_purged"
AA7 = "sensitivity_aa7mer_homology_purged"
FULL = "sensitivity_full_unpurged"

sys.path.insert(0, str(SCRIPTS))
from ribo_v06_vault_final_runner import score_vault_claims  # noqa: E402


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_md_tables(md_text: str) -> List[List[str]]:
    rows: List[List[str]] = []
    lines = md_text.splitlines()
    for i, ln in enumerate(lines):
        s = ln.strip()
        if not (s.startswith("|") and s.endswith("|")):
            continue
        cells = [c.strip() for c in s.strip("|").split("|")]
        if all(c.replace("-", "").replace(":", "") == "" for c in cells):
            continue
        if i + 1 < len(lines):
            nxt = lines[i + 1].strip()
            if nxt.startswith("|") and all(c.strip().replace("-", "").replace(":", "") == "" for c in nxt.strip("|").split("|")):
                continue
        rows.append(cells)
    return rows


def fmt_ci(d: Dict) -> str:
    return f"`{d['dLL']:+.2f} [{d['ci95'][0]:+.2f}, {d['ci95'][1]:+.2f}]`"


def fmt_s1_cell(d: Dict) -> str:
    return f"`r={d['pearson_r']:.4f} / rho={d['spearman_rho']:.4f} ({d['top20_same_sign']}, z2={d['top20_same_sign_and_abs_z_ge_2']})`"


def walk_success(obj: Any) -> List[bool]:
    out: List[bool] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k == "success" and isinstance(v, bool):
                out.append(v)
            else:
                out.extend(walk_success(v))
    elif isinstance(obj, list):
        for v in obj:
            out.extend(walk_success(v))
    return out


def main() -> int:
    vf_path = RES / "v06_vault_final_confirmatory.json"
    log_path = RES / "v06_vault_final_confirmatory_stdout.log"
    vf = json.loads(vf_path.read_text(encoding="utf-8"))
    handoff_text = HANDOFF.read_text(encoding="utf-8")
    md_rows = parse_md_tables(handoff_text)

    checks: List[Tuple[str, bool, str]] = []

    def chk(label: str, ok: bool, detail: str) -> None:
        checks.append((label, ok, detail))

    locked_all = {
        "splits/VAULT_FINAL_PREREGISTRATION.md": "cc4960ac6efdb9f297efae9c050d852a89cbc9e6a463f28f38fe53d468d44211",
        "scripts/ribo_v06_vault_final_runner.py": "fdc3947ef626aa577b916968716cb2c4eb76a318607445f981bbe2b9c31ae55e",
        "splits/vault_final_paralog_purge.json": "48b4ef3f1003127887cc755279d05897436d900872eab1c84494b6ba31f440e1",
        "scripts/ribo_v06_vault_paralog_audit.py": "49cc452dd17582d8517a5f8228ecab04cc68ae0683dbd7e132be5735a2586622",
        "splits/yeast_paralog_clusters.json": "d09f74993d16487feb4c35d33b9145c86b638aadd8fde53f6dd2be83634ffb01",
        "scripts/ribo_v02_harmonic_skat_gate.py": "0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1",
        "scripts/ribo_v06_val_dev_runner.py": "c82ac13582624ca2de04655262c491b7fcf2f4cf88b003879d34c0dd60dcdd1b",
        "scripts/ribo_v06_mlp_gpu_worker.py": "c1f187451e849cff3d1aeeca38604becef4d25f2c3289b5662a7a93befcaabb2",
        "scripts/ribo_v06_yeast_pass3.py": "90d73f11e6dabac60defbf98bd38573d86cde30f684a477a0d736ea86fafe938",
        "results/v06_vault_runner_valdev_regression.json": "93bf68c627c988d19970ebff018ffb239f067e235c978ce7dbf90cda6191a49c",
        "scripts/verify_audit3_preunseal.py": "67d22bee0d338492305a2ad7e2a00f3a506fb32194b89cdcd55033c0e2b47137",
        "results/v06_vault_final_confirmatory.json": "3228c5ab36cd0cac4f943e084b7a152c71256a2619bcb87dc2c26b0c8209e388",
        "results/v06_vault_final_confirmatory_stdout.log": "56d4f770c8b3a36042c0455fa537da4bee21a579ae58562e28b86dec46f42bb1",
        "scripts/verify_audit3_confirmatory.py": "2c961c05866bf2df4a5dbc79453335ddcc2b83667e3c875ad3076b03815d6f8a",
    }
    digests = {rel: sha256_file(ROOT / rel) for rel in locked_all}
    for rel, exp_dig in locked_all.items():
        chk(f"frozen.sha256.{rel}", digests[rel] == exp_dig, f"got {digests[rel]} vs {exp_dig}")
        chk(f"handoff.sha256.{rel}", digests[rel] in handoff_text, f"missing {digests[rel]} in handoff")

    ish = vf.get("input_sha256s", {})
    chk("s30.input_sha256.engine", ish.get("engine_sha256") == digests["scripts/ribo_v02_harmonic_skat_gate.py"], str(ish.get("engine_sha256")))
    chk("s30.input_sha256.runner", ish.get("runner_sha256") == digests["scripts/ribo_v06_vault_final_runner.py"], str(ish.get("runner_sha256")))
    chk("s30.input_sha256.prereg", ish.get("prereg_sha256") == digests["splits/VAULT_FINAL_PREREGISTRATION.md"], str(ish.get("prereg_sha256")))
    chk("s30.input_sha256.paralog_clusters", ish.get("paralog_clusters_sha256") == digests["splits/yeast_paralog_clusters.json"], str(ish.get("paralog_clusters_sha256")))
    chk("s30.input_sha256.vault_purge", ish.get("vault_purge_sha256") == digests["splits/vault_final_paralog_purge.json"], str(ish.get("vault_purge_sha256")))

    succ = walk_success(vf)
    chk("s30.lbfgs_33_of_33", len(succ) == 33 and all(succ), f"len={len(succ)}, true={sum(succ)}")

    oc = vf["orf_counts"]
    sc_cnt = vf["subset_counts"]
    chk("counts.orf", oc["total_nuclear_orfs"] == 6008 and oc["DEV_valid_single_exon"] == 2806 and oc["VAL_DEV_valid_single_exon"] == 1415 and oc["VAULT_FINAL_valid_single_exon"] == 1356, str(oc))
    chk("counts.subsets", sc_cnt["n_train_orfs"] == 4221 and sc_cnt["n_eval_orfs_total"] == 1356 and sc_cnt["n_primary_multi_mapping_purged"] == 1264 and sc_cnt["n_aa7mer_sensitivity_ge_020_retained"] == 1234, str(sc_cnt))

    recomputed_sc = score_vault_claims(vf)
    chk("scorecard.inmem_exact", recomputed_sc == vf["scorecard"], "score_vault_claims(vf) != vf['scorecard']")

    def find_row(col0_sub: str, col1_sub: str, min_cols: int) -> List[str] | None:
        for row in md_rows:
            if len(row) >= min_cols and col0_sub in row[0] and col1_sub in row[1]:
                return row
        return None

    for r in recomputed_sc["primary_rows"] + recomputed_sc["secondary_rows"]:
        fam, sp, met = r["family"], r["split"], r["metric"]
        sp_lbl = {"pooled": "Pooled", "B1_to_B2": "`B1 -> B2`", "B2_to_B1": "`B2 -> B1`"}.get(sp, f"`{sp}`")
        fam_lbl = f"**{fam} {sp_lbl}**"
        row = find_row(fam_lbl, f"`{met}`", 7)
        if row is None:
            chk(f"pos_table2.{fam}.{sp}.{met}", False, f"missing ({fam_lbl}, `{met}`)")
            continue
        if fam in ("P1", "P2"):
            exp_p, exp_a, exp_f = fmt_ci(r["subsets"][PRIM]), fmt_ci(r["subsets"][AA7]), fmt_ci(r["subsets"][FULL])
            chk(f"pos_table2.{fam}.{sp}.{met}.cells", row[3] == exp_p and row[4] == exp_a and row[5] == exp_f,
                f"got ({row[3]}, {row[4]}, {row[5]})")
        elif fam == "S1":
            exp_p = f"`r={r['subsets'][PRIM]['pearson_r']:.4f} / rho={r['subsets'][PRIM]['spearman_rho']:.4f} (null {r['subsets'][PRIM]['max_null_r']:.4f} / {r['subsets'][PRIM]['max_null_spearman_rho']:.4f})`"
            exp_a = f"`r={r['subsets'][AA7]['pearson_r']:.4f} / rho={r['subsets'][AA7]['spearman_rho']:.4f} (null {r['subsets'][AA7]['max_null_r']:.4f} / {r['subsets'][AA7]['max_null_spearman_rho']:.4f})`"
            exp_f = f"`r={r['subsets'][FULL]['pearson_r']:.4f} / rho={r['subsets'][FULL]['spearman_rho']:.4f} (null {r['subsets'][FULL]['max_null_r']:.4f} / {r['subsets'][FULL]['max_null_spearman_rho']:.4f})`"
            chk(f"pos_table2.S1.{sp}.{met}.cells", row[3] == exp_p and row[4] == exp_a and row[5] == exp_f,
                f"got ({row[3]}, {row[4]}, {row[5]})")
        elif fam == "S2":
            for s_idx, sub in [(3, PRIM), (4, AA7), (5, FULL)]:
                d_s = r["subsets"][sub]
                exp_s = f"`O1 {d_s['v06_vs_O1']['dLL']:+.2f}; D21 {d_s['v06_vs_Dense21']['dLL']:+.2f} [{d_s['v06_vs_Dense21']['ci95'][0]:+.2f}, {d_s['v06_vs_Dense21']['ci95'][1]:+.2f}]`"
                chk(f"pos_table2.S2.{sp}.{sub}.cell", row[s_idx] == exp_s, f"got {row[s_idx]}")

    s1_null = vf["S1_null_concordance_pooled_design"]
    s1_real = vf["S1_disjoint_gene_cell_concordance"]
    for cname, data_src in [(c, s1_null[c]["subsets"]) for c in ("WT1_vs_WT2", "d1_vs_d2", "Swapped_d1WT2_vs_WT1d2", "Batch_B1_vs_B2")]:
        for sub, slbl in [(PRIM, "`primary`"), (AA7, "`aa7mer`")]:
            row = find_row(f"**`{cname}`**", slbl, 5)
            chk(f"pos_table3a.{cname}.{sub}.found", row is not None, f"missing {cname} {slbl}")
            if row is not None:
                c2 = fmt_s1_cell(data_src[sub]["order2_all21_post_o1"])
                c3e = fmt_s1_cell(data_src[sub]["order3_epa_only_post_uncapped_o2"])
                c3t = fmt_s1_cell(data_src[sub]["order3_tri2_post_uncapped_o2"])
                chk(f"pos_table3a.{cname}.{sub}.cells", row[2] == c2 and row[3] == c3e and row[4] == c3t, f"got {(row[2], row[3], row[4])}")

    for sp, rlbl in [("pooled", "`Real P1 Pooled`"), ("B1_to_B2", "`Real P2 B1->B2`"), ("B2_to_B1", "`Real P2 B2->B1`")]:
        for sub, slbl in [(PRIM, "`primary`"), (AA7, "`aa7mer`")]:
            row = find_row(f"**{rlbl}**", slbl, 5)
            chk(f"pos_table3a.{sp}.{sub}.found", row is not None, f"missing {sp} {slbl}")
            if row is not None:
                c2 = fmt_s1_cell(s1_real[sub][sp]["order2_all21_post_o1"])
                c3e = fmt_s1_cell(s1_real[sub][sp]["order3_epa_only_post_uncapped_o2"])
                c3t = fmt_s1_cell(s1_real[sub][sp]["order3_tri2_post_uncapped_o2"])
                chk(f"pos_table3a.{sp}.{sub}.cells", row[2] == c2 and row[3] == c3e and row[4] == c3t, f"got {(row[2], row[3], row[4])}")

    for cname in ("WT1_vs_WT2", "d1_vs_d2", "Swapped_d1WT2_vs_WT1d2"):
        for sub, slbl in [(PRIM, "`primary`"), (AA7, "`aa7mer`"), (FULL, "`full`")]:
            row = find_row(f"**S2 `{cname}`**", slbl, 6)
            chk(f"pos_table3b.{cname}.{sub}.found", row is not None, f"missing S2 row {cname} {slbl}")
            if row is not None:
                nsub = vf["S2_negative_controls"][cname]["subsets"][sub]
                e_d21, e_vo1, e_vd21 = fmt_ci(nsub["Dense21_vs_O1"]), fmt_ci(nsub["v06_vs_O1"]), fmt_ci(nsub["v06_vs_Dense21"])
                chk(f"pos_table3b.{cname}.{sub}.cells", row[2] == e_d21 and row[3] == e_vo1 and row[4] == e_vd21,
                    f"got {(row[2], row[3], row[4])}")

    status_text = (ROOT / "STATUS.md").read_text(encoding="utf-8")
    readme_text = (ROOT / "README.md").read_text(encoding="utf-8")
    nb_lines = (ROOT / "LAB_NOTEBOOK.md").read_text(encoding="utf-8").splitlines()
    nb_a3_idx = next(i for i, ln in enumerate(nb_lines) if ln.startswith("## `AUDIT 3` — `VAULT_FINAL`"))
    nb_a3_text = "\n".join(nb_lines[nb_a3_idx:])

    for doc_lbl, txt in [
        ("handoff", handoff_text),
        ("status", status_text),
        ("readme", readme_text),
        ("lab_notebook_a3", nb_a3_text),
    ]:
        chk(f"wording.{doc_lbl}.s27_valdev", "demoted" in txt and "-253.92" in txt and "-43.30" in txt, f"T05-S27 in {doc_lbl}")
        chk(f"wording.{doc_lbl}.s33_mlp3seed", "-500.97" in txt and "-473.89" in txt, f"T05-S33 in {doc_lbl}")
        chk(f"wording.{doc_lbl}.no_mechanistic", "mechanistic" not in txt.lower(), f"forbidden mechanistic in {doc_lbl}")

    archive_ok = (ROOT / "docs" / "audit" / "AUDIT_LOG_TRACK05_ARCHIVE.md").is_file()
    chk("archive.audit_log_present", archive_ok, "AUDIT_LOG_TRACK05_ARCHIVE.md present")
    chk("archive.handoffs_all6", len(list((ROOT / "docs" / "audit").glob("HANDOFF_05_WEFT_RIBO_*.md"))) == 6, "all 6 handoffs present")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_tot = len(checks)
    for label, ok, detail in checks:
        if not ok:
            print(f"[FAIL] {label}: {detail}")
    print(f"RiboTriad Standalone Integrity & Parity Verification: {n_pass}/{n_tot} checks PASSED.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    raise SystemExit(main())
