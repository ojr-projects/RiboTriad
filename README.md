# `RiboTriad`

**Hierarchical conditional-binomial log-ratio decomposition (`O1` codons → `Dense21` amino-acid pairs → `Tri2_min1` contiguous double-triads) isolating transferable tripeptide ribosome-occupancy effects across unseen gene families.**

Promoted to its standalone flagship repository from `weft-hillclimb` Track `05_weft_ribo` after clearing **`AUDIT 1`–`AUDIT 3`** (`30/30` pre-registered primary gates PASS jointly on `VAULT_FINAL`, `33/33` L-BFGS `success=True`; source commits `58bd9a4` → `350e7b1` → `9174935` → `9819ec3`). See [`docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md`](docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md) and [`docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_3.md`](docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_3.md).

---

## Confirmatory Headline Summary (`GSE89704` Yeast `eIF5Ad` vs. `WT`, `VAULT_FINAL`)

Trained strictly on combined `DEV + VAL_DEV` (`4,221` single-exon nuclear SacCer3 ORFs, frozen `v0.6` hyperparameters, `1.9x` `DEV` 5-fold tuning size) and evaluated on paralog-purged `VAULT_FINAL` (`1,264` `primary_multi_mapping_purged` ORFs across `934` genes / `931` paralog families with ≥20 reads in pooled `P1`; `1,234` `sensitivity_aa7mer_homology_purged` ORFs; `1,356` full valid single-exon ORFs):

- **Order-3 Tripeptide Decomposition (Confirmed Unqualified, `T05-S34`):**
  - `v0.6_Primary` (`Dense21 + Tri(-2,-1,0) + Tri(-3,-2,-1)`) improves held-out multinomial/conditional-binomial log-likelihood above the full all-21 amino-acid-pair model (`Dense21`) across Pooled (`+1,429.47 [+1,266.26, +1,607.11]`), `B1 -> B2` (`+907.92 [+762.63, +1,059.71]`), and `B2 -> B1` (`+676.66 [+575.13, +790.59]`), and beats `DenseTriEPA15` (`+288.59 [+206.19, +368.11]`, `+162.94`, `+191.73`), `Dense21_AdjSyn`, `v05_Full`, `O1`, and the fold-0 `19`-round `GBDT` (`+1,322.01`, `+1,090.86`, `+1,213.67`).
  - **Negative Controls (`S2`, `3/3` PASS):** On `WT1_vs_WT2`, `d1_vs_d2`, and `Swapped_d1WT2_vs_WT1d2`, the Order-3 increment above `Dense21` is strictly negative with 95% CIs wholly below zero (`-701.16 [-837.80, -564.34]`, `-362.97 [-455.23, -272.52]`, `-494.01 [-632.19, -360.84]`).
  - **Gene-Disjoint Cell Concordance (`S1`):** Order-3 (`order3_epa_only_post_uncapped_o2` & `order3_tri2_post_uncapped_o2`) exceeds every in-run null contrast across Pooled and both cross-batch splits by both Pearson (`r = 0.4465–0.6518` vs `0.2009–0.2674` max null) and Spearman (`rho = 0.3819–0.6033` vs `0.1744–0.2277` max null).
- **Order-2 & Neural Comparator Scoping (`T05-S27`, `T05-S33`, `T05-S34`):**
  - `Dense21 - O1` gains are large (`+8,549.19` pooled, `+4,747.86` `B1->B2`, `+3,987.85` `B2->B1`), but non-treatment controls retain transferable Order-2 structure (`6.5%` on `d1_vs_d2` [`v0.6 - O1 = +194.12 [+14.24, +376.54]`, passing via the `< 10%` clause at `1.95%`], and `16.7%` on `Swapped`), and cross-batch Order-2 cell concordance exceeds the `Swapped` max null by Pearson (`0.5719` & `0.5961` vs `0.4735`) while falling below it by Spearman (`0.3613` & `0.3673` vs `0.3708` prim).
  - `v0.6_Primary` is an **interpretable** additive decomposition (`T05-S31`); against the ungated 3-seed GPU neural baseline (`MLP_3seed`), `v0.6` trails in the pooled design (`-500.97 [-703.41, -312.76]` prim, `-473.89 [-663.70, -286.28]` AA7) and is indistinguishable across batches (`+118.56 [-60.68, +300.62]`, `+52.61 [-115.67, +217.11]`). *(Prior `VAL_DEV` passed `32/32` gated claims noting `P1 MLP_3seed` was demoted pre-unseal by O.J.R. and would have failed at `-253.92` vs `-43.30`.)*
  - Secondary `Harm128Tri2_vs_Tri2` is a small replicated finding (`+24.21`, `+18.08`, `+28.24` primary) that does not replace `v0.6_Primary`.

---

## Installation & Quickstart (`ribotriad` v0.6.0)

Install the standalone estimator package in editable or standard mode (`numpy >= 1.24`, `scipy >= 1.10`):

```bash
pip install -e .
ribotriad demo
python3 -m unittest discover -s tests -v
```

```python
import ribotriad

model = ribotriad.RiboTriadModel().fit(X_codons, k_treat, n_tot, gene_id)
scores_o2 = model.score_heldout(X_test, k_test, n_test, gene_test, level="all_pairs")
scores_o3 = model.score_heldout(X_test, k_test, n_test, gene_test, level="ribotriad")
print(scores_o3["total_qll"] - scores_o2["total_qll"], model.top_motifs("tri2", top_k=10))
```

*(Note: `eval_heldout_qll` / `score_heldout` return `gene_qll` ordered by sorted `result["gene_ids"]`; pass a `{gene_id: family_id}` mapping plus `gene_ids=scores_o3["gene_ids"]` into `ribotriad.bootstrap_family_contrasts` when family IDs are not pre-sorted.)*

---

## Repository Structure

```text
RiboTriad/
├── AGENTS.md / CLAUDE.md       # Governance, confirmatory immutability, Mode C protocol
├── LAB_NOTEBOOK.md / STATUS.md # Complete R&D log + current Mode C readiness
├── pyproject.toml              # Installable ribotriad package configuration
├── src/ribotriad/              # Clean, parity-tested v0.6 estimator package & CLI
├── tests/                      # Unit & frozen-script mathematical parity tests
├── scripts/                    # Frozen v0.1–v0.6 runners, figure builders & PDF compiler
├── splits/                     # Split protocol, SacCer3 paralog clusters, VAULT_FINAL prereg
├── results/                    # Frozen JSONs + stdout logs from DEV, VAL_DEV, VAULT_FINAL
├── docs/
│   ├── audit/                  # AUDIT 1–3 handoffs + verbatim AUDIT_LOG_TRACK05_ARCHIVE.md
│   ├── track_brief/            # Original Track 05 exploratory brief
│   ├── MANUSCRIPT_PROTOCOL.md  # Mode C (M1–M7) + Visual Craft Charter
│   └── templates/              # FIGURE_SPEC_TEMPLATE.md & MANUSCRIPT_CHECKLIST.md
├── figures/                    # 5 Main + 4 Extended Data deterministic figures (PNG + PDF)
├── manuscript/                 # Manuscript draft, specs, audit/refcheck reports & compiled PDF
└── scratch/data/               # Untracked local tarballs & reference genomes
```

> **Path Note for New Scripts:** Frozen archival `scripts/ribo_v01_gateB_yeast_dev.py` stays untouched for SHA256 immutability and still references the legacy `weft-hillclimb` path `SCRIPT_DIR.parents[2] / "scratch" / "05_weft_ribo"`. New `RiboTriad` Mode C plotting or packaging scripts should read frozen `results/*.json` directly or `scratch/data/` when accessing raw tarballs/genomes.

---

## Verify Frozen Integrity

```bash
PYTHONDONTWRITEBYTECODE=1 /home/oliver/venvs/tf_dnacycp/bin/python3 scripts/verify_ribotriad_integrity.py
```
