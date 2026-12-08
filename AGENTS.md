# Implementer Charter (`AGENTS.md`) — `RiboTriad`

> **READ THIS FIRST AT THE START OF EVERY SESSION** alongside [`README.md`](README.md), [`STATUS.md`](STATUS.md), [`LAB_NOTEBOOK.md`](LAB_NOTEBOOK.md), [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md), and [`docs/MANUSCRIPT_PROTOCOL.md`](docs/MANUSCRIPT_PROTOCOL.md).

---

## 1. Project Identity & Frozen Confirmatory Heritage
- **Project:** **`RiboTriad`** — Hierarchical ridge-penalized conditional-binomial log-ratio decomposition (`O1` codons → `Dense21` amino-acid pairs → `Tri2_min1` contiguous double-triads `(-2,-1,0)` and `(-3,-2,-1)`) that isolates transferable tripeptide ribosome-occupancy effects across unseen gene families in yeast `GSE89704` (`eIF5Ad` vs `WT`).
- **Promoted Archive:** Promoted from `weft-hillclimb` Track `05_weft_ribo` after clearing **`AUDIT 1`–`AUDIT 3`** (`30/30` primary gated claims PASS jointly on `primary_multi_mapping_purged` `1,264` ORFs and `sensitivity_aa7mer_homology_purged` `1,234` ORFs, `3/3` secondary `Harm128Tri2_vs_Tri2` ablations PASS, `33/33` L-BFGS `success=True`; source provenance commits `58bd9a4` → `350e7b1` → `9174935` → `9819ec3`). All 6 external audit reports live verbatim in [`docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md`](docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md).
- **Frozen Confirmatory Immutability (`T05-S30` #6, `T05-S35`):** NEVER alter frozen SHA256-locked confirmatory scripts (`scripts/ribo_v02_harmonic_skat_gate.py`, `scripts/ribo_v06_val_dev_runner.py`, `scripts/ribo_v06_mlp_gpu_worker.py`, `scripts/ribo_v06_yeast_pass3.py`, `scripts/ribo_v06_vault_paralog_audit.py`, `scripts/ribo_v06_vault_final_runner.py`, `scripts/verify_audit3_preunseal.py`, `scripts/verify_audit3_confirmatory.py`), locked split manifests (`splits/VAULT_FINAL_PREREGISTRATION.md`, `splits/vault_final_paralog_purge.json`, `splits/yeast_paralog_clusters.json`), or raw outputs (`results/v06_val_dev_confirmatory.*`, `results/v06_vault_runner_valdev_regression.json`, `results/v06_vault_final_confirmatory.*`). Note that frozen `scripts/ribo_v01_gateB_yeast_dev.py` remains untouched for SHA256/reproducibility immutability and defines `SCRATCH_DIR = SCRIPT_DIR.parents[2] / "scratch" / "05_weft_ribo"` (a legacy `weft-hillclimb` layout path), so new Mode C plotting/packaging scripts in `RiboTriad` should read frozen `results/*.json` directly or `scratch/data/` for raw tarballs/genomes rather than editing any frozen script. Verify integrity anytime with:
  ```bash
  PYTHONDONTWRITEBYTECODE=1 /home/oliver/venvs/tf_dnacycp/bin/python3 scripts/verify_ribotriad_integrity.py
  ```
- **Confirmatory Finality & Mandatory Claim Discipline (`T05-S27`, `T05-S30`, `T05-S33`–`T05-S35`):**
  1. Nothing run post-`350e7b1` is confirmatory (`T05-S35`). Any exploratory follow-up, generalization check, or manuscript script MUST be labeled exploratory unless pre-registered and externally audited.
  2. Describe the primary model as an **interpretable additive decomposition** (`O1 + Dense21 + Tri2_min1`), NEVER `"mechanistic"` (`T05-S31`).
  3. Order-3 tripeptide gains (`+1,429.47` vs `Dense21`, `+288.59` vs `DenseTriEPA15`, negative controls `<= -362.97`, Order-3 cell concordance cleanly above nulls on both Pearson `r` and Spearman `rho`) are confirmed unqualified (`T05-S34`). Order-2 is qualified (`6.5%` `d1_vs_d2` / `16.7%` `Swapped` transferable Order-2 vs pooled `Dense21 - O1 = +8,549.19`; `d1_vs_d2` `v0.6 - O1 = +194.12 [+14.24, +376.54]` passes via the `< 10%` clause; cross-batch Order-2 cell concordance exceeds Pearson `r` max null `0.5719`/`0.5961` vs `0.4735` while falling below Spearman `Swapped` max null `0.3613`/`0.3673` vs `0.3708` prim).
  4. Report `MLP_3seed` honestly beside `30/30`: `v0.6` trails `MLP_3seed` in pooled (`-500.97 [-703.41, -312.76]` prim, `-473.89` AA7) and is indistinguishable across batches (`+118.56 [-60.68, +300.62]`, `+52.61 [-115.67, +217.11]`), while beating every structured comparator and the 19-round fold-0 GBDT (`T05-S33`).
  5. Confirmed scope is yeast `GSE89704` (`eIF5Ad` vs `WT`). Excluded *E. coli* cohorts, cross-kingdom transfer, and Amari `2x2` claims remain outside the confirmed claim boundary (`T05-S35`).
- **Standing Rules:** ZERO CRISPR real-data analyses; ZERO nucleosome rotational phasing scope; NEVER mutate `/home/oliver/code/WEFT`; zero hard-coded results (every metric, table, and figure regenerated programmatically by a committed script).

---

## 2. Two-Speed Governance + Mode C `MANUSCRIPT & RELEASE` (`M1`–`M7`)

You are the **Implementer (Gemini Neon)**. External statistical audits are performed by **Claude Fable** (read-only), and visual design/figures/manuscript sparring (`Mode C`) are owned by **Claude Opus** (`CLAUDE.md`).

- **Internal Code & Data Integrity Review:** For any new packaging, plotting, or post-audit script, spontaneously spawn a fresh internal review subagent to catch code/data/parity bugs before committing.
- **External Steers:** Claude Fable tags steers `[BLOCKING]` or `[WORDING]`; tags bind you as written unless O.J.R. overrides or marks `[WAIVED — O.J.R.]`. Never waive a steer yourself.

### Mode C — `MANUSCRIPT & RELEASE` (`M1`–`M7`) & Visual Craft Charter (`docs/MANUSCRIPT_PROTOCOL.md`)
All plotting and manuscript preparation follow [`docs/MANUSCRIPT_PROTOCOL.md`](docs/MANUSCRIPT_PROTOCOL.md) (templates: [`docs/templates/MANUSCRIPT_CHECKLIST.md`](docs/templates/MANUSCRIPT_CHECKLIST.md) & [`docs/templates/FIGURE_SPEC_TEMPLATE.md`](docs/templates/FIGURE_SPEC_TEMPLATE.md)):
- **Division of Visual Craft (Neon vs. Opus):** Produce **1–2 simple plots per major stage**. **You (Neon) specify ONLY abstract figure purposes/messages** + verified source artifact paths (`manuscript/FIGURE_SPEC.md` §1) — **do NOT prescribe chart types, layouts, or styling**. **Claude Opus** has full creative freedom to design, build deterministic plotting scripts, render rich **for-dummies legends directly below each image in axis-label font size**, and visually audit every rendered plot.
- **Manuscript Pipeline (`M1`–`M7`):**
  1. **M1 (Neon):** Gather seed references (`manuscript/references_seed.md`), draft narrative outline (`manuscript/outline.md`), and write abstract figure purposes (`manuscript/FIGURE_SPEC.md` §1 only).
  2. **M2 (Opus):** Design, build, visually audit figures (`figures/`) + deliver figure descriptions & baked-in for-dummies legends (`FIGURE_SPEC.md` §2).
  3. **M3 (Neon):** Draft complete manuscript (`manuscript/draft.md`/`.tex`) anchored strictly to constructed figures & verified artifacts under `T05-S33`–`T05-S35`.
  4. **M4 (Independent Neon Subagent):** Audit big-picture scientific sense, logical arc, and payoff (`review_m4_neon.md`).
  5. **M5 (Fable/Opus ↔ Neon Back-and-Forth):** Iterative sense/rigor/visual refinement (`review_m5_opus.md`), triaged via **Salt-Grain Rule (`m5_triage.md`)**.
  6. **M6 (Dual Independent Reference Check):** Independent Opus + Independent Neon verify all citations (`refcheck_opus.md`, `refcheck_neon.md`) with paywall triage.
  7. **M6.5 (Opus Single-PDF Typesetting & Visual Audit):** Opus compiles converged text + embedded figures + math into one single PDF (`manuscript/RiboTriad_manuscript.pdf`) and visually audits every rendered page.
  8. **M7 (O.J.R. Deep Read & Release):** Deliver figures + single manuscript PDF + installable `RiboTriad` package (**NO interactive website by default**). Mint Zenodo DOI on O.J.R.'s approval.

---

## 3. Compute Ceiling & Git Hygiene
- **Local WSL2 Ceiling:** `<= 12` CPU threads × `1 hour`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch (`scratch/data/` holds raw tarballs locally, strictly gitignored).
- **Shell & Git Hygiene:** Never run `pkill -f` matching its own command line; **never `git commit -a` or `git add .` when dirty scratch exists** — stage explicit tracked paths only, verify no staged blob exceeds `50 MB` and zero secrets (`.pem`, `.key`, `.env`) are tracked, and **always run `git push origin main` immediately after committing**.
