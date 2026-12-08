# Mode C — Manuscript Creation & Release Checklist (`MANUSCRIPT_CHECKLIST.md`)

> Governed by [`docs/MANUSCRIPT_PROTOCOL.md`](../docs/MANUSCRIPT_PROTOCOL.md) and [`AGENTS.md`](../AGENTS.md) §2.
> - **Confirmatory Anchor:** `VAULT_RAW_COMMIT = 350e7b1088f67cc9f856004d3a1321ddc2f123bb` (`AUDIT 3 PASSED`; `30/30` primary gated claims PASS jointly on `primary_multi_mapping_purged` `1,264` ORFs and `sensitivity_aa7mer_homology_purged` `1,234` ORFs; `3/3` secondary `Harm128Tri2_vs_Tri2` PASS; `33/33` L-BFGS `success = True`).
> - **Target Format & Venue Compatibility:** ~4,500–5,500 words, 4 focused main figures (with M2 discretion to split Fig. 4 into Figs. 4–5 if cleaner), compatible with zero-APC **bioRxiv → *PCI Genomics* → *Peer Community Journal***, zero-fee subscription-track ***Biostatistics*** / ***Journal of Computational Biology*** / ***Genomics***, and ***Bioinformatics*** (if institutional Read & Publish or fee waiver applies).
> - **Narrative & Claim Guardrails (`T05-S27`, `T05-S30`, `T05-S31`, `T05-S33`–`T05-S35`):**
>   - Methods-only procedural AI-hillclimbing & antagonistic-audit provenance (`WEFT` → Neon → Fable `AUDIT 1`–`3` → O.J.R.), pre-empting "AI slop / Goodharting / sandbagging / p-hacking" concerns while keeping Abstract, Intro, Results, core math Methods, and Discussion reading as a standard computational biology paper.
>   - Describe `v0.6_Primary` (`O1 + Dense21 + Tri2_min1`) as an **interpretable additive decomposition**, never `"mechanistic"`.
>   - Confirmed scope strictly yeast `GSE89704` (`eIF5Ad` vs `WT`); Order-3 confirmed unqualified; Order-2 qualified; `MLP_3seed` pooled gap (`-500.97` prim / `-473.89` AA7) and cross-batch parity (`+118.56`, `+52.61`) plus `T05-S23` `VAL_DEV` demotion disclosed transparently.

---

## Stage Tracker (`M1`–`M7`)

- [x] **M1 — Literature Seed, Narrative Outline & Abstract Figure Briefs (Gemini Neon)**
  - Seed reference papers gathered ([`manuscript/references_seed.md`](references_seed.md)).
  - First-draft narrative outline completed ([`manuscript/outline.md`](outline.md)).
  - Abstract figure purposes/messages written ([`manuscript/FIGURE_SPEC.md`](FIGURE_SPEC.md), Section 1 only — zero chart-type prescriptions).
- [x] **M2 — Visual Exploration, Figures & Legends (Claude Opus)**
  - Opus explores, constructs, and visually audits figures (`figures/`, `f1e3abf`).
  - Rich, slightly for-dummies legend rendered directly below each image in axis-label font size.
  - Figure descriptions + legends delivered in `manuscript/FIGURE_SPEC.md` (Section 2). *(M5 minor item: align Fig. 1a `O1` label/legend to 7 positions `-6..0` matching `build_sparse_o1_csr`.)*
- [x] **M3 — Full Manuscript Draft Anchored to Figures (Gemini Neon)**
  - Complete draft ([`manuscript/draft.md`](draft.md)) explicitly referencing Figures 1–5 and verified result artifacts (zero hard-coded stale numbers).
- [x] **M4 — Independent Big-Picture Sense Check (Independent Neon Review Subagent)**
  - Fresh, clean-context Neon subagent reviewed `manuscript/draft.md` for big-picture scientific sense, logical coherence, and real-world payoff ([`manuscript/review_m4_neon.md`](review_m4_neon.md)).
  - Substantive structural and parity fixes integrated into `manuscript/draft.md`.
- [x] **M5 — Open-Ended Editorial & Visual Back-and-Forth (Claude Fable/Opus ↔ Gemini Neon)**
  - Fable/Opus audited sense, meaning, rigor, and visual alignment ([`manuscript/review_m5_opus.md`](review_m5_opus.md), `ab54c2a`), updating Fig. 1a/1b/1c and Fig. 5b.
  - **Neon Salt-Grain & Scope Filter:** Triaged all 14 steers ([`manuscript/m5_triage.md`](m5_triage.md)) — 13 adopted in full, `M5-12` (AI-use statement) adopted provisionally for O.J.R. sign-off at M7.
  - Converged draft (`manuscript/draft.md`) + finalized figures (`figures/fig1..fig5`) aligned.
- [x] **M6 — Dual Independent Reference Verification (Independent Opus Agent + Independent Neon Agent)**
  - [x] Independent Opus reference-check report ([`manuscript/refcheck_opus.md`](refcheck_opus.md)) — 21/21 DOIs + metadata verified from scratch against Crossref; `GSE89704` ↔ Schuller et al. 2017 (PMID 28392174) verified in GEO; Neon's Ref 6 / Ref 18 fixes confirmed. Reconciled with Neon: 1 disagreement (Ref 7 eIF5A history), 0 escalations.
  - **Residual `[WORDING]` items folded into `manuscript/draft.md`:** R-1 (`eIF5A` initiation-factor history, §1), R-2 (not attributing `(-3,-2,-1)` exit-tunnel extension to prior work, §4), R-3 (`HS` high-salt-wash + auxin-depletion `yCW33`/`yCW30` provenance, §3.1), R-4 (grouped `Ingolia et al., 2009` placement, §1; `Walsh et al.` `et al.` formatting, Ref 19), R-5 (Fig. 4 caption `"stability"`).
  - [x] Independent Neon reference-check report ([`manuscript/refcheck_neon.md`](refcheck_neon.md)) — fixed Ref 6 DOI (`10.1016/j.cell.2016.05.070`), Ref 18 published title, and all 21 vol/issue/pages in `draft.md`.
  - **Paywall Triage List for O.J.R.:**
    - *Important paywalled papers needing O.J.R. gathering (core methods, numbers, or claims relied upon):* `NONE (0/21 on both Neon and Opus checks)`
    - *Unaccessed paywalled papers explicitly accepted as low-consequence field-obvious citations (e.g., standard intro background):* `Cameron et al. (2008); Ledoit & Wolf (2004); MacKinnon & White (1985)` *(agreed by both checks)*
- [x] **M6.5 — Single-PDF Typesetting, Rendering & Visual Layout Audit (Claude Opus)**
  - [x] Deterministic build: [`scripts/build_manuscript_pdf.py`](../scripts/build_manuscript_pdf.py) + [`scripts/manuscript_template.typ`](../scripts/manuscript_template.typ) (pandoc 3.14 → Typst 0.15.1, micromamba env `typeset` from conda-forge: `pandoc typst poppler`) compile `manuscript/draft.md` + vector `figures/fig1..fig5.pdf` into [`manuscript/RiboTriad_manuscript.pdf`](RiboTriad_manuscript.pdf) (A4, 13 pp, line-numbered for the M7 read; two builds byte-identical, all 32 fonts embedded). Preprocessing is formatting-only (numeric code spans set in body font, break points in long identifiers, GitHub-style lists honoured, each figure floated after the paragraph that first cites it).
  - [x] Every page visually audited at 80 dpi plus a 150 dpi check of Fig. 1's legend. No clipped or overflowing figures, legends, equations or lines. Fig. 1 (180 × 268 mm natively) is scaled to 94 % to fit the 264 mm text block with its caption, leaving its baked-in legend at about 6.6 pt (crisp vector). Figs 2–5 are at 174 mm width. The `ΔLL` math spacing and list rendering were fixed during the audit.
  - [x] Folded the last M6 residue: the §2.5 heading "Homology-Purge Invariance" is now "Homology-Purge Stability", matching R-5/M5-06.
  - [x] `verify_ribotriad_integrity.py`: 142/142 PASS.
- [ ] **M7 — O.J.R. Deep Read, Sign-Off & Asset Release**
  - Final package assembled:
    - [ ] Final Figures (`PNG` + `PDF`/`SVG`, with baked-in for-dummies legends in axis-label font size)
    - [ ] Final Manuscript (`PDF` + source) + concise audit/process transparency summary
    - [ ] Tool / Data / Database Packaging (`RiboTriad` installable package / reproducibility scripts)
    - [ ] Resource Website (`N/A — skipped by default per MANUSCRIPT_PROTOCOL.md §3`)
  - O.J.R. completes full read & approval → Zenodo DOI minted → Assets released.
