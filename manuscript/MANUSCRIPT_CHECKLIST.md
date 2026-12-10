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
  - Complete draft ([`manuscript/draft.md`](draft.md)) explicitly referencing Main Figs 1–5 + Extended Data Figs 1–4 and verified result artifacts (zero hard-coded stale numbers; updated `c8f6903` to ~115-word Methods §3.1 lead-in + full `Extended Data Note 1`).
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
  - [x] **Re-render after the §2.2 overhaul (`c799fcf`), Claude Opus, 2026-12-08:**
    - Figs 1–5 were regenerated from `scripts/build_all_figures.py` and audited at 300 dpi. Two collisions from the changed label widths were fixed. In Fig. 1a, the formula rule no longer strikes through the "RiboTriad = …" line. In Fig. 3b, the null-key box moved beside the double-triad tier, so it no longer hides the 0.486 and 0.484 value labels.
    - Extended Data Fig. 1 (`figures/edfig1_governance.pdf` + `.png`, `scripts/plot_edfig1_governance.py`, protocol §1.4) was built and added to `build_all_figures.py`.
      - Every count in it is parsed with asserts from `docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md`: 6 passes; 35 steers, of which 15 are BLOCKING and 3 partly waived; validation gates 32/32; final test 30/30 + 3/3.
      - The steer-kind colours are our own grouping, and the legend says so.
    - PDF build:
      - Main Tables 1–2 are captioned above the table, with the number checked against reading order. Table 2's Parts A and B now share one caption.
      - Tables use booktabs-style top, header and bottom rules, with 7.3 pt tabular lining figures and header rows that repeat across page breaks.
      - Extended Data Fig. 1 has its own "Extended Data" page.
      - Supplementary Tables S1–S4 are in a final section on landscape pages, so every row of the six-column CI tables fits on one line.
      - Inline code spans (file paths) are now set in the body serif. Monospace remains only in the §3.6 hash-split listing and the commit hashes inside Extended Data Fig. 1.
    - The PDF is A4, 16 pp, and two builds are byte-identical. Every page was visually audited.
    - `verify_ribotriad_integrity.py`: 142/142 PASS.
    - Open for Neon: `draft.md` never cites "Extended Data Fig. 1". Suggest a one-clause pointer in §3.1, e.g. "(Extended Data Fig. 1)" after "…one final-test audit)".
  - [x] **Final M6.5 rebuild after the 5 + 4 renumbering and the `8a6253b` / `961f42e` / `795a3c0` prose updates, Claude Opus, 2026-12-10:**
    - `scripts/build_manuscript_pdf.py` maps Main Figs 1–5 and Extended Data Figs 1–4 to their files, places each main figure at its first citation, sets Extended Data Figs 1–4 one per page with captions from the draft's pointer list, and binds "Fig. N" with a non-breaking space (`d3bc540`).
    - `## Extended Data Note 1` is lifted from its position after the figure captions and set as a subsection on a fresh portrait page inside "Extended Data", after Extended Data Fig. 4 and before the landscape Supplementary Tables.
    - `manuscript/RiboTriad_manuscript.pdf`: A4, 21 pp, line-numbered, two builds byte-identical. Every page visually audited (Abstract, Methods §3.1 lead-in, all figure pages, Extended Data Note 1 on p18, Supplementary Tables pp19–21). Nothing clipped or overlapping.
    - `verify_ribotriad_integrity.py`: 142/142 PASS.
  - [x] **§2.3 preprint standard (`5bbe7a5`) applied, Claude Opus, 2026-12-10:**
    - Front matter and abstract in `draft.md`:
      - Title block: Oliver J. Rimington, 10 December 2026; PDF metadata `pdfauthor` set.
      - Structured abstract (Motivation / Results / Conclusion), 251 words, no Availability block.
    - Process wording removed from Abstract and Results; that material now lives only in Methods 4.1, Extended Data Fig. 1, Extended Data Note 1, and one Discussion sentence. In detail:
      - Unsealing / pre-registered / locked / one-shot / gate wording removed.
      - The validation-vs-final-test framing is now "two independent held-out gene sets".
      - The 30/30 criteria, the 33 converged fits and the demoted 31st neural-parity criterion moved to Methods 4.4.
      - Table 1 and 2 status columns are now "Role" and "Control criterion".
    - Sections and citations in `draft.md`:
      - Canonical section order: Abstract → 1 Introduction → 2 Results → 3 Discussion → 4 Methods → Code and Data Availability (now including the AI-assisted development note and artifact pointers) → References → Extended Data → Supplementary Material.
      - The Figure Captions dump is removed.
      - Citations are numbered [n] by first appearance; 21 references reordered.
      - Inline code is limited to Code and Data Availability.
      - No verified number was changed.
    - All 9 figure legends re-rendered in the classic format (`Fig. N | Headline.`, 1–2 sentence overview, run-in `a)`/`b)` panel lines); FIGURE_SPEC quotes synced.
    - `scripts/build_manuscript_pdf.py` now runs pandoc → XeLaTeX via tectonic with `docs/templates/MANUSCRIPT_PREAMBLE.tex`:
      - Latin Modern Roman / Math / Mono, loaded by file name because tectonic cannot resolve system font names.
      - 24 mm margins, 1.12 leading, booktabs, no line numbers.
      - It enforces the §2.3.6 lint gate before typesetting.
      - Two preamble fixes are applied at build time and should be fixed upstream: `amsmath` must load before `unicode-math`, and `amssymb` clashes with it.
    - `manuscript/RiboTriad_manuscript.pdf`:
      - A4, 29 pp, byte-deterministic.
      - Zero overfull lines and zero missing glyphs; λ ρ ≤ ≥ are drawn from Latin Modern Math.
      - Every page visually audited.
    - `verify_ribotriad_integrity.py`: 142/142 PASS; package tests (`tests/`): 7/7 OK.
  - [x] **§2.4 house-style polish (`ef046cc`) applied, Claude Opus, 2026-12-10:**
    - Figures (`scripts/ribotriad_figstyle.py`, all 9 `plot_*.py`):
      - weft-phase legend geometry: `#BDBDBD` 0.45 pt hairline 5 mm in from each edge, ~2 mm above the title; 7 pt sans at `line_h = 1.25`; 0.25 / 0.30 × lh gaps; one space after each bold label and a true hanging indent.
      - Balanced dynamic-programming wrapper replaces greedy wrapping: short final lines are penalised, and numeric/unit/relational pairs stay together. Text widths are now measured at 720 dpi; the 72-dpi measure ran ~4% narrow.
      - Extended Data Fig. 1 key groups are now `a)` arms, `b)` audits, `c)` tests and data tiers, with matching letters on the canvas.
      - Main-figure process words replaced: "pre-registered gate" → "primary metric" / "control thresholds"; "gated/ungated" dropped; "gate: PASS" → "criterion met".
    - Manuscript (`draft.md`):
      - Sentence-case title and headings; British spelling.
      - `Methods 4.x` cross-references; italic *p*, *r*, *n*, *Z*.
      - Bold `Table N | Title.` captions with a regular-weight note.
      - Supplementary tables renumbered to first-citation order (old S4→S1, S1→S2, S3 unchanged, S2→S4).
      - Raw `results/*.json` paths moved out of S-table notes into provenance rows of Supplementary Table S1.
      - GitHub URL added to Code and Data Availability; `Extended Data Note 1 |` header.
      - House-format `[n]` references with `https://doi.org/` links.
      - No number changed.
    - Build (`scripts/build_manuscript_pdf.py`):
      - §2.4.8 lint (i)–(viii).
      - Probe compile measures wrapped line counts in every table cell; `\busyrowsep` is applied to 8 of 10 tables (the two single-line tables stay open booktabs).
      - Bold column headers; ties on titles, headings and captions; inline numeric/unit ties; unbroken numeric and panel ranges.
      - `preprintrefs` with unbreakable navy DOI links; `\fullpagefigurebanner` for Extended Data.
      - Extended Data Note 1 set in `\small` so it fits on one page; S4 opens its own page.
    - Result:
      - `manuscript/RiboTriad_manuscript.pdf`: 28 pp, byte-deterministic, 0 overfull boxes, every page visually audited.
      - Figures byte-deterministic.
      - `verify_ribotriad_integrity.py` 142/142 PASS; package tests OK.
- [ ] **M7 — O.J.R. Deep Read, Sign-Off & Asset Release**
  - Final package assembled:
    - [x] Final Figures (`PNG` + `PDF`, **5 Main + 4 Extended Data**, with baked-in for-dummies legends in axis-label font size; `d3bc540`)
    - [x] Final Manuscript (`PDF` + source; §2.3-compliant XeLaTeX build 2026-12-10; `c8f6903`-synced ultra-brief Methods §4.1 + `Extended Data Note 1`, trimmed Abstract `961f42e`, prose polish `8a6253b`; `build_manuscript_pdf.py` refreshed by Opus at M6.5, see note below; O.J.R. author list still a placeholder) + concise audit/process transparency summary
    - [x] Tool / Data / Database Packaging (`ribotriad` v0.6.0 installable package in `pyproject.toml` + `src/ribotriad/` + `tests/test_ribotriad.py` + `scripts/verify_ribotriad_integrity.py`)
    - [x] Resource Website (`N/A — skipped by default per MANUSCRIPT_PROTOCOL.md §3`)
  - O.J.R. completes full read & approval → Zenodo DOI minted → Assets released.
