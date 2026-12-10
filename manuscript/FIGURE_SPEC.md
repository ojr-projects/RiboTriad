# Abstract Figure Brief (`FIGURE_SPEC.md`) — Neon → Claude Opus

> **Division of Craft Rule (`docs/MANUSCRIPT_PROTOCOL.md` §1 & `AGENTS.md` §2):**
> - **Gemini Neon fills Section 1 ONLY** — stating the *abstract scientific message*, decisive comparison, honest caveats/boundaries to preserve visually, and verified source artifact paths + JSON keys. **Neon does NOT prescribe chart types, layouts, colors, axis arrangements, or subplot grids.**
> - **Claude Opus fills Section 2** — with full creative freedom to explore and select visual encodings, write deterministic plotting scripts (`scripts/`), render rich **for-dummies legends directly below each image at axis-label font size**, and visually audit every rendered figure (`figures/`). Note: Opus has explicit discretion to keep Figure 4 unified or split it into Figure 4 and Figure 5 if two simpler figures communicate more clearly.
> - **Cadence:** Keep every figure simple, focused on its main finding, and strictly backed by frozen JSON artifacts (zero hard-coded stale values).

---

## Stage / Milestone
- **Project:** `RiboTriad` (`v0.6`, yeast `GSE89704` `eIF5Ad` vs `WT`, `VAULT_RAW_COMMIT = 350e7b1`)
- **Stage:** Mode C — **M1/M2** → **M6.5** (Reorganized to **5 Main Figures + 4 Extended Data Figures**)
- **Final Manuscript Numbering Map (Canonical):**
  - **Figure 1** → `figures/fig6_data_panorama.png` / `.pdf` (Genome topography, 3-way split, development-set periodicity, Zipf skew & quasi-binomial weight cap)
  - **Figure 2** → `figures/fig1_hierarchy_generalization.png` / `.pdf` (Additive model blocks & final-test held-out generalization)
  - **Figure 3** → `figures/fig2_negative_controls.png` / `.pdf` (Negative controls: unqualified Order-3 specificity vs. Order-2 drift)
  - **Figure 4** → `figures/fig3_cell_concordance.png` / `.pdf` (Gene-disjoint parameter concordance vs. four in-run empirical nulls)
  - **Figure 5** → `figures/fig7_motif_biology.png` / `.pdf` (Positional pair geometry & batch-replicated motifs; development-set exploratory)
  - **Extended Data Fig. 1** → `figures/edfig1_governance.png` / `.pdf` (Research & audit governance chronology for Methods §3.1)
  - **Extended Data Fig. 2** → `figures/edfig2_mechanism.png` / `.pdf` (Inside the additive model: tier partition, ladder, sample efficiency, ridge λ; development-set exploratory)
  - **Extended Data Fig. 3** → `figures/fig4_replication_purge_stability.png` / `.pdf` (Cross-tier replication & homology-purge stability)
  - **Extended Data Fig. 4** → `figures/fig5_synthetic_calibration.png` / `.pdf` (Synthetic Type-I error calibration of earlier harmonic/SKAT tests)

---

## Section 1 — Abstract Message Brief (Owner: Gemini Neon)

### Figure 1 (file: `fig6_data_panorama`) — Genome-Wide Split Topography, Codon Resolution, Zipf Skew & Weight Cap
- **Core Takeaway (1–2 plain sentences):** Across all 5,577 valid single-exon yeast nuclear ORFs spanning all 16 chromosomes, the deterministic ORF-name hash interleaves training and held-out sets evenly and cleanly separates paralog families and 7-mer homologs; on the development set alone, footprints show crisp 3-nt reading-frame periodicity and extreme Zipf gene skew that the quasi-binomial weight cap compresses near gene site-share parity.
- **Decisive Contrast / Boundary (`T05-S35`):** Sequence/manifest tracks (`5,577` valid ORFs, `5,269` paralog families, `92` paralog-purged + `30` 7-mer-purged final-test ORFs) cover the full yeast genome, whereas panels c–e strictly access development-set footprints only (`173,239` active sites in `1,983` genes; top-50 share `52.58%` of reads vs. `11.0%` of capped weight and `9.5%` of sites; labeled development-set exploratory).
- **Verified Source Artifacts:** `splits/yeast_paralog_clusters.json`, `splits/vault_final_paralog_purge.json`, `results/v01_ribo_gateB_yeast_dev.json`, and `figures/data/dev_footprint_panorama.json` (derived solely inside development-set ORF windows from `scratch/data/`).

---

### Figure 2 (file: `fig1_hierarchy_generalization`) — Hierarchical Model Decomposition & Order-3 Generalization on `VAULT_FINAL`
- **Core Takeaway (1–2 plain sentences):** Across unseen yeast gene families in the locked `VAULT_FINAL` holdout, adding the contiguous double-triad Order-3 block (`Tri2_min1`: positions `(-2,-1,0)` and `(-3,-2,-1)`) on top of single codons (`O1`) and all 21 amino-acid pairs (`Dense21`) delivers large, statistically decisive out-of-sample log-likelihood gains—beating every structured comparator (including single-triad `DenseTriEPA15`) and a frozen gradient-boosted baseline (`GBDT`) in both Pooled and reciprocal cross-batch (`B1→B2`, `B2→B1`) evaluations.
- **Decisive Contrast / Baseline:**
  - Contrast `v0.6_Primary` (`O1 + Dense21 + Tri2_min1`) against the baseline hierarchy and comparators across all three evaluation designs (`P1_pooled`, `P2_cross_batch.B1_to_B2`, `P2_cross_batch.B2_to_B1`) on `primary_multi_mapping_purged` (`1,264` ORFs; `934` genes / `931` paralog families `>= 20` reads) alongside `sensitivity_aa7mer_homology_purged` (`1,234` ORFs):
    - `v06_vs_O1`: `+9,978.67 [+9,012.35, +11,092.51]` (Pooled), `+5,655.78` (`B1→B2`), `+4,664.51` (`B2→B1`).
    - `v06_vs_Dense21`: **`+1,429.47 [+1,266.26, +1,607.11]`** (Pooled), **`+907.92 [+762.63, +1,059.71]`** (`B1→B2`), **`+676.66 [+575.13, +790.59]`** (`B2→B1`); AA7: `+1,348.82`, `+865.49`, `+636.29`.
    - `v06_vs_Dense21_AdjSyn`: `+1,395.90`, `+909.72`, `+699.44`.
    - `v06_vs_DenseTriEPA15`: **`+288.59 [+206.19, +368.11]`** (Pooled), `+162.94 [+88.01, +240.48]` (`B1→B2`), `+191.73 [+129.49, +255.73]` (`B2→B1`).
    - `v06_vs_v05_Full`: `+713.59`, `+499.09`, `+414.45`.
    - `v06_vs_GBDT`: `+1,322.01`, `+1,090.86`, `+1,213.67`.
- **Honest Caveat / Boundary to Preserve Visually (`T05-S33`):**
  - Show 95% paralog-family cluster bootstrap confidence intervals (`n_boot = 2,000`).
  - Include the ungated neural comparator `MLP_3seed` honestly: `v0.6_Primary` **trails `MLP_3seed` in Pooled** (`v06_vs_MLP_3seed = -500.97 [-703.41, -312.76]` primary, `-473.89 [-663.70, -286.28]` AA7) and is **statistically indistinguishable across batches** (`+118.56 [-60.68, +300.62]` `B1→B2`, `+52.61 [-115.67, +217.11]` `B2→B1`). Also reflect transparently that `Harm128Tri2_vs_Tri2` is a small secondary ablation (`+24.21`, `+18.08`, `+28.24` primary) and `v06_vs_MLP_1seed` (`+210.31`, `+337.05`, `+184.56`) compares against a single seed.
- **Verified Source Artifacts (Read-Only Inputs):**
  - `results/v06_vault_final_confirmatory.json` (generated by `scripts/ribo_v06_vault_final_runner.py`):
    - `P1_pooled.subsets.{primary_multi_mapping_purged, sensitivity_aa7mer_homology_purged}`
    - `P2_cross_batch.{B1_to_B2, B2_to_B1}.subsets.{primary_multi_mapping_purged, sensitivity_aa7mer_homology_purged}`

---

### Figure 3 (file: `fig2_negative_controls`) — Negative Controls Separating Order-3 Treatment Specificity from Transferable Order-2 Drift
- **Core Takeaway (1–2 plain sentences):** On all three negative-control contrasts (`WT1_vs_WT2`, `d1_vs_d2`, and `Swapped_d1WT2_vs_WT1d2`), the Order-3 tripeptide increment (`v0.6 - Dense21`) collapses strictly below zero, confirming that Order-3 gains are not replicate drift or sequencing noise—in sharp contrast to Order-2 (`Dense21 - O1`), which retains measurable transferable structure in non-treatment contrasts.
- **Decisive Contrast / Baseline:**
  - Contrast real treatment `P1_pooled` and `P2_cross_batch` (`B1→B2`, `B2→B1`) against the three `S2_negative_controls` (`WT1_vs_WT2`, `d1_vs_d2`, `Swapped_d1WT2_vs_WT1d2`) on `primary_multi_mapping_purged` (`1,264` ORFs):
    - Order-3 increment (`v06_vs_Dense21`): Real `+1,429.47 [+1,266.26, +1,607.11]` (Pooled), `+907.92` (`B1→B2`), `+676.66` (`B2→B1`) vs. Controls **`-701.16 [-837.80, -564.34]`** (`WT1_vs_WT2`), **`-362.97 [-455.23, -272.52]`** (`d1_vs_d2`), and **`-494.01 [-632.19, -360.84]`** (`Swapped`), all 95% CIs wholly negative.
    - Order-2 increment (`Dense21_vs_O1`) and total post-O1 (`v06_vs_O1`): Real `Dense21_vs_O1 = +8,549.19` (Pooled) vs. Controls `+36.96 [-98.58, +169.07]` (`0.4%`, `WT1_vs_WT2`), `+557.09 [+390.17, +724.47]` (`6.5%`, `d1_vs_d2`), and `+1,425.14 [+1,212.70, +1,649.04]` (`16.7%`, `Swapped`).
- **Honest Caveat / Boundary to Preserve Visually (`T05-S31` #2, `T05-S34`):**
  - Do NOT hide the positive Order-2 drift in `d1_vs_d2` (`+557.09`) or `Swapped` (`+1,425.14`), nor the fact that `d1_vs_d2` `v06_vs_O1 = +194.12 [+14.24, +376.54]` (`1.95%` of Pooled `+9,978.67`, passing via the pre-registered `< 10%` clause) and `Swapped` `v06_vs_O1 = +931.13 [+701.87, +1,163.44]` (`9.33% < 25%`, noting `Swapped` is a treatment-by-batch interaction that can reflect biological variance). This visual honesty explains why Order-3 is confirmed unqualified while Order-2 is qualified.
- **Verified Source Artifacts (Read-Only Inputs):**
  - `results/v06_vault_final_confirmatory.json` (generated by `scripts/ribo_v06_vault_final_runner.py`):
    - `S2_negative_controls.{WT1_vs_WT2, d1_vs_d2, Swapped_d1WT2_vs_WT1d2}.subsets.primary_multi_mapping_purged`
    - `P1_pooled.subsets.primary_multi_mapping_purged` and `P2_cross_batch.{B1_to_B2, B2_to_B1}.subsets.primary_multi_mapping_purged`

---

### Figure 4 (file: `fig3_cell_concordance`) — Gene-Disjoint Cell Parameter Concordance Across Unseen Gene Families vs. In-Run Empirical Nulls
- **Core Takeaway (1–2 plain sentences):** Individual Order-3 tripeptide parameters estimated independently on training genes (`DEV + VAL_DEV`, `4,221` ORFs) agree strongly with parameters estimated independently on unseen `VAULT_FINAL` gene families (`1,264` primary ORFs), clearing all four in-run empirical null contrasts by large margins on both Pearson linear correlation (`r`) and Spearman rank correlation (`rho`).
- **Decisive Contrast / Baseline:**
  - Compare real disjoint-gene concordance across `pooled`, `B1_to_B2`, and `B2_to_B1` against the four in-run pooled-design empirical nulls (`WT1_vs_WT2`, `d1_vs_d2`, `Swapped_d1WT2_vs_WT1d2`, `Batch_B1_vs_B2`) across the three parameter tiers on `primary_multi_mapping_purged`:
    - `order3_epa_only_post_uncapped_o2` (`n = 1,865` / `1,330` / `1,842` shared cells): Real `r = 0.6518 / 0.5559 / 0.5450` vs max null `0.2674`; Real `rho = 0.6033 / 0.5066 / 0.4865` vs max null `0.2277`.
    - `order3_tri2_post_uncapped_o2` (`n = 3,770` / `2,717` / `3,726` shared cells): Real `r = 0.5556 / 0.4695 / 0.4504` vs max null `0.2125`; Real `rho = 0.4856 / 0.4065 / 0.3848` vs max null `0.1832`.
    - `order2_all21_post_o1` (`n = 8,162` / `8,022` / `8,158` shared cells): Real `r = 0.7170 / 0.5719 / 0.5961` vs max null `0.4735`; Real `rho = 0.4843 / 0.3613 / 0.3673` vs max null `0.3708` (`Swapped`).
- **Honest Caveat / Boundary to Preserve Visually (`T05-S30` #4, `T05-S34`):**
  - Show **both** Pearson `r` (pre-registered gating metric) and Spearman `rho` side-by-side so the exact boundary is unmistakable: while Order-2 Pooled and all 6 Order-3 comparisons clear every null on both Pearson and Spearman, **cross-batch Order-2 (`B1→B2` `rho = 0.3613` and `B2→B1` `rho = 0.3673`) falls slightly below the `Swapped` maximum null (`0.3708`) on Spearman rank correlation** (consistent across `aa7mer` and `full`).
- **Verified Source Artifacts (Read-Only Inputs):**
  - `results/v06_vault_final_confirmatory.json` (generated by `scripts/ribo_v06_vault_final_runner.py`):
    - `S1_disjoint_gene_cell_concordance.primary_multi_mapping_purged.{pooled, B1_to_B2, B2_to_B1}`
    - `S1_null_concordance_pooled_design.{WT1_vs_WT2, d1_vs_d2, Swapped_d1WT2_vs_WT1d2, Batch_B1_vs_B2}.subsets.primary_multi_mapping_purged`
    - `S1_real_vs_max_null_summary.primary_multi_mapping_purged`

---

### Figure 5 (file: `fig7_motif_biology`) — Ribosome Positional Pair Geometry & Batch-Replicated Motifs (Development-Set Exploratory)
- **Core Takeaway (1–2 plain sentences):** Across the 7-codon nascent-peptide window (`-6..0`), pairwise eIF5A-depletion interactions peak at the non-adjacent E-to-A pair `(-2, 0)` and extend into proximal exit-tunnel pairs `(-3, -1)` and `(-3, -2)`, motivating the contiguous double-triad architecture, while individual amino-acid pair and Order-3 tripeptide cells replicate strongly across biological batches in development-set scans.
- **Honest Caveat / Boundary to Preserve Visually (`T05-S35`):** Label explicitly as development-set exploratory (`v02` scan stores only the top 8 of 21 position pairs individually); confirmatory Order-3 proof rests on unseen-gene likelihood and concordance (Figs. 2–4), and canonical `P-P-P` / `K-K-K` negative Order-3 residuals reflect sub-additive adjustments relative to over-predicting pairwise terms.
- **Verified Source Artifacts:** `results/v02_ribo_yeast_dev.json` (`batch_stratified_o2_scan`, `batch_stratified_o3_epa`, `batch_stratified_o3_eep`, `b1_vs_b2_o3_concordance`), `results/v05_ribo_yeast_pass2.json` (`partD2_out_of_sample_concordance`).

---

### Extended Data Figs. 3 & 4 (files: `fig4_replication_purge_stability`, `fig5_synthetic_calibration`) — Cross-Vault Replication Stability, Homology-Purge Invariance, and Synthetic Type-I Error Calibration
*(Delivered as two separate Extended Data figures in the final 5+4 layout: Extended Data Fig. 3 for cross-tier replication & purge stability; Extended Data Fig. 4 for synthetic Type-I calibration.)*
- **Core Takeaway (1–2 plain sentences):** First, the Order-3 gain (`v06_vs_Dense21`) replicates consistently from `VAL_DEV` to the final `VAULT_FINAL` holdout and remains virtually unchanged across increasingly strict multi-mapping and AA 7-mer homology purges (`full` → `primary` → `aa7mer`). Second, under realistic synthetic Ribo-seq nuisance (Zipf gene skew, Beta-Binomial overdispersion, nonlinear RNase bias, and AR(1) autocorrelation), naive site-level asymptotic variance testing (`Naive-SKAT`) fails catastrophically (`100%` false-positive rate), whereas quasi-binomial variance capping paired with `HC2` leverage adjustment and gene-clustered wild bootstrap controls Type I error at nominal `<= 0.05`–`0.06` rates even under strong dense Order-2 leakage.
- **Decisive Contrast / Baseline:**
  - *Part A (Replication & Homology-Purge Stability):* `v06_vs_Dense21` across `VAL_DEV` (`2,806` train → `1,415` eval ORFs) vs. `VAULT_FINAL` (`4,221` train → `1,356` `full` / `1,264` `primary` / `1,234` `aa7mer` ORFs) across Pooled, `B1→B2`, and `B2→B1`:
    - `VAL_DEV` (`full` / `primary` / `aa7mer`): Pooled `+1,468.64` / `+1,390.07` / `+1,320.40`; `B1→B2` `+986.93` / `+924.35` / `+875.77`; `B2→B1` `+608.53` / `+584.79` / `+558.01`.
    - `VAULT_FINAL` (`full` / `primary` / `aa7mer`): Pooled `+1,507.76` / `+1,429.47` / `+1,348.82`; `B1→B2` `+968.55` / `+907.92` / `+865.49`; `B2→B1` `+692.70` / `+676.66` / `+636.29`.
  - *Part B (Synthetic Type-I Calibration):* Contrast naive Fisher SKAT (`30/30 = 1.000 [0.884, 1.000]`) against calibrated `QB + HC2 + GeneCluster` across:
    - `o2_pure_null_200` (`n = 200`): `Harm16 = 0.045 [0.021, 0.084]`, `SKAT1 = 0.025 [0.008, 0.057]`, `Omnibus = 0.030 [0.011, 0.064]`.
    - `dense_o2_to_o3_leakage_100` (`n = 100` uncapped): `Harm64 = 0.010 [0.0003, 0.055]`, `SKAT1 = 0.030 [0.006, 0.085]`, `Omnibus = 0.010 [0.0003, 0.055]`.
    - Fresh-seed `O3` leakage check (`n = 100`): `Harm64 = 0.000 [0.000, 0.036]`, `SKAT1 = 0.060 [0.022, 0.126]`, `Omnibus = 0.030 [0.006, 0.085]`.
- **Honest Caveat / Boundary to Preserve Visually:**
  - Note explicitly that `VAL_DEV` and `VAULT_FINAL` train on different sample sizes (`2,806` vs `4,221` ORFs, `1.9x` `DEV` 5-fold tuning size), so cross-vault consistency reflects replication of directional claims rather than identical magnitude expectations (`T05-S32`).
  - Include exact 95% Clopper–Pearson binomial CIs on synthetic false-positive rates (`n = 30`, `100`, `200`) and note that the synthetic calibration tests the `v0.2`–`v0.5` harmonic/`B^perp` SKAT hypothesis-testing framework rather than the `v0.6` ridge likelihood deltas directly.
- **Verified Source Artifacts (Read-Only Inputs):**
  - `results/v06_val_dev_confirmatory.json` (generated by `scripts/ribo_v06_val_dev_runner.py`)
  - `results/v06_vault_final_confirmatory.json` (generated by `scripts/ribo_v06_vault_final_runner.py`)
  - `results/v05_ribo_synth_cal_pass2.json` (generated by `scripts/ribo_v05_synth_cal_pass2.py`)
  - `results/v06_ribo_o3_fresh_seed_check.json` (generated by `scripts/ribo_v06_o3_fresh_seed_check.py`)

### Suite-Level Mechanism & Biology Coverage Check (`M1`/`M5` Charter Audit)
- **Real-Data Competitor-Contrast Plot (`c8f6903`):** Satisfied directly on final held-out test data by **Main Fig. 2b–c** (`fig1_hierarchy_generalization`, full held-out ΔLL ladder + head-to-head forest against all structured baselines, GBDT, and 1-seed/3-seed neural ensembles with 95% family-bootstrap CIs and 7-mer ticks) and across tiers by **Extended Data Fig. 3c–d** (`fig4_replication_purge_stability`).
- **Inner Statistical / Numerical Mechanism Exposed Visually:** Quasi-binomial variance capping `w(n) = n / (1 + rho_hat * (n - 1))` against Zipf read skew (Fig. 1d–e); orthogonal signal-tier partitioning across coarse 6-group chemistry, exact amino-acid identity (`67.6%` of pairwise gain), and vanishing synonymous dicodons (`-19.4` nats / `-0.1%`, Extended Data Fig. 2a); harmonic vs. orthogonal tripeptide residual decomposition (Extended Data Fig. 2b); dense ridge vs. sparse empirical-Bayes sample efficiency (`25%`–`100%`, Extended Data Fig. 2c); and per-block ridge shrinkage (Extended Data Fig. 2d).
- **Remaining Interesting Biology Audit:** Non-adjacent `(-2, 0)` E–A dominance and exit-tunnel `(-3, -1)` / `(-3, -2)` geometry across `-6..0`, batch-replicated pair cells, super-additive non-polyproline vs. sub-additive homopolymer tripeptides, and orthogonal E–P–A (`8/8` batch-replicated) plus exit-tunnel `(-3, -2, -1)` triads (all surfaced visually in Fig. 5, development-set exploratory).

### Extended Data Fig. 1 (`edfig1_governance`) — Research & Audit Governance Cycle (`M2` Mandatory)
- **Core Takeaway:** Procedural context for Methods §3.1 (not an empirical claim): transparently display the full development-set hillclimbing, three-stage read-only adversarial audit, withdrawn/failed arms, SHA256 freezes, and single-look held-out vault lifecycle.
- **Verified Governance & Result Inputs:** `docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md`, `results/v06_val_dev_confirmatory.json`, `results/v06_vault_final_confirmatory.json`.

### Extended Data Fig. 2 (`edfig2_mechanism`) — Inner Mechanism in Development Cross-Validation (Development-Set Exploratory)
- **Core Takeaway:** Expose how exact amino-acid identity (`67.6%` pairwise vs. `-0.1%` dicodons), orthogonal tripeptide residuals (`+986.4` vs. `+565.6` nats harmonic), dense ridge regularization across sample sizes, and block-specific ridge penalties explain RiboTriad's architecture and design choices.
- **Verified Source Artifacts:** `results/v05_ribo_yeast_pass2.json` (`partE_heldout_tier_partition`, `partA2_sample_efficiency`), `results/v02_ribo_yeast_dev.json` (`cv_5fold_v02_ablation`), `results/v06_ribo_yeast_pass3.json` (`partA_yeast_5fold_paralog_cv`).

---

## Section 2 — Visual Design, Legend & Audit Sign-Off (Owner: Claude Opus)

*(Completed by Claude Opus, Mode C **Stage M2**, 2026-12-08; legends re-synced to the §2.2 renders of `cf4c93d`; Fig. 6, Fig. 7 and Extended Data Fig. 2 added 2026-12-10 for the panorama / inner-mechanism / remaining-biology charter (`3db2fca`, `3a13c44`).)*

### Shared Build, Grammar & Reproducibility
- **Rebuild all:** `cd scripts && PYTHONDONTWRITEBYTECODE=1 python build_all_figures.py` (any Python with matplotlib ≥ 3.8 + numpy; rendered with micromamba env `chimera`, matplotlib 3.11.2 / numpy 2.5.5 — the pipeline venv `tf_dnacycp` has no matplotlib). Shared style: `scripts/ribotriad_figstyle.py`. Script order: Figs 1–7, ED Fig. 1, ED Fig. 2.
- **Development-set footprint derivation (Fig. 6c–e only):** `PYTHONDONTWRITEBYTECODE=1 /home/oliver/venvs/tf_dnacycp/bin/python3 scripts/derive_dev_footprint_panorama.py` → `figures/data/dev_footprint_panorama.json` (committed, ~308 kB, deterministic, ~16 s). Needs the git-ignored raw files in `scratch/data/` (`GSE89704_RAW.tar`, `sacCer3.fna.gz`, `sacCer3.gff.gz`). It imports the frozen v01 functions without editing them, loads wig values **only inside development-set ORF windows (±61 nt)**, and `assert`s exact parity with the committed v01 JSON (ORF counts, RPM quanta, full A-site calibration, 173,239 sites, 1,983 genes, top-50 share 0.5258) before writing. The validation and final-test ORFs enter only as annotation coordinates; none of their footprints are read.
- **Determinism:** two consecutive full rebuilds are byte-identical (SHA256 of all 18 PNG/PDF outputs unchanged; PDF `CreationDate`/`ModDate` stripped); Fig. 6 additionally checked under `PYTHONHASHSEED` = 1, 2, 3 (set iteration sorted). Figs 1–5 and ED Fig. 1 are byte-unchanged from `cf4c93d`. `scripts/verify_ribotriad_integrity.py` still `142/142 PASS` (no locked file touched).
- **Legend format (§2.3.4, 2026-12-10):** bold `Fig. N | Headline.` (or `Extended Data Fig. N | ...`) first line, a 1–2 sentence overview, then one run-in bold `a)`, `b)`, ... line per panel; no 'How to read this figure' banner or label sidebar (`ribotriad_figstyle.make_figure(..., title=...)`).
- **Legend geometry (§2.4.1, 2026-12-10):** light-grey `#BDBDBD` 0.45 pt hairline 5 mm in from each edge, ~2 mm above the title; 7 pt DejaVu Sans (= axis labels) at `line_h = 1.25`; 0.25 × lh after the title and 0.30 × lh between paragraphs; one space after each bold panel label and a true hanging indent (one shared gutter for `a)`, `b)`, ...); balanced dynamic-programming line wrap that penalises short final lines and keeps numeric/unit/relational pairs together (`ribotriad_figstyle._wrap`). Extended Data Fig. 1 now uses `a)` arms, `b)` audits, `c)` tests and data tiers, with matching letters on the canvas. Process words (`pre-registered gate`, `gated/ungated`) were removed from main-figure axes and legends.
- **Format:** 180 mm double-column width; PNG 300 dpi + vector PDF (TrueType DejaVu Sans embedded). Axis labels and baked-in legend both 7.0 pt; ticks 6.3 pt. Legend is wrapped by measured glyph width and placed inside the canvas under a hairline separator.
- **Consistent encodings across all figures:** evaluation design = colour + marker (Pooled indigo ●, B1→B2 magenta ■, B2→B1 teal ◆); Order-3 / RiboTriad / final test = purple; Order-2 = green-teal; single-codon / development set = slate; validation = grey; orange = honest caveat (ungated neural benchmark, Order-2 drift, a miss vs null, purged ORFs, raw-read skew, sub-additive motifs); grey = negative controls / nulls. Bold lowercase panel letters + italic grey subtitles.
- **Development-set exploratory labelling (T05-S35):** Main Fig. 1c–e (`fig6_data_panorama`), Main Fig. 5 (`fig7_motif_biology`) and Extended Data Fig. 2 (`edfig2_mechanism`) show development-set raw data or development-set scans. Each carries "development-set exploratory" in its legend; Main Fig. 5 and Extended Data Fig. 2 also carry an orange on-canvas tag. None is confirmatory, and the legends point back to Figs 2–4 (and Extended Data Fig. 3) for the confirmatory evidence. The model is described throughout as an interpretable additive decomposition.
- **Figure 4 split (Opus discretion exercised):** the brief's Figure 4 is delivered as **Figure 4** (cross-vault replication & purge stability) and **Figure 5** (synthetic Type-I calibration). The two halves answer different questions on different evidence (real held-out ΔLL vs simulated test calibration of the earlier SKAT machinery), so one combined figure would mix scales and invite over-reading.

### Figure 2 Delivery *(file: `figures/fig1_hierarchy_generalization.*`; final Main Fig. 2)*
- **Output Image(s):** `figures/fig1_hierarchy_generalization.png` (+ `.pdf`)
- **Deterministic Plotting Script:** `scripts/plot_fig1_hierarchy.py`
- **Design Rationale (1–2 lines):** (a) schematic of what each additive block "sees" on the −6…0 / E-P-A axis, so readers grasp Order-1/2/3 before any number; (b) a ladder of held-out gain over O1 for every model (CIs only where a direct vs-O1 bootstrap exists), showing MLP 3-seed above v0.6 Pooled in plain sight; (c) the decisive forest of v0.6 − competitor with a value table, orange band for ungated neural benchmarks (T05-S33) and grey band for the secondary Harm128 ablation.
- **Baked-In Classic Legend (Verbatim, Rendered Below Image in Axis-Label Font Size; MANUSCRIPT_PROTOCOL §2.3.4 / §2.4.1):**
  > **Fig. 2 | Double-triads add held-out likelihood beyond pairs and single triads on unseen gene families.**
  >
  > Models were trained on 4,221 yeast ORFs and scored without refitting on unseen final-test genes (1,264 paralog-purged ORFs; 934 genes in 931 paralog families with ≥ 20 reads); a larger held-out log-likelihood gain (ΔLL, nats) means better prediction of where ribosomes pile up in eIF5A-depleted versus wild-type cells. 'Pooled' uses all replicates, while 'B1→B2' and 'B2→B1' train on one biological batch and test on the other (a harder, cross-batch test).
  >
  > **a)** The additive model is built in layers, all on the same 7-codon window −6…0 (A site = 0, P = −1, E = −2, exit tunnel = −3…−6). The single-codon layer learns one weight per sense codon at each of the 7 positions (rare codons dropped). All-pairs adds a weight for every amino-acid pair among those 7 positions (7 choose 2 = 21 position pairs). The double-triad block (the new Order-3 layer) adds a weight for each amino-acid triplet at two overlapping windows: the E–P–A triad (−2,−1,0) and the exit-tunnel triad (−3,−2,−1). The single-triad comparator uses only the E–P–A triad with a stricter count threshold. Ridge penalties (λ) are frozen values.
  >
  > **b)** How much each model beats the single-codon baseline (0 = single-codon); bar colour = evaluation design, label colour = model family (black = structured, purple = RiboTriad, grey = GBDT, orange band = neural-network benchmarks). Every rung of the structured ladder adds held-out signal, and RiboTriad tops every structured model and GBDT (+9,978.67 nats pooled). Honest exception: the 3-seed neural-network ensemble (orange) is higher still in the pooled design (+10,479.63). Error bars = 95% paralog-family bootstrap CIs (2,000 resamples) and exist only for contrasts measured directly against the single-codon baseline; bars without error bars are exact differences of two measured contrasts.
  >
  > **c)** The decisive head-to-head test: each dot is RiboTriad minus a competitor, so right of the zero line = RiboTriad wins. Adding the Order-3 block beats all-pairs by +1,429.47 [+1,266.26, +1,607.11] nats pooled, and beats the single-triad (E–P–A) model by +288.59 [+206.19, +368.11], with all CIs above zero in all three designs. Orange band = neural benchmarks, reported in full: RiboTriad trails the MLP 3-seed ensemble pooled (−500.97 [−703.41, −312.76]; 7-mer purged −473.89) but is statistically indistinguishable from it across batches (+118.56 [−60.68, +300.62]; +52.61 [−115.67, +217.11]); the positive RiboTriad − MLP 1-seed margins are against one seed only and are not a claim that RiboTriad beats the neural model. Grey band = a small secondary ablation (+128 biophysical harmonics added on top of double-triads). Filled markers = paralog-purged test set with CI; black ticks = stricter amino-acid 7-mer homology-purged set (point estimate). † marks the one threshold judged on the point estimate rather than the CI lower bound (its CI is nonetheless above zero).
- **Opus Visual Audit Checklist:**
  - [x] Rendered image inspected directly (zero clipped/overlapping labels or wasted whitespace) — PNG viewed full-frame and zoom-cropped after every layout iteration
  - [x] Mode C composites: varied chart idioms matched to data + cohesive CVD-safe semantic color palette consistent across figures — schematic + ladder bars + forest/value table
  - [x] At least one major "shape of the data" panorama panel in the figure suite shows the full permitted dataset/results topography with key results contextualized onto it — panel b is the full results-set ladder (every model × design)
  - [x] Inner statistical/numerical mechanism of the method is meaningfully exposed visually (beyond black-box headline scores) — suite-level: ED Fig. 2 (tier partition, additive ladder, sample efficiency, λ) and Fig. 6e (quasi-binomial cap)
  - [x] Remaining interesting verified biology falling out of the work was audited and visually represented where warranted — suite-level: Fig. 7 (pair geometry, batch-replicated pair and tripeptide motifs, exit-tunnel triads)
  - [x] Rich for-dummies legend rendered directly below image at font size == axis labels (both 7.0 pt, `LABEL_FS`)
  - [x] Honest scales, clear uncertainty/baselines, and exact parity with verified source artifacts — every number read from JSON at render time; zero hard-coded values

### Figure 3 Delivery *(file: `figures/fig2_negative_controls.*`; final Main Fig. 3)*
- **Output Image(s):** `figures/fig2_negative_controls.png` (+ `.pdf`)
- **Deterministic Plotting Script:** `scripts/plot_fig2_negative_controls.py`
- **Design Rationale (1–2 lines):** two matched panels (Order-3 increment vs Order-2 increment) with identical layout — real designs left, the three controls on a grey background right — so the contrast "Order-3 collapses below zero, Order-2 does not" is read at a glance; (c) shows the pre-registered S2 gates on v0.6 − O1 as % of real Pooled with the 10% / 25% gate lines, verdicts read from `scorecard.primary_rows` (T05-S34; Swapped caveat stated).
- **Baked-In Classic Legend (Verbatim, Rendered Below Image in Axis-Label Font Size; MANUSCRIPT_PROTOCOL §2.3.4 / §2.4.1):**
  > **Fig. 3 | Order-3 gains vanish on negative controls, whereas Order-2 gains partly transfer without treatment.**
  >
  > A negative control asks a question with no eIF5A biology in it: replicate 1 vs replicate 2 of the same strain (WT1 vs WT2; eIF5Ad1 vs eIF5Ad2) or a scrambled pairing that mixes treatment with batch (Swapped batch = eIF5Ad1+WT2 vs WT1+eIF5Ad2). A block that learns real eIF5A-dependent signal should gain nothing (≤ 0) on them; one that learns sequencing quirks or batch drift will 'win' on them too.
  >
  > **a)** Coloured points = real treatment designs; grey points = controls; error bars = 95% paralog-family bootstrap CIs; black ticks = 7-mer homology-purged set and open circles = unpurged set (point estimates, each on its own ORF set: 1,234 and 1,356 ORFs vs 1,264 paralog-purged). Order-3 (double-triad) increment, RiboTriad − all-pairs. Real designs gain +1,429.47 (pooled), +907.92 and +676.66 nats; every control is strictly negative with its whole CI below zero (WT1 vs WT2 −701.16 [−837.80, −564.34]; eIF5Ad1 vs eIF5Ad2 −362.97 [−455.23, −272.52]; Swapped batch −494.01 [−632.19, −360.84]). Order-3 adds no transferable artefact: it is treatment-specific, unqualified.
  >
  > **b)** Order-2 (all-pairs) increment, all-pairs − single-codon. The real pooled gain is large (+8,549.19), but unlike Order-3 it does not vanish on controls: WT1 vs WT2 is null (+36.96 [−98.58, +169.07], 0.4% of real pooled), yet eIF5Ad1 vs eIF5Ad2 keeps +557.09 [+390.17, +724.47] (6.5%) and Swapped batch keeps +1,425.14 [+1,212.70, +1,649.04] (16.7%). Orange = control CI wholly above zero, i.e. some Order-2 structure transfers without the treatment, so Order-2 claims are qualified.
  >
  > **c)** The control thresholds on the whole post-codon model (RiboTriad − single-codon), shown as % of the real pooled gain (+9,978.67). Grey zone = allowed. WT1 vs WT2 must not have a CI above zero (−664.20: met); eIF5Ad1 vs eIF5Ad2 must not have a positive CI or must stay < 10% (+194.12 [+14.24, +376.54] = 1.95%: met, via the < 10% clause); Swapped batch must stay < 25% (+931.13 [+701.87, +1,163.44] = 9.33%: met, but Swapped batch is a treatment-by-batch interaction that can also carry real biological variance). The positive totals here come from Order-2 drift (b), not Order-3 (a). Percent CIs divide the control CI by the fixed real pooled point estimate.
- **Opus Visual Audit Checklist:**
  - [x] Rendered image inspected directly (zero clipped/overlapping labels or wasted whitespace) — PNG viewed full-frame and zoom-cropped after every layout iteration
  - [x] Mode C composites: varied chart idioms matched to data + cohesive CVD-safe semantic color palette consistent across figures — matched dot-and-CI panels + gate bars
  - [x] At least one major "shape of the data" panorama panel in the figure suite shows the full permitted dataset/results topography with key results contextualized onto it — suite-level: Fig. 6a genome skyline (all 5,577 ORFs, splits, purges, paralog arcs); Fig. 1b/4c are the results-set panoramas
  - [x] Inner statistical/numerical mechanism of the method is meaningfully exposed visually (beyond black-box headline scores) — suite-level: ED Fig. 2 (tier partition, additive ladder, sample efficiency, λ) and Fig. 6e (quasi-binomial cap)
  - [x] Remaining interesting verified biology falling out of the work was audited and visually represented where warranted — suite-level: Fig. 7 (pair geometry, batch-replicated pair and tripeptide motifs, exit-tunnel triads)
  - [x] Rich for-dummies legend rendered directly below image at font size == axis labels (both 7.0 pt, `LABEL_FS`)
  - [x] Honest scales, clear uncertainty/baselines, and exact parity with verified source artifacts — every number read from JSON at render time; zero hard-coded values

### Figure 4 Delivery *(file: `figures/fig3_cell_concordance.*`; final Main Fig. 4)*
- **Output Image(s):** `figures/fig3_cell_concordance.png` (+ `.pdf`)
- **Deterministic Plotting Script:** `scripts/plot_fig3_concordance.py`
- **Design Rationale (1–2 lines):** side-by-side Pearson (gate) and Spearman (reported) dumbbells against the four in-run nulls, with the max-null line per tier, so the Order-2 cross-batch Spearman miss (0.3613 / 0.3673 vs 0.3708) is ringed in orange and impossible to overlook (T05-S30 #4, T05-S34); (c) a real − max-null margin heatmap summarises 18 comparisons in one glance (9/9 r, 7/9 ρ); (d) top-20 sign & |Z| ≥ 2 counts give a plain-language replication check.
- **Baked-In Classic Legend (Verbatim, Rendered Below Image in Axis-Label Font Size; MANUSCRIPT_PROTOCOL §2.3.4 / §2.4.1):**
  > **Fig. 4 | Individual tripeptide weights replicate across disjoint gene sets, beyond every empirical null.**
  >
  > To test whether individual weights replicate, the model was fitted independently on the training genes (development + validation, 4,221 ORFs) and on the unseen final-test genes (1,264 paralog-purged ORFs), and the standardised weight (Z) of every amino-acid cell seen in both fits was compared (a correlation near 1 = the same motif effects). Real concordance must beat the highest of four in-run nulls with no treatment contrast (replicate-vs-replicate, batch-vs-batch and the swapped pairing; the 'max null', always Swapped batch here).
  >
  > **a, b)** Each row = one parameter tier × design; coloured shapes = real concordance; small black symbols = the four nulls; the dashed vertical line marks the max null for that tier and the shaded strip spans min–max null. Order-3 clears every null by a wide margin on both metrics (Single triad r = 0.5450–0.6518 vs max null 0.2674; Double-triad ρ = 0.3848–0.4856 vs 0.1832). Order-2 passes every Pearson comparison and pooled Spearman, but its cross-batch Spearman ρ (B1→B2 0.3613, B2→B1 0.3673) falls slightly below the Swapped batch null (0.3708) (orange rings); the same miss appears on the 7-mer purged and unpurged subsets. Shared-cell counts n are printed per row.
  >
  > **c)** The same comparison as one number per cell: real minus max-null correlation. Purple = real beats every null; orange = it does not. Pearson r clears the bar in 9/9 cells (the primary metric), Spearman ρ in 7/9.
  >
  > **d)** A plain-language check: of the 20 cells with the largest weights in the training-gene fit, how many have the same sign AND |Z| ≥ 2 in the unseen-gene fit? Real Order-3 tiers reproduce 14–17 of 20; the Order-3 nulls reproduce 0–5. (Order-2 cells are strong enough that even nulls score highly, echoing its qualification.) Together a–d say the tripeptide weights themselves, not just the overall likelihood, transfer to unseen gene families.
- **Opus Visual Audit Checklist:**
  - [x] Rendered image inspected directly (zero clipped/overlapping labels or wasted whitespace) — PNG viewed full-frame and zoom-cropped after every layout iteration
  - [x] Mode C composites: varied chart idioms matched to data + cohesive CVD-safe semantic color palette consistent across figures — dumbbells vs null strips + diverging margin heatmap + count bars
  - [x] At least one major "shape of the data" panorama panel in the figure suite shows the full permitted dataset/results topography with key results contextualized onto it — suite-level: Fig. 6a genome skyline (all 5,577 ORFs, splits, purges, paralog arcs); Fig. 1b/4c are the results-set panoramas
  - [x] Inner statistical/numerical mechanism of the method is meaningfully exposed visually (beyond black-box headline scores) — suite-level: ED Fig. 2 (tier partition, additive ladder, sample efficiency, λ) and Fig. 6e (quasi-binomial cap)
  - [x] Remaining interesting verified biology falling out of the work was audited and visually represented where warranted — suite-level: Fig. 7 (pair geometry, batch-replicated pair and tripeptide motifs, exit-tunnel triads)
  - [x] Rich for-dummies legend rendered directly below image at font size == axis labels (both 7.0 pt, `LABEL_FS`)
  - [x] Honest scales, clear uncertainty/baselines, and exact parity with verified source artifacts — every number read from JSON at render time; zero hard-coded values

### Extended Data Fig. 3 Delivery *(file: `figures/fig4_replication_purge_stability.*`; moved from M2 Fig. 4 to Extended Data Fig. 3)*
- **Output Image(s):** `figures/fig4_replication_purge_stability.png` (+ `.pdf`)
- **Deterministic Plotting Script:** `scripts/plot_fig4_replication.py`
- **Design Rationale (1–2 lines):** (a) all 18 v06_vs_Dense21 estimates (3 designs × 3 purge levels × 2 tiers) with CIs on a zero-based axis; (b) the same gain per evaluated gene, so purge-driven changes in test-set size cannot masquerade as effect changes; (c) every head-to-head contrast VAL_DEV vs VAULT_FINAL against the identity line; (d) a tier-by-tier CI-verdict matrix that exposes exactly where the ungated neural comparisons are unstable.
- **Baked-In Classic Legend (Verbatim, Rendered Below Image in Axis-Label Font Size; MANUSCRIPT_PROTOCOL §2.3.4 / §2.4.1):**
  > **Extended Data Fig. 3 | The Order-3 gain replicates across held-out gene sets and is stable under homology purging.**
  >
  > The same frozen model was scored on two different held-out gene sets: the validation holdout (trained on 2,806 development ORFs, scored on 1,415) and the final test set (trained on 4,221 development + validation ORFs, 1.5× more, scored on 1,356 never-touched ORFs), so we look for the same direction and similar size rather than identical numbers. Each test set was scored with three homology filters, loosest to strictest: unpurged, paralog-purged and 7-mer purged (also dropping genes that share amino-acid 7-mers with training genes).
  >
  > **a)** The Order-3 gain (RiboTriad − all-pairs) in each design and purge level: grey = validation holdout, purple = final test set, bars = 95% family-bootstrap CI. Pooled paralog-purged +1,390.07 (validation) vs +1,429.47 (final test); every one of the 18 estimates is far above zero, and the two tiers overlap closely.
  >
  > **b)** The gain divided by the number of evaluated genes (nats per gene), so that bigger or smaller test sets do not masquerade as a stronger or weaker effect. The near-flat lines show the effect does not depend on the paralogs (final test 92 ORFs; validation 85) or the amino-acid 7-mer homologs (final test 122 ORFs in total; validation 105) that the purges remove; it dips only slightly under the strictest filter. Shaded bands = 95% CI divided by the same gene count. Evaluated gene counts (validation/final test, pooled) are printed under the axis.
  >
  > **c)** Every head-to-head contrast in the study, validation holdout (x) against final test set (y), paralog-purged subset, all three designs. Points on the dashed diagonal replicated exactly; 23/24 keep their sign across tiers. The exception is vs MLP 3-seed B1→B2 (−240.66 on validation → +118.56 on final test). The structured and GBDT contrasts hug the diagonal; the ungated neural contrasts (orange) scatter furthest from it. The pooled MLP 3-seed deficit is present in both tiers (−253.92 → −500.97).
  >
  > **d)** For each contrast and design: left square = validation holdout (Val), right = final test set (Test); purple = 95% CI above zero (RiboTriad reliably better), orange = below zero (reliably worse), grey = spans zero. All 18 non-neural cells are purple in both tiers. Dashed outlines mark verdicts that changed between tiers: vs MLP 1-seed B1→B2; vs MLP 3-seed B1→B2; vs MLP 3-seed B2→B1.
- **Opus Visual Audit Checklist:**
  - [x] Rendered image inspected directly (zero clipped/overlapping labels or wasted whitespace) — PNG viewed full-frame and zoom-cropped after every layout iteration
  - [x] Mode C composites: varied chart idioms matched to data + cohesive CVD-safe semantic color palette consistent across figures — CI dot strips + per-gene lines with bands + identity scatter + verdict matrix
  - [x] At least one major "shape of the data" panorama panel in the figure suite shows the full permitted dataset/results topography with key results contextualized onto it — panel c places every head-to-head contrast of the study on one identity plot
  - [x] Inner statistical/numerical mechanism of the method is meaningfully exposed visually (beyond black-box headline scores) — suite-level: ED Fig. 2 (tier partition, additive ladder, sample efficiency, λ) and Fig. 6e (quasi-binomial cap)
  - [x] Remaining interesting verified biology falling out of the work was audited and visually represented where warranted — suite-level: Fig. 7 (pair geometry, batch-replicated pair and tripeptide motifs, exit-tunnel triads)
  - [x] Rich for-dummies legend rendered directly below image at font size == axis labels (both 7.0 pt, `LABEL_FS`)
  - [x] Honest scales, clear uncertainty/baselines, and exact parity with verified source artifacts — every number read from JSON at render time; zero hard-coded values

### Extended Data Fig. 4 Delivery *(file: `figures/fig5_synthetic_calibration.*`; moved from M2 Fig. 5 to Extended Data Fig. 4; legend cross-ref queued for Opus PDF/legend sync)*
- **Output Image(s):** `figures/fig5_synthetic_calibration.png` (+ `.pdf`)
- **Deterministic Plotting Script:** `scripts/plot_fig5_synthetic_calibration.py`
- **Design Rationale (1–2 lines):** (a) a waffle of the *same* 30 null datasets under naive vs calibrated testing — the most intuitive possible picture of 100% vs ~0% false positives; (b) every calibrated rate with exact Clopper–Pearson CIs against the 5% line, with the naive test on a clearly marked broken axis so neither scale is distorted; the v0.2–v0.5 scope caveat is stated in the legend.
- **Baked-In Classic Legend (Verbatim, Rendered Below Image in Axis-Label Font Size; MANUSCRIPT_PROTOCOL §2.3.4 / §2.4.1):**
  > **Extended Data Fig. 4 | Quasi-binomial, gene-clustered inference holds the false-positive rate near nominal on simulated null data.**
  >
  > Simulated ribosome-profiling data with zero true effect but realistic nuisances (Zipf read skew, Beta-Binomial overdispersion, nonlinear nuclease bias and AR(1) neighbouring-codon correlation), so a well-behaved 5%-level test flags about 5 in 100 datasets and a broken one nearly all. This calibrates the harmonic / SKAT hypothesis-testing machinery of the earlier development framework, not the RiboTriad held-out likelihood comparisons of Figs 2–4 and Extended Data Fig. 3 directly.
  >
  > **a)** The same 30 null datasets analysed two ways. Each square is one dataset; filled red = the test wrongly declared an effect. Treating every codon site as an independent observation (naive SKAT) rejects 30/30 = 1.000 [0.884, 1.000]. Our quasi-binomial (QB) variance cap with HC2 leverage correction and gene-clustered wild bootstrap rejects 2/30 (16-df harmonic) and 0/30 (1-df SKAT).
  >
  > **b)** False-positive rate of every calibrated test in every scenario, with exact 95% Clopper–Pearson binomial CIs (wider for fewer simulated datasets, n printed per row). Red dashed line = the nominal 5% level. 10/13 calibrated point estimates sit at or below 5%; the highest is QB + gene-cluster 16-df on the same 30 null datasets (n = 30) at 0.067 [0.008, 0.221], and all 13/13 CIs include values ≤ 5%. Key results: Order-2 pure null (n = 200) 16-df harmonic 0.045 [0.021, 0.084], 1-df SKAT 0.025 [0.008, 0.057]; dense Order-2→Order-3 leakage (n = 100) 64-df harmonic 0.010 [0.000, 0.054]; fresh-seed Order-3 leakage (n = 100) 1-df SKAT 0.060 [0.022, 0.126]. The naive test is drawn on a broken axis to keep both scales honest. Caveats: the Order-2 pure-null and dense-leakage panels reuse the simulation seeds on which an earlier miscalibration was found and fixed, so the fresh-seed rows (new, disjoint seeds) are the clean check; the 'capped' leakage rows are a comparison variant, not an oracle (they do not reproduce the capped test's failure on real data).
- **Opus Visual Audit Checklist:**
  - [x] Rendered image inspected directly (zero clipped/overlapping labels or wasted whitespace) — PNG viewed full-frame and zoom-cropped after every layout iteration
  - [x] Mode C composites: varied chart idioms matched to data + cohesive CVD-safe semantic color palette consistent across figures — waffle + Clopper–Pearson forest on a broken axis
  - [x] At least one major "shape of the data" panorama panel in the figure suite shows the full permitted dataset/results topography with key results contextualized onto it — suite-level: Fig. 6a genome skyline (all 5,577 ORFs, splits, purges, paralog arcs); Fig. 1b/4c are the results-set panoramas
  - [x] Inner statistical/numerical mechanism of the method is meaningfully exposed visually (beyond black-box headline scores) — suite-level: ED Fig. 2 (tier partition, additive ladder, sample efficiency, λ) and Fig. 6e (quasi-binomial cap)
  - [x] Remaining interesting verified biology falling out of the work was audited and visually represented where warranted — suite-level: Fig. 7 (pair geometry, batch-replicated pair and tripeptide motifs, exit-tunnel triads)
  - [x] Rich for-dummies legend rendered directly below image at font size == axis labels (both 7.0 pt, `LABEL_FS`)
  - [x] Honest scales, clear uncertainty/baselines, and exact parity with verified source artifacts — every number read from JSON at render time; zero hard-coded values

### Figure 1 Delivery *(file: `figures/fig6_data_panorama.*`; final Main Fig. 1 — shape of the data, Gap 1 + quasi-binomial cap)*
- **Output Image(s):** `figures/fig6_data_panorama.png` (+ `.pdf`)
- **Deterministic Plotting Script:** `scripts/plot_fig6_data_panorama.py` (reads `figures/data/dev_footprint_panorama.json`, `splits/`, purge manifests and the v01 JSON; 24 parity `assert`s)
- **Design Rationale (1–2 lines):** (a) a full-width genome skyline — every valid ORF on all 16 chromosomes, development-set reads as bars, split rugs, paralog-family arcs and purge marks — is the suite's "shape of the data" panorama, showing that the hash split interleaves evenly and where the purged paralogs sit; (b) a split ledger; (c) start/stop metagenes by frame prove codon resolution and the A-site offset; (d, e) the Zipf skew and the quasi-binomial weight cap that tames it, so the reader sees why a handful of genes cannot dominate the fit.
- **Baked-In Classic Legend (Verbatim, Rendered Below Image in Axis-Label Font Size; MANUSCRIPT_PROTOCOL §2.3.4 / §2.4.1):**
  > **Fig. 1 | The shape of the data: genome-wide split and paralog topography, and development-set footprint structure.**
  >
  > Panels a–b use genome annotation and the split manifests only; panels c–e use ribosome footprints from the development set only (2,806 ORFs; 173,239 codon sites with ≥ 20 reads in 1,983 genes), so no held-out footprints are shown (development-set exploratory).
  >
  > **a)** Every one of the 5,577 valid single-exon ORFs on the 16 chromosomes. Above the line: one bar per development-set ORF, height = total footprint reads (log scale); the 50 most-read genes (orange) carry 52.6% of all reads. Below the line: where the development, validation and final-test ORFs sit (the split is a hash of the systematic ORF name, so the three sets interleave evenly along every chromosome). Hanging arcs join members of the 140 multi-gene paralog families (448 ORFs, up to 44 members); orange arcs touch the 92 final-test ORFs removed because a relative sat in the training genes, and orange ticks mark the 30 further ORFs removed by the stricter 7-mer filter.
  >
  > **b)** From 6,008 nuclear ORFs to the scored sets: 5,577 pass the single-exon / length / start–stop checks, then split 2,806 / 1,415 / 1,356. The final test set loses 92 paralogs (→ 1,264) and 30 more by 7-mer similarity (→ 1,234); the validation holdout lost 85 paralogs.
  >
  > **c)** Where footprint ends pile up around the start and stop codon, summed over development-set ORFs (WT1 library, as used for calibration). Dark bars = reading frame 0. Reads switch on sharply 15 nt after the start codon (the first ribosome, with AUG in its P-site), so a read's A-site codon sits 12 nt in; at the stop codon the A-site position holds 1,837 reads and the next codon only 126. 89.55% of gene-body reads fall in frame 0: the data really is codon-resolved.
  >
  > **d)** Genes ranked from most to least read (left to right) and the running share they hold. Reads (orange) are extremely skewed: the top 50 genes hold 52.6% of reads but only 9.5% of codon sites (grey). After the weight cap of panel e (purple) the same 50 genes carry 11.0% of the statistical weight, close to their share of sites, so a few very highly expressed genes cannot dominate the fit.
  >
  > **e)** The cap itself. A plain binomial model trusts a site with n reads n-fold (orange line). The quasi-binomial weight w = n / (1 + ρ(n − 1)) (purple) grows like n for shallow sites but flattens towards 1/ρ, because reads at the same site are not independent draws (overdispersion ρ, estimated on the development set at 0.0761–0.0945; band). Grey bars: how many sites have each read depth (median 45 reads, maximum 89,424); the deepest site counts 6,806× less than under the binomial (at ρ = 0.0761).
- **Opus Visual Audit Checklist:**
  - [x] Rendered image inspected directly (zero clipped/overlapping labels or wasted whitespace) — PNG viewed full-frame and zoom-cropped after every layout iteration
  - [x] Mode C composites: varied chart idioms matched to data + cohesive CVD-safe semantic color palette consistent across figures — genome skyline with rugs and arcs + ledger bars + framed metagene bars + cumulative-share curves + weight curves over a depth histogram
  - [x] At least one major "shape of the data" panorama panel in the figure suite shows the full permitted dataset/results topography with key results contextualized onto it — this is the panorama: panel a shows all 5,577 ORFs with splits, both purges and the 140 paralog families
  - [x] Inner statistical/numerical mechanism of the method is meaningfully exposed visually (beyond black-box headline scores) — panels d–e expose the quasi-binomial cap w = n / (1 + ρ(n − 1)) against the Zipf read skew (top-50 genes 52.6% of reads → 11.0% of weight)
  - [x] Remaining interesting verified biology falling out of the work was audited and visually represented where warranted — codon-resolved periodicity (89.55% frame 0), +15 nt onset / A-site +12, stop cliff 1,837 → 126
  - [x] Rich for-dummies legend rendered directly below image at font size == axis labels (both 7.0 pt, `LABEL_FS`)
  - [x] Honest scales, clear uncertainty/baselines, and exact parity with verified source artifacts — every number read from JSON at render time; zero hard-coded values; footprint numbers asserted against the frozen v01 calibration JSON

### Figure 5 Delivery *(file: `figures/fig7_motif_biology.*`; final Main Fig. 5 — remaining biology, Gap 3; development-set exploratory; legend cross-ref queued for Opus sync)*
- **Output Image(s):** `figures/fig7_motif_biology.png` (+ `.pdf`)
- **Deterministic Plotting Script:** `scripts/plot_fig7_motif_biology.py` (reads `results/v02_ribo_yeast_dev.json` `batch_stratified_o2_scan` and `results/v05_ribo_yeast_pass2.json` `partD2_out_of_sample_concordance`, `b1_vs_b2_o3_concordance`, `top_bperp_tripeptides`; 17 `assert`s)
- **Design Rationale (1–2 lines):** (a) an arc map over the E/P/A + exit-tunnel positions shows the pair geometry that motivated two overlapping triads (E–A strongest, not neighbours); (b) a batch-1 vs batch-2 z-scatter of pair cells and (c) a ranked batch dumbbell of tripeptide cooperativity show which motifs replicate across biological batches; (d) lollipops give the strongest residual tripeptides in each RiboTriad window, including the exit-tunnel triads that no other figure shows.
- **Baked-In Classic Legend (Verbatim, Rendered Below Image in Axis-Label Font Size; MANUSCRIPT_PROTOCOL §2.3.4 / §2.4.1):**
  > **Fig. 5 | Positional geometry and batch-replicated amino-acid motifs of eIF5A-dependent stalling (development-set exploratory).**
  >
  > Every value here comes from development-set scans run while the model was being built (development-set exploratory); the confirmatory evidence that tripeptide effects are real is the held-out likelihood and unseen-gene concordance of Figs 2–4. Positions: 0 = A-site, −1 = P-site, −2 = E-site, −3 … −6 = exit tunnel.
  >
  > **a)** Every pair of positions in the 7-codon window was tested for an amino-acid-pair effect after single codons are accounted for; 17/21 pairs pass family-wise error < 0.05 (14/21 with the 1-df test). Arcs show the 8 strongest (the only ones stored individually); width and number = test statistic. The strongest pair is not two neighbours but the E-site with the A-site (−2, 0; 530), ahead of the neighbouring (−1, 0) and (−2, −1), with exit-tunnel pairs (−3, −1) and (−3, −2) next. That geometry is why RiboTriad uses two overlapping triads, (−2, −1, 0) and (−3, −2, −1), rather than the E–P–A triad alone.
  >
  > **b)** Individual amino-acid pair cells, fitted separately in biological batch 1 (x) and batch 2 (y). Shown: the 10 strongest cells found in either batch (z-scores; 10/10 keep their sign and |z| ≥ 2 in the other batch, both ways). Across all 8,342 pair cells the two batches agree at r = 0.76, against r = 0.12 for the no-treatment replicate comparison. Label = positions: residues.
  >
  > **c)** E–P–A tripeptides after all pair effects are removed, so what is left is cooperativity: each row is one tripeptide scored in batch 1 (○) and batch 2 (●); shown = the 10 strongest found in either batch (16 motifs, all keeping their sign and |z| ≥ 2 in the other batch). Purple, positive = the three residues together stall more than their pairs predict (super-additive: G-D-L, K-D-K, N-D-P, G-G-S, and several proline-containing motifs such as P-P-A and S-P-S); orange, negative = less than predicted (sub-additive: the classic eIF5A motifs P-P-P and K-K-K, whose stall the pair terms already over-count). All 3,179 tripeptide cells: r = 0.68 between batches (replicate null r = 0.12).
  >
  > **d)** The strongest tripeptides in each RiboTriad window once smooth physico-chemical trends (harmonics) are also removed (orthogonal residual, gene-clustered z). Left, E–P–A: non-proline motifs stall more (G-G-S, G-D-L, …), two proline-centred motifs less; small dots = the same motif scored separately in batch 1 (○) and batch 2 (●), all 8 agreeing in sign. Right, exit tunnel (−3, −2, −1): a separate set of motifs, several with proline (D-P-D, D-P-G, K-P-G) on the negative side.
- **Opus Visual Audit Checklist:**
  - [x] Rendered image inspected directly (zero clipped/overlapping labels or wasted whitespace) — PNG viewed full-frame and zoom-cropped after every layout iteration
  - [x] Mode C composites: varied chart idioms matched to data + cohesive CVD-safe semantic color palette consistent across figures — positional arc map + replicate scatter + ranked dumbbell + paired lollipops
  - [x] At least one major "shape of the data" panorama panel in the figure suite shows the full permitted dataset/results topography with key results contextualized onto it — suite-level: Fig. 6a genome skyline (all 5,577 ORFs, splits, purges, paralog arcs); Fig. 1b/4c are the results-set panoramas
  - [x] Inner statistical/numerical mechanism of the method is meaningfully exposed visually (beyond black-box headline scores) — panel c shows tripeptide effects after pair effects are removed (cooperativity), panel d after harmonics are removed (orthogonal residual)
  - [x] Remaining interesting verified biology falling out of the work was audited and visually represented where warranted — this is the remaining-biology figure: pair geometry, batch-replicated pair and E–P–A cells, super- vs sub-additive motifs (P-P-P, K-K-K sub-additive), exit-tunnel triads
  - [x] Rich for-dummies legend rendered directly below image at font size == axis labels (both 7.0 pt, `LABEL_FS`)
  - [x] Honest scales, clear uncertainty/baselines, and exact parity with verified source artifacts — every number read from JSON at render time; zero hard-coded values; only 8 of 21 positional pair statistics are stored, and the figure says so rather than recomputing

### Extended Data Fig. 1 (`edfig1_governance`) Delivery (`M2` Mandatory)
- **Output Image(s):** `figures/edfig1_governance.png` + `figures/edfig1_governance.pdf`
- **Deterministic Plotting Script:** `scripts/plot_edfig1_governance.py`
- **Design Rationale (1–2 lines):** a single left-to-right rail carries the audit passes (GO/NO-GO circles with steer waffles beneath), branching arms and the closed-claim comb above and below it, gate-dot ledgers over each one-shot run, padlocks at each pre-registration, and data-tier seal lanes at the bottom, so a reviewer can trace the anti-leakage lifecycle in one pass.
- **Baked-In Classic Legend (Verbatim, Rendered Below Image in Axis-Label Font Size; MANUSCRIPT_PROTOCOL §2.3.4 / §2.4.1):**
  > **Extended Data Fig. 1 | Development and audit chronology of RiboTriad.**
  >
  > How RiboTriad was built and checked, read left to right: open exploration on the development set only, with read-only audits by a separate AI model family that had to say GO before the validation holdout and then the final test set were each opened once. Procedural context for Methods 4.1 and Extended Data Note 1, not a result in its own right.
  >
  > **a)** Arms. Lines above the rail are ideas pursued alongside the main model (dashed = exploratory). Red × = failed on data; orange × = claim withdrawn, demoted or narrowed after an audit; grey ring = dropped from scope. Labels hanging under the rail list further claims closed or qualified at that point.
  >
  > **b)** Audits. Circles 1–6 are the audit passes in order (1–3 before the validation run, 4 after it, 5 before the final test, 6 after it; orange = NO-GO, black = GO). The small squares under each circle are the auditor's numbered requests ('steers', 35 in total, all parsed from the committed audit log). Square colour = the kind of problem raised (our own grouping); filled = BLOCKING, the next step could not go ahead until it was fixed (15 of them); outline = WORDING, a change to how a result may be described; black dot = partly waived by O.J.R. (3, all about the E. coli cohorts that were then excluded).
  >
  > **c)** Tests and data tiers. Dots above each one-shot run are its pre-registered gates (filled = passed; small grey = secondary ablation checks). The open red dot is the 3-seed neural-network parity gate, demoted to a reported comparison before the validation run; scored as originally written it would have failed in both tiers (−253.92 and −500.97 nats against an allowance of −43.30). Padlocks = SHA256-locked pre-registration before a look. Lanes at the bottom show each data tier sealed (hatched), looked at once (white dot) and spent (black).
- **Opus Governance Figure Audit Checklist:**
  - [x] Swim-lane chronology (development → AUDIT 1 → validation holdout → final test + promotion to the standalone repo & manuscript) clearly aligned
  - [x] Every audit pass, steer count/tag (`[BLOCKING]`/`[WORDING]`/waiver), and confirmatory pass/fail dot parsed programmatically from committed files with `assert` checks (6 passes; 35 steers = 13/7/5/4/3/3; 15 BLOCKING; waivers 4, 5, 6; final test 30/30 primary + 3/3 secondary)
  - [x] All dead-end arms, failed tests, withdrawn/narrowed claims, and post-unblinding bugs shown explicitly (zero sandbagging) — includes the demoted 3-seed MLP parity gate that would have failed as written (−253.92 and −500.97 vs −43.30)
  - [x] Data-tier seal lanes (development open, validation/final test sealed → single look → spent) and SHA256 freeze padlocks rendered clearly
  - [x] Baked-in for-dummies legend below canvas in axis-label font size explicitly noting procedural context for Methods 3.1
  - [x] Rendered image inspected directly (zero clipped/overlapping labels)

### Extended Data Fig. 2 Delivery *(file: `figures/edfig2_mechanism.*`; inner mechanism, Gap 2; development-set exploratory; legend cross-ref queued for Opus sync)*
- **Output Image(s):** `figures/edfig2_mechanism.png` (+ `.pdf`)
- **Deterministic Plotting Script:** `scripts/plot_edfig2_mechanism.py` (reads `results/v05_ribo_yeast_pass2.json` `partE_heldout_tier_partition` / `partA2_sample_efficiency`, `results/v02_ribo_yeast_dev.json` `cv_5fold_v02_ablation`, `results/v06_ribo_yeast_pass3.json` `partA_yeast_5fold_paralog_cv` folds; 14 `assert`s)
- **Design Rationale (1–2 lines):** (a) 100% stacked bars split single-codon and pair gains into chemistry group / exact amino acid / synonymous codon; (b) an additive waterfall shows each block's held-out gain, with an inset of the two triplet steps fold by fold (residual +986.4 > harmonic +565.6); (c) learning curves show dense ridge pairs beating sparse empirical-Bayes screening at every training size; (d) a log-log λ vs block-size scatter shows how hard each block is shrunk.
- **Baked-In Classic Legend (Verbatim, Rendered Below Image in Axis-Label Font Size; MANUSCRIPT_PROTOCOL §2.3.4 / §2.4.1):**
  > **Extended Data Fig. 2 | Inside the additive decomposition: signal partition, additive ladder, sample efficiency and shrinkage.**
  >
  > Measured by 5-fold cross-validation within the development set, never splitting a paralog family; these development-set exploratory numbers guided the design and are not the confirmatory results of Figs 2–4 and Extended Data Fig. 3. Gains are nats summed over the 5 folds; small ticks, inset bars and dots show individual folds.
  >
  > **a)** Where single-codon and pair signal lives. The single-codon gain (+69,916 nats) splits into 52.6% from six coarse chemistry groups, 36.9% from the exact amino acid within its group and 10.4% from which synonymous codon is used. For pairs (+18,297 nats) the exact amino-acid identity dominates (67.6% vs 32.5% for chemistry groups) and adjacent synonymous dicodons add nothing (−19.4 nats, negative in 3 of 5 folds). This is why RiboTriad's higher-order blocks use amino acids, not codons.
  >
  > **b)** The additive ladder, one block at a time, each scored against the step before it. Each order is split into a smooth part (harmonics: low-dimensional physico-chemical trends) and the orthogonal residual left over (specific pair or triplet cells). At the triplet level the residual cells earn more than the smooth trend (+986.4 vs +565.6 nats; both positive in 5/5 folds): the Order-3 signal is carried by specific tripeptides, not a smooth chemical gradient. Inset: the two triplet steps fold by fold.
  >
  > **c)** Why the pair block is dense and ridge-shrunk rather than sparsely screened. Training genes were subsampled to 25% and 50% of each fold (100% = full fold). Dense all-pairs ridge beats sparse empirical-Bayes screening at every size, in every fold (gap −2,301.94, −2,477.51, −4,531.40 nats; 0/5 folds favour screening), and the gap widens with more data. Harmonics on top of dense pairs add little.
  >
  > **d)** How hard each block is shrunk. Each dot is one fold's cross-validated ridge penalty λ against the block's number of parameters (log scales). The 128-harmonic block, with few smooth parameters, needed very heavy shrinkage (λ up to 128,000), consistent with its small secondary gain; the cell-level blocks settle at λ = 25–200. Fitted overdispersion ρ in these folds: 0.0761–0.0779.
- **Opus Visual Audit Checklist:**
  - [x] Rendered image inspected directly (zero clipped/overlapping labels or wasted whitespace) — PNG viewed full-frame and zoom-cropped after every layout iteration
  - [x] Mode C composites: varied chart idioms matched to data + cohesive CVD-safe semantic color palette consistent across figures — 100% stacked bars + waterfall with per-fold inset + learning curves with gap arrows + log-log scatter
  - [x] At least one major "shape of the data" panorama panel in the figure suite shows the full permitted dataset/results topography with key results contextualized onto it — suite-level: Fig. 6a genome skyline (all 5,577 ORFs, splits, purges, paralog arcs); Fig. 1b/4c are the results-set panoramas
  - [x] Inner statistical/numerical mechanism of the method is meaningfully exposed visually (beyond black-box headline scores) — this is the mechanism figure: tier partition, harmonic vs residual triplet gain, dense vs sparse sample efficiency, ridge λ per block
  - [x] Remaining interesting verified biology falling out of the work was audited and visually represented where warranted — the amino-acid-over-codon finding of panel a (dicodons −19.4 nats) is the design-relevant biology here; the motif biology is in Fig. 7
  - [x] Rich for-dummies legend rendered directly below image at font size == axis labels (both 7.0 pt, `LABEL_FS`)
  - [x] Honest scales, clear uncertainty/baselines, and exact parity with verified source artifacts — every number read from JSON at render time; zero hard-coded values; shares computed from summed totals, so the exact-amino-acid share renders 36.9% (25,833.35 / 69,916.31 = 36.95%)

### M2 Notes to Neon for M3 Drafting (artifact-parity findings)
1. **[WORDING] Training-size ratio (Fig. 4).** The brief pairs "`2,806` vs `4,221` ORFs" with "`1.9x`". From the JSONs, VAULT_FINAL vs VAL_DEV training size is `4,221 / 2,806 = 1.5x`; the `1.9x` figure is VAULT_FINAL vs the `~2,250`-ORF DEV 5-fold tuning folds, which is not in these artifacts. Figure 4 states `1.5x`; keep the two ratios distinct in prose.
2. **[WORDING] VAL_DEV eval counts.** `1,415` is the VAL_DEV total eval set; the VAL_DEV primary subset is `1,330` ORFs (`954` genes). Figure 4b prints gene counts per subset.
3. **[WORDING] MLP replication across tiers (T05-S33).** Only the *Pooled* MLP_3seed deficit holds in both tiers (`−253.92 [−462.45, −52.39]` → `−500.97 [−703.41, −312.76]`). Cross-batch MLP verdicts change between tiers: `B1→B2` `v06_vs_MLP_3seed` `−240.66 [−425.67, −56.09]` (VAL_DEV, CI < 0) → `+118.56 [−60.68, +300.62]` (VAULT); `B2→B1` `+872.80 [+689.06, +1,061.90]` → `+52.61 [−115.67, +217.11]`; `B1→B2` `v06_vs_MLP_1seed` `+89.41 [−101.68, +288.46]` → `+337.05 [+129.06, +556.33]`. Avoid saying the neural comparison "replicated" beyond Pooled; Figure 4d shows this explicitly. All 18 non-neural VAL_DEV/VAULT verdicts are CI > 0 in both tiers.
4. **[WORDING] Synthetic rates (Fig. 5).** "Controls Type I error at `<= 0.05`–`0.06`" understates the top end: calibrated point estimates range `0.000`–`0.067` (`10/13` ≤ `0.05`; above: QB Harm16 `2/30 = 0.067`, capped (non-oracle) SKAT1 `2/30 = 0.067`, fresh-seed SKAT1 `6/100 = 0.060`), and all `13/13` Clopper–Pearson lower bounds are `<= 0.05` (`12/13` intervals cover `0.05`; fresh-seed `Harm64` `0/100` `[0.000, 0.0362]` lies wholly below it). Suggest "near-nominal (`0.000`–`0.067`)". *[M5 correction by Opus: the original M2 wording "all 13/13 CIs include 0.05" was wrong; Neon's M4 caught it.]*
5. **[WORDING] Gate type footnote.** `P2 B1→B2 v06_vs_DenseTriEPA15` is gated on the point estimate (`dLL > 0.0`), not `ci_lo > 0` (its CI `[+88.01, +240.48]` is positive anyway). Marked † in Figure 1c; mention in Methods.
6. **[WORDING] Top-20 metric for Order-2.** In Figure 3d, Order-2 nulls also reach `15–20/20` sign & |Z| ≥ 2 (Swapped `20/20`), so the top-20 check is informative for Order-3 only; don't cite Order-2 `20/20` as evidence of specificity.
7. **Figure 1 height.** Fig. 1 renders at ~262 mm tall including its baked legend. If a venue enforces a single-page height (~240 mm), the legend can be moved to caption text in production without touching the plot region.
8. **[WORDING] O1 tier share (ED Fig. 2a).** The exact-amino-acid share of the single-codon gain is `25,833.35 / 69,916.31 = 36.95%`, which the figure renders as `36.9%` from the summed totals; the brief's `37.0%` is not what the summed totals give. Use `36.9%` (or `≈ 37%`) in prose so text and figure agree. The other shares match (`52.6 / 10.4`; pairs `32.5 / 67.6 / −0.1`).
9. **[WORDING] Pair geometry (Fig. 7a).** The v02 positional scan stores individual statistics for only the strongest 8 of 21 position pairs (17/21 pass FWER < 0.05; 14/21 on the 1-df test). Do not quote a ranking beyond those 8.
10. **[WORDING] Exploratory status (T05-S35).** Final Main Fig. 1c–e, Main Fig. 5, and Extended Data Fig. 2 are development-set exploratory; cite them as context and design rationale, never as confirmatory evidence. Final Main Fig. 1a–b (genome, splits, purges) uses annotation and manifests only.
11. **[M6.5 SYNC NOTE TO OPUS] Canonical 5+4 renumbering.** Following O.J.R.'s 5-Main + 4-Extended-Data layout decision, `manuscript/draft.md` now cites: Main Figs 1–5 (`fig6_data_panorama`, `fig1_hierarchy_generalization`, `fig2_negative_controls`, `fig3_cell_concordance`, `fig7_motif_biology`) and Extended Data Figs 1–4 (`edfig1_governance`, `edfig2_mechanism`, `fig4_replication_purge_stability`, `fig5_synthetic_calibration`). Please update the three `"Figs 1–4"` baked-in legend cross-references (`plot_fig7_motif_biology.py` → `"Figs 2–4"`, `plot_edfig2_mechanism.py` → `"Figs 2–4 and Extended Data Fig. 3"`, `plot_fig5_synthetic_calibration.py` → `"Figs 2–4 and Extended Data Fig. 3"`), update `scripts/build_manuscript_pdf.py` to place Main Figs 1–5 inline and Extended Data Figs 1–4 in Extended Data, rebuild, and recompile `manuscript/RiboTriad_manuscript.pdf`. *[Done by Opus, M6.5: three legend cross-references updated and re-rendered (`fig7_motif_biology` panel b labels also de-crowded with leader lines); `build_manuscript_pdf.py` maps the 5 + 4 layout, places main figures at first citation and Extended Data Figs 1–4 one per page with captions from the pointer list; 20-page PDF rebuilt (byte-deterministic) and every page inspected.]*
