# External Pre-Registration Blueprint — `RiboTriad v1.0` Multi-Cohort Confirmatory & Cross-Species Study (`DRAFT`)

> **Status:** `DRAFT` — Incorporating all 11 external reviewer refinements and NCBI GEO accession/replicate verification prior to external timestamping (OSF Registration / GitHub release tag).
>
> **Strict Blinding Rule:** Zero `VAL_DEV` (`50 <= h < 75`) or `VAULT_FINAL` (`75 <= h < 100`) ORFs on **`GSE91064`**, **`GSE132010` (`GSE132007`)**, or **`GSE115162` (`GSE115160` / `GSE115161`)** have been inspected or scored. Frozen `v0.6` confirmatory scripts, split manifests, and `results/v06_*` JSONs remain immutable (`142/142 PASSED` via `scripts/verify_ribotriad_integrity.py`).

---

## 1. Evidentiary Boundary: `GSE89704` vs. New Confirmatory Cohorts

1. **`GSE89704` is NO LONGER confirmatory (`v1.0` development / illustration only):** Reprocessing `GSE89704` from raw FASTQ, replacing normalized position with an absolute start/stop position basis, and moving from fixed `v0.6` ridge penalties to inner cross-validation (`fit_cv`) all occur after the `v0.6` `VAULT_FINAL` test split was opened. Therefore:
   - Any `v1.0` rerun on `GSE89704` (FASTQ footprint-length stratification, queuing-mask ablation, penalty sweep, or total-effect table) is strictly labeled **development and technical illustration** (while untouched `v0.6` outputs remain archived as historical baseline).
   - **All confirmatory claims for `RiboTriad v1.0` rest exclusively on the three new, previously unsealed cohorts:** **`GSE91064`**, **`GSE132010` (`GSE132007`)**, and **`GSE115162` (`GSE115160` / `GSE115161`)**.
2. **Verified NCBI GEO Cohort & Replicate Schedule (Checked Prior to Timestamping):**

| Cohort (SuperSeries / SubSeries) | Reference & GEO PMID | Organism & Assay | Verified Biological Replicates & Sample Groups | Role in `v1.0` |
|---|---|---|---|---|
| **`GSE89704`** (`WT1/2HS`, `eIF5Ad1/2HS`) | Schuller et al. (2017) *Cell*, PMID `28392174` | *S. cerevisiae*, Ribo-seq (HS) | `WT` (`n=2`: `WT1HS`, `WT2HS`), `eIF5Ad` (`n=2`: `eIF5Ad1HS`, `eIF5Ad2HS`) | Technical illustration & `DEV` stress tests only |
| **`GSE91064`** (`BY4741`, `hyp2-1`, `hyp2-3`) | Pelechano & Alepuz (2017) *NAR*, PMID `28549188` / `33575643` | *S. cerevisiae*, 5PSeq (no RNase I) | `BY4741` WT (`n=2`: `rep2`, `rep3` — no `rep1` in GEO), `tif51A-1`/`hyp2-1` (`n=3`), `tif51A-3`/`hyp2-3` (`n=3`) | **Confirmatory** cross-assay eIF5A benchmark (Order-3 null explicitly reportable) |
| **`GSE132010`** (`GSE132007` Ribo-seq) | Manjunath et al. (2019) *Cell Rep*, PMID `31801078` | *H. sapiens* HCT116, Ribo-seq | `NT` (`n=2` sgRNAs `g1`, `g2`), `EIF5A-/-` (`n=2` `g1`, `g2`), `DOHH-/-` (`n=2` `g1`, `g2`) | **Confirmatory** cross-species human eIF5A/DOHH test + **yeast↔human conservation** |
| **`GSE115162`** (`GSE115160` CHX; `GSE115161` CHX+TIG) | Wu et al. (2019) *Mol Cell*, PMID `31858614` | *S. cerevisiae* (`yCW30` WT, `yCW19` 3-AT), Ribo-seq | `CHX`: WT (`n=2`), 3-AT (`n=2`); `CHX+TIG`: WT (`n=3`: `1,2,4`), 3-AT (`n=2`: `1,2`). Analyzed strictly within-protocol | **Confirmatory Order-1 specificity control** (His A-site stall; Order-3 expected ≈ 0) |

---

## 2. Deterministic Hash Splits & Sequence-Only Homology Purging

1. **Yeast ORFs (`GSE89704`, `GSE91064`, `GSE115162`):** Reuse the exact locked `sacCer3` ORF hash `int(sha256(f"weft_ribo_v01:{orf_id}")[:8], 16) % 100` (`DEV < 50`, `50 <= VAL_DEV < 75`, `75 <= VAULT_FINAL < 100`) and sequence-only [`splits/yeast_paralog_clusters.json`](yeast_paralog_clusters.json) plus the `>= 0.20` amino-acid 7-mer containment purge.
2. **Human Genes (`GSE132010` / `GSE132007`):** Partition canonical Ensembl `GRCh38` protein-coding genes (one MANE Select / longest CDS transcript per Ensembl gene ID) deterministically via `int(sha256(f"ribotriad_hs_v10:{gene_id}")[:8], 16) % 100` (`DEV < 50`, `50 <= VAL_DEV < 75`, `75 <= VAULT_FINAL < 100`). Build `splits/v10_human_paralog_clusters.json` strictly from coding/protein sequences (Ensembl gene paralogy + connected components of shared protein `>= 0.20` AA 7-mer Jaccard/containment) prior to reading any `GSE132007` BAM/count matrices. Ensure no paralog family spans `DEV`, `VAL_DEV`, and `VAULT_FINAL`.

---

## 3. Model Specification, Position Basis & Shrinkage Discipline

### 3.1 Absolute Start/Stop Position Basis (Shared Across Genes)
Translation polarity (5' initiation/ramp excess) and 3' termination/run-off gradients depend on **absolute codon distance from start and stop**, not fractional ORF length $x/L$. For every codon site $s$ in an ORF of coding length $L_g$ codons ($0$-indexed codon coordinate $c_s \in \{0, \dots, L_g - 1\}$, $d_{\text{start}} = c_s \ge 0$, $d_{\text{stop}} = (L_g - 1) - c_s \ge 0$), `RiboTriadModel` (`make_position_basis`) appends a **5-term gene-shared basis** alongside the gene-specific intercept $\alpha_g$:
$$\phi_1 = e^{-d_{\text{start}}/15}, \quad \phi_2 = e^{-d_{\text{start}}/60}, \quad \phi_3 = \frac{\log(1 + d_{\text{start}})}{\log(1 + 500)}, \quad \phi_4 = e^{-d_{\text{stop}}/15}, \quad \phi_5 = e^{-d_{\text{stop}}/60},$$
penalized by fixed `ridge_pos = 10.0`. Because $\phi_1 \dots \phi_5$ are functions of absolute codons `(dist_start, dist_stop)` and share one global coefficient vector $\beta_{\text{pos}} \in \mathbb{R}^5$ across all genes while every gene retains its free intercept $\alpha_g$, positional translation gradients are cleanly separated from sequence motif effects without overfitting short vs. long transcripts.

### 3.2 Penalty Stability & Primary Total-Effect Output
1. **Inner-CV Penalty Selection:** Select `(ridge_o2, ridge_tri2)` strictly inside the `DEV + VAL_DEV` training genes via 5-fold paralog-family-grouped cross-validation (`RiboTriadModel.fit_cv`).
2. **Primary vs. Decomposed Motif Output:** Because inner CV optimizes out-of-sample prediction, the partition of mass between Order-2 and Order-3 can shift slightly across datasets even when combined prediction is stable. Therefore:
   - **Primary motif readout:** The **total per-motif effect** summing `O1 AA-mean + O2 pair sum + O3 residual` for each `(-2,-1,0)` and `(-3,-2,-1)` tripeptide, evaluated first across the training decomposition (`motif_effect_table(..., sort_by="total")`).
   - **Mandatory Penalty Sensitivity Sweep:** On every cohort, report held-out `ΔLL`, total motif stability (Spearman $\rho$ / Pearson $r$ of total per-motif log-odds), and the magnitude/variance of the Order-3 residual block across the full `(ridge_o2, ridge_tri2)` grid (`(50, 200, 800, 3200) × (12.5, 50, 200, 800)`).

### 3.3 Shrunken vs. Unshrunken Fold-Changes & Coverage-Valid Intervals
Ridge regression shrinks motif weights toward zero, so bootstrap intervals computed around ridge-penalized weights are biased and do not achieve nominal coverage. Accordingly:
1. All decomposition outputs directly extracted from the penalized `O1 + Dense21 + Tri2_min1` fit are explicitly labeled **`ridge-shrunken`** (`is_shrunken=True`: `shrunken_o1_aa_mean`, `shrunken_o2_pair_sum`, `shrunken_o3_residual`, `shrunken_total_log_odds`, `shrunken_total_fold_change`).
2. For headline motif tables (top motifs selected purely on `DEV + VAL_DEV`, plus curated canonical motifs e.g. `P-P-P`, `D-P-P`, `G-D-L`, `R-E-K`), compute **unshrunken fold-changes and valid 95% paralog-family cluster-bootstrap intervals** via an **independent held-out refit** (`RiboTriadModel.refit_motifs_heldout` with near-zero `motif_ridge = 1e-4` and identical per-gene intercepts + shared position basis on `VAULT_FINAL`).

---

## 4. Technical Controls & Circularity Guards (`GSE89704` Development + New Cohorts)

1. **Fragment-Length Stratification (`GSE89704` FASTQ, Technical Illustration):** Quantify `18–35 nt` footprint length distributions across `WT1HS/2HS` vs. `eIF5Ad1HS/2HS`, calibrate A-site offsets on `DEV` per footprint population, and verify that Order-3 held-out deviance/QLL gain (`ribotriad - all_pairs`) persists independently in canonical `27–30 nt` and short `20–22 nt` footprints.
2. **Upstream Queue Masking (Anti-Circular Definition):** Stacked trailing ribosomes elevate occupancy roughly `~10` codons upstream of a strong elongation stall. If left unmasked, a sequence model can miscredit whatever sequence motif sits ~`10` codons upstream of true stalls (rather than spillover inside `(-3,-2,-1)`).
   - **Non-circular pause set:** Define "strong pause sites" strictly from **(a)** top stalling motifs identified on `DEV + VAL_DEV` training genes, **and (b)** independent external motif lists (**Pelechano & Alepuz 2017** 5PSeq and **Schuller et al. 2017 *in vitro***), **NEVER from the scored held-out test counts**.
   - **Masking window:** Mask codon positions `[-13, -7]` upstream of every external/training strong-pause site (with sensitivity sweep over `[-15, -5]`) and verify that held-out Order-3 gains and total motif fold-changes remain intact (`95% CI_lo > 0`).
3. **Schuller 2017 Circularity Separation:** Because Schuller et al.'s *in vivo* stall list was derived from `GSE89704` itself, any overlap between `GSE89704` `RiboTriad` rankings and Schuller *in vivo* is explicitly designated an **internal consistency check**, whereas **Pelechano & Alepuz 2017 (`GSE91064` 5PSeq)** and **Schuller's reconstituted *in vitro* validation subset** (plus human `GSE132010`) constitute the **independent biological benchmarks**.

---

## 5. Confirmatory Cohort Hypotheses & Pre-Specified Fallbacks

### 5.1 Cohort 2 — `GSE91064` Yeast `eIF5A` 5PSeq (`hyp2-1` / `hyp2-3` vs `BY4741`)
- **Offset Calibration & Assay Reality:** 5PSeq sequences 5'-monophosphorylated Xrn1 co-translational decay intermediates rather than RNase I monosome footprints, yielding a single-stranded exonuclease stop roughly `~17 nt` upstream of the A-site (`~11 nt` upstream of P-site) with weaker 3-nt periodicity. Pre-calibrate the exact 5'-end-to-A-site offset on **`DEV` ORFs only** via termination metagene phasing peak ($d^* \in [14, 20]$ nt) before touching `VAL_DEV`/`VAULT_FINAL`.
- **Pre-Registered Outcome:** Evaluate total sequence decomposition (`RiboTriad` vs `O1` and `all_pairs`) and cross-assay correlation of total motif log-odds between `GSE89704` Ribo-seq and `GSE91064` 5PSeq (`hyp2-1` vs `BY4741`, `hyp2-3` vs `BY4741`) against within-genotype replicate negative controls (`BY4741_rep2 vs BY4741_rep3`, `hyp2-3_rep1 vs hyp2-3_rep2`).
- **Reportable Null Clause:** Explicitly state prior to unsealing that **a null Order-3 incremental gain (`ribotriad - all_pairs` `CI_lo <= 0`) on 5PSeq—if attributable to exonuclease jitter/weaker tripeptide resolution—is a valid, reportable outcome**, alongside whether total motif fold-changes replicate `GSE89704`.

### 5.2 Cohort 3 — `GSE132010` (`GSE132007`) Human HCT116 `EIF5A` KO & `DOHH` KO
- **Pre-Specified Sparsity Fallback Rule:** Human coding space has greater gene length/diversity and potentially sparser per-triad coverage than yeast `GSE89704`. Therefore, select `(min_tri2_count in {1, 5, 15}, ridge_o2, ridge_tri2)` jointly inside 5-fold family-grouped inner CV on `DEV + VAL_DEV`. **Fallback rule:** if `< 500` active Order-3 triads survive at `min_tri2_count = 15` **OR** inner-CV `ΔLL(ribotriad - all_pairs) <= 0` in a contrast, **`all_pairs` (Order-2 + O1) automatically becomes the primary confirmatory human model** while reporting `ribotriad` transparently as secondary (zero post-hoc peeking).
- **Confirmatory Gates:** Primary model beats `O1` (`CI_lo > 0`) on held-out `VAULT_FINAL` paralog-purged human genes in both `EIF5A-/- vs NT` (`g1+g2`) and `DOHH-/- vs NT` (`g1+g2`) and transfers cleanly across independent sgRNAs (`g1 -> g2`, `g2 -> g1`), while same-genotype controls (`NT_g1 vs NT_g2`, `EIF5A_g1 vs EIF5A_g2`, `DOHH_g1 vs DOHH_g2`) remain null or below negative-control bounds.

### 5.3 Headline Biological Finding — Cross-Kingdom Yeast ↔ Human eIF5A Motif Conservation (`H_novel`)
To establish a genuinely new biological result beyond methodological validation, we pre-register four quantitative cross-species conservation tests between yeast (`hyp2` / `eIF5Ad`) and human (`EIF5A-/-` & `DOHH-/-`, which tests specifically whether effects depend on **hypusination**):
1. **Global Motif-Effect Conservation:** Pearson $r$ and Spearman $\rho$ between yeast total per-motif effects (`eIF5Ad` and/or `hyp2-1`/`hyp2-3`) and human `EIF5A-/-` and `DOHH-/-` total per-motif effects across shared E-P-A `(-2,-1,0)` and `(-3,-2,-1)` motifs meeting minimum coverage ($n \ge 20$ sites in both species), contrasted against permutation/replicate-null correlations and against non-eIF5A stress (`GSE115162` 3-AT, specificity control expecting no positive conservation with human eIF5A/DOHH).
2. **Hypusination Phenocopy (`DOHH` vs `EIF5A`):** Correlation of total motif and Order-2/Order-3 profiles between `DOHH-/-` and `EIF5A-/-` KO (`r > 0`, identifying hypusine-dependent vs. non-hypusine motifs).
3. **Zero-Shot Cross-Species Predictive Transfer:** Apply the yeast-fitted amino-acid sequence offset vector directly to unseen human `VAULT_FINAL` genes (`EIF5A-/- vs NT` and `DOHH-/- vs NT`) with only per-gene intercepts $\alpha_g$ profiled on human reads — testing whether yeast eIF5A sequence rules predict human stalling significantly better than yeast `3-AT` sequence rules (`paired difference CI_lo > 0`) and yield `<= 0` on `NT_g1 vs NT_g2`.
4. **Conserved Non-Polyproline vs. Divergent Motifs:** Stratified enrichment of canonical polyproline (`P-P-P`, `X-P-P`, `P-P-X`) and conserved **non-polyproline** tripeptides (e.g., `D-X-X`, `G-X-X`, charged/basic motifs) across both kingdoms via unshrunken held-out refits (`refit_motifs_heldout`).

### 5.4 Cohort 4 — `GSE115162` Yeast `3-AT` (`GSE115160` CHX & `GSE115161` CHX+TIG) as Order-1 Specificity Control
- **Strict Protocol Stratification:** Analyze `3AT_CHX vs WT_CHX` (`GSE115160`) and `3AT_CHXTIG vs WT_CHXTIG` (`GSE115161`) strictly within-protocol (never mixing CHX and CHX+TIG samples).
- **Pre-Registered Specificity Outcome:** 3-aminotriazole inhibits histidine biosynthesis (His-tRNA starvation), inducing an **Order-1 single-codon A-site stall at Histidine (`CAU`, `CAC`)**. Therefore, **`GSE115162` is pre-registered as an Order-1 specificity control, NOT an Order-3 success:**
  - Expected outcome: Massive `O1` gain over null driven by `A-site CAT/CAC` (`shrunken` & `unshrunken log-odds >> 0`), while incremental Order-3 gain is **zero or negligible** (`ΔLL(ribotriad - all_pairs) / ΔLL(O1 - null) < 0.05` and/or Order-3 bootstrap `CI_lo <= 0`).
  - Within-genotype `WT_CHX1 vs WT_CHX2` and `WT_CHXTIG_1 vs WT_CHXTIG_2` serve as negative controls, and `3-AT` motif weights serve as the orthogonal perturbation specificity control against yeast/human `eIF5A` conservation.

---

## 6. Leak-Free Published Comparator Benchmarks (`VAULT_FINAL`)

We drop **`iXnos`** (Tunney et al. 2018; predicts single-condition footprint density via legacy code without a clean paired-reference path) and evaluate three direct comparators against `RiboTriad` on identical paralog-purged `VAULT_FINAL` test splits, all converted to an explicit per-site log-odds offset $\hat{\eta}_i$ scored under the identical `eval_heldout_qll` gene-intercept profiling (at common training $\hat{\rho}$) and `gene_pearson_r_median` / deviance-explained metrics:

1. **Riboformer (Shao et al., *Nat Commun* 2024) — Primary Deep-Learning Comparator:** Takes a reference occupancy profile + local codon sequence directly to predict target condition occupancy. To prevent leaking held-out test denominator counts `(k_treat + k_ctrl)`:
   - *Cross-replicate leak-free protocol (primary):* Train Riboformer on `DEV + VAL_DEV` genes using independent control replicate 1 (`WT_rep1`) + sequence to predict replicate-2 treatment vs replicate-2 control density ($\hat{\mu}^{\text{treat,rep2}}_i$, $\hat{\mu}^{\text{ctrl,rep2}}_i$), evaluating $\hat{\eta}_i = \log(\hat{\mu}^{\text{treat,rep2}}_i + \varepsilon) - \log(\hat{\mu}^{\text{ctrl,rep2}}_i + \varepsilon)$ (and trained end-to-end Riboformer on the same conditional-binomial QLL objective as an ablation) strictly on held-out `VAULT_FINAL` ORFs.
   - *Sequence-only / normalized-profile mode:* When replicates are pooled, feed gene-mean normalized baseline + sequence so no test-site variation leaks.
2. **Ribo-DT-Style Count GLM (Gobet et al., *PNAS* 2020):** Fit separate Negative-Binomial / quasi-Poisson log-linear GLMs for treatment and control counts using codon (`O1`) + adjacent amino-acid pair (`O2`) covariates + gene depth offset on training ORFs (`DEV + VAL_DEV`), converting predictions to $\hat{\eta}_i = \log \hat{\mu}^{\text{treat}}_i - \log \hat{\mu}^{\text{ctrl}}_i$.
3. **Matched Conditional-Binomial Neural & Tree Baselines:** **3-seed PyTorch Sequence+Position MLP** and **Regularized GBDT** trained directly on the exact same training QLL objective, inputs `(X_codons, dist_start, dist_stop)`, and `DEV + VAL_DEV` splits.

Primary head-to-head comparison metrics on `VAULT_FINAL` ORFs: held-out quasi-deviance explained, `gene_pearson_r_median`, held-out `ΔLL` (nats) with 2,000-replicate paralog-family cluster bootstrap 95% CIs, and zero-shot / cross-replicate generalization.
