# Manuscript Narrative Outline (`outline.md`) — `RiboTriad`

> **Stage:** Mode C **M1** (`manuscript/outline.md`)
> **Working Title:** *`RiboTriad`: Hierarchical conditional-binomial decomposition isolates transferable tripeptide ribosome-occupancy effects across unseen gene families*
> **Target Format & Venue Compatibility:** ~4,500–5,500 words, 4 focused main figures (with M2 discretion to split Fig. 4 into Figs. 4–5), compatible with zero-APC **bioRxiv → *PCI Genomics* → *Peer Community Journal***, zero-fee subscription-track ***Biostatistics*** / ***Journal of Computational Biology*** / ***Genomics***, and ***Bioinformatics*** (if institutional Read & Publish or fee waiver applies).
> **Confirmed Scope & Framing Rules (`T05-S27`, `T05-S30`, `T05-S31`, `T05-S33`–`T05-S35`):**
> - Confirmed scope strictly *Saccharomyces cerevisiae* `GSE89704` (`eIF5Ad` vs `WT`); nothing run after `VAULT_RAW_COMMIT = 350e7b1` is confirmatory; excluded *E. coli* cohorts, disomes, cross-kingdom transfer, and Amari `2x2` claims remain outside the confirmed claim boundary.
> - Always describe `v0.6_Primary` (`O1 + Dense21 + Tri2_min1`) as an **interpretable additive decomposition**, never `"mechanistic"`.
> - Order-3 gains are confirmed unqualified; Order-2 gains are explicitly qualified; `MLP_3seed` pooled advantage (`-500.97` prim / `-473.89` AA7) and cross-batch parity (`+118.56`, `+52.61`) plus `VAL_DEV` `T05-S23` demotion are reported transparently.
> - **O.J.R. Narrative Steer:** Confine the AI-hillclimbing provenance (`WEFT` → Neon → Fable `AUDIT 1`–`3` → O.J.R.) and anti-leakage / anti-Goodharting / anti-sandbagging defense strictly to Methods (§3.5) and Supplement so the rest of the paper reads like a standard, rigorous computational biology manuscript.

---

## Abstract (~250 words)
- **Context:** Perturbation ribosome profiling (e.g., `eIF5A` depletion in *Saccharomyces cerevisiae*, `GSE89704`) promises nucleotide-resolution detection of nascent-peptide ribosome-stalling motifs, but true multi-residue signal is easily obscured by Zipf-skewed gene coverage, site-level overdispersion, sequencing/nuclease bias, paralog homology leakage, and lower-order codon or dipeptide confounding.
- **Method (`RiboTriad`):** We formulate an **interpretable additive conditional-binomial log-ratio decomposition** (`O1 + Dense21 + Tri2_min1`) with exact per-gene fixed effects, quasi-binomial variance capping, and hierarchical ridge regularization that isolates single-codon (`O1`), all-21 amino-acid-pair (`Dense21`), and contiguous double-triad (`Tri2_min1`: positions `(-2,-1,0)` and `(-3,-2,-1)`) differential occupancy terms across unseen gene families.
- **Validation & Results:** Evaluated in a one-shot, pre-registered, paralog-purged `VAULT_FINAL` holdout (`1,264` primary ORFs, `934` genes / `931` paralog families with `>= 20` reads; `1,234` AA 7-mer sensitivity ORFs; trained strictly on `4,221` combined `DEV + VAL_DEV` ORFs), `v0.6_Primary` passes `30/30` pre-registered primary gates (`33/33` L-BFGS fits converged). Order-3 tripeptide gains are confirmed unqualified across Pooled (`+1,429.47 [+1,266.26, +1,607.11]` nats over `Dense21`; `+288.59 [+206.19, +368.11]` over `DenseTriEPA15`) and reciprocal cross-batch transfers (`+907.92` `B1→B2`, `+676.66` `B2→B1`), beat every structured comparator and a frozen multi-round `GBDT` (`+1,322.01` pooled), stay strictly negative on all three between-replicate and swapped negative controls (`-701.16`, `-362.97`, `-494.01`), and achieve gene-disjoint tripeptide cell concordance (`r = 0.4504–0.6518`, `rho = 0.3848–0.6033`) well above every empirical null (`<= 0.2674` / `0.2277`). Order-2 gains (`Dense21 - O1 = +8,549.19` pooled) are qualified by non-zero transferable Order-2 drift in `d1_vs_d2` (`6.5%`) and `Swapped` (`16.7%`) controls and cross-batch Order-2 Spearman concordance (`0.3613`/`0.3673` vs `0.3708` max null). Against an ungated 3-seed neural ensemble (`MLP_3seed`), `v0.6_Primary` trails in the pooled design (`-500.97 [-703.41, -312.76]` prim) and is statistically indistinguishable across batches (`+118.56 [-60.68, +300.62]`, `+52.61 [-115.67, +217.11]`), offering transparent motif-level attribution without sacrificing cross-batch generalization.

---

## 1. Introduction (~650 words)
*Reads strictly as a conventional computational biology introduction — no AI-hillclimbing headline.*
1. **Biological Problem:** During translation elongation, nascent polypeptide chemistry within the peptidyl transferase center (PTC) and ribosomal exit tunnel modulates elongation rates. Yeast translation factor `eIF5A` resolves ribosome stalling not only at canonical polyproline tracts (Gutierrez et al., 2013) but across a wide range of non-polyproline tripeptide motifs (Schuller et al., 2017; Pelechano & Alepuz, 2017; Schuller & Green, 2018; Dever et al., 2018).
2. **Statistical & Confounding Obstacles in Ribo-seq:** Extracting genuine higher-order (tripeptide) motif effects from ribosome profiling (`GSE89704`, Ingolia et al., 2009) faces four acute statistical failure modes:
   - *Nuclease/ligation & abundance bias:* Local footprint counts are dominated by gene expression (`Zipf` skew) and position-independent sequence/RNase preferences (Artieri & Fraser, 2014; Hussmann et al., 2015; Weinberg et al., 2016; O'Connor et al., 2016).
   - *Overdispersion & intra-gene correlation:* Treating correlated, overdispersed read counts as independent binomial trials produces catastrophic Type I error inflation.
   - *Paralog homology & data leakage:* Naive gene-level splits allow sequence-identical or paralogous ORFs to appear in both training and test folds, inflating apparent generalization (Walsh et al., 2021; Kapoor & Narayanan, 2023).
   - *Lower-order confounding vs. black-box opacity:* A tripeptide effect is biologically meaningful only if it generalizes to unseen gene families *beyond* single-codon (`O1`), synonymous adjacent-codon (`Gamble et al., 2016`), and all pairwise amino-acid interactions (`Dense21`), whereas unconstrained neural models (Tunney et al., 2018) trade direct motif-level additivity for raw capacity.
3. **Contribution (`RiboTriad`):** We introduce an **interpretable additive conditional-binomial log-ratio decomposition** (`O1 + Dense21 + Tri2_min1`) that cancels shared per-gene and per-site baseline biases via paired treatment-vs-control likelihood conditioning, caps Beta-Binomial overdispersion, regularizes hierarchical sequence blocks via ridge shrinkage, and validates every claim inside a pre-registered, paralog-purged three-tier vault (`DEV`, `VAL_DEV`, `VAULT_FINAL`) on yeast `GSE89704` (`eIF5Ad` vs `WT`).

---

## 2. Results (~1,700 words, mapped 1-to-1 to Figures 1–4)

### 2.1 Paralog-Purged Three-Way Vault Architecture and Hierarchical Model Overview
- Summarize the deterministic `sha256` split across `6,008` nuclear *S. cerevisiae* (`sacCer3`) ORFs: `DEV` (`2,806` valid single-exon ORFs), `VAL_DEV` (`1,415` valid single-exon ORFs), and `VAULT_FINAL` (`1,356` valid single-exon ORFs out of `1,465` in the `75 <= h < 100` hash range).
- Training strictly on combined `DEV + VAL_DEV` (`4,221` ORFs) with frozen `v0.6` ridge penalties; sequence-only purging removes `92` paralogs (`1,264` `primary_multi_mapping_purged` ORFs; `934` genes / `931` paralog families with `>= 20` reads) and `122` ORFs at `>= 0.20` amino-acid 7-mer containment (`1,234` `sensitivity_aa7mer_homology_purged` ORFs).
- All `33/33` L-BFGS fits converge (`success = True`), and `v0.6_Primary` clears `30/30` pre-registered primary confirmatory gates jointly on both `primary` and `aa7mer` subsets (`3/3` secondary `Harm128Tri2_vs_Tri2` ablations also pass).

### 2.2 Contiguous Double-Triads Improve Unseen-Family Likelihood Beyond Amino-Acid Pairs and Single `E-P-A` Triads (**Figure 1**)
- Present `P1 Pooled`, `P2 B1 -> B2`, and `P2 B2 -> B1` held-out conditional-binomial ΔLL on `primary_multi_mapping_purged` (`1,264` ORFs) alongside `sensitivity_aa7mer_homology_purged` (`1,234` ORFs), with 2,000-replicate paralog-family cluster bootstrap 95% CIs:
  - **`v0.6_Primary` vs structured baselines (Primary):**
    - vs `O1`: `+9,978.67 [+9,012.35, +11,092.51]` (Pooled), `+5,655.78 [+4,961.81, +6,459.14]` (`B1→B2`), `+4,664.51 [+4,191.76, +5,213.37]` (`B2→B1`).
    - vs `Dense21`: **`+1,429.47 [+1,266.26, +1,607.11]`** (Pooled), **`+907.92 [+762.63, +1,059.71]`** (`B1→B2`), **`+676.66 [+575.13, +790.59]`** (`B2→B1`); AA7: `+1,348.82`, `+865.49`, `+636.29`.
    - vs `Dense21_AdjSyn`: `+1,395.90`, `+909.72`, `+699.44` (Pooled, `B1→B2`, `B2→B1`).
    - vs `DenseTriEPA15`: **`+288.59 [+206.19, +368.11]`** (Pooled), `+162.94 [+88.01, +240.48]` (`B1→B2`), `+191.73 [+129.49, +255.73]` (`B2→B1`) — proving that adding the exit-tunnel triad `(-3,-2,-1)` and reducing the count threshold (`min_cell_n = 1` with `r = 50` ridge) captures reproducible unseen-family signal missed by `E-P-A` alone.
    - vs `v0.5_Full`: `+713.59`, `+499.09`, `+414.45`.
  - **vs. non-linear / neural comparators (`T05-S33` transparent reporting):**
    - Beats frozen fold-0 `19`-round `GBDT` decisively (`+1,322.01 [+1,117.07, +1,525.12]` Pooled, `+1,090.86` `B1→B2`, `+1,213.67` `B2→B1`).
    - Against the ungated 3-seed PyTorch CUDA ensemble (`MLP_3seed`), `v0.6_Primary` **trails in the pooled design** (`-500.97 [-703.41, -312.76]` prim; `-473.89 [-663.70, -286.28]` AA7) and is **statistically indistinguishable in both cross-batch splits** (`+118.56 [-60.68, +300.62]` `B1→B2`; `+52.61 [-115.67, +217.11]` `B2→B1`). Note also `v0.6 - MLP_1seed` (`+210.31`, `+337.05`, `+184.56`) compares against one seed of a model whose 3-seed ensemble is `~711` nats higher in Pooled, and note that on `VAL_DEV` `P1 MLP_3seed` was demoted pre-unseal (`T05-S23`, `-253.92` vs `-43.30` margin).
  - **Secondary `Harm128` ablation:** `Harm128Tri2_vs_Tri2` adds `+24.21 [+12.74, +35.05]` (Pooled), `+18.08 [+6.43, +29.61]` (`B1→B2`), `+28.24 [+15.67, +40.74]` (`B2→B1`) — a small replicated biophysical signal that does not replace `v0.6_Primary`.

### 2.3 Negative Controls Isolate Treatment-Specific Order-3 Signal from Transferable Order-2 Drift (**Figure 2**)
- Report `S2` negative controls (`WT1_vs_WT2`, `d1_vs_d2`, `Swapped_d1WT2_vs_WT1d2`) on `primary_multi_mapping_purged`:
  - **Order-3 specificity (Unqualified, `T05-S34`):** On all three negative controls, `v0.6_vs_Dense21` is strictly negative with 95% CIs wholly below zero: `WT1_vs_WT2 = -701.16 [-837.80, -564.34]`, `d1_vs_d2 = -362.97 [-455.23, -272.52]`, `Swapped = -494.01 [-632.19, -360.84]` (consistent on `aa7mer` and `full`), proving zero transferable Order-3 artifact above estimation variance.
  - **Order-2 qualification (`T05-S31` #2, `T05-S34`):** While `WT1_vs_WT2` shows negligible Order-2 transfer (`Dense21_vs_O1 = +36.96 [-98.58, +169.07]`, `0.4%` of `P1 Dense21_vs_O1 = +8,549.19`), `d1_vs_d2` retains `+557.09 [+390.17, +724.47]` (`6.5%`; yielding `v0.6_vs_O1 = +194.12 [+14.24, +376.54]`, `1.95%` of `P1 v0.6_vs_O1`, passing the pre-registered `< 10%` gate) and `Swapped` retains `+1,425.14 [+1,212.70, +1,649.04]` (`16.7%`; `v0.6_vs_O1 = +931.13`, `9.33% < 25%`, noting `Swapped` is a treatment-by-batch interaction that can contain biological variance). Hence Order-3 claims are unqualified, whereas Order-2 claims are explicitly qualified.

### 2.4 Gene-Disjoint Cell Parameter Concordance Exceeds Empirical Nulls Across Order-3 Tripeptides (**Figure 3**)
- Present `S1` parameter-level agreement between independent `DEV + VAL_DEV` (`4,221` ORFs) fits and `VAULT_FINAL` (`1,264` primary / `1,234` AA7) fits across Pooled, `B1→B2`, and `B2→B1`, benchmarked against all four in-run null contrasts (`WT1_vs_WT2`, `d1_vs_d2`, `Swapped_d1WT2_vs_WT1d2`, `Batch_B1_vs_B2`):
  - **Order-3 concordance (`O3-EPA`, `n = 1,865` / `1,330` / `1,842` shared cells; `O3-Tri2`, `n = 3,770` / `2,717` / `3,726`):** Clears all four nulls decisively on **both** Pearson `r` (`0.5450–0.6518` vs max null `0.2674` for `O3-EPA`; `0.4504–0.5556` vs max null `0.2125` for `O3-Tri2`) and Spearman `rho` (`0.4865–0.6033` vs `0.2277`; `0.3848–0.4856` vs `0.1832`), with `20/20` Top-20 sign concordance (`14–17/20` with `|Z| >= 2` in both disjoint gene sets).
  - **Order-2 concordance (`order2_all21_post_o1`, `n = 8,162` / `8,022` / `8,158`):** Passes all `9/9` pre-registered Pearson `r` gates (`0.7170` Pooled, `0.5719` `B1→B2`, `0.5961` `B2→B1` vs `0.4735` max `Swapped` null) and passes Spearman `rho` in Pooled (`0.4843` vs `0.3708`), **but falls slightly below the `Swapped` max-null Spearman `rho` in cross-batch splits** (`0.3613` `B1→B2` and `0.3673` `B2→B1` vs `0.3708` primary; consistent across `aa7mer` and `full`), reinforcing the Order-2 qualification (`T05-S30` #4, `T05-S34`).

### 2.5 Cross-Vault Replication Stability, Homology-Purge Invariance, and Synthetic Type-I Calibration (**Figure 4**, or Figs. 4–5 per Opus M2 discretion)
- **Cross-tier & purge stability:** Side-by-side comparison of `VAL_DEV` (`2,806 → 1,415` ORFs: `v06_vs_Dense21 = +1,390.07` Pooled, `+924.35` `B1→B2`, `+584.79` `B2→B1` primary) and `VAULT_FINAL` (`4,221 → 1,264` ORFs: `+1,429.47`, `+907.92`, `+676.66`) across all three subsets (`full`, `primary`, `aa7mer`), demonstrating that neither `92` paralogs nor `122` AA 7-mer overlaps drive the Order-3 effect (while noting `1.9x` training-size scaling between `DEV` tuning and `VAULT_FINAL`).
- **Synthetic overdispersion & leakage calibration (`v05_ribo_synth_cal_pass2.json` & `v06_ribo_o3_fresh_seed_check.json`):** Under realistic Zipf gene dominance, Beta-Binomial overdispersion, nonlinear RNase site bias, and AR(1) autocorrelation, naive Fisher SKAT rejects `30/30` (`100%`) null replicates, whereas our quasi-binomial + `HC2` + gene-clustered wild-bootstrap calibration controls Type I error cleanly across `O2` pure null (`n = 200`: `Harm16 = 0.045`, `SKAT1 = 0.025`, `Omni = 0.030`), `Dense-O2 → O3` leakage (`n = 100`: `Harm64 = 0.010`, `SKAT1 = 0.030`, `Omni = 0.010`), and fresh-seed `O3` leakage (`n = 100`: `Harm64 = 0.000`, `SKAT1 = 0.060`, `Omni = 0.030`).

---

## 3. Methods (~1,600 words)
*Core mathematical/statistical methods (§3.1–§3.4) read cleanly and uninterrupted; procedural AI-hillclimbing provenance and anti-Goodharting/anti-leakage defense sit cleanly in §3.5.*

### 3.1 Dataset Preprocessing, Exact Integer Count Recovery, and A-Site Offset Calibration
- `GSE89704` (`WT1HS`, `WT2HS`, `eIF5Ad1HS`, `eIF5Ad2HS` in *S. cerevisiae* `sacCer3`; `6,008` nuclear ORFs; single-exon valid ORF filters).
- Exact integer read recovery from RPM quanta (`WT1 = 21.3M`, `WT2 = 10.6M`, `d1 = 26.0M`, `d2 = 12.6M`), reading-frame-0 periodicity (`89.5%`), and `+12 nt` A-site offset calibration from START/STOP metagene cliffs (`4.1x` `eIF5Ad` stop-codon surge).

### 3.2 Hierarchical Conditional-Binomial Log-Ratio Model (`O1 + Dense21 + Tri2_min1`)
- Formal likelihood: paired treatment ($y_{g,s}^{(T)}$) vs. control ($y_{g,s}^{(C)}$) counts at codon site $(g, s)$ with total site coverage $N_{g,s} = y_{g,s}^{(T)} + y_{g,s}^{(C)}$, conditioning on exact per-gene fixed effects $\alpha_g$ (library/expression normalization) so shared site-level RNase/ligation biases cancel in the log-odds $\eta_{g,s} = \alpha_g + \mathbf{x}_{g,s}^\top \boldsymbol{\beta}$.
- Quasi-binomial / Beta-Binomial method-of-moments overdispersion cap: site weight $w_s = N_s / (1 + \hat{\rho}(N_s - 1))$, bounding leverage of extreme Zipf hotspots.
- Additive feature hierarchy (`v0.6_Primary`):
  - `O1` (`183` codon columns across `(-2, -1, 0)` or E/P/A context; ridge penalty `r = 40.0`).
  - `Dense21` (all `21` pairwise amino-acid combinations in `-6..0`, `8,400` nominal cells; ridge `r = 200.0`).
  - `Tri2_min1` (contiguous double-triads `(-2,-1,0)` and `(-3,-2,-1)` with `min_cell_n = 1`, `15,305` columns on `DEV`; ridge `r = 50.0`).
  - Secondary `Harm128Tri2` (`r_h3 = 128000.0`, `64`-df orthonormal exit-tunnel biophysical harmonics across both triads).
- Optimization via `L-BFGS` (`max_iter = 2500`, `33/33` `success = True` on `VAULT_FINAL`) and held-out unseen-gene scoring profiling out $\alpha_g$ on evaluation ORFs (`>= 20` reads). Uncertainty via `2,000`-replicate paralog-family cluster bootstrap (`seed = 202606`, evaluation-gene families only). Synthetic `HC2` leverage correction (`MacKinnon & White, 1985`), gene-clustered Rademacher wild bootstrap (`Cameron et al., 2008`), `B^perp` SKAT (`Wu et al., 2011`), and Ledoit–Wolf sandwich shrinkage (`Ledoit & Wolf, 2004`).

### 3.3 Comparator Baselines and Pre-Registered Evaluation Metrics (`P1`, `P2`, `S1`, `S2`)
- Structured comparators (`O1`, `Dense21`, `Dense21_AdjSyn`, `DenseTriEPA15` with `min_cell_n=15, r=25.0`, `v0.5_Full`) and nonlinear/neural comparators (frozen fold-0 `19`-round `GBDT` [`max_depth=8, l2=12800.0, max_leaf_nodes=127, lr=0.1`]; PyTorch CUDA `MLP_1seed` & `MLP_3seed` [`[1024,512], wd=0.001, epochs=16, batch_size=2048`, pinned seeds `[101, 202, 303]`]).
- Explicit disclosure of training-size scaling (`4,221` combined `DEV + VAL_DEV` ORFs in `VAULT_FINAL` vs `~2,250` ORFs in `DEV` 5-fold CV tuning) and `T05-S23` `VAL_DEV` pre-unseal demotion of `MLP_3seed` from a confirmatory gate to a transparent reported benchmark.
- Definitions of `P1` (Pooled), `P2` (`B1→B2`, `B2→B1`), `S1` (gene-disjoint cell-Z Pearson `r` & Spearman `rho` vs 4 in-run nulls, explaining post-`VAL_DEV` pre-vault selection of Pearson `r` alongside Spearman `rho` reporting), and `S2` (`WT1_vs_WT2`, `d1_vs_d2`, `Swapped_d1WT2_vs_WT1d2` controls).

### 3.4 Deterministic Three-Way Hash Split and Sequence-Only Homology Purging
- Locked `sha256("weft_ribo_v01:" + gene_id)` split (`DEV` 50%, `VAL_DEV` 25%, `VAULT_FINAL` 25%) defined prior to any real-data access, enforced by first-line parser guards.
- Sequence-only paralog clustering (`splits/yeast_paralog_clusters.json`, `splits/vault_final_paralog_purge.json`) opening zero `.tar`/`.wig` footprint files: removes `92` sequence-only paralogs in `primary_multi_mapping_purged` (`1,264` ORFs) and `122` ORFs at `>= 0.20` AA 7-mer containment in `sensitivity_aa7mer_homology_purged` (`1,234` ORFs).

### 3.5 Iterative Model Discovery, Adversarial Auditing, and Anti-Leakage Governance
*(Dedicated subsection enclosing the statistical methods per O.J.R.'s narrative steer — concise, factual, directly answering anticipated reviewer concerns.)*
1. **Procedural Hillclimbing Provenance:** Explain candidly that the final `v0.6` estimator was discovered through structured procedural iteration inside `DEV` rather than a single pre-conceived equation: starting from `WEFT`-derived geometric priors (nested Amari codon/AA splits, exit-tunnel biophysical harmonics + 1-df $\mathcal{B}^\perp$ SKAT, sparse empirical-Bayes screening), iterated with an LLM implementer (**Gemini Neon**) and continuously stress-tested by an independent read-only adversarial auditor (**Claude Fable**) across `AUDIT 1` (three passes), `AUDIT 2`, and `AUDIT 3`, with the human principal investigator (**O.J.R.**) adjudicating scope, waivers, and vault unseals.
2. **Evidence of Subtractive Falsification (Not Confirmation Bias):** Document concretely how the iterative loop *killed or demoted* complex hypotheses that failed empirical tests:
   - Plug-in Amari `2x2` dissociation claims were withdrawn after `AUDIT 1` Pass-1 flagged inferential non-identifiability.
   - Synthetic calibration exposed hat-matrix leverage shrinkage (`HC2` fix) and missing `Z_nuis` SKAT bootstrap re-projection.
   - Paralog-grouped `DEV` CV showed `v0.3` sparse screening trailed `Dense21` by `-3,037.93` ΔLL, forcing replacement by dense `Dense21` (`v0.5`).
   - Adding `Harm128` onto `Tri2_min1` yielded `< 5%` incremental gain (`+24.21` vs `+1,429.47` on `VAULT_FINAL`) and inconsistent fold stability on `DEV`, leading us to demote our own biophysical harmonic basis to a secondary ablation and freeze `Tri2_min1` as `v0.6_Primary`.
   - `P1 MLP_3seed` was transparently demoted pre-unseal (`T05-S23`) and reported honestly with its pooled `-500.97` gap rather than hidden.
3. **Defenses Against AI Slop, Goodharting, Sandbagging, and Leakage:** Summarize the six verifiable structural safeguards (Dwork et al., 2015; Nosek et al., 2018; Walsh et al., 2021; Kapoor & Narayanan, 2023):
   - *Physical anti-leakage:* `sha256` 3-way split locked pre-data + sequence-only paralog/7-mer purge (`VAL_DEV` and `VAULT_FINAL` physically skipped in `DEV` scripts).
   - *Pre-registered freeze & one-shot unsealing:* SHA256-locked pre-registrations and frozen runners verified by zero-diff `DEV -> VAL_DEV` regression (`140/140` pre-unseal checks) prior to one-shot execution.
   - *Immutable raw commits:* Raw outputs committed and pushed *before* analysis (`VAL_DEV` `e197f70`; `VAULT_FINAL` `350e7b1`), independently reproduced by the auditor (`1,523.5s`).
   - *Falsifiable negative controls:* All `3/3` negative controls yield strictly negative Order-3 ΔLL (`-701.16` to `-362.97`).
   - *Anti-sandbagging baselines:* Interior-tuned 20+-grid CUDA `MLP_3seed` and `GBDT` comparators with every deficit disclosed (`-500.97` pooled vs `MLP_3seed`).
   - *Full audit trail & integrity verification:* Verbatim archive of all 6 external audit reports (`docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md`) and automated SHA256 verifier (`scripts/verify_ribotriad_integrity.py`, `142/142 PASS`).

---

## 4. Discussion (~700 words)
1. **Biological & Methodological Interpretation:** Contiguous double-triads `(-2,-1,0)` and `(-3,-2,-1)` capture transferable `eIF5Ad`-dependent ribosome-occupancy structure across unseen yeast gene families beyond codons, synonymous pairs, all amino-acid pairs, and single `E-P-A` triads — consistent with nascent-peptide conformational effects spanning both the PTC and the proximal exit tunnel (Pelechano & Alepuz, 2017; Schuller et al., 2017).
2. **Strengths & Honest Limitations (`T05-S33`–`T05-S35`):**
   - *Interpretability vs. black-box capacity:* `v0.6_Primary` trails `MLP_3seed` in pooled likelihood (`-500.97`) while matching it across biological batches (`+118.56`, `+52.61`), offering exact additive motif attribution.
   - *Order-2 vs. Order-3 contrast:* Order-3 effects are strictly treatment-specific and confirmed unqualified, whereas Order-2 carries non-zero batch/condition drift (`6.5%` `d1_vs_d2`, `16.7%` `Swapped`, cross-batch Spearman `rho` below `Swapped` max null).
   - *Scope boundary:* Confirmatory evidence is bounded to yeast `GSE89704` (`eIF5Ad` vs `WT`); cross-species generalization (e.g., bacterial `Δefp` or ribosome-collision disomes) requires future independent pre-registered validation.
   - *Hyperparameter scaling & secondary harmonics:* Fixed `DEV` penalties at `1.9x` training scale and the small replicated `Harm128` signal (`+18.08` to `+28.24` nats).
3. **Software Availability & Outlook:** Installable/reproducible `RiboTriad` scripts and frozen audit archive; closing note on how verifiable vault governance can make AI-assisted statistical discovery trustworthy rather than opaque.

---

## Planned Supplementary Material
- **Supplementary Table S1:** Complete `VAULT_FINAL` scorecard (`30/30` primary gated claims + `6` ungated `MLP` comparisons + `3/3` secondary `Harm128` rows across `primary_multi_mapping_purged`, `sensitivity_aa7mer_homology_purged`, and `sensitivity_full_unpurged`) alongside `VAL_DEV` summary.
- **Supplementary Table S2:** Complete `S1` cell concordance table (`r`, `rho`, shared cell counts, Top-20 sign/`|Z|>=2`) across all 4 nulls and 3 real designs, and `S2` negative controls across all 3 subsets.
- **Supplementary Table S3:** SHA256 provenance manifest for all frozen scripts, split manifests, pre-registrations, and raw commits (`e197f70`, `350e7b1`).
- **Supplementary Note S1:** Procedural `DEV` hillclimbing chronology (`v0.1` → `v0.6`) and reproduction instructions (`verify_ribotriad_integrity.py`).
