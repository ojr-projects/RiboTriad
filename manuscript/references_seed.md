# Seed References (`references_seed.md`) — `RiboTriad`

> **Stage:** Mode C **M1** (`manuscript/references_seed.md`)
> **Verification Status:** Author surnames, publication years, titles, journals, and DOIs below were verified via web search during M1 (2026-12-08). Volume/issue/page details are included only where directly verified in M1; full bibliographic metadata verification and paywall triage are scheduled for **M6** (`refcheck_opus.md` + `refcheck_neon.md`).

---

## Section A — Primary Dataset & `eIF5A` / Tripeptide Stalling Biology

1. **Schuller AP, Wu CC-C, Dever TE, Buskirk AR, Green R (2017).**
   - *Title:* eIF5A Functions Globally in Translation Elongation and Termination.
   - *Journal:* *Molecular Cell* 66(2):194–205.
   - *DOI:* `10.1016/j.molcel.2017.03.003`
   - *Role in Manuscript:* Primary confirmatory dataset (`GSE89704`: *S. cerevisiae* `WT` vs `eIF5Ad` temperature-sensitive depletion, two biological replicate batches `B1`/`B2`), experimental A-site calibration context, and biological benchmark for global elongation/termination defects.

2. **Pelechano V, Alepuz P (2017).**
   - *Title:* eIF5A facilitates translation termination globally and promotes the elongation of many non polyproline-specific tripeptide sequences.
   - *Journal:* *Nucleic Acids Research* 45(12):7326–7338.
   - *DOI:* `10.1093/nar/gkx479`
   - *Role in Manuscript:* Independent biological evidence (5PSeq) establishing that eIF5A relieves ribosome stalling across a broad spectrum of non-polyproline tripeptide motifs, directly motivating Order-3 tripeptide modeling beyond canonical `Pro-Pro` pairs.

3. **Gutierrez E, Shin BS, Woolstenhulme CJ, Kim JR, Saini P, Buskirk AR, Dever TE (2013).**
   - *Title:* eIF5A promotes translation of polyproline motifs.
   - *Journal:* *Molecular Cell*.
   - *DOI:* `10.1016/j.molcel.2013.04.021`
   - *Role in Manuscript:* Foundational discovery of eIF5A requirement for polyproline peptide-bond synthesis at the peptidyl transferase center.

4. **Schuller AP, Green R (2018).**
   - *Title:* Roadblocks and resolutions in eukaryotic translation.
   - *Journal:* *Nature Reviews Molecular Cell Biology*.
   - *DOI:* `10.1038/s41580-018-0011-4`
   - *Role in Manuscript:* Canonical synthesis of eukaryotic elongation pauses, nascent-peptide exit-tunnel geometry, and ribosome-associated resolution pathways.

5. **Dever TE, Dinman JD, Green R (2018).**
   - *Title:* Translation Elongation and Recoding in Eukaryotes.
   - *Journal:* *Cold Spring Harbor Perspectives in Biology*.
   - *DOI:* `10.1101/cshperspect.a032649`
   - *Role in Manuscript:* Canonical review of ribosomal E-, P-, and A-site geometry, peptide-bond formation bottlenecks, and translation elongation factors.

---

## Section B — Ribosome Profiling Foundations, Footprinting Biases & Sequence Models

6. **Ingolia NT, Ghaemmaghami S, Newman JRS, Weissman JS (2009).**
   - *Title:* Genome-wide analysis in vivo of translation with nucleotide resolution using ribosome profiling.
   - *Journal:* *Science*.
   - *DOI:* `10.1126/science.1168978`
   - *Role in Manuscript:* Foundational ribosome profiling (Ribo-seq) paper in *S. cerevisiae*.

7. **Artieri CG, Fraser HB (2014).**
   - *Title:* Accounting for biases in riboprofiling data indicates a major role for proline in stalling translation.
   - *Journal:* *Genome Research*.
   - *DOI:* `10.1101/gr.175893.114`
   - *Role in Manuscript:* Demonstrates how nuclease digestion, ligation, and library biases confound raw Ribo-seq occupancy estimates and why paired-condition / baseline-controlled modeling is essential.

8. **Hussmann JA, Patchett S, Johnson A, Sawyer S, Press WH (2015).**
   - *Title:* Understanding Biases in Ribosome Profiling Experiments Reveals Signatures of Translation Dynamics in Yeast.
   - *Journal:* *PLOS Genetics*.
   - *DOI:* `10.1371/journal.pgen.1005732`
   - *Role in Manuscript:* Characterizes library-preparation and pre-treatment artifacts in yeast Ribo-seq, motivating explicit treatment-vs-control differential modeling and between-replicate negative controls.

9. **Weinberg DE, Shah P, Eichhorn SW, Hussmann JA, Plotkin JB, Bartel DP (2016).**
   - *Title:* Improved Ribosome-Footprint and mRNA Measurements Provide Insights into Dynamics and Regulation of Yeast Translation.
   - *Journal:* *Cell Reports*.
   - *DOI:* `10.1016/j.celrep.2016.01.043`
   - *Role in Manuscript:* Reference baseline on yeast ribosome footprint biases, heavy-tailed gene coverage, and RNase digestion effects.

10. **O'Connor PBF, Andreev DE, Baranov PV (2016).**
    - *Title:* Comparative survey of the relative impact of mRNA features on local ribosome profiling read density.
    - *Journal:* *Nature Communications*.
    - *DOI:* `10.1038/ncomms12915`
    - *Role in Manuscript:* `RUST` framework demonstrating position-wise sequence effects and sequence-dependent footprinting/read-density variation around the A-site.

11. **Gamble CE, Brule CE, Dean KM, Fields S, Grayhack EJ (2016).**
    - *Title:* Adjacent Codons Act in Concert to Modulate Translation Efficiency in Yeast.
    - *Journal:* *Cell*.
    - *DOI:* `10.1016/j.cell.2016.06.005`
    - *Role in Manuscript:* Establishes synonymous adjacent-codon pair effects (`AdjSyn`) in yeast translation, directly motivating inclusion of `Dense21_AdjSyn` as a structured comparator.

12. **Tunney R, McGlincy NJ, Graham ME, Naddaf N, Pachter L, Lareau LF (2018).**
    - *Title:* Accurately modeling biased ribosome footprinting and sequence-dependent ribosome density.
    - *Journal:* *Nature Structural & Molecular Biology*.
    - *DOI:* `10.1038/s41594-018-0080-2`
    - *Role in Manuscript:* `iXnos` regression/neural benchmark modeling codon neighborhood and flanking-sequence bias in ribosome profiling; anchors our neural (`MLP`) and adjacent-codon comparators.

13. **Dao Duc K, Song YS (2018).**
    - *Title:* The impact of ribosomal interference, codon usage, and exit tunnel interactions on translation elongation rate variation.
    - *Journal:* *PLOS Genetics*.
    - *DOI:* `10.1371/journal.pgen.1007166`
    - *Role in Manuscript:* Quantitative modeling of exit-tunnel nascent-chain interactions and multi-position codon context in yeast Ribo-seq.

---

## Section C — Statistical Inference, Overdispersion & Variance-Component Testing

14. **MacKinnon JG, White H (1985).**
    - *Title:* Some Heteroskedasticity-Consistent Covariance Matrix Estimators with Improved Finite Sample Properties.
    - *Journal:* *Journal of Econometrics*.
    - *DOI:* `10.1016/0304-4076(85)90158-7`
    - *Role in Manuscript:* `HC2` leverage adjustment (`(1 - h_i)^{-1/2}`) used in synthetic calibration to eliminate finite-sample hat-matrix residual shrinkage on high-leverage Zipf-dominant genes.

15. **Cameron AC, Gelbach JB, Miller DL (2008).**
    - *Title:* Bootstrap-Based Improvements for Inference with Clustered Errors.
    - *Journal:* *Review of Economics and Statistics*.
    - *DOI:* `10.1162/rest.90.3.414`
    - *Role in Manuscript:* Theoretical basis for gene-clustered Rademacher wild bootstrap inference under intra-gene autocorrelation and Zipf cluster heterogeneity.

16. **Wu MC, Lee S, Cai T, Li Y, Boehnke M, Lin X (2011).**
    - *Title:* Rare-Variant Association Testing for Sequencing Data with the Sequence Kernel Association Test.
    - *Journal:* *American Journal of Human Genetics*.
    - *DOI:* `10.1016/j.ajhg.2011.05.029`
    - *Role in Manuscript:* Variance-component score-test (`SKAT`) foundation adapted for sparse residual motif testing orthogonal to biophysical harmonics (`B^perp`) in `v0.2`–`v0.5` and synthetic calibration.

17. **Ledoit O, Wolf M (2004).**
    - *Title:* A Well-Conditioned Estimator for Large-Dimensional Covariance Matrices.
    - *Journal:* *Journal of Multivariate Analysis*.
    - *DOI:* `10.1016/s0047-259x(03)00096-4`
    - *Role in Manuscript:* Diagonal-target linear covariance shrinkage used to stabilize `64`-df Order-3 harmonic sandwich estimators (`d / (2 G_eff)`) in `v0.3`–`v0.6`.

---

## Section D — Anti-Leakage Governance, Pre-Registration & ML Validation Standards

18. **Dwork C, Feldman V, Hardt M, Pitassi T, Reingold O, Roth A (2015).**
    - *Title:* The reusable holdout: Preserving validity in adaptive data analysis.
    - *Journal:* *Science*.
    - *DOI:* `10.1126/science.aaa9375`
    - *Role in Manuscript:* Theoretical foundation for why iterative model selection ("hillclimbing") invalidates naive holdouts and motivates strict one-shot sealed `VAL_DEV` and `VAULT_FINAL` tiers.

19. **Nosek BA, Ebersole CR, DeHaven AC, Mellor DT (2018).**
    - *Title:* The preregistration revolution.
    - *Journal:* *Proceedings of the National Academy of Sciences (PNAS)*.
    - *DOI:* `10.1073/pnas.1708274114`
    - *Role in Manuscript:* Anchors our SHA256-locked pre-registrations (`VAL_DEV_PREREGISTRATION.md`, `VAULT_FINAL_PREREGISTRATION.md`) and explicit separation of confirmatory tests from exploratory derivations.

20. **Walsh I, Fishman D, Garcia-Gasulla D, Titma T, Pollastri G, ELIXIR Machine Learning Focus Group, Harrow J, Psomopoulos FE, Tosatto SCE (2021).**
    - *Title:* DOME: recommendations for supervised machine learning validation in biology.
    - *Journal:* *Nature Methods*.
    - *DOI:* `10.1038/s41592-021-01205-4`
    - *Role in Manuscript:* Biological ML validation standard (homology/paralog independence, data leakage prevention, and transparent comparator reporting).

21. **Kapoor S, Narayanan A (2023).**
    - *Title:* Leakage and the reproducibility crisis in machine-learning-based science.
    - *Journal:* *Patterns*.
    - *DOI:* `10.1016/j.patter.2023.100804`
    - *Role in Manuscript:* Taxonomy of data/feature/evaluation leakage in ML science, directly addressed in Methods §3.5 alongside our sequence-only paralog purge, frozen one-shot runners, and pre-analysis raw commits.
