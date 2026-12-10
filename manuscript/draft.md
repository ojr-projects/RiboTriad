# RiboTriad: Hierarchical conditional-binomial decomposition isolates transferable tripeptide ribosome-occupancy effects across unseen gene families

Authors: [Author list placeholder]

*Saccharomyces cerevisiae* GSE89704 (eIF5A-depleted vs wild type); frozen confirmatory release.

---

## Abstract

Recovering higher-order nascent-peptide stalling from ribosome profiling is confounded by abundance skew, library biases, overdispersion, paralog leakage, and lower-order sequence effects. We introduce RiboTriad, an interpretable additive conditional-binomial decomposition combining single-codon, all-21 amino-acid-pair, and double-triad terms across the E–P–A and proximal exit-tunnel windows under hierarchical ridge shrinkage. Evaluated in a pre-registered, paralog- and 7-mer homology-purged yeast eIF5A-depletion test set (GSE89704; 4,221 disjoint open reading frames for training), RiboTriad passes all 30 primary gates; a 31st neural-parity gate demoted before validation unsealing would have failed (−500.97 vs −43.30 nats). Order-3 double-triad gains are confirmed unqualified pooled (+1,429.47 nats over all-pairs; +288.59 over single-triad) and across batches (+907.92, +676.66), outperforming all structured baselines and gradient-boosted trees, staying below zero on every negative control (−701.16 to −362.97), and exceeding every null on gene-disjoint concordance (r = 0.45–0.65; ρ = 0.38–0.60). Order-2 gains (+8,549.19 pooled) are qualified by control drift and cross-batch Spearman concordance below the swapped-batch null. Against an ungated 3-seed neural ensemble, RiboTriad trails pooled (−500.97 nats) and is indistinguishable across batches.

---

## 1. Introduction

Ribosome profiling (Ribo-seq) measures ribosome occupancy across translating mRNAs at sub-codon resolution (Ingolia et al., 2009), revealing how nascent polypeptide chemistry inside the peptidyl transferase center (PTC) and ribosomal exit tunnel modulates translation elongation (Schuller & Green, 2018; Dever et al., 2018). In *Saccharomyces cerevisiae*, the translation factor eIF5A was initially linked to polyproline motifs (Gutierrez et al., 2013), before transcriptome-wide ribosome profiling (GSE89704; Schuller et al., 2017) and 5PSeq degradome profiling (Pelechano & Alepuz, 2017) established that eIF5A accelerates peptide-bond formation and termination globally across diverse non-polyproline tripeptides spanning the ribosomal E-, P-, and A-sites.

Isolating higher-order tripeptide stalling effects from Ribo-seq count data remains statistically challenging for four reasons. First, local footprint counts are strongly skewed by transcript abundance, nuclease digestion preferences, and library ligation biases that vary by orders of magnitude across coding positions (Artieri & Fraser, 2014; Hussmann et al., 2015; Weinberg et al., 2016; O'Connor et al., 2016). Second, ribosome counts exhibit extra-binomial overdispersion and intra-gene spatial correlation, so treating individual codons as independent binomial draws inflates false positives and destabilizes motif rankings. Third, standard gene-level random splits leak paralogous coding segments across training and evaluation folds (Walsh et al., 2021; Kapoor & Narayanan, 2023). Fourth, genuine tripeptide enrichments must be separated from single-codon effects, adjacent dicodon pairs (Gamble et al., 2016), pairwise amino-acid interactions, and broader exit-tunnel signals (Dao Duc & Song, 2018). Black-box neural sequence models such as iXnos (Tunney et al., 2018) achieve high predictive capacity by mixing arbitrary multi-residue interactions, leaving open how much transferable signal resides in an interpretable additive tripeptide decomposition and whether black-box gains persist across independent biological batches.

To address these challenges simultaneously, we developed RiboTriad, an interpretable additive conditional-binomial log-ratio decomposition combining single-codon, all-pairs, and contiguous double-triad terms. Modeling paired treatment-versus-control read counts conditional on per-gene fixed effects cancels gene-level and site-invariant biases in the log-odds, while quasi-binomial variance weights limit high-coverage hotspot leverage and hierarchical ridge penalties regularize high-dimensional residue blocks. We evaluate RiboTriad under a pre-registered, three-tier hash-locked split protocol (development set, validation holdout, and one-shot final test set) with sequence-only paralog and amino-acid 7-mer homology purging on *S. cerevisiae* GSE89704. Across held-out gene families, overlapping double-triads spanning the E–P–A (−2, −1, 0) and proximal exit-tunnel (−3, −2, −1) windows deliver unqualified likelihood and parameter-concordance gains above all structured baselines and negative controls, while benchmarking against a multi-seed neural ensemble clarifies where additive order-resolved interpretability matches or trails pooled black-box capacity.

---

## 2. Results

### 2.1 Paralog-Purged Vault Architecture and Hierarchical Model Overview

Confirmatory analyses were scoped prior to unsealing to *S. cerevisiae* RNase I Ribo-seq under auxin-induced eIF5A depletion (GSE89704; Schuller et al., 2017). Two biological replicate batches provide paired high-salt-washed wild-type and eIF5A-depleted libraries. Out of 6,008 nuclear sacCer3 open reading frames (ORFs), deterministic gene-level hashing partitioned 5,577 valid single-exon ORFs across 5,269 paralog families (140 multi-gene families, interleaved along all 16 chromosomes) into a development set (2,806 ORFs), a validation holdout (1,415 ORFs), and a final test set (1,356 ORFs) (Fig. 1a–b; Supplementary Table S4). Models were trained on the combined 4,221 development-and-validation ORFs using locked hyperparameters and evaluated without refitting on three nested test subsets: unpurged (1,356 ORFs), paralog-purged (1,264 ORFs after removing 92 sequence-only paralogs), and 7-mer homology-purged (1,234 ORFs after removing 30 additional ORFs with at least 0.20 amino-acid 7-mer containment). On the development set alone (exploratory context; held-out footprints remain untouched), metagene profiles verify 89.55% frame-0 periodicity and a +12 nt A-site offset, while severe Zipf read-depth skew (52.6% of reads in the top 50 genes) is compressed to 11.0% of total statistical weight by the quasi-binomial variance cap, close to those genes' 9.5% share of active codon sites (Fig. 1c–e).

RiboTriad decomposes the site-level log-odds of eIF5A-depleted versus wild-type footprints additively across three sequence layers spanning positions −6 to 0 (Fig. 2a): single-codon indicators across all seven positions, all 21 amino-acid position pairs, and two contiguous Order-3 amino-acid triads at the E–P–A window (−2, −1, 0) and flanking exit-tunnel window (−3, −2, −1). Across all primary, comparator, batch-split, and negative-control fits on the final test set, all 33 L-BFGS optimizations reached convergence. RiboTriad passed all 30 primary pre-registered gates jointly on the paralog-purged and 7-mer homology-purged test sets (as well as all 30 on the unpurged set and all 3 secondary 128-harmonic checks); a 31st pooled neural-parity gate, demoted on development-set evidence prior to validation unsealing, would have failed in both held-out tiers (−253.92 nats in the validation holdout and −500.97 nats in the final test set against a −43.30 allowance).

### 2.2 Double-Triads Improve Unseen-Family Likelihood Beyond Pairs and Single Triads

On unseen final test families, every rung of the additive hierarchy improves held-out quasi-log-likelihood over the single-codon baseline across pooled evaluation and both reciprocal cross-batch transfers (Fig. 2b; Table 1). On the paralog-purged test set, adding all 21 amino-acid pairs raises held-out likelihood over single codons by +8,549.19 nats pooled, and adding the double-triad block raises this gain to +9,978.67 nats. RiboTriad also leads across both cross-batch transfers (+5,655.78 nats batch 1 to batch 2; +4,664.51 nats batch 2 to batch 1), surpassing every structured baseline and a fixed 19-round gradient-boosted tree model (+8,656.66 nats over single codons pooled).

Head-to-head contrasts confirm that the double-triad block adds reproducible signal beyond all lower-order and single-triad baselines (Fig. 2c; Table 1). Relative to the all-pairs model, RiboTriad gains +1,429.47 nats pooled (95% family-bootstrap CI +1,266.26 to +1,607.11), +907.92 nats from batch 1 to batch 2, and +676.66 nats from batch 2 to batch 1, with comparable margins across the unpurged and 7-mer homology-purged subsets (Supplementary Table S1). It also outperforms the all-pairs plus adjacent-dicodon model (+1,395.90 nats pooled), our prior hybrid model (+713.59 nats), and the gradient-boosted tree comparator (+1,322.01 nats). RiboTriad further exceeds the single-triad (E–P–A) model across all three designs (+288.59 nats pooled; +162.94 nats batch 1 to batch 2; +191.73 nats batch 2 to batch 1), demonstrating that extending Order-3 modeling into the neighboring (−3, −2, −1) exit-tunnel window captures transferable structure missed by the E–P–A triad alone. Adding 128 orthonormal exit-tunnel biophysical harmonics yields a small positive increment (+18.08 to +28.24 nats) that remains secondary to direct double-triad indicators. In exploratory 5-fold cross-validation inside the development set (Extended Data Fig. 2), specific amino-acid identity drives 67.6% of pairwise held-out gain while adjacent synonymous dicodons contribute −19.4 nats (−0.1%, compared with 52.6% coarse chemistry, 36.9% specific amino acid, and 10.4% synonymous codon for single codons), dense ridge-regularized pairs outperform sparse empirical-Bayes screening across 25%–100% training sizes, and orthogonal tripeptide residuals contribute more than smooth biophysical harmonics (+986.4 vs +565.6 nats across all 5 folds).

Benchmarking against ungated PyTorch neural networks separates pooled from cross-batch regimes (Fig. 2b–c; Table 1). In pooled evaluation, the 3-seed neural ensemble outperforms RiboTriad by 500.97 nats on the paralog-purged set (95% CI −703.41 to −312.76). Across independent biological batches in the final test set, however, RiboTriad is statistically indistinguishable from the 3-seed ensemble (+118.56 nats batch 1 to batch 2; +52.61 nats batch 2 to batch 1, both CIs straddling zero). Single-seed neural margins (+210.31 nats pooled) compare against one seed whose three-seed ensemble is roughly 711 nats stronger pooled and are reported without claiming superiority over the neural model. Because cross-batch neural comparisons shifted direction between the validation holdout and the final test set (Supplementary Table S3), we draw no conclusion about why the pooled neural advantage disappears across batches.

| Comparison | Pooled (nats) | Batch 1 → 2 (nats) | Batch 2 → 1 (nats) | Gate status |
|---|---|---|---|---|
| RiboTriad vs single-codon | +9,978.67 [+9,012.35, +11,092.51] | +5,655.78 [+4,961.81, +6,459.14] | +4,664.51 [+4,191.76, +5,213.37] | Gated (6/6 pass) |
| All-pairs vs single-codon | +8,549.19 [+7,704.54, +9,574.30] | +4,747.86 [+4,151.89, +5,447.79] | +3,987.85 [+3,557.57, +4,500.66] | Order-2 baseline |
| RiboTriad vs all-pairs | +1,429.47 [+1,266.26, +1,607.11] | +907.92 [+762.63, +1,059.71] | +676.66 [+575.13, +790.59] | Gated (6/6 pass) |
| RiboTriad vs all-pairs + dicodons | +1,395.90 [+1,232.16, +1,571.54] | +909.72 [+765.08, +1,059.82] | +699.44 [+589.02, +820.37] | Gated (6/6 pass) |
| RiboTriad vs prior hybrid | +713.59 [+592.11, +836.94] | +499.09 [+386.77, +617.89] | +414.45 [+309.31, +516.34] | Gated (6/6 pass) |
| RiboTriad vs single-triad (E–P–A) | +288.59 [+206.19, +368.11] | +162.94† [+88.01, +240.48] | +191.73 [+129.49, +255.73] | Gated (6/6 pass) |
| RiboTriad vs GBDT | +1,322.01 [+1,117.07, +1,525.12] | +1,090.86 [+849.06, +1,341.48] | +1,213.67 [+1,043.99, +1,401.60] | Gated (6/6 pass) |
| 128-harmonic ablation vs RiboTriad | +24.21 [+12.74, +35.05] | +18.08 [+6.43, +29.61] | +28.24 [+15.67, +40.74] | Secondary (3/3 pass) |
| RiboTriad vs MLP (1-seed) | +210.31 [+20.76, +385.32] | +337.05 [+129.06, +556.33] | +184.56 [+16.36, +351.02] | Ungated benchmark |
| RiboTriad vs MLP (3-seed ensemble) | −500.97 [−703.41, −312.76] | +118.56 [−60.68, +300.62] | +52.61 [−115.67, +217.11] | Ungated benchmark |

Table 1. Held-out quasi-log-likelihood differences (nats) on the paralog-purged final test set with 95% family-bootstrap confidence intervals; the full three-subset scorecard appears in Supplementary Table S1. Gate counts reflect joint passage across paralog-purged and 7-mer homology-purged subsets. †Pre-registered on point estimate greater than zero; its 95% CI is nonetheless wholly positive.

### 2.3 Negative Controls Separate Treatment-Specific Order-3 Signal from Order-2 Drift

To verify that higher-order likelihood gains reflect eIF5A-dependent biology instead of library-preparation quirks or batch drift, we evaluated the same training-to-test pipeline on three pre-registered negative controls: wild-type replicates, eIF5A-depleted replicates, and a swapped-batch pairing (Fig. 3; Table 2).

Across all three controls, the Order-3 double-triad increment drops below zero with 95% CIs entirely below zero on the paralog-purged set (−701.16, −362.97, and −494.01 nats; Fig. 3a), with parallel negative values on the unpurged and 7-mer homology-purged subsets (Supplementary Table S2). Because any transferable non-treatment Order-3 structure is smaller than its estimation cost, Order-3 tripeptide gains are confirmed without qualification.

By contrast, the Order-2 all-pairs increment retains measurable non-treatment transfer (Fig. 3b; Table 2). While wild-type replicates remain null (+36.96 nats, 0.4% of the real pooled gain), both depleted replicates (+557.09 nats, 6.5%) and the swapped-batch control (+1,425.14 nats, 16.7%) yield CIs bounded above zero. As a result, the full post-codon model (Fig. 3c) is negative in wild-type replicates (−664.20 nats), modestly positive in depleted replicates (+194.12 nats, or 1.95% of real pooled gain, passing via the pre-registered under-10% clause), and reaches +931.13 nats in the swapped-batch control (9.33%, passing the under-25% gate, where swapped-batch pairing introduces a treatment-by-batch interaction that may carry untested biological variance). Order-2 claims are therefore qualified.

### 2.4 Gene-Disjoint Cell Parameter Concordance Confirms Specific Tripeptide Replication

Aggregate likelihood gains could reflect a global calibration shift instead of reproducible residue-specific parameters. We therefore fit single-codon and uncapped Order-2 baseline models independently on the 4,221 training ORFs and 1,264 unseen paralog-purged test ORFs, then correlated standardized gene-clustered score Z-statistics across shared motif cells against four in-run empirical nulls (Fig. 4; Table 2; full matrix in Supplementary Table S2).

Both Order-3 parameter sets exceed every empirical null by wide margins across pooled and cross-batch evaluations on both Pearson linear correlation (the pre-registered gating metric; Fig. 4a) and Spearman rank correlation (Fig. 4b). On the paralog-purged set, the single-triad E–P–A tier achieves Pearson r = 0.5450–0.6518 against a maximum null of 0.2674, while the double-triad tier achieves r = 0.4504–0.5556 against 0.2125, with analogous separation on Spearman ρ. Among the top 20 training-set Order-3 tripeptides ranked by |Z| (Fig. 4d), 14–17 of 20 reproduce with the same sign and |Z| ≥ 2 in unseen test genes (20/20 sign concordance across both purged subsets), compared with 0–5/20 across all four nulls.

The Order-2 all-pairs tier clears all 9 pre-registered Pearson gates (r = 0.5719–0.7170 vs 0.4735 max null) and pooled Spearman concordance (ρ = 0.4843 vs 0.3708), but falls below the swapped-batch maximum null on cross-batch Spearman ρ (0.3613 and 0.3673 vs 0.3708; Fig. 4b–c). Order-2 nulls also score 15–20/20 on the top-20 check (Fig. 4d), reinforcing why Order-2 claims are qualified.

### 2.5 Positional Geometry and Batch-Replicated Motifs (Development-Set Exploratory)

To examine which ribosome positions and amino-acid motifs carry eIF5A-dependent signal without post-unseal cherry-picking on the locked test set (whose archived output records aggregate concordance instead of motif strings), we inspected exploratory development-set scans (Fig. 5; Supplementary Table S3). Across the 7-codon window, 17 of 21 amino-acid position pairs pass family-wise error < 0.05 (14 of 21 on the 1-df test). Among the eight individually stored strongest pairs (Fig. 5a), the non-adjacent E-to-A spanning pair (−2, 0) ranks highest with a 16-df harmonic statistic of 530.2, ahead of adjacent (−1, 0) and (−2, −1) and exit-tunnel pairs (−3, −1) and (−3, −2), explaining biologically why double-triad modeling outperforms the E–P–A triad alone. Across all 8,342 active pair cells, biological batches correlate at r = 0.76 versus 0.12 for the wild-type replicate null, with 10 of 10 top cells reproducing in both directions (Fig. 5b).

After removing all pairwise effects, tripeptide cooperativity across 3,179 E–P–A cells replicates at r = 0.68 between batches versus 0.12 for the replicate null (Fig. 5c). Top replicated motifs separate into super-additive enhancers (such as G-D-L, K-D-K, N-D-P, G-G-S, and P-P-A) versus sub-additive negative residuals on canonical homopolymers (P-P-P and K-K-K), whose stall pairwise terms already over-predict. Once smooth biophysical harmonics are also removed (Fig. 5d), 8 of 8 top orthogonal E–P–A tripeptides replicate across batches with matching sign and |Z| ≥ 2.2, pairing six positive non-polyproline motifs including G-G-S, G-D-L, and G-S-T (Pelechano & Alepuz, 2017; Schuller et al., 2017) with two negative proline-centered residuals (V-P-S and V-P-T; Supplementary Table S3), while the neighboring exit-tunnel window (−3, −2, −1) surfaces a distinct motif set (positive T-H-P, K-D-G, and L-L-E versus negative proline-containing D-P-D, D-P-G, and K-P-G).

| Part A: Negative controls (ΔLL, nats) | Order-3 increment (RiboTriad − all-pairs) | Order-2 increment (all-pairs − single-codon) | Total post-codon (RiboTriad − single-codon) | Gate result |
|---|---|---|---|---|
| Wild-type replicate (WT1 vs WT2) | −701.16 [−837.80, −564.34] | +36.96 [−98.58, +169.07] | −664.20 [−868.15, −476.62] | Pass |
| Depleted replicate (eIF5Ad1 vs eIF5Ad2) | −362.97 [−455.23, −272.52] | +557.09 [+390.17, +724.47] | +194.12 [+14.24, +376.54] | Pass (< 10% clause) |
| Swapped batch (eIF5Ad1+WT2 vs WT1+eIF5Ad2) | −494.01 [−632.19, −360.84] | +1,425.14 [+1,212.70, +1,649.04] | +931.13 [+701.87, +1,163.44] | Pass (< 25%) |

| Part B: Gene-disjoint concordance | Pooled (r / ρ) | Batch 1 → 2 (r / ρ) | Batch 2 → 1 (r / ρ) | Max empirical null (r / ρ) |
|---|---|---|---|---|
| Order-3 single-triad (E–P–A) | 0.6518 / 0.6033 | 0.5559 / 0.5066 | 0.5450 / 0.4865 | 0.2674 / 0.2277 |
| Order-3 double-triad | 0.5556 / 0.4856 | 0.4695 / 0.4065 | 0.4504 / 0.3848 | 0.2125 / 0.1832 |
| Order-2 all-pairs | 0.7170 / 0.4843 | 0.5719 / 0.3613* | 0.5961 / 0.3673* | 0.4735 / 0.3708 |

Table 2. Negative-control log-likelihood increments (Part A) and gene-disjoint cell-parameter concordance (Part B) on the paralog-purged final test set; all three subsets and individual nulls appear in Supplementary Table S2. *Falls below the swapped-batch maximum empirical null on Spearman ρ.

### 2.6 Cross-Tier Replication, Homology-Purge Stability, and Synthetic Calibration

The Order-3 gain replicates closely between the earlier validation holdout (+1,390.07 nats pooled) and the final test set (+1,429.47 nats pooled), even though the final training set is 1.5-fold larger (Extended Data Fig. 3a; Supplementary Table S3). Normalizing gains per evaluated gene remains within 5% from the unpurged to the 7-mer homology-purged subset (−4.6% pooled; Extended Data Fig. 3b), confirming that the 122 excluded paralogs and 7-mer homologs do not drive the tripeptide signal. Across all head-to-head comparisons between tiers (Extended Data Fig. 3c–d), all 18 non-neural comparisons align along the diagonal with CIs excluding zero in both tiers, whereas all three cross-batch neural comparisons shift between the validation holdout and final test set.

Because RiboTriad relies on the quasi-binomial variance capping and gene-clustered inference framework from our earlier development engine, we also verified synthetic Type I error control under simulated Ribo-seq nuisance (Extended Data Fig. 4; noting that Extended Data Fig. 4 calibrates the earlier harmonic and orthogonal SKAT hypothesis tests instead of the held-out likelihood comparisons). Under simulated transcript-abundance skew, Beta-Binomial overdispersion, nonlinear RNase bias, and AR(1) autocorrelation with zero true signal, naive site-level testing falsely rejects 30/30 null datasets (Extended Data Fig. 4a). Incorporating Beta-Binomial variance capping, HC2 leverage adjustment, and gene-clustered Rademacher wild bootstrap reduces rejections on those same 30 datasets to 2/30 (16-df harmonic) and 0/30 (1-df SKAT), and maintains near-nominal error rates across 200 Order-2 pure nulls, 100 dense leakage checks, and 100 disjoint fresh-seed checks (0.000–0.067; all 13/13 lower confidence bounds ≤ 0.05; Extended Data Fig. 4b; Supplementary Table S3).

---

## 3. Methods

### 3.1 Procedural Model Discovery and Anti-Leakage Governance

The RiboTriad estimator grew out of the principal investigator's initial geometric decomposition ideas and biological framing, then underwent iterative statistical refinement by an AI implementer inside the isolated development split. Before any held-out split was unsealed, an independent model family conducted read-only adversarial code and statistical audits across three audit stages, with the principal investigator adjudicating scope boundaries, waivers, and vault unseals. Sealed single-shot validation and test vaults, cryptographic pre-registration, falsifiable negative controls, and verbatim logs of rejected hypotheses and bugs protect against adaptive overfitting, Goodharting, and sandbagging (full procedural record in Extended Data Fig. 1 and Extended Data Note 1). Having bounded discovery provenance above, Sections 3.2–3.6 present the data processing, statistical, and validation specifications in standard standalone form.

### 3.2 Dataset Preprocessing, Integer Count Recovery, and A-Site Calibration

Raw *S. cerevisiae* high-salt-washed ribosome-footprint libraries (WT1HS, WT2HS, eIF5Ad1HS, and eIF5Ad2HS, selected prior to exploratory analysis) from auxin-induced eIF5A depletion (yCW33) and wild-type (yCW30) cells grown with 0.5 mM auxin (GSE89704; Schuller et al., 2017; unwashed series omitted) were mapped onto the sacCer3 nuclear genome and annotation (6,008 ORFs). Valid single-exon nuclear ORFs of length at least 180 nt (60 codons) divisible by 3, padded by at least 60 nt of flanking genomic sequence, beginning with ATG, ending in a canonical stop codon (TAA, TAG, or TGA), and free of internal stops or ambiguous codons were retained (5,577 valid ORFs total). Because GSE89704 tracks report reads-per-million (RPM) values, integer read counts were recovered from each library's uniform single-read RPM quantum (Supplementary Table S4). Metagene alignment on the development set confirmed 89.6% reading-frame-0 periodicity and calibrated the A-site offset to +12 nt, consistent with the +15 nt start-codon onset and +12 nt stop-codon cliff (Fig. 1c; Supplementary Table S4). Interior codons provided paired treatment counts $k_{g,s}$ and total counts $n_{g,s}$ at each site $s$ in gene $g$, retaining evaluation genes with at least 20 total reads in pooled scoring, 8 in cross-batch splits, and 10 in negative controls.

### 3.3 Hierarchical Conditional-Binomial Log-Ratio Model and Overdispersion Capping

At each coding site $(g, s)$ with non-zero total footprints $n_{g,s} > 0$, conditioning on the site sum $n_{g,s}$ cancels position-invariant mRNA abundance, fragment-length, and ligation/nuclease baseline factors shared between depleted and wild-type libraries, yielding a binomial log-odds model for $y_{g,s} = k_{g,s} / n_{g,s}$:

$$\eta_{g,s} = \operatorname{logit}\!\left(\mathbb{E}[y_{g,s} \mid n_{g,s}]\right) = \alpha_g + \mathbf{x}_{g,s}^\top \boldsymbol{\beta},$$

where $\alpha_g$ is an unpenalized per-gene fixed effect absorbing gene-level differential translation and library depth, and $\mathbf{x}_{g,s}$ encodes the 7-codon nascent-peptide window spanning positions $p \in \{-6, -5, -4, -3, -2, -1, 0\}$ (0 = A-site, −1 = P-site, −2 = E-site, −6 to −3 = proximal exit tunnel). Intuitively, $\alpha_g$ removes transcript-wide shifts so $\boldsymbol{\beta}$ isolates sequence-dependent elongation pauses within each transcript. To prevent high-depth coverage hotspots in abundant genes from dominating inference, we estimate a global Beta-Binomial overdispersion parameter $\hat{\rho}$ by method of moments from an initial single-codon fit ($\hat{\rho} = 0.0777$ pooled, $0.0780$ batch 1 to batch 2, and $0.1171$ batch 2 to batch 1) and cap site weights via the quasi-binomial variance factor (Fig. 1d–e):

$$w_{g,s} = \frac{n_{g,s}}{1 + \hat{\rho}\,(n_{g,s} - 1)}.$$

All models minimize the weighted ridge-penalized negative conditional-binomial log-likelihood

$$\mathcal{L}(\boldsymbol{\alpha}, \boldsymbol{\beta}) = -\sum_{g,s} w_{g,s}\left[y_{g,s}\log p_{g,s} + (1 - y_{g,s})\log(1 - p_{g,s})\right] + \frac{1}{2}\sum_j \lambda_j \beta_j^2, \qquad p_{g,s} = \sigma(\alpha_g + \mathbf{x}_{g,s}^\top \boldsymbol{\beta}),$$

jointly over $(\boldsymbol{\alpha}, \boldsymbol{\beta})$ via L-BFGS (maximum 2,500 iterations, warm-started along the model ladder). RiboTriad comprises three additive blocks with fixed development-tuned ridge penalties (Extended Data Fig. 2; Supplementary Table S4):
1. Single-codon block (ridge $\lambda = 40.0$): sparse indicators over sense codons across all 7 positions (−6 to 0), omitting one reference codon per position and retaining codons with training count at least 5 (up to 420 columns).
2. All-pairs block (ridge $\lambda = 200.0$): all $\binom{7}{2} = 21$ amino-acid position pairs across −6 to 0, retaining cells with training count at least 15 and dropping the single most frequent reference cell per pair.
3. Double-triad block (ridge $\lambda = 50.0$): two contiguous Order-3 amino-acid windows—the E–P–A triad (−2, −1, 0) and the adjacent exit-tunnel triad (−3, −2, −1)—retaining all cells observed at least once in training (minimum count 1, dropping the most frequent reference cell per triad).

When scoring unseen held-out genes, fixed effects $\alpha_g$ are profiled out separately on the evaluation genes (10 Newton steps with fixed offset $\mathbf{x}_{g,s}^\top \hat{\boldsymbol{\beta}}$ and $\hat{\rho}$-capped weights $w_{g,s}$), ensuring uniform intercept treatment across every structured and black-box model. Paired held-out log-likelihood differences and 95% confidence intervals are computed by 2,000 cluster-bootstrap resamples over evaluation paralog families (seed 202606), preventing multi-gene families from inflating precision.

### 3.4 Comparator Models, Gene-Disjoint Concordance, and Pre-Registered Gate Rules

RiboTriad was benchmarked against five structured comparators and three nonlinear or neural comparators trained on shared site weights and gene splits (complete hyperparameter specifications in Supplementary Table S4):
- All-pairs plus adjacent dicodons: all-pairs block plus adjacent synonymous codon pairs at (−1, 0) and (−2, −1) screened via gene-clustered $|Z| \ge 3.3$.
- Single-triad (E–P–A) model: all-pairs block plus only the (−2, −1, 0) E–P–A triad with minimum training count 15.
- Prior hybrid model: earlier architecture combining all-pairs, Order-2 biophysical harmonics, adjacent dicodons, E–P–A harmonics, and sparse-screened orthogonal E–P–A tripeptides.
- 128-harmonic ablation (secondary non-gating): RiboTriad augmented with 128 weighted-orthonormal Order-3 biophysical harmonics across both contiguous triads.
- Gradient-boosted decision trees (GBDT): histogram gradient-boosted classifier over 42 sequence and biophysical features using the pre-specified development configuration.
- Single-seed and 3-seed neural networks (ungated benchmarks): PyTorch CUDA two-layer perceptrons over 168 amino-acid and biophysical features selected from a 20+-configuration development grid.

All ridge penalties and tree parameters were tuned on 5-fold cross-validation splits inside the development set (~2,250 training ORFs) and applied unchanged to the final training set of 4,221 ORFs (1.9-fold larger than development folds and 1.5-fold larger than validation training). All 30 primary confirmatory gates require joint passage on the paralog-purged and 7-mer homology-purged test sets: pooled and cross-batch likelihood gates demand a positive 95% CI lower bound except batch 1 to batch 2 against the single-triad E–P–A model, which was pre-registered on point estimate greater than zero (marked † in Fig. 2c and Table 1; its 95% CI still excludes zero).

For gene-disjoint parameter concordance, single-codon and uncapped 3-face Order-2 baseline models were fit independently on training and final test genes. Residual gene-clustered score Z-statistics for every cell shared with count at least 20 in both disjoint sets were compared by Pearson r (pre-registered criterion requiring real correlation above the maximum empirical null; no uncertainty interval was computed for the real-minus-null margin) and Spearman ρ against four in-run nulls. Negative-control gates required non-positive Order-3 increments across all controls, a non-positive total post-codon CI for wild-type replicates, total post-codon below 10% of the real pooled gain (or non-positive CI) for depleted replicates, and total post-codon below 25% of the real pooled gain for the swapped-batch control.

### 3.5 Synthetic Overdispersion and Variance-Component Calibration

For synthetic Type I error calibration (Extended Data Fig. 4), hypothesis tests from the earlier development framework project out nuisance terms via an exact Schur-complement projector, apply MacKinnon–White HC2 leverage scaling $r_i / \sqrt{1 - h_i}$ (MacKinnon & White, 1985), evaluate 16-df (Order-2) and 64-df (Order-3) biophysical harmonic Wald statistics stabilized with diagonal-target shrinkage inspired by Ledoit–Wolf (Ledoit & Wolf, 2004), test orthogonal residual motif variance via a 1-df SKAT score statistic (Wu et al., 2011) scaled by median bootstrap dispersion, and obtain empirical p-values via gene-clustered Rademacher wild bootstrap (Cameron et al., 2008). Synthetic suites simulate transcript-abundance skew, Beta-Binomial overdispersion, nonlinear RNase bias, and AR(1) codon autocorrelation across 30, 100, and 200 replicates with exact 95% Clopper–Pearson intervals. As disclosed in Extended Data Fig. 4b and Supplementary Table S3, the 200-replicate Order-2 pure-null and 100-replicate dense leakage suites reuse the diagnostic seeds on which HC2 leverage and nuisance-reprojection fixes were identified (reducing rejections from 19/200 to 9/200 and 13/100 to 1/100), the lower dispersion-scaling floor was tuned from 0.5 to 0.1 after 1-df SKAT yielded 0/200, and the capped-nuisance rows are a comparison variant rather than an oracle, whereas the disjoint 100-replicate fresh-seed suite provides the independent calibration check.

### 3.6 Deterministic Three-Way Hash Split and Sequence-Only Homology Purging

Every ORF was assigned deterministically prior to accessing any Ribo-seq file via:

```python
h = int(hashlib.sha256(f"weft_ribo_v01:{gene_id}".encode("utf-8")).hexdigest()[:8], 16) % 100
# development set: h < 50 (50%); validation holdout: 50 <= h < 75 (25%); final test set: 75 <= h < 100 (25%)
```

All exploratory scripts enforced a first-line parser guard skipping non-development ORFs so held-out footprint files were never opened during model exploration. Sequence-only paralog clustering grouped all 5,577 valid nuclear ORFs purely from coding and protein sequences without accessing footprint files (Fig. 1a–b). Relative to the 4,221 training ORFs, 92 final test ORFs sharing a paralog family or multi-mapping cluster were removed in the paralog-purged set (1,264 ORFs), and 30 additional ORFs with amino-acid 7-mer min-containment at least 0.20 against any training ORF (122 removed in total) were excluded in the 7-mer homology-purged set (1,234 ORFs; 157 removed at a 0.10 threshold).

---

## 4. Discussion

RiboTriad demonstrates that an interpretable additive conditional-binomial decomposition isolates genuine, gene-family-transferable Order-3 tripeptide effects in yeast eIF5A depletion (GSE89704). Across the locked final test set, extending Order-3 modeling from the E–P–A site alone to overlapping double-triads (−2, −1, 0) and (−3, −2, −1) with ridge regularization at minimum count 1 yields reproducible out-of-sample likelihood gains (+288.59 nats pooled), beats every structured comparator and a fixed gradient-boosted tree model, and falls below zero across every negative control (−701.16 to −362.97 nats). Concordance between motif Z-scores estimated independently on 4,221 training ORFs and 1,264 unseen test ORFs (r = 0.4504–0.6518, ρ = 0.3848–0.6033) confirms that specific tripeptide parameters replicate across unrelated protein families, consistent with biochemical evidence that eIF5A relieves stalling across broad non-polyproline motifs at the E-, P-, and A-sites (Schuller et al., 2017; Pelechano & Alepuz, 2017); the transferable gain from the neighboring (−3, −2, −1) triad extends this effect into the exit tunnel.

Four scope boundaries and limitations remain explicit. First, RiboTriad is an interpretable additive decomposition rather than a universal predictive upper bound: in pooled evaluation, an ungated 3-seed neural ensemble outperforms RiboTriad by 500.97 nats, whereas across biological batches in the final test set the two are indistinguishable (+118.56 and +52.61 nats). Why the neural advantage appears in pooled evaluation and not across batches was not analyzed: pooled and cross-batch designs differ in both batch crossing and training read depth, and cross-batch neural verdicts differed between the validation holdout and final test set. The division of roles is clear: the additive model is order-resolved and beats every structured baseline and GBDT, while a small neural ensemble predicts pooled footprints better. Second, Order-2 amino-acid-pair gains (+8,549.19 nats pooled) must be interpreted cautiously because non-treatment controls retain 6.5% (depleted replicates) and 16.7% (swapped batch) transferable Order-2 structure and cross-batch Spearman concordance (0.3613–0.3673) falls below the swapped-batch null (0.3708). Third, confirmatory evidence here is restricted to yeast GSE89704; extending RiboTriad to bacterial translation factors, antibiotic stalling, or disome profiling requires separate pre-registered validation. Fourth, fixed development-tuned ridge penalties were applied at 1.9-fold larger training size, and the 128 biophysical harmonics contribute a modest secondary increment (+18.08 to +28.24 nats) subordinate to direct double-triad indicators.

Beyond the biological findings in yeast eIF5A, RiboTriad illustrates a practical template for auditable, AI-assisted statistical method development: separating exploratory refinement inside an isolated development set from pre-registered, paralog-purged, one-shot vault confirmation monitored by an adversarial read-only audit trail. All frozen confirmatory scripts, split manifests, raw outputs, deterministic figure generators, and integrity verifiers are openly archived so every number and figure reproduces deterministically.

---

## Code and Data Availability

All source code, frozen confirmatory scripts (`scripts/ribo_v06_vault_final_runner.py`), split manifests (`splits/`), frozen result JSONs (`results/v06_vault_final_confirmatory.json`, `results/v06_val_dev_confirmatory.json`, `results/v05_ribo_synth_cal_pass2.json`, `results/v06_ribo_o3_fresh_seed_check.json`, `results/v06_ribo_yeast_pass3.json`, `results/v05_ribo_yeast_pass2.json`, `results/v02_ribo_yeast_dev.json`, and `results/v01_ribo_gateB_yeast_dev.json`, locked at raw confirmatory commit 350e7b1), deterministic figure scripts (`scripts/build_all_figures.py`, `scripts/derive_dev_footprint_panorama.py`, `scripts/plot_fig*.py`, and `scripts/plot_edfig*.py`), and the complete external audit archive (`docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md`) are available in the RiboTriad repository (`scripts/verify_ribotriad_integrity.py`: 142/142 checks passing). Raw Ribo-seq data for GSE89704 are publicly available from NCBI GEO (Schuller et al., 2017). Plain-language terms are mapped to exact repository keys in Supplementary Table S4.

---

## AI-Use and Author Responsibility

Large language models assisted with statistical prototyping, implementation, and manuscript drafting (Google Gemini models), as well as read-only adversarial auditing, figure design, and deterministic plotting script generation (Anthropic Claude models) under the pre-registered governance workflow in Section 3.1 and Extended Data Note 1. The human principal investigator defined all scientific questions, adjudicated scope boundaries, waivers, and vault unseals, reviewed all code and audit logs, and takes full responsibility for the accuracy and integrity of the manuscript.

---

## References

1. Artieri CG, Fraser HB (2014). Accounting for biases in riboprofiling data indicates a major role for proline in stalling translation. *Genome Research* 24(12):2011–2021. DOI: 10.1101/gr.175893.114
2. Cameron AC, Gelbach JB, Miller DL (2008). Bootstrap-Based Improvements for Inference with Clustered Errors. *Review of Economics and Statistics* 90(3):414–427. DOI: 10.1162/rest.90.3.414
3. Dao Duc K, Song YS (2018). The impact of ribosomal interference, codon usage, and exit tunnel interactions on translation elongation rate variation. *PLOS Genetics* 14(1):e1007166. DOI: 10.1371/journal.pgen.1007166
4. Dever TE, Dinman JD, Green R (2018). Translation Elongation and Recoding in Eukaryotes. *Cold Spring Harbor Perspectives in Biology* 10(8):a032649. DOI: 10.1101/cshperspect.a032649
5. Dwork C, Feldman V, Hardt M, Pitassi T, Reingold O, Roth A (2015). The reusable holdout: Preserving validity in adaptive data analysis. *Science* 349(6248):636–638. DOI: 10.1126/science.aaa9375
6. Gamble CE, Brulé CE, Dean KM, Fields S, Grayhack EJ (2016). Adjacent Codons Act in Concert to Modulate Translation Efficiency in Yeast. *Cell* 166(3):679–690. DOI: 10.1016/j.cell.2016.05.070
7. Gutierrez E, Shin BS, Woolstenhulme CJ, Kim JR, Saini P, Buskirk AR, Dever TE (2013). eIF5A promotes translation of polyproline motifs. *Molecular Cell* 51(1):35–45. DOI: 10.1016/j.molcel.2013.04.021
8. Hussmann JA, Patchett S, Johnson A, Sawyer S, Press WH (2015). Understanding Biases in Ribosome Profiling Experiments Reveals Signatures of Translation Dynamics in Yeast. *PLOS Genetics* 11(12):e1005732. DOI: 10.1371/journal.pgen.1005732
9. Ingolia NT, Ghaemmaghami S, Newman JRS, Weissman JS (2009). Genome-wide analysis in vivo of translation with nucleotide resolution using ribosome profiling. *Science* 324(5924):218–223. DOI: 10.1126/science.1168978
10. Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4(9):100804. DOI: 10.1016/j.patter.2023.100804
11. Ledoit O, Wolf M (2004). A Well-Conditioned Estimator for Large-Dimensional Covariance Matrices. *Journal of Multivariate Analysis* 88(2):365–411. DOI: 10.1016/S0047-259X(03)00096-4
12. MacKinnon JG, White H (1985). Some Heteroskedasticity-Consistent Covariance Matrix Estimators with Improved Finite Sample Properties. *Journal of Econometrics* 29(3):305–325. DOI: 10.1016/0304-4076(85)90158-7
13. Nosek BA, Ebersole CR, DeHaven AC, Mellor DT (2018). The preregistration revolution. *Proceedings of the National Academy of Sciences (PNAS)* 115(11):2600–2606. DOI: 10.1073/pnas.1708274114
14. O'Connor PBF, Andreev DE, Baranov PV (2016). Comparative survey of the relative impact of mRNA features on local ribosome profiling read density. *Nature Communications* 7:12915. DOI: 10.1038/ncomms12915
15. Pelechano V, Alepuz P (2017). eIF5A facilitates translation termination globally and promotes the elongation of many non polyproline-specific tripeptide sequences. *Nucleic Acids Research* 45(12):7326–7338. DOI: 10.1093/nar/gkx479
16. Schuller AP, Green R (2018). Roadblocks and resolutions in eukaryotic translation. *Nature Reviews Molecular Cell Biology* 19(8):526–541. DOI: 10.1038/s41580-018-0011-4
17. Schuller AP, Wu CC-C, Dever TE, Buskirk AR, Green R (2017). eIF5A Functions Globally in Translation Elongation and Termination. *Molecular Cell* 66(2):194–205.e5. DOI: 10.1016/j.molcel.2017.03.003
18. Tunney R, McGlincy NJ, Graham ME, Naddaf N, Pachter L, Lareau LF (2018). Accurate design of translational output by a neural network model of ribosome distribution. *Nature Structural & Molecular Biology* 25(7):577–582. DOI: 10.1038/s41594-018-0080-2
19. Walsh I, Fishman D, Garcia-Gasulla D, et al. (2021). DOME: recommendations for supervised machine learning validation in biology. *Nature Methods* 18(10):1122–1127. DOI: 10.1038/s41592-021-01205-4
20. Weinberg DE, Shah P, Eichhorn SW, Hussmann JA, Plotkin JB, Bartel DP (2016). Improved Ribosome-Footprint and mRNA Measurements Provide Insights into Dynamics and Regulation of Yeast Translation. *Cell Reports* 14(7):1787–1799. DOI: 10.1016/j.celrep.2016.01.043
21. Wu MC, Lee S, Cai T, Li Y, Boehnke M, Lin X (2011). Rare-Variant Association Testing for Sequencing Data with the Sequence Kernel Association Test. *American Journal of Human Genetics* 89(1):82–93. DOI: 10.1016/j.ajhg.2011.05.029

---

## Figure Captions & Supplementary Pointers

- **Figure 1** (`figures/fig6_data_panorama.png` / `.pdf`): Genome-wide yeast ORF topography, three-way paralog-purged split architecture, and development-set exploratory footprint periodicity, Zipf read-depth skew, and quasi-binomial weight cap.
- **Figure 2** (`figures/fig1_hierarchy_generalization.png` / `.pdf`): Hierarchical model decomposition (single-codon to all-pairs to double-triad) and held-out generalization on the paralog-purged and 7-mer homology-purged final test set.
- **Figure 3** (`figures/fig2_negative_controls.png` / `.pdf`): Negative controls (wild-type replicates, depleted replicates, and swapped batch) separating treatment-specific Order-3 signal from transferable Order-2 drift.
- **Figure 4** (`figures/fig3_cell_concordance.png` / `.pdf`): Gene-disjoint cell-parameter concordance (training genes vs unseen final test genes) against four empirical nulls by Pearson r and Spearman ρ.
- **Figure 5** (`figures/fig7_motif_biology.png` / `.pdf`): Positional amino-acid pair geometry across the 7-codon ribosome window and cross-batch replicated pair, E–P–A, and exit-tunnel tripeptide motifs (development-set exploratory).
- **Extended Data Fig. 1** (`figures/edfig1_governance.png` / `.pdf`): Research, adversarial audit, dead-end arm, and sealed-vault chronology behind RiboTriad (procedural context for Methods 3.1, not an empirical result).
- **Extended Data Fig. 2** (`figures/edfig2_mechanism.png` / `.pdf`): Inside the additive decomposition in 5-fold development cross-validation: coarse-chemistry vs amino-acid vs codon signal partition, harmonic vs orthogonal residual ladder, dense vs sparse sample efficiency, and ridge shrinkage penalties (development-set exploratory).
- **Extended Data Fig. 3** (`figures/fig4_replication_purge_stability.png` / `.pdf`): Cross-tier replication (validation holdout vs final test set) and homology-purge stability (unpurged, paralog-purged, and 7-mer purged subsets).
- **Extended Data Fig. 4** (`figures/fig5_synthetic_calibration.png` / `.pdf`): Synthetic Type I error calibration comparing naive site-level SKAT against quasi-binomial HC2 gene-clustered wild-bootstrap inference from the earlier development framework.
- Supplementary Material Index: Full 30/30 primary scorecard, 6 ungated neural comparisons, and 3/3 secondary harmonic checks (`results/v06_vault_final_confirmatory.json`), cryptographic manifest (`docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_3.md`), and verbatim three-stage audit archive (`docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md`).

---

## Extended Data Note 1: Procedural Model Discovery, Adversarial Auditing, and Anti-Leakage Governance

Because automated statistical iteration is central to modern genomics, this note records how the RiboTriad estimator was derived procedurally rather than presenting it retroactively as a single pre-conceived equation (visualized chronologically in Extended Data Fig. 1). Research began with the human principal investigator's geometric decomposition ideas, initial prototypes, and biological framing, then proceeded through iterative refinement strictly inside the isolated development split by an AI implementer. Every development freeze and held-out unseal underwent read-only adversarial statistical and code audits by an independent model family across six audit passes spanning three audit stages (three development passes before validation unsealing, one post-validation pass, one pre-final-test pass, and one post-final-test pass), issuing 35 numbered audit steers in total (15 blocking, 20 wording, and 3 partially waived by the principal investigator covering the excluded bacterial cohorts and an unrun fragment-length check).

To address potential reviewer concerns over adaptive overfitting, Goodharting, or sandbagging in AI-assisted method development, we preserve all rejected hypotheses alongside six auditable structural controls. First, the adversarial audit loop repeatedly rejected, narrowed, or demoted initial hypotheses: (1) plug-in interaction-dissociation claims were withdrawn after the first audit exposed inferential non-identifiability; (2) synthetic calibration uncovered finite-sample hat-matrix residual shrinkage (resolved via HC2 scaling) and missing nuisance bootstrap re-projection; (3) grouped cross-validation on the development set showed sparse empirical-Bayes pair screening trailed dense all-pairs ridge by 3,037.93 nats, forcing replacement; (4) adding 128 biophysical harmonics onto the double-triad block failed our pre-specified selection rule requiring at least 4 of 5 positive cross-validation folds in all three designs (3/5 from batch 1 to batch 2), demoting it to a secondary ablation; and (5) the 3-seed neural ensemble was retained transparently with its −500.97 nat pooled deficit rather than omitted.

Second, six structural safeguards enforced anti-leakage hygiene (Dwork et al., 2015; Nosek et al., 2018; Walsh et al., 2021; Kapoor & Narayanan, 2023):
1. Logical hash-lock and sequence-only homology purging: validation and final test ORFs were blocked by assertion before extracting sequences or footprint counts during exploration, and paralog/7-mer purging used coding sequences alone.
2. Cryptographic pre-registration and zero-diff regression: thresholds, metrics, and frozen hyperparameters were SHA256-locked and verified by a 140/140 zero-diff validation-holdout regression check prior to unsealing the final test set.
3. One-shot execution and pre-analysis commits: unedited outputs and logs from both held-out tiers (1,511.7 s final-test runtime) were committed and pushed before any scoring or plotting script ran and independently reproduced by the auditor; nothing run after that baseline commit is claimed as confirmatory.
4. Falsifiable negative controls: all 3/3 non-treatment controls yield negative Order-3 likelihood increments (−701.16 to −362.97 nats).
5. Anti-sandbagging comparators: baselines include interior-tuned 20+-grid neural perceptrons and multi-round gradient-boosted trees with every deficit reported in full.
6. Complete verbatim audit archive and integrity verification: all six external audit reports are archived alongside an automated SHA256 verifier (142/142 checks passing).

Three post-development analytic choices are also disclosed here. First, Pearson r was chosen as the gene-disjoint concordance gating metric after the validation holdout revealed tighter cross-batch Order-2 margins under Spearman ρ (0.014–0.030 vs 0.12–0.14); this choice cannot aid Order-3, which clears all nulls by 0.20–0.38 on either metric, and affects only Order-2 cross-batch concordance, which we qualify accordingly. Second, the pooled neural-parity gate was demoted on development-set evidence 16 minutes before the validation unseal; while the external auditor found no trace of an earlier run, file timestamps alone cannot exclude prior inspection, so the original failure (−253.92 and −500.97 nats vs −43.30) is reported beside all primary counts. Third, synthetic calibration refinements reused initial diagnostic seeds and tuned the lower dispersion-scaling floor (0.5 to 0.1), offset by the 100-replicate disjoint fresh-seed suite.

---

## Supplementary Tables

### Supplementary Table S1. Complete 3-subset × 3-design held-out quasi-log-likelihood scorecard (final test set)

Values are ΔLL in nats with 95% paralog-family cluster-bootstrap confidence intervals (2,000 resamples) from `results/v06_vault_final_confirmatory.json`. †Pre-registered on point estimate greater than zero; CI is wholly positive.

| Comparison | Subset | Pooled (nats) | Batch 1 → 2 (nats) | Batch 2 → 1 (nats) | Status |
|---|---|---|---|---|---|
| RiboTriad vs single-codon | Unpurged | +10,552.01 [+9,504.36, +11,676.63] | +6,017.05 [+5,270.50, +6,828.25] | +4,909.32 [+4,385.82, +5,472.61] | Sensitivity |
| RiboTriad vs single-codon | Paralog-purged | +9,978.67 [+9,012.35, +11,092.51] | +5,655.78 [+4,961.81, +6,459.14] | +4,664.51 [+4,191.76, +5,213.37] | Gated (PASS) |
| RiboTriad vs single-codon | 7-mer purged | +9,477.23 [+8,489.10, +10,584.85] | +5,361.18 [+4,673.87, +6,146.58] | +4,415.80 [+3,916.34, +4,954.49] | Gated (PASS) |
| All-pairs vs single-codon | Unpurged | +9,044.25 [+8,108.30, +10,052.42] | +5,048.50 [+4,384.07, +5,772.70] | +4,216.61 [+3,759.19, +4,697.11] | Baseline |
| All-pairs vs single-codon | Paralog-purged | +8,549.19 [+7,704.54, +9,574.30] | +4,747.86 [+4,151.89, +5,447.79] | +3,987.85 [+3,557.57, +4,500.66] | Baseline |
| All-pairs vs single-codon | 7-mer purged | +8,128.41 [+7,245.45, +9,120.49] | +4,495.69 [+3,900.13, +5,176.50] | +3,779.51 [+3,326.37, +4,271.84] | Baseline |
| RiboTriad vs all-pairs | Unpurged | +1,507.76 [+1,341.03, +1,688.08] | +968.55 [+818.40, +1,129.69] | +692.70 [+580.81, +804.60] | Sensitivity |
| RiboTriad vs all-pairs | Paralog-purged | +1,429.47 [+1,266.26, +1,607.11] | +907.92 [+762.63, +1,059.71] | +676.66 [+575.13, +790.59] | Gated (PASS) |
| RiboTriad vs all-pairs | 7-mer purged | +1,348.82 [+1,186.61, +1,508.55] | +865.49 [+734.30, +1,013.98] | +636.29 [+535.98, +743.94] | Gated (PASS) |
| RiboTriad vs all-pairs + dicodons | Unpurged | +1,467.72 [+1,299.20, +1,648.48] | +966.50 [+817.36, +1,127.67] | +718.31 [+600.90, +838.84] | Sensitivity |
| RiboTriad vs all-pairs + dicodons | Paralog-purged | +1,395.90 [+1,232.16, +1,571.54] | +909.72 [+765.08, +1,059.82] | +699.44 [+589.02, +820.37] | Gated (PASS) |
| RiboTriad vs all-pairs + dicodons | 7-mer purged | +1,317.62 [+1,156.81, +1,475.06] | +874.55 [+739.02, +1,025.00] | +655.89 [+546.90, +772.28] | Gated (PASS) |
| RiboTriad vs prior hybrid | Unpurged | +748.83 [+628.06, +876.78] | +522.67 [+402.63, +650.29] | +421.62 [+314.22, +532.21] | Sensitivity |
| RiboTriad vs prior hybrid | Paralog-purged | +713.59 [+592.11, +836.94] | +499.09 [+386.77, +617.89] | +414.45 [+309.31, +516.34] | Gated (PASS) |
| RiboTriad vs prior hybrid | 7-mer purged | +679.51 [+563.03, +801.72] | +491.45 [+377.47, +612.50] | +394.51 [+298.76, +499.91] | Gated (PASS) |
| RiboTriad vs single-triad (E–P–A) | Unpurged | +305.68 [+227.12, +386.45] | +175.75 [+99.77, +253.40] | +193.94 [+127.11, +262.64] | Sensitivity |
| RiboTriad vs single-triad (E–P–A) | Paralog-purged | +288.59 [+206.19, +368.11] | +162.94† [+88.01, +240.48] | +191.73 [+129.49, +255.73] | Gated (PASS) |
| RiboTriad vs single-triad (E–P–A) | 7-mer purged | +281.77 [+200.55, +361.51] | +173.74† [+97.48, +247.39] | +184.82 [+121.80, +251.43] | Gated (PASS) |
| RiboTriad vs GBDT | Unpurged | +1,356.52 [+1,146.30, +1,587.43] | +1,154.06 [+909.18, +1,424.90] | +1,259.44 [+1,076.77, +1,451.03] | Sensitivity |
| RiboTriad vs GBDT | Paralog-purged | +1,322.01 [+1,117.07, +1,525.12] | +1,090.86 [+849.06, +1,341.48] | +1,213.67 [+1,043.99, +1,401.60] | Gated (PASS) |
| RiboTriad vs GBDT | 7-mer purged | +1,279.85 [+1,077.25, +1,484.23] | +1,061.17 [+832.60, +1,319.01] | +1,160.03 [+990.23, +1,341.69] | Gated (PASS) |
| 128-harmonic ablation vs RiboTriad | Unpurged | +25.95 [+14.71, +37.52] | +20.47 [+8.63, +32.42] | +28.28 [+14.75, +42.23] | Secondary |
| 128-harmonic ablation vs RiboTriad | Paralog-purged | +24.21 [+12.74, +35.05] | +18.08 [+6.43, +29.61] | +28.24 [+15.67, +40.74] | Secondary (PASS) |
| 128-harmonic ablation vs RiboTriad | 7-mer purged | +21.53 [+10.81, +32.48] | +17.37 [+6.21, +28.70] | +25.10 [+11.84, +38.14] | Secondary |
| RiboTriad vs MLP (1-seed) | Unpurged | +217.11 [+29.91, +400.45] | +334.48 [+118.37, +560.46] | +213.73 [+48.48, +382.80] | Ungated |
| RiboTriad vs MLP (1-seed) | Paralog-purged | +210.31 [+20.76, +385.32] | +337.05 [+129.06, +556.33] | +184.56 [+16.36, +351.02] | Ungated |
| RiboTriad vs MLP (1-seed) | 7-mer purged | +191.27 [+8.17, +367.07] | +317.78 [+115.98, +520.96] | +171.40 [+13.13, +335.64] | Ungated |
| RiboTriad vs MLP (3-seed ensemble) | Unpurged | −524.57 [−720.89, −334.80] | +100.13 [−94.34, +289.35] | +69.67 [−84.16, +217.38] | Ungated |
| RiboTriad vs MLP (3-seed ensemble) | Paralog-purged | −500.97 [−703.41, −312.76] | +118.56 [−60.68, +300.62] | +52.61 [−115.67, +217.11] | Ungated |
| RiboTriad vs MLP (3-seed ensemble) | 7-mer purged | −473.89 [−663.70, −286.28] | +117.23 [−61.03, +292.99] | +50.36 [−97.48, +199.33] | Ungated |

### Supplementary Table S2. Complete negative-control and gene-disjoint concordance matrix across all three subsets and four empirical nulls

Part A lists held-out ΔLL (nats, 95% CIs) across all three subsets (`results/v06_vault_final_confirmatory.json`). Part B lists shared cell counts (n), Pearson r, Spearman ρ, and top-20 replication counts (same sign and |Z| ≥ 2) across all real evaluations and all four in-run empirical nulls.

| Part A: Negative control | Subset | Order-3 (RiboTriad − all-pairs) | Order-2 (all-pairs − single-codon) | Total post-codon (RiboTriad − single-codon) |
|---|---|---|---|---|
| Wild-type replicate (WT1 vs WT2) | Unpurged | −703.97 [−854.64, −573.78] | +57.51 [−85.47, +206.16] | −646.46 [−854.63, −452.58] |
| Wild-type replicate (WT1 vs WT2) | Paralog-purged | −701.16 [−837.80, −564.34] | +36.96 [−98.58, +169.07] | −664.20 [−868.15, −476.62] |
| Wild-type replicate (WT1 vs WT2) | 7-mer purged | −654.76 [−784.06, −530.07] | +41.72 [−83.29, +173.41] | −613.04 [−793.62, −439.39] |
| Depleted replicate (eIF5Ad1 vs eIF5Ad2) | Unpurged | −349.53 [−449.89, −256.66] | +632.52 [+457.66, +814.78] | +283.00 [+73.64, +493.13] |
| Depleted replicate (eIF5Ad1 vs eIF5Ad2) | Paralog-purged | −362.97 [−455.23, −272.52] | +557.09 [+390.17, +724.47] | +194.12 [+14.24, +376.54] |
| Depleted replicate (eIF5Ad1 vs eIF5Ad2) | 7-mer purged | −347.67 [−434.81, −266.32] | +529.92 [+375.78, +686.99] | +182.25 [+12.50, +351.12] |
| Swapped batch (eIF5Ad1+WT2 vs WT1+eIF5Ad2) | Unpurged | −499.07 [−641.98, −358.30] | +1,507.81 [+1,288.89, +1,725.02] | +1,008.74 [+764.38, +1,251.61] |
| Swapped batch (eIF5Ad1+WT2 vs WT1+eIF5Ad2) | Paralog-purged | −494.01 [−632.19, −360.84] | +1,425.14 [+1,212.70, +1,649.04] | +931.13 [+701.87, +1,163.44] |
| Swapped batch (eIF5Ad1+WT2 vs WT1+eIF5Ad2) | 7-mer purged | −486.79 [−625.85, −361.08] | +1,358.24 [+1,147.68, +1,565.88] | +871.45 [+650.53, +1,080.84] |

| Part B: Tier & subset | Split / null contrast | Shared cells (n) | Pearson r | Spearman ρ | Top-20 (\|Z\| ≥ 2, same sign) |
|---|---|---|---|---|---|
| Single-triad (E–P–A), unpurged | Pooled / B1→B2 / B2→B1 | 1,969 / 1,432 / 1,940 | 0.6543 / 0.5557 / 0.5491 | 0.6055 / 0.5076 / 0.4903 | 17/20, 15/20, 16/20 |
| Single-triad (E–P–A), unpurged | WT / eIF5Ad / Swapped / Batch | 1,377 / 1,552 / 1,969 / 1,969 | 0.0907 / 0.1590 / 0.2678 / 0.1556 | 0.0710 / 0.1559 / 0.2282 / 0.1467 | 0/20, 3/20, 4/20, 1/20 |
| Single-triad (E–P–A), paralog-purged | Pooled / B1→B2 / B2→B1 | 1,865 / 1,330 / 1,842 | 0.6518 / 0.5559 / 0.5450 | 0.6033 / 0.5066 / 0.4865 | 17/20, 14/20, 15/20 |
| Single-triad (E–P–A), paralog-purged | WT / eIF5Ad / Swapped / Batch | 1,252 / 1,461 / 1,865 / 1,865 | 0.0751 / 0.1448 / 0.2674 / 0.1388 | 0.0592 / 0.1422 / 0.2277 / 0.1296 | 0/20, 2/20, 5/20, 1/20 |
| Single-triad (E–P–A), 7-mer purged | Pooled / B1→B2 / B2→B1 | 1,740 / 1,218 / 1,716 | 0.6434 / 0.5407 / 0.5444 | 0.5948 / 0.4924 / 0.4867 | 17/20, 13/20, 15/20 |
| Single-triad (E–P–A), 7-mer purged | WT / eIF5Ad / Swapped / Batch | 1,131 / 1,352 / 1,740 / 1,740 | 0.0856 / 0.1463 / 0.2584 / 0.1401 | 0.0699 / 0.1455 / 0.2187 / 0.1305 | 0/20, 1/20, 4/20, 1/20 |
| Double-triad, unpurged | Pooled / B1→B2 / B2→B1 | 3,988 / 2,952 / 3,932 | 0.5583 / 0.4660 / 0.4536 | 0.4893 / 0.4044 / 0.3882 | 18/20, 17/20, 16/20 |
| Double-triad, unpurged | WT / eIF5Ad / Swapped / Batch | 2,811 / 3,134 / 3,988 / 3,988 | 0.0949 / 0.1214 / 0.2112 / 0.1124 | 0.0800 / 0.1214 / 0.1845 / 0.1066 | 1/20, 2/20, 5/20, 1/20 |
| Double-triad, paralog-purged | Pooled / B1→B2 / B2→B1 | 3,770 / 2,717 / 3,726 | 0.5556 / 0.4695 / 0.4504 | 0.4856 / 0.4065 / 0.3848 | 17/20, 16/20, 14/20 |
| Double-triad, paralog-purged | WT / eIF5Ad / Swapped / Batch | 2,569 / 2,922 / 3,770 / 3,770 | 0.0818 / 0.1069 / 0.2125 / 0.1000 | 0.0679 / 0.1084 / 0.1832 / 0.0940 | 1/20, 2/20, 4/20, 1/20 |
| Double-triad, 7-mer purged | Pooled / B1→B2 / B2→B1 | 3,522 / 2,482 / 3,473 | 0.5509 / 0.4655 / 0.4465 | 0.4807 / 0.4036 / 0.3819 | 18/20, 15/20, 14/20 |
| Double-triad, 7-mer purged | WT / eIF5Ad / Swapped / Batch | 2,304 / 2,708 / 3,522 / 3,522 | 0.0808 / 0.1049 / 0.2009 / 0.0996 | 0.0688 / 0.1101 / 0.1744 / 0.0932 | 0/20, 1/20, 4/20, 1/20 |
| All-pairs, unpurged | Pooled / B1→B2 / B2→B1 | 8,183 / 8,057 / 8,176 | 0.7258 / 0.5801 / 0.6036 | 0.4921 / 0.3669* / 0.3723* | 20/20, 20/20, 20/20 |
| All-pairs, unpurged | WT / eIF5Ad / Swapped / Batch | 8,070 / 8,022 / 8,183 / 8,183 | 0.2902 / 0.3633 / 0.4829 / 0.3987 | 0.2227 / 0.2748 / 0.3812 / 0.3071 | 16/20, 17/20, 20/20, 16/20 |
| All-pairs, paralog-purged | Pooled / B1→B2 / B2→B1 | 8,162 / 8,022 / 8,158 | 0.7170 / 0.5719 / 0.5961 | 0.4843 / 0.3613* / 0.3673* | 20/20, 20/20, 20/20 |
| All-pairs, paralog-purged | WT / eIF5Ad / Swapped / Batch | 8,034 / 7,986 / 8,162 / 8,162 | 0.2820 / 0.3531 / 0.4735 / 0.3884 | 0.2191 / 0.2658 / 0.3708 / 0.2960 | 15/20, 17/20, 20/20, 16/20 |
| All-pairs, 7-mer purged | Pooled / B1→B2 / B2→B1 | 8,147 / 7,983 / 8,139 | 0.7109 / 0.5657 / 0.5902 | 0.4793 / 0.3583* / 0.3631* | 20/20, 20/20, 20/20 |
| All-pairs, 7-mer purged | WT / eIF5Ad / Swapped / Batch | 7,991 / 7,958 / 8,147 / 8,147 | 0.2760 / 0.3472 / 0.4666 / 0.3818 | 0.2154 / 0.2604 / 0.3657 / 0.2905 | 14/20, 17/20, 20/20, 16/20 |

*Below the swapped-batch maximum empirical null on cross-batch Spearman ρ.

### Supplementary Table S3. Cross-tier replication, synthetic Type-I calibration suite, and exploratory development-set E–P–A motif examples

Part A compares Order-3 gains (RiboTriad − all-pairs) and 3-seed neural benchmarks between the validation holdout (`results/v06_val_dev_confirmatory.json`) and final test set (`results/v06_vault_final_confirmatory.json`). Part B summarizes synthetic Type I error rates (`results/v05_ribo_synth_cal_pass2.json` and `results/v06_ribo_o3_fresh_seed_check.json`). Part C lists all 8/8 batch-replicated top orthogonal E–P–A tripeptide motifs from the exploratory development scan (`results/v02_ribo_yeast_dev.json`).

| Part A: Contrast & subset | Design | Validation holdout (nats, nats/gene) | Final test set (nats, nats/gene) |
|---|---|---|---|
| RiboTriad vs all-pairs (unpurged) | Pooled | +1,468.64 [+1,304.70, +1,655.19] (1.48/g) | +1,507.76 [+1,341.03, +1,688.08] (1.55/g) |
| RiboTriad vs all-pairs (unpurged) | Batch 1 → 2 | +986.93 [+835.15, +1,147.03] (1.00/g) | +968.55 [+818.40, +1,129.69] (1.00/g) |
| RiboTriad vs all-pairs (unpurged) | Batch 2 → 1 | +608.53 [+513.67, +708.12] (0.61/g) | +692.70 [+580.81, +804.60] (0.71/g) |
| RiboTriad vs all-pairs (paralog-purged) | Pooled | +1,390.07 [+1,222.87, +1,564.07] (1.46/g) | +1,429.47 [+1,266.26, +1,607.11] (1.53/g) |
| RiboTriad vs all-pairs (paralog-purged) | Batch 1 → 2 | +924.35 [+786.11, +1,074.20] (0.97/g) | +907.92 [+762.63, +1,059.71] (0.97/g) |
| RiboTriad vs all-pairs (paralog-purged) | Batch 2 → 1 | +584.79 [+494.55, +679.45] (0.61/g) | +676.66 [+575.13, +790.59] (0.72/g) |
| RiboTriad vs all-pairs (7-mer purged) | Pooled | +1,320.40 [+1,164.60, +1,486.78] (1.40/g) | +1,348.82 [+1,186.61, +1,508.55] (1.48/g) |
| RiboTriad vs all-pairs (7-mer purged) | Batch 1 → 2 | +875.77 [+742.74, +1,022.85] (0.93/g) | +865.49 [+734.30, +1,013.98] (0.95/g) |
| RiboTriad vs all-pairs (7-mer purged) | Batch 2 → 1 | +558.01 [+469.71, +650.25] (0.59/g) | +636.29 [+535.98, +743.94] (0.70/g) |
| RiboTriad vs MLP 3-seed (paralog-purged) | Pooled | −253.92 [−462.45, −52.39] | −500.97 [−703.41, −312.76] |
| RiboTriad vs MLP 3-seed (paralog-purged) | Batch 1 → 2 | −240.66 [−425.67, −56.09] | +118.56 [−60.68, +300.62] |
| RiboTriad vs MLP 3-seed (paralog-purged) | Batch 2 → 1 | +872.80 [+689.06, +1,061.90] | +52.61 [−115.67, +217.11] |

| Part B: Synthetic calibration scenario | Test | Rejections / n | False-positive rate [95% Clopper–Pearson CI] |
|---|---|---|---|
| Same 30 null datasets (diagnostic) | Naive site-level SKAT | 30/30 | 1.0000 [0.8843, 1.0000] |
| Same 30 null datasets (calibrated) | QB + HC2 + cluster 16-df harmonic | 2/30 | 0.0667 [0.0082, 0.2207] |
| Same 30 null datasets (calibrated) | QB + HC2 + cluster 1-df SKAT | 0/30 | 0.0000 [0.0000, 0.1157] |
| Order-2 pure null (diagnostic seeds) | 16-df harmonic / 1-df SKAT / Omnibus | 9/200, 5/200, 6/200 | 0.045 [0.021, 0.084] / 0.025 [0.008, 0.057] / 0.030 [0.011, 0.064] |
| Dense O2→O3 leakage, uncapped (diagnostic seeds) | 64-df harmonic / 1-df SKAT / Omnibus | 1/100, 3/100, 1/100 | 0.010 [0.000, 0.055] / 0.030 [0.006, 0.085] / 0.010 [0.000, 0.055] |
| Dense O2→O3 leakage, capped comparison | 64-df harmonic / 1-df SKAT | 1/30, 2/30 | 0.0333 [0.0008, 0.1722] / 0.0667 [0.0082, 0.2207] |
| Fresh-seed O3 leakage (seeds 950000–950099) | 64-df harmonic / 1-df SKAT / Omnibus | 0/100, 6/100, 3/100 | 0.000 [0.000, 0.036] / 0.060 [0.022, 0.126] / 0.030 [0.006, 0.085] |

| Part C: Exploratory E–P–A motif (development set) | Total dev sites | Batch 1 Z (sites) | Batch 2 Z (sites) | Direction in eIF5A depletion (post-O2 residual) |
|---|---|---|---|---|
| G-D-L | 110 | +6.53 (108) | +5.85 (87) | Positive enrichment |
| G-S-T | 145 | +5.46 (145) | +6.08 (125) | Positive enrichment |
| D-G-L | 76 | +5.23 (76) | +4.36 (58) | Positive enrichment |
| D-S-K | 56 | +4.89 (55) | +4.55 (49) | Positive enrichment |
| G-G-S | 122 | +3.98 (121) | +4.56 (102) | Positive enrichment |
| S-Q-G | 68 | +4.76 (67) | +2.80 (54) | Positive enrichment |
| V-P-S | 47 | −2.76 (47) | −2.94 (36) | Negative residual (below pair+harmonic prediction) |
| V-P-T | 49 | −3.44 (49) | −2.21 (37) | Negative residual (below pair+harmonic prediction) |

### Supplementary Table S4. Cohort counts, library RPM quanta, frozen hyperparameters, and artifact terminology key

Source artifacts: `results/v01_ribo_gateB_yeast_dev.json`, `results/v06_val_dev_confirmatory.json`, and `results/v06_vault_final_confirmatory.json`.

| Category | Item | Exact value / specification |
|---|---|---|
| Cohort ORFs | Nuclear sacCer3 / valid single-exon total | 6,008 nuclear / 5,577 valid (2,806 dev, 1,415 validation, 1,356 final test) |
| Final test subsets | Unpurged / paralog-purged / 7-mer purged (≥0.20) | 1,356 ORFs (970 genes, 962 families) / 1,264 ORFs (934 genes, 931 families) / 1,234 ORFs (910 genes, 907 families; 122 dropped; 157 at ≥0.10) |
| Validation subsets | Unpurged / paralog-purged / 7-mer purged (≥0.20) | 1,415 ORFs (993 genes) / 1,330 ORFs (954 genes) / 1,310 ORFs (940 genes; 105 dropped; 139 at ≥0.10) |
| Library RPM quanta | WT1HS / WT2HS / eIF5Ad1HS / eIF5Ad2HS | 0.043719 / 0.088525 / 0.034407 / 0.065376 RPM per read |
| Read & offset thresholds | A-site offset / periodicity / eval read floors | +12 nt (89.55% frame-0; +15 nt start onset); ≥20 pooled, ≥8 cross-batch, ≥10 negative controls |
| Ridge & block thresholds | Single-codon / all-pairs / single-triad / double-triad / harmonics | λ = 40.0 (n≥5) / λ = 200.0 (n≥15) / λ = 25.0 (n≥15) / λ = 50.0 (n≥1) / λ = 128,000.0 (128 harmonics) |
| Tree & neural benchmarks | GBDT / MLP (pinned seeds [101, 202, 303]) | GBDT: depth 8, l2 12,800.0, 19 rounds, 80 trees/round, 127 leaves, lr 0.10; MLP: [1024, 512], wd 0.001, 16 epochs, batch 2,048 |
| Terminology key (splits) | Development / validation / final test / purge tiers | development set = DEV; validation holdout = VAL_DEV; final test set = VAULT_FINAL; unpurged = sensitivity_full_unpurged; paralog-purged = primary_multi_mapping_purged; 7-mer purged = sensitivity_aa7mer_homology_purged |
| Terminology key (models) | Model & block identifiers | RiboTriad = v06_Primary (Tri2_min1 block); single-codon = O1; all-pairs = Dense21; all-pairs + dicodons = Dense21_AdjSyn; single-triad (E–P–A) = DenseTriEPA15; prior hybrid = v0.5_Full; 128-harmonic ablation = Harm128Tri2 |
| Terminology key (contrasts) | Designs & negative controls | pooled = P1_pooled; cross-batch = P2_cross_batch; wild-type replicate = WT1_vs_WT2; depleted replicate = d1_vs_d2; swapped batch = Swapped_d1WT2_vs_WT1d2; inter-batch = Batch_B1_vs_B2 |
