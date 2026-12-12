# Manuscript Narrative Outline (`outline.md`) — `RiboTriad` (`v1.0` Phase 2 Cross-Cohort & Cross-Kingdom Release)

> **Stage:** Mode C **M1** Updated for `v1.0` Phase 2 (`P2.1`–`P2.4` Complete) → Ready for **M2** (Opus 5.5 Figures) & **M3** (Neon Manuscript Draft)
> **Working Title:** *`RiboTriad`: Interpretable conditional-binomial decomposition reveals cross-kingdom conservation of eIF5A/hypusine tripeptide stalling across yeast and human*
> **Target Format:** ~4,800–5,800 words, 5 focused main figures + 3 Extended Data figures + concise plain-prose Main & Supplementary Tables; strictly **workflow-ritual-free** across the entire manuscript (no vault/SHA256/hillclimbing/audit narrative in body or Methods; only the closing AI-assisted development acknowledgment in `Code and Data Availability`, while substantive negative results, analytical deviations, and data-processing caveats sit cleanly in plain scientific prose inside `Supplementary Note 1` / closing Methods). Always describe `RiboTriad` as an **interpretable additive decomposition**, never `"mechanistic"`.

---

## Abstract (~200–250 words, `Motivation / Results / Conclusion`, ~4 headline metrics)
- **Motivation:** Translation factor `eIF5A` (hypusinated by `DOHH`) resolves ribosome pausing beyond polyproline motifs, yet recovering true tripeptide effects from ribosome profiling is confounded by gene-coverage skew, site overdispersion, nuclease bias, and paralog homology leakage.
- **Results:** We formulate `RiboTriad`, an **interpretable additive conditional-binomial decomposition** (`O1 + pos + Dense21 + Tri2_min1`) with exact per-gene fixed effects and quasi-binomial capping, trained strictly on sequence-only paralog-purged splits and evaluated on frozen held-out genes across four cohorts (`1,264` yeast ORFs and `4,746` human genes). On pre-registered human HCT116 knockouts (`GSE132007`), `RiboTriad` captures significant post-codon signal across `EIF5A-/-` (`+692.98` nats over single codons, `+54.94` over amino-acid pairs) and `DOHH-/-` (`+651.01`), while in yeast 3-AT Histidine starvation (`GSE115162`), single-codon Histidine signals dominate (`+8,972.54` nats, `AUROC = 1.0`) with Order-3 adding `< 0.4%`. Across shared motifs (`1,187` `EIF5A`, `1,017` `DOHH`), tripeptide stalling correlates significantly between yeast `eIF5Ad` and human knockouts (`rho_S = 0.3405` and `0.3139`, `p = 9.999e-05` after AA-margin residualization; `EIF5A` vs `DOHH` `rho_S = 0.9331`), spanning both polyproline and zero/single-proline motifs, whereas direct zero-shot yeast-to-human log-likelihood transfer fails despite positive within-gene rank correlation. Head-to-head on frozen held-out splits, `RiboTriad` outperforms a Negative-Binomial GLM (`Ribo-DT`), weighted `GBDT`, 3-seed MLP, and from-scratch `Riboformer` on every `eIF5A`/hypusine cohort, whereas `40`-codon `Riboformer` excels during `3-AT` upstream queuing.
- **Conclusion:** `RiboTriad` isolates conserved, hypusine-dependent tripeptide pausing across ~1 billion years of eukaryotic evolution while transparently separating local motif attribution from long-range collision dynamics.

---

## 1. Introduction (~650 words)
1. **Biological Question:** Roles of `eIF5A` and deoxyhypusine hydroxylase (`DOHH`) in peptidyl transfer and nascent-peptide exit-tunnel elongation, spanning polyproline and non-polyproline motifs across fungi and metazoa (Pelechano & Alepuz, 2017; Schuller et al., 2017; Manjunath et al., 2019).
2. **Statistical Bottlenecks:** Expression Zipf skew, Beta-Binomial overdispersion, nuclease/ligation biases, homology/paralog leakage across random splits, confounding by lower-order codon/dipeptide effects, and black-box vs. additive attribution trade-offs (`Ribo-DT`, `Riboformer`).
3. **Summary of Contributions:** `RiboTriad` + multi-cohort cross-assay and cross-kingdom validation (`GSE89704` frozen reference & FASTQ technical checks, `GSE91064` 5PSeq, `GSE115162` 3-AT specificity control, `GSE132007` human `EIF5A`/`DOHH` KOs) + pre-specified `H_novel` conservation + fair leak-free comparator benchmarks.

---

## 2. Results (~2,100 words, mapped cleanly to Main Figs. 1–5 + Tables)

### 2.1 Additive Conditional-Binomial Framework & Paralog-Purged Cross-Cohort Architecture (**Figure 1**)
- Present the additive model (`O1 + pos + Dense21 + Tri2_min1`), gene- and guide-level fixed effects, Beta-Binomial capping, and sequence-only paralog-purged dataset topography (`5,577` yeast ORFs; `19,456` human nuclear genes in `15,892` families -> `9,778` / `4,932` / `4,746` splits, zero paralog overlap).
- Explicitly separate frozen `v0.6` yeast `GSE89704` reference (`30/30` primary claims) and `v1.0` FASTQ technical illustration from the newly tested external `v1.0` confirmatory cohorts (`GSE91064`, `GSE115162`, `GSE132007`).

### 2.2 Perturbation Order Resolution Across Human Knockouts, Yeast 5PSeq, and `3-AT` Specificity Control (**Figure 2**)
- **Human `GSE132007` (`EIF5A-/-` & `DOHH-/-`):** Both knockouts retain `ribotriad` above the pre-specified sparsity fallback (`o2_vs_o1 = +638.04` / `+624.15`, `o3_vs_o2 = +54.94 [25.73, 84.11]` for `EIF5A-/-` and `+26.86 [-4.17, 58.18]` for `DOHH-/-`, `n=2` sgRNA `o2_vs_o1` transfers `+273.99..+597.58`). Report `DOHH_g1 vs DOHH_g2` null vs. `NT` and `EIF5A` `n=2` guide-efficiency variance cleanly.
- **Yeast `3-AT` (`GSE115162` `CHX+TIG` primary; `CHX` secondary):** Order-1 single-codon specificity control passes (`o1_vs_null = +8,972.54`, `(0):CAT 15.62x`, `(0):CAC 8.64x`, `AUROC = 1.0`, `o3/o1 = 0.00355 < 0.05`).
- **Yeast `5PSeq` (`GSE91064`, matched `37C 4 h` shift):** `hyp2-3` replicates `o2_vs_o1 = +69.34`, `o3_vs_o2 = +19.19 [10.88, 27.31]`, and Pelechano 2017 `AUROC = 1.0` (`vs GSE89704 rho = 0.6808`); report `hyp2-1` balanced rep12 Order-3 null (`+1.06 [-0.14, 2.24]`) and WT/mutant negative controls transparently.

### 2.3 Cross-Kingdom Conservation of `eIF5A`/Hypusine Tripeptide Stalling (`H_novel`, **Figure 3**)
- **`H_novel_primary` & `H_novel_dohh`:** Yeast `eIF5Ad` correlates cleanly with human `EIF5A-/-` (`rho_S = 0.3405`, `n=1,187`) and `DOHH-/-` (`rho_S = 0.3139`, `n=1,017`) across all three pre-specified gates (unconstrained perm, AA-bijection perm, AA-margin residualized `0.3646`/`0.3357`, `p = 9.999e-05`, exceeding `NT` `-0.0569`/`-0.0769` and `3-AT` `-0.0278`/`+0.0093`), cross-checks yeast 5PSeq `hyp2-3` (`rho = 0.7131`), and unites human `EIF5A-/-` vs `DOHH-/-` (`rho_S = 0.9331`).
- **Non-polyproline & unshrunken held-out refits:** Conservation extends into zero/single-proline tripeptides (`<=1P`, `n=569`, `rho = 0.1312` `EIF5A` / `0.1674` `DOHH`; `0P`, `n=483`), confirmed by unshrunken held-out refits (`P-G-Q`, `P-G-N`, `P-G-A`, `P-G-P`, `P-P-P`, `P-D-I`; `boot_dropped <= 0.05`).
- **Transparent `H_novel_zeroshot` disclosure:** Positive median gene correlation (`+0.0909` `EIF5A` / `+0.0666` `DOHH` vs `-0.0058` `NT`) alongside negative raw QLL (`-8,437` / `-11,285`) caused by uncalibrated cross-species effect amplitude.

### 2.4 Leak-Free Head-to-Head Comparator Benchmarks (**Figure 4**)
- Uniformly benchmarked on frozen held-out genes (`eval_heldout_qll`, family bootstrap, zero pretrained weights, zero test-site count leakage) against NB2 `Ribo-DT` GLM, `w_qb`-weighted `GBDT`, 3-seed PyTorch MLP, and from-scratch `40`-codon `Riboformer` (`qll` and cross-rep `xrep`).
- `RiboTriad` leads all comparators across yeast `eIF5Ad` (`+12,468.94` pooled, `+5,079.71` `xrep`) and both human knockouts (`+692.98` `EIF5A_KO`, `+651.01` `DOHH_KO`), whereas `40`-codon `Riboformer` leads during `3-AT` (`+971.94` pooled, `+2,660.80` `xrep` over `O1`) by modeling upstream ribosome collision waves beyond `[-6, 0]`.

### 2.5 Technical Robustness: Queue Masking, Position Basis, Footprint Lengths & External Benchmarks (**Figure 5**)
- Reprocessed `GSE89704` technical suite (`+1,671.60` `o3_vs_o2`) proves invariance to non-circular upstream queue masking (`[-13,-7]` `+1,731.44`, `[-15,-5]` `+1,698.48`), short `20–22 nt` vs long `27–30 nt` footprints, shared start/stop position ablation (`+2,227.01`), 16-point penalty-sweep total-effect stability, and external Pelechano/Schuller *in vitro* rankings (explicitly distinguishing Schuller *in vivo* as internal consistency).

---

## 3. Discussion (~650 words)
- Biological implications of conserved hypusine-dependent PTC/exit-tunnel tripeptide recognition beyond polyproline across fungi and human cells.
- Complementary regime map: local interpretable attribution (`RiboTriad`) vs. long-range collision-wave density (`Riboformer`).
- Honest limitations & scope: `GSE89704` `v1.0` non-confirmatory label vs. frozen `v0.6`, `DOHH_KO` Order-3 CI width, `n = 2` human sgRNAs (`EIF5A` guide efficiency & `NT` variance), `BY4741` S288C vs `hyp2` W303 background caveat in 5PSeq, `H_novel_zeroshot` amplitude mismatch, and `EIF5A_KO` `init` warm-start hitting `nit = 2500` prior to `status = 0` convergence of scored models.

---

## 4. Methods (~1,600 words — Strictly Scientific & Workflow-Ritual-Free)
1. **Cohort Acquisition, Adapter/UMI Processing, ncRNA Subtraction & Offset Calibration:** Exact cutadapt/Bowtie1 parameters, per-sample barcodes/UMIs across all 4 cohorts, and held-out-clean `DEV`-only `L-16` / `d*=17` / `onset3-3` A-site calibrations.
2. **Sequence-Only Canonical Transcript Selection & Paralog Splitting:** Yeast `5,577` ORFs and GENCODE v47 human `19,456` genes (`15,892` families, AA 7-mer homology purge).
3. **Hierarchical Conditional-Binomial Decomposition & Inference:** Model formulation (`O1 + pos + Dense21 + Tri2_min1`), `(gene_id, guide)` intercepts, Beta-Binomial `w_qb` capping, family-grouped CV + sparsity fallback rule, 2,000-rep family bootstrap, and training-locked unshrunken held-out refits (`boot_dropped_frac <= 0.05`).
4. **Cross-Kingdom Conservation & Comparator Benchmarks:** Unconstrained, AA-bijection, and AA-margin-residualized permutations, `40`-codon from-scratch `Riboformer` (`xrep` & `QLL`), NB2 `Ribo-DT` GLM, `w_qb GBDT`, and 3-seed MLP.
5. **Code & Data Availability (+ Closing AI-Assisted Development Paragraph):** Public repository, accession IDs, and exact closing AI disclosure naming **Gemini Neon**, **Claude Fable 5.2**, and **Claude Opus 5.5**.

---

## Planned Supplementary Material (Plain Scientific Prose & Monotonic Tables)
- **Supplementary Note 1:** Negative results, analytical deviations, and data-processing corrections (`H_novel_zeroshot` null, `hyp2-1` balanced 5PSeq Order-3 null, `DOHH_KO` Order-3 CI width, `n = 2` sgRNA `NT`/`EIF5A` batch variance, `GSE115162` empirical adapter/UMI dual-protocol resolution in `SRR8093860`, `BY4741` vs W303 background, and `EIF5A_KO` `init` warm-start iteration limit vs `status=0` downstream convergence).
- **Supplementary Tables:** Full cohort QC & split manifest; full human/yeast confirmatory contrasts & `n=2` guide transfers; full comparator `VAULT_FINAL` table; conserved non-polyproline unshrunken refit table; 16-point 2D penalty-sweep stability table.
