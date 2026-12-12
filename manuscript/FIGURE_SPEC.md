# Abstract Figure Brief (`FIGURE_SPEC.md`) — Neon → Claude Opus 5.5 (`v1.0` Phase 2)

> **Division of Craft Rule (`docs/MANUSCRIPT_PROTOCOL.md` §1 & `AGENTS.md` §2):**
> - **Gemini Neon fills Section 1 ONLY** — stating the *abstract scientific message*, decisive comparison, honest caveats/boundaries to preserve visually, and verified source artifact paths + JSON keys. **Neon does NOT prescribe chart types, layouts, colors, axis arrangements, or subplot grids.**
> - **Claude Opus 5.5 fills Section 2** — with full creative freedom to explore and select visual encodings, write deterministic plotting scripts (`scripts/`), render rich **for-dummies legends directly below each image at axis-label font size**, build the mandatory repository-only `figures/process_governance` diagram, and visually audit every rendered figure (`figures/`).
> - **Cadence:** Keep every figure simple, focused on its main finding, and strictly backed by verified JSON artifacts (`results/v10_phase2_master_summary.json` + per-cohort `results/v10_*.json` and frozen `results/v06_vault_final_confirmatory.json`, zero hard-coded stale numbers).

---

## Stage / Milestone
- **Project:** `RiboTriad` (`v1.0` multi-cohort external validation & cross-kingdom conservation built atop frozen `v0.6`)
- **Stage:** Mode C — **M1** Complete → Ready for **M2** (`Claude Opus 5.5` Visual Craft + `process_governance` diagram)

---

## Section 1 — Abstract Message Brief (Owner: Gemini Neon)

### Main Figure 1 — Hierarchical Conditional-Binomial Architecture & Anti-Leakage Cross-Cohort Experimental Design
- **Core Takeaway (1–2 plain sentences):** `RiboTriad` decomposes paired treatment-versus-control ribosome profiling counts additively across single codons (`O1`), shared start/stop absolute position covariates, all 21 amino-acid pairs (`Dense21`), and contiguous double-triads (`Tri2_min1`: `(-2,-1,0)` and `(-3,-2,-1)`) while canceling gene- and site-level baseline biases and capping Beta-Binomial overdispersion across four independent cohorts (`GSE89704` yeast monosomes, `GSE91064` yeast 5PSeq, `GSE115162` yeast `3-AT`, and `GSE132007` human HCT116 `EIF5A`/`DOHH` KOs) inside strictly paralog-purged splits (`5,577` yeast ORFs; `19,456` human genes in `15,892` families, zero cross-split leaks).
- **Decisive Comparisons & Quantitative Anchors:**
  - Show the genomic split topography (`DEV` / `VAL_DEV` / `VAULT_FINAL`) and calibrated `DEV`-only A-site offset resolution (`L - 16` canonical scaling across `24..34 nt` in human RNase I; `d* = 17 nt` 5'-end exonuclease offset in yeast 5PSeq; `onset3 - 3` in yeast `3-AT` `CHX+TIG`).
- **Honest Caveat / Boundary to Preserve Visually:**
  - Label `GSE89704` `v1.0` FASTQ/position/CV runs as non-confirmatory technical illustration (frozen `v0.6` `VAULT_FINAL` was previously unsealed), while confirmatory claims rest strictly on locked `v1.0-prereg` cohorts (`GSE91064`, `GSE115162`, `GSE132007`). Show human `g1`/`g2` explicitly as `n = 2` independent CRISPR sgRNAs modeled with guide-specific gene intercepts.
- **Verified Source Artifacts:** `splits/v10_cohort_manifest.json`, `splits/v10_human_paralog_clusters.json`, `splits/yeast_paralog_clusters.json`, `results/v10_gse89704_fastq_qc.json`, `results/v10_gse91064_fastq_qc.json`, `results/v10_gse115162_fastq_qc.json`, `results/v10_gse132007_fastq_qc.json`, `results/v10_phase2_master_summary.json`.

---

### Main Figure 2 — Order-Resolution Specificity Across Human KOs, Yeast 5PSeq Decay, and `3-AT` Histidine Starvation Control
- **Core Takeaway (1–2 plain sentences):** Across unseen paralog-purged genes in three pre-registered external cohorts, `RiboTriad` selectively resolves genuine higher-order `eIF5A`/`DOHH` stalling (human `EIF5A-/-` & `DOHH-/-` and yeast `hyp2-3` 5PSeq) while collapsing incremental Order-3 contribution on an acute single-codon positive control (`3-AT` `CHX+TIG` Histidine starvation) and replicate negative controls.
- **Decisive Contrast / Baseline:**
  - **Human `GSE132007` (`EIF5A_KO` & `DOHH_KO`, clearing §5.2 fallback):** `EIF5A_KO_vs_NT` `o1_vs_null = +4,606.73`, `o2_vs_o1 = +638.04 [+540.79, +743.68]`, `o3_vs_o2 = +54.94 [+25.73, +84.11]`; `DOHH_KO_vs_NT` `o2_vs_o1 = +624.15 [+518.69, +733.87]`; all 4 between-guide (`n=2` sgRNAs) `o2_vs_o1` transfers `+273.99` to `+597.58`.
  - **Yeast `3-AT` Specificity Control (`GSE115161` `CHX+TIG` primary arm):** `o1_vs_null = +8,972.54 [+7,553.57, +10,469.32]` driven by A-site Histidine codons (`(0):CAT` `#1`, `15.6233x`; `(0):CAC` `#2`, `8.6449x`; `AUROC = 1.000`), while `o3_vs_o2 / o1_vs_null = 0.00355 < 0.05` (`+31.83` nats).
  - **Yeast `5PSeq` (`GSE91064`):** `hyp2-3` replicates `o2_vs_o1 = +69.34 [+46.60, +92.00]`, `o3_vs_o2 = +19.19 [+10.88, +27.31]`, and Pelechano 2017 `vs S-X-E` `AUROC = 1.0` (`vs GSE89704 rho = 0.6808`), cleanly above negative controls.
- **Honest Caveat / Boundary to Preserve Visually:**
  - Highlight `DOHH_KO` `o3_vs_o2` (`+26.86 [-4.17, +58.18]`, straddling zero), the `hyp2-1` balanced rep12 reportable Order-3 null (`o3_vs_o2 = +1.06 [-0.14, +2.24]` per §5.1), and the distinction between null `DOHH_g1_vs_DOHH_g2` (`+3.41` / `-1.04`) versus guide-efficiency variance in `NT_g1_vs_NT_g2` (`+179.62` / `+7.66`) and `EIF5A_g1_vs_EIF5A_g2` (`+366.05` / `+97.55`).
- **Verified Source Artifacts:** `results/v10_gse132007_confirmatory.json`, `results/v10_gse115162_confirmatory.json`, `results/v10_gse91064_confirmatory.json`, `results/v10_phase2_master_summary.json`.

---

### Main Figure 3 — Headline Discovery (`H_novel`): Conserved Yeast–Human `eIF5A`/Hypusine Stalling Motifs Across Polyproline and Non-Polyproline Tripeptides
- **Core Takeaway (1–2 plain sentences):** Quantitative tripeptide stalling profiles learned independently from yeast `eIF5Ad` correlate significantly with both human `EIF5A-/-` (`rho_S = 0.3405`, `n = 1,187`) and `DOHH-/-` (`rho_S = 0.3139`, `n = 1,017`) across ~1 billion years of divergence, persist after stripping single-amino-acid slot margins (`rho_resid = 0.3646` / `0.3357`), replicate across human hypusination enzyme knockouts (`EIF5A` vs `DOHH rho_S = 0.9331`), and encompass both polyproline and zero/single-proline motifs (`<= 1P`, `n = 569`).
- **Decisive Contrast / Baseline:**
  - Contrast conserved yeast–human tripeptide correlations (`p_perm_unconstrained = 9.999e-05`, `p_perm_aa_bijection = 9.999e-05`, `p_perm_aa_margin_resid = 9.999e-05`; cross-check vs yeast 5PSeq `hyp2-3`: `rho = 0.7131`, `p = 8.93e-4`) against **both** orthogonal baselines: human non-targeting control `NT_g1_vs_NT_g2` (`rho = -0.0569` / `-0.0769`, bootstrap diffs `+0.3974` / `+0.3908`, `CI_lo >= +0.3005`) and yeast `3-AT` (`rho = -0.0278` / `+0.0093`, diffs `+0.3683` / `+0.3046`, `CI_lo >= +0.1997`).
  - Show cross-species unshrunken held-out refits (`boot_dropped_frac <= 0.05`) for conserved polyproline (`P-P-P`, `P-G-P`, `D-D-P`) and non-polyproline (`P-D-I`, `P-G-Q`, `P-G-N`, `P-G-A`) motifs alongside the `polyproline >=2P` vs `non-polyproline <=1P` vs `0P` stratification.
- **Honest Caveat / Boundary to Preserve Visually:**
  - Show the pre-specified secondary `H_novel_zeroshot` null transparently (`H_novel_zeroshot_PASS = False`): direct yeast-logit scoring yields positive median within-gene Pearson `r` on human knockouts (`+0.0909` `EIF5A`, `+0.0666` `DOHH` vs `-0.0058` `NT`) while producing negative raw QLL (`-8,437` / `-11,285`) due to cross-species effect-amplitude mismatch between acute degron depletion and CRISPR knockout populations.
- **Verified Source Artifacts:** `results/v10_conservation_yeast_human.json`, `results/v10_gse132007_confirmatory.json`, `results/v10_gse91064_confirmatory.json`, `results/v10_phase2_master_summary.json`.

---

### Main Figure 4 — Leak-Free Comparator Benchmarks Across Unseen `VAULT_FINAL` Genes (Yeast & Human)
- **Core Takeaway (1–2 plain sentences):** Scored identically under held-out conditional-binomial QLL, quasi-deviance explained, and `2,000`-replicate family bootstrap with zero pretrained weights and zero test-site leakage, `RiboTriad` outperforms a `Ribo-DT`-style NB2 log-linear GLM, `w_qb`-weighted `GBDT`, 3-seed PyTorch MLP, and from-scratch sequence-only `Riboformer` on every `eIF5A`/hypusine cohort (`GSE89704` pooled & cross-replicate, human `EIF5A_KO` and `DOHH_KO`), while cleanly revealing where long-range transformer context (`Riboformer`) excels during `3-AT` upstream queuing.
- **Decisive Contrast / Baseline:**
  - Compare all models cleanly across all 6 evaluations (`GSE89704_pooled`, `GSE89704_xrep` [`WT1HS -> eIF5Ad2HS vs WT2HS`], `GSE115161_chxtig_pooled`, `GSE115161_chxtig_xrep` [`WT_CHXTIG_1 -> 3AT vs WT_CHXTIG_2+4`], `GSE132007_EIF5A_KO`, `GSE132007_DOHH_KO`) via `deviance_explained`, `gene_pearson_r_median`, and `ΔLL vs O1` with family-bootstrap 95% CIs (`RiboTriad` `+12,468.94` vs `MLP_3seed` `+10,468.98`, `NB2 Ribo-DT` `+6,295.50`, `GBDT` `+4,259.93`, `Riboformer_qll` `-2,777.36` on `GSE89704_pooled`; `+692.98` vs negative `ΔLL vs O1` on human `EIF5A_KO`).
- **Honest Caveat / Boundary to Preserve Visually:**
  - Make the `3-AT` (`GSE115161`) crossover prominent and clear: `40`-codon `Riboformer` (`+971.94` pooled, `+2,660.80` `xrep` over `O1`) outperforms local `[-6, 0]` `RiboTriad` (`+111.08` / `+71.39`) on `3-AT` because Histidine starvation induces long-range upstream collision queues outside the local PTC/exit-tunnel window. Also note that `GSE89704` `v1.0` runs include the shared position basis and CV tuning (`v0.6` frozen `VAULT_FINAL` `-500.97` vs `MLP_3seed` remains preserved alongside).
- **Verified Source Artifacts:** `results/v10_comparators_benchmark.json`, `results/v06_vault_final_confirmatory.json`, `results/v10_phase2_master_summary.json`.

---

### Main Figure 5 — Anti-Circular Queue Masking, Position-Basis Ablation, Footprint-Length Stratification & External Literature Benchmarks (`GSE89704` Technical Illustration)
- **Core Takeaway (1–2 plain sentences):** On reprocessed yeast `GSE89704` FASTQs, Order-3 tripeptide gains are not artifacts of downstream stacked-ribosome queues (`+1,731.44` masked `[-13,-7]`, `+1,698.48` masked `[-15,-5]` upstream of training/external pause sites), hold in both long (`27–30 nt`) and short (`20–22 nt`) open-A-site footprints, gain `+2,227.01` nats from the shared start/stop position basis, and cleanly separate independent external stalling panels (Pelechano 2017 `5PSeq` `AUROC = 0.956–0.967`; Schuller 2017 *in vitro* `0.9797`–`1.000`).
- **Honest Caveat / Boundary to Preserve Visually:**
  - Label clearly as non-confirmatory technical illustration (`post-v0.6` unseal); explicitly segregate Schuller 2017 *in vivo* named motifs (`AUROC = 0.9843`) as an internal consistency check only (same underlying `GSE89704` dataset) rather than independent validation. Include key frozen `v0.6` `VAULT_FINAL` `S1` concordance and `S2` negative-control context transparently.
- **Verified Source Artifacts:** `results/v10_gse89704_tech.json`, `results/v06_vault_final_confirmatory.json`, `results/v10_phase2_master_summary.json`.

---

### Planned Extended Data Figures & Repo-Only Governance Diagram
- **Extended Data Fig. 1:** Cross-cohort `DEV` metagene phasing, start/stop cliffs, and calibrated 3'-end vs. 5'-end offsets (`v10_gse89704_tech.json`, `v10_gse91064_fastq_qc.json`, `v10_gse115162_confirmatory.json`, `v10_gse132007_confirmatory.json`).
- **Extended Data Fig. 2:** 16-point 2D `(ridge_o2, ridge_tri2)` sensitivity sweep showing total-effect stability versus Order-2/Order-3 shrinkage partitioning across `GSE89704`, `GSE91064`, `GSE115161`, and `GSE132007`.
- **Extended Data Fig. 3:** Cross-species unshrunken held-out refits (`boot_dropped_frac <= 0.05`), `GSE91064` `hyp2-1`/`hyp2-3` replicates & controls, `GSE115160` (`CHX`) vs `GSE115161` (`CHX+TIG`) arms, and human `n = 2` sgRNA `g1`/`g2` bidirectional transfers.
- **Mandatory Repo-Only Process Diagram (`figures/process_governance.pdf`/`.png`, kept in repo only, NEVER embedded in the manuscript PDF or labeled `Extended Data Fig. 1`):** Chronicles `WEFT` priors → `v0.6` `AUDIT 1–3` → `v1.0-prereg` → Phase 2 external cohorts (`v10_phase2_master_summary.json`, `docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md`).

---

## Section 2 — Visual Design, Legend & Audit Sign-Off (Owner: Claude Opus 5.5)

*(Pending Mode C **M2** execution on `v1.0` Phase 2 data by Claude Opus 5.5.)*
