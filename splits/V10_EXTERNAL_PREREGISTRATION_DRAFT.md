# External Pre-Registration Blueprint — `RiboTriad v1.0` Multi-Cohort Validation (`DRAFT`)

> **Status:** `DRAFT` (Prepared prior to touching any `VAL_DEV` or `VAULT_FINAL` ORFs on `GSE91064`, `GSE132010`, `GSE115162`, or FASTQ-level `GSE89704` fragment-length splits). Will be frozen via commit hash + external timestamp (OSF Registration / Zenodo pre-analysis deposit) before unsealing any new held-out test set.

---

## 1. Hash Split & Sequence-Only Homology Purging Rules
1. **Deterministic Hash Assignment:**
   - Yeast cohorts (`GSE89704` FASTQ, `GSE91064` 5PSeq, `GSE115162` 3-AT): reuse the exact locked `sacCer3` ORF hash `int(sha256(f"weft_ribo_v01:{orf_id}")[:8], 16) % 100` (`DEV < 50`, `50 <= VAL_DEV < 75`, `75 <= VAULT_FINAL < 100`) and sequence-only [`splits/yeast_paralog_clusters.json`](yeast_paralog_clusters.json) + `0.20` AA 7-mer sensitivity filter.
   - Human cohort (`GSE132010` HCT116 `EIF5A`/`DOHH` KO): partition canonical Ensembl `GRCh38` protein-coding genes (`mane_select` / longest CDS per Ensembl gene ID) deterministically via `int(sha256(f"ribotriad_hs_v10:{gene_id}")[:8], 16) % 100` (`DEV < 50`, `50 <= VAL_DEV < 75`, `75 <= VAULT_FINAL < 100`), grouping paralog families purely from coding/protein sequence (Ensembl paralogy + shared protein 28-mer / ≥0.20 AA 7-mer containment) without accessing any Ribo-seq reads.

---

## 2. Models, Controls & Pre-Registered Hypotheses

### 2.1 Confirmatory Model & Inner-CV Tuning
- Evaluate `RiboTriadModel` (`O1 -> all_pairs -> double-triad`) augmented with within-ORF relative position basis `rel_pos` (`pos_basis_terms = 3`, `ridge_pos = 10.0`), selecting `(ridge_o2, ridge_tri2)` strictly inside the `DEV + VAL_DEV` training genes via 5-fold family-grouped cross-validation (`RiboTriadModel.fit_cv`).
- Report all held-out gains in **both** quasi-log-likelihood (`ΔLL` in nats with 2,000-replicate paralog-family cluster-bootstrap 95% CIs) **and** interpretable scale-free metrics: **fraction of quasi-deviance explained**, **within-gene predicted-vs-observed log-odds correlation** (`gene_pearson_r_median`), and **total per-motif fold-changes** ($e^\beta$ summing `O1 + O2 + O3` with bootstrap CIs).

### 2.2 Technical Stress Tests on Reprocessed `GSE89704` FASTQ
1. **Fragment-Length Shift & Stratification Check:** Compute exact read-length distributions (`18–35 nt`) across `WT1HS/2HS` vs. `eIF5Ad1HS/2HS` and test whether Order-3 held-out deviance/QLL gain (`ribotriad - all_pairs`) persists independently within the dominant canonical footprint class (`27–30 nt`) and short footprint class (`20–22 nt`), calibrating A-site offsets per read length on `DEV`.
2. **Queuing & 5'-Polarity Controls:** Verify that Order-3 held-out gain (`ribotriad - all_pairs`) and `(-3, -2, -1)` contribution remain strictly positive (`95% CI_lo > 0`) when adjusting for within-ORF position (`rel_pos`) **and** after masking codons `1..12` positions upstream of strong pause motifs (eliminating stacked-ribosome queuing spillover).
3. **Confirmatory Motif Benchmark:** Test whether top confirmatory `GSE89704` tripeptides ranked by **total fold-change** (`e^{O1+O2+O3}`) and **Order-3 cooperativity fold-change** (`e^{O3}`) show significant positive odds-ratio enrichment against the independent published **Schuller et al. (2017)** (*in vivo* + reconstituted *in vitro*) and **Pelechano & Alepuz (2017)** 5PSeq tripeptide stall sets.

### 2.3 Cross-Assay, Cross-Species & Non-eIF5A Validation Cohorts
- **Cohort 2 (`GSE91064` Yeast `eIF5A` 5PSeq — `hyp2-1` / `hyp2-3` vs `BY4741`):**
  - *Primary Gate:* `ribotriad` beats `all_pairs` and `O1` on held-out QLL (`CI_lo > 0`) and deviance explained in `hyp2-1` vs `WT` and `hyp2-3` vs `WT` across unseen gene families; top confirmatory `GSE89704` motif effects correlate positively (`r > 0`) with 5PSeq motif fold-changes despite zero RNase I digestion.
- **Cohort 3 (`GSE132010` Human `EIF5A` & `DOHH` KO vs `NT`):**
  - *Primary Gate:* Higher-order decomposition (`all_pairs` and/or `ribotriad` tuned via `fit_cv`) beats `O1` (`CI_lo > 0`) on paralog-purged human test genes in both `EIF5A KO` and `DOHH KO` contrasts, exhibits zero positive inflation on same-genotype `NT1 vs NT2` / replicate negative controls, and enriches conserved human-yeast `eIF5A`-dependent motifs (including `P-P-P`, `D-P-P`, and non-polyproline tripeptides).
- **Cohort 4 (`GSE115162` Yeast `3-AT` Histidine Starvation vs `WT`):**
  - *Primary Gate (Domain Specificity + Unrelated Perturbation):* `RiboTriad` outperforms `O1` on held-out `3-AT` test genes driven by Histidine (`H`) A-site codons and distinct `3-AT` pair/triad stress context (`CHX+TIG` and `CHX`), with negative controls (`WT1 vs WT2`) below zero/gate and motif profile clearly distinct from `eIF5A` depletion.

### 2.4 Published Comparator Benchmarks (`VAULT_FINAL`)
Benchmark `RiboTriad` head-to-head on the exact same paralog-purged held-out test splits against:
1. **Ribo-DT** (Gobet et al., *PNAS* 2020 — codon + adjacent-pair count GLM baseline adapted to paired/differential log-ratio scoring).
2. **iXnos** (Tunney et al., *NSMB* 2018 — published codon/sequence window neural architecture).
3. **Riboformer** (Shao et al., *Nat Commun* 2024 — reference-conditioned transformer predicting target density changes directly from control + sequence context).

Compare held-out per-gene predicted-vs-observed correlation (`gene_pearson_r_median`), fraction of deviance explained, and cross-replicate robustness side-by-side.
