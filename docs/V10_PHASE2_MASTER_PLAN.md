# `RiboTriad v1.0` — Phase 2 ("Option 1: Full-Fat") Master Execution Plan

> **Purpose:** Execute the upgraded Phase 2 plan incorporating [`manuscript/RiboTriad_manuscript_notes.md`](../manuscript/RiboTriad_manuscript_notes.md) **plus** all 11 external reviewer refinements, turning `RiboTriad` into a validated multi-assay, cross-species **differential ribosome-stalling decomposition tool** anchored on a **new biological discovery: yeast-to-human conservation of eIF5A/DOHH-dependent stalling motifs**.
>
> **Evidentiary Boundary & Frozen `v0.6` Heritage:**
> - All frozen `v0.6` scripts, split manifests, and `results/v06_*` JSONs remain **100% immutable** (`scripts/verify_ribotriad_integrity.py` MUST continue to pass `142/142`).
> - **`GSE89704` (`v1.0` FASTQ/position/`fit_cv` reruns) is strictly development and technical illustration**, NOT confirmatory; **all `v1.0` confirmatory claims rest exclusively on `GSE91064`, `GSE132010` (`GSE132007`), and `GSE115162` (`GSE115160` / `GSE115161`)** under [`splits/V10_EXTERNAL_PREREGISTRATION_DRAFT.md`](../splits/V10_EXTERNAL_PREREGISTRATION_DRAFT.md).

---

## 1. Environment & Verified GEO Cohort Readiness

- **WSL2 Storage & Hardware:** `674 GB` free disk (`/home/oliver/code/RiboTriad/scratch/`), `15 GiB` RAM, **NVIDIA RTX 4070 (`12,282 MiB` VRAM)**.
- **Bioinformatics Alignment Environment (`ribo_align`):** `/home/oliver/micromamba/envs/ribo_align/bin/` (`bowtie 1.3.1`, `bowtie2 2.5.5`, `samtools 1.25`, `cutadapt 5.2`, `pysam 0.24.1`, `pigz 2.8`, `sra-tools 3.4.1`).
- **Modeling & GPU Environments:** `/home/oliver/venvs/tf_dnacycp` (`ribotriad` editable install, `numpy 2.5.5`, `scipy 1.18.1`), `/home/oliver/micromamba/envs/spliceai` (`torch 2.6.0+cu124`, CUDA active), external `Riboformer` repo cloned in gitignored `scratch/v10_external/Riboformer/`.
- **Verified GEO Cohorts ([`splits/v10_cohort_manifest.json`](../splits/v10_cohort_manifest.json)):**
  - **`GSE89704` (Schuller et al. 2017, PMID `28392174`):** 4 HS yeast Ribo-seq samples (`WT` `n=2`, `eIF5Ad` `n=2`; `187.6M` reads) — **development & technical illustration only**.
  - **`GSE91064` (Pelechano & Alepuz 2017, PMID `28549188`):** 8 yeast 5PSeq samples (`BY4741_rep2/3` `n=2`, `hyp2-1_rep1..3` `n=3`, `hyp2-3_rep1..3` `n=3`; matched `25°C -> 37°C 4 h` heat shift across all strains; `217.5M` reads) — **confirmatory cross-assay benchmark** (Order-3 null explicitly reportable).
  - **`GSE132010` / Ribo-seq SubSeries `GSE132007` (Manjunath et al. 2019, PMID `31801078`):** 6 human HCT116 Ribo-seq samples (`NT` `n=2` sgRNAs `g1/g2`, `EIF5A` `n=2` `g1/g2`, `DOHH` `n=2` `g1/g2`; sgRNA treated explicitly as guide/batch factor, human stability `n=2`; `869.3M` reads) — **confirmatory cross-species generalization + yeast↔human conservation** (with pre-specified inner-CV sparsity fallback to Order-2).
  - **`GSE115162` / Primary `GSE115161` (`CHX+TIG`) & Secondary `GSE115160` (`CHX`) (Wu et al. 2019, PMID `31858614`):** 9 yeast Ribo-seq samples (`CHX+TIG` primary: WT `n=3`, 3-AT `n=2`; `CHX` secondary: WT `n=2`, 3-AT `n=2`; `300.3M` reads; strictly within-protocol) — **confirmatory Order-1 His A-site specificity control**.

---

## 2. Workstream Roadmap (`P2.1` → `P2.4`)

| Stage | Objective | Reviewer & Notes Coverage | Key Outputs |
|---|---|---|---|
| **P2.1 — `GSE89704` Technical Illustration (Non-Confirmatory)** | Reprocess `GSE89704` from FASTQ (`27–30 nt` vs `20–22 nt` footprint stratification); fit `RiboTriadModel` with **absolute start/stop `(dist_start, dist_stop)` shared position basis**; test **anti-circular queue masking** (pauses defined from `DEV` training genes + Pelechano/Schuller *in vitro*, masking `[-13, -7]` codons upstream); compute **penalty-sweep stability** of Order-3 residuals & **primary total motif table** (`shrunken` on `DEV+VAL_DEV` + held-out `unshrunken` refit selected/ranked strictly on training with `boot_dropped_frac <= 0.05` gate); evaluate **Pelechano & Schuller *in vitro*** independent overlap vs Schuller *in vivo* consistency check. | `#1`, `#2`, `#5`, `#6`, `#7`, `#11` + dropped-draw & training-locked selection gates | `scripts/v10_fastq_gse89704.py`, `scripts/v10_tech_gse89704.py`, `results/v10_gse89704_*.json` |
| **P2.2 — Sequence-Only Human Clusters & External Timestamp** | Build sequence-only `splits/v10_human_paralog_clusters.json` on Ensembl `GRCh38` MANE/longest CDS (`ribotriad_hs_v10:<gene_id>`, `>= 0.20` AA 7-mer components); freeze [`splits/V10_EXTERNAL_PREREGISTRATION.md`](../splits/V10_EXTERNAL_PREREGISTRATION.md) + push GitHub tag / OSF registration **before** unsealing any new `VAL_DEV`/`VAULT_FINAL`. | External timestamping + pre-specified `H_novel_primary` criteria, `CHX+TIG` primary arm & from-scratch Riboformer | `splits/v10_human_paralog_clusters.json`, timestamped `V10_EXTERNAL_PREREGISTRATION.md` |
| **P2.3 — Confirmatory Multi-Cohort Runs, Conservation Finding & Comparators** | Execute locked pipeline across: (a) **`GSE91064` 5PSeq** (`DEV` metagene ~`-17 nt` offset calibration; matched `37°C 4 h` heat shift + S288C/W303 strain note; Order-3 null reportable); (b) **`GSE132007` Human `EIF5A`/`DOHH` KO** (`(gene_id, guide)` batch factor, human stability `n=2`, adaptive `min_tri2_count`/`ridge` CV with Order-2 fallback; **pre-specified `H_novel_primary` yeast↔human conservation criteria** vs `NT_g1 vs NT_g2` & `3-AT` nulls + secondary zero-shot transfer); (c) **`GSE115162` `3-AT`** (**`GSE115161` `CHX+TIG` primary arm**, `GSE115160` `CHX` secondary, Order-1 His specificity control); and (d) leak-free **`VAULT_FINAL` comparator benchmark** (**Riboformer trained strictly from scratch on `DEV+VAL_DEV` splits — zero published checkpoints**, **Ribo-DT GLM**, **3-seed MLP**, **GBDT**; `iXnos` dropped). | `#3`, `#4`, `#8`, `#9`, `#10` + all 7 pre-timestamp locks | `results/v10_gse91064_*.json`, `results/v10_gse132010_*.json`, `results/v10_gse115162_*.json`, `results/v10_conservation_*.json`, `results/v10_comparators_*.json` |
| **P2.4 — Manuscript Reframe, Composite Redesign & `M4`–`M7` Release** | Reframe narrative cleanly around the differential statistical tool + **cross-species yeast↔human eIF5A motif conservation**; lead with deviance explained, per-gene `r`, and **primary total motif fold-changes** (`shrunken` + unshrunken held-out refits with CIs); strip `v0.6` single-dataset overclaiming and audit jargon; Opus figure redesign + `M4`–`M6.5` PDF build + `M7` release. | Whole manuscript overhaul | Updated `figures/`, `manuscript/draft.md`, `manuscript/RiboTriad_manuscript.pdf` |

---

## 3. Sequence-Only & Compute Discipline Rules
1. **Strict `DEV` Inspection Until Timestamp:** Only `DEV` ORFs (`h < 50`) may be examined during pipeline/offset calibration (`5PSeq` metagene offset on `GSE91064`, human sparsity distribution on `DEV` of `GSE132007`). Zero access to `VAL_DEV`/`VAULT_FINAL` on any new cohort until timestamped.
2. **Disk Hygiene (`< 80 GB` peak scratch):** Delete raw/trimmed FASTQs and unsorted SAMs per sample once indexed sorted BAMs / sparse integer count caches exist in `scratch/v10_cache/`.
3. **Frozen `v0.6` Immutability:** Always run `verify_ribotriad_integrity.py` (`142/142 PASSED`) before committing.
