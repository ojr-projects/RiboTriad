# `RiboTriad v1.0` — Phase 2 ("Option 1: Full-Fat") Master Execution Plan

> **Purpose:** Execute the full 11-point methodological, biological, empirical, and editorial upgrade identified in [`manuscript/RiboTriad_manuscript_notes.md`](../manuscript/RiboTriad_manuscript_notes.md), elevating `RiboTriad` from a single-dataset case study into a general, multi-assay, cross-species **differential ribosome-stalling decomposition tool**.
>
> **Frozen `v0.6` Heritage Preserved Untouched:** All SHA256-locked confirmatory `v0.6` scripts, split manifests, and `results/v06_*` JSONs remain **100% immutable** (`scripts/verify_ribotriad_integrity.py` MUST continue to pass `142/142`). All Phase 2 `v1.0` runs, FASTQ pipelines, and benchmarks live strictly alongside—never overwriting—`v0.6`.

---

## 1. Environment & Compute Readiness (Verified)

- **WSL2 Storage & Hardware:** `674 GB` free disk (`/home/oliver/code/RiboTriad/scratch/`), `15 GiB` RAM (+ `4 GiB` swap), **NVIDIA RTX 4070 (`12,282 MiB` VRAM)**.
- **Bioinformatics Alignment Environment (`ribo_align`, verified):**
  - Path: `/home/oliver/micromamba/envs/ribo_align/bin/`
  - Tools: `bowtie 1.3.1`, `bowtie2 2.5.5`, `samtools 1.25`, `cutadapt 5.2`, `pysam 0.24.1`, `pigz 2.8`, `sra-tools 3.4.1`.
- **Deep Learning & Statistical Environments (Verified):**
  - `ribotriad` v0.6.0 (+ Phase 2 primitives) installed in `/home/oliver/venvs/tf_dnacycp` (`numpy 2.5.5`, `scipy 1.18.1`; 9/9 unit + frozen-parity tests PASS).
  - GPU PyTorch: `/home/oliver/micromamba/envs/spliceai/bin/python3` (`torch 2.6.0+cu124`, CUDA active).
  - External `Riboformer` reference repo cloned to gitignored `scratch/v10_external/Riboformer/` (`data_processing.py`, `training.py`, `transfer.py`, `model.py`).
- **Resolved Dataset Manifest ([`splits/v10_cohort_manifest.json`](../splits/v10_cohort_manifest.json)):**
  - **`GSE89704` (Yeast `eIF5A` Ribo-seq, Schuller et al. 2017):** `4` HS samples (`187.6M` reads, `6.33 GB` FASTQ) for full FASTQ reprocessing & read-length stratification.
  - **`GSE91064` (Yeast `eIF5A` 5PSeq, Pelechano & Alepuz 2017):** `8` samples (`BY4741` x2, `hyp2-1` x3, `hyp2-3` x3; `217.5M` reads, `5.51 GB` FASTQ + GEO `bedGraph` tar) — orthogonal nuclease-free 5'-monophosphate degradome assay.
  - **`GSE132010` (Human HCT116 `EIF5A`/`DOHH` KO, Manjunath et al. 2019):** `6` Ribo-seq samples (`NT`, `EIF5A`, `DOHH` x2 replicates; `869.3M` reads, `24.35 GB` FASTQ) — cross-species human generalization.
  - **`GSE115162` (Yeast `3-AT` Histidine Starvation, Wu et al. 2019):** `9` samples (`CHX+TIG` & `CHX` WT vs `3-AT`; `300.3M` reads, `9.61 GB` FASTQ) — non-eIF5A stress control + 21-nt vs. 28-nt footprint states.

---

## 2. Workstream Roadmap (`P2.1` → `P2.4`)

| Stage | Objective | Notes Worklist Coverage | Key Outputs |
|---|---|---|---|
| **P2.1 — `GSE89704` Deep Technical Validation** | Reprocess `GSE89704` from raw FASTQ (`bowtie` rRNA-subtracted + per-length 20–22 nt & 27–31 nt A-site offsets); test footprint-length shift & length-stratified runs; evaluate within-ORF position covariate (`rel_pos`), upstream-of-stall queuing mask (`10` codons upstream of strong pauses), total per-motif fold-changes + family-bootstrap CIs, `λ`/count sensitivity grid, and enrichment benchmark vs. **Schuller 2017** (including *in vitro* validated stalls) & **Pelechano 2017**. | `#3` (FASTQ & length check), `#4` (motif table & overlap), `#5` (total effects & penalty sensitivity), `#6` (ORF position & queuing mask), `#7` (deviance & per-gene `r`) | `scripts/v10_fastq_gse89704.py`, `scripts/v10_tech_validation_gse89704.py`, `results/v10_gse89704_*.json` |
| **P2.2 — External Timestamped Preregistration (`VAL` / `TEST` Lock)** | Freeze [`splits/V10_EXTERNAL_PREREGISTRATION_DRAFT.md`](../splits/V10_EXTERNAL_PREREGISTRATION_DRAFT.md) via GitHub release tag / OSF timestamp **before** inspecting held-out test splits of `GSE91064`, `GSE132010`, and `GSE115162` (and `GSE89704` FASTQ length/mask splits). Sequence-only `sacCer3` & `GRCh38` paralog + 7-mer clustering built strictly from coding sequences. | `#2` (3 independent datasets), `#11` (external timestamp) | `splits/v10_human_paralog_clusters.json`, `splits/V10_EXTERNAL_PREREGISTRATION.md` (timestamped) |
| **P2.3 — Multi-Cohort Generalization & Published Comparators** | Run adaptive inner-CV `RiboTriadModel.fit_cv(..., rel_pos=...)` + negative controls + total motif fold-changes across `GSE91064` (5PSeq), `GSE132010` (`EIF5A`/`DOHH`), and `GSE115162` (`3-AT`), benchmarked directly on the identical paralog-purged splits against **Riboformer** (Shao et al. 2024), **iXnos** (Tunney et al. 2018), and **Ribo-DT** (Gobet et al. 2020) baseline GLM. Optionally re-evaluate `GSE139036` disomes under adaptive `fit_cv` as an extra contrast if disk/time permit. | `#2` (new datasets), `#8` (published comparators), `#9` (Ribo-DT / Riboformer discussion) | `results/v10_gse91064_*.json`, `results/v10_gse132010_*.json`, `results/v10_gse115162_*.json`, `results/v10_comparators_*.json` |
| **P2.4 — Manuscript Reframe, Composite Redesign & `M4`–`M7` Release** | Rewrite paper framing cleanly around the **differential, order-resolved statistical tool**; lead with fraction of quasi-deviance explained, per-gene `r`, and motif fold-changes ($e^\beta$) alongside QLL; promote confirmatory motif table & overlap into Main Results; strip audit jargon to `Extended Data Note 1`; fix terminology (`block-wise ridge`, `PTC-proximal nascent chain`, `between-replicate`, `frozen analysis plan`, hedged negative controls); have Opus redesign main figures and compile final PDF. | `#1`, `#9`, `#10`, `#11` | Updated `figures/`, `manuscript/draft.md`, `manuscript/RiboTriad_manuscript.pdf` |

---

## 3. Sequence-Only & Compute Discipline Rules for Phase 2
1. **Strict `DEV` Exploration Only Prior to Preregistration Stamp:** For `GSE91064`, `GSE132010`, and `GSE115162`, FASTQ trimming/alignment may produce genome-wide BAMs/counts for `DEV` ORFs (`h < 50`), while any evaluation of `VAL_DEV` (`50 <= h < 75`) or `VAULT_FINAL` (`75 <= h < 100`) ORFs is strictly blocked until [`splits/V10_EXTERNAL_PREREGISTRATION_DRAFT.md`](../splits/V10_EXTERNAL_PREREGISTRATION_DRAFT.md) is finalized and externally timestamped.
2. **Scratch Storage Budget:** Delete intermediate trimmed FASTQs and unsorted SAMs immediately after generating indexed sorted BAMs / sparse integer site matrices inside `scratch/v10_cache/` so total disk footprint stays `< 80 GB`.
3. **Zero Retroactive Edits to `v0.6`:** Commit/push Phase 2 scripts and results cleanly without ever touching frozen `v0.6` scripts, manifests, or JSONs.
