# `RiboTriad` (`v1.0` Phase 2 External Validation) — `AUDIT 4` Handoff Packet for Claude Fable

> **Scope & Evidentiary Boundaries (Strict Claim Discipline):**
> 1. **Immutable `v0.6` Baseline Preserved:** All frozen `v0.6` yeast `GSE89704` confirmatory scripts, manifests, and outputs (`VAULT_RAW_COMMIT = 350e7b1`, `AUDIT 3 PASS`, `30/30` primary + `3/3` secondary `Harm128` claims) remain untouched (`scripts/verify_ribotriad_integrity.py`: `142/142 PASS`).
> 2. **Non-Confirmatory `GSE89704` `v1.0` Technical Suite (`P2.1`):** Because `GSE89704` `VAULT_FINAL` was unsealed under `v0.6`, every `v1.0` rerun on `GSE89704` (`1b50e01`, adding FASTQ reprocessing, absolute start/stop position basis, and 2D inner-CV penalties) is explicitly segregated as **non-confirmatory technical illustration**.
> 3. **Locked `v1.0` Confirmatory Inference (`v1.0-prereg`, `d65a565` / `69ca33d6`):** All `v1.0` confirmatory claims rest strictly on locked pre-unseal specification [`splits/V10_EXTERNAL_PREREGISTRATION.md`](../../splits/V10_EXTERNAL_PREREGISTRATION.md) covering:
>    - **Cohort 2 (`GSE91064`):** Yeast `eIF5A` (`hyp2-1`/`hyp2-3` vs `BY4741`) 5PSeq (`§5.1`);
>    - **Cohort 4 (`GSE115162`):** Yeast `3-AT` (`GSE115161` `CHX+TIG` primary; `GSE115160` `CHX` secondary) Order-1 Histidine specificity control (`§5.4`);
>    - **Cohort 3 (`GSE132007` / `GSE132010`):** Human HCT116 `EIF5A-/-` & `DOHH-/-` KO (`§5.2`);
>    - **Headline Finding (`H_novel`):** Pre-specified yeast $\leftrightarrow$ human motif conservation & hypusination concordance (`§5.3`);
>    - **Comparators (`§6`):** Leak-free from-scratch `Riboformer` (`QLL` + `xrep`), `NB2 Ribo-DT` GLM, `w_qb`-weighted `GBDT`, and 3-seed PyTorch MLP on locked `VAULT_FINAL` ORFs/genes.
> 4. **Terminology Discipline:** Describe `RiboTriad` throughout strictly as an **interpretable additive decomposition** (`O1 + pos + Dense21 + Tri2_min1`), avoiding causal-pathway overclaims (`T05-S31`).

---

## 1. Provenance Timeline & Cryptographic SHA256 Manifest

### 1.1 Pre-Unseal Lock & Execution Commit Chain (`origin/main`)
| Stage | Commit / Tag | Scope & Pre-Unseal Provenance |
|---|---|---|
| `P2.0` | `e05a7ab` $\rightarrow$ `37c59ed` | Core package updates (`init_max_iter=2500`, `abs_pos`, `fit_cv`, `refit_motifs_heldout`), GEO `37C` verification |
| `P2.1` | `1b50e01` | Reprocessed `GSE89704` FASTQ technical & stress-test suite (non-confirmatory illustration) |
| `P2.2` | `d65a565` (**tag `v1.0-prereg`** = `69ca33d6a6158c1f6e39f4316d163a64b1b42552`) | Locked `19,456` human genes / `15,892` paralog families & SHA256 pre-unseal preregistration **prior to downloading `GSE91064`, `GSE115162`, or `GSE132007` FASTQs** |
| `P2.3a` | `9a05d75` | Cohort 2 `GSE91064` yeast 5PSeq FASTQ + confirmatory execution (`research` audit PASS) |
| `P2.3b` | `d8b3a31` | Cohort 4 `GSE115162` yeast `3-AT` FASTQ + Order-1 specificity execution (`research` audit PASS) |
| `P2.3c` | `4c3fe2b` | Cohort 3 `GSE132007` human FASTQ + confirmatory + `H_novel` conservation (`research` audit PASS) |
| `P2.3d` | `da74f9a` | Leak-free `VAULT_FINAL` comparator benchmark after `a7293d01` `[P1]`/`[P2]` remediation (`9d102346` re-audit PASS) |
| `P2.4` | `378e308` | Programmatic master summary (`results/v10_phase2_master_summary.json`) & Mode C `M1` handoff |

### 1.2 Locked Pre-Unseal Inputs (`splits/V10_EXTERNAL_PREREGISTRATION.md` §7)
Every locked pre-unseal artifact matches its `v1.0-prereg` SHA256 digest on disk identically:

| Artifact Path | Role | Verified SHA256 Digest |
|---|---|---|
| `splits/V10_EXTERNAL_PREREGISTRATION.md` | Locked `v1.0-prereg` (`d65a565`) specification | `088bc48e6c1b3b723f0c133d6e2cd2c724bb79b57631e7a25ccabc374a1a0a03` |
| `src/ribotriad/model.py` | Core `RiboTriadModel` (`init_max_iter=2500`, `abs_pos`, `fit_cv`, `refit_motifs_heldout`) | `d92bb03acc535cf4d5e09b98c1d98973347d7a41dec6934c4ecb9f934ea60967` |
| `src/ribotriad/encoding.py` | Genetic code maps, `ribo_gene_split`, sparse O1/pair/triad encoders | `e4d4c0a91950e6631b8877b76f676ed98b72f81e4822510ba8f4154e21e9a9d3` |
| `scripts/v10_build_human_paralogs.py` | Sequence-only `GRCh38` / GENCODE v47 canonical selection & paralog clustering | `0cc4377adc3236a6aebb27adde9414e04da225b2afed7a71f15aa149c64a64dc` |
| `splits/v10_human_paralog_clusters.json` | Human (`19,456` genes, `15,892` families) sequence-only split & AA7 audit | `f59c2a7805aa815e946c10f41eceebb8fc0dacd2436f7b854e4da4bc790e294c` |
| `splits/yeast_paralog_clusters.json` | Frozen yeast (`5,577` ORFs, `5,269` families) paralog split | `d09f74993d16487feb4c35d33b9145c86b638aadd8fde53f6dd2be83634ffb01` |
| `splits/vault_final_paralog_purge.json` | Frozen yeast `VAULT_FINAL` (`1,264` primary / `1,234` AA7) purge manifest | `48b4ef3f1003127887cc755279d05897436d900872eab1c84494b6ba31f440e1` |
| `splits/v10_cohort_manifest.json` | Verified GEO accessions, protocols, and ENA FASTQ URLs | `88cdee82eebf59c223efd1e9bc1689d358f4443e293cfb071f7c84a95b1bc46c` |
| `splits/v10_external_motif_benchmarks.json` | Verbatim Schuller *in vitro*/*in vivo* & Pelechano 5PSeq motif panels | `7ac0503239a263b57da97d24514a15af5cb0e6ab7aa7b2c3b17b7640628e2f5c` |
| `scratch/v10_refs/human/gencode.v47.pc_transcripts.fa.gz` | GENCODE v47 human protein-coding FASTA (local gitignored ref) | `5fed4bff68c467447873c5908739d2905190b026fe56af7f70a182ec0cf4ebb3` |
| `scratch/v10_refs/human/gencode.v47.basic.annotation.gtf.gz` | GENCODE v47 basic gene annotation GTF (local gitignored ref) | `8858ec2557c2904f91e44aeda762759cd998ce663774245710cb52ad4dc334ee` |
| `scratch/v10_refs/human/gencode_v47_canonical_pc.fa.gz` | Selected canonical one-per-gene human mRNA FASTA (local gitignored ref) | `1a80713dbd73c091cef3de2943bc1ef132651f054e6c5c78578c320c91867b76` |

### 1.3 Phase 2 Execution Scripts & Output JSONs (On-Disk SHA256)
| File | SHA256 Digest |
|---|---|
| `scripts/v10_build_human_indexes.py` | `41118f750818f1ecf4ec2207b24988fd1916f75b5144a970f046c298185ced07` |
| `scripts/v10_fastq_gse89704.py` | `e362d95f9ebf579a8c88c101a04e6b6bd1144c105fb240640009ba54b81df4a8` |
| `scripts/v10_tech_gse89704.py` | `c7663b11c50104a277be4a3380a3495acfe4faa60ca2efe441f105e1f4539349` |
| `scripts/v10_fastq_gse91064.py` | `2acc2647d2781f0a6449840aec37752ce2a7a66712b6f51b5d902eced9f50209` |
| `scripts/v10_conf_gse91064.py` | `bed0e8ca2d889fda5716e8de340ba6e4146027d3f2221afdc660c97ebccc85ae` |
| `scripts/v10_fastq_gse115162.py` | `ab5ba2e5ea357ab948e9728904dcf2d3d0e0bd76383c5c966a0a8fe2a751cd4a` |
| `scripts/v10_conf_gse115162.py` | `5c9a4d63ca4892b0a74018c368462515f7736dc427c307b17e3f781dd973758b` |
| `scripts/v10_fastq_gse132007.py` | `aacd961548b88df0a9d3a893eb88704fdfc182121899e5804c5879cfbda5a9d0` |
| `scripts/v10_conf_gse132007.py` | `77b08ce9e1eac711a9dabe237733e6dd66dc10c7875e048ccbaf47bac8bcc212` |
| `scripts/v10_conservation.py` | `bfaffa463e93d70ae0c691e755bfa4d9f5f41cc7cda9c7f701542957a1fd75ee` |
| `scripts/v10_gpu_comparators_worker.py` | `4a5e302768eca16be9ec3b1b2896f04196fb53db137657214e912ae13381eb20` |
| `scripts/v10_comparators_benchmark.py` | `a6ad54b7146b497fb47423a89d1ffd820c25eac2160414b457a9badcfde79077` |
| `scripts/v10_phase2_summary.py` | `ad2083575b921ac91e6be5ff5d613e33e56855534bc7df671e96336f28d42f48` |
| `results/v10_gse89704_fastq_qc.json` | `4c1e6e14fa8c42783380b8bf5177c82adf5dbe0de56c2fcfd74d6181a84eaa9f` |
| `results/v10_gse89704_tech.json` | `6233361f7a232dd64e5be2c51058cc270c9c260b6974bb1e225f59e71c430a6b` |
| `results/v10_gse91064_fastq_qc.json` | `dcfa6eb8908a43cd2a6f721d2c7f5444581e974b09dad9d28c0b10b20b7f7463` |
| `results/v10_gse91064_confirmatory.json` | `3647f266299432422498e9931fc666e50ad2c7fb8191112e7f280df3bf1a8110` |
| `results/v10_gse115162_fastq_qc.json` | `12a464f2b7fead40acac0174c40e755829e0f4c0945d8bffe8b94b5cf1334b69` |
| `results/v10_gse115162_confirmatory.json` | `2f05b8b90e12fdb44763a04799f7a1423946eeb51a569370850ed1900c89b504` |
| `results/v10_gse132007_fastq_qc.json` | `3d120f0e15aeefae445626233668c9796a446f0a7190bfacdd57b84ac4c06d8a` |
| `results/v10_gse132007_confirmatory.json` | `6b63cff4e567d29d1d7eb5a431e339583e2bd7095b7b275d8b4309e4de4a25d0` |
| `results/v10_conservation_yeast_human.json` | `2304803246f1eecb2a119f2d91da61e5dfe84e3adc4d689d4f5efadceed25e9d` |
| `results/v10_comparators_benchmark.json` | `21d743196bcb3cbd5249a717d01e24f3ed8e8a53af958a8c26182b40463c6e8c` |
| `results/v10_phase2_master_summary.json` | `b03b2467dc5836aed0d8388650b7a5077dec8ad79e72e596c217d703db30f896` |

---

## 2. Pre-Registered Confirmatory Scorecard (`§5.1–§5.4`, `§6`)

### 2.1 Cohort 2 — `GSE91064` Yeast `eIF5A` 5PSeq (`§5.1`)
- **Matched Heat Shift & Strain Caveat:** All 8 libraries underwent identical `25C -> 37C` 4 h temperature shift; `BY4741` is S288C whereas `hyp2-1`/`hyp2-3` carry W303 background markers. `DEV`-only 5'-end UMI (`-u 8`) calibration yielded exact $d^* = 17\text{ nt}$ upstream of A-site (`98.0%–98.7%` sense specificity, `8/8` Frame 1 dominance).
- **Primary `VAULT_FINAL` Contrasts (`2,000`-rep family bootstrap):**

| Contrast | `n_eval_genes / fam` | `o1_vs_null` | `o2_vs_o1` | `o3_vs_o2` | Outcome |
|---|---|---|---|---|---|
| `hyp2_3_vs_BY4741_pooled` | `569 / 566` | `+233.70 [173.86, 292.22]` | `+69.34 [46.60, 92.00]` | `+19.19 [10.88, 27.31]` | `O2` & `O3` > 0; Pelechano vs S-X-E `AUROC = 1.0` |
| `hyp2_1_vs_BY4741_pooled` | `647 / 644` | `+45.86 [10.27, 81.10]` | `+12.41 [4.57, 20.40]` | `+6.16 [3.30, 9.20]` | `O2` & `O3` > 0; Pelechano vs S-X-E `AUROC = 1.0` |
| `hyp2_1_vs_BY4741_balanced_rep12` | `279 / 278` | `-13.81 [-39.13, 9.45]` | `+7.18 [3.42, 11.13]` | `+1.06 [-0.14, 2.24]` | `O2 > 0`; **Reportable Order-3 Null** (`§5.1`) |
| `neg_ctrl_BY4741_rep2_vs_rep3` | `44 / 44` | `-26.62 [-63.30, 1.65]` | `+0.80 [-0.82, 2.51]` | `-2.60 [-5.17, -0.23]` | Null negative control PASS |
| `neg_ctrl_hyp2_3_rep1_vs_rep2` | `239 / 237` | `-22.36 [-50.17, 3.29]` | `-1.37 [-4.63, 1.62]` | `-3.93 [-10.68, 1.65]` | Null negative control PASS |

- **Cross-Assay Motif Concordance vs. `GSE89704` (`10k` perms):**
  - `hyp2_3_vs_GSE89704` (`n=25`): $\rho_S = 0.6808$, $r = 0.8396$, $p = 9.999\times 10^{-5}$.
  - `hyp2_1_vs_GSE89704` (`n=42`): $\rho_S = 0.6352$, $r = 0.7302$, $p = 9.999\times 10^{-5}$.
  - Null controls (`BY4741_rep2_vs_rep3`, `hyp2_3_rep1_vs_rep2`): $\rho_S = -0.1889$ ($p=0.8735$) and $-0.4738$ ($p=0.992$).

### 2.2 Cohort 4 — `GSE115162` Yeast `3-AT` Order-1 Specificity Control (`§5.4`)
- **Pre-Specified Role:** Histidine starvation causes single-codon A-site `CAU`/`CAC` stalling; pre-registered to confirm Order-1 dominance and `o3_vs_o2 / o1_vs_null < 0.05`.
- **Dual Adapter/UMI Resolution:** Pilot read inspection resolved `CACTC_UMI_4_6` (`-u 4 -u -6`) on `WT_CHXTIG_1/2/4`, `3AT_CHXTIG_1/2`, AND `3AT_CHX_2` (`SRR8093860`), versus `CLASSIC_CTGT` (`0` UMI) on `WT_CHX_1/2` & `3AT_CHX_1` (`99.48%–99.91%` sense specificity).
- **Results (`VAULT_FINAL`):**
  - **Primary Arm (`GSE115161` `CHX+TIG`, `395` genes / `393` fam):** `o1_vs_null = +8,972.54 [7,553.57, 10,469.32]`, `o2_vs_o1 = +79.25 [57.64, 102.18]`, `o3_vs_o2 = +31.83 [6.75, 56.16]`, ratio `o3_vs_o2 / o1_vs_null = 0.00355 < 0.05` (`passes_prereg_order1_control = True`). Unshrunken held-out A-site refits rank `(0):CAT` `#1` (`15.6233x [14.2239, 16.8911]`) and `(0):CAC` `#2` (`8.6449x [8.0235, 9.2844]`; `AUROC = 1.0`). Null `WT_CHXTIG_1 vs WT_CHXTIG_2` (`242` genes): `o2_vs_o1 = +29.96 [-1.59, 58.46]`, `o3_vs_o2 = +0.34 [-8.68, 9.38]`.
  - **Secondary Arm (`GSE115160` `CHX`, `728` genes / `725` fam):** `o1_vs_null = +21,116.14 [19,017.33, 23,270.91]`, `o2_vs_o1 = +1,006.05`, `o3_vs_o2 = +14.62 [-5.74, 35.39]`, ratio `0.00069 < 0.05` (`passes = True`), `CAT` `7.6073x`, `CAC` `4.2910x`, `AUROC = 1.0`. *(Note: CHX-only control `WT_CHX_1 vs WT_CHX_2` shows O1/O2 CHX run-off drift `+8,812.82 / +901.43` with strictly negative `o3_vs_o2 = -56.70 [-90.20, -25.18]`, confirming why `CHX+TIG` was designated primary.)*

### 2.3 Cohort 3 — `GSE132007` Human HCT116 `EIF5A` & `DOHH` KO (`§5.2`)
- **Reference, UMIs & Offsets:** GENCODE v47 / GRCh38 (`19,456` genes, `15,892` families: `9,778` `DEV` / `4,932` `VAL_DEV` / `4,746` `VAULT_FINAL`, `0` cross-split leaks). All 6 samples verified exact barcodes + `-u 2 -u -10` UMIs (`0.4571–0.6207` `DEV` `3'` periodicity across `27–32 nt`; aggregated `24–34 nt` `per_length` `0.4347–0.5339`); `DEV`-calibrated 3'-end offsets `{24:8, 25:9, 26:10, 27:11, 28:12, 29:13, 30:14, 31:14, 32:15, 33:15, 34:16}` match canonical `L - 16` scaling (`24–30 nt`).
- **Pre-Specified §5.2 Fallback & Primary Contrasts (`g1+g2` fixed `(gene_id, guide)` intercepts):**

| Contrast | `blocks / uniq_genes / fam` | `active_tri2@15` | `primary_model` (`fb?`) | `o1_vs_null` | `o2_vs_o1` | `o3_vs_o2` | `lbfgs_status` |
|---|---|---|---|---|---|---|---|
| `EIF5A_KO_vs_NT` | `2,118 / 1,324 / 1,254` | `9,215` | `ribotriad` (`False`) | `+4,606.73` | `+638.04 [540.79, 743.68]` | `+54.94 [25.73, 84.11]` | `init` `nit=2500 (1)`; `o1/o2/o3` `status=0 (True)` |
| `DOHH_KO_vs_NT` | `1,764 / 990 / 930` | `8,745` | `ribotriad` (`False`) | `+3,823.29` | `+624.15 [518.69, 733.87]` | `+26.86 [-4.17, 58.18]` | All `4/4` `status=0 (True)` |
| `NT_g1_vs_NT_g2` | `1,567 / 1,567 / 1,478` | `7,756` | `ribotriad` (`False`) | `+2,668.48` | `+179.62 [123.78, 234.18]` | `+7.66 [2.36, 13.18]` | All `4/4` `status=0 (True)` |
| `EIF5A_g1_vs_EIF5A_g2` | `1,375 / 1,375 / 1,297` | `6,854` | `ribotriad` (`False`) | `+3,295.83` | `+366.05 [290.79, 437.79]` | `+97.55 [68.19, 126.31]` | All `4/4` `status=0 (True)` |
| `DOHH_g1_vs_DOHH_g2` | `1,043 / 1,043 / 980` | `6,190` | **`all_pairs` (`True`: `inner_cv_o3_dLL=-22.80`)** | `+1,035.04` | `+3.41 [-25.32, 34.57]` | `-1.04 [-11.50, 9.48]` | All `4/4` `status=0 (True)` |

- **Between-Guide Transfer (`n = 2` independent sgRNAs):**
  - `EIF5A_g1 -> g2` (`2,266` blocks): `o2_vs_o1 = +495.12 [427.59, 569.56]`, `o3_vs_o2 = +34.88 [10.39, 59.19]`.
  - `EIF5A_g2 -> g1` (`2,481` blocks): `o2_vs_o1 = +597.58 [443.69, 751.94]`, `o3_vs_o2 = -14.93 [-58.63, 28.05]`.
  - `DOHH_g1 -> g2` (`2,496` blocks): `o2_vs_o1 = +279.93 [164.93, 395.18]`, `o3_vs_o2 = -54.53 [-93.05, -14.33]`.
  - `DOHH_g2 -> g1` (`2,486` blocks): `o2_vs_o1 = +273.99 [189.18, 362.66]`, `o3_vs_o2 = +10.27 [0.12, 20.31]`.

### 2.4 Headline Cross-Kingdom Finding — `H_novel` (`§5.3`)
- **`H_novel_primary` — JOINT PASS (`joint_H_novel_primary_PASS = True`, `used_o2_fallback = False`):**
  - **Yeast `eIF5Ad` vs Human `EIF5A-/-` (`n = 1,187` shared motifs $\ge 20$ occurrences):** $\rho_S = 0.3405$ ($r = 0.3450$), `p_perm_unconstrained_10k = 9.999e-05`, `p_perm_aa_bijection_10k = 9.999e-05`, **`aa_margin_residualized_spearman_rho = 0.3646`** (`p = 9.999e-05`); exceeds both `NT_g1_vs_NT_g2` ($\rho = -0.0569$, diff `+0.3974 [0.3105, 0.4829]`) and yeast `3-AT` ($\rho = -0.0278$, diff `+0.3683 [0.2729, 0.4622]`); cross-checks `GSE91064` `hyp2-3` 5PSeq (`n=18`, $\rho_S = 0.7131$, $p = 8.9323\times 10^{-4}$).
  - **Yeast `eIF5Ad` vs Human `DOHH-/-` (`n = 1,017` shared motifs):** $\rho_S = 0.3139$ ($r = 0.2962$), `p_perm_unconstrained_10k = 9.999e-05`, `p_perm_aa_bijection_10k = 9.999e-05`, **`aa_margin_residualized_spearman_rho = 0.3357`** (`p = 9.999e-05`); exceeds both `NT_g1_vs_NT_g2` ($\rho = -0.0769$, diff `+0.3908 [0.3005, 0.4895]`) and `3-AT` ($\rho = 0.0093$, diff `+0.3046 [0.1997, 0.4127]`); cross-checks `GSE91064` `hyp2-3` (`n=15`, $\rho_S = 0.5464$, $p = 0.035067$).
- **`H_novel_dohh` — PASS (`passes_H_novel_dohh = True`):**
  - Human `EIF5A-/-` vs Human `DOHH-/-` (`n = 1,123` shared motifs): $\rho_S = 0.9331$ ($r = 0.9410$, `p_perm_10k = 9.999e-05`), exceeding `NT_vs_EIF5A` baseline ($\rho = -0.2842$).
- **Polyproline vs Non-Polyproline Stratification & Unshrunken Held-Out Refits (`boot_dropped_frac <= 0.05`):**
  - `polyproline >=2P` (`n=15`): $\rho = 0.3714$ (`EIF5A`), `0.1821` (`DOHH`).
  - `non_polyproline <=1P` (`n=569`): $\rho = 0.1312$ ($p = 1.715\times 10^{-3}$) `EIF5A`, $\rho = 0.1674$ ($p = 5.984\times 10^{-5}$) `DOHH`.
  - `zero_proline 0P` (`n=483`): $\rho = 0.1150$ ($p = 0.0114$) `EIF5A`, $\rho = 0.1951$ ($p = 1.581\times 10^{-5}$) `DOHH`.
  - Representative conserved unshrunken `VAULT_FINAL` fold-changes (`yeast` vs `human EIF5A`): `P-G-P` (`6.2541x` / `1.6011x`), `P-G-A` (`5.0501x` / `2.6229x`), `P-G-N` (`5.3259x` / `1.7978x`), `P-G-Q` (`3.9294x` / `2.0290x`), `D-D-P` (`5.2561x` / `1.1318x`); canonical `P-P-P` is `6.5685x` in yeast acute degron vs `0.8209x` in chronic human `EIF5A` KO (`boot_dropped_frac = 0.0`).
- **`H_novel_zeroshot` — NULL (`H_novel_zeroshot_PASS = False`, disclosed per §5.3.3):**
  - Applying raw yeast AA log-odds to human `VAULT_FINAL` ORFs recovers positive within-gene median Pearson $r$ (`+0.09091` `EIF5A`, `+0.06661` `DOHH` vs `-0.00580` `NT`), but negative raw QLL (`-8,437.30` / `-11,285.36`) due to uncalibrated effect-amplitude scaling (`yeast degron` > `human KO`).

### 2.5 Leak-Free `VAULT_FINAL` Published Comparators (`§6`)
Evaluated on identical `VAULT_FINAL` sites/genes via `eval_heldout_qll` at common training `rho_hat` and `2,000`-rep family bootstrap (`device = cuda`, zero pretrained weights, zero test-site count leakage; exact `RiboTriad` parity with Stage 1–3 JSONs verified after remediation of `a7293d01` `[P1]`/`[P2]` at commit `da74f9a`):

| Dataset (`VAULT_FINAL`) | `RiboTriad` `ΔLL vs O1` (`DevExp` / `r_med`) | `all_pairs` (`DevExp`) | `MLP_3seed` (`DevExp`) | `NB2 Ribo-DT` (`DevExp`) | `w_qb GBDT` (`DevExp`) | `Riboformer QLL` (`DevExp`) | `Riboformer Xrep` (`DevExp`) |
|---|---|---|---|---|---|---|---|
| `GSE89704_pooled` (tech) | **`+12,468.94`** (`0.5077` / `0.7108`) | `+10,797.34` (`0.4922`) | `+10,468.98` (`0.4892`) | `+6,295.50` (`0.4505`) | `+4,259.93` (`0.4316`) | `-2,777.36` (`0.3664`) | N/A |
| `GSE89704_xrep` (`WT1->rep2`) | **`+5,079.71`** (`0.4108` / `0.6376`) | `+4,397.94` (`0.4008`) | `+2,995.21` (`0.3805`) | `-1,214.02` (`0.3193`) | `+1,319.57` (`0.3561`) | `+417.54` (`0.3430`) | `+2,495.13` (`0.3732`) |
| `GSE115161_chxtig_pooled` (`3-AT`) | `+111.08` (`0.3965` / `0.6106`) | `+79.25` (`0.3951`) | `-1,579.99` (`0.3227`) | `-2,128.38` (`0.2987`) | `-1,438.86` (`0.3288`) | **`+971.94`** (`0.4341` / `0.7053`) | N/A |
| `GSE115161_chxtig_xrep` (`3-AT`) | `+71.39` (`0.3426` / `0.5635`) | `+63.63` (`0.3422`) | `-1,742.35` (`0.2486`) | `-2,201.59` (`0.2248`) | `-1,536.88` (`0.2593`) | `+1,819.40` (`0.4332`) | **`+2,660.80`** (`0.4768` / `0.7432`) |
| `GSE132007_EIF5A_KO` (human) | **`+692.98`** (`0.1032` / `0.3218`) | `+638.04` (`0.1021`) | `-351.96` (`0.0828`) | `-534.46` (`0.0793`) | `-332.31` (`0.0832`) | `-1,592.41` (`0.0587`) | N/A |
| `GSE132007_DOHH_KO` (human) | **`+651.01`** (`0.0888` / `0.3072`) | `+624.15` (`0.0883`) | `-478.50` (`0.0664`) | `-433.47` (`0.0673`) | `-449.87` (`0.0670`) | `-2,088.16` (`0.0344`) | N/A |

- *Interpretation:* `RiboTriad` leads all comparators across every `eIF5A`/hypusine cohort (`+12,468.94`, `+5,079.71`, `+692.98`, `+651.01`), whereas `40`-codon `Riboformer` captures upstream collision queuing waves during `3-AT` His starvation beyond `RiboTriad`'s local `[-6, 0]` window.

### 2.6 Segregated Non-Confirmatory `GSE89704` Technical Suite (`P2.1`, `1b50e01`)
- `all_calibrated` `o3_vs_o2 = +1,671.60 [1,484.76, 1,863.33]`; `long_27_30 = +1,584.38`; `short_20_22_min10 = +61.65 [37.50, 86.35]` (resolving the `eIF5Ad` short-read open-A-site shift).
- **Position-Basis Ablation (matched `rho_hat = 0.07174`):** `+2,227.01 [1,768.05, 2,697.18]` (`deviance_explained` `0.48705 -> 0.50770`).
- **Anti-Circular Upstream Queue Masking (`60` training + external pause motifs):** `[-13, -7]` masked `+1,731.44 [1,525.59, 1,924.31]` (`987` genes); `[-15, -5]` masked `+1,698.48 [1,514.56, 1,888.97]` (`984` genes).
- **External Benchmarks vs Internal Consistency:** Pelechano 2017 5PSeq (`AUROC = 0.9560` vs bg, `0.9667` vs S-X-E); Schuller 2017 *in vitro* (`0.9797` tripeptides, `1.000` dipeptides), separated from Schuller *in vivo* internal consistency (`0.9843`).
- **Length-Stratified Negative Controls (`min_tot_reads = 10`):** `WT1_vs_WT2` `+19.52 [-4.56, 43.68]` (null); `eIF5Ad1_vs_eIF5Ad2` `+50.51 [27.00, 74.43]` (`~3.0%` of real `+1,671.60`).

---

## 3. Complete Disclosure of Nulls, Caveats & Audit Notes
1. **L-BFGS Warm-Start `init` on `EIF5A_KO_vs_NT`:** Only the initial dispersion-estimation `m_init` warm-start reached `nit=2500` (`status=1`); all three scored nested models (`o1` `1105` iters, `all_pairs` `538`, `ribotriad` `977`) and all `16/16` penalty-sweep fits converged cleanly (`status=0`, `success=True`). Read-only Stage 3 check (`c469892a`) verified `m_init` converges at `nit=2545` changing `rho_hat` from `0.16536864` to `0.16536780` (`8.4e-7`, `0.0005%` relative).
2. **Human `DOHH_KO` Order-3 CI & `n=2` sgRNA Batch Variance:** `DOHH_KO` `o3_vs_o2 = +26.86 [-4.17, 58.18]` straddles zero (unlike `EIF5A_KO` `+54.94 [25.73, 84.11]`), and `n=2` sgRNAs show guide-efficiency/batch structure in `NT_g1_vs_NT_g2` (`+179.62`/`+7.66`) and `EIF5A_g1_vs_EIF5A_g2` (`+366.05`/`+97.55`, vs null `DOHH_g1_vs_DOHH_g2` `+3.41`/`-1.04`) and mixed `o3` between-guide transfer (`+34.88` `g1->g2`, `-14.93` `g2->g1`). Crucially, `NT_g1_vs_NT_g2` motif weights correlate negatively with yeast `eIF5Ad` (`rho=-0.0569`/`-0.0769`) and human `EIF5A_KO` (`rho=-0.2842`).
3. **Human `AA7` Purged Gene (`FXR2`):** Only 1 human `VAULT_FINAL` gene (`ENSG00000129245`) was AA7-flagged (`vault_final_aa7_ge020_purged = True`) and had `< 5` qualifying interior sites, so `n_eval_aa7_blocks == n_eval_gene_guide_blocks`.
4. **Canonical `P-P-P` in Chronic Human KO:** Unshrunken `P-P-P` is `6.5685x` in acute yeast `eIF5A` degron (`GSE89704`) and `2.0584x` (`hyp2-1`) / `4.493x` (`hyp2-3`) in yeast 5PSeq, versus `0.8209x` in chronic 7-day CRISPR `EIF5A` KO (`HCT116`), whereas `P-G-A`, `P-G-Q`, `P-G-N`, `P-G-P` surge `1.6x–2.6x`.
5. **Non-Blocking Internal Audit `[P2]` Notes Retained:** In `export_human_motifs_and_refits`, `n_contrast_genes >= 10` counts `(gene_id, guide)` blocks (min contrast blocks `11` EIF5A / `10` DOHH, all `boot_dropped_frac = 0.0`); `polyproline_vs_nonpolyproline_stratification` required `>= 20` held-out sites in yeast & `EIF5A` (`179` of `584` motifs `< 20` in `DOHH`; unaffected for `H_novel_primary`/`H_novel_dohh`); `fit_gbdt_matched` reached `max_iter=420` on `GSE89704_pooled`/`xrep` (early-stopped on remaining 4 cohorts); comparator bootstrap used `seed=202631` vs cohort-script seeds `202606`/`202611`/`202612` (identical `dLL` point estimates).

---

## 4. Read-Only Verification & Reproduction Commands

```bash
# 1. Non-mutating Audit 4 parity & cryptographic manifest verifier
PYTHONDONTWRITEBYTECODE=1 /home/oliver/venvs/tf_dnacycp/bin/python3 scripts/verify_v10_audit4_parity.py

# 2. Immutable v0.6 integrity verifier (142/142 PASS)
PYTHONDONTWRITEBYTECODE=1 /home/oliver/venvs/tf_dnacycp/bin/python3 scripts/verify_ribotriad_integrity.py

# 3. Package & parity unit tests (10/10 OK)
PYTHONDONTWRITEBYTECODE=1 /home/oliver/venvs/tf_dnacycp/bin/python3 -m unittest discover -s tests -p "test_*.py" -v
```
