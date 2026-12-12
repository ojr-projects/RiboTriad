# `RiboTriad` `v1.0` Phase 2 — External Audit Log

## AUDIT 4 (read-only, Claude Fable 5.2, 2026-12-12)

- **Audited commit:** `3ca8f00` (`main`); locked pre-unseal tag `v1.0-prereg` (`69ca33d6` → `d65a565`).
- **Packet:** [`HANDOFF_RIBOTRIAD_V10_AUDIT4.md`](HANDOFF_RIBOTRIAD_V10_AUDIT4.md), [`splits/V10_EXTERNAL_PREREGISTRATION.md`](../../splits/V10_EXTERNAL_PREREGISTRATION.md), all `scripts/v10_*.py`, all `results/v10_*.json`, `src/ribotriad/model.py`.
- **Verdict:** integrity and anti-leakage **PASS**; claim discipline **does NOT pass**. 6 `[BLOCKING]`, 5 `[WORDING]`.
- No pipeline code, split, or result file was modified. Auditor recomputations were run from a scratch directory outside the repository and are described in "Auditor recomputation" below.

### 1. What checked out

| Check | Result |
|---|---|
| `scripts/verify_v10_audit4_parity.py` | 101/101 PASS |
| `scripts/verify_ribotriad_integrity.py` | 142/142 PASS |
| `unittest discover -s tests` | 10/10 OK |
| Tag `v1.0-prereg` on `origin`, pointing at `d65a565` | confirmed |
| `git diff v1.0-prereg HEAD` on `splits/`, `src/`, `scripts/v10_build_human_paralogs.py` | empty |
| New-cohort count caches (`scratch/v10_cache/gse91064`, `gse115162`, `gse132007`) | all post-date the lock (earliest 22:39 UTC vs tag 21:32 UTC, 2026-12-11) |
| Offset and read-depth calibration | `DEV` genes only in all three cohorts |
| Training vs `VAULT_FINAL` paralog-family overlap | zero (yeast and human) |
| Bootstraps | paralog-family clustered throughout |
| Handoff numbers vs raw JSONs | match |
| Independent refit of `H_novel_primary` (EIF5A) | ρ = 0.3408, n = 1,191 (reported 0.3405, n = 1,187; the difference is the script's extra requirement that a motif also be present in the NT and 3-AT tables) |

### 2. `[BLOCKING]` steers

**A4-S1 `[BLOCKING]` — The "residue-margin-preserving" permutation is not margin-preserving.**
In `scripts/v10_conservation.py` (`motif_conservation_stats`, block 2a) a relabelled motif is kept only if it exists in the shared set; every other row is reassigned at random. Measured over 200 draws, only 7.0% (EIF5A) and 6.0% (DOHH) of motifs are actually relabelled, so `p_perm_aa_bijection_10k` is in effect a second unconstrained permutation. A true amino-acid relabelling null (one permutation of the 20 residues applied to the yeast side, statistic recomputed on the surviving overlap, 2,000 draws) has a null SD of about 0.147 and gives p ≈ 0.004 (EIF5A) and p ≈ 0.009 (DOHH), against the pre-registered p < 0.005 for both. My implementation loses overlap on each draw and is indicative only. `joint_H_novel_primary_PASS` is therefore not established. Required: reimplement a margin-preserving test that does what §5.3.1 specifies and report it; until then state that the unconstrained gate passes and the margin-preserving gate is unresolved.

**A4-S2 `[BLOCKING]` — The conservation is not at tripeptide level.**
The residualisation in block 2b shares one set of slot × residue coefficients across the (−2,−1,0) and (−3,−2,−1) windows, which are different ribosome positions, so position-specific single-residue effects remain in the "residual".

| Yeast `eIF5Ad` vs human | EIF5A KO | DOHH KO |
|---|---|---|
| Reported residualised ρ | 0.365 | 0.336 |
| Position-correct residualised ρ (window × slot × residue) | 0.230 | 0.115 |
| After also removing window × pair margins | 0.06 | −0.06 |
| (−2,−1,0) window only, raw ρ | 0.17 | 0.19 |
| (−3,−2,−1) window only, raw ρ | 0.58 | 0.51 |

The shared signal is carried by single-residue and pairwise terms upstream of the A-site. At the level of adjacent pair weights (row/column relabelling test on the 20 × 20 grids), only the (−2,−1) pair is clearly concordant (EIF5A ρ = 0.17, p = 0.0008; DOHH ρ = 0.12, p = 0.013); the (−1,0) pair is not (ρ ≈ 0.02–0.04). Required: remove "tripeptide stalling conservation" and "reveals" from the working title, outline §2.3 and the discussion bullet; describe the result as concordance of tripeptide-window total effects driven by lower-order terms; report per-window values.

**A4-S3 `[BLOCKING]` — The non-targeting baseline hides strong structure, so specificity is not established.**
Pooled ρ(yeast `eIF5Ad`, human `NT_g1 vs NT_g2`) is about −0.06 (−0.13 on the n = 618 motifs with ≥ 20 held-out sites in the NT contrast), but it is the sum of +0.45 in proline-containing motifs (n = 110) and −0.52 in motifs lacking P/G/D (n = 311). A null contrast has arbitrary sign, so the fair comparator is |ρ|, which reaches the headline magnitude. The KO correlation is itself highest (0.50, n = 516) in motifs lacking P/G/D, which is not where eIF5A dependence is expected. There is no orthogonal human perturbation control; the 3-AT control is on the yeast side only. Required: report stratified and absolute-value NT baselines alongside the pooled one, state the missing human control as a limitation, and do not describe the correlation as eIF5A-specific until this is resolved.
Supporting evidence worth reporting: the within-genotype contrast `EIF5A_g1 vs EIF5A_g2` correlates with yeast at ρ = −0.57 (−0.66 in proline-containing motifs), and yeast vs single-guide fits give 0.64–0.69 for g2 against 0.26–0.32 for g1, consistent with a stronger depletion phenotype in g2.

**A4-S4 `[BLOCKING]` — `H_novel_dohh` ρ = 0.93 is inflated by shared NT denominators.**
`EIF5A_KO_vs_NT` and `DOHH_KO_vs_NT` use the same `NT_g1`/`NT_g2` libraries as controls. Single-guide fits (fixed penalties 800/200, `min_tri2_count = 5`, no CV; indicative):

| Comparison | n motifs | ρ |
|---|---|---|
| Shared NT: EIF5A_g1/NT_g1 vs DOHH_g1/NT_g1 | 83 | 0.87 |
| Shared NT: EIF5A_g2/NT_g2 vs DOHH_g2/NT_g2 | 85 | 0.82 |
| Disjoint: EIF5A_g1/NT_g1 vs DOHH_g2/NT_g2 | 134 | 0.47 |
| Disjoint: EIF5A_g2/NT_g2 vs DOHH_g1/NT_g1 | 58 | 0.67 |
| Disjoint: EIF5A_g1/NT_g2 vs DOHH_g2/NT_g1 | 109 | 0.54 |
| Disjoint: EIF5A_g2/NT_g1 vs DOHH_g1/NT_g2 | 55 | 0.59 |
| Disjoint, same gene: EIF5A_g1/NT_g1 vs EIF5A_g2/NT_g2 | 98 | 0.47 |
| Disjoint, same gene: DOHH_g1/NT_g1 vs DOHH_g2/NT_g2 | 74 | 0.48 |

The pre-registered 0.30 threshold is still met on disjoint libraries, and EIF5A–DOHH agreement is as good as two guides against the same gene. Required: report the disjoint-library value; do not quote 0.93 without it.

**A4-S5 `[BLOCKING]` — Human Order-3 is not confirmed and the §5.2 negative-control clause is unscored.**
§5.2 requires same-genotype controls to "remain null or below negative-control bounds". The handoff scorecard gives no verdict on that clause.
- `NT_g1 vs NT_g2` is not null: O1 +2,668.48 [2,342.52, 3,010.57], O2 +179.62 [123.78, 234.18], O3 +7.66 [2.36, 13.18].
- `EIF5A_g1 vs EIF5A_g2` O3 (+97.55 [68.19, 126.31]) exceeds the KO contrast itself (+54.94 [25.73, 84.11]).
- `DOHH_KO_vs_NT` O3 spans zero (+26.86 [−4.17, 58.18]).
- Between-guide transfer O3 is mixed: +34.88, −14.93 [−58.63, 28.05], −54.53 [−93.05, −14.33], +10.27.
- O3 gain per 1,000 held-out sites: human EIF5A 0.84, human DOHH 0.45, 3-AT "Order-1 control" 1.39, 5PSeq `hyp2-3` 1.07, `GSE89704` 17.2.
- The §5.4 ratio gate (`o3_vs_o2 / o1_vs_null < 0.05`) does not discriminate: `GSE89704` (0.040) and human EIF5A (0.012) would pass it as "Order-1 controls" too.

The supportable human claim is Order-2 (9.8 nats per 1,000 sites against 3.6 in NT). Required: score the §5.2 control clause explicitly, restrict the human claim to Order-2, report per-site-normalised gains next to raw nats, and note the weakness of the ratio gate.

**A4-S6 `[BLOCKING]` — No "RiboTriad leads published comparators" claim.**
- RiboTriad receives a CV penalty grid (16 points; 48 in human) and is refit on 100% of training genes; every comparator has one fixed configuration and trains on 80%, with 20% used only for early stopping.
- `fit_gbdt_matched` has no gene intercept, contrary to §6 ("exact same training QLL objective"), so it must explain between-gene log-ratio variance with sequence features.
- `mlp_3seed`, `gbdt` and `ribo_dt_glm` fall below the linear `o1` model on 4 of 6 datasets (by 332 to 2,202 nats). The MLP is a superset of O1 + position and the GLM uses the same O1 + O2 features, so this indicates under-trained or mis-specified baselines. The GLM records no convergence status (`maxiter = 400`, fixed θ = 10, fixed ridge). GBDT hit its 420-iteration cap on both `GSE89704` datasets.
- "Riboformer" is a PyTorch reimplementation whose fidelity to the published code is unverified; on pooled and human cohorts its reference-profile input is replaced by a constant. In the two cross-replicate runs where it receives its real input, it loses once (`GSE89704`, −2,585 nats vs RiboTriad) and wins once (3-AT, +2,589 nats).
- The largest RiboTriad margins are on `GSE89704`, the non-confirmatory dataset on which the architecture was developed.
- The "xrep (WT1→rep2)" label is misleading in the RiboTriad column: RiboTriad trains and tests on the same replicate pair.

Required: describe these as untuned, from-scratch reimplemented baselines; either tune and repair them symmetrically (gene intercepts for GBDT, convergence checks, full-training refit) or drop the superiority language. "Ribo-DT-style" and "Riboformer-architecture" are the accurate names.

### 3. `[WORDING]` steers

**A4-S7 `[WORDING]` — Motif panel reporting.**
- Human P-P-P is 0.82 [0.31, 2.87] on 12 held-out sites: uninformative, not evidence of divergence between acute yeast depletion and chronic human KO.
- Of the five "representative conserved" motifs quoted in handoff §2.4, three human CIs include 1 (P-G-P [0.76, 3.58], P-G-Q [0.99, 5.05], D-D-P [0.40, 3.29]); P-D-I (0.94), P-G-E (1.07) and D-P-P (n = 0) are omitted. Quoting a subset without CIs is selection by held-out magnitude, which §3.3.2 prohibits.
- Report all 15 panel motifs with CIs. 8 of the 10 training-selected non-polyproline motifs do have human held-out CIs above 1 (mostly P-G-X), which is a fair positive result.
- The curated panel differs from §3.3.2 (G-D-L and R-E-K dropped; P-D-I, P-G-P, D-D-P and others added). Log as a deviation.

**A4-S8 `[WORDING]` — 5PSeq cohort (`GSE91064`).**
- The Pelechano-list AUROC (0.985–1.0) is circular: that list was derived from `GSE91064`. Label it an internal consistency check, as §4.3 already does for Schuller *in vivo* on `GSE89704`.
- `cross_replicate_transfer` is absent from the handoff: `hyp2-1` rep1+2 → rep3 gives O1 −185.20 [−240.59, −130.29], O2 +1.56 [−2.51, 5.54], O3 +2.06 [0.64, 3.50]; `hyp2-3` is null at every order.
- The `BY4741` null control has 44 evaluation genes and cannot support a "PASS".
- Deviance explained is 0.5% (`hyp2-1`) and 3.0% (`hyp2-3`); cross-assay concordance rests on 25–42 motifs.

**A4-S9 `[WORDING]` — Report O1 for replicate controls.**
`WT_CHXTIG_1 vs WT_CHXTIG_2` has O1 +906.76 [634.54, 1,233.78]; `WT_CHX_1 vs WT_CHX_2` has O1 +8,812.82 and O2 +901.43 (against +1,006.05 for the 3-AT contrast in that arm). A ΔLL above zero against the null is not perturbation-specific anywhere in this study; only the excess over replicate controls is interpretable.

**A4-S10 `[WORDING]` — Description of `H_novel`.**
The comparison is between shrunken effects fitted on training genes in each species, filtered by held-out occurrence counts, and the yeast side is `GSE89704`, which was unsealed under `v0.6`. Do not call the yeast vector "held-out". The amplitude-scaling explanation for the `H_novel_zeroshot` failure (−8,437 and −11,285 nats, worse than the null and worse than the 3-AT transfer) is an untested hypothesis and should be worded as one.

**A4-S11 `[WORDING]` — Provenance.**
All confirmatory analysis scripts post-date the lock and carry unregistered choices (periodicity cut-offs 0.42 human vs 0.50 yeast 3-AT, read-depth selection rules, 3-fold CV and fixed sparsity for controls and transfers). `verify_v10_audit4_parity.py` checks hard-coded hashes and handoff text, not the tag; result JSONs do not record the producing commit or script digest.

### 4. Auditor recomputation (method)

- Yeast reference refit through the repository's own `fit_yeast_gse89704_reference()` and human scores read from `results/v10_gse132007_confirmatory.json`; parity with the reported ρ confirmed before any further analysis.
- Per-window and stratified Spearman correlations on the script's shared-motif definition (≥ 20 held-out occurrences in both species).
- Residualisation by ordinary least squares on window × slot × residue indicators (rank 90 of 1,191 for EIF5A), and additionally on window × pair indicators (rank 775; low residual degrees of freedom, so the near-zero estimates are low-powered).
- Amino-acid relabelling null and pair-grid relabelling test as described in A4-S1 and A4-S2.
- Eight single-guide human fits for A4-S4 using `extract_paired_guide_dataset` with `min_tot_reads = 20`.

### 5. Position on the yeast–human finding

The direction agrees with the literature: Manjunath et al. (2019), the source of the human data, already report eIF5A-dependent pausing at PP and PG in human cells and call the role conserved, and Pelechano & Alepuz (2017) state that their motifs are conserved from yeast to humans. The qualitative conservation is therefore not new. What this work adds is a quantitative, model-based concordance (ρ ≈ 0.3) that extends to DOHH and tracks guide strength. It should be framed as confirmation and extension, at single-residue and pairwise level, with the specificity limitation in A4-S3 stated.
