# External Audit Archive — `RiboTriad` (Promoted from `weft-hillclimb` Track `05_weft_ribo`)

> Verbatim extraction of all 6 Claude Fable audit entries (`AUDIT 1` Pass 1–3, `AUDIT 2`, `AUDIT 3` Pre-Unseal, `AUDIT 3` Final) from `weft-hillclimb/docs/audit/AUDIT_LOG.md` at commit `9819ec3` (L2330-L2495, L2743-L2892, L3281-L3430, L3569-L3712, L4014-L4139, L4140-L4274).

---

## Track 05 (`05_weft_ribo`) — `AUDIT 1`, Pass 1 — 2026-12-06 — Verdict: **NO-GO on unsealing `VAL_DEV` for `AUDIT 2`**

- **Audited:** frozen `41508d6` (`v0.3`). Handoff: `HANDOFF_05_WEFT_RIBO_AUDIT_1.md`. Prior steers: none (first pass). Waivers in `AUDIT_STATE.md`: none.
- **Freeze integrity:** `git diff 41508d6 HEAD -- workspaces/05_weft_ribo docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_1.md` touches only the post-freeze `v0.4` script and JSON, `LAB_NOTEBOOK.md` and `STATUS.md`. All nine SHA256 digests in handoff §1 match the files on disk. `verify_handoff_parity.py` (SHA `0a37ce45…`, not locked in the handoff) returns 29/29.
- **Read-only.** No pipeline file was edited and no pipeline script was rerun. One auditor script lived outside the repo, ran with `PYTHONDONTWRITEBYTECODE=1`, imported the committed functions unchanged and wrote nothing (E1 below).
- **No sealed content was opened.** E1 used `DEV` ORF sequences only, through the committed loader; no footprint counts were read.

### Summary

The engineering is clean and the seal holds. The statistics do not yet support the claims.

| # | Finding | Steer |
|---|---|---|
| 1 | Three of the eight JSONs predate the engine they are attributed to. | `S1` |
| 2 | The calibrated test rejects on every real replicate null, and on the track's own Order-3 negative control. | `S2`, `S3` |
| 3 | Order-3 is not conditioned on full Order-2; the nuisance caps are saturated on yeast. | `S3` |
| 4 | The headline baseline is restricted to two adjacent pairs. On the same window, the MLP wins 5/5 folds. | `S4` |
| 5 | In *E. coli*, "non-adjacent" cannot be separated from one-codon misregistration. | `S5` |
| 6 | The Amari "double dissociation" shares sit on the sampling-noise floor of the table. | `S6` |
| 7 | Cross-batch replication exists only for the `v0.1` model against its own tier; `8/8` concordance is selected on pooled data. | `S7` |
| 8 | No `VAL_DEV` pre-registration exists. | `S8` |

### Vault seal — holds

- **Guard placement.** `load_dev_single_exon_orfs` (yeast) and `load_ecoli_dev_orfs` (*E. coli*) reject non-`DEV` IDs before any sequence or count is indexed. Every later script, including both calibrations, receives only the `DEV` list. No second loader exists in the frozen scripts.
- **Counts.** `2,983 / 6,008` yeast and `2,098 / 4,266` *E. coli* ORFs skipped. E1 re-ran the yeast loader and reproduced `2,983`.
- **Timing.** `SPLIT_PROTOCOL.md` was first committed at `aabd4ca` (2026-12-04 08:40 UTC). The first data file in `scratch/05_weft_ribo` is dated 11:34 the same day.
- **Fold hygiene.** Order-1 centring, `rho_hat`, harmonic tables, spike screening and the EB gate are all fitted on training genes only. Test-gene intercepts are profiled identically for every model. No leak found.
- **One wording point:** the seal is logical, not physical (`S13`).

### Auditor inspection E1 (read-only, `DEV` sequences only)

Question: what 3-way KL shares does a `61×61` P–A table give with no pausing signal at all? Method: the committed `exact_3way_amari_split`, the same `0.5` pseudocount, 30 draws per row.

| Table | `N` | `kl_total` | `G6` | `AA\|G6` | `syn\|AA` |
|---|---|---|---|---|---|
| All `DEV` interior sites, no selection | 1,341,544 | 0.0232 | 0.081 | 0.189 | **0.731** |
| Random real `DEV` sites | 5,964 | 0.163 | 0.017 | 0.122 | 0.861 |
| Independent row × col draw | 5,964 | 0.149 | 0.009 | 0.112 | 0.879 |
| **Reported: WT basal pause** | 5,964 | 0.217 | 0.066 | 0.203 | 0.731 |
| Random real `DEV` sites | 29,017 | 0.072 | 0.030 | 0.127 | 0.843 |
| Independent row × col draw | 29,017 | 0.053 | 0.007 | 0.097 | 0.896 |
| **Reported: eIF5A `dd` stall** | 29,017 | 0.126 | 0.102 | 0.382 | 0.515 |

The closed-form chain rule and the committed IPF agree to five decimals (`0.15755`, shares `0.018 / 0.118 / 0.864`).

### Steers

- **[T05-S1] [BLOCKING] Three JSONs were not produced by the locked engine.**
  - `ribo_v02_harmonic_skat_gate.py` was changed in `9bdbe23` (2026-12-05 18:40): the Ledoit–Wolf-style `Sig_reg` was added inside `eval_harmonic_and_bperp_skat`. Both `scan_o2_harmonic_skat` and `test_o3_triad_harmonic_skat` call it.
  - `v02_ribo_harmonic_skat_gate.json`, `v02_ribo_yeast_dev.json` and `v02_ribo_ecoli_antibiotics_dev.json` were last committed in `f45801f` (17:53) and have not changed since. The gate JSON still holds the pre-fix `pure_null_o3.qb_harm64 = 0.25`.
  - `lw_alpha = clip(d / (2·g_eff), 0, 0.35)` is never zero, so every `t_harm` and `p_harm` in those files would change on a rerun. That covers the yeast headline (`526.33`, `408.13`, `17/21`), the yeast replicate null (`106.4`, `88.14`), and all CHL/LZD/ERY/TEL Harmonic statistics. TEL `p = 0.0199` and LZD `p = 0.0066` are close enough to flip. SKAT and CV numbers are unaffected.
  - The handoff states "all 8 JSON artifacts regenerated by committed scripts" and mixes pre-fix statistics (yeast, antibiotics) with post-fix ones (`Δefp`) in one ledger.
  - The Order-2 `Harm16` scan has never been calibrated under the locked engine. Its only null is the pre-fix `2/20 = 0.10`.
  - **Required:** rerun the three scripts at the frozen engine; write the engine SHA256 into every JSON; make `verify_handoff_parity.py` check it; add an `n ≥ 200` Order-2 null under the locked engine.
- **[T05-S2] [BLOCKING] The test rejects on every real replicate null.**

  | Replicate null (WT rep1 vs rep2) | O2 `Harm16` sig | O2 `SKAT1` sig | O3 `Harm64` p | O3 `SKAT1` p |
  |---|---|---|---|---|
  | Yeast `GSE89704`, `v0.1` `G6` scan | `10/21` | — | — | — |
  | Yeast `GSE89704`, `v0.2` | `8/21` | `7/21` | `0.0266` | `0.0332` |
  | *E. coli* `Δefp` MOPS | `9/21` | `6/21` | `0.0033` | `0.0100` |
  | *E. coli* `Δefp` LB | `5/21` | `8/21` | `0.0399` | `0.3488` |

  - In the `v0.1` JSON the full method rejects more pairs than the "oracle-fail" naive method on the same null (`10/21`, `max_T = 117.1` vs `2/21`, `max_T = 60.3`).
  - `Δefp` MOPS vs WT gives `9/21` `Harm16`, the same count as its own replicate null.
  - The gene-clustered bootstrap treats the libraries as fixed. It answers "do these libraries differ", not "does the treatment act". The bias that cancels is only the part shared by both libraries; the nulls measure the part that does not.
  - CHL, LZD, ERY and TEL are one treated library against one control. CHL and LZD share a control, as do ERY and TEL. No replicate null can exist for them. ERY `Harm64 = 104.3` and TEL `86.8` sit inside or just above the replicate-null range (`81–102`).
  - The handoff reports the null `T` values and omits their rejection counts and p-values. Limitation 1 concedes "non-zero drift" and then rests the discovery claims on `S7`'s evidence.
  - **Required:**
    1. An inferential procedure whose replicate nulls pass, with the batch as the unit of replication; or withdrawal of every single-p discovery claim.
    2. The full CV ladder run on each replicate-null contrast (WT1 vs WT2, d1 vs d2, and the swapped-label contrast d1+WT2 vs WT1+d2), reported beside the real `ΔLL`.
    3. Unreplicated cohorts reported as descriptive only, with no p-values.
- **[T05-S3] [BLOCKING] Order-3 is not conditioned on full Order-2.**
  - **Test.** `test_o3_triad_harmonic_skat` keeps at most 40 screened AA-pair cells per face. Yeast `n_nuis_cols = 588 = 420 + 48 + 120`: all three faces hit the cap. Order-2 `SKAT1` on those faces is `122,589` to `387,413`, so far more than 40 cells are non-null. Tripeptide cells are not projected against the remaining face cells.
  - **CV.** The spike caps saturate in every yeast fold (`n_v2_spikes_adj_na_o3 = [80, 80, 80]`). The `(-2,0)` face shares one 80-cell budget with 18 other pairs. Tripeptide spikes on `(-2,-1,0)` are free to absorb what was dropped.
  - **The leakage null does not cover this.** It plants one smooth and one sharp Order-2 term, well under the cap.
  - **The test does not discriminate.** `Harm64` rejects in all seven cohorts, in all three replicate nulls, and on LZD (`93.11`, `p = 0.0066`; `SKAT1 p = 0.0033`), which the handoff calls "an honest Order-2-only" negative control with `0/5` positive folds.
  - **Significance without prediction.** ERY (`p = 0.0033`) and TEL (`p = 0.0199`) are reported as Order-3 findings while their held-out Order-3 `ΔLL` is `−28.93` (`0/5`) and `−35.55` (`1/5`).
  - **Required:** condition on every active AA-pair cell of the three faces, in the test and in CV; a leakage null with dense Order-2 matched to the real `SKAT1` magnitudes; Order-3 claims only where held-out `ΔLL > 0` over that dense baseline and the effect replicates across batches.
- **[T05-S4] [BLOCKING] The headline baseline cannot see the positions where the gain is.**
  - `O1 + iXnos-Adj` holds two adjacent AA pairs plus screened adjacent codon pairs. On that tier it beats WEFT's own adjacent tier: yeast `+8,676` vs `+6,388`; CHL `+803` vs `+550`.
  - The whole `+6,700.68` therefore comes from the 19 pairs the baseline is forbidden to use. `35/35` measures window size, not model structure.
  - On the same `-6..0` window, `MLP(128,64)` wins `5/5` folds (`+754.05`) with AA-only inputs and one clipped Newton step. `HistGBDT(d6)` wins fold 0. Neither comparator was tuned or run on any *E. coli* cohort.
  - The "`99.09%` of the nonlinear ceiling" is not a ceiling: the MLP exceeds it (`16,130.99 > 15,518.49`), and in fold 0 adding the GBDT lowers the score (`−4.45`).
  - **Required:** a dense ridge model over all 21 AA pairs, same window and same `fit_eval`, in every cohort; GBDT and MLP fitted on the logistic loss with a declared tuning budget, in every cohort; the headline restated against the best same-window comparator.
- **[T05-S5] [BLOCKING] *E. coli* position labels are not identified to one codon.**
  - Frame periodicity is `0.46` (CHL/LZD), `0.44–0.45` (`Δefp`) and `0.343` (ERY/TEL). Chance is `0.333`.
  - `GSE61619` is a center-weighted track: each read is spread over many nucleotides, so one event appears at several neighbouring codons.
  - The CHL shift check moves the top pair from `(-2,0)` to `(-3,-1)` with a 1–2 nt shift. The TEL "`R-R` ruler at `(-2,0)`, `(-3,-1)`, `(-4,-2)`" is what one smeared motif would produce.
  - The builder's own `v0.4` notebook entry shows the mechanism on yeast disomes: a one-codon offset collapses the gain over `iXnos-Adj` to `+7.85` (`2/5` folds), because non-adjacent pairs become adjacent.
  - **Required:** `ΔLL` against the `S4` dense baseline at offsets of −1, 0 and +1 codon, for every *E. coli* cohort; position-specific claims restricted to yeast RNase I unless they survive; otherwise *E. coli* results stated at window level and held out of the `AUDIT 2` confirmatory set.
- **[T05-S6] [BLOCKING] The Amari "2×2 double dissociation" is not supported.**
  - The reported shares are plug-in KL on sparse tables: `3,721` cells for `5,964` sites, with `1,860` pseudocounts. E1 shows the noise floor alone gives `syn|AA ≈ 0.86` at either `N`.
  - The WT figure, `0.731`, equals the share in the unselected `DEV` background (`0.7305`). It says nothing specific about pausing.
  - Subtracting the random-site floor, the excess KL is mostly `G6 + AA` in both conditions (about 66% for WT, about 92% for `dd`). That is an auditor estimate, not a matched null: it shows the raw shares cannot be read.
  - Sites are selected by a binomial z-score that favours deep, highly expressed genes. Pooling genes with different codon bias creates `syn|AA` dependence by itself.
  - Motif half: the Gamble pairs give `dd = −3.42`, a significant effect, not an absence. The contrast is not within-AA-pair, so "synonymous decoding" is not isolated. `CGA-CGA` has `n = 1`. `Pro-Pro-Gly` is `−4.31` and `Pro-Pro-Asp` `−1.67` in `dd`.
  - Gate B item (2) in the brief, the 21-nt vs 28-nt dissociation (`GSE115162`), was never run. The notebook records Gate B as passed.
  - **Required:** withdraw the claim, or replace it with a tiered held-out `ΔLL` partition (`G6`, `AA|G6`, `syn|AA`) inside the `dd` model with a gene-stratified matched-site null, and run the 21-vs-28 gate or amend the brief.
- **[T05-S7] [BLOCKING] Cross-batch evidence does not cover the frozen candidate.**
  - `v01_ribo_gateB_crossbatch.json` tests the `v0.1` sparse-EB model against its own screened adjacent tier. No `B1↔B2` run exists for `v0.3`, `iXnos-Adj`, `HistGBDT` or `MLP`.
  - Order-3 replication is asymmetric: `+382.16` (`B1→B2`, 69 cells) vs `+69.68` (`B2→B1`, 12 cells).
  - The `8/8` concordance takes the top eight cells from the pooled `B1 + B2` scan and then tests each batch on the same sites. Selection on the pooled statistic favours agreement. Handoff limitation 1 makes this the anchor for discovery claims.
  - **Required:** the `B1↔B2` unseen-gene ladder for `v0.3` and every `S4` comparator; cells discovered in one batch and validated in the other, with the replication rate and the cross-batch z correlation over all active cells.
- **[T05-S8] [BLOCKING] No `VAL_DEV` pre-registration exists.**
  - The handoff names no claim, metric, threshold or cohort for `AUDIT 2`.
  - Every hyperparameter was chosen on the same `DEV` folds that report the result: z thresholds, ridge scales, caps, the `86.6` gate, the `lw_alpha` constants.
  - Paralogs are hashed independently. Near-identical ORFs can sit on both sides of the seal and of the CV folds, and the top 50 genes carry `52.6%` of reads. Multi-mapped reads would make such sites non-independent.
  - `AUDIT_STATE.md` still lists Track 05 as `TOY_GATE — QUEUED`, `v0.0`.
  - **Required:** a committed pre-registration naming the confirmatory claims, the comparator, the pass thresholds and the frozen hyperparameters; a paralog rule for `VAL_DEV`, built from annotation or sequence only and explicitly authorised by O.J.R. because it touches sealed ORF sequences; an updated state row.
- **[T05-S9] [WORDING] Non-commutativity is overstated.**
  - For a single `61×61` table, nested IPF and plain coarsening are the same thing: the split is the chain rule of mutual information. The gate JSON shows it (`naive_noncommutativity_err_*` between `6e-18` and `2e-16` in all four scenarios), and E1 confirms it.
  - Brief §1A ("marginalization and discrete IPF do not commute") and the gate docstring ("naive separate coarsened IPF fails Pythagorean additivity") are wrong for the setting used on real data.
  - `true_nested_61_dd_kl = −7.59e-19` cannot fail: the table was built inside the no-3-way family. `pyth_err ≈ 1e-17` and `0.0` are float precision on an identity.
  - What is true: a coarsened `2×6×6` table can show a 3-way term the `2×61×61` table lacks. State that, and note that the `v0.1` `G6` scan adjusts only AA-level Order-1 effects.
- **[T05-S10] [WORDING] "Cancels every bias identically"** holds only for bias shared by the paired libraries. Brief §1B, the handoff and the notebook must say so and cite the `S2` nulls.
- **[T05-S11] [WORDING] Synthetic calibration claims exceed their sample size.**
  - `0/25` has a 95% upper bound of `0.137`; `3/50` of `0.165`. `QB+site = 2/25` is not distinguishable from `QB+gene = 0/25`.
  - `B^perp` SKAT has no oracle-fail: the naive version scores `oracle_skat = 0.0` on the null. The handoff quotes only the Harmonic oracle-fail. Add a null on which a naive SKAT fails.
  - Omitted from the handoff: Order-3 spike power `spike_skat1 = 0.35` (top-1 recovery `0.45`) and adjacent-pair power `0.40`.
  - The `Sig_reg` rule is a fixed shrink toward the diagonal chosen after the `0.25` failure, not a Ledoit–Wolf estimator. Credit: it was checked on fresh seeds (`15000+`, `16000+`).
- **[T05-S12] [WORDING] The cross-kingdom transfer section reports the favourable half.**
  - The orthologous pair shows no transfer: yeast eIF5A vs `Δefp` `r = +0.063` (`p = 0.67`) in MOPS and `+0.149` (`p = 0.31`) in LB.
  - Order-3 zero-shot is negative for that pair in all four directions (`−2.70`, `−5.62`, `−1.14`, `−4.20`). The handoff omits these.
  - TEL `p = 0.0166` is one of twelve uncorrected correlations over non-independent coefficients.
  - Positive Z is read as "transfer" and negative Z as "flips sign"; either outcome confirms the story. No null transfer was run (for example a replicate-null profile as source).
  - Reword as exploratory or add that null.
- **[T05-S13] [WORDING] Further claim discipline.**
  - "`35/35` folds": folds share training data, two cohort pairs share a control, and the baseline is `S4`'s. Do not present it as 35 trials.
  - "`iXnos-Adj`": rename; it is a two-pair ridge model, not iXnos.
  - "within `4.7%` of the MLP": state that the MLP wins `5/5`.
  - "physically sealed": whole-genome count arrays are loaded and the RPM quantum is taken over all positions; the guard prevents indexing. Say "logically sealed by first-line guard".
  - "`29/29` parity": it checks handoff text against JSON, not JSON against scripts (`S1`).
  - The `Δefp` scans are pooled, although the `v0.3` docstring says batch-stratified.
  - The `v0.3` EB gate changes only LZD; ERY and TEL keep their negative Order-3 `ΔLL`.

### What holds

- The vault seal, the split timing and the fold hygiene (above).
- The yeast A-site calibration: 3′-end tracks, onset at `+15`, `delta = +12`, stop cliff `1,837 → 126`.
- The conditional-binomial algebra for shared bias, the Schur-complement fit, and the sign-flip bootstrap as an exact test under gene-score symmetry.
- The unseen-gene CV design, and the `B1→B2` / `B2→B1` half-split design of the `v0.1` cross-batch run.
- A real, large same-window predictive signal on yeast: every same-window model (`v0.1`, GBDT, `v0.3`, MLP) gains `+13,000` to `+16,100` over Order-1 on unseen genes.
- The handoff's own disclosure of the MLP gap and of LZD.

### Scope

- **Read in full:** the handoff; `tracks/05_weft_ribo.md`; `SPLIT_PROTOCOL.md`; `LAB_NOTEBOOK.md`; `STATUS.md`; all nine named scripts; `v01_ribo_gate.json`, `v01_ribo_gateB_yeast_dev.json`, `v01_ribo_gateB_crossbatch.json`, `v02_ribo_harmonic_skat_gate.json`, `v02_ribo_yeast_dev.json`, `v03_ribo_stones_throw.json`.
- **Read in part:** `v02_ribo_ecoli_antibiotics_dev.json` and `v03_ribo_audit1_polish.json` (all summaries, folds, nulls, calibrations and tests; not every motif list); `docs/META_PLAN.md` (lines 62–89 only); the Track 05 row of `AUDIT_STATE.md`; the head and tail of `AUDIT_LOG.md`; git history of the workspace.
- **Not read:** `ribo_v04_disome_discovery_dev.py` and its JSON (post-freeze, out of scope; one grep confirmed it uses the `DEV` loader); the `tier2_lab/05_weft_ribo` copies; `README.md`; `docs/DEV_INSIGHTS.md`; `docs/CROSS_FEED_NOTES.md`; `AGENTS.md`; `TRIAGE.md`; the raw GEO tars and annotation files directly.
- **Not done:** any rerun of a pipeline script. `S1` rests on commit history and the engine diff, not on a recomputed statistic.
- **Recalled from memory, to be treated as inference:** that iXnos uses a window of roughly −5..+4 codons; that the `GSE61619` center-weighting follows the usual trim-and-spread convention; that the paired GSM accessions reflect two independent yeast batches; that yeast carries highly expressed near-identical single-exon paralogs; and the expected eIF5A-dependent motif list.

### Go / No-Go

**NO-GO on unsealing `VAL_DEV` for `AUDIT 2`.** Gating items: `S1`–`S8`.

Unsealing now would spend a holdout on statistics that the locked code no longer reproduces, tested by a procedure that rejects its own replicate nulls, against a baseline that is not the right comparator.

A narrower candidate looks reachable without spending any holdout: the yeast unseen-gene `ΔLL` of the frozen model against a dense same-window pairwise baseline, replicated `B1↔B2`. Order-3, the *E. coli* position claims, the cross-kingdom transfer and the Amari dissociation are not ready to be confirmatory claims.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*


---

## Track 05 (`05_weft_ribo`) — `AUDIT 1`, Pass 2 — 2026-12-06 — Verdict: **NO-GO on unsealing paralog-purged `VAL_DEV` for `AUDIT 2`** (narrow; gating `T05-S14`, `T05-S15`, `T05-S16`)

- **Audited:** commit `afb9e6e` (`WEFT-Ribo v0.5`), which is `HEAD`. Handoff: `HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS2.md`. All 14 SHA256 digests in handoff §1 match the files on disk; the engine is `0987c5dc…2662c1`.
- **Prior steers:** `T05-S1`–`T05-S13` (Pass 1). Waivers recorded in the Track 05 row of `AUDIT_STATE.md`: `[WAIVED — O.J.R.]` on the `S4`/`S5` GBDT/MLP and offset sweeps for the excluded *E. coli* cohorts, and on the `S6` 21-vs-28-nt `GSE115162` item. I did not re-litigate them. They were entered in the builder's commit `afb9e6e`; O.J.R. should confirm the row says what was decided.
- **Read-only.** No pipeline file was edited and no builder script was rerun except `verify_handoff_parity.py`, which only reads. Auditor scripts lived outside the repo, ran with `PYTHONDONTWRITEBYTECODE=1`, imported the committed functions unchanged, and wrote nothing into the repo. `git status` is unchanged after the run.
- **No sealed content was opened.** Auditor experiments used synthetic cohorts (E2) and `DEV` ORFs through the builder's guarded loader (E3, E4; `sealed_skipped == 2,983` asserted). I did not parse `VAL_DEV`/`VAULT_FINAL` sequences myself.

### Summary

This is a real remediation. Eleven of the thirteen Pass-1 steers are closed, the engine is locked and calibrated, the single-library p-values are withdrawn, the scope is narrowed to one cohort, and the handoff discloses that `v0.3` loses to a dense pairwise ridge. The cross-batch design in Part D is the right experiment and it is run properly.

Three things still stop the unseal. All three are `DEV`-only work.

1. **A trivial tripeptide ridge beats the candidate (`S14`).** The whole margin of `v0.5 Full` over `Dense_All21_AA_Ridge` is its Order-3 block on `(-2,-1,0)`. No comparator in the ladder has a tripeptide term. I added the plain one: every active `(-2,-1,0)` amino-acid triple as a ridge indicator on top of `Dense21`. It gains +1,367.58 to +2,074.02 over `Dense21` on the builder's own folds (5/5 at every ridge tried), against +1,191.90 for `v0.5 Full`. As pre-registered, `P1` would confirm a win over a ladder that omits the obvious baseline.
2. **The nonlinear comparators are picked at the edge of a 2×2 grid (`S15`).** The MLP takes the largest width in 14/15 folds and the GBDT the largest depth in 15/15. The MLP also sits about 2,170 ΔLL below the tripeptide ridge although it can represent it.
3. **The pre-registration cannot be executed as written (`S16`).** There is no `VAL_DEV` runner, `S1` and `S2` do not define their statistics, the `d1 vs d2` control is left out, and there are no seeds.

What survives, and is stronger than at Pass 1: an Order-3 signal at the E-P-A triad that is predictive on unseen gene families and across independent batches, above a full all-21-pair Order-2 model. That is the claim worth taking to `VAL_DEV`, once it is stated against the right baseline.

### Prior-steer verification

| Steer | Status | Basis |
|---|---|---|
| `T05-S1` `[BLOCKING]` | **RESOLVED** | `engine_sha256` in all 7 post-engine JSONs equals the SHA256 of `ribo_v02_harmonic_skat_gate.py` on disk. File times are consistent: engine 15:02, then each JSON in sequence to 18:38. I ran `verify_handoff_parity.py`: 42/42. `n = 200` O2 null: `Harm16` 9/200, `SKAT1` 5/200, `Omnibus` 6/200. My fresh-seed repeat (E2) gives 5/200, 5/200, 5/200. |
| `T05-S2` `[BLOCKING]` | **RESOLVED by withdrawal** | Single-library p-values are out of the confirmatory scope; inference rests on held-out ΔLL and `B1↔B2`. Part B gives the null ladder. Residue → `S16c`, `S17`. |
| `T05-S3` `[BLOCKING]` | **RESOLVED for conditioning**; the test stays non-evidential → `S17` | `test_o3_triad_uncapped_o2` conditions on every active face cell (`n_nuis_cols = 1,616`, faces 398/399/399; tested triples need `cnt ≥ 20`, so every face of a tested cell is in the nuisance set). In CV, Order-3 sits above the full all-21 dense O2 fit: +1,034.44 (5/5), +546.55 and +338.91 cross-batch (5/5 each). The uncapped test still rejects on real nulls (Part C). |
| `T05-S4` `[BLOCKING]` | **PARTIALLY RESOLVED → `S14`, `S15`** | `Dense_All21_AA_Ridge` is in, inner-tuned on paralog-grouped validation, interior at 200 in 15/15 folds, and the `v0.3` loss (−3,037.93, 0/5) is disclosed. Tripeptide baseline missing; GBDT/MLP at the grid edge. *E. coli* part `[WAIVED — O.J.R.]`. |
| `T05-S5` `[BLOCKING]` | **CLOSED by exclusion** | All six *E. coli* cohorts are out of `AUDIT 2`; sweeps `[WAIVED — O.J.R.]`. |
| `T05-S6` `[BLOCKING]` | **CLOSED by withdrawal** | The plug-in Amari 2×2 claim is withdrawn; Part E is labelled descriptive. 21-vs-28-nt `[WAIVED — O.J.R.]`. |
| `T05-S7` `[BLOCKING]` | **RESOLVED** | Part D.1 runs the whole ladder `B1→B2` and `B2→B1` with train and test disjoint in both gene family and library. Part D.2 fits each batch separately. Residue on how `S1` reuses it → `S16b`. |
| `T05-S8` `[BLOCKING]` | **PARTIALLY RESOLVED → `S16`** | `VAL_DEV_PREREGISTRATION.md` is committed before any unseal, hyperparameters are listed, the paralog map exists, and the `AUDIT_STATE.md` row is current. The pre-registration is not yet executable. |
| `T05-S9` `[WORDING]` | **RESOLVED** | Handoff §3B separates the single-table chain rule from the paired-`dd` case. |
| `T05-S10` `[WORDING]` | **RESOLVED** | "Cancels bias only when shared across paired libraries" is now the stated scope. |
| `T05-S11` `[WORDING]` | **RESOLVED for O2 `SKAT`**; residue → `S18` | Fisher oracle-fail 30/30 against method 2/30 and 0/30; CIs and the 0.40 / 0.50 powers are stated. |
| `T05-S12` `[WORDING]` | **RESOLVED** | `r = +0.063` / `+0.149` and the four negative O3 zero-shot Z values are in §3C. |
| `T05-S13` `[WORDING]` | **RESOLVED**, residue → `S20` | `Two_Pair_Adj_Ridge` rename, "logically sealed", `Δefp` docstring, 35/35 dropped, EB gate note. |

### Vault seal — holds

- `ribo_v05_yeast_pass2.py` loads only through `load_dev_single_exon_orfs` and asserts `sealed_skipped == 2,983`. The four JSON counts (6,008 / 3,025 / 2,983 / 2,806) agree with Pass 1.
- `ribo_v05_yeast_paralogs.py` opens `sacCer3.fna.gz` and `sacCer3.gff.gz` only. It contains no tarball or wig path. It does read `VAL_DEV` and `VAULT_FINAL` ORF sequences, which is the sequence-only access Pass 1 said needed O.J.R.'s authorisation; the script, the JSON and the handoff all record that authorisation.
- No script in the workspace can load `VAL_DEV` footprints. That is the seal holding, and also `S16a`.
- Every CV in `v05_ribo_yeast_pass2.json` is grouped by paralog family with an in-code overlap assertion. All 1,983 `DEV` gene names resolve in the paralog map (E3), so the name fallback in `make_paralog_5fold_split` is never taken.
- I found no train/test leakage in `run_cv_fold`: Order-1 and pair vocabularies, harmonic tables, QB `rho_hat`, screening and the inner validation split are all computed on training rows.

### Auditor inspections

Scripts in the session scratchpad, outside the repo. E3 and E4 use `DEV` only.

**E2 — fresh-seed O2 pure null, locked engine.** The builder's notebook records that the first `n = 200` run gave 19/200 (`Harm16`) and 0/200 (`SKAT1`), that the engine was then changed (HC2 leverage, `Z_nuis` re-projection, `disp_scale` floor 0.5 → 0.1), and that the committed 9/200 and 5/200 come from the same seeds. With disjoint seeds (`910000+r` / `920000+r`, same call otherwise): `Harm16` 5/200, `SKAT1` 5/200, `Omnibus` 5/200 (0.025, exact 95% CI [0.008, 0.057]). Calibrated, slightly conservative. The calibration is not an artefact of tuning on the panel.

**E3 — `DEV` 5-fold, the builder's paralog split, pooled `eIF5Ad vs WT`.** Reproduces the builder's per-fold `rho_hat` and `dense21_cols` exactly.

| Model (cold start, `max_iter = 3000`) | Fold 0 | Fold 1 | Fold 2 | Fold 3 | Fold 4 | Total |
|---|---|---|---|---|---|---|
| `Dense21` vs `O1`, `max_iter = 150` (builder's cap; `success = False` in 5/5) | 3,619.39 | 3,712.49 | 3,651.54 | 3,625.31 | 3,668.18 | 18,276.91 |
| `Dense21` vs `O1`, converged (1,255–2,148 iterations) | 3,621.80 | 3,719.12 | 3,656.55 | 3,629.08 | 3,670.44 | 18,296.99 |
| `Dense21 + DenseTri(-2,-1,0)` over `Dense21`, ridge 400 | 173.88 | 184.23 | 173.94 | 178.17 | 185.29 | 895.51 |
| … ridge 200 | 265.39 | 281.51 | 264.41 | 273.37 | 282.90 | 1,367.58 |
| … ridge 100 | 351.87 | 374.72 | 348.41 | 365.88 | 375.86 | 1,816.74 |
| … ridge 50 | 399.82 | 429.60 | 392.34 | 422.33 | 429.93 | 2,074.02 |
| Builder: `Uncapped_O2_Plus_O3` over `Dense21+Syn` | 195.45 | 236.22 | 189.37 | 182.76 | 230.64 | 1,034.44 |
| Builder: `v0.5 Full` over `Dense21` | 213.03 | 264.25 | 229.09 | 219.09 | 266.44 | 1,191.90 |

`DenseTri` is 3,205–3,257 indicator columns: every `(-2,-1,0)` amino-acid triple with `cnt ≥ 15` in the training folds, one reference dropped, one ridge value. Nothing else.

- *Convergence:* the builder's `Dense21` fit stops at the iteration cap in every fold, but converging it moves held-out ΔLL by 2 to 7 per fold (+20 in total). The comparison is not driven by optimisation budget. That concern is closed.
- *Tripeptide baseline:* at ridge 200, 100 and 50 the plain tripeptide ridge beats the builder's Order-3 block in every fold, and beats the full `v0.5` margin over `Dense21` in every fold. Against `O1`, `Dense21 + DenseTri` reaches about 19,665 / 20,114 / 20,371 at ridge 200 / 100 / 50, against 19,508.05 for `v0.5 Full`.
- *Limits of E3:* the gain is still rising at ridge 50, so the grid has no interior optimum and the best value is not established. I did not tune the ridge on inner validation. The totals come from my cold-start fits, the builder's from warm-started ones, so cross-pipeline differences of a few tens of ΔLL are noise (my `Dense21` total is 19 below the builder's). I ran the pooled contrast only, not `B1↔B2`, and no null contrasts. The 5-fold totals carry no uncertainty estimate.

**E4 — what the paralog rule leaves split, inside `DEV`.** Rules B and C need exact shared nucleotide k-mers (28 nt; codon-aligned 15 nt). Rule A adds 15 edges. Among the 2,806 `DEV` ORFs I counted pairs by shared amino-acid 7-mers (the model's window), containment relative to the shorter protein:

| AA 7-mer containment | Pairs in the same family | Pairs split across families | Genes in split pairs |
|---|---|---|---|
| ≥ 0.10 | 288 | 78 | 128 |
| ≥ 0.20 | 246 | 29 | 48 |
| ≥ 0.40 | 239 | 7 | 12 |

Split pairs include `SSA3`/`SSA4` (0.56), `PRS4`/`PRS2` (0.52), `SSA1`/`SSA4`, `YPT31`/`YPT32`, `THI20`/`THI21`, `ITR1`/`ITR2`, `ADE16`/`ADE17`. The rule removes read multi-mapping. It does not remove protein-level homology. The same proportion presumably holds between `DEV` and `VAL_DEV`, which I did not check because that needs sealed-split sequences.

### Steers

**`T05-S14` `[BLOCKING]` — The comparator ladder has no tripeptide baseline, and the plain one beats `v0.5 Full`.**
Evidence: E3. `v0.5 Full − Dense21 = +1,191.90`; of that, `Hybrid − Dense21+Syn = +201.52` and the Order-3 block (`Harm64` at ridge 140 plus at most 80 screened `B^perp` spikes) carries the rest. `Dense21 + DenseTri` gains +1,367.58 / +1,816.74 / +2,074.02 at ridge 200 / 100 / 50, 5/5 folds each. `P1` and `P3` compare the candidate only with models that have no explicit term at the order where the candidate's whole margin lives.
Required before unseal:
1. Add `Dense21 + DenseTri(-2,-1,0)_AA_Ridge` to `run_cv_fold`, with the tripeptide ridge tuned on the same inner paralog-family validation split and the grid extended until the optimum is interior (E3 says below 50).
2. Report it in Part A, in both directions of Part D.1, and on the three Part B null contrasts.
3. Add it to `P1` and `P3` as a named comparator with its own threshold and bootstrap CI, or withdraw the method-superiority reading of `P1` and state `P2` as the primary claim ("Order-3 at E-P-A improves held-out ΔLL above full all-21 Order-2"), tested with whichever Order-3 parameterisation wins on `DEV`.
4. If the candidate is changed in response, it is a new version: refreeze, regenerate, and report the old `v0.5` numbers beside it.

**`T05-S15` `[BLOCKING]` — `LogLoss_MLP` and `LogLoss_GBDT` are selected at the boundary of a 2×2 grid.**
Evidence: `tuned_mlp_cfg` is `(256, 128)`, the largest width offered, in 14 of 15 folds (Part A 5/5, `B1→B2` 4/5, `B2→B1` 5/5). `tuned_gbdt_cfg` has `max_depth = 6`, the largest offered, in 15/15, with `l2 = 5.0`, the smallest offered, in 9/15. Trees per round (60), rounds (4), learning rate and MLP epochs are not tuned. `fit_eval_logloss_mlp` early-stops on a random 10% of training *sites*, so validation shares genes with training and cannot see gene-level overfitting. The MLP totals 18,199.33, below `Dense21` (18,316.16) and about 2,170 below the E3 tripeptide ridge at ridge 50, although a 256-wide network on one-hot amino acids can represent both. The handoff's own standard for the ridge comparator is an interior optimum; the nonlinear comparators do not meet it. `P1` passes on a margin of +100 over the MLP.
Required before unseal: extend each grid until the selected configuration is interior on inner paralog-family validation (MLP width, weight decay, epochs; GBDT depth, rounds or trees, `l2`); early-stop the MLP on held-out families; save the inner-validation score of every configuration in the JSON; freeze the winners in the pre-registration. If a tuned comparator overtakes the candidate on `DEV`, say so.

**`T05-S16` `[BLOCKING]` — `VAL_DEV_PREREGISTRATION.md` is not executable as written.**
- **a. No runner.** No committed script fits on all of `DEV` and scores `VAL_DEV`. `run_cv_fold` is a fold evaluator and the only loader is `DEV`-only. Required: a SHA-pinned one-shot runner whose loader admits exactly `split == "VAL_DEV"` (and the purge flag for the primary set), never `VAULT_FINAL`; a dry run on `DEV` with one family-fold standing in for `VAL_DEV`, committed with its output; the handoff names the runner's digest.
- **b. `S1` is undefined across disjoint genes.** Part D.2 compares cell z-scores from two libraries over the *same* sites. `S1` asks for `DEV` against `VAL_DEV`, which share no genes, and does not say how the `VAL_DEV` residual is formed (refit, or `DEV` offsets with profiled intercepts) or which z it is. The 0.60 / 0.50 bars were read off the same-site `B1↔B2` values (0.7619 / 0.6778), which are a different quantity. Required: define it in code inside the runner, and report the exact statistic on `DEV` (one family-fold against the rest) so the bar is set from the thing it gates.
- **c. `S2` omits the control that is not null, and does not say what is fitted.** On `DEV`, `d1 vs d2` gives `v0.5 Full = +1,161.62` (5/5) and `Dense21 = +1,348.77` (5/5); `S2` lists only `WT1 vs WT2` and the swapped contrast. State whether each control is fitted on the `DEV` control contrast and scored on `VAL_DEV`. Add `d1 vs d2` with a bar. Add the control that actually bears on `P1`/`P2`: the *increment* of the candidate over `Dense21` on each null contrast. On `DEV` that increment is −158.44, −187.15 and +32.29 against +1,191.90 on the real contrast, which is the best negative control in the packet and is not pre-registered.
- **d. Bootstrap.** Unit (resample paralog families, not ORFs: 23 `VAL_DEV` ORFs in multigene families survive the purge), interval type, seed, and the fact that only test genes are resampled.
- **e. Stochastic comparators.** No seed or seed-averaging rule for the MLP or GBDT, and no record of the interpreter or the TensorFlow / scikit-learn versions that produced the frozen numbers. I could not find a TensorFlow install in the three environments I tried (`chimera`, `bench`, `spliceai`), so I did not reproduce any MLP number.
- **f. Purge definition.** E4. Either add a protein-level rule (sequence-only, so it needs O.J.R.'s authorisation again, and it changes the `DEV` family folds), or keep the rule, name the set for what it is ("multi-mapping purge"), and pre-register a sensitivity analysis that also drops `VAL_DEV` ORFs above a stated amino-acid containment to any `DEV` ORF. Either is acceptable. It cannot be changed after the unseal.
- **g. Decision rule.** Say what is concluded if the primary 1,330-ORF set and the full 1,415-ORF set disagree, and that no hyperparameter, cell threshold, offset or read filter is re-estimated on `VAL_DEV`.

**`T05-S17` `[WORDING]` — Part C is in the JSON and absent from the handoff.**
`partC_uncapped_o3_tests` on real contrasts: `WT1 vs WT2` `Harm64` p = 0.0831, `SKAT1` p = 0.0399; `d1 vs d2` p = 0.0033 / 0.0166; swapped p = 0.0033 / 0.0033 (`Harm64 = 220.11`). The uncapped test still rejects at the bootstrap floor on two of three real nulls. Handoff §2 cites `partC` as evidence for `S3`, and §3 ("All Numbers Verified") never reports it. Required: report these five rows; state that the `eIF5Ad` Order-3 p-values (0.0025, also the floor) carry no weight; state that the held-out increments on the same nulls are what show the CV criterion is robust where the test is not.

**`T05-S18` `[WORDING]` — Calibration claims.**
(i) The committed null panels reuse the seeds on which the miscalibration was found and fixed (19/200 → 9/200; 13/100 → 1/100). Say so. E2 confirms O2 on fresh seeds; the Order-3 leakage panel has no fresh-seed check. (ii) The "capped oracle" does not fail the dense-leakage panel (1/30, 2/30). The panel therefore does not reproduce the real-data failure of the capped test, and "calibrates cleanly" shows only that the uncapped test is not anti-conservative on it. Do not call the capped run an oracle. (iii) The `disp_scale` floor moved from 0.5 to 0.1 after `SKAT1` gave 0/200; record it as a tuned constant.

**`T05-S19` `[WORDING]` — Attribute the gain to what produces it.**
The harmonic prior adds +201.52 pooled (5/5) and −37.88 (1/5) and −76.72 (1/5) cross-batch. The handoff says this once in a parenthesis; the candidate is still named "Hybrid Harmonics" and the notebook says the harmonic prior "jumps" the model. No pre-registered claim isolates the harmonics, so a `P1` pass will not license a statement about them. Part A.2 "sample efficiency" keeps the alphabetically first families (so mostly the first chromosomes), saves neither per-fold rows nor the tuned ridge, compares against `Dense21` on a grid that may bind at 800 with a quarter of the data, and is not replicated cross-batch; label it exploratory.

**`T05-S20` `[WORDING]` — Smaller claim-discipline items.**
- §3C is headed "Zero P-Values" and lists four (`p = 0.669`, `0.312`, `0.0166`, `0.348`).
- "All Numbers Verified Against JSONs": the verifier matches a subset through `.*` wildcards, and its own digest (`dd55cf4c…`) is not in the §1 table. I checked the unmatched Part B and Part D.1 numbers by hand; they agree.
- "Paralog-clean" → see `S16f`.
- "`6.8x` below real" compares totals against `O1`. Give the `d1 vs d2` and swapped rows with the overdispersion beside them (`rho_hat` 0.082 for `d1 vs d2`, 0.024 for `WT1 vs WT2`, 0.078 for the real contrast): the two `eIF5Ad` libraries differ from each other in a sequence-dependent way that transfers to unseen genes.
- Record `nit` and `success` for every L-BFGS fit; `Dense21` stops at the cap in 5/5 folds (harmless here, E3).
- `tracks/05_weft_ribo.md` has not changed since the scaffold commit and still carries the original brief.

### What holds

- Engine lock, digests and the 42-check verifier.
- O2 calibration under the locked engine, on the builder's seeds and on mine. The HC2 leverage formula is the correct diagonal of the ridge-plus-fixed-effect hat matrix, and the sparse and dense projectors agree to 1e-15.
- A real oracle-fail for `SKAT` (30/30).
- Order-3 at `(-2,-1,0)` above a full all-21-pair Order-2 model: positive in 5/5 folds pooled with either parameterisation (the builder's or the plain ridge), and 5/5 in each cross-batch direction with the builder's.
- On the three null contrasts the candidate's increment over `Dense21` is ≤ +32.29.
- The honest reporting of the `v0.3` loss, of the cross-batch harmonic deficit, and of the unfavourable cross-kingdom numbers.

### Scope

- **Read in full:** `HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS2.md`; `VAL_DEV_PREREGISTRATION.md`; `ribo_v05_synth_cal_pass2.py`; `ribo_v05_yeast_pass2.py`; `ribo_v05_yeast_paralogs.py`; `verify_handoff_parity.py`; the full `git diff 41508d6 afb9e6e` of `ribo_v02_harmonic_skat_gate.py` and of the four `v02`/`v03` scripts (docstring and `engine_sha256` lines only); `v05_ribo_synth_cal_pass2.json`; `v02_ribo_harmonic_skat_gate.json`; the Track 05 row of `AUDIT_STATE.md` and its diff; `STATUS.md`.
- **Read in part:** `v05_ribo_yeast_pass2.json` (all summaries; every fold row of Parts A, B, D.1; Part C without the motif lists; Part D.2 top-10 lists; Part E totals); `yeast_paralog_clusters.json` (policy, rules, summary, split and purge counts over all 5,577 entries; not each entry); `v05_yeast_paralog_audit.json` (summary, start of the family list); `LAB_NOTEBOOK.md` (Pass-2 section and Entry 005, long lines truncated); `ribo_v01_gateB_yeast_dev.py` (loader, dataset return); `ribo_v03_audit1_polish.py` (`eval_qll_given_offset`, `calibrate_additive_offset_on_train`); `ribo_v01_gate.py` (`estimate_qb_weights`).
- **Not read in this pass:** the unchanged body of the engine (read at Pass 1); the regenerated `v02_ribo_yeast_dev.json`, `v02_ribo_ecoli_antibiotics_dev.json`, `v03_*.json` beyond their `engine_sha256` and what the verifier matches; `build_gbdt_features` / `build_mlp_features` (read at Pass 1); `tracks/05_weft_ribo.md` and `SPLIT_PROTOCOL.md` (unchanged since Pass 1 by `git log`); all `v04` files; `scratch/`.
- **Run:** `verify_handoff_parity.py` (42/42); E2, E3, E4.
- **Not done:** no rerun of any builder benchmark; no MLP or GBDT number reproduced; no fresh-seed check of the Order-3 panels; E3 not run cross-batch or on null contrasts; no `DEV`-to-`VAL_DEV` homology count.
- **Literature recalled from memory = inference:** that yeast retains several hundred ohnolog pairs from the whole-genome duplication, most not named `A`/`B`; that `SSA1`–`SSA4` are the cytosolic HSP70 family; that tripeptide-level stalling motifs under eIF5A depletion (polyproline and others) are reported for this dataset's source study, which would make an E-P-A Order-3 term expected, not surprising.

### Go / No-Go

**NO-GO on unsealing paralog-purged `VAL_DEV` for `AUDIT 2`.** Gating items: `T05-S14`, `T05-S15`, `T05-S16`. `T05-S1`, `S2`, `S3`, `S5`, `S6`, `S7` are closed; `S4` and `S8` are closed subject to the three new steers.

The distance is short and none of it needs holdout. Add the tripeptide ridge and tune it; widen the MLP and GBDT grids until the choice is interior; decide whether the confirmatory claim is "this method beats these baselines" or "Order-3 at E-P-A is real and predictive", and write `P1`/`P2` accordingly; define `S1` and `S2` in a committed runner and dry-run it on `DEV`. The Order-3 result looks robust enough on `DEV` to survive that, in whichever parameterisation wins. The method-superiority claim in its current form does not.

Pass 3 can be diff-only.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*


---

## Track 05 (`05_weft_ribo`) — `AUDIT 1`, Pass 3 (`DEV` freeze verification) — 2026-12-08 — Verdict: **GO to run `ribo_v06_val_dev_runner.py --mode unseal_val_dev --confirm-audit1-pass` for `AUDIT 2`**, scored under the binding readings in `T05-S21`. `T05-S14`–`T05-S20` are resolved.

- **Audited:** commit `074cc17` (`WEFT-Ribo v0.6`). `HEAD` is `f0d9bab`; `git diff 074cc17 HEAD` touches no Track 05 file (one unrelated `AUDIT_STATE.md` row for Track 11). Handoff: `HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS3.md`.
- **Prior steers:** `T05-S14`–`T05-S20` (Pass 2). The `[WAIVED — O.J.R.]` entries on `S4`/`S5`/`S6` in the Track 05 row of `AUDIT_STATE.md` were not re-litigated.
- **Read-only.** No pipeline file was edited. I ran `verify_handoff_parity.py` (reads only) and two auditor scripts from the session scratchpad, outside the repo, with `PYTHONDONTWRITEBYTECODE=1`; they import the committed functions unchanged and write nothing into the repo. `git status` is unchanged.
- **No sealed content was opened.** Both auditor scripts load through the runner's own `load_split_single_exon_orfs(..., ("DEV",))` and assert `val_dev_skipped + vault_final_skipped == 2,983` and `VAL_DEV_valid_single_exon == 0`. `results/v06_val_dev_confirmatory.json` does not exist.

### Summary

The Pass-2 blockers are closed. The candidate is now a plain ridge: all-21 amino-acid pairs plus tripeptide indicators at `(-2,-1,0)` and `(-3,-2,-1)`. It is tested against the tripeptide baseline I asked for, the runner is executable and reproduces, and the pre-registration states its statistics in code. The confirmatory claim that matters, Order-3 above full Order-2 on unseen gene families (`v0.6 − Dense21`), is well posed and has a real negative control and a cross-batch design behind it.

Four things need care in how `AUDIT 2` is scored and worded. None needs `VAL_DEV` and none requires a code change before the unseal.

1. **Some bars are written two ways (`S21`).** I fix one reading of each here, before the unseal.
2. **The `S1` top-20 sign bars cannot discriminate, and the `S1` correlation bars were set at fold-0 scale (`S22`).** On `DEV`, null contrasts meet the Order-3 sign bar in 5 of 8 statistics. The correlation bars do sit above every null value I measured, but `r` grows with evaluation size, so `VAL_DEV` needs the same statistic on the null contrasts beside it.
3. **`v0.6` does not beat the MLP; it ties it (`S23`).** The pooled margin over the MLP is +54 with three seeds and −54 to −78 with five to ten. The `P1` MLP gate is close to a coin flip on `VAL_DEV`.
4. **`S2` shows less than the handoff says (`S24`).** `Tri2 − Dense21 ≤ 0` on the nulls is dominated by an overfitting cost of 175–320 ΔLL at fold-0 scale. It rules out a large transferable Order-3 artefact, not a modest one.

### 1. Digests, engine and verifier

- All 19 SHA256 digests in handoff §1, and the three `v06_*.json` digests, match the files on disk. The four digests pinned in `VAL_DEV_PREREGISTRATION.md` match.
- `engine_sha256` in all 10 post-engine JSONs equals the digest of `ribo_v02_harmonic_skat_gate.py` (`0987c5dc…2662c1`).
- `verify_handoff_parity.py`: **58/58 passed**, exit 0.
- Provenance by time: each Pass-3 script was last written 1–5 s before its run began (JSON mtime minus `elapsed_sec`): fresh-seed check 20:50:25 → 20:50:29; `ribo_v06_yeast_pass3.py` 22:14:14 → 22:14:19; runner 23:52:14 → 23:52:15. The per-fold seconds in `v06_ribo_yeast_pass3.json` sum to 5,353 of 5,373 elapsed, so the JSON is one uninterrupted run and no fold was carried in from an earlier checkpoint.
- The verifier still matches a subset of numbers through wildcards. I checked the rest another way: all 241 decimal numbers in handoff §3A–§3B occur in the five cited JSONs (the one exception, `6.1%`, is 220.72 / 3,622.94). This is a membership check, not a positional one.

### 2. Prior-steer verification

| Steer | Status | Basis |
|---|---|---|
| `T05-S14` `[BLOCKING]` | **RESOLVED** | `Dense21_Plus_DenseTriEPA` (`cnt ≥ 15`) is in `run_pass3_fold`, tuned on the inner family split over `{12, 25, 50, 100}`; the choice is 25 or 50 in 15/15 folds, never an edge. It gains +2,074.97 over `Dense21` (my Pass-2 E3 gave +2,074.02 at ridge 50). It is reported in Part A, both directions of D.1 and all three nulls, and is a named comparator in `P1`/`P2`. The candidate changed, was refrozen as `v0.6`, and `v0.5 Full` is reported beside it (+19,580.80). `Tri2_min1` ridge is 50 in 15/15 folds, interior on `{25, 50, 100, 200}`. `Harm128` is demoted to an ablation by a rule coded in the script (needs ≥ 4/5 folds in all three designs; it has 3/5 in `B1→B2`). 195/195 logged CV fits and 33/33 dry-run fits report `success = True`. Residue → `S25`. |
| `T05-S15` `[BLOCKING]` | **RESOLVED for the MLP; GBDT accepted as disclosed** | MLP: 20-config grid (5 widths × 4 weight decays), early stopping on held-out families, every inner score saved. Chosen width is 512–2,048, weight decay 3e-4 or 1e-3, epochs 7–19 of 35. Where 2,048 won (5 folds) the 3,072 extension was run and lost. The surface is flat: the best config leads the runner-up by 1–50 inner-validation QLL, which is inside seed noise (E6). GBDT: depth 4 is the lower end of the extended grid and wins 8/15; `l2 = 51,200` wins 3/15; the round cap binds in 2/15. All three are disclosed. GBDT sits 2,560 below `Dense21` and 5,251 below the candidate, so its tuning does not decide any gate. Residue → `S23`, `S25`. |
| `T05-S16` `[BLOCKING]` | **RESOLVED** | **a.** Runner committed and SHA-pinned; `VAULT_FINAL` is refused by an assertion and skipped before sequence is read; `unseal_val_dev` refuses without `--confirm-audit1-pass`; dry-run output committed. **b.** `S1` is defined in `eval_disjoint_gene_cell_concordance` and the bars were read off that statistic. **c.** All three controls are fitted on the `DEV` control contrast and scored on evaluation genes, with the `v0.6 − Dense21` increment. **d.** Bootstrap resamples evaluation families only, percentile interval, seed 202606. **e.** Seeds and environments pinned; I reproduced the MLP numbers to two decimals (E6). **f.** Option A: the AA 7-mer rule is coded, threshold 0.20 fixed. **g.** Decision rule stated. Residue → `S21`, `S22`, `S24`. |
| `T05-S17` `[WORDING]` | **RESOLVED** | All five `partC` rows are in §3B and match the JSON; the handoff says single-library Order-3 p-values carry no confirmatory weight. |
| `T05-S18` `[WORDING]` | **RESOLVED** | The fresh-seed script calls the same simulator and the locked test with seeds 950000–950099 / 951000–951099, disjoint from every earlier panel: `Harm64` 0/100, `SKAT1` 6/100, `Omnibus` 3/100. Seed reuse, the non-oracle status of the capped panel and the `disp_scale` floor are stated. `Harm64` at 0/100 (upper limit 0.036) is conservative on this panel; its power was not assessed. |
| `T05-S19` `[WORDING]` | **RESOLVED** | The gain is credited to the tripeptide block; `Harm128` adds +82.59 / +78.42 (3/5) / +68.33 and +3.96 [−4.14, +12.49] in the dry run; Part A.2 is labelled exploratory; the `AUDIT_STATE.md` row no longer names the candidate after the harmonics. |
| `T05-S20` `[WORDING]` | **RESOLVED** | §3C has no p-value (verifier check and my reading); the verifier's digest is in §1; `rho_hat` is given for each null; `nit` and `success` are logged for every final fit; the status of `tracks/05_weft_ribo.md` is stated. |

### 3. Vault seal — holds

- `ribo_v06_yeast_pass3.py` loads only through the locked `load_dev_single_exon_orfs` and asserts `sealed_skipped == 2,983`.
- The runner's loader is new sibling code. In the dry run it returns 2,806 `DEV` ORFs and 173,239 sites (142,986 + 30,253), the same as the locked loader, and `VAL_DEV_valid_single_exon == 0`.
- The unseal path's two assertions will hold: `yeast_paralog_clusters.json` lists 1,415 `VAL_DEV` entries of which 85 carry `val_dev_paralog_purged`, leaving 1,330. Both assertions run before any footprint file is opened.
- As in every earlier script, the wig tracks are read genome-wide and only the admitted ORFs are extracted. The seal is logical, as stated.

### 4. Auditor inspections (`DEV` only)

Both use the runner's loader, its dry-run split (2,251 ORFs → 555 ORFs), and the committed functions.

**E5 — the `S1` statistic on null contrasts.** I called `eval_disjoint_gene_cell_concordance` unchanged, pooled design. The real contrast reproduces the committed values exactly.

| Contrast | O2 `r` | O2 top-20 sign / sign and `|Z| ≥ 2` | O3 EPA `r` | O3 EPA top-20 sign | O3 Tri2 `r` | O3 Tri2 top-20 sign |
|---|---|---|---|---|---|---|
| `eIF5Ad vs WT` (real) | 0.5604 | 20/20, 20/20 | 0.5015 | 16/20 | 0.4514 | 18/20 |
| `WT1 vs WT2` | 0.1721 | 20/20, 5/20 | −0.1151 | 8/20 | −0.0262 | 10/20 |
| `d1 vs d2` | 0.2482 | 20/20, 9/20 | 0.1893 | 13/20 | 0.1215 | 12/20 |
| `Swapped` | 0.3522 | 20/20, 18/20 | 0.2308 | 14/20 | 0.1331 | 14/20 |
| `(d1+WT1) vs (d2+WT2)` (batch) | 0.2568 | 20/20, 10/20 | 0.1726 | 16/20 | 0.1169 | 15/20 |
| Pre-registered pooled bar | ≥ 0.45 | ≥ 18/20, ≥ 18/20 | ≥ 0.35 | ≥ 13/20 | ≥ 0.35 | ≥ 13/20 |

- The O2 sign bar is met 20/20 by every null. The `Swapped` null also meets the O2 `|Z| ≥ 2` bar (18/20).
- The O3 sign bar (≥ 13/20) is met by 5 of the 8 null statistics. Chance alone gives ≥ 13/20 with probability 0.13.
- The correlation bars separate real from null at this scale: O2 0.45 against a null maximum of 0.35; O3 0.35 against 0.23.
- Three of the four library contrasts carry a positive Order-3 correlation (0.12–0.23, on 259–601 shared cells). Only `WT1 vs WT2` is at zero. Sequence-dependent differences between libraries reach Order-3 cells and transfer to unseen genes.

**E6 — MLP ensemble size.** Same frozen MLP config and worker, ten seeds instead of three; the first three are the pinned seeds. `v0.6 − Dense21` reproduces at +444.31 pooled and +262.57 `B1→B2`.

| Ensemble | Pooled: `v0.6 − MLP` | `B1→B2`: `v0.6 − MLP` |
|---|---|---|
| 1 seed (pinned first) | +451.27 | −42.39 |
| 3 seeds (pinned) | +54.03 | −193.56 |
| 3 seeds (seeds 4–6) | +27.88 | −82.31 |
| 3 seeds (seeds 7–9) | +92.85 | +144.82 |
| 5 seeds | −53.99 | −176.29 |
| 7 seeds | −54.37 | −173.04 |
| 10 seeds | −78.36 | −84.00 |
| Single-seed spread (SD of 10) | 93.6 | 175.1 |

- The two pinned-seed rows match the committed dry run to the cent, so the worker is deterministic on this machine.
- Pooled, the margin changes sign between three and five seeds and stays negative to ten. Every value is inside the committed bootstrap interval for three seeds ([−96.48, +198.57]).
- The `P1` MLP gate allows a deficit of 0.5% of `Dense21 − O1`, which is 15.89 here. It passes with any of the three 3-seed ensembles and would fail with 5, 7 or 10 seeds.
- `B1→B2` is noisier still: three disjoint 3-seed ensembles give −194, −82 and +145.
- The builder's own uncommitted fold-0 exploration (`scratch/05_weft_ribo/diag_fold0_o3_vs_mlp.json`) points the same way: a 3-seed MLP at `[1536, 768]` scored +565.44 over `Dense21` against +541.73 for the double triad.

### 5. Steers

**`T05-S21` `[BLOCKING]` — Binding readings of bars that are written two ways.** This does not gate the unseal and needs no file change. It binds how `AUDIT 2` is scored. If the builder or O.J.R. prefers a different reading, amend `VAL_DEV_PREREGISTRATION.md` before the unseal and resubmit the new digest.
1. `S2` increment: the **point estimate** of `v06_vs_Dense21` is ≤ 0.0 on each of the three controls, on both subsets. `ci_strictly_pos == False` alone does not pass.
2. `P2`, `B2→B1`: the gated comparators are those in the requirement column — `O1`, `Dense21`, `Dense21+AdjSyn`, `DenseTriEPA15`, `v0.5_Full`, `GBDT`, `MLP_1seed`, each with `ci_lo > 0`. `MLP_3seed` is reported and not gated in either `P2` direction.
3. `P2`, `B1→B2`: `ci_lo > 0` against `O1`, `Dense21`, `Dense21+AdjSyn`, `v0.5_Full`, `GBDT`; point estimate > 0 against `DenseTriEPA15`.
4. `P1` MLP parity: `v06_vs_MLP_3seed` ≥ −0.005 × `Dense21_vs_O1` on the same subset, and `ci_hi > 0`, with the pinned seeds and offset as coded. No other seed set or ensemble size may be substituted after the run.
5. `S1` Order-3 bars apply to both `order3_epa_only_post_uncapped_o2` and `order3_tri2_post_uncapped_o2`, in all three splits, on both subsets.
6. `S2` item 3: `v06_vs_O1 < 0.25 ×` the `P1` `v06_vs_O1` of the same subset.
7. One execution. The JSON from the first complete run is the result. A crashed or repeated run is disclosed with its cause.
8. The runner computes no verdict. `AUDIT 2` must present a table with one row per gate per subset: statistic, bar, pass or fail.

**`T05-S22` `[BLOCKING]` (an `AUDIT 2` deliverable; does not gate the unseal) — `S1` needs its null reference at `VAL_DEV` scale.**
Evidence: E5. The top-20 sign bars pass on null contrasts. The correlation bars were calibrated with 555 evaluation ORFs; `VAL_DEV` has 1,330, and a correlation of cell z-scores rises with evaluation size for library structure as well as for biology. The Order-3 null values are already 0.12–0.23 at fold-0 scale against bars of 0.35 pooled and 0.25 cross-batch.
Required with the `AUDIT 2` handoff: run `eval_disjoint_gene_cell_concordance`, unchanged, on `WT1 vs WT2`, `d1 vs d2`, `Swapped` and the batch contrast `(d1+WT1) vs (d2+WT2)`, `DEV` against `VAL_DEV`, pooled design, on the `primary` and `aa7mer` subsets, with the read thresholds of `S2` (10, 10, 20, 20). Use a committed script that imports the runner's loader and function, or add it to the runner and resubmit the digest before the unseal. Report the values beside `S1`. `S1` may be described as evidence of replication for a given statistic only where the real `r` exceeds every null `r` for that statistic and subset; otherwise say it is not distinguishable from library-level structure. This rule is fixed now and does not change the pre-registered pass or fail of `S1`.

**`T05-S23` `[WORDING]` — `v0.6` ties the MLP; it does not beat it.**
Evidence: E6; dry-run `B1→B2` `v06_vs_MLP_3seed = −193.56 [−369.15, −27.39]`; Part A margin +116.99 with folds at +47, +95, −93, +12, +56.
- Handoff §2 (`S14` row) and the notebook say the candidate is "beating" the 3-seed MLP. Say instead that it is indistinguishable from a 3-seed MLP pooled, behind it in the `B1→B2` dry run, and that a 5-to-10-seed ensemble is ahead by 54–78 pooled on the dry-run split, inside the interval.
- A pass of the `P1` MLP gate licenses only "within 0.5% of a 3-seed MLP at the pinned seeds". It does not license "non-inferior to an MLP".
- `B2→B1`: the MLP scores below `Dense21` (7,368 against 8,150), a model it can represent. The +1,968 margin there reflects an MLP that did not transfer across batches, and the `MLP_1seed` gates compare against a comparator 1,693 below its own 3-seed ensemble. Do not present either as evidence of method superiority.
- For O.J.R., before the unseal: on the `DEV` evidence the `P1` MLP gate is close to a coin flip, and under §5 of the pre-registration a miss fails the whole confirmation, including the Order-3 claim it does not bear on. Keeping it is legitimate. Demoting it to a reported comparison, or fixing a larger ensemble, is also legitimate, but only before the unseal and with a new digest.

**`T05-S24` `[WORDING]` — What `S2` shows.**
Evidence: on the nulls `Tri2 − Dense21` is −312, −175 and −323 in the dry run, with `Tri2` at ridge 50 and `min_cell_n = 1`, values tuned on the real contrast. That is the price of fitting about 15,300 tripeptide columns to a contrast with little Order-3 signal. E5 shows the library contrasts do carry replicable Order-3 structure (`r` 0.12–0.23). A transferable artefact worth up to roughly 175–320 ΔLL at this scale, 40–70% of the real increment of +444, would leave the bar satisfied.
Required wording: `S2` excludes a transferable Order-3 library artefact larger than the overfitting cost; it does not show there is none. Drop "strictly" and "robust where the single-library test is not" from §3B. The control that isolates treatment from library is `P2` (train on one batch, score the other); say so and lead with it.

**`T05-S25` `[WORDING]` — Accuracy of the handoff and pre-registration text.**
- **"Mode" configs.** `mode_cfg` takes the most common `(depth, l2, rounds)` and `(hidden, wd, epochs)` tuple. All five Part A tuples differ for both models, so the frozen GBDT (`8, 12800, 19`) and MLP (`[1024, 512], 0.001, 16`) are fold 0's configs, not modes. Depth 4 wins 8/15 folds and width 1,536 wins 3/5 in Part A. Say "fold-0 configuration". The ridge values are true modes.
- **Dry-run "Fold 0".** The runner splits all 2,806 `DEV` ORFs; Part A splits the 1,983 genes with sites. Same seed, different family list, different partition (30,253 against 34,312 evaluation sites). The dry run is a valid family-disjoint split, but it is not Part A's fold 0.
- **"Non-circularly frozen".** The double triad was chosen among six Order-3 parameterisations scored on fold 0 (the scratch file above), then confirmed on the Part A totals. The `DEV` margins over `DenseTriEPA15` and the MLP are therefore selection-optimistic. Record the six variants in the notebook and drop "non-circular"; `VAL_DEV` is the clean test.
- **Double triad against single triad.** `v0.6 − DenseTriEPA15` changes two things: the second triad and `min_cell_n` 15 → 1. By the builder's scratch run on fold 0, `min_cell_n = 1` alone is worth about +29 and the second triad about +116. State the split; the `P1` gloss "proves contiguous double-triad exceeds single EPA triad" needs it.
- **MLP widths.** `B1→B2` fold 2 chose `[512, 256]`, missing from the list in §2.
- **"Conservative power floor".** True for ΔLL sums. Not true of the `S1` correlations (`S22`).

### What holds

- Digests, engine lock, 58/58, and single-run provenance of all three `v06_*.json`.
- Order-3 above full Order-2 on unseen families: `v0.6 − Dense21` +2,688.54 pooled, +1,476.68 and +1,186.39 cross-batch, 5/5 folds each; +444.31 [352.05, 547.15], +262.57 [169.90, 360.85] and +214.69 [161.89, 274.67] in the dry run; unchanged under the AA 7-mer purge.
- The tripeptide baseline is in the ladder, tuned, interior, and inside the gates.
- Every final L-BFGS fit converged.
- The runner is deterministic: I reproduced its pooled and `B1→B2` numbers, including the GPU MLP, exactly.
- Honest disclosure of the `B1→B2` MLP deficit, the GBDT grid edges, the `Harm128` demotion and all five `partC` rows.

### Scope

- **Read in full:** `HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS3.md`; `VAL_DEV_PREREGISTRATION.md`; `AUDIT_STATE.md`; `ribo_v06_o3_fresh_seed_check.py`; `ribo_v06_mlp_gpu_worker.py`; `ribo_v06_yeast_pass3.py`; `ribo_v06_val_dev_runner.py`; `verify_handoff_parity.py`; `v06_ribo_o3_fresh_seed_check.json`; `v06_val_dev_runner_dev_dryrun.json`; my Pass-2 log entry.
- **Read in part:** `v06_ribo_yeast_pass3.json` (all summaries; every fold row's tuned configs, ΔLL values, L-BFGS status and inner-validation tables for ridge, MLP and GBDT; not the per-round GBDT values one by one); `v05_ribo_yeast_pass2.json` (`partC` through the verifier and the number-membership check); `yeast_paralog_clusters.json` (policy, summary, split and purge counts over all 5,577 entries); `LAB_NOTEBOOK.md` (Pass-3 section only); `scratch/05_weft_ribo/diag_fold0_o3_vs_mlp.json` (uncommitted; cited as such).
- **Not read in this pass:** the engine body and all `v01`–`v05` scripts (unchanged by digest; `fit_cond_binomial_sparse_lbfgs`, `fit_cond_binomial_with_gene_fe`, `eval_harmonic_*` and `extract_codon_window_dataset` were called, not re-read); `v02`/`v03` JSONs beyond `engine_sha256`; `v05_ribo_synth_cal_pass2.json` beyond what the verifier matches; `SPLIT_PROTOCOL.md` (digest only); `tracks/05_weft_ribo.md`; `STATUS.md`; `README.md`; the other scratch files; all `v04` files.
- **Run:** `verify_handoff_parity.py`; E5; E6.
- **Not done:** no rerun of Part A, D.1 or B; no GBDT number reproduced; E5 on the pooled design only, not cross-batch; E6 on the pooled and `B1→B2` dry-run designs only, with the frozen config; no power estimate for any gate at `VAL_DEV` size; the unseal path of the runner was read and its assertions checked against the paralog map, not executed.
- **Literature:** none relied on.
- **Scope drift:** none. The candidate is a sequence model of ribosome footprint contrasts; no model auditing, nucleosome phasing or CRISPR data.

### Go / No-Go

**GO.** Run the authorised command in §1 of `VAL_DEV_PREREGISTRATION.md` once, unchanged, and commit the output JSON before any analysis of it. `AUDIT 2` is scored under `T05-S21`, must carry the `T05-S22` null reference, and is worded under `T05-S23`–`T05-S25`.

The one decision still open is O.J.R.'s, and it cannot be made after the unseal: whether the 3-seed MLP parity gate stays a gate (`S23`).

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*


---

## Track 05 (`05_weft_ribo`) — `AUDIT 2` (`VAL_DEV` replication verification) — 2026-12-08 — Verdict: **`VAL_DEV` replication VERIFIED (32/32 gates under the pre-registration as amended before the unseal). GO to prepare the `VAULT_FINAL` pre-unseal check (`AUDIT 3`), subject to `T05-S26`.** This is not a GO to unseal `VAULT_FINAL`.

- **Audited:** `e197f70` (raw unseal output) and `0d0fbca` (handoff, `T05-S22` companion, scorecard); pre-unseal amendment `a7ef4e4`. Handoff: `HANDOFF_05_WEFT_RIBO_AUDIT_2.md`.
- **Prior steers:** `T05-S21`–`T05-S25` (Pass 3). The `[WAIVED — O.J.R.]` entries on `S4`/`S5`/`S6` were not re-litigated.
- **Read-only.** No pipeline file was edited. Auditor scripts ran from the session scratchpad with `PYTHONDONTWRITEBYTECODE=1` and wrote all output outside the repo. `git status` is unchanged by this audit.

### Summary

The Order-3 claim replicated on unseen gene families. `v0.6 − Dense21` is +1,390.07 [+1,222.87, +1,564.07] pooled, +924.35 and +584.79 cross-batch, and the increment over the single-triad baseline is +345.39 [+259.05, +434.84] pooled, +200.55 and +204.34 cross-batch. Nothing moves under the AA 7-mer purge. Both result JSONs reproduce exactly from the committed code.

Three things qualify the word "confirmed":

1. **The gate demoted 16 minutes before the run would have failed (`S27`).** `v0.6 − MLP_3seed` is −253.92 [−462.45, −52.39] pooled. The original parity bar allowed −43.30 and required `ci_hi > 0`. The demotion was made before the unseal, on my own `S23` suggestion, and is procedurally clean. But `v0.6` is now measurably behind a 3-seed MLP, not tied with it.
2. **Order-2 cell concordance is only modestly above library structure across batches (`S28`).** Order-3 concordance is well above it on every measure.
3. **`VAULT_FINAL` has no paralog purge and the `S1` bars are not calibrated to scale (`S26`).** Both must be fixed in the `AUDIT 3` pre-registration.

### 1. Provenance, digests, verifier

| Check | Result |
|---|---|
| Runner digest `c82ac135…dd1b` | Matches the Pass-3 handoff and the pre-registration. Last changed at `074cc17`. |
| Engine, MLP worker, `ribo_v06_yeast_pass3.py`, paralog map | Match the pre-registration pins. Last changed at `074cc17` or earlier. |
| `VAL_DEV_PREREGISTRATION.md` `edaf453c…500d` | Matches. Changed once since Pass 3, at `a7ef4e4` (11:38:32): three lines, all about the `P1` MLP gate (status line, the bar, the note). No other bar, threshold or seed changed. |
| `engine_sha256` | Equal to the engine digest in the confirmatory JSON and the `S22` JSON. The scorecard carries none. |
| All 12 digests in handoff §1 | Match the files on disk. |
| `verify_audit2_parity.py` | **121/121**, exit 0, run in a scratch mirror because the default mode rewrites the scorecard. The rewritten scorecard has the committed digest. |

**Order of events** (file times and reflog, UTC): Pass-3 GO 11:05:02 → amendment commit 11:38:32 → run start ≈ 11:54:42 (JSON written 12:07:21, `elapsed_sec` 759.7) → raw commit `e197f70` 12:07:43, on `origin/main` → `S22` script start ≈ 12:08:13 (the runner's `.pyc` was first compiled at that second) → `S22` JSON 12:12:43 → scorecard 12:17:03 → handoff commit 12:17:25. The raw output was committed 22 s after it was written and before the first analysis script started.

**Reproduction.** I ran the committed runner unchanged with the authorised interpreter and thread settings, output redirected to the scratchpad, and did the same for the `S22` script. Both JSONs equal the committed ones in every field except `elapsed_sec` (861.9 s against 759.7; 300.7 s against 269.6). The committed numbers are what the committed code produces on this data.

**What file evidence cannot show:** that the run was executed only once, and that no `VAL_DEV` result was seen before the amendment. The 33 minutes between GO and the amendment are long enough for a 13-minute run. I found no trace of one (no output, log, checkpoint or scratch file dated in that window), and the demotion was the option I had put to O.J.R. in `S23` on `DEV` evidence. The record that O.J.R. authorised it is the builder's commit message and notebook line; `AUDIT_STATE.md` does not record it.

### 2. `VAULT_FINAL` seal — holds

- The runner's loader is unchanged and refuses `VAULT_FINAL` by assertion. The `S22` script loads through the same function with `("DEV", "VAL_DEV")` and asserts `vault_final_skipped == 1465`.
- Both JSONs report `vault_final_skipped = 1465`, `VAL_DEV_valid_single_exon = 1415`, and contain no `VAULT` token.
- No script was added or changed since `074cc17` other than the `S22` companion and the verifier. The verifier reads no data.
- As before, the wig tracks are read genome-wide and only admitted ORFs are extracted. The seal is logical.
- `1,465` is the number of nuclear ORFs in the hash range. The paralog map lists `1,356` valid single-exon `VAULT_FINAL` ORFs. Both numbers are correct; documents should give both.

### 3. Gates under `T05-S21` — 32/32 on both subsets

I scored the raw JSON with my own script, independent of the builder's scorecard.

| Family | Gates | `primary` | `aa7mer` |
|---|---|---|---|
| `P1` pooled, `ci_lo > 0` vs `O1`, `Dense21`, `AdjSyn`, `DenseTriEPA15`, `v0.5_Full`, `GBDT`, `MLP_1seed` | 7 | 7/7 | 7/7 |
| `P2` `B1→B2`, `ci_lo > 0` vs five comparators; point > 0 vs `DenseTriEPA15` | 6 | 6/6 | 6/6 |
| `P2` `B2→B1`, `ci_lo > 0` vs seven comparators | 7 | 7/7 | 7/7 |
| `S1`, three statistics × three splits | 9 | 9/9 | 9/9 |
| `S2`, three controls, point estimate of `v06 − Dense21 ≤ 0` | 3 | 3/3 | 3/3 |

- The gate list and every bar match the pre-registration as read in `S21` items 1–6. The scorecard uses the point estimate for `S2` (item 1) and the same-subset `P1` value (item 6).
- No gate is close. The smallest lower bound among the ΔLL gates is +106.73 (`B1→B2`, `v0.6 − DenseTriEPA15`, `aa7mer`), on a gate that only required a positive point estimate.
- Homology rule of §5: no sign reversal; the `aa7mer` values are 4–11% below `primary`.
- 33/33 L-BFGS fits report `success = True`.
- **Handoff §2 against the JSON:** all 84 ΔLL cells of the `P1`/`P2` rows (three subsets) match positionally. All 397 decimal numbers in the handoff occur in the two JSONs, except thresholds, percentages and the three fold-0 scratch values, which match `scratch/05_weft_ribo/diag_fold0_o3_vs_mlp.json`.
- `S21` items 7 and 8: one run is claimed and nothing contradicts it; the one-row-per-gate table is present.

**The demoted gate, scored as originally written (`S21` item 4):**

| Subset | `v0.6 − MLP_3seed` | Allowed deficit (0.5% of `Dense21 − O1`) | `ci_hi > 0` | Result |
|---|---|---|---|---|
| `primary` | −253.92 [−462.45, −52.39] | −43.30 | no | would have **failed** |
| `aa7mer` | −239.69 [−433.93, −52.83] | −41.48 | no | would have **failed** |

Under §5 as it stood at Pass 3, that would have classified the whole run as failed.

### 4. `T05-S22` null reference — satisfied

The companion script calls `eval_disjoint_gene_cell_concordance` unchanged on the four contrasts I named, `DEV` against `VAL_DEV`, pooled design, read thresholds 10/10/20/20, on all three subsets. 18/18 real Pearson correlations exceed the largest null value for their statistic and subset (the `Swapped` contrast every time).

| Statistic (`primary`) | Real `r`: pooled / `B1→B2` / `B2→B1` | Largest null `r` | Smallest margin | Same, Spearman |
|---|---|---|---|---|
| Order 2 | 0.7020 / 0.5607 / 0.5789 | 0.4348 | +0.126 | 0.482 / 0.354 / 0.367 against 0.337: **+0.017** |
| Order 3, EPA triad | 0.5760 / 0.4849 / 0.4693 | 0.2320 | +0.237 | +0.199 |
| Order 3, double triad | 0.5107 / 0.4272 / 0.4130 | 0.1762 | +0.237 | +0.197 |

- Order 3 is clear on both measures. On `WT1 vs WT2` the Order-3 null is at zero (0.03–0.04).
- Order 2 is clear pooled. Across batches the Pearson margin is 0.12–0.14 but the rank margin is 0.014–0.030 (`aa7mer`: 0.3487 / 0.3617 against 0.3352). The Pearson margin rests on the large-|Z| cells.
- The pre-registered cross-batch Order-2 bar (`r ≥ 0.35`) is below the `Swapped` null (0.4348) and the batch null (0.3566). As I warned in `S22`, the fixed bars did not carry the discrimination; the null reference did.
- The nulls are scored in the pooled design and compared with cross-batch real values too. That is what `S22` asked for and I take it as the stricter comparison, since a cross-batch null shares no library between training and evaluation. That last point is my inference; it was not measured.

### 5. Wording under `T05-S23`–`T05-S25`

| Steer | Status | Basis |
|---|---|---|
| `T05-S23` | **COMPLIED in §4; headline not scoped → `S27`** | §4 says `v0.6` "does not beat" and "trails" the 3-seed MLP, gives both intervals, and declines to read `B2→B1` or the 1-seed gates as superiority. The notebook says the same. |
| `T05-S24` | **COMPLIED** | §4 leads with `P2` as the design that separates treatment from library and states that `S2` only excludes an artefact larger than the overfitting cost. |
| `T05-S25` | **COMPLIED in the handoff and notebook; pre-registration text unchanged → `S29`** | "Fold-0 configurations", the `[512, 256]` width, the six scratch variants (now in `LAB_NOTEBOOK.md`, values match the scratch JSON) and the +29 / +116 split are all stated. "Non-circular" is gone. |

### 6. Steers

**`T05-S26` `[BLOCKING]` (gates the `VAULT_FINAL` unseal, not the preparation) — what the `AUDIT 3` pre-registration and runner must contain.**
1. **Paralog purge for `VAULT_FINAL`.** `yeast_paralog_clusters.json` carries a purge flag only for `VAL_DEV`; all 1,356 `VAULT_FINAL` entries are unflagged. Define the purge against the training set from sequence and annotation only, and the AA 7-mer ≥ 0.20 sensitivity subset, before any footprint is read. Pin the resulting ORF counts as assertions in the runner.
2. **Training set.** State whether models are fitted on `DEV` alone or on `DEV + VAL_DEV`. Either is legitimate. Hyperparameters stay frozen in both cases.
3. **`S1` scored against its null in the same run.** The runner computes the four null contrasts itself; the bar for each statistic, split and subset is real `r` above the largest null `r`. Fixed `r` bars may be kept in addition but not instead. State in advance whether Pearson, Spearman or both decide.
4. **MLP comparisons.** Decide before the digest is taken whether any MLP contrast is a gate. On present evidence `v0.6` is behind the 3-seed MLP pooled and `B1→B2`. A design that gates only the 1-seed MLP, and only where it passes (`B1→B2` 1-seed is +89.41 [−101.68, +288.46] and ungated), is a check chosen by direction. My recommendation: all MLP contrasts reported, none gated, and the claim worded accordingly.
5. **Dry run.** The new runner, pointed at `DEV → VAL_DEV`, must reproduce `v06_val_dev_confirmatory.json` for every shared statistic before it is pointed at the vault.
6. **No candidate change.** `Harm128Tri2 − Tri2` is +30.86 [+15.81, +45.16] on `VAL_DEV`, positive on all three designs. It was pre-registered as a secondary ablation and stays one; it may be pre-registered as a secondary claim for `VAULT_FINAL` but may not replace the primary.

**`T05-S27` `[WORDING]` — Scope of "confirmed", and the demoted gate.**
- Every summary (handoff header, `AUDIT_STATE.md` row, `STATUS.md`, any manuscript text) that says `32/32` or `CONFIRMED` must say in the same sentence that the 3-seed MLP parity gate was demoted to a reported comparison before the unseal and would have failed (−253.92 against an allowance of −43.30).
- What replicated: tripeptide terms add held-out likelihood over all-pairs Order 2, over the single-triad baseline, over `v0.5` and over the GBDT, pooled and in both cross-batch directions. What did not: parity with a neural comparator. A 3-seed MLP predicts held-out footprints better than `v0.6` pooled and `B1→B2`, with intervals that exclude zero on both subsets.
- The pre-registration note "statistically tied within CI" described `DEV`. Do not carry it forward.
- O.J.R.: please record the `S23` decision in the Track 05 row of `AUDIT_STATE.md` so that its authority does not rest on a builder commit message.

**`T05-S28` `[WORDING]` — Order-2 concordance and Order-2 library structure.**
- Report the Spearman values beside the Pearson values in §3. Say that Order-2 cell concordance exceeds library-level structure clearly in the pooled design and modestly across batches; do not use the `+0.1259..+0.2672` range alone.
- Report `Dense21 − O1` on the controls, which the handoff omits: `Swapped` +866.48 [+629.33, +1,083.66], `d1 vs d2` +292.43 [+128.93, +445.93], `WT1 vs WT2` −450.53 [−610.81, −292.38]. Transferable Order-2 structure in non-treatment contrasts is 3–10% of the real Order-2 gain of +8,659.48. The `Swapped` contrast is a treatment-by-batch interaction and may contain biology as well as artefact (my inference), so it is an upper reference, not a pure null. The cross-batch `P2` results remain the evidence that the treatment effect is not library-specific.

**`T05-S29` `[WORDING]` — Verifier and document accuracy.**
- `verify_audit2_parity.py` tests whether each number occurs anywhere in the handoff, not whether it sits in the right cell. It does not check the `full_unpurged` column, the `S2` intervals, the §3 sign and `|Z| ≥ 2` counts or the ancillary baselines. Its default mode rewrites the scorecard and then hashes it, so the scorecard digest check cannot detect a stale scorecard. I covered the gap by hand this time (§3). For `AUDIT 3`, make the verifier compare cells and compare the recomputed scorecard with the committed one before writing.
- `VAL_DEV_PREREGISTRATION.md` still says "Selected as `DEV` Part-A CV Modes", "proves contiguous double-triad exceeds single EPA triad" and "conservative power floor" (`S25`). It is locked and must not be edited now. Do not copy these into the `VAULT_FINAL` pre-registration.
- "100% sealed with zero access" should read "logically sealed": the count tracks are read genome-wide in every run.

### What holds

- One raw output, committed before analysis, from a runner and bars whose digests match what was audited, and which I reproduced exactly.
- 32/32 gates on `primary` and on `aa7mer`, none marginal.
- `v0.6 − Dense21` at about 2.4 times the evaluation size of the dry run is +1,390 against +444 in the dry run: the increment scaled with data instead of shrinking.
- Order-3 cell concordance at 0.41–0.58 against nulls of 0.03–0.23.
- Negative controls: `v0.6 − Dense21` is −932.49, −347.93 and −700.88 with intervals wholly below zero.
- Honest reporting of the MLP deficit in §4 and of every non-gated row.

### Scope

- **Read in full:** `HANDOFF_05_WEFT_RIBO_AUDIT_2.md`; `VAL_DEV_PREREGISTRATION.md` and its diff at `a7ef4e4`; `AUDIT_STATE.md`; `ribo_v06_val_dev_s22_null_concordance.py`; `verify_audit2_parity.py`; `v06_val_dev_confirmatory_stdout.log`; the `LAB_NOTEBOOK.md` and `STATUS.md` diffs of `a7ef4e4` and `0d0fbca`; my Pass-3 log entry.
- **Read in part:** `ribo_v06_val_dev_runner.py` (digest-identical to the file I read in full at Pass 3; `main` re-read to line 640); `v06_val_dev_confirmatory.json` and `v06_val_dev_s22_null_concordance.json` (every gated and reported statistic, counts, L-BFGS status, by script; and whole-file equality with my reruns); `yeast_paralog_clusters.json` (policy, summary, split and flag counts); builder scratch files `commit_amend.py`, `commit_raw_unseal.py`, `inspect_audit2.py`, `diag_fold0_o3_vs_mlp.json` (uncommitted; cited as such).
- **Not read:** `v06_audit2_scorecard.json` line by line (regenerated and compared by digest; gates rescored independently); the engine and all `v01`–`v05` scripts (unchanged by digest); `ribo_v06_mlp_gpu_worker.py` and `ribo_v06_yeast_pass3.py` (unchanged by digest since Pass 3); `SPLIT_PROTOCOL.md`; `tracks/05_weft_ribo.md`; the rest of `LAB_NOTEBOOK.md`.
- **Run:** `verify_audit2_parity.py` in a scratch mirror; an independent gate scorer and handoff-table check; full reproductions of the confirmatory run and of the `S22` run with output outside the repo. The MLP worker wrote and removed its temporary files in the untracked `scratch/05_weft_ribo/`, as it does in every run.
- **Not done:** no cross-batch null concordance; no uncertainty interval for real-minus-null `r`; no MLP ensemble larger than the pinned three on `VAL_DEV`; no power estimate for `VAULT_FINAL`.
- **Literature:** none relied on.
- **Scope drift:** none.

### Go / No-Go

**GO to prepare the `VAULT_FINAL` pre-unseal check.** `VAULT_FINAL` stays sealed until that check is submitted and passed. The pre-unseal handoff must resolve `T05-S26` and be worded under `T05-S27`–`T05-S29`.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*


---

## Track 05 (`05_weft_ribo`) — `AUDIT 3` `VAULT_FINAL` pre-unseal check — 2026-12-08 — Verdict: **GO to run `ribo_v06_vault_final_runner.py --mode unseal_vault_final --confirm-audit2-preunseal-go` once, as written in §1 of `VAULT_FINAL_PREREGISTRATION.md`**, scored under the binding readings in `T05-S30`. `T05-S26`–`T05-S29` are resolved.

- **Audited:** commit `58bd9a4`. `HEAD` is `bd986c9`; no Track 05 file differs between them. Handoff: `HANDOFF_05_WEFT_RIBO_VAULT_PREUNSEAL.md`.
- **Prior steers:** `T05-S26`–`T05-S29` (`AUDIT 2`). The `[WAIVED — O.J.R.]` entries on `S4`/`S5`/`S6` were not re-litigated.
- **Read-only.** No pipeline file was edited. Auditor runs wrote only to the session scratchpad, with `PYTHONDONTWRITEBYTECODE=1`. `git status` is unchanged by this audit.
- **No `VAULT_FINAL` footprint was read.** My one script that touches `VAULT_FINAL` ORFs reads sequence and annotation only, and ran with `tarfile.open` replaced by a function that raises.

### Summary

The packet does what `S26` asked. The purge is defined from sequence alone and I recomputed it independently. The training set is declared. The concordance gate is scored against nulls computed in the same run. No MLP contrast is gated. The new runner, pointed at `DEV → VAL_DEV`, reproduces the committed `VAL_DEV` results exactly, and I reproduced that regression myself.

The part of the runner that only executes in unseal mode cannot be covered by the regression. I executed its pre-footprint assertions separately: all hold. Everything after them is the code path the regression exercises.

Nothing blocks the unseal. `T05-S30` fixes how the result is read. `T05-S31` and `T05-S32` are wording.

### 1. Locked digests

These are the files this GO covers. A change to any of them before the run voids it.

| File (`workspaces/05_weft_ribo/`) | SHA256 |
|---|---|
| `splits/VAULT_FINAL_PREREGISTRATION.md` | `cc4960ac6efdb9f297efae9c050d852a89cbc9e6a463f28f38fe53d468d44211` |
| `scripts/ribo_v06_vault_final_runner.py` | `fdc3947ef626aa577b916968716cb2c4eb76a318607445f981bbe2b9c31ae55e` |
| `splits/vault_final_paralog_purge.json` | `48b4ef3f1003127887cc755279d05897436d900872eab1c84494b6ba31f440e1` |
| `scripts/ribo_v06_vault_paralog_audit.py` | `49cc452dd17582d8517a5f8228ecab04cc68ae0683dbd7e132be5735a2586622` |
| `splits/yeast_paralog_clusters.json` | `d09f74993d16487feb4c35d33b9145c86b638aadd8fde53f6dd2be83634ffb01` |
| `scripts/ribo_v02_harmonic_skat_gate.py` (engine) | `0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1` |
| `scripts/ribo_v06_val_dev_runner.py` | `c82ac13582624ca2de04655262c491b7fcf2f4cf88b003879d34c0dd60dcdd1b` |
| `scripts/ribo_v06_mlp_gpu_worker.py` | `c1f187451e849cff3d1aeeca38604becef4d25f2c3289b5662a7a93befcaabb2` |
| `scripts/ribo_v06_yeast_pass3.py` | `90d73f11e6dabac60defbf98bd38573d86cde30f684a477a0d736ea86fafe938` |
| `results/v06_vault_runner_valdev_regression.json` | `93bf68c627c988d19970ebff018ffb239f067e235c978ce7dbf90cda6191a49c` |
| `scripts/verify_audit3_preunseal.py` | `67d22bee0d338492305a2ad7e2a00f3a506fb32194b89cdcd55033c0e2b47137` |

All 11 match handoff §1; the nine pinned inside the pre-registration match. `verify_audit3_preunseal.py`: **140/140**, exit 0. It writes nothing.

### 2. Prior-steer verification

| Steer | Status | Basis |
|---|---|---|
| `T05-S26` #1 purge | **RESOLVED** | `ribo_v06_vault_paralog_audit.py` opens the genome, the annotation and the paralog map only. Purge rule: the ORF's `family_id` is shared with any `DEV` or `VAL_DEV` ORF. 92 purged, 1,264 kept; AA 7-mer ≥ 0.20 removes 30 more, 1,234 kept. I recomputed the 92 from the paralog map and the AA 7-mer flags with the runner's own function: both equal the manifest ORF by ORF. The 1,264 primary ORFs fall in 1,259 families, none shared with training. The runner asserts every count and the per-ORF flags before it opens a footprint file. |
| `T05-S26` #2 training set | **RESOLVED** | `DEV + VAL_DEV`, 4,221 ORFs, stated in the pre-registration and asserted in the runner. |
| `T05-S26` #3 `S1` against in-run nulls | **RESOLVED** | The runner computes the four null contrasts in the same execution on each subset. Gate: real Pearson `r` strictly above the largest null `r`, for 3 statistics × 3 splits. Spearman is computed and reported for every cell. The fixed `r` bars and top-20 sign bars are dropped. |
| `T05-S26` #4 MLP | **RESOLVED** | No MLP contrast is gated in `score_vault_claims`; all six are reported with intervals. |
| `T05-S26` #5 dry run | **RESOLVED** | See §3. |
| `T05-S26` #6 candidate | **RESOLVED** | Primary unchanged. `Harm128Tri2 − Tri2` is three secondary rows that do not enter the verdict. |
| `T05-S27` `[WORDING]` | **RESOLVED** | `AUDIT_STATE.md`, `STATUS.md`, `LAB_NOTEBOOK.md` and the handoff header each state, beside "32/32", that the MLP gate was demoted before the unseal and would have failed (−253.92 against −43.30). `AUDIT_STATE.md` now carries `[S23 pre-unseal MLP_3seed demotion — O.J.R.]`. Residue → `S31`. |
| `T05-S28` `[WORDING]` | **RESOLVED in the tables; one sentence wrong → `S31`** | Spearman sits beside Pearson in Tables 2 and 3a; the thin cross-batch Order-2 rank margin (+0.0165) is stated; `Dense21 − O1` is in Table 3b for all three controls and subsets. |
| `T05-S29` `[WORDING]` | **RESOLVED** | The verifier compares table cells by position (all three subsets, `S2` intervals, sign and `|Z| ≥ 2` counts), recomputes the scorecard in memory and compares it before anything is written, and writes nothing. The stale Pass-3 phrases are absent from the new pre-registration. "Logically sealed" is used throughout. |

### 3. Regression parity — exact

- `v06_vault_runner_valdev_regression.json` equals `v06_val_dev_confirmatory.json` in `P1_pooled`, `P2_cross_batch`, `S1_disjoint_gene_cell_concordance`, `S2_negative_controls`, `subset_counts`, `frozen_hyperparams`, `env` and `engine_sha256`, and equals `v06_val_dev_s22_null_concordance.json` in all four null contrasts. `orf_counts` differs only by the added key `VAULT_FINAL_valid_single_exon: 0`.
- Its `runner_sha256` is the pinned runner digest. The runner was last written at 12:56:03 and the run began at ≈ 12:56:04 (JSON written 13:13:34, `elapsed_sec` 1,050.2).
- **Reproduction.** I ran the committed runner in `dev_val_regression` mode with `--out-path` in the scratchpad. The output equals the committed JSON in every field except `elapsed_sec` (1,012.6 s) and `prereg_sha256` (`null` in the committed file, because the pre-registration was finalised after it; `cc4960ac…` in mine).
- Embedded scorecard on `VAL_DEV`: 30/30 primary gates on both subsets, 3/3 secondary. All 18 real Spearman values also exceed their largest null.

### 4. The unseal-only path

The regression never executes the branch that admits `VAULT_FINAL`. I ran that branch's logic up to the point where footprints are opened, on sequence and annotation only:

| Assertion in the runner | Value found |
|---|---|
| `total_nuclear_orfs == 6008`, `vault_final_skipped == 0` | 6,008; 0 |
| `DEV` / `VAL_DEV` / `VAULT_FINAL` valid ORFs `== 2806 / 1415 / 1356` | 2,806 / 1,415 / 1,356 |
| training and evaluation ORF sets disjoint | disjoint |
| manifest keys equal the evaluation ORF set | equal |
| purged `== 92`, kept `== 1264` | 92; 1,264 |
| per-ORF AA 7-mer flag equals the manifest; kept `== 1234` | equal for all 1,356; 1,234 |

The unseal run will not stop on its own guards. After these lines the two modes share every statement. The loader is a third copy of the ORF parser; it returns the same `DEV` and `VAL_DEV` sets as the earlier two (regression parity) and the same `VAULT_FINAL` set as the paralog audit's copy (key equality above).

### 5. `VAULT_FINAL` seal — holds

- `results/v06_vault_final_confirmatory.json` and its stdout log do not exist.
- The regression reports `vault_final_skipped = 1465`, `VAULT_FINAL_valid_single_exon = 0`; the only `VAULT` token in that JSON is that key.
- Unseal mode refuses without the confirmation flag, refuses `--out-path`, and refuses if the output exists.
- No builder scratch file dated today reads footprints for `VAULT_FINAL`; the three new ones compare JSONs, render tables and commit.
- File evidence cannot prove that no unlogged run occurred. I found no trace of one.

### 6. Steers

**`T05-S30` `[BLOCKING]` — Binding readings for `AUDIT 3`.** No file change is needed and none is permitted.
1. **Inputs.** The runner records `input_sha256s`; it does not check them. `AUDIT 3` must show that the five recorded digests equal §1 above. A mismatch means the result is not the pre-registered one.
2. **One run.** The first complete execution is the result. A crash is reported with its log and not rerun without O.J.R.'s written decision. The raw JSON and stdout log are committed and pushed before any analysis script is started.
3. **`S2` scaling.** `P1 v06_vs_O1` in the `d1 vs d2` and `Swapped` rules is the value on the same subset.
4. **`S1`.** The null maximum is taken per statistic and per subset over the four pooled-design contrasts of the same run, and is compared with the pooled and both cross-batch real values. Pearson decides. Wherever a real Spearman value does not exceed its largest null Spearman value, the report says so in the sentence that states the gate result.
5. **Convergence.** No refit. If any final L-BFGS fit reports `success = False`, the gates that use that model are reported as unresolved and the run is not described as 30/30.
6. **Finality.** There is no held-out data after this. No alternative threshold, subset, metric, seed set or model run after the unseal may be described as confirmatory.

**`T05-S31` `[WORDING]` — Three statements in the handoff to correct in the `AUDIT 3` handoff.**
- §1 note: "the runner asserts and logs" the pre-registration digest. It logs it only (`S30` item 1).
- §2, `S28` row: "`Dense21` absorbs shared non-biological coverage shifts that `v06` avoids." `v0.6` contains the `Dense21` block; on `Swapped` it is still +165.61 above `O1`. The negative `v0.6 − Dense21` is the overfitting cost of the tripeptide block (`S24`), and `Swapped` is a treatment-by-batch interaction that may contain biology. Say: non-treatment contrasts carry transferable Order-2 structure worth 3–10% of the real Order-2 gain, and no Order-3 structure large enough to outweigh the overfitting cost.
- §2, `S27` row: "interpretable mechanistic". No mechanism is tested. The model is an additive decomposition into codon, amino-acid-pair and tripeptide terms; "interpretable" is supported, "mechanistic" is not.

**`T05-S32` `[WORDING]` — What the `VAULT_FINAL` result will and will not show.**
- Every penalty and comparator setting was tuned on training folds of about 2,250 ORFs and is applied unchanged to 4,221. That is the pre-registered design and it applies to the candidate and the comparators alike, but the GBDT gate is against a fold-0 configuration with 19 rounds at 1.9 times its tuning size. Say so where `v06_vs_GBDT` is reported.
- Pearson was chosen as the `S1` decision metric after `VAL_DEV` showed that the Order-2 cross-batch margin is 0.12–0.14 by Pearson and 0.014–0.030 by Spearman. The choice was made before the vault and is legitimate; state when it was made.
- The vault run trains on a different set from the `VAL_DEV` run. It tests whether the same claims hold again; the numbers are not expected to match.
- The record that O.J.R. authorised the `S23` demotion and the `DEV + VAL_DEV` training set is text written in builder commits.

### What holds

- A pre-registration, runner and purge manifest fixed by digest before any `VAULT_FINAL` footprint is read.
- A purge I reproduced independently, with no family shared between training and the primary evaluation set.
- A runner that reproduces the committed `VAL_DEV` result exactly, twice.
- An `S1` gate that carries its own null reference, and a gate list with no comparator chosen by direction.
- Unseal guards that I have shown will pass, so a stop after footprints are opened is not expected.

### Scope

- **Read in full:** `HANDOFF_05_WEFT_RIBO_VAULT_PREUNSEAL.md`; `VAULT_FINAL_PREREGISTRATION.md`; `ribo_v06_vault_final_runner.py`; `ribo_v06_vault_paralog_audit.py`; `verify_audit3_preunseal.py`; the Track 05 rows and diffs of `AUDIT_STATE.md`, `STATUS.md` and `LAB_NOTEBOOK.md` since `848434d`; my `AUDIT 2` entry.
- **Read in part:** `v06_vault_runner_valdev_regression.json` (block-by-block equality with the `VAL_DEV` JSONs and with my rerun; metadata; scorecard counts; the real-versus-null summary); `vault_final_paralog_purge.json` (summary and every per-ORF flag, by script); `yeast_paralog_clusters.json` (by script); builder scratch `check_reg.py`, and `render_preunseal_tables.py` and `commit_preunseal.sh` by keyword only (uncommitted).
- **Not read in this pass:** `ribo_v06_val_dev_runner.py`, the engine, the MLP worker, `ribo_v06_yeast_pass3.py`, `ribo_v05_yeast_paralogs.py` and all `v01`–`v04` scripts (unchanged by digest; the first was read in full at Pass 3); `SPLIT_PROTOCOL.md`; the rest of `LAB_NOTEBOOK.md`.
- **Run:** `verify_audit3_preunseal.py`; a full reproduction of the regression; the sequence-only pre-flight of the unseal branch; a block-equality comparison of the JSONs.
- **Not done:** no power estimate for any gate at `VAULT_FINAL` size; no check of how the frozen penalties behave at the larger training size; the unseal mode itself was not executed, and its shared code path is covered only by the regression.
- **Literature:** none relied on.
- **Scope drift:** none.

### Go / No-Go

**GO.** Run the authorised command in §1 of `VAULT_FINAL_PREREGISTRATION.md` once, unchanged. Commit and push the raw JSON and stdout log before any analysis. `AUDIT 3` is scored under `T05-S30` and worded under `T05-S27`, `T05-S31` and `T05-S32`.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*


---

## Track 05 (`05_weft_ribo`) — `AUDIT 3` (`VAULT_FINAL` confirmatory audit) — 2026-12-08 — Verdict: **`VAULT_FINAL` replication VERIFIED: 30/30 pre-registered primary gates pass on both subsets. The Order-3 claim is confirmed. Track 05 clears `AUDIT 3`, with its claims scoped by `T05-S33` and `T05-S34`.**

- **Audited:** raw commit `350e7b1` and handoff commit `9174935`. Handoff: `HANDOFF_05_WEFT_RIBO_AUDIT_3.md`.
- **Prior steers:** `T05-S30` (binding readings), `T05-S31`, `T05-S32`, and `T05-S27`. The `[WAIVED — O.J.R.]` entries on `S4`/`S5`/`S6` were not re-litigated.
- **Read-only.** No pipeline file was edited. Auditor runs wrote only to the session scratchpad. `git status` is unchanged by this audit.

### Summary

Tripeptide terms add held-out likelihood over the full amino-acid-pair model on gene families the model never saw, in the pooled design and in both cross-batch directions, and their cell-level effects recur on disjoint genes far above every null contrast. This held on `DEV`, on `VAL_DEV` and now on `VAULT_FINAL`. The result of record reproduces exactly from the locked code.

Two things bound what may be claimed:

1. **Order 2 is weaker evidence than Order 3 (`S34`).** Across batches, Order-2 cell concordance exceeds the largest null by Pearson (+0.10 to +0.12) but falls below it by Spearman. Non-treatment contrasts carry transferable Order-2 structure worth up to 16.7% of the real Order-2 gain. The handoff discloses the Spearman miss accurately.
2. **A 3-seed MLP predicts better in the pooled design (`S33`).** `v0.6 − MLP_3seed` is −500.97 [−703.41, −312.76], about twice the `VAL_DEV` deficit. Across batches the two are indistinguishable.

### 1. Provenance (`T05-S30` items 1, 2, 6)

| Check | Result |
|---|---|
| Five `input_sha256s` in the vault JSON | Equal to the digests pinned in my pre-unseal entry (engine, runner, pre-registration, paralog map, purge manifest). |
| The 11 locked files on disk | All unchanged since `58bd9a4`. |
| Raw JSON and log | `3228c5ab…e388` and `56d4f770…2bb1`; identical at `350e7b1` and at `HEAD`. |
| Order of events (UTC) | Pre-unseal GO 13:41:56 → run start ≈ 13:51:00 (JSON written 14:16:12, `elapsed_sec` 1,511.7) → raw commit 14:16:38 → first analysis script written 14:16:59 → verifier written 14:22:19 → handoff commit 14:23:03. |
| Counts | 6,008 nuclear ORFs; training 4,221; evaluation 1,356; 92 purged; 1,264 primary; 1,234 after the AA 7-mer screen. All as asserted. 934 genes in 931 families carry ≥ 20 reads in the pooled primary evaluation. |
| `verify_audit3_confirmatory.py` | **159/159**, exit 0. It writes nothing. |

**Reproduction.** I ran the committed runner in unseal mode, unchanged, with its output directory redirected to the scratchpad. The output equals the committed JSON in every field except `elapsed_sec` (1,523.5 s against 1,511.7). This is a check of the result of record, not a second result.

**What file evidence cannot show:** that the builder's run was the only one. I found no trace of another, and the 9 minutes between the GO and the run start are shorter than one run.

### 2. Convergence (`T05-S30` item 5)

33/33 final L-BFGS fits report `success = True` (7 in each of `P1`, `B1→B2`, `B2→B1`; 4 in each of the three controls). The largest iteration count is 1,402 of 2,500.

### 3. Gates (`T05-S30` items 3, 4) — 30/30 on both subsets

`score_vault_claims` recomputed in memory equals the embedded scorecard. I also scored the raw JSON with my own script.

| Family | Gates | `primary` | `aa7mer` |
|---|---|---|---|
| `P1` pooled, `ci_lo > 0` against six comparators | 6 | 6/6 | 6/6 |
| `P2` `B1→B2` (five by `ci_lo > 0`; `DenseTriEPA15` by point estimate) | 6 | 6/6 | 6/6 |
| `P2` `B2→B1`, `ci_lo > 0` against six comparators | 6 | 6/6 | 6/6 |
| `S1`, real Pearson `r` above the largest in-run null, 3 statistics × 3 splits | 9 | 9/9 | 9/9 |
| `S2`, three controls | 3 | 3/3 | 3/3 |

The claim that matters, on `primary` (three stages for comparison):

| Contrast | `DEV` dry run | `VAL_DEV` | `VAULT_FINAL` |
|---|---|---|---|
| `v0.6 − Dense21`, pooled | +444.31 [+352.05, +547.15] | +1,390.07 [+1,222.87, +1,564.07] | **+1,429.47 [+1,266.26, +1,607.11]** |
| `v0.6 − Dense21`, `B1→B2` | +262.57 | +924.35 | **+907.92 [+762.63, +1,059.71]** |
| `v0.6 − Dense21`, `B2→B1` | +214.69 | +584.79 | **+676.66 [+575.13, +790.59]** |
| `v0.6 − DenseTriEPA15`, pooled | +84.01 | +345.39 | **+288.59 [+206.19, +368.11]** |

- No ΔLL gate is close. The smallest lower bound is +88.01 (`B1→B2`, `v0.6 − DenseTriEPA15`), on the one gate that required only a positive point estimate.
- No sign reversal under the AA 7-mer purge; those values are 2–6% below `primary`.
- Secondary: `Harm128Tri2 − Tri2` is +24.21 [+12.74, +35.05], +18.08 and +28.24. Positive in all three designs on `VAL_DEV` and again here, and about 2% of the tripeptide increment.

**`S1` on `primary`:**

| Statistic | Real `r`: pooled / `B1→B2` / `B2→B1` | Largest null `r` | Real `ρ` | Largest null `ρ` |
|---|---|---|---|---|
| Order 2 | 0.7170 / 0.5719 / 0.5961 | 0.4735 | 0.4843 / **0.3613** / **0.3673** | **0.3708** |
| Order 3, EPA triad | 0.6518 / 0.5559 / 0.5450 | 0.2674 | 0.6033 / 0.5066 / 0.4865 | 0.2277 |
| Order 3, double triad | 0.5556 / 0.4695 / 0.4504 | 0.2125 | 0.4856 / 0.4065 / 0.3848 | 0.1832 |

The largest null is the `Swapped` contrast in every case. Order 3 clears it by 0.20–0.38 on either measure.

**`S2` on `primary`:**

| Control | `Dense21 − O1` | `v0.6 − O1` | `v0.6 − Dense21` | Rule that passed |
|---|---|---|---|---|
| `WT1 vs WT2` | +36.96 [−98.58, +169.07] | −664.20 | −701.16 [−837.80, −564.34] | interval of `v0.6 − O1` not above zero; increment ≤ 0 |
| `d1 vs d2` | +557.09 [+390.17, +724.47] | **+194.12 [+14.24, +376.54]** | −362.97 [−455.23, −272.52] | below 10% of `P1` (1.95%); increment ≤ 0 |
| `Swapped` | +1,425.14 [+1,212.70, +1,649.04] | +931.13 [+701.87, +1,163.44] | −494.01 [−632.19, −360.84] | increment ≤ 0; below 25% of `P1` (9.33%) |

The same-subset `P1` value was used (item 3). On `d1 vs d2` the interval of `v0.6 − O1` is strictly positive, so that control passed through its second clause, as the pre-registration allows.

### 4. Disclosure of the Order-2 Spearman miss (`T05-S30` item 4) — accurate

The handoff states it in the verdict line, in a paragraph of its own, in §2, and in the status cell of both affected rows of Table 2. All 18 quoted values match the JSON (`B1→B2`: 0.3613 / 0.3583 / 0.3669 against 0.3708 / 0.3657 / 0.3812; `B2→B1`: 0.3673 / 0.3631 / 0.3723). The shortfall is 0.003–0.014. `AUDIT_STATE.md`, `STATUS.md` and the notebook carry the same statement beside "30/30".

### 5. Wording steers

| Steer | Status | Basis |
|---|---|---|
| `T05-S27` | **COMPLIED** | The `VAL_DEV` "32/32" is accompanied by the demotion and the −253.92 against −43.30 failure in all four documents. |
| `T05-S31` | **COMPLIED** | "Logs, does not assert" is stated in §1. The `S2` paragraph now says what I asked. "Mechanistic" is gone; the model is described as an interpretable additive decomposition. |
| `T05-S32` | **COMPLIED** | §2 states the 1.9× training size and the fold-0, 19-round GBDT; that Pearson was chosen after `VAL_DEV` and before the vault; that the run tests the claims, not the numbers; and that O.J.R.'s authorisations are recorded in builder commits. |

Residue → `S33`.

### 6. Steers

**`T05-S33` `[WORDING]` — The neural comparator on `VAULT_FINAL`.**
- `AUDIT_STATE.md`, `STATUS.md` and the handoff's verdict line give "30/30" for the vault without the vault's own MLP result. Add beside it: `v0.6` trails the 3-seed MLP in the pooled design by −500.97 [−703.41, −312.76] (`aa7mer` −473.89 [−663.70, −286.28]).
- The notebook says `v0.6` "beats `MLP_3seed` point-wise across batches". The intervals are [−60.68, +300.62] and [−115.67, +217.11]. Say the two are indistinguishable across batches.
- Table 2 labels the ungated `MLP_1seed` rows "PASS". An ungated row has no pass. The 1-seed margins (+210.31, +337.05, +184.56) are against one seed of a model whose 3-seed ensemble is 711 better in the pooled design; report them as numbers and do not lead with "beats".
- What may be said: the additive model is interpretable and beats every structured comparator and the GBDT; a small neural ensemble predicts held-out footprints better when both batches are pooled.

**`T05-S34` `[WORDING]` — Order 2 and Order 3 are not confirmed to the same strength.**
- Order 3: held-out likelihood gain over all pairs in all three designs, no transferable gain on any control, and cell concordance far above every null on both measures. State it without qualification.
- Order 2: the likelihood gain over codons is large in all three designs (`Dense21 − O1` +8,549.19 pooled, +4,747.86 and +3,987.85 cross-batch). But non-treatment contrasts show transferable Order-2 gain of 6.5% (`d1 vs d2`) and 16.7% (`Swapped`) of the pooled figure, and cross-batch Order-2 cell concordance does not exceed the `Swapped` null by rank. Any manuscript statement about Order-2 cell-level effects must carry both facts. `Swapped` is a treatment-by-batch interaction and may contain biology; that is my inference and is not tested here.
- The pass of `d1 vs d2` came through the 10% clause with a strictly positive interval for `v0.6 − O1`. Report the interval where that control is cited.

**`T05-S35` `[WORDING]` — Carrying this forward.**
- Nothing run after `350e7b1` is confirmatory (item 6). That includes any larger MLP ensemble, any other concordance metric and any re-tuned comparator.
- `Harm128` is a replicated secondary finding of small size. It does not replace the primary model.
- The verifier's wording checks test whether tokens are present. They do not test what a sentence says; I read the four documents for that.
- The confirmed scope is yeast `GSE89704`, `eIF5Ad` against `WT`. The *E. coli* cohorts, cross-kingdom transfer and the Amari `2×2` claims remain outside it.

### What holds

- One raw result, committed before analysis, from inputs whose digests match the pre-unseal lock, which I reproduced exactly.
- 30/30 gates on `primary` and on `aa7mer`, none marginal, all fits converged.
- The Order-3 increment at three independent stages, in pooled and cross-batch designs, unchanged by homology purging.
- Controls that behave as controls for Order 3: the tripeptide increment is negative on all three, with intervals wholly below zero.
- Accurate disclosure of the Spearman miss and of every ungated row.

### Scope

- **Read in full:** `HANDOFF_05_WEFT_RIBO_AUDIT_3.md`; `verify_audit3_confirmatory.py`; `v06_vault_final_confirmatory_stdout.log`; the Track 05 diffs of `AUDIT_STATE.md`, `STATUS.md` and `LAB_NOTEBOOK.md` since `d5edee3`; my pre-unseal entry.
- **Read in part:** `v06_vault_final_confirmatory.json` (every gated and reported statistic, counts, digests and L-BFGS status by script; whole-file equality with my rerun).
- **Not read in this pass:** the runner, the pre-registration, the purge manifest and all other locked files (unchanged by digest; read at the pre-unseal check); the builder's uncommitted scratch scripts `render_audit3_tables.py`, `commit_vault_raw.sh`, `commit_audit3_handoff.sh` (timestamps only); the rest of `LAB_NOTEBOOK.md`.
- **Run:** `verify_audit3_confirmatory.py`; an independent gate scorer; a membership check of all 461 decimal numbers in the handoff against the vault JSON (the exceptions are `VAL_DEV` figures, thresholds and percentages); a full reproduction of the vault run with output outside the repo. The MLP worker wrote and removed its temporary files in the untracked `scratch/05_weft_ribo/`.
- **Not done:** no uncertainty interval for real-minus-null correlations; no cross-batch null concordance; no MLP ensemble beyond the pinned three; no analysis of why the MLP leads pooled and not across batches.
- **Literature:** none relied on.
- **Scope drift:** none. No model auditing, nucleosome phasing or CRISPR data.

### Verdict

**`AUDIT 3` PASSED.** The pre-registered confirmation holds on `VAULT_FINAL`. Track 05 may proceed past `AUDIT 3`; `T05-S33`–`T05-S35` bind the wording of the state files and of any manuscript.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

