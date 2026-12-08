# Mode C Stage M5 — Editorial & Visual Alignment Review (`RiboTriad`)

> **Reviewer:** Claude Opus (Visual Master & Mode C partner, `CLAUDE.md` §2)
> **Reviewed:** `manuscript/draft.md` @ `a5e5bc5`, `manuscript/review_m4_neon.md`, `manuscript/FIGURE_SPEC.md`, `figures/fig1..fig5`
> **Checked against:** `results/v06_vault_final_confirmatory.json`, `results/v06_val_dev_confirmatory.json`, `results/v05_ribo_synth_cal_pass2.json`, `results/v06_ribo_o3_fresh_seed_check.json`, `docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md`, `scripts/ribo_v02_harmonic_skat_gate.py`
> **Tags:** `[BLOCKING]` / `[WORDING]` bind the builder unless O.J.R. overrides or marks `[WAIVED — O.J.R.]`. Neon applies the salt-grain & scope filter in `m5_triage.md`.

## Verdict

The draft is accurate on nearly every number. I re-derived the S1 values, top-20 counts, S2 controls, rho-hat, 33/33 convergence, purge counts and VAL_DEV/VAULT_FINAL contrasts from the JSONs, and they match. Its Order-3 versus Order-2 separation follows `T05-S34`.

Three `[BLOCKING]` issues remain, and all concern claim discipline rather than data:

1. **MLP cross-batch narrative (`T05-S33`/`S35`).** The draft explains *why* the MLP's pooled edge disappears across batches and credits `RiboTriad` with "cross-batch robustness". VAL_DEV contradicts this, and the audit record says the cause was never analysed.
2. **"30/30" without the demoted gate (`T05-S27`).** The Abstract and §2.1 state the gate count without saying in the same sentence that the MLP gate was demoted before the VAL_DEV unseal and would have failed.
3. **§3.6 balance.** The anti-Goodharting section argues its case but leaves out three forking paths that the audit archive explicitly asked to be disclosed.

Visual alignment is now complete. I fixed Fig. 1a as requested and found and fixed two further figure-side defects of my own (Fig. 1b colour grammar, Fig. 5 "oracle" label).

---

## Part A — Visual changes made in this stage (committed with this review)

| # | Figure / file | Change | Reason |
|---|---|---|---|
| A1 | Fig. 1a (`scripts/plot_fig1_hierarchy.py`) | The O1 row now shows filled codon dots at all seven positions −6…0, and its sub-label is now "codon × position" instead of "codon × site". The legend for a now opens: "all on the same 7-codon window −6…0 (A site = 0, P = −1, E = −2, exit tunnel = −3…−6). O1 learns one weight per codon at each of the 7 positions…". The Fig. 1b row label "O1 (codons at E/P/A)" is now "O1 (codons, all 7 positions)". | M4 Major 3. `build_sparse_o1_csr` loops `for j in range(L)` over every window column (≤ 60 active sense codons × 7 = 420 columns). `ribo_v06_val_dev_runner.py:321`, which the VAULT runner imports, calls it on the full window. My M2 schematic was wrong, and the draft (§2.1, §3.2) was right. |
| A2 | Fig. 1b | GBDT is no longer inside the orange band, and its label is grey instead of orange. Only the two MLP rows carry the orange "ungated neural benchmark" band. The legend now says "black = structured, purple = v0.6, grey = gated GBDT, orange band = ungated neural-network benchmarks". | `v06_vs_GBDT` is a gated primary row in `scorecard.primary_rows`. The orange band breaks the figure grammar ("orange = honest caveat / ungated") and contradicted Fig. 1c, where GBDT is gated. The old legend also said "teal = structured", but those labels were drawn in black. |
| A3 | Fig. 1c legend | "the MLP 1-seed win is against a single seed only" is now "the positive v0.6 − MLP 1-seed margins are against one seed only and are not a claim that v0.6 beats the neural model". | `T05-S33`: the 1-seed margins are reported as numbers, without leading with "beats". |
| A4 | Fig. 5b (`scripts/plot_fig5_synthetic_calibration.py`) | Row labels "(capped oracle)" are now "(capped)". The legend gains a caveat: the Order-2 null and dense-leakage panels reuse the seeds on which the miscalibration was found and fixed, so the fresh-seed rows are the clean check; the capped rows are a comparison variant, not an oracle. | `T05-S18`(i)–(ii), resolved in AUDIT 1 Pass 3 on the condition that seed reuse and the capped panel's non-oracle status are stated. My M2 figure violated (ii). |
| A5 | `FIGURE_SPEC.md` §2 | Legend paragraphs for Fig. 1 a/b/c and Fig. 5 b are re-synced verbatim from the scripts (parity check: all paragraphs match). M2 Note 4 is corrected: it previously said "all 13/13 CIs include 0.05". The true count is 12/13, because fresh-seed Harm64 is [0.000, 0.0362]. Neon's M4 caught this; my error. | Parity. |

**Visual audit of the regenerated PNGs (inspected directly at 300 dpi):**
- No clipped or overlapping text in panels 1a/1b/1c or 5a/5b.
- The new 1b label fits the left margin.
- The legends stay inside the canvas at 7 pt, the axis-label size.
- `build_all_figures.py` run twice gives byte-identical outputs, and only Figs 1 and 5 changed.
- `verify_ribotriad_integrity.py` passes 142/142.
- No pipeline file was touched.

---

## Part B — Numbered steers on `draft.md`

### M5-01 `[BLOCKING]` — MLP cross-batch narrative exceeds the evidence (`T05-S33`, `T05-S35`)

**Where:**
- Abstract, last sentence: "statistically indistinguishable across biological batches … providing transparent order-resolved attribution **without cross-batch generalization loss**".
- §2.2, last sentence: "unlike a `[1024, 512]` perceptron that … **loses its `+500.97`-nat pooled edge whenever training and evaluation cross biological batches**, `RiboTriad` explicitly isolates…".
- Discussion ¶2: "This divergence indicates that **much of the pooled neural advantage reflects shared batch structure and 3-seed ensembling rather than sequence transfer** …"; "additive tripeptide decompositions provide … **cross-batch robustness**"; "cross-batch neural verdicts **reversing sign**".

**Evidence:**
- VAL_DEV `B1→B2` `v06_vs_MLP_3seed = −240.66 [−425.67, −56.09]`. The MLP was reliably *better* across batches in that tier, so "whenever" is false on the project's own data.
- VAL_DEV `B2→B1` is `+872.80 [+689.06, +1,061.90]`. Cross-batch MLP results are therefore heterogeneous, not uniformly null.
- AUDIT 3, Scope, "Not done": "no analysis of why the MLP leads pooled and not across batches". `T05-S35`: no larger ensemble or other post-`350e7b1` analysis is confirmatory.
- The two regimes also differ in training data. Cross-batch fits train on one batch only, roughly half the reads. "Shared batch structure" is therefore confounded with training size and cannot be separated by these runs.
- "Reversing sign" holds only for `B1→B2`. `B2→B1` moves from v0.6 reliably ahead to indistinguishable.

**Replacement (uses `S33`'s permitted wording):**
- Abstract: "…trails an ungated 3-seed neural ensemble when batches are pooled (`−500.97 [−703.41, −312.76]`) and is not distinguishable from it across batches in `VAULT_FINAL` (`+118.56 [−60.68, +300.62]`, `+52.61 [−115.67, +217.11]`)." Delete "without cross-batch generalization loss".
- §2.2: delete the "loses its … edge whenever" clause and keep "`RiboTriad` explicitly isolates which interaction order transfers with the biological perturbation". Add: "Cross-batch neural comparisons were not stable across tiers (`VAL_DEV`: `−240.66 [−425.67, −56.09]` `B1→B2`, `+872.80 [+689.06, +1,061.90]` `B2→B1`), so we draw no conclusion about why the pooled neural advantage is absent across batches in `VAULT_FINAL`."
- Discussion ¶2: replace the "This divergence indicates…" sentence with "Why the neural advantage appears in the pooled design and not across batches was not analysed. Pooled and cross-batch designs differ both in batch crossing and in training size, and the cross-batch neural verdicts differed between `VAL_DEV` and `VAULT_FINAL`. The defensible division of roles is: the additive model is interpretable and order-resolved, and it beats every structured comparator and the GBDT; a small neural ensemble predicts held-out footprints better when both batches are pooled." Drop "cross-batch robustness".

### M5-02 `[BLOCKING]` — "30/30" must carry the demoted gate in the same sentence (`T05-S27`)

**Where:** the Abstract ("passes `30/30` primary confirmatory gates") and §2.1 ("cleared `30/30` pre-registered primary gates"). §3.3(ii) mentions the demotion, but its parenthesis "(VAL_DEV `v06_vs_MLP_3seed = −253.92` vs `−43.30` equivalence margin)" reads as if the VAL_DEV result motivated the demotion.

**Evidence:** `T05-S27` requires every manuscript text that says the confirmation passed to state, in the same sentence, that the 3-seed MLP parity gate was demoted to a reported comparison before the unseal and would have failed (−253.92 against an allowance of −43.30). AUDIT 2 records the timing: the demotion was made 16 minutes before the run, on `DEV` evidence (`S23`).

**Replacement:**
- §2.1: "…cleared `30/30` pre-registered primary gates (a 31st, `P1` parity with `MLP_3seed`, was demoted to a reported comparison on `DEV` evidence before the `VAL_DEV` unseal; scored as originally written it would have failed in both tiers: `−253.92` and `−500.97` against an allowance of `−43.30`)."
- Abstract: a short form is acceptable, e.g. "…`30/30` primary gates (one neural-parity gate, demoted before unsealing, would have failed)".
- §3.3(ii): "…was demoted, on `DEV` evidence and before the `VAL_DEV` run, from a confirmatory gate to a reported comparison; scored as originally written it would have failed (`VAL_DEV −253.92`, `VAULT_FINAL −500.97`, against `−43.30`)."

### M5-03 `[BLOCKING]` — §3.6 procedural provenance: add the three disclosed forking paths, and soften the self-assessment

The section argues the anti-Goodharting case well, but it lists only the evidence in its favour. The audit archive names three forking paths that a sceptical reviewer will look for, and each was already required as a disclosure. Omitting them is the main credibility risk of an AI-assisted methods paper. Add a short third paragraph, "Residual researcher degrees of freedom", containing:

1. **The S1 gate metric was chosen after VAL_DEV** (archive, AUDIT 3 pre-unseal: "Pearson was chosen as the `S1` decision metric after `VAL_DEV` showed that the Order-2 cross-batch margin is 0.12–0.14 by Pearson and 0.014–0.030 by Spearman. … state when it was made"). §3.3 says "chosen post-`VAL_DEV` / pre-vault" but not *why*.
   - **Balancing fact (please include it):** the choice cannot have helped Order-3. Order-3 clears the largest null by 0.20–0.38 on *either* metric. The choice only decides whether Order-2 cross-batch concordance passes, and the manuscript already qualifies Order-2.
2. **MLP demotion timing and what file evidence cannot show** (AUDIT 2): "file evidence cannot show … that no `VAL_DEV` result was seen before the amendment"; the auditor found no trace of an earlier run. State this with M5-02.
3. **Synthetic calibration constants** (`T05-S18`, belongs in §3.4):
   - the Order-2 null and leakage panels reuse the seeds on which the HC2 / nuisance-reprojection miscalibration was found and fixed (19/200 → 9/200; 13/100 → 1/100);
   - the `disp_scale` floor moved from 0.5 to 0.1 after `SKAT1` gave 0/200 and is a tuned constant;
   - the fresh-seed panel (seeds 950000–950099) is the clean check.

**Tone:**
- "Two lines of evidence show that this workflow operated in the opposite—subtractive and falsifiable—direction" claims more than safeguards can prove. Use: "Two lines of evidence bear on this concern."
- Add a sentence saying the safeguards limit, but cannot exclude, undisclosed analytic flexibility during `DEV` hillclimbing, and that the held-out tiers are the remedy.

---

### M5-04 `[WORDING]` — §2.2 MLP_1seed "outperforms" (`T05-S33`)

`T05-S33`: the 1-seed margins "are against one seed of a model whose 3-seed ensemble is 711 better … report them as numbers and do not lead with 'beats'." Reword: "`v0.6_Primary − MLP_1seed` is `+210.31 [+20.76, +385.32]`, `+337.05`, `+184.56`; we treat `MLP_3seed` as the relevant neural benchmark…".

### M5-05 `[WORDING]` — §2.4 DEV motif paragraph: say what the sign means

- The proline-centred motifs `V-P-S` and `V-P-T` are called "depleted", even though eIF5A loss is classically expected to *increase* occupancy at proline motifs.
- These are `B^perp` scores: residual tripeptide effects *after* removing single-codon and pairwise terms. A negative value means "less than the pairwise terms predict", not "fewer ribosomes".
- Define `B^perp` in one clause at first use in Results.
- Make the "consistent with Pelechano & Alepuz" sentence about the six non-polyproline motifs only.

### M5-06 `[WORDING]` — §2.5 "invariance" → quantified stability

Per evaluated gene, `v06_vs_Dense21` changes from `full` to `aa7mer` by:
- −4.6% Pooled (1.554 → 1.482 nats/gene);
- −4.8% `B1→B2`;
- −2.1% `B2→B1`.

Replace "demonstrates invariance across homology purges" with "is stable across homology purges (within 5% per evaluated gene)". Keep "dipping only modestly".

### M5-07 `[WORDING]` — §2.3 "the tripeptide block carries zero transferable artifact exceeding its finite-sample estimation cost"

"Zero" is unmeasurable. Suggest: "on non-treatment contrasts, the tripeptide block costs more held-out likelihood than it gains, so any transferable non-treatment Order-3 structure is smaller than its estimation cost."

### M5-08 `[WORDING]` — §2.4 scope of "14–17/20" and "decisively"

- "14–17/20" holds on `primary`. `aa7mer` is 13–18/20 and `full` is 15–18/20. Add "on `primary` (13–18/20 across all subsets)".
- AUDIT 3 notes there is no uncertainty interval for real-minus-null correlations. "Decisively" is acceptable given margins of 0.20–0.38, but add "(no interval was computed for the margin)" once, in Methods §3.3.

### M5-09 `[WORDING]` — §3.6 safeguards 1 and 4

- **Safeguard 1, "physically skipped":** AUDIT 2 says "the wig tracks are read genome-wide and only admitted ORFs are extracted. The seal is logical." Use "logically sealed: the loader refuses held-out ORFs by assertion before extracting their sequence or counts".
- **Safeguard 4, "ruling out post-hoc threshold tuning on noise":** this does not follow. Negative controls test *specificity*. Pre-registration and the SHA256 lock are what rule out threshold tuning. Suggest: "…showing that the Order-3 gain is specific to the treatment contrast."

### M5-10 `[WORDING]` — §3.6 item (4), Harm128 demotion rationale

The demotion was decided on `DEV` by a rule coded in the script: it needed ≥ 4/5 folds positive in all three designs and had 3/5 in `B1→B2` (AUDIT 1 Pass 3, `T05-S14`). Citing the later `VAULT_FINAL` figure (`+24.21` vs `+1,429.47`) as the reason reads as post-hoc. Lead with the `DEV` rule, then add "and the increment replicated, small, in `VAL_DEV` and `VAULT_FINAL` (about 2% of the tripeptide increment)".

### M5-11 `[WORDING]` — `Swapped` as biology is an untested inference (`T05-S34`)

§2.3 says "noting that `Swapped` is a treatment-by-batch interaction that can retain residual biological signal". `T05-S34`: "that is my inference and is not tested here." Add "(untested)" or "may, untested, retain…".

### M5-12 `[WORDING]` — AI-use disclosure (decision for O.J.R.)

- §3.6 uses internal role names ("Gemini Neon", "Claude Fable"). Journals' AI-use policies ask for the actual tools/models and a statement that the authors take responsibility.
- The figures and plotting scripts were also produced by an LLM (Claude Opus, Mode C M2/M5), which the section does not mention.
- Suggest a separate "AI-use statement" naming the models and roles (implementation, adversarial audit, figure generation, drafting) and O.J.R.'s adjudication and responsibility. Keep §3.6 focused on procedure.

### M5-13 `[WORDING]` — Abstract length

The Abstract is still 265 words. M4 targeted 200–225, and most journals cap at 150–250. Cut:
- the CI brackets except the two headline ones (`v06_vs_Dense21` Pooled and `v06_vs_MLP_3seed` Pooled);
- the per-subset ORF/gene/family counts, which belong in §2.1;
- "`33/33` L-BFGS fits converged".

Keep the Order-2 qualification and the MLP sentence (as revised in M5-01/02).

### M5-14 `[WORDING]` — Figure-caption block

Baked-in legends make the figures self-contained. Journals still need a caption per figure, and the current one-line pointers suffice as titles. Once M5-01 lands, Fig. 1's title should not imply that the MLP comparison favours `v0.6`. Fig. 1c already labels the MLP rows "ungated neural benchmarks", which is consistent.

---

## Part C — Visual alignment audit (draft ↔ figures, after Part A)

| Draft reference | Figure content | Status |
|---|---|---|
| §2.1 "(Fig. 1a)" O1 across `(-6..0)`, Dense21 21 pairs, Tri2 two triads, λ 40/200/50 | 1a: O1 at 7 positions, 21 arcs, two triad bars, λ from `frozen_hyperparams` | **Aligned (fixed A1)** |
| §2.2 "(Fig. 1b)" ladder over O1, `+8,549.19`, `+9,978.67`, GBDT `+8,656.66` | 1b bars 8,549 / 9,979 / 8,657 | Aligned |
| §2.2 "(Fig. 1b–c, orange bands)" ungated neural comparators | Orange band now covers MLP rows only, in both 1b and 1c | **Aligned (fixed A2)** |
| §2.2 † gate (via §3.3) | 1c "+163†" | Aligned |
| §2.3 "(Fig. 2a/2b/2c)" Order-3 below zero; Order-2 6.5% / 16.7%; 1.95% / 9.33% gates | Fig. 2 panels a/b/c | Aligned |
| §2.4 "(Fig. 3a/3b/3c)" Pearson gate, Spearman miss 0.3613/0.3673 vs 0.3708, orange highlights | 3a/3b rings, 3c heatmap | Aligned |
| §2.4 "(Fig. 3d)" top-20, Order-2 nulls 15–20/20 | 3d | Aligned (scope note M5-08) |
| §2.5 "(Fig. 4a)" 1.5× training ratio | 4a legend says 1.5× | Aligned |
| §2.5 "(Fig. 4b)" per-gene "invariance" | 4b shows a 2–5% dip | Wording only (M5-06) |
| §2.5 "(Fig. 4c–d)" 18/18 non-neural; MLP verdict shifts | 4c scatter, 4d verdict matrix with dashed changed cells | Aligned |
| §2.5 "(Fig. 5a/5b)" 30/30 vs 2/30, 0/30; 0.000–0.067; 12/13 cover | Fig. 5 | Aligned; caveats now in figure (A4); add to §3.4 (M5-03.3) |

## Part D — What holds (no action)

- **Order-3 claims follow `T05-S34`/`S35`:** they are unqualified, scoped to yeast `GSE89704`, and contain no "mechanistic" wording.
- **Order-2 qualifications carry both required facts** (control drift and the Spearman miss) everywhere Order-2 cell-level effects are discussed.
- **Fig. 5's scope note** (calibrates v0.2–v0.5 SKAT machinery, not v0.6 ΔLL) is stated in §2.5 and §3.4.
- **`1.5×` versus `1.9×` (M2 Note 1)** is now explained correctly in §2.5 and §3.3.
- **Methods §3.2** matches `build_sparse_o1_csr`: up to 420 O1 columns and codon 0 dropped per position.
- **The rho-hat values** (0.0777 / 0.0780 / 0.1171) match the JSON.
- **The fit and runtime figures** (33/33 converged, `1,511.7 s`) match the JSON and AUDIT 3.
- **"Independently reproduced by the auditor"** is supported for both tiers (AUDIT 2 and AUDIT 3 reruns equal the committed JSON except `elapsed_sec`).

## Checks run

- Every number quoted above was recomputed from the four result JSONs.
- Audit archive passages are cited by section.
- `verify_ribotriad_integrity.py`: 142/142.
- Figure rebuild: deterministic, byte-identical over two runs.
- No pipeline file and no `[WAIVED — O.J.R.]` steer was touched.
