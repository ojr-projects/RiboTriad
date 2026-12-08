# Mode C Stage M4 — Independent Big-Picture Sense Check (`RiboTriad`)

> **Reviewer:** Clean-context `research` subagent (`Independent M4 Manuscript Reviewer`, `4dbff21e`)  
> **Reviewed Commit / Inputs:** `manuscript/draft.md`, `manuscript/FIGURE_SPEC.md`, `AGENTS.md`, `results/v06_vault_final_confirmatory.json`, `results/v06_val_dev_confirmatory.json`, `results/v05_ribo_synth_cal_pass2.json`, `results/v06_ribo_o3_fresh_seed_check.json`

## Overall M4 Verdict

`manuscript/draft.md` is unusually rigorous, statistically transparent, and closely faithful to the frozen `VAULT_FINAL`, `VAL_DEV`, and synthetic-calibration artifacts (`0` "mechanistic" slips, exact Order-3 unqualified vs. Order-2 qualified separation, and full disclosure of the `MLP_3seed` pooled deficit and cross-batch parity). Its pre-emptive framing of AI-assisted hillclimbing and adversarial auditing in Methods §3.5 is persuasive and well-contained without hijacking the biological paper. However, before advancing to M5/M6, the manuscript has **five substantive gaps/parity bugs** that meaningfully weaken its biological payoff or accuracy: (1) it promises "transparent, residue-resolved attribution" yet never names a single concrete tripeptide motif (e.g., top replicated `(-2,-1,0)` and `(-3,-2,-1)` motifs); (2) a direct parity error in Results §2.5 claims "all `13/13` exact 95% Clopper–Pearson intervals covering `0.05`", whereas `fresh_seed` `Harm64` (`0/100`, `[0.000, 0.0362]`) lies strictly below `0.05`; (3) an unresolved factual mismatch remains between `draft.md` (`O1` covers all 7 positions `-6..0`) and `FIGURE_SPEC.md` §2 Fig. 1a's baked-in legend (`O1` at E, P, and A sites only); (4) the Abstract (`~301` words) is an overly dense number dump while the `v0.6_Primary` vs. `MLP_3seed` methodological payoff and the `Fig. 5` synthetic-calibration transition need sharper framing; and (5) a few subtle wording/parity slips (`Order-3 cancels it completely`, `122 aa7mer-overlapping ORFs`, `20/20` sign concordance across all subsets) require tightening.

---

## Major / Substantive Issues

1. **Missing Biological Payoff — Zero Concrete Tripeptide Motifs Shown (`Abstract`, `Results §2.4`, `Discussion`)**
   - **Issue:** The manuscript promises residue-resolved attribution yet never names a single concrete tripeptide sequence.
   - **Recommended Fix:** Add concrete, frozen-artifact-verified `DEV`-split tripeptide examples (clearly labeled as `DEV`-split examples from `v02_ribo_yeast_dev.json` rather than `VAULT_FINAL` confirmatory outputs, preserving `T05-S35`) and temper `VAULT_FINAL` attribution phrasing accordingly.

2. **Factual Parity Error on Synthetic Clopper–Pearson Intervals (`Results §2.5`)**
   - **Issue:** `draft.md` claimed `"all 13/13 exact 95% Clopper–Pearson intervals covering 0.05"`, whereas `results/v06_ribo_o3_fresh_seed_check.json` `harm64` has `0/100` (`[0.0, 0.0362]`), which lies strictly below `0.05`.
   - **Recommended Fix:** State accurately that `10/13` point estimates are $\le 0.05$ and all `13/13` exact 95% Clopper–Pearson lower bounds are $\le 0.05$ (`12/13` covering `0.05`, with fresh-seed `Harm64` `[0.000, 0.0362]` conservatively below `0.05`).

3. **Unresolved Manuscript-vs-Figure Mismatch on `O1` Scope + Leftover Working Note (`Results §2.1`, `Methods §3.2`, `Figure Captions`, `FIGURE_SPEC.md` §2)**
   - **Issue:** `draft.md` states `O1` covers all 7 positions `-6..0` (verified in `build_sparse_o1_csr`), whereas Fig. 1a's baked-in legend says `O1` covers only `E, P, and A sites`; also remove the leftover `(Note for M5 visual alignment: ...)` from `draft.md`.
   - **Recommended Fix:** Flag Fig. 1a for Opus in M5 and remove the internal working note from `draft.md`.

4. **Sharpening the `v0.6_Primary` vs. `MLP_3seed` Methodological Payoff (`Introduction`, `Results §2.2`, `Discussion`)**
   - **Issue:** Make explicit *why* `RiboTriad` adds value when `MLP_3seed` leads Pooled by `+500.97` nats.
   - **Recommended Fix:** State explicitly that `RiboTriad` isolates which sequence order is treatment-specific (exposing `Dense21`'s control drift while certifying `Tri2_min1`), whereas `MLP_3seed`'s entire pooled edge vanishes across independent batches and flips sign across vaults, implicating batch-specific structure and 3-seed ensembling (`~711` nats over `MLP_1seed`).

5. **Overstated / Imprecise Phrasing on Order-3 Cancellation, Purge Counts, and `full` Sign Concordance (`Results §2.3`, `§2.4`, `§2.5`)**
   - **Fixes:** (a) Replace `"Order-3 cancels it completely"` with `"the Order-3 increment (v06_vs_Dense21) collapses strictly below zero across all three controls"`; (b) clarify `122` is cumulative (`92` paralogs + `30` additional `aa7mer`-overlapping ORFs); (c) qualify `20/20` sign concordance as `primary` and `aa7mer` (`19–20/20` on `full`, since `full` `B2→B1` is `19/20`).

6. **Abstract Density & `Fig. 5` Narrative Placement (`Abstract`, `Results §2.5`, `Methods`)**
   - **Fixes:** Trim Abstract to ~200–225 words; open the Fig. 5 paragraph by linking `v0.6`'s quasi-binomial cap directly to Fig. 5's calibration; split synthetic calibration into its own Methods subsection (§3.4).

---

## Minor / Editorial & Notation Fixes (All Integrated)

1. Rename baseline factor $\lambda_{g,s}$ in Methods §3.2 to $b_{g,s}$ to avoid collision with ridge penalties $\lambda_j$.
2. Fix `S1` `O1` description in Methods §3.3 (`encode_order1_design` encodes all 7 positions `-6..0`, up to `420` columns—remove erroneous `183/420`).
3. Fix LaTeX math formatting (`$\mathcal{B}^\perp$`, `$\lambda = 10.0$`).
4. Remove internal `(T05-S23)` ticket tag from Methods prose.
5. Clarify the two 3-face triads share `(-2,-1)` (5 unique AA pairs across both windows).
6. Reword `"DEV → VAL_DEV regression"` → `"zero-diff VAL_DEV regression check (140/140 pre-unseal checks)"`.
7. Mention `DEV`-tuned 20+-configuration grid in Methods §3.3 when introducing the `[1024, 512]` MLP.
8. Mention `min_cell_n = 1` vs `15` alongside `(-3,-2,-1)` in Discussion.
9. Add `scripts/build_all_figures.py` to Code and Data Availability.
10. Verify `DEV`/preprocessing details (`89.6%` from `0.8955`, exact RPM quanta `0.0437 / 0.0885 / 0.0344 / 0.0654`, `1,511.7s` raw runtime + `"exact independent reproduction by the auditor"`).

---

## Integration Resolution Log (Neon, Post-M4)

- **Integrated into `manuscript/draft.md`:** Major items **1, 2, 4, 5 (5a–5c), 6 (6a–6b)** and all **10 Minor fixes** integrated directly.
- **Handed off to Claude Opus (Mode C Stage M5):** Major item **3** (aligning `figures/fig1_hierarchy_generalization.{png,pdf}`, `scripts/plot_fig1_hierarchy.py`, and `manuscript/FIGURE_SPEC.md` §2 legend so Fig. 1a accurately reflects `O1` across all 7 positions `-6..0`, matching `build_sparse_o1_csr`).
