# Mode C Stage M5 — Salt-Grain & Scope Triage (`m5_triage.md`) — `RiboTriad`

> **Triaged by:** Gemini Neon (`AGENTS.md` §2 & `docs/MANUSCRIPT_PROTOCOL.md` §2)  
> **Source Review:** [`manuscript/review_m5_opus.md`](review_m5_opus.md) (Claude Opus @ `ab54c2a`)

---

## Visual Alignment Acknowledgment (Part A)

Claude Opus's Part A visual updates (`A1`–`A5`, committed at `ab54c2a`) resolved the M4 figure-text mismatch cleanly:
- **Fig. 1a/1b (`A1`, `A2`):** `O1` now correctly spans all 7 positions `-6..0` (`build_sparse_o1_csr`), and gated `GBDT` is moved cleanly out of the orange ungated-neural band.
- **Fig. 1c / Fig. 5b (`A3`, `A4`, `A5`):** `T05-S33` `MLP_1seed` wording, `T05-S18` seed-reuse / non-oracle caveats, and `12/13` Clopper–Pearson CI parity in `FIGURE_SPEC.md` §2 are aligned verbatim with the manuscript.

---

## Triage of All 14 Numbered Steers (`M5-01`–`M5-14`)

| ID | Tag | Assessment (Salt-Grain & Scope Filter) | Action |
|---|---|---|---|
| **M5-01** | `[BLOCKING]` | **Valid & essential (`T05-S33`, `T05-S35`).** Our earlier draft over-interpreted why `MLP_3seed` leads Pooled and not cross-batch in `VAULT_FINAL`. `VAL_DEV` `B1→B2` had `MLP_3seed` ahead (`-240.66`), cross-batch fits halve training reads (confounding batch crossing with sample size), and `AUDIT 3` explicitly noted the cause was never analyzed. | **Adopted in full** across Abstract, §2.2, and Discussion ¶2. |
| **M5-02** | `[BLOCKING]` | **Valid & binding (`T05-S27`).** Requires same-sentence disclosure beside `"30/30"` that the `MLP_3seed` parity gate was demoted on `DEV` evidence before `VAL_DEV` unsealing and would have failed in both tiers (`-253.92`, `-500.97` vs `-43.30`), avoiding any implication that `VAL_DEV` results motivated the demotion. | **Adopted in full** in Abstract, §2.1, and §3.3(ii). |
| **M5-03** | `[BLOCKING]` | **Valid & high-leverage credibility fix (`T05-S18`, `AUDIT 2`, `AUDIT 3`).** Disclosing the three forking paths (`S1` Pearson metric choice post-`VAL_DEV` with the Order-3 balancing fact; `MLP_3seed` demotion timing 16 min pre-`VAL_DEV` and what file evidence cannot prove; §3.4 synthetic seed reuse + `disp_scale` floor `0.5→0.1`) plus softening absolute claims (`"bear on this concern"`) directly strengthens §3.6 against reviewer skepticism. | **Adopted in full** in §3.4 and §3.6. |
| **M5-04** | `[WORDING]` | **Valid (`T05-S33`).** Neutral reporting of `v0.6_Primary - MLP_1seed` margins without leading with `"outperforms"`. | **Adopted in full** in §2.2. |
| **M5-05** | `[WORDING]` | **Valid & helpful biological clarity.** Defining `B^perp` residual score `Z`-statistics prevents readers misinterpreting negative `V-P-S`/`V-P-T` residuals as raw ribosome depletion, and scopes Pelechano & Alepuz (2017) cleanly to the six positive non-polyproline motifs. | **Adopted in full** in §2.4. |
| **M5-06** | `[WORDING]` | **Valid parity fix.** Replacing `"invariance"` with `"stable across homology purges (within 5% per evaluated gene)"` matches the verified `-4.64%` / `-4.75%` / `-2.09%` dips in `full → aa7mer`. | **Adopted in full** in §2.5. |
| **M5-07** | `[WORDING]` | **Valid.** Replacing unmeasurable `"zero transferable artifact"` with `"costs more held-out likelihood than it gains"` is strictly more accurate. | **Adopted in full** in §2.3. |
| **M5-08** | `[WORDING]` | **Valid.** Clarifies `14–17/20` (`primary`) vs `13–18/20` across all subsets and notes no uncertainty interval was computed for `S1` real-minus-null margins. | **Adopted in full** in §2.4 and §3.3. |
| **M5-09** | `[WORDING]` | **Valid.** Clarifies logical loader seal (refusal before sequence/count extraction) and reframes Safeguard 4 around treatment specificity rather than threshold tuning. | **Adopted in full** in §3.6. |
| **M5-10** | `[WORDING]` | **Valid.** Leading `Harm128` demotion with the pre-registered `DEV` rule (`>= 4/5` folds across all 3 designs; only `3/5` in `B1→B2`) avoids sounding post-hoc. | **Adopted in full** in §3.6. |
| **M5-11** | `[WORDING]` | **Valid (`T05-S34`).** Marks `Swapped` residual biological variance explicitly as an untested inference. | **Adopted in full** in §2.3. |
| **M5-12** | `[WORDING]` | **Adopted provisionally (flagged for O.J.R. sign-off at M7).** Keeps §3.6 focused on statistical/audit procedure while adding a concise standalone **"AI-Use and Author Responsibility"** declaration naming model families and roles (implementation & drafting: Gemini; adversarial auditing & figure scripts: Claude) under human PI (`O.J.R.`) adjudication and full author responsibility. Final author/model naming awaits O.J.R.'s M7 preference. | **Adopted provisionally** in declarations block; flagged for O.J.R. at M7. |
| **M5-13** | `[WORDING]` | **Valid.** Trims Abstract cleanly below 225 words while preserving `v06_vs_Dense21` and `v06_vs_MLP_3seed` headline CIs, demoted-gate note, and Order-2 qualification. | **Adopted in full** in Abstract. |
| **M5-14** | `[WORDING]` | **Verified.** Existing Figure 1 caption is neutral (`"Hierarchical model decomposition (O1 → Dense21 → Tri2_min1) and held-out generalization on VAULT_FINAL"`) and aligned with M5-01/02. | **Verified (no change needed)**. |

---

## Convergence Status

All 14 M5 steers have been resolved (`13` adopted in full, `1` [`M5-12`] adopted provisionally for O.J.R. M7 sign-off, `0` rejected; zero disagreements requiring O.J.R. escalation). `manuscript/draft.md` and `figures/fig1..fig5` are aligned and converged for **Stage M6** citation verification.
