# Mode C Stage M6 — Independent Opus Reference Verification (`refcheck_opus.md`)

> **Verifier:** Claude Opus (`CLAUDE.md` §2.2, M6)
> **Target:** `manuscript/draft.md` @ `212bd78` (post-M5 triage, post-Neon M6 fixes)
> **Method:** All 21 references were verified from scratch *before* I opened `refcheck_neon.md`:
> - **Metadata:** every DOI was resolved against the Crossref REST API (`api.crossref.org/works/{DOI}`), comparing title, full author list, journal, volume, issue, pages/article number and year.
> - **Dataset:** `GSE89704` was checked against NCBI GEO (E-utilities `esummary` plus GEO sample records).
> - **Code:** the Ledoit–Wolf usage was checked against `scripts/ribo_v02_harmonic_skat_gate.py:267–273`.
> - **Attribution:** each in-text citation was read in its sentence and judged against what the cited work reports.
> - **Reconciliation** with Neon's independent report is at the end.

## Verdict

- **Existence and metadata: 21/21 clean.** Every DOI resolves to the cited work, and title, authors, journal, volume(issue):pages and year all match Crossref. Neon's two metadata corrections (Ref 6 DOI, Ref 18 published title) are confirmed correct and already applied.
- **Dataset attribution: clean.** `GSE89704` is "Ribosome profiling study of eIF5A depletion strain" (*S. cerevisiae*, public 2017-04-07), linked to PMID 28392174 = Schuller et al. 2017, *Mol Cell* (Ref 17). Its eight samples include `WT.1HS`, `WT.2HS`, `eIF5Ad.1HS` and `eIF5Ad.2HS`, as used.
- **In-text attribution: 18/21 accurate, 3 `[WORDING]` items** (R-1 to R-3 below). None changes a result, a method or a number, so none is `[BLOCKING]`.
- **Paywall triage: 0 important paywalled papers need O.J.R. gathering.** Three canonical statistics citations are paywalled and accepted as low-consequence (listed below).
- **M5 closure: converged.** All 14 M5 steers have landed in `draft.md`; I checked each by text search and spot-read the passages. One cosmetic residue is listed as R-5.

**Recommendation:** M6 is complete. The five `[WORDING]` items below are one-line edits Neon can fold in during M7 package assembly. → **M7 READY.**

---

## Per-reference verification (Crossref, independent)

| # | Reference | DOI → resolves to | Metadata vs Crossref | Attribution in draft | Access |
|---|---|---|---|---|---|
| 1 | Artieri & Fraser 2014, *Genome Res* 24(12):2011–2021 | `10.1101/gr.175893.114` ✓ | ✓ exact | ✓ Ribo-seq biases (§1) | OA (PMC) |
| 2 | Cameron, Gelbach & Miller 2008, *REStat* 90(3):414–427 | `10.1162/rest.90.3.414` ✓ | ✓ | ✓ wild cluster bootstrap with Rademacher weights (§3.4) | Paywalled (low-consequence) |
| 3 | Dao Duc & Song 2018, *PLOS Genet* 14(1):e1007166 | `10.1371/journal.pgen.1007166` ✓ | ✓ | ✓ now attached to "nascent-peptide interactions across the PTC and exit tunnel" (fixed by Neon) | OA |
| 4 | Dever, Dinman & Green 2018, *CSH Perspect Biol* 10(8):a032649 | `10.1101/cshperspect.a032649` ✓ | ✓ (issued online 2018-04, issue 2018-08) | ✓ review (§1) | Free (PMC) |
| 5 | Dwork et al. 2015, *Science* 349(6248):636–638 | `10.1126/science.aaa9375` ✓ | ✓ 6 authors | ✓ reusable holdout / adaptive analysis (§3.6) | Author MS (PMC) |
| 6 | Gamble et al. 2016, *Cell* 166(3):679–690 | `10.1016/j.cell.2016.05.070` ✓ | ✓ 5 authors (Brulé with accent: correct) | ✓ "adjacent codon-pair effects" (fixed by Neon) | OA (PMC) |
| 7 | Gutierrez et al. 2013, *Mol Cell* 51(1):35–45 | `10.1016/j.molcel.2013.04.021` ✓ | ✓ 7 authors | ⚠ **R-1** history of eIF5A | OA (PMC) |
| 8 | Hussmann et al. 2015, *PLOS Genet* 11(12):e1005732 | `10.1371/journal.pgen.1005732` ✓ | ✓ | ✓ yeast Ribo-seq biases | OA |
| 9 | Ingolia et al. 2009, *Science* 324(5924):218–223 | `10.1126/science.1168978` ✓ | ✓ | ✓ foundational Ribo-seq; ⚠ minor scope note in **R-4** | Author MS (PMC) |
| 10 | Kapoor & Narayanan 2023, *Patterns* 4(9):100804 | `10.1016/j.patter.2023.100804` ✓ | ✓ | ✓ leakage (§1, §3.6); supports the general leakage principle, not yeast paralogs specifically, which the sentence does not claim | OA |
| 11 | Ledoit & Wolf 2004, *J Multivar Anal* 88(2):365–411 | `10.1016/S0047-259X(03)00096-4` ✓ | ✓ | ✓ "diagonal-target shrinkage *inspired by* Ledoit–Wolf". Code shrinks toward `diag(Sig)` with a fixed intensity `clip(d / (2 g_eff), 0, 0.35)`, not LW's optimal-intensity scaled-identity estimator; "inspired by" is accurate | Paywalled (low-consequence) |
| 12 | MacKinnon & White 1985, *J Econometrics* 29(3):305–325 | `10.1016/0304-4076(85)90158-7` ✓ | ✓ | ✓ HC2 is defined in this paper | Paywalled (low-consequence) |
| 13 | Nosek et al. 2018, *PNAS* 115(11):2600–2606 | `10.1073/pnas.1708274114` ✓ | ✓ | ✓ preregistration | OA |
| 14 | O'Connor, Andreev & Baranov 2016, *Nat Commun* 7:12915 | `10.1038/ncomms12915` ✓ | ✓ | ✓ mRNA features / technical effects on local Ribo-seq density | OA |
| 15 | Pelechano & Alepuz 2017, *NAR* 45(12):7326–7338 | `10.1093/nar/gkx479` ✓ | ✓ | ✓ 5PSeq, termination, non-polyproline tripeptides (§1, §2.4); ⚠ **R-2** for §4 | OA |
| 16 | Schuller & Green 2018, *Nat Rev Mol Cell Biol* 19(8):526–541 | `10.1038/s41580-018-0011-4` ✓ | ✓ | ✓ review | Author MS (PMC) |
| 17 | Schuller et al. 2017, *Mol Cell* 66(2):194–205.e5 | `10.1016/j.molcel.2017.03.003` ✓ | ✓ | ✓ source of `GSE89704` (GEO→PMID 28392174 verified); ⚠ **R-2** for §4, ⚠ **R-3** dataset description | OA (PMC) |
| 18 | Tunney et al. 2018, *NSMB* 25(7):577–582, "Accurate design of translational output by a neural network model of ribosome distribution" | `10.1038/s41594-018-0080-2` ✓ | ✓ published title (Neon fix confirmed) | ✓ iXnos | Author MS (PMC) |
| 19 | Walsh et al. 2021, *Nat Methods* 18(10):1122–1127 | `10.1038/s41592-021-01205-4` ✓ | ✓ title, journal, pages. Author string: see note | ✓ DOME, ML validation / data leakage | OA (arXiv preprint) |
| 20 | Weinberg et al. 2016, *Cell Rep* 14(7):1787–1799 | `10.1016/j.celrep.2016.01.043` ✓ | ✓ | ✓ ligation/footprint biases | OA |
| 21 | Wu et al. 2011, *AJHG* 89(1):82–93 | `10.1016/j.ajhg.2011.05.029` ✓ | ✓ | ✓ SKAT score statistic | OA (PMC) |

**Ref 19 author-string note (formatting only):**
- Crossref lists about 37 authors, including the named ELIXIR Machine Learning Focus Group members between the group name and "Harrow J".
- The draft's string "…Pollastri G, ELIXIR Machine Learning Focus Group, Harrow J, Psomopoulos FE, Tosatto SCE" silently skips those members.
- Fix at journal-style time: use "Walsh I, Fishman D, Garcia-Gasulla D, *et al.*" or the full list.

---

## Attribution and wording items (all `[WORDING]`)

### R-1 `[WORDING]` — §1: eIF5A history (Ref 7)

- **Draft:** "the translation factor eIF5A was **initially characterized** as a specialized rescue factor for polyproline stalling (Gutierrez et al., 2013)".
- **Problem:** this is historically inaccurate. eIF5A was first identified as a translation-*initiation* factor, and its elongation role predates Gutierrez 2013. The `GSE89704` record's own summary, drawn from Schuller et al. 2017, says so: "eIF5A, originally identified as an initiation factor, was later shown to promote translation elongation of iterated proline sequences."
- **Replacement:** "eIF5A, originally identified as an initiation factor, was later shown to promote translation of polyproline motifs (Gutierrez et al., 2013), before…".
- Citing Saini et al. 2009 (*Nature* 459:118–121, eIF5A promotes translation elongation) is optional and not required.

### R-2 `[WORDING]` — §4 ¶1: do not attribute the exit-tunnel extension to prior work (Refs 15, 17)

- **Draft:** "consistent with biochemical evidence that eIF5A relieves stalling across diverse non-polyproline nascent-chain motifs **spanning the PTC and proximal exit tunnel** (Schuller et al., 2017; Pelechano & Alepuz, 2017)."
- **Problem:** both cited studies report eIF5A-dependent motifs at E/P/A-site tripeptides, plus termination. The `(-3,-2,-1)` exit-tunnel triad is *this* paper's finding. Attributing it to them overstates their support and undersells the new result.
- **Replacement:** "…motifs at the E-, P- and A-sites (Schuller et al., 2017; Pelechano & Alepuz, 2017); the transferable gain from the adjacent `(-3,-2,-1)` triad extends this to the proximal exit tunnel."

### R-3 `[WORDING]` — §2.1 / §3.1: say what the `HS` libraries and the depletion are (data attribution, Ref 17 / `GSE89704`)

- The draft names `WT1HS`/`WT2HS`/`eIF5Ad1HS`/`eIF5Ad2HS` but never says what `HS` means. GEO: "profiling **after high salt wash**".
- GEO also shows the depletion is auxin-induced: strains `yCW33` (eIF5Ad) vs `yCW30` (WT), both grown in YPD + 0.5 mM auxin. The series also contains non-HS libraries, which were not used.
- A reviewer will ask why HS was chosen. Add one clause to §3.1: "high-salt-washed ribosome-footprint libraries (`HS`; Schuller et al., 2017), from auxin-induced eIF5A depletion (`yCW33`) and wild-type (`yCW30`) cells, both grown with 0.5 mM auxin; the unwashed libraries in the same series were not used."
- If the HS choice was a pre-registered or DEV-stage decision, cite that. If its rationale is not recorded, say "chosen before `DEV` analysis" only if true. Do not invent a rationale.

### R-4 `[WORDING]` — optional citation completeness (low priority)

- **§1, first sentence.** It credits Ingolia 2009 with revealing how nascent-peptide chemistry in the PTC/exit tunnel modulates elongation. Ingolia 2009 is the method paper; the mechanistic insight comes from the two reviews cited with it. Acceptable as a grouped citation; reorder to "(Ingolia et al., 2009)" after "sub-codon resolution" and the reviews after "modulates translation elongation" if convenient.
- **Methods: uncited named methods and software** that most target journals (*Bioinformatics*, *PCJ*) expect cited:
  - Clopper–Pearson intervals (Clopper & Pearson 1934, *Biometrika* 26:404–413);
  - L-BFGS (Liu & Nocedal 1989, *Math Program* 45:503–528);
  - software: PyTorch, scikit-learn (`HistGradientBoosting`), SciPy.
  - These are non-blocking and none is relied on for a number.

### R-5 `[WORDING]` — M5 residue

- The "Figure Captions & Supplementary Pointers" entry for Figure 4 still reads "homology-purge **invariance**". M5-06 replaced this word in §2.5.
- Use "homology-purge stability" to match §2.5 and the figure's own title, `fig4_replication_purge_stability`.

---

## Paywall Triage List for O.J.R. (Opus half)

- **Important paywalled papers needing O.J.R. gathering** (exact methods, numbers or core claims relied upon): **NONE (0/21).**
  - Every paper whose content the manuscript relies on substantively is openly readable: the dataset source (Schuller 2017), Pelechano & Alepuz 2017, Gutierrez 2013, Gamble 2016, Tunney 2018, Wu 2011 (SKAT) and the leakage/preregistration papers.
- **Paywalled, unaccessed, explicitly accepted as low-consequence canonical citations:**
  1. Cameron, Gelbach & Miller (2008), *REStat*: the wild cluster bootstrap with Rademacher weights. Field-standard; the implementation is described in Methods and calibrated in Fig. 5.
  2. Ledoit & Wolf (2004), *J Multivar Anal*: cited only as inspiration ("inspired by"). The estimator actually used is fully specified by the code.
  3. MacKinnon & White (1985), *J Econometrics*: the HC2 definition `r_i / √(1 − h_i)` is stated explicitly in Methods and is textbook-standard.

---

## Reconciliation with Neon's independent report (`refcheck_neon.md`)

| Item | Opus | Neon | Resolution |
|---|---|---|---|
| Existence / DOI validity | 21/21 valid (post-fix) | 21/21 real; 1 wrong DOI (Ref 6) and 1 preprint title (Ref 18) fixed | **Agree.** Both fixes confirmed against Crossref. |
| Vol/issue/pages | 21/21 match Crossref | Standardized all 21 | **Agree.** |
| Ref 3 Dao Duc & Song | ✓ after Neon's rewording | Caution, fixed | **Agree, closed.** |
| Ref 6 Gamble "synonymous" | ✓ after rewording | Caution, fixed | **Agree, closed.** |
| Ref 11 Ledoit–Wolf target | ✓ "inspired by"; intensity is also a fixed heuristic, not LW-optimal | Caution, fixed | **Agree, closed.** "Inspired by" covers both differences. |
| Ref 7 Gutierrez 2013 | ⚠ R-1: "initially characterized" is historically wrong | "Accurate" | **Disagree. Opus position stands**, on primary-record evidence (GEO `GSE89704` summary). One-line fix. |
| §4 exit-tunnel attribution (Refs 15, 17) | ⚠ R-2 | not raised | **New Opus item.** |
| `HS` / auxin-depletion provenance | ⚠ R-3 (verified in GEO) | not raised | **New Opus item.** |
| Ref 19 author string | formatting note | "Pass" | Minor. Handle at journal formatting. |
| Paywall: important papers | 0 | 0 | **Agree.** |
| Paywall: low-consequence | Refs 2, 11, 12 | Refs 2, 11, 12 | **Agree.** |

**No disagreement needs O.J.R. escalation.** The single disagreement (R-1) is a one-line, evidence-backed wording fix.

---

## M5 closure glance

All M5 steers (M5-01 to M5-14, per `m5_triage.md`) are present in `draft.md @ 212bd78`. Checked by text search and spot reading:

- **M5-01:** "whenever", "cross-batch robustness" and "generalization loss" are gone, and the VAL_DEV heterogeneity is stated.
- **M5-02:** the demoted gate appears beside "30/30" in the Abstract (§0), §2.1 and §3.3(ii).
- **M5-03:** the "Residual researcher degrees of freedom" paragraph has all three forking paths, the Order-3 balancing fact, and "bear on this concern".
- **M5-06:** "within 5% per evaluated gene" with −4.6 / −4.8 / −2.1%. Only the caption residue R-5 remains.
- **M5-08:** "13–18/20" and the no-interval note are present.
- **M5-09:** the logical seal and the treatment-specificity safeguard are in.
- **M5-10:** the `3/5` DEV rule is cited first.
- **M5-11:** "untested" is present.
- **M5-12:** the AI-Use and Author Responsibility block is present. It is still provisional, for O.J.R. at M7.
- **M5-13:** the Abstract is 223 words.
