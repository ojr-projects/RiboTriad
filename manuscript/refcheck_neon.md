# Mode C Stage M6 — Independent Neon Reference Verification (`refcheck_neon.md`)

**Target Manuscript:** `manuscript/draft.md`  
**Verification Date:** 2026-12-08  
**Verifier:** Independent Gemini Neon Subagent (`255e905d`, read-only)

---

## Summary Verdict

- **Existence & Paper Verification:** **21 / 21** cited papers exist as real, peer-reviewed publications matching the cited authors, years, and journals.
- **Exact DOI & Title Verification:** **19 / 21** references had completely accurate DOIs and titles (`20 / 21` valid DOIs; `1` wrong DOI and `1` preprint-vs-published title mismatch):
  1. **[BLOCKING METADATA FIX] Ref 6 (Gamble et al., 2016) — Wrong DOI:** `draft.md` listed `10.1016/j.cell.2016.06.005`, which actually resolves to an unrelated *Cell* Preview editorial (*"Slowly Building Excitement"*, Müller & Remy, *Cell* 165(7):1568–1569). The correct DOI for Gamble et al. (2016), *"Adjacent Codons Act in Concert to Modulate Translation Efficiency in Yeast"*, is **`10.1016/j.cell.2016.05.070`** (*Cell* 166(3):679–690).
  2. **[METADATA FIX] Ref 18 (Tunney et al., 2018) — Preprint Title Instead of Published Title:** `draft.md` listed the 2017 bioRxiv preprint title (*"Accurately modeling biased ribosome footprinting and sequence-dependent ribosome density"*). The published article at DOI `10.1038/s41594-018-0080-2` (*Nature Structural & Molecular Biology* 25(7):577–582) is titled **"Accurate design of translational output by a neural network model of ribosome distribution"**.
  3. **Bibliography Formatting Consistency:** Only Refs 15 and 17 originally included volume/issue/page numbers; the remaining 19 entries omitted them (and Ref 17 listed `194–205` instead of `194–205.e5`).
- **In-Text Attribution Accuracy:** **18 / 21** clean; **3 attribution cautions** identified (1 moderate, 2 minor wording/precision notes):
  1. **Ref 3 (Dao Duc & Song, 2018 — §1):** Cited immediately after `"pairwise amino-acid interactions (O2) across the PTC and exit tunnel (Dao Duc & Song, 2018)"`. Dao Duc & Song (2018) models nascent-peptide charge/hydrophobicity interactions with the exit tunnel and ribosomal interference rather than specifically pairwise amino-acid (`O2`) interactions.
  2. **Ref 6 (Gamble et al., 2016 — §1):** Described as `"synonymous adjacent-codon pair (Gamble et al., 2016)"`. Gamble et al. (2016) demonstrated inhibitory adjacent codon pairs whose translation effects change upon synonymous codon substitutions (dicodon vs. dipeptide effect), not pairs of mutually synonymous codons.
  3. **Ref 11 (Ledoit & Wolf, 2004 — §3.4):** Cited as `"diagonal-target Ledoit–Wolf shrinkage (Ledoit & Wolf, 2004)"`. Ledoit & Wolf (2004) specifically derives shrinkage toward a **scaled identity matrix** ($\mu I$, a special case of a diagonal target).
- **Paywall Triage:**
  - **Category (A) — Open-Access / Full-Text Accessible:** **18 / 21** (via Gold OA, Open/Hybrid OA, PubMed Central full text / author manuscripts, or arXiv/institutional repositories).
  - **Category (B) — Important Paywalled Papers Needing O.J.R. Gathering:** **0 / 21**.
  - **Category (C) — Unaccessed Paywalled Papers Acceptable as Low-Consequence Background / Standard Method Citations:** **3 / 21** (Refs 2, 11, 12).

---

## Per-Reference Verification Table

| # | Citation Key & In-Text Locations | Exact DOI Status | Metadata Check (Authors, Year, Title, Journal, Vol/Issue/Pages) | In-Text Attribution Check | OA / Paywall Triage |
|---|---|---|---|---|---|
| **1** | **Artieri & Fraser (2014)** (§1) | **Valid** (`10.1101/gr.175893.114`) | **Pass** — Artieri CG, Fraser HB (2014), *Genome Research* 24(12):2011–2021. Title exact (`riboprofiling`). | **Accurate** — Ribo-seq technical/nuclease/abundance biases. | **(A)** Open via PMC (`PMC4251730`). |
| **2** | **Cameron, Gelbach & Miller (2008)** (§3.4) | **Valid** (`10.1162/rest.90.3.414`) | **Pass** — Cameron AC, Gelbach JB, Miller DL (2008), *Review of Economics and Statistics* 90(3):414–427. Title exact. | **Accurate** — Clustered wild bootstrap (Rademacher weights). | **(C)** Paywalled (MIT Press; no PMC). Canonical econometric method citation. |
| **3** | **Dao Duc & Song (2018)** (§1) | **Valid** (`10.1371/journal.pgen.1007166`) | **Pass** — Dao Duc K, Song YS (2018), *PLOS Genetics* 14(1):e1007166. Title exact. | **Caution (Moderate)** — Clarify citation attaches to nascent-peptide exit-tunnel interactions rather than `O2` pairwise AA terms. | **(A)** Fully Open Access (*PLOS Genetics*, CC BY, `PMC5786338`). |
| **4** | **Dever, Dinman & Green (2018)** (§1) | **Valid** (`10.1101/cshperspect.a032649`) | **Pass** — Dever TE, Dinman JD, Green R (2018), *Cold Spring Harbor Perspectives in Biology* 10(8):a032649. Title exact. | **Accurate** — Review of eukaryotic translation elongation & PTC/exit tunnel chemistry. | **(A)** Free full text via PMC (`PMC6071482`). |
| **5** | **Dwork et al. (2015)** (§3.6) | **Valid** (`10.1126/science.aaa9375`) | **Pass** — Dwork C, Feldman V, Hardt M, Pitassi T, Reingold O, Roth A (2015), *Science* 349(6248):636–638. Title exact. | **Accurate** — Anti-leakage / reusable holdout validity in adaptive analysis. | **(A)** Open author manuscript via PMC (`PMC4804825`). |
| **6** | **Gamble et al. (2016)** (§1) | **WRONG DOI in initial draft** (`10.1016/j.cell.2016.06.005` $\to$ Müller & Remy 2016; **true DOI is `10.1016/j.cell.2016.05.070`**) | **Fixed** — Gamble CE, Brulé CE, Dean KM, Fields S, Grayhack EJ (2016), *Cell* 166(3):679–690. | **Caution (Minor)** — Clarify `"adjacent codon-pair effects"`. | **(A)** Free full text via PMC (`PMC4967012`) under `10.1016/j.cell.2016.05.070`. |
| **7** | **Gutierrez et al. (2013)** (§1) | **Valid** (`10.1016/j.molcel.2013.04.021`) | **Pass** — Gutierrez E, Shin BS, Woolstenhulme CJ, Kim JR, Saini P, Buskirk AR, Dever TE (2013), *Molecular Cell* 51(1):35–45. Title exact. | **Accurate** — eIF5A initially characterized for polyproline stalling. | **(A)** Open via PMC (`PMC3756681`). |
| **8** | **Hussmann et al. (2015)** (§1) | **Valid** (`10.1371/journal.pgen.1005732`) | **Pass** — Hussmann JA, Patchett S, Johnson A, Sawyer S, Press WH (2015), *PLOS Genetics* 11(12):e1005732. Title exact. | **Accurate** — Experimental biases in yeast ribosome profiling. | **(A)** Fully Open Access (*PLOS Genetics*, `PMC4684354`). |
| **9** | **Ingolia et al. (2009)** (§1) | **Valid** (`10.1126/science.1168978`) | **Pass** — Ingolia NT, Ghaemmaghami S, Newman JRS, Weissman JS (2009), *Science* 324(5924):218–223. Title exact. | **Accurate** — Foundational nucleotide-resolution Ribo-seq paper. | **(A)** Open author manuscript via PMC (`PMC2746483`). |
| **10** | **Kapoor & Narayanan (2023)** (§1, §3.6) | **Valid** (`10.1016/j.patter.2023.100804`) | **Pass** — Kapoor S, Narayanan A (2023), *Patterns* 4(9):100804. Title exact. | **Accurate** — Data leakage and reproducibility in ML-based science. | **(A)** Fully Open Access (*Patterns*, `PMC10499856`). |
| **11** | **Ledoit & Wolf (2004)** (§3.4) | **Valid** (`10.1016/S0047-259X(03)00096-4`) | **Pass** — Ledoit O, Wolf M (2004), *Journal of Multivariate Analysis* 88(2):365–411. Title exact. | **Caution (Minor)** — `ribo_v02_harmonic_skat_gate.py` uses diagonal-target shrinkage (`np.diag(np.diag(Sig))`), inspired by Ledoit–Wolf (2004) scaled-identity shrinkage. | **(C)** Paywalled (Elsevier; no PMC). Standard canonical covariance-shrinkage citation. |
| **12** | **MacKinnon & White (1985)** (§3.4) | **Valid** (`10.1016/0304-4076(85)90158-7`) | **Pass** — MacKinnon JG, White H (1985), *Journal of Econometrics* 29(3):305–325. Title exact. | **Accurate** — `HC2` leverage scaling $r_i / \sqrt{1 - h_i}$. | **(C)** Paywalled (Elsevier; no PMC). Canonical econometric `HC2` citation. |
| **13** | **Nosek et al. (2018)** (§3.6) | **Valid** (`10.1073/pnas.1708274114`) | **Pass** — Nosek BA, Ebersole CR, DeHaven AC, Mellor DT (2018), *PNAS* 115(11):2600–2606. Title exact. | **Accurate** — Preregistration separating prediction from postdiction. | **(A)** Open Access (*PNAS*, `PMC5856528`). |
| **14** | **O'Connor, Andreev & Baranov (2016)** (§1) | **Valid** (`10.1038/ncomms12915`) | **Pass** — O'Connor PBF, Andreev DE, Baranov PV (2016), *Nature Communications* 7:12915. Title exact. | **Accurate** — Impact of mRNA sequence/technical biases on local Ribo-seq density. | **(A)** Fully Open Access (*Nature Communications*, CC BY, `PMC5052731`). |
| **15** | **Pelechano & Alepuz (2017)** (§1, §2.4, §4) | **Valid** (`10.1093/nar/gkx479`) | **Pass** — Pelechano V, Alepuz P (2017), *Nucleic Acids Research* 45(12):7326–7338. Exact title and vol/issue/pages. | **Accurate** — 5PSeq showing global eIF5A role in termination and non-polyproline tripeptides. | **(A)** Fully Open Access (*NAR*, CC BY, `PMC5499558`). |
| **16** | **Schuller & Green (2018)** (§1) | **Valid** (`10.1038/s41580-018-0011-4`) | **Pass** — Schuller AP, Green R (2018), *Nature Reviews Molecular Cell Biology* 19(8):526–541. Title exact. | **Accurate** — Review of eukaryotic translation elongation roadblocks & PTC/exit tunnel kinetics. | **(A)** Open author manuscript via PMC (`PMC6054806`). |
| **17** | **Schuller et al. (2017)** (§1, §2.1, §2.4, §3.1, §4, Data) | **Valid** (`10.1016/j.molcel.2017.03.003`) | **Pass (updated pages)** — Schuller AP, Wu CC-C, Dever TE, Buskirk AR, Green R (2017), *Molecular Cell* 66(2):194–205.e5. | **Accurate** — Source of yeast `GSE89704` (`eIF5Ad` vs `WT`) and broad non-polyproline tripeptide findings. | **(A)** Open via PMC (`PMC5414311`). |
| **18** | **Tunney et al. (2018)** (§1) | **Valid** (`10.1038/s41594-018-0080-2`) | **Title fixed** — Tunney R, McGlincy NJ, Graham ME, Naddaf N, Pachter L, Lareau LF (2018), *Nature Structural & Molecular Biology* 25(7):577–582. Published title: *"Accurate design of translational output by a neural network model of ribosome distribution"*. | **Accurate** — Introduces the `iXnos` neural sequence model of ribosome density. | **(A)** Open author manuscript via PMC (`PMC6457438`). |
| **19** | **Walsh et al. (2021)** (§1, §3.6) | **Valid** (`10.1038/s41592-021-01205-4`) | **Pass** — Walsh I, Fishman D, Garcia-Gasulla D, Titma T, Pollastri G, ELIXIR Machine Learning Focus Group, Harrow J, Psomopoulos FE, Tosatto SCE (2021), *Nature Methods* 18(10):1122–1127. | **Accurate** — DOME ML validation guidelines in biology. | **(A)** Open via `arXiv:2006.16189` and University of Padova repository (`dome.pdf`). |
| **20** | **Weinberg et al. (2016)** (§1) | **Valid** (`10.1016/j.celrep.2016.01.043`) | **Pass** — Weinberg DE, Shah P, Eichhorn SW, Hussmann JA, Plotkin JB, Bartel DP (2016), *Cell Reports* 14(7):1787–1799. Title exact. | **Accurate** — Improved Ribo-seq/mRNA bias characterization and yeast translation dynamics. | **(A)** Fully Open Access (*Cell Reports*, `PMC4788531`). |
| **21** | **Wu et al. (2011)** (§3.4) | **Valid** (`10.1016/j.ajhg.2011.05.029`) | **Pass** — Wu MC, Lee S, Cai T, Li Y, Boehnke M, Lin X (2011), *American Journal of Human Genetics* 89(1):82–93. Title exact. | **Accurate** — Sequence Kernel Association Test (`SKAT`) variance-component score statistic. | **(A)** Open via PMC (`PMC3148421`). |

---

## Paywall Triage List for O.J.R. (Neon M6 Half)

- **Important paywalled papers needing O.J.R. gathering (core methods, numbers, or claims relied upon):** `NONE (0 / 21)`.
- **Unaccessed paywalled papers explicitly accepted as low-consequence field-obvious citations (canonical statistical references):**
  1. Cameron, Gelbach & Miller (2008), *Review of Economics and Statistics* 90(3):414–427 (`10.1162/rest.90.3.414`).
  2. Ledoit & Wolf (2004), *Journal of Multivariate Analysis* 88(2):365–411 (`10.1016/S0047-259X(03)00096-4`).
  3. MacKinnon & White (1985), *Journal of Econometrics* 29(3):305–325 (`10.1016/0304-4076(85)90158-7`).

---

## Resolution Log (Applied Immediately to `manuscript/draft.md`)

1. Fixed Ref 6 DOI (`10.1016/j.cell.2016.06.005` $\to$ `10.1016/j.cell.2016.05.070`) and restored `Brulé CE`.
2. Updated Ref 18 title from the bioRxiv preprint title to the published *NSMB* title (*"Accurate design of translational output by a neural network model of ribosome distribution"*).
3. Updated §1 L18 wording for Gamble et al. (2016) and Dao Duc & Song (2018), and §3.4 wording (`"diagonal-target shrinkage inspired by Ledoit–Wolf (Ledoit & Wolf, 2004)"`, matching `np.diag(np.diag(Sig))` in `ribo_v02_harmonic_skat_gate.py`).
4. Standardized volume/issue/page numbers across all 21 entries in the References list (including `194–205.e5` for Schuller et al., 2017).
