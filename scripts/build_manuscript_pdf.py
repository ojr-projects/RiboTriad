#!/usr/bin/env python3
r"""Compile manuscript/draft.md + the 5 main and 4 Extended Data figures into
manuscript/RiboTriad_manuscript.pdf (Mode C, Stage M6.5; docs/MANUSCRIPT_PROTOCOL.md §2.3-§2.4).

Engine: pandoc (markdown -> LaTeX body) + XeLaTeX via tectonic, using the canonical preamble
docs/templates/MANUSCRIPT_PREAMBLE.tex (Latin Modern Roman / Math / Mono, 24 mm margins,
1.12 leading, booktabs, no line numbers). Deterministic: SOURCE_DATE_EPOCH is pinned, so the
same inputs give a byte-identical PDF.

Pipeline
  1. Pre-typeset lint gate. §2.3.6: author present and no placeholder; structured abstract
     (Motivation / Results / Conclusion, no Availability block, <= 275 words); no process or
     governance tokens in the Abstract or Results; no inline code outside Code and Data
     Availability; no bold inside body paragraphs (abstract run-in labels and reference volumes
     excepted); no Figure Captions dump; canonical section order. §2.4.8: GitHub URL in Code and
     Data Availability; no computer e-notation; no raw underscores outside code, maths, URLs, paths and
     the Supplementary Table S4 traceability key; Table 1, 2, ... and S1, S2, ... captioned and first
     cited in order; "Extended Data Note 1 |" header; bracketed [1] references each carrying an
     https://doi.org/ link; no US spellings in prose or in figure-script strings.
  2. Formatting-only preprocessing (no wording changes):
       - title block -> \preprinttitleblock{title}{date};
       - each main figure (it carries its own "Fig. N | ..." legend) floats near the paragraph
         that first cites it, at 180 mm;
       - "Table N | Title. Note" paragraphs become captions above the first table of their group,
         title in bold with its period, note in regular weight; column headers are bold;
       - last two words of the title, every heading and every table title are tied (unless the last
         word is >= 12 characters), and headings/captions are never hyphenated;
       - short relational / numeric / unit expressions are bound with non-breaking spaces;
       - Extended Data opens with \fullpagefigurebanner (heading atop Extended Data Fig. 1), then
         one \fullpagefigure per figure, then Extended Data Note 1;
       - Supplementary Material is set on landscape pages;
       - references are set in the preamble's preprintrefs list ([n], hanging indent, never split
         across a page), each DOI an unbreakable navy https://doi.org/ link;
       - inline file paths become \path{} that break only at "/" or "_".
  3. Busy-table rules (§2.4.2): a probe compile measures the wrapped line count of every body cell
     of every Main and Supplementary table at its real column width; a table whose busiest row
     wraps to > 1 line gets \busyrowsep between all body rows; single-line tables stay open booktabs.
  4. tectonic compiles; any glyph missing from Latin Modern Roman is drawn from Latin Modern Math
     by codepoint (second pass), and a glyph missing from both fails the build.

Template fixes applied at build time (noted for upstream): amsmath must load before unicode-math,
and amssymb clashes with unicode-math (\eth already defined). The preamble names system fonts
(\setmainfont{Latin Modern Roman} etc.), which tectonic cannot resolve; the build loads the same
Latin Modern faces by file name from the TeX bundle. Nothing else in the preamble changes.

Tools: pandoc >= 3.1 (PATH, or micromamba env ``typeset``) and tectonic (PATH or ~/.local/bin).
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DRAFT = ROOT / "manuscript" / "draft.md"
PREAMBLE = ROOT / "docs" / "templates" / "MANUSCRIPT_PREAMBLE.tex"
OUT = ROOT / "manuscript" / "RiboTriad_manuscript.pdf"
AUTHOR = "Oliver J. Rimington"
REPO_URL = "https://github.com/ojr-projects/RiboTriad"
FIG_SCRIPTS = sorted((ROOT / "scripts").glob("plot_*.py")) + [ROOT / "scripts" / "ribotriad_figstyle.py"]
# §2.4.8 (viii): common US spellings (British house style); reference titles are exempt
US_SPELLING = re.compile(
    r"\b(tumors?|colors?|colored|analyz\w*|modeling|modeled|localiz\w*|artifacts?|generaliz\w*|regulariz\w*|"
    r"characteriz\w*|standardiz\w*|favor\w*|neighbor\w*|centers?|centered|summariz\w*|normaliz\w*|visualiz\w*|"
    r"stabiliz\w*|minimiz\w*|optimiz\w*|penaliz\w*|behavior\w*)\b", re.I)
NEW_PAGE_STABLES = {4}  # Supplementary tables that start a new page
TIE_MAX = 12  # do not tie a final word this long or longer (§2.4.3)

FIGS = {  # main figures: display number -> file stem in figures/
    1: "fig6_data_panorama",
    2: "fig1_hierarchy_generalization",
    3: "fig2_negative_controls",
    4: "fig3_cell_concordance",
    5: "fig7_motif_biology",
}
ED_FIGS = {  # Extended Data figures: display number -> file stem
    1: "edfig1_governance",
    2: "edfig2_mechanism",
    3: "fig4_replication_purge_stability",
    4: "fig5_synthetic_calibration",
}
SECTION_ORDER = ["Abstract", "1. Introduction", "2. Results", "3. Discussion", "4. Methods",
                 "Code and Data Availability", "References", "Extended Data", "Supplementary Material"]
ABSTRACT_MAX_WORDS = 275
# §2.3.6 (iii) tokens, applied to the Abstract; the Results get the same list plus a few
# workflow words that would leak governance narration into the scientific story.
PROCESS_TOKENS = [r"pre-?regist", r"cryptograph", r"single-shot", r"single-pass", r"unseal", r"VAL_DEV",
                  r"VAULT_FINAL", r"intermediate validation", r"post-audit", r"retir.*hypothes"]
RESULTS_EXTRA = [r"one-shot", r"\bvault", r"\baudit", r"\blocked\b", r"\bgate", r"\bungated\b"]


def tool(name: str) -> str:
    for cand in (shutil.which(name), str(Path.home() / ".local" / "bin" / name),
                 str(Path.home() / "micromamba" / "envs" / "typeset" / "bin" / name)):
        if cand and Path(cand).exists():
            return cand
    sys.exit(f"missing tool: {name}")


# ---------------------------------------------------------------- lint gate (§2.3.6)
def sections(md: str) -> dict[str, str]:
    parts = re.split(r"^## (.+)$", md, flags=re.M)
    return {parts[i].strip(): parts[i + 1] for i in range(1, len(parts), 2)}


def lint(md: str) -> None:
    errs = []
    head = md[:md.index("\n---\n")]
    if AUTHOR not in head:
        errs.append(f"author '{AUTHOR}' missing from title block")
    if re.search(r"placeholder", md, re.I):
        errs.append("'placeholder' string present")
    if re.search(r"^## Figure (Captions|Legends)", md, re.M):
        errs.append("duplicate Figure Captions / Figure Legends section present")
    secs = sections(md)
    order = list(secs)
    if order != SECTION_ORDER:
        errs.append(f"section order {order} != {SECTION_ORDER}")
    ab = secs.get("Abstract", "").replace("---", "")
    for lab in ("**Motivation:**", "**Results:**", "**Conclusion:**"):
        if ab.count(lab) != 1:
            errs.append(f"abstract label {lab} must appear exactly once")
    if "Availability:" in ab:
        errs.append("abstract carries an Availability: block")
    n_words = len(re.sub(r"[*_`]", "", ab).split())
    if n_words > ABSTRACT_MAX_WORDS:
        errs.append(f"abstract is {n_words} words (> {ABSTRACT_MAX_WORDS})")
    for tok in PROCESS_TOKENS:
        if re.search(tok, ab, re.I):
            errs.append(f"process token /{tok}/ in Abstract")
    res = secs.get("2. Results", "")
    for tok in PROCESS_TOKENS + RESULTS_EXTRA:
        for m in re.finditer(tok, res, re.I):
            errs.append(f"process token /{tok}/ in Results: ...{res[max(0, m.start() - 40):m.end() + 40]}...")
    for name, text in secs.items():
        prose = re.sub(r"```.*?```", "", text, flags=re.S)
        if name != "Code and Data Availability" and "`" in prose:
            errs.append(f"inline code (backticks) in section '{name}'")
        bold = prose
        if name == "Abstract":
            bold = re.sub(r"\*\*(Motivation|Results|Conclusion):\*\*", "", bold)
        if name == "References":
            bold = re.sub(r"\*\*\d+\*\*", "", bold)  # journal volumes
        if "**" in bold:
            errs.append(f"bold-for-emphasis in section '{name}'")
    errs += lint_house_style(md, secs)
    if errs:
        sys.exit("M6.5 lint gate FAILED:\n  - " + "\n  - ".join(errs))
    print(f"lint gate passed (abstract {n_words} words)")


def _mask(text: str) -> str:
    """Blank out code blocks, inline code, maths, URLs and repository paths (lint scope)."""
    text = re.sub(r"```.*?```", " ", text, flags=re.S)
    text = re.sub(r"`[^`\n]*`", " ", text)
    text = re.sub(r"\$\$.*?\$\$", " ", text, flags=re.S)
    text = re.sub(r"\$[^$\n]*\$", " ", text)
    text = re.sub(r"<?https?://\S+", " ", text)
    text = re.sub(r"(?:results|scripts|docs|splits|figures)/[\w.*/-]*", " ", text)
    return text


def _string_literals(path: Path) -> list[tuple[int, str]]:
    """Prose-like string literals (containing a space) in a figure script."""
    out = []
    for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if line.lstrip().startswith("#"):
            continue
        for m in re.finditer(r'"([^"\n]*)"|' + r"'([^'\n]*)'", line):
            lit = m.group(1) if m.group(1) is not None else m.group(2)
            # prose only: skip matplotlib location keywords such as "upper center"
            if " " in lit and not re.fullmatch(r"(upper|lower|center) (left|right|center)", lit):
                out.append((n, lit))
    return out


def lint_house_style(md: str, secs: dict[str, str]) -> list[str]:
    """§2.4.8 assertions (i)-(viii); (vii) busy-table rules are asserted at build time."""
    errs = []
    body = md[md.index("\n---\n"):]
    # (i) explicit repository URL
    if REPO_URL not in secs.get("Code and Data Availability", ""):
        errs.append(f"Code and Data Availability lacks {REPO_URL}")
    # (ii) computer e-notation
    for m in re.finditer(r"(?<![\w.])\d+(?:\.\d+)?[eE][-+]?\d+\b", _mask(body)):
        errs.append(f"e-notation '{m.group(0)}'")
    # (iii) raw underscores outside code / maths / URLs / paths / the S4 traceability key
    scope = {k: v for k, v in secs.items() if k != "Supplementary Material"}
    sup = secs.get("Supplementary Material", "")
    # the traceability key (repository identifiers and file paths) is the one place raw keys may appear
    scope["Supplementary Material"] = "\n".join(
        blk for blk in re.split(r"(?=^### )", sup, flags=re.M) if "terminology key and provenance" not in blk)
    for name, text in scope.items():
        for m in re.finditer(r"\S*_\S*", _mask(text)):
            errs.append(f"raw underscore in '{name}': {m.group(0)}")
    # (iv) monotonic table numbering: captions and first citations
    caps = [int(x) for x in re.findall(r"^Table (\d+) \|", md, re.M)]
    if caps != list(range(1, len(caps) + 1)):
        errs.append(f"main table captions out of order: {caps}")
    for m in re.finditer(r"^Table (\d+) \| ([^\n]*)", md, re.M):
        title = m.group(2).split(". ")[0]
        if not m.group(2).startswith(title + "."):
            errs.append(f"Table {m.group(1)} caption title lacks a trailing period")
    cites = [int(x) for x in re.findall(r"(?<!Supplementary )\bTables? (\d+)(?! \|)", _mask(body))]
    first = list(dict.fromkeys(cites))
    if first != sorted(first):
        errs.append(f"main tables first cited out of order: {first}")
    s_caps = [int(x) for x in re.findall(r"^### Supplementary Table S(\d+) \|", md, re.M)]
    if s_caps != list(range(1, len(s_caps) + 1)):
        errs.append(f"Supplementary table headings out of order: {s_caps}")
    for m in re.finditer(r"^### Supplementary Table S\d+ \| (.*)$", md, re.M):
        if not m.group(1).rstrip().endswith("."):
            errs.append(f"Supplementary table title lacks a trailing period: {m.group(1)[:60]}")
    pre_sup = body[:body.index("\n## Supplementary Material")]
    s_first = list(dict.fromkeys(int(x) for x in re.findall(r"Table S(\d+)", pre_sup)))
    if s_first != sorted(s_first):
        errs.append(f"Supplementary tables first cited out of order: {s_first}")
    # (v) Extended Data Note header with a pipe
    if not re.search(r"^### Extended Data Note 1 \| ", md, re.M):
        errs.append("Extended Data Note 1 header must read 'Extended Data Note 1 | Title'")
    # (vi) bracketed [n] references, each with an https://doi.org/ link
    refs = [l for l in secs.get("References", "").splitlines() if l.strip() and l.strip() != "---"]
    nums = []
    for l in refs:
        m = re.match(r"^\[(\d+)\] .+ https://doi\.org/\S+$", l)
        if not m:
            errs.append(f"reference not in '[n] ... https://doi.org/...' form: {l[:60]}")
        else:
            nums.append(int(m.group(1)))
    if nums != list(range(1, len(nums) + 1)):
        errs.append(f"references not numbered 1..n: {nums}")
    cited = {int(x) for grp in re.findall(r"\[([\d,\s–-]+)\]", _mask(body[:body.index("\n## References")]))
             for part in grp.split(",") for x in _expand(part)}
    if cited and max(cited) > len(nums):
        errs.append(f"citation [{max(cited)}] beyond the {len(nums)} references")
    # (viii) British spelling in prose and figure-script strings
    prose = {k: v for k, v in secs.items() if k != "References"}
    for name, text in prose.items():
        for m in US_SPELLING.finditer(_mask(text)):
            errs.append(f"US spelling '{m.group(0)}' in '{name}'")
    for m in US_SPELLING.finditer(_mask(md[:md.index("\n---\n")])):
        errs.append(f"US spelling '{m.group(0)}' in title")
    for path in FIG_SCRIPTS:
        for n, lit in _string_literals(path):
            for m in US_SPELLING.finditer(lit):
                errs.append(f"US spelling '{m.group(0)}' in {path.name}:{n}")
    return errs


def _expand(part: str) -> list[int]:
    part = part.strip()
    m = re.match(r"^(\d+)\s*[–-]\s*(\d+)$", part)
    if m:
        return list(range(int(m.group(1)), int(m.group(2)) + 1))
    return [int(part)] if part.isdigit() else []


# ---------------------------------------------------------------- preprocessing
def pandoc(md: str) -> str:
    r = subprocess.run([tool("pandoc"), "-f", "markdown-implicit_figures+lists_without_preceding_blankline",
                        "-t", "latex", "--wrap=none", "--syntax-highlighting=none", "--columns=72"],
                       input=md, capture_output=True, text=True, check=True)
    return r.stdout


def raw(tex: str) -> str:
    return f"\n```{{=latex}}\n{tex}\n```\n"


def main_figure(n: int) -> str:
    pdf = ROOT / "figures" / f"{FIGS[n]}.pdf"
    assert pdf.exists(), pdf
    return raw("\\begin{figure}[p]\n\\centering\n"
               f"\\makebox[\\textwidth][c]{{\\includegraphics[width=180mm,height=\\textheight,keepaspectratio]{{{pdf}}}}}\n"
               f"\\label{{fig{n}}}\n\\end{{figure}}")


def ed_section() -> str:
    """'Extended Data' banner atop Extended Data Fig. 1 (\\fullpagefigurebanner), then one page per figure."""
    out = []
    for n, stem in sorted(ED_FIGS.items()):
        pdf = ROOT / "figures" / f"{stem}.pdf"
        assert pdf.exists(), pdf
        out.append(f"\\fullpagefigurebanner{{Extended Data}}{{{pdf}}}" if n == 1 else f"\\fullpagefigure{{{pdf}}}")
    out.append("\\phantomsection\\label{extended-data}")
    out.append("\\begingroup\\small  % Extended Data notes: one page each (§2.4.7)")
    return raw("\n".join(out))


NBSP = "\u00a0"
MBOX_OPEN, MBOX_CLOSE = "\ue000", "\ue001"  # -> \\mbox{ } after pandoc


def tie_last(text: str) -> str:
    """Tie the last two words with a non-breaking space unless the last word is >= TIE_MAX chars."""
    head, sep, last = text.rstrip().rpartition(" ")
    if not sep or len(re.sub(r"[^\w]", "", last)) >= TIE_MAX:
        return text
    return head + NBSP + last


_MASK_RE = re.compile(r"```.*?```|`[^`\n]*`|\$\$.*?\$\$|\$[^$\n]*\$|<https?://[^>]+>|https?://\S+", re.S)


def inline_ties(md: str) -> str:
    """Bind short relational / numeric / unit expressions with non-breaking spaces (§2.4.3)."""
    def fix(t: str) -> str:
        t = re.sub(r"(?<=\S) ([=<>≤≥×±≈→]) (?=[^\s|])", NBSP + r"\1" + NBSP, t)   # p = 0.04, > 0), 1 → 2
        t = re.sub(r"(?<=\d) (nats?|nt|bp|mM|kb|s)\b", NBSP + r"\1", t)              # 10.39 bp, +24.21 nats
        t = re.sub(r"(?<=%) (CIs?)\b", NBSP + r"\1", t)                               # 95% CI
        # numeric and panel ranges never break at the dash: 0.4504–0.5556, 25%–100%, Fig. 4b–c
        t = re.sub(r"(?<![\w.])[−+]?\d[\d.,]*%?[a-z]?–[−+]?[\d.,]*%?[a-z\d]?(?![\w–])",
                   lambda m: MBOX_OPEN + m.group(0).rstrip(".,") + MBOX_CLOSE + m.group(0)[len(m.group(0).rstrip(".,")):], t)
        return t
    out, pos = [], 0
    for m in _MASK_RE.finditer(md):
        out.append(fix(md[pos:m.start()]))
        out.append(m.group(0))
        pos = m.end()
    out.append(fix(md[pos:]))
    return "".join(out)


def table_widths(md: str) -> str:
    """Rewrite each pipe-table separator so pandoc's relative widths follow the longest cell."""
    lines = md.split("\n")
    i = 0
    while i < len(lines):
        if re.match(r"^\|(\s*:?-{3,}:?\s*\|)+\s*$", lines[i]) and i > 0 and lines[i - 1].startswith("|"):
            j = i + 1
            while j < len(lines) and lines[j].startswith("|"):
                j += 1
            rows = [lines[i - 1]] + lines[i + 1:j]
            cells = [[c.strip() for c in re.split(r"(?<!\\)\|", r.strip())[1:-1]] for r in rows]
            ncol = len(cells[0])
            longest = [max(len(r[c]) if c < len(r) else 0 for r in cells) for c in range(ncol)]
            lines[i] = "|" + "|".join("-" * max(6, L) for L in longest) + "|"
            lines[i - 1] = "| " + " | ".join(f"**{c}**" if c else "" for c in cells[0]) + " |"  # bold headers
            i = j
        else:
            i += 1
    return "\n".join(lines)


def table_captions(md: str) -> str:
    """'Table N | ...' paragraph -> pandoc caption above the first table of its group."""
    paras = md.split("\n\n")
    seen = []
    k = 0
    while k < len(paras):
        m = re.match(r"^Table (\d+) \| (.+)$", paras[k].strip(), re.S)
        if not m:
            k += 1
            continue
        first = k - 1
        while first - 1 >= 0 and paras[first - 1].lstrip().startswith("|"):
            first -= 1
        assert paras[first].lstrip().startswith("|"), f"Table {m.group(1)} caption not under a table"
        seen.append(int(m.group(1)))
        title, _, note = m.group(2).partition(". ")
        cap = f": **Table {m.group(1)} | {tie_last(title.rstrip('.'))}.** {note}".rstrip()
        del paras[k]
        paras.insert(first, cap)
        k += 1
    assert seen == list(range(1, len(seen) + 1)), f"main table captions out of order: {seen}"
    return "\n\n".join(paras)


def references(md: str) -> str:
    """'## References' list of '[n] ... https://doi.org/X' lines -> preamble preprintrefs environment."""
    a = md.index("\n## References\n") + len("\n## References\n")
    b = md.index("\n## ", a)
    entries = [l.strip() for l in md[a:b].splitlines() if l.strip() and l.strip() != "---"]
    texts, dois = [], []
    for k, e in enumerate(entries, 1):
        m = re.match(r"^\[(\d+)\] (.+) (https://doi\.org/\S+)$", e)
        assert m and int(m.group(1)) == k, e
        assert re.fullmatch(r"https://doi\.org/[\w./:()-]+", m.group(3)), m.group(3)
        texts.append(m.group(2))
        dois.append(m.group(3))
    items = pandoc("\n\n".join(texts)).strip().split("\n\n")
    assert len(items) == len(entries)
    tex = ["\\begin{preprintrefs}\\raggedright"]
    for it, doi in zip(items, dois):
        tex.append(f"\\item {it.strip()} \\mbox{{\\href{{{doi}}}{{{doi}}}}}")
    tex.append("\\end{preprintrefs}")
    return md[:a] + raw("\n".join(tex)) + md[b:]


def build_body(md: str) -> tuple[str, str, str]:
    head, body = md[:md.index("\n---\n")], md[md.index("\n---\n") + 5:]
    hl = [l.strip() for l in head.splitlines() if l.strip()]
    assert hl[0].startswith("# ") and hl[1] == AUTHOR, hl
    title, date = hl[0][2:].strip(), hl[2]

    body = "\n".join(l for l in body.split("\n") if l.strip() != "---")

    # main figures after the paragraph that first cites them
    paras = body.split("\n\n")
    placed: dict[int, int] = {}
    for i, p in enumerate(paras):
        if p.lstrip().startswith(("#", "|")):
            continue
        for n in FIGS:
            if n not in placed and re.search(rf"(?<!Data )Fig\. {n}(?![0-9])", p):
                placed[n] = i
    assert sorted(placed) == list(FIGS), placed
    order = sorted(FIGS, key=lambda n: placed[n])
    assert order == sorted(order), f"main figures first cited out of order: {order}"
    for n in sorted(FIGS, key=lambda k: -placed[k]):
        paras.insert(placed[n] + 1, main_figure(n))
    body = "\n\n".join(paras)

    body = table_captions(table_widths(inline_ties(body)))
    body = references(body)
    # Code and Data Availability is mostly file paths: set it ragged-right rather than stretching the spaces
    cda, refs_h = "\n## Code and Data Availability\n", "\n## References\n"
    assert body.count(cda) == 1 and body.count(refs_h) == 1
    body = body.replace(cda, cda + raw("\\begingroup\\raggedright"), 1).replace(refs_h, raw("\\par\\endgroup") + refs_h, 1)
    # Supplementary Table S4 (two-part matrix) opens a fresh landscape page so its heading and note stay with
    # the table; S2 and S3 flow on (a forced break straight after a longtable can strand a repeated head row)
    body = re.sub(r"^(### Supplementary Table S(\d+) \|)",
                  lambda m: (raw("\\clearpage") + "\n" if int(m.group(2)) in NEW_PAGE_STABLES else "") + m.group(1),
                  body, flags=re.M)
    # headings: tie the last two words (no hyphenation comes from the preamble's \\titleformat)
    body = re.sub(r"^(#{3,} )(.+)$", lambda m: m.group(1) + tie_last(m.group(2)), body, flags=re.M)

    # Extended Data: own pages, figures first, then the notes
    ed_head = "\n## Extended Data\n"
    assert body.count(ed_head) == 1
    body = body.replace(ed_head, "\n" + ed_section(), 1)
    # Supplementary Material on landscape pages
    sup = "\n## Supplementary Material\n"
    assert body.count(sup) == 1
    body = body.replace(sup, raw("\\endgroup\n\\clearpage\n\\begin{landscape}") + sup, 1) + raw("\\end{landscape}")

    # inline code spans (Code and Data Availability only, per lint) -> breakable \path{}
    body = re.sub(r"`([^`\n]+)`", lambda m: "\\path{" + m.group(1) + "}", body)
    # bare repository paths in prose (e.g. Supplementary table notes) -> breakable \path{} too
    body = re.sub(r"(?<![{/\w])((?:results|scripts|docs|splits|figures)/[\w.*/-]*\w)", r"\\path{\1}", body)
    # keep "Fig. N" / "Figs N–M" on one line
    body = re.sub(r"\b(Figs?\.?) (?=\d)", "\\1\u00a0", body)

    # '## X' -> \section, '### X' -> \subsection
    tex = pandoc(re.sub(r"^(#{2,})", lambda m: m.group(1)[1:], body, flags=re.M))
    tex = tex.replace(MBOX_OPEN, "\\mbox{").replace(MBOX_CLOSE, "}")
    # web links: navy roman text like the DOIs (\\url would set ':' in maths mono, which lacks U+2236)
    tex = re.sub(r"\\url\{(https?://[\w./-]+)\}", r"\\mbox{\\href{\1}{\1}}", tex)
    assert "\\url{" not in tex, "unhandled \\url"
    return pandoc(tie_last(title)).strip(), date, tex


PREAMBLE_EXTRA = r"""
% ---- build additions (scripts/build_manuscript_pdf.py) ----
\usepackage{calc}
\usepackage{etoolbox}
\usepackage{newunicodechar}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\newfontfamily\lmmathtext{latinmodern-math.otf}
\AtBeginEnvironment{longtable}{\footnotesize\linespread{1.0}\selectfont}
\setlength{\LTpre}{6pt}\setlength{\LTpost}{8pt}
\DeclareCaptionFont{nohyph}{\hyphenpenalty=10000\exhyphenpenalty=10000}
\captionsetup[longtable]{font={small,nohyph},labelformat=empty,justification=raggedright,singlelinecheck=false,skip=4pt}
\setcounter{topnumber}{1}\renewcommand{\floatpagefraction}{0.6}
\urlstyle{tt}
\def\UrlBreaks{\do\/\do\_}\def\UrlBigBreaks{}\Urlmuskip=0mu\relax
\setlength{\emergencystretch}{3em}
\makeatletter\renewcommand{\verbatim@font}{\scriptsize\ttfamily}\makeatother
\date{}
"""


def preamble(title_plain: str) -> str:
    tpl = PREAMBLE.read_text(encoding="utf-8")
    subs = {
        r"\setmainfont{Latin Modern Roman}":
            r"\setmainfont{lmroman10}[Extension=.otf,UprightFont=*-regular,BoldFont=*-bold,"
            r"ItalicFont=*-italic,BoldItalicFont=*-bolditalic]",
        r"\setmathfont{Latin Modern Math}": r"\setmathfont{latinmodern-math.otf}",
        r"\setmonofont{Latin Modern Mono}[Scale=MatchLowercase]":
            r"\setmonofont{lmmono10}[Extension=.otf,UprightFont=*-regular,ItalicFont=*-italic,Scale=MatchLowercase]",
        "pdftitle={__TITLE__}": "pdftitle={" + title_plain + "}",
        # template fix: amsmath must precede unicode-math, and amssymb clashes with it (\eth already
        # defined); unicode-math already provides every AMS symbol.
        r"\usepackage{fontspec}": r"\usepackage{amsmath}" + "\n" + r"\usepackage{fontspec}",
        r"\usepackage{amsmath,amssymb}": "% amsmath loaded before unicode-math; amssymb dropped (build fix)",
    }
    for a, b in subs.items():
        assert tpl.count(a) == 1, f"preamble template changed: {a!r}"
        tpl = tpl.replace(a, b)
    return tpl + PREAMBLE_EXTRA


def compile_once(tex: str, td: Path) -> tuple[bool, str]:
    (td / "main.tex").write_text(tex, encoding="utf-8")
    env = dict(os.environ, SOURCE_DATE_EPOCH="0")
    r = subprocess.run([tool("tectonic"), "--keep-logs", "--chatter", "minimal", "main.tex"],
                       cwd=td, capture_output=True, text=True, env=env)
    log = (td / "main.log").read_text(encoding="utf-8", errors="replace") if (td / "main.log").exists() else ""
    if r.returncode != 0:
        sys.exit(f"tectonic failed:\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}")
    return True, log


_LT_RE = re.compile(r"\\begin\{longtable\}.*?\\end\{longtable\}", re.S)
_COL_RE = re.compile(r"p\{(\(\\linewidth - \d+\\tabcolsep\) \* \\real\{[\d.]+\})\}")


def _body_rows(lt: str) -> tuple[int, int, list[list[str]]]:
    a = lt.index("\\endlastfoot\n") + len("\\endlastfoot\n")
    z = lt.index("\\end{longtable}")
    body = lt[a:z].rstrip()
    assert body.endswith("\\\\"), body[-40:]
    rows = [r.split(" & ") for r in body[:-2].rstrip().split(" \\\\\n")]
    return a, z, rows


def busy_rules(pre: str, body: str, td: Path) -> str:
    """§2.4.2: measure every body cell of every longtable at its real column width (probe compile);
    tables whose busiest row wraps to > 1 line get \\busyrowsep between all body rows."""
    tables = list(_LT_RE.finditer(body))
    probe = [pre, "\\newlength{\\probelen}", "\\begin{document}"]
    for t, m in enumerate(tables):
        lt = m.group(0)
        land = body.rfind("\\begin{landscape}", 0, m.start()) > body.rfind("\\end{landscape}", 0, m.start())
        cols = _COL_RE.findall(lt.split("\\caption", 1)[0] if "\\caption" in lt else lt.split("\\toprule", 1)[0])
        _, _, rows = _body_rows(lt)
        assert all(len(r) == len(cols) for r in rows), (t, len(cols), [len(r) for r in rows])
        probe.append("\\begin{landscape}" if land else "")
        for r, row in enumerate(rows):
            for c, cell in enumerate(row):
                probe.append(f"\\setlength{{\\probelen}}{{{cols[c]}}}"
                             f"\\setbox0\\vbox{{\\hsize=\\probelen\\footnotesize\\raggedright {cell.strip()}\\par"
                             f"\\xdef\\probenl{{\\the\\prevgraf}}}}\\typeout{{PROBE:{t}:{r}:{c}:\\probenl}}")
        probe.append("\\end{landscape}" if land else "")
    probe.append("\\mbox{}\n\\end{document}")  # one page, so the engine has output
    _, log = compile_once("\n".join(probe), td)
    lines: dict[int, int] = {}
    for t, r, c, n in re.findall(r"PROBE:(\d+):(\d+):(\d+):(\d+)", log):
        lines[int(t)] = max(lines.get(int(t), 0), int(n))
    assert sorted(lines) == list(range(len(tables))), "probe did not measure every table"
    out, pos, ruled = [], 0, []
    for t, m in enumerate(tables):
        lt = m.group(0)
        if lines[t] > 1:
            a, z, rows = _body_rows(lt)
            lt = lt[:a] + " \\\\\n\\busyrowsep\n".join(" & ".join(r) for r in rows) + " \\\\\n" + lt[z:]
            ruled.append(t)
        out += [body[pos:m.start()], lt]
        pos = m.end()
    out.append(body[pos:])
    # (vii): every multi-line table carries the rules, no single-line table does
    for t in range(len(tables)):
        assert (t in ruled) == (lines[t] > 1)
    print(f"busy-table rules: {len(ruled)}/{len(tables)} tables (max wrapped lines per table: "
          + ", ".join(str(lines[t]) for t in range(len(tables))) + ")")
    return "".join(out)


def build() -> None:
    md = DRAFT.read_text(encoding="utf-8")
    lint(md)
    title_tex, date, body = build_body(md)
    title_plain = re.sub(r"[`*]", "", md.splitlines()[0][2:]).replace("{", "").replace("}", "")
    pre = preamble(title_plain)
    with tempfile.TemporaryDirectory(dir=ROOT / "manuscript", prefix=".m65_build_") as td:
        td = Path(td)
        body = busy_rules(pre, body, td)
        doc = (pre + "\n%%FALLBACK%%\n\\begin{document}\n"
               f"\\preprinttitleblock{{{title_tex}}}{{{date}}}\n" + body + "\n\\end{document}\n")
        _, log = compile_once(doc.replace("%%FALLBACK%%", ""), td)
        missing = sorted(set(re.findall(r"Missing character: There is no .*?\(U\+([0-9A-F]{4,5})\)", log)))
        if missing:  # draw glyphs Latin Modern Roman lacks from Latin Modern Math, by codepoint
            fb = "\n".join(f"\\newunicodechar{{{chr(int(h, 16))}}}{{\\mbox{{\\lmmathtext\\char\"{h}\\relax}}}}"
                           for h in missing)
            _, log = compile_once(doc.replace("%%FALLBACK%%", fb), td)
            still = sorted(set(re.findall(r"Missing character: There is no .*?\(U\+([0-9A-F]{4,5})\)", log)))
            if still:
                sys.exit(f"glyphs missing from Latin Modern Roman and Math: {still}")
            print("math-font fallback glyphs: " + " ".join(chr(int(h, 16)) for h in missing))
        over = [float(x) for x in re.findall(r"Overfull \\hbox \(([\d.]+)pt too wide\)", log)]
        if over:
            print(f"note: {len(over)} overfull hbox(es), largest {max(over):.1f} pt")
        if os.environ.get("M65_KEEP"):
            shutil.copyfile(td / "main.log", Path(os.environ["M65_KEEP"]) / "main.log")
            shutil.copyfile(td / "main.tex", Path(os.environ["M65_KEEP"]) / "main.tex")
        shutil.copyfile(td / "main.pdf", OUT)
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    build()
