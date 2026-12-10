#!/usr/bin/env python3
"""Compile manuscript/draft.md + the 5 main and 4 Extended Data figures into
manuscript/RiboTriad_manuscript.pdf (Mode C, Stage M6.5; docs/MANUSCRIPT_PROTOCOL.md §2.3).

Engine: pandoc (markdown -> LaTeX body) + XeLaTeX via tectonic, using the canonical preamble
docs/templates/MANUSCRIPT_PREAMBLE.tex (Latin Modern Roman / Math / Mono, 24 mm margins,
1.12 leading, booktabs, no line numbers). Deterministic: SOURCE_DATE_EPOCH is pinned, so the
same inputs give a byte-identical PDF.

Pipeline
  1. Pre-typeset lint gate (§2.3.6): author present and no placeholder; structured abstract
     (Motivation / Results / Conclusion, no Availability block, <= 275 words); no process or
     governance tokens in the Abstract or Results; no inline code outside Code and Data
     Availability; no bold inside body paragraphs (abstract run-in labels excepted); no
     Figure Captions / Figure Legends dump; canonical section order.
  2. Formatting-only preprocessing (no wording changes):
       - title block -> \\preprinttitleblock{title}{date};
       - horizontal rules dropped (sections carry the structure);
       - each main figure (it carries its own "Fig. N | ..." legend) floats near the
         paragraph that first cites it, at 180 mm (overhanging the 24 mm margins);
       - "Table N | ..." paragraphs become booktabs captions above the first table of
         their group; pipe-table column widths follow the longest cell in each column;
       - Extended Data Figs 1-4 open the Extended Data section, one per page
         (\\fullpagefigure from the preamble), followed by Extended Data Note 1;
       - the Supplementary Material section is set on landscape pages;
       - inline file paths (Code and Data Availability only) become breakable \\path{};
       - "Fig. N" citations are bound with a non-breaking space.
  3. tectonic compiles; any glyph missing from Latin Modern Roman is drawn from Latin
     Modern Math by codepoint (second pass), and a glyph missing from both fails the build.

Two template issues are corrected at build time and noted for upstream: amsmath must load before
unicode-math, and amssymb (which unicode-math supersedes) clashes with it. The preamble's \\setmainfont{Latin Modern Roman} etc. name system fonts, which tectonic cannot
resolve; the build substitutes the same Latin Modern faces by file name from the TeX bundle
(lmroman10-*.otf, latinmodern-math.otf, lmmono10-regular.otf). Nothing else in the preamble changes.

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
        if "**" in bold:
            errs.append(f"bold-for-emphasis in section '{name}'")
    if errs:
        sys.exit("M6.5 lint gate FAILED:\n  - " + "\n  - ".join(errs))
    print(f"lint gate passed (abstract {n_words} words)")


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


def ed_section(heading_tex: str) -> str:
    """Extended Data heading + Extended Data Fig. 1 on one widened page, then one page per figure."""
    out = []
    for n, stem in sorted(ED_FIGS.items()):
        pdf = ROOT / "figures" / f"{stem}.pdf"
        assert pdf.exists(), pdf
        if n == 1:  # same 15 mm full-figure geometry as \fullpagefigure, with the section heading on top
            out.append("\\clearpage\n\\newgeometry{top=12mm,bottom=14mm,left=15mm,right=15mm,footskip=6mm}\n"
                       + heading_tex + "\n\\begin{center}\n"
                       f"\\includegraphics[width=180mm,height=\\textheight-3\\baselineskip,keepaspectratio]{{{pdf}}}\n"
                       "\\end{center}\n\\clearpage\n\\restoregeometry")
        else:
            out.append(f"\\fullpagefigure{{{pdf}}}")
    return raw("\n".join(out))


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
        cap = f": **Table {m.group(1)} |** {m.group(2)}"
        del paras[k]
        paras.insert(first, cap)
        k += 1
    assert seen == list(range(1, len(seen) + 1)), f"main table captions out of order: {seen}"
    return "\n\n".join(paras)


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

    body = table_captions(table_widths(body))

    # Extended Data: own pages, figures first, then the notes
    ed_head = "\n## Extended Data\n"
    assert body.count(ed_head) == 1
    body = body.replace(ed_head, "\n" + ed_section("\\section{Extended Data}\\label{extended-data}"), 1)
    # Supplementary Material on landscape pages
    sup = "\n## Supplementary Material\n"
    assert body.count(sup) == 1
    body = body.replace(sup, raw("\\clearpage\n\\begin{landscape}") + sup, 1) + raw("\\end{landscape}")

    # inline code spans (Code and Data Availability only, per lint) -> breakable \path{}
    body = re.sub(r"`([^`\n]+)`", lambda m: "\\path{" + m.group(1) + "}", body)
    # bare repository paths in prose (e.g. Supplementary table notes) -> breakable \path{} too
    body = re.sub(r"(?<![{/\w])((?:results|scripts|docs|splits|figures)/[\w.*/-]*\w)", r"\\path{\1}", body)
    # keep "Fig. N" / "Figs N–M" on one line
    body = re.sub(r"\b(Figs?\.?) (?=\d)", "\\1\u00a0", body)

    # '## X' -> \section, '### X' -> \subsection
    tex = pandoc(re.sub(r"^(#{2,})", lambda m: m.group(1)[1:], body, flags=re.M))
    tex = row_rules(tex, ROW_RULED_TABLES)
    return pandoc(title).strip(), date, tex


ROW_RULED_TABLES = (1,)  # dense main tables that get thin grey rules between body rows


def row_rules(tex: str, tables: tuple[int, ...]) -> str:
    """Thin grey \\rowsep rule between the body rows of the named main tables."""
    for n in tables:
        cap = f"\\caption{{\\textbf{{Table {n} \\textbar{{}}}}"
        assert tex.count(cap) == 1, f"Table {n} caption not found once"
        i = tex.index(cap)
        a = tex.index("\\endlastfoot\n", i) + len("\\endlastfoot\n")
        z = tex.index("\\end{longtable}", a)
        rows = tex[a:z].rstrip("\n").split(" \\\\\n")
        assert len(rows) > 1, f"Table {n}: no body rows split"
        tex = tex[:a] + " \\\\\n\\rowsep\n".join(rows) + "\n" + tex[z:]
    return tex


PREAMBLE_EXTRA = r"""
% ---- build additions (scripts/build_manuscript_pdf.py) ----
\usepackage{calc}
\usepackage{etoolbox}
\usepackage{newunicodechar}
\usepackage{colortbl}
\newcommand{\rowsep}{\arrayrulecolor{black!25}\specialrule{0.3pt}{1.2pt}{1.2pt}\arrayrulecolor{black}}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\newfontfamily\lmmathtext{latinmodern-math.otf}
\AtBeginEnvironment{longtable}{\footnotesize}
\setlength{\LTpre}{6pt}\setlength{\LTpost}{8pt}
\captionsetup[longtable]{font=small,labelformat=empty,justification=raggedright,singlelinecheck=false,skip=4pt}
\setcounter{topnumber}{1}\renewcommand{\floatpagefraction}{0.6}
\urlstyle{tt}
\def\UrlBreaks{\do\/\do\_\do\.\do\-}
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


def build() -> None:
    md = DRAFT.read_text(encoding="utf-8")
    lint(md)
    title_tex, date, body = build_body(md)
    title_plain = re.sub(r"[`*]", "", md.splitlines()[0][2:]).replace("{", "").replace("}", "")
    doc = (preamble(title_plain) + "\n%%FALLBACK%%\n\\begin{document}\n"
           f"\\preprinttitleblock{{{title_tex}}}{{{date}}}\n" + body + "\n\\end{document}\n")
    with tempfile.TemporaryDirectory(dir=ROOT / "manuscript", prefix=".m65_build_") as td:
        td = Path(td)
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
