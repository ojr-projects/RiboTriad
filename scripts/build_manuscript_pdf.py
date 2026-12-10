#!/usr/bin/env python3
"""Compile manuscript/draft.md + the 5 main and 4 Extended Data figures into
manuscript/RiboTriad_manuscript.pdf.

Mode C, Stage M6.5 (docs/MANUSCRIPT_PROTOCOL.md). Deterministic: same inputs
-> byte-identical PDF (document date is unset; no timestamps are embedded).

Pipeline
  1. Read draft.md; split off the title block (H1 + author/record lines).
  2. Light, formatting-only preprocessing (no wording changes):
       - inline code spans that are pure numbers/intervals are unwrapped so
         statistics typeset in the body font rather than monospace;
       - zero-width break opportunities after "_" and "/" in remaining code
         spans so long identifiers cannot overflow the justified measure;
       - lists directly under a paragraph line are honoured (GitHub-style);
       - "Fig. N" citations are bound with a non-breaking space;
       - each figure is inserted as a full-width float right after the
         paragraph that first cites it ("Fig. N"), captioned with its entry
         from "Figure Captions & Supplementary Pointers";
       - the "Table N. ..." paragraph under each main table becomes that
         table's caption (number checked against reading order);
       - Extended Data Figs 1-4 are each set on their own page in an
         "Extended Data" section, captioned from the same pointer list,
         followed on a fresh portrait page by the "Extended Data Note N"
         sections (lifted from just before the Supplementary Tables), and
         the Supplementary Tables start on fresh landscape pages at the end.
     Figure numbers follow the canonical 5 main + 4 Extended Data layout
     (FIGS / ED_FIGS below map display number -> file stem in figures/).
  2b. Typst post-processing of pandoc tables: content-sized columns and
      booktabs-style top / header / bottom rules (styling in the template).
  3. pandoc (markdown -> typst body), then typst compiles
     scripts/manuscript_template.typ with the vector figure PDFs embedded.

Tools: pandoc >= 3.1 and typst >= 0.14 (PDF images). They are looked up on
PATH, then in the micromamba env ``typeset`` (conda-forge: pandoc typst poppler).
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
TEMPLATE = ROOT / "scripts" / "manuscript_template.typ"
OUT = ROOT / "manuscript" / "RiboTriad_manuscript.pdf"

FIGS = {  # main figures: display number -> file stem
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
# Max image height inside the 264 mm text block, leaving room for the caption.
# Figures taller than this (e.g. the model-hierarchy figure, 180 x 268 mm natively)
# are scaled down to fit, which keeps their baked-in 7 pt legend at >= ~6.6 pt.
MAX_FIG_H_MM = 251.0
TEXT_W_MM = 174.0

ZW = "​"


def tool(name: str) -> str:
    p = shutil.which(name)
    if p:
        return p
    cand = Path.home() / "micromamba" / "envs" / "typeset" / "bin" / name
    if cand.exists():
        return str(cand)
    sys.exit(f"missing tool: {name} (micromamba create -n typeset -c conda-forge pandoc typst poppler)")


def pandoc_to_typst(md: str) -> str:
    r = subprocess.run([tool("pandoc"), "-f", "markdown-implicit_figures+lists_without_preceding_blankline", "-t", "typst", "--wrap=none"],
                       input=md, capture_output=True, text=True, check=True)
    # typst spaces an identifier from adjacent upright text; keep "ΔLL" as one token
    return r.stdout.strip().replace('Delta upright("LL")', 'upright("ΔLL")')


NUMERIC = re.compile(r"^[^A-Za-z_`]*$")
DOI = re.compile(r"^10\.\d{4,9}/")


def fix_code_spans(text: str) -> str:
    def repl(m: re.Match) -> str:
        body = m.group(1)
        if NUMERIC.match(body) and not DOI.match(body):
            # plain statistic: unwrap, escaping markdown-active characters
            return re.sub(r"([\\*\[\]<>$#@~^|])", r"\\\1", body)
        return "`" + body.replace("_", "_" + ZW).replace("/", "/" + ZW) + "`"

    return re.sub(r"`([^`\n]+)`", repl, text)


def pdf_size_mm(path: Path) -> tuple[float, float]:
    out = subprocess.run([tool("pdfinfo"), str(path)], capture_output=True, text=True, check=True).stdout
    w, h = re.search(r"Page size:\s+([\d.]+) x ([\d.]+) pts", out).groups()
    return float(w) * 25.4 / 72, float(h) * 25.4 / 72


def figure_block(n: int, caption_typ: str) -> str:
    pdf = ROOT / "figures" / f"{FIGS[n]}.pdf"
    w_mm, h_mm = pdf_size_mm(pdf)
    width = min(TEXT_W_MM, w_mm * MAX_FIG_H_MM / h_mm)
    rel = os.path.relpath(pdf, ROOT)
    return ("\n```{=typst}\n"
            f"#figure(image(\"/{rel}\", width: {width:.1f}mm), placement: auto, scope: \"column\",\n"
            f"  caption: [{caption_typ}]) <fig{n}>\n"
            "```\n")


RAW_TYP = "\n```{{=typst}}\n{}\n```\n"


def ed_block(n: int, caption_typ: str) -> str:
    pdf = ROOT / "figures" / f"{ED_FIGS[n]}.pdf"
    w_mm, h_mm = pdf_size_mm(pdf)
    width = min(TEXT_W_MM, w_mm * MAX_FIG_H_MM / h_mm)
    brk = "#pagebreak(weak: true)\n" if n > 1 else ""
    return RAW_TYP.format(
        f"{brk}#figure(image(\"/figures/{ED_FIGS[n]}.pdf\", width: {width:.1f}mm), kind: \"edfig\",\n"
        f"  supplement: [Extended Data Fig.], caption: [{caption_typ}]) <edfig{n}>")


def table_captions(body: str) -> str:
    """'Table N. text' paragraph under a main table -> pandoc caption ': text' on the
    first table of that group (Table 2 is two stacked pipe tables, Parts A and B)."""
    paras = body.split("\n\n")
    seen = []
    for i in range(len(paras) - 1, -1, -1):
        m = re.match(r"Table (\d+)\. (.+)$", paras[i].strip(), re.S)
        if not m or not paras[i - 1].lstrip().startswith("|"):
            continue
        first = i - 1
        while first - 1 >= 0 and paras[first - 1].lstrip().startswith("|"):
            first -= 1
        seen.append(int(m.group(1)))
        del paras[i]
        paras.insert(first + 1, ": " + m.group(2))
    seen.reverse()
    assert seen and seen == list(range(1, len(seen) + 1)), f"main table captions out of order: {seen}"
    return "\n\n".join(paras)


def style_tables(typ: str) -> str:
    """Content-sized columns and top / header / bottom rules for every pandoc table."""
    n = 0

    def cols(m: re.Match) -> str:
        k = len([c for c in m.group(1).split(",") if c.strip()])
        return f"columns: {k},"

    typ, n = re.subn(r"columns: \(([^)]*)\),", cols, typ)
    typ = re.sub(r"align: \((?:auto,)+\),", "align: left,", typ)
    typ = typ.replace("align(center)[#table(", "align(left)[#table(")
    typ = typ.replace("    table.header(", "    table.hline(stroke: 0.8pt),\n    table.header(")
    typ = typ.replace("    table.hline(),", "    table.hline(stroke: 0.4pt),")
    typ = re.sub(r"(\],\n)(  \)\])", r"\1    table.hline(stroke: 0.8pt),\n\2", typ)
    assert typ.count("table.hline(stroke: 0.8pt)") == 2 * n, "table rule insertion mismatch"
    return typ


def build() -> None:
    md = DRAFT.read_text(encoding="utf-8")

    # ---- title block -------------------------------------------------------
    first_rule = md.index("\n---\n")
    head, body = md[:first_rule], md[first_rule + 5:]
    title_line = head.splitlines()[0]
    assert title_line.startswith("# ")
    title_md = title_line[2:].strip()
    meta_md = "\n".join(head.splitlines()[1:]).strip()

    # ---- figure captions (from the pointer list at the end) ----------------
    caps = {}
    for n in FIGS:
        m = re.search(rf"^- \*\*Figure {n}\*\* \(`figures/{FIGS[n]}\.png`[^\n]*?\): (.+)$", body, re.M)
        assert m, f"caption for Figure {n} ({FIGS[n]}) not found"
        caps[n] = m.group(1).strip()
    ed_caps = {}
    for n in ED_FIGS:
        m = re.search(rf"^- \*\*Extended Data Fig\. {n}\*\* \(`figures/{ED_FIGS[n]}\.png`[^\n]*?\): (.+)$",
                      body, re.M)
        assert m, f"caption for Extended Data Fig. {n} ({ED_FIGS[n]}) not found"
        ed_caps[n] = m.group(1).strip()

    # ---- insert each figure after the paragraph that first cites it --------
    paras = body.split("\n\n")
    placed: dict[int, int] = {}
    for i, p in enumerate(paras):
        if p.lstrip().startswith(("#", "- **Figure", "- **Extended Data")):
            continue
        for n in FIGS:
            if n not in placed and re.search(rf"(?<!Data )Fig\. {n}(?![0-9])", p):
                placed[n] = i
    assert sorted(placed) == list(FIGS), placed
    order = sorted(FIGS, key=lambda n: placed[n])
    assert order == sorted(order), f"figures first cited out of order: {order}"
    cap_typ = {n: pandoc_to_typst(fix_code_spans(caps[n])) for n in FIGS}
    for n in sorted(FIGS, key=lambda k: -placed[k]):
        paras.insert(placed[n] + 1, figure_block(n, cap_typ[n]))
    body = "\n\n".join(paras)
    body = table_captions(body)

    # ---- Extended Data page, then Supplementary Tables on a fresh page -----
    sup = "\n## Supplementary Tables\n"
    assert body.count(sup) == 1
    brk = RAW_TYP.format("#pagebreak(weak: true)")
    # the wide six-column supplementary tables are set landscape (one row per line)
    land = RAW_TYP.format("#set page(flipped: true)")
    ed_typ = "".join(ed_block(n, pandoc_to_typst(fix_code_spans(ed_caps[n]))) for n in sorted(ED_FIGS))
    # Extended Data Notes (## Extended Data Note N: ...) sit in the draft just before the
    # Supplementary Tables; lift them out and set them, as subsections, on a fresh portrait
    # page after the Extended Data figures (before the landscape switch).
    notes = re.findall(r"\n## Extended Data Note \d+:.*?(?=\n## )", body, re.S)
    assert len(notes) >= 1, "Extended Data Note 1 not found"
    for nt in notes:
        body = body.replace(nt, "", 1)
    notes_md = "".join("\n" + re.sub(r"\n---\s*$", "\n", nt.replace("\n## ", "\n### ", 1)) for nt in notes)
    body = body.replace(sup, brk + "\n## Extended Data\n" + ed_typ + brk + notes_md + land + sup)

    # keep "Fig. N" / "Figs N–M" on one line (non-breaking space; formatting only)
    body = re.sub(r"\b(Figs?\.?) (?=\d)", "\\1\u00a0", body)
    body_typ = style_tables(pandoc_to_typst(fix_code_spans(body)))
    title_typ = pandoc_to_typst(fix_code_spans(title_md))
    meta_typ = pandoc_to_typst(fix_code_spans(meta_md))
    title_plain = re.sub(r"[`*]", "", title_md).replace('"', "'")

    tpl = TEMPLATE.read_text(encoding="utf-8")
    tpl = (tpl.replace("RIBOTRIAD_TITLE_PLAIN", title_plain)
              .replace("RIBOTRIAD_TITLE", title_typ)
              .replace("RIBOTRIAD_META", meta_typ))

    with tempfile.TemporaryDirectory(dir=ROOT / "manuscript", prefix=".m65_build_") as td:
        td = Path(td)
        (td / "main.typ").write_text(tpl, encoding="utf-8")
        (td / "body.typ").write_text(body_typ + "\n", encoding="utf-8")
        env = dict(os.environ, SOURCE_DATE_EPOCH="0")
        subprocess.run([tool("typst"), "compile", "--root", str(ROOT), str(td / "main.typ"), str(OUT)],
                       check=True, env=env)
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    build()
