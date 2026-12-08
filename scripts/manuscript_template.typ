// RiboTriad manuscript layout (Mode C, Stage M6.5).
// Compiled by scripts/build_manuscript_pdf.py; the body is generated from
// manuscript/draft.md by pandoc and #include'd below.  Edit prose in draft.md,
// never in the generated body.

#let ink = rgb("#1a1a1a")
#let accent = rgb("#5b2c8f")
#let muted = rgb("#5f6368")
#let serif = ("Libertinus Serif", "New Computer Modern")
#let mono = ("DejaVu Sans Mono",)

// pandoc's typst writer emits #horizontalrule for "---"; sections already
// break visually, so render it as a little air.
#let horizontalrule = v(0.4em)

#set document(title: "RIBOTRIAD_TITLE_PLAIN", date: none)
#set page(
  paper: "a4",
  margin: (x: 18mm, top: 17mm, bottom: 16mm),
  header: context {
    if counter(page).get().first() > 1 [
      #set text(size: 7.5pt, fill: muted)
      RiboTriad — manuscript draft for O.J.R. deep read (Mode C M6.5)
      #h(1fr) #counter(page).display("1 / 1", both: true)
    ]
  },
  footer: none,
)
#set text(font: serif, size: 10pt, fill: ink, lang: "en", hyphenate: true)
#set par(justify: true, leading: 0.58em, spacing: 0.95em, first-line-indent: 0pt)
#set par.line(numbering: n => text(size: 5.5pt, fill: luma(150))[#n], numbering-scope: "page")

// headings
#set heading(numbering: none)
#show heading.where(level: 1): it => {
  set text(size: 15pt, weight: "bold", fill: ink)
  block(above: 0.2em, below: 0.8em, it.body)
}
#show heading.where(level: 2): it => {
  set text(size: 12pt, weight: "bold", fill: accent)
  block(above: 1.3em, below: 0.6em, sticky: true, it.body)
}
#show heading.where(level: 3): it => {
  set text(size: 10.5pt, weight: "bold", fill: ink)
  block(above: 1.0em, below: 0.5em, sticky: true, it.body)
}

// code: inline spans (file paths, identifiers) stay in the body serif so the
// prose keeps one typeface; only the single block listing is monospace.
#show raw.where(block: false): it => text(font: serif, size: 1.25em, it.text)  // undo the default 0.8em raw size
#show raw.where(block: true): it => block(
  width: 100%, fill: rgb("#f4f4f6"), inset: (x: 7pt, y: 6pt), radius: 2pt,
  text(font: mono, size: 7.6pt, it),
)
#show math.equation.where(block: true): set block(above: 0.9em, below: 0.9em)
#show link: set text(fill: accent)

// figures: full-width floats; the image carries its own baked-in legend
#show figure.caption: it => {
  set text(size: 8.5pt)
  set par(justify: false)
  set align(left)
  [*#it.supplement #context it.counter.display(it.numbering).* #it.body]
}
#set figure(gap: 0.55em)

// tables: booktabs-style rules (inserted by the build script), small tabular
// lining figures, header repeated on page breaks, captions above.
#show figure.where(kind: table): set figure.caption(position: top)
#show figure.where(kind: table): set block(breakable: true)
#show figure.where(kind: table): set align(left)
#show figure.where(kind: table): set block(above: 1.1em, below: 1.2em)
#set table(stroke: none, inset: (x: 3.2pt, y: 2.6pt))
#show table: set text(size: 7.3pt, number-type: "lining", number-width: "tabular")
#show table: set par(justify: false, leading: 0.42em)
#show table.cell.where(y: 0): set text(weight: "bold")

// extended data figures: own counter, top of their own page
#show figure.where(kind: "edfig"): set block(breakable: false)

// ---------------------------------------------------------------- title block
#block(width: 100%, below: 1.1em)[
  #set par(justify: false)
  #text(size: 16pt, weight: "bold")[RIBOTRIAD_TITLE]
  #v(0.5em)
  #text(size: 9.5pt)[RIBOTRIAD_META]
]

#include "body.typ"
