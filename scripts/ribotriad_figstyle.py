"""Shared visual grammar for RiboTriad manuscript figures (Mode C, Stage M2).

Every number drawn by the figure scripts is read at render time from the frozen,
read-only JSON artifacts in ``results/`` -- nothing is hard-coded.

Layout contract (docs/MANUSCRIPT_PROTOCOL.md section 1.3): each figure is a
180 mm composite whose rich "for-dummies" legend is rendered *inside* the
exported canvas, directly below the plots, at exactly the axis-label font size
(``LABEL_FS``).

Plotting env: any Python with matplotlib >= 3.8 and numpy (the pipeline venv has
no matplotlib; figures were built with micromamba env ``chimera``).
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_agg import RendererAgg  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FIG_DIR = ROOT / "figures"

MM = 1.0 / 25.4
FULL_W = 180.0 * MM  # double-column width, inches

# ---- typography -----------------------------------------------------------
LABEL_FS = 7.0    # axis labels == baked-in legend text (protocol rule)
TICK_FS = 6.3
SMALL_FS = 5.9    # in-plot value annotations
TITLE_FS = 7.2

# ---- palette (CVD-aware; Paul Tol muted + WEFT purple/orange grammar) -------
INK = "#1a1a1a"
DARK_GREY = "#4d4d4d"
GREY = "#8c8c8c"
LIGHT_GREY = "#d9d9d9"
BG = "#f4f4f6"
PURPLE = "#5b2c8f"       # v0.6_Primary / Order-3
MID_PURPLE = "#9970ab"
LIGHT_PURPLE = "#e7d4e8"
TEAL = "#1b9e77"         # Order-2 (Dense21)
LIGHT_TEAL = "#cdeee3"
SLATE = "#5e7c99"        # Order-1 (O1)
ORANGE = "#b35806"       # caveats / qualified / neural deficit
MID_ORANGE = "#e08214"
LIGHT_ORANGE = "#fee0b6"
RED = "#c0392b"
GOLD = "#d9a019"

# evaluation designs -- one colour + marker everywhere
DESIGNS = ["pooled", "B1_to_B2", "B2_to_B1"]
DESIGN_LABEL = {"pooled": "Pooled", "B1_to_B2": "B1→B2", "B2_to_B1": "B2→B1"}
DESIGN_COLOR = {"pooled": "#332288", "B1_to_B2": "#aa4499", "B2_to_B1": "#2a9d8f"}
DESIGN_MARKER = {"pooled": "o", "B1_to_B2": "s", "B2_to_B1": "D"}

SUBSETS = ["sensitivity_full_unpurged", "primary_multi_mapping_purged", "sensitivity_aa7mer_homology_purged"]
SUBSET_LABEL = {
    "sensitivity_full_unpurged": "unpurged",
    "primary_multi_mapping_purged": "paralog-purged",
    "sensitivity_aa7mer_homology_purged": "7-mer purged",
}
PRIM = "primary_multi_mapping_purged"
AA7 = "sensitivity_aa7mer_homology_purged"
FULL = "sensitivity_full_unpurged"

NULLS = ["WT1_vs_WT2", "d1_vs_d2", "Swapped_d1WT2_vs_WT1d2", "Batch_B1_vs_B2"]
NULL_LABEL = {
    "WT1_vs_WT2": "WT1 vs WT2",
    "d1_vs_d2": "eIF5Ad1 vs eIF5Ad2",
    "Swapped_d1WT2_vs_WT1d2": "Swapped batch",
    "Batch_B1_vs_B2": "Batch B1 vs B2",
}


def setup_rc() -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "font.size": LABEL_FS,
        "axes.titlesize": TITLE_FS,
        "axes.labelsize": LABEL_FS,
        "xtick.labelsize": TICK_FS,
        "ytick.labelsize": TICK_FS,
        "legend.fontsize": SMALL_FS + 0.2,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.55,
        "ytick.major.width": 0.55,
        "xtick.major.size": 2.4,
        "ytick.major.size": 2.4,
        "lines.linewidth": 1.0,
        "patch.linewidth": 0.5,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
        "mathtext.default": "regular",
        "svg.hashsalt": "ribotriad",
    })


def load(name: str) -> dict:
    return json.loads((RES / name).read_text(encoding="utf-8"))


def fmt_signed(x: float, nd: int = 2) -> str:
    return f"{x:+,.{nd}f}".replace("-", "−")


def fmt_ci(ci, nd: int = 2) -> str:
    return f"[{fmt_signed(ci[0], nd)}, {fmt_signed(ci[1], nd)}]"


def panel_label(ax, letter: str, subtitle: str = "", x: float = -0.10, y: float = 1.04) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10, fontweight="bold",
            color=INK, va="bottom", ha="left")
    if subtitle:
        ax.annotate(subtitle, xy=(x, y), xycoords="axes fraction", xytext=(11, 0.6),
                    textcoords="offset points", fontsize=TITLE_FS, fontstyle="italic",
                    color=DARK_GREY, va="bottom", ha="left")


def clean(ax, grid: str | None = None) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid:
        ax.grid(axis=grid, color="#e5e7eb", linewidth=0.45, zorder=0)
        ax.set_axisbelow(True)


# ---- baked-in legend --------------------------------------------------------
_RENDERER = RendererAgg(100, 100, 720.0)  # measure at 720 dpi (sub-point accuracy), report in points


def _text_width_pt(s: str, prop: FontProperties) -> float:
    w, _, _ = _RENDERER.get_text_width_height_descent(s, prop, ismath=False)
    return w / 10.0


# numeric / relational / unit pairs kept on one line ("p ≤ 0.001", "2.1 × 10⁻⁵", "+24.21 nats", "r = 0.45")
_OPS = {"=", "≤", "≥", "<", ">", "×", "±", "≈", "→", "−", "+", "–"}
_UNITS = {"nats", "nat", "nt", "bp", "kb", "Mb", "mm", "ORFs", "genes", "families", "folds", "reads", "seeds",
          "%", "df", "s", "min"}
_NUM = re.compile(r"^[−+\-–(\[]?[\d.,]+[\d%)\],;:.]*$")


def _tokens(text: str) -> list[str]:
    """Split on spaces, then glue operator/number/unit runs into unbreakable tokens."""
    words = text.split()
    out: list[str] = []
    i = 0
    while i < len(words):
        w = words[i]
        # "x op y" -> one token (op is a bare relational/arithmetic sign)
        while i + 2 < len(words) and words[i + 1] in _OPS:
            w = w + " " + words[i + 1] + " " + words[i + 2]
            i += 2
        # number followed by a unit word
        if i + 1 < len(words) and _NUM.match(w.split(" ")[-1]) and words[i + 1].rstrip(".,;:)]") in _UNITS:
            w = w + " " + words[i + 1]
            i += 1
        out.append(w)
        i += 1
    return out


def _wrap(text: str, width_pt: float, prop: FontProperties) -> list[str]:
    """Balanced dynamic-programming (Knuth–Plass style) ragged-right wrap (MANUSCRIPT_PROTOCOL §2.4.3).

    Minimises the summed squared slack of every non-final line; a final line shorter than 25% of the
    width, or holding <= 2 short words (< 14 characters), is heavily penalised. Numeric / unit / relational
    pairs are atomic tokens, so they never split across lines.
    """
    toks = _tokens(text)
    if not toks:
        return []
    space = _text_width_pt(" ", prop)
    tw = [_text_width_pt(t, prop) for t in toks]
    n = len(toks)
    INF = float("inf")
    best = [INF] * (n + 1)
    brk = [0] * (n + 1)
    best[0] = 0.0
    for j in range(1, n + 1):          # line ends after token j-1
        w = -space
        for i in range(j - 1, -1, -1):  # line starts at token i
            w += tw[i] + space
            if w > width_pt and i < j - 1:
                break
            slack = max(width_pt - w, 0.0) / width_pt
            if j == n:
                line = " ".join(toks[i:j])
                cost = 0.0
                if w < 0.25 * width_pt and i > 0:
                    cost += 1e4
                if (j - i) <= 2 and len(line) < 14 and i > 0:
                    cost += 1e4
            else:
                cost = 100.0 * slack ** 2
            if w > width_pt:  # single over-long token: allow, but discourage
                cost += 1e6
            c = best[i] + cost
            if c < best[j]:
                best[j], brk[j] = c, i
    lines, j = [], n
    while j > 0:
        i = brk[j]
        lines.append(" ".join(toks[i:j]))
        j = i
    return lines[::-1]


LINE_SPACING = 1.25   # line_h = 1.25 x font size (§2.4.1)
TITLE_GAP = 0.25      # after the bold "Fig. N | ..." line, in line heights
PARA_GAP = 0.30       # between overview and panel paragraphs, in line heights
LEGEND_MARGIN = 5.0 * MM   # left/right legend margin (hairline and text), inches
RULE_COLOR = "#BDBDBD"
RULE_LW = 0.45            # pt
RULE_ABOVE = 2.0 * MM     # hairline sits ~2 mm above the title


def _props():
    reg = FontProperties(family="DejaVu Sans", size=LABEL_FS)
    bold = FontProperties(family="DejaVu Sans", size=LABEL_FS, weight="bold")
    return reg, bold


def layout_legend(title: str, paragraphs: list[tuple[str, str]], width_in: float):
    """weft-phase legend geometry (MANUSCRIPT_PROTOCOL §2.4.1).

    ``title`` = bold first line ("Fig. N | Headline."). Each (label, body) paragraph starts on a new line.
    A panel label (e.g. "a)") is bold, followed by exactly one space, and the body hangs at
    ``ind = width(label + "  ")`` so every continuation line aligns under the first character of the text.
    Returns (layout, height_in) where layout = [(label, lines, indent_pt), ...].
    """
    reg, bold = _props()
    usable = width_in * 72.0 * 0.985  # small guard for renderer hinting
    layout = [("title", _wrap(title, usable, bold), 0.0)]
    # one shared gutter for single-letter labels ("a)", "b)", ...); wider labels ("a, b)") get their own
    single = [lab for lab, _ in paragraphs if re.fullmatch(r"[a-z]\)", lab)]
    gutter = max((_text_width_pt(lab, bold) for lab in single), default=0.0) + _text_width_pt("  ", reg)
    for label, body in paragraphs:
        if not label:
            ind = 0.0
        elif label in single:
            ind = gutter
        else:
            ind = _text_width_pt(label, bold) + _text_width_pt("  ", reg)
        layout.append((label, _wrap(body, usable - ind, reg), ind))
    line_h = LABEL_FS * LINE_SPACING / 72.0
    n_lines = sum(len(ls) for _, ls, _ in layout)
    gaps = (TITLE_GAP + PARA_GAP * (len(paragraphs) - 1)) if paragraphs else 0.0
    height = n_lines * line_h + gaps * line_h + 0.06
    return layout, height


def draw_legend(fig, layout, top_in: float, left_in: float) -> None:
    """Draw the laid-out legend starting ``top_in`` inches from the figure top."""
    H = fig.get_figheight()
    W = fig.get_figwidth()
    line_h = LABEL_FS * LINE_SPACING / 72.0
    y = top_in
    for k, (label, lines, ind) in enumerate(layout):
        if k == 0:  # title
            for ln in lines:
                fig.text(left_in / W, 1 - y / H, ln, fontsize=LABEL_FS, fontweight="bold", va="top",
                         ha="left", color=INK)
                y += line_h
            continue
        y += (TITLE_GAP if k == 1 else PARA_GAP) * line_h
        if label:
            fig.text(left_in / W, 1 - y / H, label, fontsize=LABEL_FS, fontweight="bold", va="top",
                     ha="left", color=INK)
        for ln in lines:
            fig.text((left_in + ind / 72.0) / W, 1 - y / H, ln, fontsize=LABEL_FS, va="top", ha="left", color=INK)
            y += line_h


def make_figure(plot_h_in: float, paragraphs: list[tuple[str, str]], title: str, width_in: float = FULL_W):
    """Create a figure with a plot region of ``plot_h_in`` and a baked-in classic legend below.

    ``title`` is the bold legend headline ("Fig. N | ..."); ``paragraphs`` are (label, text) pairs, where
    label "" is a plain overview sentence and "a)", "b)", ... are run-in panel labels.
    Returns (fig, place) where ``place(l, b, w, h)`` adds an axes using inch
    coordinates measured inside the plot region (origin bottom-left).
    """
    layout, leg_h = layout_legend(title, paragraphs, width_in - 2 * LEGEND_MARGIN)
    sep = 0.10 + RULE_ABOVE  # plot region -> hairline -> title
    H = plot_h_in + sep + leg_h
    fig = plt.figure(figsize=(width_in, H))
    off = H - plot_h_in  # plot region sits above the legend

    def place(l, b, w, h, **kw):
        return fig.add_axes([l / width_in, (b + off) / H, w / width_in, h / H], **kw)

    # light-grey hairline ~2 mm above the legend title, 5 mm in from each edge
    y_line = (off - (sep - RULE_ABOVE)) / H
    x0, x1 = LEGEND_MARGIN / width_in, 1 - LEGEND_MARGIN / width_in
    fig.add_artist(mpl.lines.Line2D([x0, x1], [y_line, y_line], color=RULE_COLOR, lw=RULE_LW,
                                    transform=fig.transFigure))
    draw_legend(fig, layout, plot_h_in + sep, LEGEND_MARGIN)
    return fig, place


def save(fig, name: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    meta_pdf = {"CreationDate": None, "ModDate": None, "Producer": "RiboTriad M2 (matplotlib)"}
    fig.savefig(FIG_DIR / f"{name}.pdf", metadata=meta_pdf, pad_inches=0.05)
    fig.savefig(FIG_DIR / f"{name}.png", dpi=300, metadata={"Software": None}, pad_inches=0.05)
    plt.close(fig)
    print(f"saved figures/{name}.png + .pdf")
