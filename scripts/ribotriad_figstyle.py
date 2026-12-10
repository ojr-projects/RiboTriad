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
_RENDERER = RendererAgg(100, 100, 72.0)  # 72 dpi -> pixel widths == points


def _text_width_pt(s: str, prop: FontProperties) -> float:
    w, _, _ = _RENDERER.get_text_width_height_descent(s, prop, ismath=False)
    return w


def _wrap(text: str, width_pt: float, prop: FontProperties, first_offset_pt: float = 0.0) -> list[str]:
    """Greedy word wrap; the first line is ``first_offset_pt`` narrower (room for a run-in label)."""
    lines, cur = [], ""
    for word in text.split():
        trial = word if not cur else cur + " " + word
        room = width_pt - (first_offset_pt if not lines else 0.0)
        if _text_width_pt(trial, prop) <= room:
            cur = trial
        else:
            if cur:
                lines.append(cur)
            cur = word
    if cur:
        lines.append(cur)
    return lines


LINE_SPACING = 1.32
PARA_GAP = 0.42  # extra space between legend paragraphs, in line heights


def _props():
    reg = FontProperties(family="DejaVu Sans", size=LABEL_FS)
    bold = FontProperties(family="DejaVu Sans", size=LABEL_FS, weight="bold")
    return reg, bold


def layout_legend(title: str, paragraphs: list[tuple[str, str]], width_in: float):
    """Classic legend layout (MANUSCRIPT_PROTOCOL §2.3.4).

    ``title`` = bold first line ("Fig. N | Headline."). Each (label, body) paragraph starts on a new
    line; a non-empty label (e.g. "a)") is set in bold, run in before the body. Returns (layout, height_in).
    """
    reg, bold = _props()
    usable = (width_in * 72.0 - 6.0) * 0.95
    space = _text_width_pt(" ", reg)
    layout = [("title", _wrap(title, usable, bold), 0.0)]
    n_lines = len(layout[0][1])
    for label, body in paragraphs:
        off = _text_width_pt(label, bold) + 1.6 * space if label else 0.0
        ls = _wrap(body, usable, reg, first_offset_pt=off)
        layout.append((label, ls, off))
        n_lines += len(ls)
    line_h = LABEL_FS * LINE_SPACING / 72.0
    height = n_lines * line_h + len(paragraphs) * PARA_GAP * line_h + 0.12
    return layout, height


def draw_legend(fig, layout, top_in: float, left_in: float) -> None:
    """Draw the laid-out legend starting ``top_in`` inches from the figure top."""
    H = fig.get_figheight()
    W = fig.get_figwidth()
    line_h = LABEL_FS * LINE_SPACING / 72.0
    y = top_in
    for k, (label, lines, off) in enumerate(layout):
        if k == 0:  # title
            for ln in lines:
                fig.text(left_in / W, 1 - y / H, ln, fontsize=LABEL_FS, fontweight="bold", va="top",
                         ha="left", color=INK)
                y += line_h
            continue
        y += PARA_GAP * line_h
        if label:
            fig.text(left_in / W, 1 - y / H, label, fontsize=LABEL_FS, fontweight="bold", va="top",
                     ha="left", color=INK)
        for n, ln in enumerate(lines):
            x = left_in + (off / 72.0 if n == 0 else 0.0)
            fig.text(x / W, 1 - y / H, ln, fontsize=LABEL_FS, va="top", ha="left", color=INK)
            y += line_h


def make_figure(plot_h_in: float, paragraphs: list[tuple[str, str]], title: str, width_in: float = FULL_W):
    """Create a figure with a plot region of ``plot_h_in`` and a baked-in classic legend below.

    ``title`` is the bold legend headline ("Fig. N | ..."); ``paragraphs`` are (label, text) pairs, where
    label "" is a plain overview sentence and "a)", "b)", ... are run-in panel labels.
    Returns (fig, place) where ``place(l, b, w, h)`` adds an axes using inch
    coordinates measured inside the plot region (origin bottom-left).
    """
    layout, leg_h = layout_legend(title, paragraphs, width_in - 0.10)
    sep = 0.16
    H = plot_h_in + sep + leg_h
    fig = plt.figure(figsize=(width_in, H))
    off = H - plot_h_in  # plot region sits above the legend

    def place(l, b, w, h, **kw):
        return fig.add_axes([l / width_in, (b + off) / H, w / width_in, h / H], **kw)

    # hairline separating figure from legend
    y_line = (off - sep * 0.45) / H
    fig.add_artist(mpl.lines.Line2D([0.01, 0.99], [y_line, y_line], color=LIGHT_GREY, lw=0.6,
                                    transform=fig.transFigure))
    draw_legend(fig, layout, plot_h_in + sep, 0.05)
    return fig, place


def save(fig, name: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    meta_pdf = {"CreationDate": None, "ModDate": None, "Producer": "RiboTriad M2 (matplotlib)"}
    fig.savefig(FIG_DIR / f"{name}.pdf", metadata=meta_pdf, pad_inches=0.05)
    fig.savefig(FIG_DIR / f"{name}.png", dpi=300, metadata={"Software": None}, pad_inches=0.05)
    plt.close(fig)
    print(f"saved figures/{name}.png + .pdf")
