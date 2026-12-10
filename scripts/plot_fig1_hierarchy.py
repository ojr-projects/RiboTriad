"""Fig. 2 (file stem fig1_hierarchy_generalization) -- Hierarchical decomposition & Order-3 generalisation on VAULT_FINAL.

Source (read-only): results/v06_vault_final_confirmatory.json
  P1_pooled.subsets.{primary, aa7mer}, P2_cross_batch.{B1_to_B2,B2_to_B1}.subsets.{...},
  frozen_hyperparams, subset_counts, scorecard.primary_rows (gate bars).
"""
from __future__ import annotations

import matplotlib.patches as mpatches
import matplotlib as mpl
import numpy as np

import ribotriad_figstyle as S

S.setup_rc()
V = S.load("v06_vault_final_confirmatory.json")


def block(design: str, subset: str = S.PRIM) -> dict:
    if design == "pooled":
        return V["P1_pooled"]["subsets"][subset]
    return V["P2_cross_batch"][design]["subsets"][subset]


def gate_bar(design: str, metric: str) -> str:
    split = "pooled" if design == "pooled" else design
    for r in V["scorecard"]["primary_rows"]:
        if r["split"] == split and r["metric"] == metric:
            return r["bar"]
    return ""


HP = V["frozen_hyperparams"]
SC = V["subset_counts"]
n_fam = block("pooled")["v06_vs_O1"]["n_eval_families"]
n_gene = block("pooled")["v06_vs_O1"]["n_eval_genes"]

# ---------------------------------------------------------------------------
# Ladder (panel b): held-out gain over O1 for every model.
#   direct  -> contrast exists vs O1 with its own bootstrap CI
#   derived -> exact difference of two direct contrasts (no CI drawn)
# ---------------------------------------------------------------------------


def ladder(design):
    b = block(design)
    v06 = b["v06_vs_O1"]["dLL"]
    rows = [
        ("Single-codon (7 positions)", 0.0, None, "struct"),
        ("+ All-pairs (21 AA pairs)", b["Dense21_vs_O1"]["dLL"], b["Dense21_vs_O1"]["ci95"], "struct"),
        ("+ All-pairs + dicodons", v06 - b["v06_vs_Dense21_AdjSyn"]["dLL"], None, "struct"),
        ("Prior hybrid", v06 - b["v06_vs_v05_Full"]["dLL"], None, "struct"),
        ("+ Single triad (E–P–A)", b["Dense21_vs_O1"]["dLL"] + b["DenseTriEPA15_vs_Dense21"]["dLL"], None, "struct"),
        ("RiboTriad (+ double-triad)", v06, b["v06_vs_O1"]["ci95"], "primary"),
        ("RiboTriad + 128 harmonics", v06 + b["Harm128Tri2_vs_Tri2"]["dLL"], None, "struct2"),
        ("GBDT (19 rounds)", b["GBDT_vs_O1"]["dLL"], b["GBDT_vs_O1"]["ci95"], "gbdt"),
        ("MLP 1-seed", v06 - b["v06_vs_MLP_1seed"]["dLL"], None, "nonlin"),
        ("MLP 3-seed ensemble", b["MLP_3seed_vs_O1"]["dLL"], b["MLP_3seed_vs_O1"]["ci95"], "nonlin"),
    ]
    return rows


# ---------------------------------------------------------------------------
# Forest (panel c): RiboTriad head-to-head.
# ---------------------------------------------------------------------------
FOREST = [
    ("v06_vs_Dense21", "vs All-pairs", "gated"),
    ("v06_vs_Dense21_AdjSyn", "vs All-pairs + dicodons", "gated"),
    ("v06_vs_v05_Full", "vs Prior hybrid", "gated"),
    ("v06_vs_DenseTriEPA15", "vs Single triad (E–P–A)", "gated"),
    ("v06_vs_GBDT", "vs GBDT", "gated"),
    ("v06_vs_MLP_1seed", "vs MLP 1-seed", "ungated"),
    ("v06_vs_MLP_3seed", "vs MLP 3-seed", "ungated"),
    ("Harm128Tri2_vs_Tri2", "+128 harmonics added", "secondary"),
]

# ---------------------------------------------------------------------------
pf = block("pooled")
p12 = block("B1_to_B2")
p21 = block("B2_to_B1")
paf = block("pooled", S.AA7)
fmt = S.fmt_signed
paras = [
    ("", (
        f"Models were trained on {SC['n_train_orfs']:,} yeast ORFs and scored without refitting on unseen final-test genes "
        f"({SC['n_primary_multi_mapping_purged']:,} paralog-purged ORFs; {n_gene:,} genes in {n_fam:,} paralog families with "
        "≥ 20 reads); a larger held-out log-likelihood gain (ΔLL, nats) means better prediction of where ribosomes pile up in "
        "eIF5A-depleted versus wild-type cells. 'Pooled' uses all replicates, while 'B1→B2' and 'B2→B1' train on one "
        "biological batch and test on the other (a harder, cross-batch test)."
    )),
    ("a)", (
        "The additive model is built in layers, all on the same 7-codon window −6…0 (A site = 0, P = −1, E = −2, exit tunnel = −3…−6). "
        "The single-codon layer learns one weight per sense codon at each of the 7 positions (rare codons dropped). All-pairs adds a weight for every "
        "amino-acid pair among those 7 positions (7 choose 2 = 21 position pairs). The double-triad block (the new Order-3 layer) adds "
        "a weight for each amino-acid triplet at two overlapping windows: the E–P–A triad (−2,−1,0) and the exit-tunnel triad (−3,−2,−1). "
        "The single-triad comparator uses only the E–P–A triad with a stricter count threshold. Ridge penalties (λ) are frozen values."
    )),
    ("b)", (
        "How much each model beats the single-codon baseline (0 = single-codon); bar colour = evaluation design, label colour = model family (black = structured, "
        "purple = RiboTriad, grey = gated GBDT, orange band = ungated neural-network benchmarks). Every rung of the structured ladder adds held-out signal, and RiboTriad "
        f"tops every structured model and GBDT ({fmt(pf['v06_vs_O1']['dLL'])} nats pooled). Honest exception: the 3-seed neural-network "
        f"ensemble (orange) is higher still in the pooled design ({fmt(pf['MLP_3seed_vs_O1']['dLL'])}). Error bars = 95% paralog-family "
        "bootstrap CIs (2,000 resamples) and exist only for contrasts measured directly against the single-codon baseline; bars without error bars are exact "
        "differences of two measured contrasts."
    )),
    ("c)", (
        "The decisive head-to-head test: each dot is RiboTriad minus a competitor, so right of the zero line = RiboTriad wins. "
        f"Adding the Order-3 block beats all-pairs by {fmt(pf['v06_vs_Dense21']['dLL'])} {S.fmt_ci(pf['v06_vs_Dense21']['ci95'])} nats pooled, "
        f"and beats the single-triad (E–P–A) model by {fmt(pf['v06_vs_DenseTriEPA15']['dLL'])} {S.fmt_ci(pf['v06_vs_DenseTriEPA15']['ci95'])}, "
        "with all CIs above zero in all three designs. Orange band = ungated neural benchmarks, reported in full: RiboTriad trails the MLP 3-seed "
        f"ensemble pooled ({fmt(pf['v06_vs_MLP_3seed']['dLL'])} {S.fmt_ci(pf['v06_vs_MLP_3seed']['ci95'])}; 7-mer purged "
        f"{fmt(paf['v06_vs_MLP_3seed']['dLL'])}) but is statistically indistinguishable from it across batches "
        f"({fmt(p12['v06_vs_MLP_3seed']['dLL'])} {S.fmt_ci(p12['v06_vs_MLP_3seed']['ci95'])}; "
        f"{fmt(p21['v06_vs_MLP_3seed']['dLL'])} {S.fmt_ci(p21['v06_vs_MLP_3seed']['ci95'])}); the positive RiboTriad − MLP 1-seed margins are against one seed only and are not a claim that RiboTriad beats the neural model. "
        "Grey band = a small secondary ablation (+128 biophysical harmonics added on top of double-triads). Filled markers = paralog-purged "
        "test set with CI; black ticks = stricter amino-acid 7-mer homology-purged set (point estimate). † marks the one gate judged on the point "
        "estimate rather than the CI lower bound (its CI is nonetheless above zero)."
    )),
]

fig, place = S.make_figure(6.55, paras,
                          title="Fig. 2 | Double-triads add held-out likelihood beyond pairs and single triads on unseen gene families.")
W = S.FULL_W

# ============================ panel a: schematic =============================
axa = place(0.02, 3.58, 3.05, 2.62)
S.panel_label(axa, "a", "Additive model blocks", x=0.0, y=1.02)
axa.set_xlim(-9.3, 1.45)
axa.set_ylim(-0.3, 5.15)
axa.axis("off")
pos = list(range(-6, 1))
# position ruler
ry = 4.55
site = {-2: "E", -1: "P", 0: "A"}
for p in pos:
    col = S.PURPLE if p in site else S.GREY
    axa.add_patch(mpatches.FancyBboxPatch((p - 0.36, ry - 0.24), 0.72, 0.48,
                                          boxstyle="round,pad=0.02,rounding_size=0.12",
                                          fc=col if p in site else "white", ec=col, lw=0.8))
    axa.text(p, ry, site.get(p, str(p)).replace("-", "−"), ha="center", va="center", fontsize=S.SMALL_FS + 0.4,
             fontweight="bold", color="white" if p in site else S.DARK_GREY)
axa.text(-4.5, ry + 0.42, "exit tunnel  ←  nascent chain", ha="center", va="bottom", fontsize=S.SMALL_FS, color=S.DARK_GREY,
         fontstyle="italic")
axa.text(-1.0, ry + 0.42, "ribosome sites", ha="center", va="bottom", fontsize=S.SMALL_FS, color=S.PURPLE, fontstyle="italic")

rows_y = {"O1": 3.65, "Dense21": 2.55, "EPA": 1.35, "Tri2": 0.35}
lab_x = -9.2


def row_label(y, name, sub, col):
    axa.text(lab_x, y + 0.13, name, ha="left", va="center", fontsize=S.SMALL_FS + 0.5, fontweight="bold", color=col)
    axa.text(lab_x, y - 0.20, sub, ha="left", va="center", fontsize=S.SMALL_FS - 0.3, color=S.DARK_GREY)


def dots(y, ps, col, filled=True):
    for p in pos:
        on = p in ps and filled
        axa.plot(p, y, "o", ms=4.2 if on else 2.6, mfc=col if (on and filled) else "white",
                 mec=col if on else S.LIGHT_GREY, mew=0.8, zorder=3)


# Single-codon
y = rows_y["O1"]
dots(y, pos, S.SLATE)
row_label(y, "Single-codon", f"codon × position, λ={HP['o1_ridge']:g}", S.SLATE)
# All-pairs: all 21 pair arcs
y = rows_y["Dense21"]
dots(y - 0.25, pos, S.TEAL)
pairs = [(i, j) for i in pos for j in pos if i < j]
for i, j in pairs:
    t = np.linspace(0, np.pi, 40)
    xm, rx = (i + j) / 2, (j - i) / 2
    axa.plot(xm - rx * np.cos(t), y - 0.25 + 0.11 * (j - i) * np.sin(t), color=S.TEAL, lw=0.45, alpha=0.75, zorder=2)
row_label(y - 0.25, "All-pairs", f"{len(pairs)} AA pairs, λ={HP['dense21_ridge']:g}", S.TEAL)


def triad_bracket(y, a, b, col, lw=1.6, dy=0.0):
    axa.plot([a - 0.25, b + 0.25], [y + dy, y + dy], color=col, lw=lw, solid_capstyle="round", zorder=2)
    for p in range(a, b + 1):
        axa.plot(p, y + dy, "o", ms=4.0, mfc=col, mec="white", mew=0.5, zorder=3)


y = rows_y["EPA"]
dots(y, [-6, -5, -4, -3], S.GREY, filled=False)
triad_bracket(y, -2, 0, S.MID_PURPLE)
row_label(y, "Single triad", f"1 triad, λ={HP['epa15_ridge']:g}", S.MID_PURPLE)
y = rows_y["Tri2"]
for p_ in (-6, -5, -4):
    axa.plot(p_, y, "o", ms=2.6, mfc="white", mec=S.LIGHT_GREY, mew=0.8)
triad_bracket(y, -2, 0, S.PURPLE, dy=0.17)
triad_bracket(y, -3, -1, S.PURPLE, dy=-0.17)
row_label(y, "Double-triad", f"2 triads, λ={HP['tri2_min1_ridge']:g}", S.PURPLE)
axa.text(0.55, y, "Order-3\n(new)", ha="left", va="center", fontsize=S.SMALL_FS - 0.2, color=S.PURPLE, fontweight="bold")
axa.text(0.55, rows_y["Dense21"] - 0.1, "Order-2", ha="left", va="center", fontsize=S.SMALL_FS - 0.2, color=S.TEAL,
         fontweight="bold")
axa.text(0.55, rows_y["O1"], "Order-1", ha="left", va="center", fontsize=S.SMALL_FS - 0.2, color=S.SLATE, fontweight="bold")
# RiboTriad brace
axa.annotate("", xy=(0.75, -0.06), xytext=(-6.75, -0.06),
             arrowprops=dict(arrowstyle="-", color=S.PURPLE, lw=0.6))
axa.text(-3.0, -0.27, "RiboTriad = Single-codon + All-pairs + Double-triad", ha="center", va="top", fontsize=S.SMALL_FS,
         color=S.PURPLE, fontweight="bold")

# ============================ panel b: ladder ================================
axb = place(4.62, 3.62, 2.30, 2.58)
S.panel_label(axb, "b", "Held-out gain over single-codon (final test, paralog-purged)", x=-0.62, y=1.02)
S.clean(axb, "x")
L = {d: ladder(d) for d in S.DESIGNS}
names = [r[0] for r in L["pooled"]]
kinds = [r[3] for r in L["pooled"]]
n = len(names)
bh = 0.26
fam_col = {"struct": S.TEAL, "struct2": S.MID_PURPLE, "primary": S.PURPLE, "gbdt": S.DARK_GREY, "nonlin": S.ORANGE}
for k, d in enumerate(S.DESIGNS):
    for i, (nm, val, ci, kind) in enumerate(L[d]):
        yy = i + (k - 1) * bh
        axb.barh(yy, val, height=bh * 0.92, color=S.DESIGN_COLOR[d], alpha=0.95 if kind == "primary" else 0.55,
                 ec="none", zorder=2)
        if ci is not None:
            axb.errorbar(val, yy, xerr=[[val - ci[0]], [ci[1] - val]], fmt="none", ecolor=S.INK, elinewidth=0.6,
                         capsize=1.2, capthick=0.5, zorder=3)
# highlight v0.6 row & MLP row
i_v = kinds.index("primary")
axb.axhspan(i_v - 0.5, i_v + 0.5, color=S.LIGHT_PURPLE, alpha=0.55, zorder=0, lw=0)
for i, kind in enumerate(kinds):
    if kind == "nonlin":
        axb.axhspan(i - 0.5, i + 0.5, color=S.LIGHT_ORANGE, alpha=0.45, zorder=0, lw=0)
axb.set_yticks(range(n))
axb.set_yticklabels(names)
for t, kind in zip(axb.get_yticklabels(), kinds):
    t.set_color(fam_col[kind] if kind != "struct" else S.INK)
    if kind == "primary":
        t.set_fontweight("bold")
axb.invert_yaxis()
axb.set_xlabel("ΔLL over single-codon (nats, held-out)")
xmax = max(r[2][1] if r[2] else r[1] for d in S.DESIGNS for r in L[d])
axb.set_xlim(0, xmax * 1.20)
axb.tick_params(axis="y", length=0, pad=2)
axb.xaxis.set_major_locator(mpl.ticker.MultipleLocator(4000))
axb.xaxis.set_major_formatter(lambda x, _: f"{x:,.0f}")
# pooled value labels
for i, (nm, val, ci, kind) in enumerate(L["pooled"]):
    if i == 0:
        axb.text(120, i - bh, "reference = 0", va="center", ha="left", fontsize=S.SMALL_FS - 0.3, color=S.GREY)
        continue
    xe = ci[1] if ci else val
    axb.text(xe + 110, i - bh, f"{val:,.0f}", va="center", ha="left", fontsize=S.SMALL_FS - 0.3,
             color=S.PURPLE if kind == "primary" else S.DARK_GREY, fontweight="bold" if kind in ("primary", "gbdt", "nonlin") else None)
handles = [mpatches.Patch(color=S.DESIGN_COLOR[d], label=S.DESIGN_LABEL[d]) for d in S.DESIGNS]
axb.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 1.005), ncol=3, frameon=False,
           handlelength=0.9, handletextpad=0.3, columnspacing=0.8, borderpad=0.2, fontsize=S.SMALL_FS)

# ============================ panel c: forest ================================
axc = place(1.55, 0.40, 3.55, 2.55)
S.panel_label(axc, "c", "RiboTriad minus each competitor (> 0 = RiboTriad better)", x=-0.40, y=1.02)
S.clean(axc, "x")
nrow = len(FOREST)
off = {"pooled": -0.25, "B1_to_B2": 0.0, "B2_to_B1": 0.25}
for i, (key, lab, kind) in enumerate(FOREST):
    if kind == "ungated":
        axc.axhspan(i - 0.5, i + 0.5, color=S.LIGHT_ORANGE, alpha=0.55, lw=0, zorder=0)
    if kind == "secondary":
        axc.axhspan(i - 0.5, i + 0.5, color=S.BG, lw=0, zorder=0)
    for d in S.DESIGNS:
        r = block(d)[key]
        ra = block(d, S.AA7)[key]
        yy = i + off[d]
        axc.plot(r["ci95"], [yy, yy], color=S.DESIGN_COLOR[d], lw=1.1, zorder=2, solid_capstyle="butt")
        axc.plot(r["dLL"], yy, S.DESIGN_MARKER[d], ms=3.6, mfc=S.DESIGN_COLOR[d], mec="white", mew=0.4, zorder=4)
        axc.plot(ra["dLL"], yy, "|", ms=5.0, mec=S.INK, mew=0.7, alpha=0.9, zorder=5)
axc.axvline(0, color=S.INK, lw=0.7, zorder=1)
axc.set_yticks(range(nrow))
axc.set_yticklabels([f[1] for f in FOREST])
for t, f in zip(axc.get_yticklabels(), FOREST):
    t.set_color(S.ORANGE if f[2] == "ungated" else (S.DARK_GREY if f[2] == "secondary" else S.INK))
axc.tick_params(axis="y", length=0, pad=2)
axc.invert_yaxis()
lo = min(block(d)[k]["ci95"][0] for d in S.DESIGNS for k, _, _ in FOREST)
hi = max(block(d)[k]["ci95"][1] for d in S.DESIGNS for k, _, _ in FOREST)
axc.set_xlim(lo - 120, hi + 120)
axc.set_ylim(nrow - 0.5, -0.5)
axc.set_xlabel("ΔLL, RiboTriad − competitor (nats, 95% family-bootstrap CI)")
axc.xaxis.set_major_formatter(lambda x, _: f"{x:+,.0f}".replace("-", "−") if x else "0")
# value table at right
tx0 = 1.03
axc.text(tx0 + 0.00, -0.75, "Pooled", transform=axc.get_yaxis_transform(), ha="left", va="center",
         fontsize=S.SMALL_FS, fontweight="bold", color=S.DESIGN_COLOR["pooled"])
axc.text(tx0 + 0.20, -0.75, "B1→B2", transform=axc.get_yaxis_transform(), ha="left", va="center",
         fontsize=S.SMALL_FS, fontweight="bold", color=S.DESIGN_COLOR["B1_to_B2"])
axc.text(tx0 + 0.40, -0.75, "B2→B1", transform=axc.get_yaxis_transform(), ha="left", va="center",
         fontsize=S.SMALL_FS, fontweight="bold", color=S.DESIGN_COLOR["B2_to_B1"])
for i, (key, lab, kind) in enumerate(FOREST):
    for k, d in enumerate(S.DESIGNS):
        r = block(d)[key]
        sig = r["ci95"][0] > 0 or r["ci95"][1] < 0
        txt = f"{r['dLL']:+,.0f}".replace("-", "−")
        split = "pooled" if d == "pooled" else d
        if gate_bar(d, key) == "dLL > 0.0":
            txt += "†"
        axc.text(tx0 + 0.20 * k, i, txt, transform=axc.get_yaxis_transform(), ha="left", va="center",
                 fontsize=S.SMALL_FS, color=S.INK if sig else S.ORANGE, fontweight="bold" if sig else None,
                 fontstyle="normal" if sig else "italic")
axc.text(tx0, nrow - 0.5 + 0.05, "italic orange = CI spans 0", transform=axc.get_yaxis_transform(), ha="left",
         va="top", fontsize=S.SMALL_FS - 0.4, color=S.ORANGE, fontstyle="italic")
# band labels
i_mlp = [i for i, f in enumerate(FOREST) if f[2] == "ungated"]
axc.text(0.995, (i_mlp[0] - 0.5 + 0.08), "ungated neural benchmarks", transform=axc.get_yaxis_transform(),
         ha="right", va="top", fontsize=S.SMALL_FS - 0.4, color=S.ORANGE, fontstyle="italic")
axc.text(0.995, nrow - 1.5 + 0.08, "secondary ablation", transform=axc.get_yaxis_transform(), ha="right", va="top",
         fontsize=S.SMALL_FS - 0.4, color=S.DARK_GREY, fontstyle="italic")
# marker key
from matplotlib.lines import Line2D  # noqa: E402

hk = [Line2D([], [], marker=S.DESIGN_MARKER[d], ls="-", lw=1.0, color=S.DESIGN_COLOR[d], mfc=S.DESIGN_COLOR[d], ms=3.6,
             mec="white", mew=0.4, label=f"{S.DESIGN_LABEL[d]} (paralog-purged ± CI)") for d in S.DESIGNS]
hk.append(Line2D([], [], marker="|", ls="none", mec=S.INK, ms=5.0, mew=0.7, label="7-mer purged (point)"))
axc.legend(handles=hk, loc="upper left", ncol=1, frameon=True, framealpha=0.95, edgecolor=S.LIGHT_GREY,
           fontsize=S.SMALL_FS, handlelength=1.6, handletextpad=0.4, borderpad=0.4)

S.save(fig, "fig1_hierarchy_generalization")
