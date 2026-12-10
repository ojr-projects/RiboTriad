"""Fig. 3 (file stem fig2_negative_controls) -- Negative controls: unqualified Order-3 specificity vs transferable Order-2 drift.

Source (read-only): results/v06_vault_final_confirmatory.json
  P1_pooled / P2_cross_batch .subsets.<subset>.{v06_vs_Dense21, Dense21_vs_O1, v06_vs_O1}
  S2_negative_controls.<contrast>.subsets.<subset>.{v06_vs_Dense21, Dense21_vs_O1, v06_vs_O1}
  scorecard.primary_rows (S2 gate wording)
"""
from __future__ import annotations

import matplotlib.patches as mpatches
from matplotlib.lines import Line2D

import ribotriad_figstyle as S

S.setup_rc()
V = S.load("v06_vault_final_confirmatory.json")
CONTROLS = ["WT1_vs_WT2", "d1_vs_d2", "Swapped_d1WT2_vs_WT1d2"]
CTRL_LABEL = {"WT1_vs_WT2": "WT1 vs\nWT2", "d1_vs_d2": "eIF5Ad1 vs\neIF5Ad2", "Swapped_d1WT2_vs_WT1d2": "Swapped\nbatch"}
CTRL_COLOR = {"WT1_vs_WT2": "#6b6b6b", "d1_vs_d2": "#6b6b6b", "Swapped_d1WT2_vs_WT1d2": "#6b6b6b"}


def real(design, subset=S.PRIM):
    if design == "pooled":
        return V["P1_pooled"]["subsets"][subset]
    return V["P2_cross_batch"][design]["subsets"][subset]


def ctrl(c, subset=S.PRIM):
    return V["S2_negative_controls"][c]["subsets"][subset]


def s2_pass(c):
    for r in V["scorecard"]["primary_rows"]:
        if r["family"] == "S2" and r["split"] == c:
            return "PASS" if r["joint_prim_aa7_pass"] else "FAIL"
    raise KeyError(c)


def met(c):
    return "met" if s2_pass(c) == "PASS" else "not met"


P1_O1 = real("pooled")["v06_vs_O1"]["dLL"]
P1_D21 = real("pooled")["Dense21_vs_O1"]["dLL"]
# columns: 3 real designs then 3 controls
COLS = [("real", d) for d in S.DESIGNS] + [("ctrl", c) for c in CONTROLS]
XLAB = [S.DESIGN_LABEL[d] for d in S.DESIGNS] + [CTRL_LABEL[c] for c in CONTROLS]


def get(kind, key, metric, subset=S.PRIM):
    return (real(key, subset) if kind == "real" else ctrl(key, subset))[metric]


def colr(kind, key):
    return S.DESIGN_COLOR[key] if kind == "real" else CTRL_COLOR[key]


fmt = S.fmt_signed
w = ctrl("WT1_vs_WT2")
d = ctrl("d1_vs_d2")
sw = ctrl("Swapped_d1WT2_vs_WT1d2")
pct = lambda x, ref, nd=1: f"{100 * x / ref:.{nd}f}%"  # noqa: E731
paras = [
    ("", (
        "A negative control asks a question with no eIF5A biology in it: replicate 1 vs replicate 2 of the same strain "
        "(WT1 vs WT2; eIF5Ad1 vs eIF5Ad2) or a scrambled pairing that mixes treatment with batch (Swapped batch = "
        "eIF5Ad1+WT2 vs WT1+eIF5Ad2). A block that learns real eIF5A-dependent signal should gain nothing (≤ 0) on them; "
        "one that learns sequencing quirks or batch drift will 'win' on them too."
    )),
    ("a)", (
        "Coloured points = real treatment designs; grey points = controls; error bars = 95% paralog-family bootstrap CIs; black ticks = 7-mer homology-purged set and open circles = unpurged set (point estimates, each on its own ORF set: 1,234 and 1,356 ORFs vs 1,264 paralog-purged). "
        f"Order-3 (double-triad) increment, RiboTriad − all-pairs. Real designs gain {fmt(get('real', 'pooled', 'v06_vs_Dense21')['dLL'])} "
        f"(pooled), {fmt(get('real', 'B1_to_B2', 'v06_vs_Dense21')['dLL'])} and {fmt(get('real', 'B2_to_B1', 'v06_vs_Dense21')['dLL'])} nats; "
        f"every control is strictly negative with its whole CI below zero (WT1 vs WT2 {fmt(w['v06_vs_Dense21']['dLL'])} "
        f"{S.fmt_ci(w['v06_vs_Dense21']['ci95'])}; eIF5Ad1 vs eIF5Ad2 {fmt(d['v06_vs_Dense21']['dLL'])} {S.fmt_ci(d['v06_vs_Dense21']['ci95'])}; "
        f"Swapped batch {fmt(sw['v06_vs_Dense21']['dLL'])} {S.fmt_ci(sw['v06_vs_Dense21']['ci95'])}). Order-3 adds no transferable artefact: "
        "it is treatment-specific, unqualified."
    )),
    ("b)", (
        f"Order-2 (all-pairs) increment, all-pairs − single-codon. The real pooled gain is large ({fmt(P1_D21)}), but unlike Order-3 it does not vanish on "
        f"controls: WT1 vs WT2 is null ({fmt(w['Dense21_vs_O1']['dLL'])} {S.fmt_ci(w['Dense21_vs_O1']['ci95'])}, {pct(w['Dense21_vs_O1']['dLL'], P1_D21)} of real "
        f"pooled), yet eIF5Ad1 vs eIF5Ad2 keeps {fmt(d['Dense21_vs_O1']['dLL'])} {S.fmt_ci(d['Dense21_vs_O1']['ci95'])} ({pct(d['Dense21_vs_O1']['dLL'], P1_D21)}) "
        f"and Swapped batch keeps {fmt(sw['Dense21_vs_O1']['dLL'])} {S.fmt_ci(sw['Dense21_vs_O1']['ci95'])} ({pct(sw['Dense21_vs_O1']['dLL'], P1_D21)}). "
        "Orange = control CI wholly above zero, i.e. some Order-2 structure transfers without the treatment, so Order-2 claims are qualified."
    )),
    ("c)", (
        "The control thresholds on the whole post-codon model (RiboTriad − single-codon), shown as % of the real pooled gain "
        f"({fmt(P1_O1)}). Grey zone = allowed. WT1 vs WT2 must not have a CI above zero ({fmt(w['v06_vs_O1']['dLL'])}: {met('WT1_vs_WT2')}); "
        f"eIF5Ad1 vs eIF5Ad2 must not have a positive CI or must stay < 10% ({fmt(d['v06_vs_O1']['dLL'])} {S.fmt_ci(d['v06_vs_O1']['ci95'])} "
        f"= {pct(d['v06_vs_O1']['dLL'], P1_O1, 2)}: {met('d1_vs_d2')}, via the < 10% clause); Swapped batch must stay < 25% ({fmt(sw['v06_vs_O1']['dLL'])} "
        f"{S.fmt_ci(sw['v06_vs_O1']['ci95'])} = {pct(sw['v06_vs_O1']['dLL'], P1_O1, 2)}: {met('Swapped_d1WT2_vs_WT1d2')}, but Swapped batch is a treatment-by-batch "
        "interaction that can also carry real biological variance). The positive totals here come from Order-2 drift (b), not Order-3 (a). "
        "Percent CIs divide the control CI by the fixed real pooled point estimate."
    )),
]

fig, place = S.make_figure(4.95, paras,
                          title="Fig. 3 | Order-3 gains vanish on negative controls, whereas Order-2 gains partly transfer without treatment.")

xs = list(range(len(COLS)))


def dot_panel(ax, metric, symlog=False):
    S.clean(ax, "y")
    ax.axvspan(2.5, 5.5, color=S.BG, lw=0, zorder=0)
    ax.axhline(0, color=S.INK, lw=0.7, zorder=1)
    for x, (kind, key) in zip(xs, COLS):
        r = get(kind, key, metric)
        c = colr(kind, key)
        drift = kind == "ctrl" and r["ci95"][0] > 0
        ec = S.ORANGE if drift else c
        ax.plot([x, x], r["ci95"], color=ec, lw=1.6, zorder=2, solid_capstyle="butt")
        mk = S.DESIGN_MARKER[key] if kind == "real" else "o"
        ax.plot(x, r["dLL"], mk, ms=5.2, mfc=S.ORANGE if drift else c, mec="white", mew=0.5, zorder=4)
        ra = get(kind, key, metric, S.AA7)["dLL"]
        rf = get(kind, key, metric, S.FULL)["dLL"]
        ax.plot(x + 0.22, ra, "_", ms=6, mew=1.0, color=S.INK, zorder=3)
        ax.plot(x + 0.22, rf, "o", ms=2.6, mfc="white", mec=S.INK, mew=0.6, zorder=3)
        # value label
        ytxt = r["ci95"][1] if r["dLL"] >= 0 else r["ci95"][0]
        va = "bottom" if r["dLL"] >= 0 else "top"
        ax.annotate(f"{r['dLL']:+,.0f}".replace("-", "−"), (x, ytxt), xytext=(0, 2.5 if va == "bottom" else -2.5),
                    textcoords="offset points", ha="center", va=va, fontsize=S.SMALL_FS,
                    fontweight="bold", color=S.ORANGE if drift else (S.INK if kind == "real" else S.DARK_GREY))
    ax.set_xticks(xs)
    ax.set_xticklabels(XLAB)
    for t, (kind, key) in zip(ax.get_xticklabels(), COLS):
        t.set_color(S.DESIGN_COLOR[key] if kind == "real" else S.DARK_GREY)
        t.set_fontsize(S.TICK_FS - 0.2)
    ax.set_xlim(-0.6, 5.6)
    ax.tick_params(axis="x", length=0, pad=3)
    ax.yaxis.set_major_formatter(lambda v, _: f"{v:+,.0f}".replace("-", "−") if v else "0")
    ax.text(1.0, 1.0, "real eIF5Ad vs WT", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
            fontsize=S.SMALL_FS, color=S.PURPLE, fontstyle="italic")
    ax.text(4.0, 1.0, "negative controls", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
            fontsize=S.SMALL_FS, color=S.DARK_GREY, fontstyle="italic")


# ---------------- panel a: Order-3 ----------------
axa = place(0.62, 1.95, 2.98, 2.65)
S.panel_label(axa, "a", "Order-3 increment (RiboTriad − all-pairs)", x=-0.17, y=1.07)
dot_panel(axa, "v06_vs_Dense21")
axa.set_ylabel("Held-out ΔLL (nats)")
lo = min(get(k, c, "v06_vs_Dense21")["ci95"][0] for k, c in COLS)
hi = max(get(k, c, "v06_vs_Dense21")["ci95"][1] for k, c in COLS)
axa.set_ylim(lo * 1.25, hi * 1.13)
axa.axhspan(lo * 1.25, 0, xmin=(2.5 + 0.6) / 6.2, color="#e8e2ee", lw=0, zorder=0.5)
axa.text(4.0, lo * 0.06, "all 3 controls < 0\n(CIs wholly negative)", ha="center", va="top", fontsize=S.SMALL_FS,
         color=S.PURPLE, fontweight="bold")

# ---------------- panel b: Order-2 ----------------
axb = place(4.12, 1.95, 2.90, 2.65)
S.panel_label(axb, "b", "Order-2 increment (all-pairs − single-codon)", x=-0.20, y=1.07)
dot_panel(axb, "Dense21_vs_O1")
hi = max(get(k, c, "Dense21_vs_O1")["ci95"][1] for k, c in COLS)
lo = min(get(k, c, "Dense21_vs_O1")["ci95"][0] for k, c in COLS)
axb.set_ylim(min(lo * 1.6, -400), hi * 1.10)
for c in CONTROLS:
    v = ctrl(c)["Dense21_vs_O1"]
    x = 3 + CONTROLS.index(c)
    axb.annotate(pct(v["dLL"], P1_D21) + "\nof real", (x, v["ci95"][1]), xytext=(0, 13), textcoords="offset points",
                 ha="center", va="bottom", fontsize=S.SMALL_FS - 0.4,
                 color=S.ORANGE if v["ci95"][0] > 0 else S.DARK_GREY)

# shared key for a/b
hk = [Line2D([], [], marker="_", ls="none", color=S.INK, ms=6, mew=1.0, label="7-mer purged"),
      Line2D([], [], marker="o", ls="none", mfc="white", mec=S.INK, ms=2.6, mew=0.6, label="unpurged"),
      Line2D([], [], marker="o", ls="-", color=S.ORANGE, mfc=S.ORANGE, mec="white", ms=5, label="control CI > 0 (drift)")]
axb.legend(handles=hk, loc="upper right", frameon=True, framealpha=0.95, edgecolor=S.LIGHT_GREY, fontsize=S.SMALL_FS,
           handlelength=1.4, borderpad=0.4)

# ---------------- panel c: gates as % of P1 ----------------
axc = place(1.05, 0.30, 4.05, 1.20)
S.panel_label(axc, "c", "Control thresholds on full model (RiboTriad − single-codon), % of pooled gain",
              x=-0.17, y=1.06)
S.clean(axc, "x")
limits = {"WT1_vs_WT2": None, "d1_vs_d2": 10.0, "Swapped_d1WT2_vs_WT1d2": 25.0}
rule = {"WT1_vs_WT2": "CI must not be > 0", "d1_vs_d2": "CI not > 0, OR < 10%", "Swapped_d1WT2_vs_WT1d2": "< 25%"}
for i, c in enumerate(CONTROLS):
    v = ctrl(c)["v06_vs_O1"]
    p = 100 * v["dLL"] / P1_O1
    plo, phi = (100 * v["ci95"][0] / P1_O1, 100 * v["ci95"][1] / P1_O1)
    lim = limits[c]
    if lim is not None:
        axc.barh(i, lim + 10, left=-10, height=0.62, color=S.BG, ec=S.LIGHT_GREY, lw=0.5, zorder=0)
        axc.plot([lim, lim], [i - 0.36, i + 0.36], color=S.RED, lw=1.3, zorder=3)
        axc.text(lim + 0.4, i - 0.36, f"threshold {lim:.0f}%", ha="left", va="bottom", fontsize=S.SMALL_FS - 0.4, color=S.RED)
    else:
        axc.barh(i, 10, left=-10, height=0.62, color=S.BG, ec=S.LIGHT_GREY, lw=0.5, zorder=0)
        axc.plot([0, 0], [i - 0.36, i + 0.36], color=S.RED, lw=1.3, zorder=3)
        axc.text(0.4, i - 0.36, "CI must reach ≤ 0", ha="left", va="bottom", fontsize=S.SMALL_FS - 0.4, color=S.RED)
    col = S.ORANGE if plo > 0 else S.DARK_GREY
    axc.plot([plo, phi], [i, i], color=col, lw=1.8, solid_capstyle="butt", zorder=4)
    axc.plot(p, i, "o", ms=5.2, mfc=col, mec="white", mew=0.5, zorder=5)
    axc.text(1.02, i, f"{fmt(p)}%  ({fmt(v['dLL'])} nats)", transform=axc.get_yaxis_transform(), ha="left",
             va="center", fontsize=S.SMALL_FS, color=S.INK, fontweight="bold")
    axc.text(1.305, i, f"criterion {met(c)}", transform=axc.get_yaxis_transform(), ha="left", va="center",
             fontsize=S.SMALL_FS, color=S.TEAL if s2_pass(c) == "PASS" else S.RED, fontweight="bold")
axc.set_yticks(range(3))
axc.set_yticklabels([CTRL_LABEL[c].replace("\n", " ") for c in CONTROLS])
axc.set_ylim(2.55, -0.55)
axc.tick_params(axis="y", length=0)
axc.set_xlim(-10, 30)
axc.set_xlabel("Control (RiboTriad − single-codon) as % of real pooled gain")
axc.xaxis.set_major_formatter(lambda v, _: f"{v:+.0f}%".replace("-", "−") if v else "0%")
axc.axvline(0, color=S.INK, lw=0.6, zorder=1)

S.save(fig, "fig2_negative_controls")
