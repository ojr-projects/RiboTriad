"""Figure 3 -- Gene-disjoint cell-parameter concordance vs in-run empirical nulls.

Source (read-only): results/v06_vault_final_confirmatory.json
  S1_disjoint_gene_cell_concordance.primary_multi_mapping_purged.{pooled,B1_to_B2,B2_to_B1}
  S1_null_concordance_pooled_design.<null>.subsets.primary_multi_mapping_purged
  S1_real_vs_max_null_summary.primary_multi_mapping_purged
  S1_real_vs_max_null_summary.{sensitivity_aa7mer_homology_purged,sensitivity_full_unpurged} (consistency note)
"""
from __future__ import annotations

import matplotlib as mpl
import numpy as np
from matplotlib.lines import Line2D

import ribotriad_figstyle as S

S.setup_rc()
V = S.load("v06_vault_final_confirmatory.json")
REAL = V["S1_disjoint_gene_cell_concordance"][S.PRIM]
NUL = {n: V["S1_null_concordance_pooled_design"][n]["subsets"][S.PRIM] for n in S.NULLS}
SUMM = V["S1_real_vs_max_null_summary"][S.PRIM]
TIERS = ["order3_epa_only_post_uncapped_o2", "order3_tri2_post_uncapped_o2", "order2_all21_post_o1"]
TIER_LABEL = {
    "order3_epa_only_post_uncapped_o2": "Order-3 single triad (E–P–A)",
    "order3_tri2_post_uncapped_o2": "Order-3 double-triad",
    "order2_all21_post_o1": "Order-2 all-pairs",
}
TIER_SHORT = {"order3_epa_only_post_uncapped_o2": "Single triad", "order3_tri2_post_uncapped_o2": "Double-triad",
              "order2_all21_post_o1": "All-pairs"}
TIER_COLOR = {"order3_epa_only_post_uncapped_o2": S.PURPLE, "order3_tri2_post_uncapped_o2": S.MID_PURPLE,
              "order2_all21_post_o1": S.TEAL}
NULL_MARK = {"WT1_vs_WT2": "v", "d1_vs_d2": "^", "Swapped_d1WT2_vs_WT1d2": "X", "Batch_B1_vs_B2": "P"}
METRICS = [("pearson_r", "Pearson r (pre-registered gate)", "max_null_r", "exceeds_all_null_r"),
           ("spearman_rho", "Spearman ρ (reported alongside)", "max_null_spearman_rho", "exceeds_all_null_rho")]

# consistency of the Order-2 cross-batch Spearman miss across subsets
miss_consistent = all(
    not V["S1_real_vs_max_null_summary"][sub]["order2_all21_post_o1"]["splits"][d]["exceeds_all_null_rho"]
    for sub in (S.AA7, S.FULL) for d in ("B1_to_B2", "B2_to_B1"))
n_pass_r = sum(SUMM[t]["splits"][d]["exceeds_all_null_r"] for t in TIERS for d in S.DESIGNS)
n_pass_rho = sum(SUMM[t]["splits"][d]["exceeds_all_null_rho"] for t in TIERS for d in S.DESIGNS)

_k = lambda src, t: int(src[t]["top20_same_sign_and_abs_z_ge_2"].split("/")[0])  # noqa: E731
O3T = TIERS[:2]
top_real = [_k(REAL[d], t) for t in O3T for d in S.DESIGNS]
top_null = [_k(NUL[n], t) for t in O3T for n in S.NULLS]
o2 = SUMM["order2_all21_post_o1"]
all_swapped = all(SUMM[t]["max_null_contrast"] == SUMM[t]["max_null_spearman_contrast"] == "Swapped_d1WT2_vs_WT1d2"
                  for t in TIERS)
e3 = SUMM["order3_epa_only_post_uncapped_o2"]
t3 = SUMM["order3_tri2_post_uncapped_o2"]
f4 = lambda x: f"{x:.4f}"  # noqa: E731
paras = [
    ("Idea", (
        "Do the individual tripeptide weights replicate? We fit the model twice on completely different genes: once on the training genes "
        "(development + validation, 4,221 ORFs) and once, independently, on the unseen final test genes (1,264 paralog-purged ORFs). For each amino-acid "
        "cell (e.g. one specific triplet) seen in both fits we compare its standardised weight (Z); a correlation near 1 means the two gene "
        "sets learned the same motif effects. To know what 'chance' looks like here, the identical procedure was run on four in-run nulls "
        "with no treatment contrast (replicate-vs-replicate, batch-vs-batch and the swapped pairing); real concordance must beat the "
        "highest of them (the 'max null'" + (", always Swapped batch here)." if all_swapped else ").")
    )),
    ("a, b", (
        "Each row = one parameter tier × design; coloured shapes = real concordance; small black symbols = the four nulls; the dashed "
        "vertical line marks the max null for that tier and the shaded strip spans min–max null. Order-3 clears every null by a wide margin on "
        f"both metrics (Single triad r = {f4(e3['splits']['B2_to_B1']['real_r'])}–{f4(e3['splits']['pooled']['real_r'])} vs max null "
        f"{f4(e3['max_null_r'])}; Double-triad ρ = {f4(t3['splits']['B2_to_B1']['real_spearman_rho'])}–{f4(t3['splits']['pooled']['real_spearman_rho'])} "
        f"vs {f4(t3['max_null_spearman_rho'])}). Order-2 passes all Pearson gates and pooled Spearman, but its cross-batch Spearman ρ "
        f"(B1→B2 {f4(o2['splits']['B1_to_B2']['real_spearman_rho'])}, B2→B1 {f4(o2['splits']['B2_to_B1']['real_spearman_rho'])}) falls "
        f"slightly BELOW the Swapped batch null ({f4(o2['max_null_spearman_rho'])}) (orange rings)"
        + ("; the same miss appears on the 7-mer purged and unpurged subsets." if miss_consistent else ".")
        + " Shared-cell counts n are printed per row."
    )),
    ("c", (
        "The same comparison as one number per cell: real minus max-null correlation. Purple = real beats every null; orange = it does "
        f"not. Pearson r clears the bar in {n_pass_r}/9 cells (the pre-registered gate), Spearman ρ in {n_pass_rho}/9."
    )),
    ("d", (
        "A plain-language check: of the 20 cells with the largest weights in the training-gene fit, how many have the same sign AND |Z| ≥ 2 "
        f"in the unseen-gene fit? Real Order-3 tiers reproduce {min(top_real)}–{max(top_real)} of 20; the Order-3 nulls reproduce "
        f"{min(top_null)}–{max(top_null)}. (Order-2 cells are strong enough that even nulls score highly, echoing its qualification.) "
        "Together a–d say the tripeptide weights themselves, not just the overall likelihood, transfer to unseen gene families."
    )),
]

fig, place = S.make_figure(5.36, paras)


# ============================ panels a, b ===================================
def concord_panel(ax, metric, title, maxkey, passkey, show_y):
    S.clean(ax, "x")
    y = 0.0
    yt, yl = [], []
    for t in TIERS:
        nulls = [NUL[n][t][metric] for n in S.NULLS]
        mx = SUMM[t][maxkey]
        # tier header row
        ax.text(0.003, y, TIER_LABEL[t], ha="left", va="center", fontsize=S.SMALL_FS, color=TIER_COLOR[t],
                fontweight="bold", transform=ax.get_yaxis_transform())
        y += 0.85
        # null-marker row (top edge of the null strip)
        ynull = y
        for n in S.NULLS:
            ax.plot(NUL[n][t][metric], ynull, NULL_MARK[n], ms=3.6, color=S.INK, mew=0.3, mec="white", zorder=3)
        ax.text(mx + 0.012, ynull, f"max null {mx:.3f}", ha="left", va="center", fontsize=S.SMALL_FS - 0.6,
                color=S.DARK_GREY, fontstyle="italic")
        y += 0.9
        y0 = y
        for d in S.DESIGNS:
            v = REAL[d][t][metric]
            ok = SUMM[t]["splits"][d][passkey]
            ax.plot([mx, v], [y, y], color=TIER_COLOR[t], lw=0.9, alpha=0.6, zorder=2)
            ax.plot(v, y, S.DESIGN_MARKER[d], ms=5.2, mfc=S.DESIGN_COLOR[d], mec="white", mew=0.5, zorder=4)
            if not ok:
                ax.plot(v, y, "o", ms=10.5, mfc="none", mec=S.ORANGE, mew=1.3, zorder=5)
            ax.text(v + (0.018 if ok else -0.034), y, f"{v:.3f}", va="center", ha="left" if ok else "right",
                    fontsize=S.SMALL_FS - 0.3, color=S.ORANGE if not ok else S.DARK_GREY,
                    fontweight="bold" if not ok else None)
            yt.append(y)
            yl.append(f"{S.DESIGN_LABEL[d]}  n={REAL[d][t]['n_shared_cells']:,}")
            y += 1.0
        y1 = y - 1.0
        ax.fill_betweenx([ynull - 0.35, y1 + 0.45], min(nulls), max(nulls), color=S.LIGHT_GREY, alpha=0.55, lw=0,
                         zorder=1)
        ax.plot([mx, mx], [ynull - 0.35, y1 + 0.5], color=S.INK, lw=0.8, ls=(0, (3, 2)), zorder=2)
        y += 0.55
    ax.set_yticks(yt)
    ax.set_yticklabels(yl if show_y else [])
    ax.tick_params(axis="y", length=0, labelsize=S.SMALL_FS)
    ax.set_ylim(y - 0.4, -0.6)
    ax.set_xlim(0, 0.86)
    ax.set_xlabel(title)


axa = place(1.02, 2.38, 2.85, 2.78)
S.panel_label(axa, "a", "Pearson r: real vs 4 nulls", x=-0.34, y=1.015)
concord_panel(axa, *METRICS[0], show_y=True)
axb = place(4.12, 2.38, 2.85, 2.78)
S.panel_label(axb, "b", "Spearman ρ: real vs 4 nulls", x=-0.05, y=1.015)
concord_panel(axb, *METRICS[1], show_y=False)
hk = [Line2D([], [], marker=NULL_MARK[n], ls="none", color=S.INK, ms=3.6, label=S.NULL_LABEL[n]) for n in S.NULLS]
hk.append(Line2D([], [], marker="o", ls="none", mfc="none", mec=S.ORANGE, ms=8, mew=1.2, label="below max null"))
axb.legend(handles=hk, loc="center left", bbox_to_anchor=(0.655, 0.50), frameon=True, framealpha=0.95, edgecolor=S.LIGHT_GREY, fontsize=S.SMALL_FS - 0.2,
           title="in-run nulls", title_fontsize=S.SMALL_FS - 0.2, handlelength=1.0, borderpad=0.4, labelspacing=0.3)

# ============================ panel c: margin heatmap =======================
axc = place(0.95, 0.32, 2.55, 1.32)
S.panel_label(axc, "c", "Margin over max null (real − max null)", x=-0.36, y=1.10)
cols = [(m, d) for m in ("r", "rho") for d in S.DESIGNS]
M = np.array([[SUMM[t]["splits"][d]["real_r" if m == "r" else "real_spearman_rho"]
               - SUMM[t]["max_null_r" if m == "r" else "max_null_spearman_rho"] for (m, d) in cols] for t in TIERS])
vmax = np.abs(M).max()
cmap = mpl.colors.LinearSegmentedColormap.from_list("rt", [S.ORANGE, S.LIGHT_ORANGE, "#ffffff", S.LIGHT_PURPLE, S.PURPLE])
axc.imshow(M, cmap=cmap, vmin=-vmax, vmax=vmax, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        v = M[i, j]
        axc.text(j, i, f"{v:+.3f}".replace("-", "−"), ha="center", va="center", fontsize=S.SMALL_FS - 0.2,
                 color="white" if abs(v) > 0.6 * vmax else S.INK, fontweight="bold" if v < 0 else None)
        if v < 0:
            axc.add_patch(mpl.patches.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=S.ORANGE, lw=1.4))
axc.set_xticks(range(len(cols)))
axc.set_xticklabels([S.DESIGN_LABEL[d] for _, d in cols], fontsize=S.SMALL_FS)
for t, (_, d) in zip(axc.get_xticklabels(), cols):
    t.set_color(S.DESIGN_COLOR[d])
axc.set_yticks(range(len(TIERS)))
axc.set_yticklabels([TIER_SHORT[t] for t in TIERS], fontsize=S.SMALL_FS)
for t, tt in zip(axc.get_yticklabels(), TIERS):
    t.set_color(TIER_COLOR[tt])
axc.axvline(2.5, color="white", lw=2.5)
axc.tick_params(length=0)
for sp in axc.spines.values():
    sp.set_visible(False)
axc.text(1.0, -0.62, "Pearson r", ha="center", va="bottom", fontsize=S.SMALL_FS, fontweight="bold")
axc.text(4.0, -0.62, "Spearman ρ", ha="center", va="bottom", fontsize=S.SMALL_FS, fontweight="bold")

# ============================ panel d: top-20 ================================
axd = place(4.40, 0.32, 2.55, 1.32)
S.panel_label(axd, "d", "Top-20 cells: same sign & |Z| ≥ 2", x=-0.20, y=1.10)
S.clean(axd, "y")
key = "top20_same_sign_and_abs_z_ge_2"
groups = [(d, "real", REAL[d]) for d in S.DESIGNS] + [(n, "null", NUL[n]) for n in S.NULLS]
bw = 0.105
for ti, t in enumerate(TIERS):
    for gi, (name, kind, src) in enumerate(groups):
        k = int(src[t][key].split("/")[0])
        x = ti + (gi - 3) * bw
        if kind == "real":
            axd.bar(x, k, width=bw * 0.92, color=S.DESIGN_COLOR[name], ec="none", zorder=2)
        else:
            axd.bar(x, k, width=bw * 0.92, color=S.LIGHT_GREY, ec=S.GREY, lw=0.4, zorder=2)
            axd.plot(x, k + 0.9, NULL_MARK[name], ms=2.6, color=S.INK, mew=0.2, mec="white", zorder=3)
axd.set_xticks(range(len(TIERS)))
axd.set_xticklabels([TIER_SHORT[t] for t in TIERS], fontsize=S.SMALL_FS)
for t, tt in zip(axd.get_xticklabels(), TIERS):
    t.set_color(TIER_COLOR[tt])
axd.set_ylim(0, 27.5)
axd.set_yticks([0, 5, 10, 15, 20])
axd.set_ylabel("cells (of 20)")
axd.tick_params(axis="x", length=0)
hd = [mpl.patches.Patch(color=S.DESIGN_COLOR[d], label=S.DESIGN_LABEL[d]) for d in S.DESIGNS]
hd.append(mpl.patches.Patch(fc=S.LIGHT_GREY, ec=S.GREY, lw=0.4, label="nulls"))
axd.legend(handles=hd, loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=4, frameon=False, fontsize=S.SMALL_FS - 0.2,
           handlelength=0.9, columnspacing=0.9, handletextpad=0.35, borderaxespad=0.2)

S.save(fig, "fig3_cell_concordance")
