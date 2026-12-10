#!/usr/bin/env python3
"""Fig. 7 -- Where and what: positional geometry of eIF5A-dependent interactions across the
7-codon window and the amino-acid pairs / tripeptides that carry them.

DEVELOPMENT-SET EXPLORATORY ONLY (T05-S35). Every number comes from development-set scans;
the confirmatory Order-3 evidence is the held-out likelihood and gene-disjoint concordance of
Figs 2-4, not these motifs.

Sources (read-only):
  results/v02_ribo_yeast_dev.json   -- batch_stratified_o2_scan (16-df harmonic / 1-df SKAT position-pair
                                       scan), batch_stratified_o3_epa / _eep (orthogonal residual tripeptides),
                                       b1_vs_b2_o3_concordance
  results/v05_ribo_yeast_pass2.json -- partD2_out_of_sample_concordance (batch B1 vs B2 discovery/validation)
"""
from __future__ import annotations

import re

import numpy as np
import matplotlib.patches as mpatches
from matplotlib.path import Path as MPath

import ribotriad_figstyle as S

S.setup_rc()
v02 = S.load("v02_ribo_yeast_dev.json")
v05 = S.load("v05_ribo_yeast_pass2.json")

# ---------------------------------------------------------------- data + asserts
o2 = v02["batch_stratified_o2_scan"]
assert (o2["n_sig_harm16"], o2["n_sig_skat1"]) == (17, 14)
pairs = []
for p in o2["top_pairs"]:
    a, b = map(int, re.fullmatch(r"\((-?\d),(-?\d)\)", p["pair"]).groups())
    assert p["p_fwer_harm"] <= 0.05
    pairs.append((a, b, p["t_harm_16df"], p["top_bperp_spikes"]))
assert len(pairs) == 8 and pairs[0][:3] == (-2, 0, 530.23) and pairs[1][:3] == (-1, 0, 448.12)
assert pairs[2][:3] == (-2, -1, 396.51) and pairs[3][:3] == (-3, -1, 283.28) and pairs[4][:3] == (-3, -2, 258.27)

D2 = v05["partD2_out_of_sample_concordance"]


def union_cells(level):
    L = D2[level]
    out = {}
    for dirn in ("discover_B1_validate_B2", "discover_B2_validate_B1"):
        t = L[dirn]["top10"]
        assert t["same_sign"] == "10/10" and t["same_sign_and_abs_z_ge_2"] == "10/10"
        for m in t["motifs"]:
            z = (m["z_B1"], m["z_B2"])
            assert out.setdefault(m["cell"], z) == z
            out[m["cell"] + "|" + dirn[9:11]] = z
    return L, {k: v for k, v in out.items() if "|" not in k}, {k for k in out if "|" in k}


L2, cells2, tags2 = union_cells("order2_all21_post_o1")
L3, cells3, tags3 = union_cells("order3_epa_post_uncapped_o2")
assert (L2["n_active_cells_both_batches"], L2["all_cells_pearson_r"], L2["null_wt1vsWT2_vs_d1vsd2_r"]) == (8342, 0.7619, 0.1239)
assert (L3["n_active_cells_both_batches"], L3["all_cells_pearson_r"], L3["null_wt1vsWT2_vs_d1vsd2_r"]) == (3179, 0.6778, 0.1155)
assert cells3["(-2,-1,0):P-P-P"] == (-5.17, -4.55) and cells3["(-2,-1,0):K-K-K"] == (-5.83, -6.63)
assert cells2["(-2,0):D-P"] == (15.25, 14.48)

epa = v02["batch_stratified_o3_epa"]
eep = v02["batch_stratified_o3_eep"]
assert epa["triad"] == [-2, -1, 0] and eep["triad"] == [-3, -2, -1]
conc = {c["motif"]: c for c in v02["b1_vs_b2_o3_concordance"]}
assert all(c["concordant_sign"] for c in conc.values()) and len(conc) == 8
assert set(conc) == {m["motif"] for m in epa["top_bperp_tripeptides"]}

PROL = S.ORANGE
POS = S.PURPLE
O2C = S.TEAL

# ---------------------------------------------------------------- legend
paras = [
    ("What", "Which positions and which amino acids carry the eIF5A-dependent signal. DEVELOPMENT-SET EXPLORATORY: "
             "every value here comes from scans of the development set only, run while the model was being built. "
             "They show where to look and what the model is made of; the confirmatory evidence that tripeptide "
             "effects are real is the held-out likelihood and unseen-gene concordance of Figs 2–4, not these motifs. "
             "Positions: 0 = A-site, −1 = P-site, −2 = E-site, −3 … −6 = exit tunnel."),
    ("a", f"Every pair of positions in the 7-codon window was tested for an amino-acid-pair effect after single "
          f"codons are accounted for; {o2['n_sig_harm16']}/21 pairs pass family-wise error < 0.05 "
          f"({o2['n_sig_skat1']}/21 with the 1-df test). Arcs show the 8 strongest (the only ones stored "
          "individually); width and number = test statistic. The strongest pair is not two neighbours but the "
          f"E-site with the A-site (−2, 0; {pairs[0][2]:.0f}), ahead of the neighbouring (−1, 0) and (−2, −1), with "
          "exit-tunnel pairs (−3, −1) and (−3, −2) next. That geometry is why RiboTriad uses two overlapping "
          "triads, (−2, −1, 0) and (−3, −2, −1), rather than the E–P–A triad alone."),
    ("b", "Individual amino-acid pair cells, fitted separately in biological batch 1 (x) and batch 2 (y). Shown: the "
          "10 strongest cells found in either batch (z-scores; 10/10 keep their sign and |z| ≥ 2 in the other "
          f"batch, both ways). Across all {L2['n_active_cells_both_batches']:,} pair cells the two batches agree at "
          f"r = {L2['all_cells_pearson_r']:.2f}, against r = {L2['null_wt1vsWT2_vs_d1vsd2_r']:.2f} for the "
          "no-treatment replicate comparison. Label = positions: residues."),
    ("c", "E–P–A tripeptides after all pair effects are removed, so what is left is cooperativity: each row is "
          "one tripeptide scored in batch 1 (○) and batch 2 (●); shown = the 10 strongest found in either batch "
          f"({len(cells3)} motifs, all keeping their sign and |z| ≥ 2 in the other batch). Purple, positive = the three "
          "residues together stall more than their pairs predict (super-additive: G-D-L, K-D-K, N-D-P, G-G-S, and "
          "several proline-containing motifs such as P-P-A and S-P-S); orange, negative = less than predicted "
          "(sub-additive: the classic eIF5A motifs P-P-P and K-K-K, whose stall the pair terms already over-count). "
          f"All {L3['n_active_cells_both_batches']:,} tripeptide cells: r = {L3['all_cells_pearson_r']:.2f} between "
          f"batches (replicate null r = {L3['null_wt1vsWT2_vs_d1vsd2_r']:.2f})."),
    ("d", "The strongest tripeptides in each RiboTriad window once smooth physico-chemical trends (harmonics) are "
          "also removed (orthogonal residual, gene-clustered z). Left, E–P–A: non-proline motifs stall more "
          "(G-G-S, G-D-L, …), two proline-centred motifs less; small dots = the same motif scored separately in "
          "batch 1 (○) and batch 2 (●), all 8 agreeing in sign. Right, exit tunnel (−3, −2, −1): a separate set "
          "of motifs, several with proline (D-P-D, D-P-G, K-P-G) on the negative side."),
]

PLOT_H = 5.52
fig, place = S.make_figure(PLOT_H, paras)
W = S.FULL_W
fig.text(0.995, 1 - 0.02 / fig.get_figheight(), "development-set exploratory", ha="right", va="top",
         fontsize=S.SMALL_FS, color=S.ORANGE, fontstyle="italic")

# ================================================================= a: positional geometry
axa = place(0.12, 2.95, 3.75, 2.25)
S.panel_label(axa, "a", "Which positions interact (amino-acid pairs)", x=0.0, y=1.0)
POSN = list(range(-6, 1))
X = {p: (p + 6) * 1.0 for p in POSN}
BOX_Y = 0.0
for p in POSN:
    site = {0: "A", -1: "P", -2: "E"}.get(p)
    fc = S.PURPLE if site else "white"
    axa.add_patch(mpatches.FancyBboxPatch((X[p] - 0.32, BOX_Y - 0.32), 0.64, 0.64,
                                          boxstyle="round,pad=0.02,rounding_size=0.1", fc=fc,
                                          ec=S.PURPLE if site else S.DARK_GREY, lw=0.8, zorder=4))
    axa.text(X[p], BOX_Y, site or f"{p}", ha="center", va="center", fontsize=S.SMALL_FS + 0.3,
             color="white" if site else S.INK, fontweight="bold", zorder=5)
axa.text((X[-6] + X[-3]) / 2, -2.05, "−6 … −3: exit tunnel (← nascent chain)", ha="center", va="center",
         fontsize=S.SMALL_FS - 0.4, color=S.DARK_GREY)
axa.text(X[-1], -2.05, "E −2 · P −1 · A 0", ha="center", va="center", fontsize=S.SMALL_FS - 0.4, color=S.PURPLE)
tmax = pairs[0][2]
for rank, (a, b, t, spikes) in enumerate(pairs):
    span = b - a
    up = span >= 2
    h = (0.55 + 0.62 * span) * (1 if up else -1) * (1.0 if up else 1.25)
    y0 = 0.34 if up else -0.34
    if not up:
        y0 = -0.34
    xa, xb = X[a], X[b]
    verts = [(xa, y0), (xa, y0 + h), (xb, y0 + h), (xb, y0)]
    pth = MPath(verts, [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4])
    hot = rank == 0
    colr = S.TEAL if not hot else "#0f6e52"
    axa.add_patch(mpatches.PathPatch(pth, fc="none", ec=colr, lw=0.6 + 3.6 * t / tmax, alpha=0.9,
                                     capstyle="round", zorder=3 - rank * 0.01))
    ym = y0 + 0.75 * h
    axa.text((xa + xb) / 2, ym + (0.08 if up else -0.08), f"{t:.0f}", ha="center", va="bottom" if up else "top",
             fontsize=S.SMALL_FS - 0.2, color=colr, fontweight="bold" if hot else None,
             bbox=dict(fc="white", ec="none", pad=0.25, alpha=0.9), zorder=6)
axa.text(X[0] + 0.45, 3.15, f"#1  (−2, 0): E-site × A-site,\nnot neighbours", ha="left", va="center",
         fontsize=S.SMALL_FS - 0.3, color="#0f6e52")
axa.text(X[0] + 0.45, -1.55, "neighbouring\npairs below", ha="left", va="center", fontsize=S.SMALL_FS - 0.3,
         color=S.DARK_GREY)
axa.text(X[0] + 0.45, 1.65, "non-neighbouring\npairs above", ha="left", va="center", fontsize=S.SMALL_FS - 0.3,
         color=S.DARK_GREY)
# the two RiboTriad windows
for (lo, hi), yb, lab in (((-2, 0), -2.65, "E–P–A triad (−2, −1, 0)"), ((-3, -1), -3.1, "exit-tunnel triad (−3, −2, −1)")):
    axa.plot([X[lo] - 0.3, X[hi] + 0.3], [yb, yb], color=S.PURPLE, lw=2.2, solid_capstyle="butt")
    axa.text(X[lo] - 0.45, yb, lab, ha="right", va="center", fontsize=S.SMALL_FS - 0.3, color=S.PURPLE)
axa.text(X[-6] - 0.4, 3.6, f"{o2['n_sig_harm16']}/21 pairs significant · strongest 8 shown\n"
                           "number = test statistic (16-df harmonic)", ha="left", va="top",
         fontsize=S.SMALL_FS - 0.3, color=S.DARK_GREY)
axa.set_xlim(-0.7, 8.6)
axa.set_ylim(-3.4, 3.75)
axa.set_aspect("auto")
axa.axis("off")


# ================================================================= b: pair cells; c: tripeptides
axb = place(4.62, 3.15, 1.95, 1.95)
S.panel_label(axb, "b", "Amino-acid pairs, batch 1 vs batch 2", x=-0.36, y=1.04)
n2 = {  # labelled cells: (dx, dy, ha)
    "(-2,0):D-P": (-0.6, 0.0, "right"), "(-3,-1):L-D": (-0.4, -1.8, "center"), "(-1,0):V-G": (-7.4, 1.4, "right"),
    "(-2,-1):P-G": (0.6, -0.5, "left"), "(-2,0):K-G": (0.0, 1.4, "center"), "(-2,0):R-R": (0.6, -0.4, "left"),
    "(-1,0):K-G": (0.8, -0.2, "left"), "(-1,0):P-P": (-6.7, -1.9, "right"),
}
assert set(n2) <= set(cells2)


def lab2(cell):
    pos, res = cell.split(":")
    return f"{res} {pos.replace('-', '−').replace(',', ', ')}"


axb.axhline(0, color=S.LIGHT_GREY, lw=0.6, zorder=1)
axb.axvline(0, color=S.LIGHT_GREY, lw=0.6, zorder=1)
axb.plot([-17, 17], [-17, 17], color=S.GREY, lw=0.6, ls=(0, (3, 2)), zorder=1)
axb.add_patch(mpatches.Rectangle((-2, -2), 4, 4, fc=S.BG, ec="none", zorder=0))
for cell, (z1, z2) in sorted(cells2.items()):
    axb.plot(z1, z2, "o", ms=3.6, color=O2C, mec="white", mew=0.4, zorder=4)
    if cell in n2:
        dx, dy, ha = n2[cell]
        lead = abs(dx) > 3  # far-placed labels in the crowded cluster get a leader line
        axb.annotate(lab2(cell), (z1, z2), xytext=(z1 + dx, z2 + dy), ha=ha, va="center",
                     fontsize=S.SMALL_FS - 0.6, color="#0f6e52", zorder=5,
                     bbox=dict(fc="white", ec="none", pad=0.3, alpha=0.85),
                     arrowprops=dict(arrowstyle="-", color="#0f6e52", lw=0.4, shrinkA=1, shrinkB=2.5)
                     if lead else None)
axb.set_xlim(-17, 17)
axb.set_ylim(-17, 17)
axb.set_aspect("equal")
axb.set_xlabel("z in batch 1", labelpad=1.5)
axb.set_ylabel("z in batch 2", labelpad=1)
S.clean(axb)
axb.text(16.5, -5.6, f"{len(cells2)} cells: top 10 from each batch\n"
                  f"all {L2['n_active_cells_both_batches']:,} cells: r = {L2['all_cells_pearson_r']:.2f}\n"
                  f"replicate null: r = {L2['null_wt1vsWT2_vs_d1vsd2_r']:.2f}", ha="right", va="top",
         fontsize=S.SMALL_FS - 0.4, color=S.DARK_GREY)
axb.text(15.5, -16, "dashed: same z\nin both batches", ha="right", va="bottom", fontsize=S.SMALL_FS - 0.6,
         color=S.GREY)

# ---- c: tripeptide cooperativity, ranked dumbbell (batch 1 open, batch 2 filled)
axc = place(0.72, 0.30, 1.55, 2.05)
S.panel_label(axc, "c", "E–P–A tripeptides beyond pairs", x=-0.42, y=1.06)
mot3 = sorted(cells3.items(), key=lambda kv: (kv[1][0] + kv[1][1]))
ys = np.arange(len(mot3))
for y, (cell, (z1, z2)) in zip(ys, mot3):
    c = POS if z1 > 0 else PROL
    axc.plot([z1, z2], [y, y], color=c, lw=1.0, alpha=0.6, zorder=2)
    axc.plot(z1, y, "o", ms=3.0, mfc="white", mec=c, mew=0.8, zorder=4)
    axc.plot(z2, y, "o", ms=3.0, color=c, zorder=4)
axc.set_yticks(ys)
axc.set_yticklabels([c.split(":")[1] for c, _ in mot3])
for t, (c, (z1, _)) in zip(axc.get_yticklabels(), mot3):
    t.set_color(POS if z1 > 0 else PROL)
    t.set_fontweight("bold" if "P" in c.split(":")[1] else None)
axc.axvline(0, color=S.INK, lw=0.5)
axc.set_xlim(-7.5, 7.5)
axc.set_ylim(-0.8, len(mot3) + 0.45)
axc.set_xlabel("z (○ batch 1, ● batch 2)", labelpad=1.5)
axc.tick_params(axis="y", length=0, pad=2, labelsize=S.TICK_FS - 0.3)
axc.spines["left"].set_visible(False)
S.clean(axc, "x")
axc.text(7.3, 1.0, f"all {L3['n_active_cells_both_batches']:,} cells:\nr = {L3['all_cells_pearson_r']:.2f}\n"
                   f"(null {L3['null_wt1vsWT2_vs_d1vsd2_r']:.2f})", ha="right", va="center",
         fontsize=S.SMALL_FS - 0.6, color=S.DARK_GREY)
axc.text(0.4, len(mot3) - 0.05, "super-additive →", ha="left", va="center", fontsize=S.SMALL_FS - 0.6, color=POS)
axc.text(-0.5, 4.0, "← sub-additive", ha="right", va="center", fontsize=S.SMALL_FS - 0.6, color=PROL)

# ================================================================= d: orthogonal residual catalogue
axd1 = place(3.15, 0.30, 1.55, 2.05)
axd2 = place(5.35, 0.30, 1.55, 2.05, sharex=axd1)
S.panel_label(axd1, "d", "Strongest tripeptides per window (orthogonal residual)", x=-0.50, y=1.12)
for ax, src, title in ((axd1, epa, "E–P–A (−2, −1, 0)"), (axd2, eep, "exit tunnel (−3, −2, −1)")):
    mot = sorted(src["top_bperp_tripeptides"], key=lambda m: m["z_gene"])
    ys = np.arange(len(mot))
    for y, m in zip(ys, mot):
        z = m["z_gene"]
        c = POS if z > 0 else PROL
        ax.plot([0, z], [y, y], color=c, lw=1.4, solid_capstyle="butt", zorder=3)
        ax.plot(z, y, "o", ms=3.4, color=c, zorder=4)
        if ax is axd1:
            cc = conc[m["motif"]]
            ax.plot(cc["z_B1"], y, "o", ms=2.6, mfc="white", mec=S.DARK_GREY, mew=0.6, zorder=5)
            ax.plot(cc["z_B2"], y, "o", ms=2.4, color=S.DARK_GREY, zorder=5)
    ax.set_yticks(ys)
    ax.set_yticklabels([m["motif"] for m in mot])
    for t, m in zip(ax.get_yticklabels(), mot):
        t.set_color(POS if m["z_gene"] > 0 else PROL)
        t.set_fontweight("bold" if "P" in m["motif"] else None)
    ax.axvline(0, color=S.INK, lw=0.5)
    ax.set_title(title, fontsize=S.SMALL_FS + 0.2, color=S.PURPLE, pad=3, y=1.0)
    ax.set_ylim(-0.6, len(mot) - 0.4)
    ax.set_xlim(-9, 9)
    ax.set_xlabel("gene-clustered z", labelpad=1.5)
    ax.tick_params(axis="y", length=0, pad=2)
    S.clean(ax, "x")
    ax.spines["left"].set_visible(False)
axd1.text(-8.8, 6.6, "small dots:\n○ batch 1\n● batch 2", ha="left", va="center", fontsize=S.SMALL_FS - 0.6,
          color=S.DARK_GREY)
axd2.text(-8.8, 6.6, "bold label =\ncontains\nproline", ha="left", va="center", fontsize=S.SMALL_FS - 0.6,
          color=S.DARK_GREY)
assert [m["motif"] for m in epa["top_bperp_tripeptides"]][:2] == ["G-G-S", "G-D-L"]
assert [m["motif"] for m in eep["top_bperp_tripeptides"]][:3] == ["T-H-P", "K-D-G", "L-L-E"]

S.save(fig, "fig7_motif_biology")
