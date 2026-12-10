#!/usr/bin/env python3
"""Extended Data Fig. 2 -- Inside the model: where the signal sits (tier partition), how the
additive ladder earns its likelihood step by step, why dense ridge beats sparse screening, and
how strongly each block is shrunk.

DEVELOPMENT-SET EXPLORATORY ONLY (T05-S35): 5-fold gene/paralog-family cross-validation inside
the development set. Not confirmatory metrics.

Sources (read-only):
  results/v05_ribo_yeast_pass2.json -- partE_heldout_tier_partition, partA2_sample_efficiency,
                                       partA_yeast_5fold_paralog_cv (100 % training reference)
  results/v02_ribo_yeast_dev.json   -- cv_5fold_v02_ablation (additive ladder, harmonic vs residual)
  results/v06_ribo_yeast_pass3.json -- partA_yeast_5fold_paralog_cv folds (rho-hat, columns, tuned ridge)
"""
from __future__ import annotations

import numpy as np

import ribotriad_figstyle as S

S.setup_rc()
v05 = S.load("v05_ribo_yeast_pass2.json")
v02 = S.load("v02_ribo_yeast_dev.json")
v06 = S.load("v06_ribo_yeast_pass3.json")

# ---------------------------------------------------------------- a: tier partition
E = v05["partE_heldout_tier_partition"]
es = E["summary"]
O1_KEYS = ["dLL_o1_g6", "dLL_o1_aa_given_g6", "dLL_o1_syn_given_aa"]
O2_KEYS = ["dLL_o2_g6_all21", "dLL_o2_aa_given_g6_all21", "dLL_o2_syn_adj_given_o2aa"]
o1_tot = sum(es["total_" + k] for k in O1_KEYS)
o2_tot = sum(es["total_" + k] for k in O2_KEYS)
SH = {k: es["total_" + k] / (o1_tot if k in O1_KEYS else o2_tot) * 100 for k in O1_KEYS + O2_KEYS}
assert round(o1_tot) == 69916 and round(o2_tot) == 18297
for k in O1_KEYS:
    assert round(es["total_" + k] / o1_tot, 4) == E["o1_shares"][k]
for k in O2_KEYS:
    assert abs(es["total_" + k] / o2_tot - E["o2_shares"][k]) < 1e-4
assert es["total_dLL_o2_syn_adj_given_o2aa"] == -19.43
assert sum(1 for f in E["folds"] if f["dLL_o2_syn_adj_given_o2aa"] < 0) == 3

# ---------------------------------------------------------------- b: additive ladder
A = v02["cv_5fold_v02_ablation"]
LADDER = [  # (key, label, colour)
    ("dLL_v2_adj_vs_o1", "adjacent\npairs", S.TEAL),
    ("dLL_v2_o2harm_vs_v2adj", "pair\nharmonics", S.TEAL),
    ("dLL_v2_o2bperp_vs_o2harm", "pair\nresiduals", S.TEAL),
    ("dLL_v2_o3harm_vs_o2full", "triplet\nharmonics", S.PURPLE),
    ("dLL_v2_o3bperp_vs_o3harm", "triplet\nresiduals", S.PURPLE),
]
lad_tot = [A["summary"]["total_" + k] for k, _, _ in LADDER]
assert abs(sum(lad_tot) - A["summary"]["total_dLL_v2_full_vs_o1"]) < 0.05
assert (A["summary"]["total_dLL_v2_o3harm_vs_o2full"], A["summary"]["total_dLL_v2_o3bperp_vs_o3harm"]) == (565.61, 986.4)
assert (A["summary"]["folds_o3harm_pos"], A["summary"]["folds_o3bperp_pos"]) == (5, 5)
for k, _, _ in LADDER:
    assert abs(sum(f[k] for f in A["folds"]) - A["summary"]["total_" + k]) < 0.05

# ---------------------------------------------------------------- c: sample efficiency
SE = v05["partA2_sample_efficiency"]
PA = v05["partA_yeast_5fold_paralog_cv"]["summary"]
FR = [25, 50, 100]
CURVES = {  # label: (keys per fraction, colour, style)
    "all-pairs, dense ridge (RiboTriad's pair block)": (["total_dLL_dense21"] * 2 + ["total_dLL_dense21_aa_vs_o1"], S.TEAL, "-"),
    "all-pairs + harmonics": (["total_dLL_hybrid"] * 2 + ["total_dLL_hybrid_harm_plus_dense21_vs_o1"], S.DARK_GREY, (0, (3, 1.5))),
    "sparse empirical-Bayes screening": (["total_dLL_v3_o2"] * 2 + ["total_dLL_v3_o2_vs_o1"], S.ORANGE, "-"),
    "adjacent pairs only": (["total_dLL_two_pair_adj"] * 2 + ["total_dLL_two_pair_adj_vs_o1"], S.GREY, ":"),
}
cur = {}
for lab, (keys, _, _) in CURVES.items():
    cur[lab] = [SE["25pct"][keys[0]], SE["50pct"][keys[1]], PA[keys[2]]]
gap = [SE["25pct"]["total_dLL_v3_o2_vs_dense21"], SE["50pct"]["total_dLL_v3_o2_vs_dense21"],
       PA["total_dLL_v3_o2_vs_dense21_aa"]]
assert gap == [-2301.94, -2477.51, -4531.4]
assert [SE[p]["pos_folds_dLL_v3_o2_vs_dense21"] for p in ("25pct", "50pct")] == [0, 0]
assert PA["pos_folds_dLL_v3_o2_vs_dense21_aa"] == 0
for i in range(2):
    s_ = ("25pct", "50pct")[i]
    assert abs(SE[s_]["total_dLL_v3_o2"] - SE[s_]["total_dLL_dense21"] - gap[i]) < 0.05

# ---------------------------------------------------------------- d: shrinkage per block
F6 = v06["partA_yeast_5fold_paralog_cv"]["folds"]
assert len(F6) == 5
rho6 = [f["rho_hat"] for f in F6]
BLOCKS = [  # label, columns key or fixed count, ridge getter, colour
    ("all-pairs (21 position pairs)", lambda f: f["dense21_cols"], lambda f: f["tuned_ridge_o2"], S.TEAL),
    ("single E–P–A triad", lambda f: f["dense_tri_epa15_cols"], lambda f: f["tuned_ridge_o3_epa15"], S.MID_PURPLE),
    ("double triad (RiboTriad)", lambda f: f["tri2_min1_cols"], lambda f: f["tuned_ridge_o3_tri2"], S.PURPLE),
    ("128 harmonics (secondary)", lambda f: 128, lambda f: f["tuned_harm128_tri2"]["ridge_h3"], S.GOLD),
]

paras = [
    ("What", "What happens inside the additive model, measured by 5-fold cross-validation within the development set "
             "(train on four-fifths of the genes, score held-out log-likelihood on the rest, never splitting a "
             "paralog family). DEVELOPMENT-SET EXPLORATORY: these numbers guided the design; they are not the "
             "confirmatory final-test results of Figs 2–4 and Extended Data Fig. 3. All gains are in nats summed over the 5 folds; small ticks, "
             "inset bars and dots show individual folds."),
    ("a", f"Where single-codon and pair signal lives. The single-codon gain (+{o1_tot:,.0f} nats) splits into "
          f"{SH['dLL_o1_g6']:.1f}% from six coarse chemistry groups, "
          f"{SH['dLL_o1_aa_given_g6']:.1f}% from the exact amino acid within its group and "
          f"{SH['dLL_o1_syn_given_aa']:.1f}% from which synonymous codon is used. For pairs "
          f"(+{o2_tot:,.0f} nats) the exact amino-acid identity dominates "
          f"({SH['dLL_o2_aa_given_g6_all21']:.1f}% vs "
          f"{SH['dLL_o2_g6_all21']:.1f}% for chemistry groups) and adjacent synonymous dicodons "
          f"add nothing ({S.fmt_signed(es['total_dLL_o2_syn_adj_given_o2aa'], 1)} nats, negative in 3 of 5 folds). This is why "
          "RiboTriad's higher-order blocks use amino acids, not codons."),
    ("b", "The additive ladder, one block at a time, each scored against the step before it. Each order is split "
          "into a smooth part (harmonics: low-dimensional physico-chemical trends) and the orthogonal residual "
          "left over (specific pair or triplet cells). At the triplet level the residual cells earn more than the "
          f"smooth trend (+{A['summary']['total_dLL_v2_o3bperp_vs_o3harm']:,.1f} vs "
          f"+{A['summary']['total_dLL_v2_o3harm_vs_o2full']:,.1f} nats; both positive in 5/5 folds): the Order-3 "
          "signal is carried by specific tripeptides, not a smooth chemical gradient. Inset: the two triplet steps "
          "fold by fold."),
    ("c", "Why the pair block is dense and ridge-shrunk rather than sparsely screened. Training genes were "
          "subsampled to 25% and 50% of each fold (100% = full fold). Dense all-pairs ridge beats sparse "
          f"empirical-Bayes screening at every size, in every fold (gap {S.fmt_signed(gap[0])}, "
          f"{S.fmt_signed(gap[1])}, {S.fmt_signed(gap[2])} nats; 0/5 folds favour screening), and the gap widens "
          "with more data. Harmonics on top of dense pairs add little."),
    ("d", "How hard each block is shrunk. Each dot is one fold's cross-validated ridge penalty λ against the "
          "block's number of parameters (log scales). The 128-harmonic block, with few smooth parameters, needed "
          "very heavy shrinkage (λ up to 128,000), consistent with its small secondary gain; the cell-level blocks "
          f"settle at λ = 25–200. Fitted overdispersion ρ in these folds: {min(rho6):.4f}–{max(rho6):.4f}."),
]

PLOT_H = 4.15
fig, place = S.make_figure(PLOT_H, paras)
fig.text(0.995, 1 - 0.02 / fig.get_figheight(), "development-set exploratory", ha="right", va="top",
         fontsize=S.SMALL_FS, color=S.ORANGE, fontstyle="italic")

# ================================================================= a
axa = place(1.05, 2.65, 2.25, 1.15)
S.panel_label(axa, "a", "Where the signal sits", x=-0.44, y=1.06)
rows = [
    (1.0, "single codons", o1_tot, O1_KEYS, ["chemistry group", "amino acid | group", "synonymous codon"],
     [S.SLATE, "#8ea5bc", S.LIGHT_GREY]),
    (0.0, "amino-acid pairs", o2_tot, O2_KEYS, ["chemistry groups", "amino acids | groups", "syn. dicodons"],
     [S.TEAL, "#7cc7ad", S.LIGHT_GREY]),
]
for y, lab, tot, keys, names, cols in rows:
    x = 0.0
    for k, nm, c in zip(keys, names, cols):
        sh = es["total_" + k] / tot * 100
        if sh > 0:
            axa.barh(y, sh, left=x, height=0.55, color=c, edgecolor="white", lw=0.6, zorder=2)
            axa.text(x + sh / 2, y, f"{sh:.1f}%", ha="center", va="center", fontsize=S.SMALL_FS - 0.3,
                     color="white" if c in (S.SLATE, S.TEAL) else S.INK, zorder=4)
            # per-fold shares
            fs = [f[k] / sum(f[kk] for kk in keys) * 100 for f in E["folds"]]
            axa.plot([x + v for v in fs], [y + 0.36] * 5, "|", ms=3.0, mew=0.7, color=S.DARK_GREY, zorder=3)
            x += sh
        else:
            axa.annotate(f"adjacent synonymous dicodons: {S.fmt_signed(es['total_' + k], 1)} nats ({S.fmt_signed(sh, 1)}%)",
                         xy=(99.6, y - 0.28), xytext=(97, y - 0.6), fontsize=S.SMALL_FS - 0.6, color=S.DARK_GREY,
                         ha="right", va="center", annotation_clip=False,
                         arrowprops=dict(arrowstyle="-", lw=0.5, color=S.DARK_GREY))
    axa.text(-3, y, f"{lab}\n+{tot:,.0f} nats", ha="right", va="center", fontsize=S.SMALL_FS, color=S.INK)
# segment names above the bars
axa.text(SH["dLL_o1_g6"] / 2, 1.42, "chemistry\ngroup", ha="center", va="bottom", fontsize=S.SMALL_FS - 0.6, color=S.SLATE)
axa.text(SH["dLL_o1_g6"] + SH["dLL_o1_aa_given_g6"] / 2, 1.42, "exact amino\nacid | group", ha="center", va="bottom", fontsize=S.SMALL_FS - 0.6,
         color=S.SLATE)
axa.text(100 - SH["dLL_o1_syn_given_aa"] / 2 + 1.5, 1.42, "syn.\ncodon", ha="center", va="bottom", fontsize=S.SMALL_FS - 0.6,
         color=S.DARK_GREY)
axa.set_xlim(0, 100)
axa.set_ylim(-0.75, 1.9)
axa.set_xticks([0, 25, 50, 75, 100])
axa.set_xlabel("share of held-out gain (%)  · ticks: folds", labelpad=1.5)
axa.set_yticks([])
axa.spines["left"].set_visible(False)

# ================================================================= b
axb = place(4.05, 2.50, 2.95, 1.35)
S.panel_label(axb, "b", "The additive ladder: what each block adds", x=-0.13, y=1.06)
x = np.arange(len(LADDER))
cum = 0.0
for i, ((k, lab, c), t) in enumerate(zip(LADDER, lad_tot)):
    axb.bar(i, t, bottom=cum, width=0.62, color=c, alpha=0.9 if i < 3 else 1.0, zorder=3, lw=0)
    axb.text(i, cum + t + 250, f"+{t:,.0f}", ha="center", va="bottom", fontsize=S.SMALL_FS - 0.3, color=c)
    if i < len(LADDER) - 1:
        axb.plot([i + 0.31, i + 1 - 0.31], [cum + t] * 2, color=S.GREY, lw=0.5, zorder=2)
    cum += t
axb.set_xticks(x)
axb.set_xticklabels([l for _, l, _ in LADDER], fontsize=S.TICK_FS - 0.5)
axb.set_ylabel("cumulative gain over\nsingle codons (nats)", labelpad=2)
axb.set_ylim(0, 18500)
axb.set_xlim(-0.55, 4.55)
S.clean(axb, "y")
axb.text(-0.4, 17600, f"total +{cum:,.0f} nats, 5/5 folds", ha="left", va="top", fontsize=S.SMALL_FS - 0.2,
         color=S.DARK_GREY)
# inset: the two triplet steps per fold
ins = axb.inset_axes([0.64, 0.12, 0.34, 0.42])
fx = np.arange(5)
h3 = [f["dLL_v2_o3harm_vs_o2full"] for f in A["folds"]]
b3 = [f["dLL_v2_o3bperp_vs_o3harm"] for f in A["folds"]]
ins.bar(fx - 0.19, h3, width=0.36, color=S.LIGHT_PURPLE, edgecolor=S.PURPLE, lw=0.5)
ins.bar(fx + 0.19, b3, width=0.36, color=S.PURPLE, lw=0)
ins.set_xticks(fx)
ins.set_xticklabels([f"{i + 1}" for i in fx], fontsize=S.TICK_FS - 1.2)
ins.tick_params(axis="y", labelsize=S.TICK_FS - 1.2, length=1.5, pad=1)
ins.tick_params(axis="x", length=0, pad=1)
ins.set_ylim(0, 260)
ins.set_yticks([0, 100, 200])
ins.set_xlabel("fold", fontsize=S.SMALL_FS - 0.8, labelpad=0.5)
ins.text(0.0, 1.03, "triplet steps by fold:\n□ harmonic  ■ residual", transform=ins.transAxes, ha="left", va="bottom",
         fontsize=S.SMALL_FS - 0.8, color=S.PURPLE)
S.clean(ins)

# ================================================================= c
axc = place(0.66, 0.30, 2.66, 1.55)
S.panel_label(axc, "c", "Dense ridge vs sparse screening as data grows", x=-0.12, y=1.05)
for lab, (_, c, ls) in CURVES.items():
    axc.plot(FR, cur[lab], color=c, ls=ls, lw=1.3, marker="o", ms=3.0, zorder=3, label=lab)
for fr, g, d_, s_ in zip(FR, gap, cur["all-pairs, dense ridge (RiboTriad's pair block)"],
                         cur["sparse empirical-Bayes screening"]):
    axc.annotate("", xy=(fr, s_), xytext=(fr, d_), arrowprops=dict(arrowstyle="<->", lw=0.6, color=S.ORANGE,
                                                                     shrinkA=2, shrinkB=2))
    axc.text(fr + (2 if fr > 25 else -2), (s_ + d_) / 2, S.fmt_signed(g, 0), ha="left" if fr > 25 else "right",
             va="center", fontsize=S.SMALL_FS - 0.4, color=S.ORANGE)
axc.set_xticks(FR)
axc.set_xticklabels(["25%", "50%", "100%"])
axc.set_xlim(8, 112)
axc.set_ylim(0, 21000)
axc.set_xlabel("training genes used (share of each fold)", labelpad=1.5)
axc.set_ylabel("held-out gain over\nsingle codons (nats)", labelpad=2)
axc.legend(loc="lower right", frameon=False, fontsize=S.SMALL_FS - 0.4, handlelength=2.0, borderaxespad=0.1)
S.clean(axc, "y")

# ================================================================= d
axd = place(4.05, 0.30, 2.95, 1.55)
S.panel_label(axd, "d", "Shrinkage chosen per block and fold", x=-0.13, y=1.05)
rng = np.random.default_rng(7)  # fixed jitter so overlapping folds stay visible
LPOS = {  # label anchor (x multiplier on median columns, y, ha, va)
    "128 harmonics (secondary)": (1.35, 1.3e5, "left", "center"),
    "all-pairs (21 position pairs)": (0.78, 380, "right", "bottom"),
    "single E–P–A triad": (0.78, 21, "right", "center"),
    "double triad (RiboTriad)": (1.0, 32, "center", "top"),
}
for lab, ncol, lam, c in BLOCKS:
    xs = np.array([ncol(f) for f in F6], float)
    ys = np.array([lam(f) for f in F6], float)
    jit = 1 + rng.uniform(-0.06, 0.06, size=5)
    axd.scatter(xs * jit, ys, s=11, color=c, edgecolor="white", lw=0.4, zorder=3)
    lams = ", ".join(f"{v:,.0f}" for v in sorted(set(ys)))
    mx, ly, ha, va = LPOS[lab]
    axd.text(np.median(xs) * mx, ly, f"{lab}\nλ = {lams}", ha=ha, va=va, fontsize=S.SMALL_FS - 0.6, color=c)
axd.set_xscale("log")
axd.set_yscale("log")
axd.set_xlim(60, 1.2e5)
axd.set_ylim(5, 4e5)
axd.set_xlabel("parameters in block (log)", labelpad=1.5)
axd.set_ylabel("ridge penalty λ (log)", labelpad=2)
S.clean(axd)

S.save(fig, "edfig2_mechanism")
