"""Extended Data Fig. 3 (file stem fig4_replication_purge_stability) -- Cross-vault replication (VAL_DEV -> VAULT_FINAL) and homology-purge invariance.

Sources (read-only):
  results/v06_val_dev_confirmatory.json    P1_pooled / P2_cross_batch .subsets.<subset>.<contrast>, subset_counts
  results/v06_vault_final_confirmatory.json  same keys, subset_counts
"""
from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import ribotriad_figstyle as S

S.setup_rc()
VD = S.load("v06_val_dev_confirmatory.json")
VF = S.load("v06_vault_final_confirmatory.json")
TIER = {"VAL_DEV": VD, "VAULT_FINAL": VF}
TIER_COLOR = {"VAL_DEV": S.GREY, "VAULT_FINAL": S.PURPLE}


def blk(J, design, subset=S.PRIM):
    if design == "pooled":
        return J["P1_pooled"]["subsets"][subset]
    return J["P2_cross_batch"][design]["subsets"][subset]


CONTRASTS = [
    ("v06_vs_Dense21", "vs All-pairs", S.PURPLE),
    ("v06_vs_Dense21_AdjSyn", "vs All-pairs + dicodons", S.MID_PURPLE),
    ("v06_vs_v05_Full", "vs Prior hybrid", S.TEAL),
    ("v06_vs_DenseTriEPA15", "vs Single triad (E–P–A)", S.GOLD),
    ("v06_vs_GBDT", "vs GBDT", S.SLATE),
    ("v06_vs_MLP_1seed", "vs MLP 1-seed", S.MID_ORANGE),
    ("v06_vs_MLP_3seed", "vs MLP 3-seed", S.ORANGE),
    ("Harm128Tri2_vs_Tri2", "+128 harmonics", S.GREY),
]

scd, scf = VD["subset_counts"], VF["subset_counts"]
fmt = S.fmt_signed
vdp, vfp = blk(VD, "pooled"), blk(VF, "pooled")
ratio = scf["n_train_orfs"] / scd["n_train_orfs"]
pairs = [(blk(VD, d)[k]["dLL"], blk(VF, d)[k]["dLL"]) for k, _, _ in CONTRASTS for d in S.DESIGNS]
n_same_sign = sum((a > 0) == (b > 0) for a, b in pairs)
flips = [(lab_, S.DESIGN_LABEL[d], blk(VD, d)[k]["dLL"], blk(VF, d)[k]["dLL"]) for k, lab_, _ in CONTRASTS for d in S.DESIGNS
         if (blk(VD, d)[k]["dLL"] > 0) != (blk(VF, d)[k]["dLL"] > 0)]


def _st(r):
    return "pos" if r["ci95"][0] > 0 else ("neg" if r["ci95"][1] < 0 else "span")


changed = [(lab_, S.DESIGN_LABEL[d]) for k, lab_, _ in CONTRASTS for d in S.DESIGNS if _st(blk(VD, d)[k]) != _st(blk(VF, d)[k])]
gated_keys = [c[0] for c in CONTRASTS if not c[0].startswith("v06_vs_MLP")]
n_gated_stable = sum(_st(blk(VD, d)[k]) == _st(blk(VF, d)[k]) == "pos" for k in gated_keys for d in S.DESIGNS)
drop_mm = {t: J["subset_counts"]["n_eval_orfs_total"] - J["subset_counts"]["n_primary_multi_mapping_purged"]
           for t, J in TIER.items()}
drop_aa7 = {t: J["subset_counts"]["n_dropped_aa7_ge_020_including_mm"] for t, J in TIER.items()}
paras = [
    ("", (
        "The same frozen model was scored on two different held-out gene sets: the validation holdout (trained on "
        f"{scd['n_train_orfs']:,} development ORFs, scored on {scd['n_eval_orfs_total']:,}) and the final test set (trained on "
        f"{scf['n_train_orfs']:,} development + validation ORFs, {ratio:.1f}× more, scored on {scf['n_eval_orfs_total']:,} "
        "never-touched ORFs), so we look for the same direction and similar size rather than identical numbers. Each test set "
        "was scored with three homology filters, loosest to strictest: unpurged, paralog-purged and 7-mer purged (also "
        "dropping genes that share amino-acid 7-mers with training genes)."
    )),
    ("a)", (
        "The Order-3 gain (RiboTriad − all-pairs) in each design and purge level: grey = validation holdout, purple = final test set, bars = 95% "
        f"family-bootstrap CI. Pooled paralog-purged {fmt(vdp['v06_vs_Dense21']['dLL'])} (validation) vs {fmt(vfp['v06_vs_Dense21']['dLL'])} "
        "(final test); every one of the 18 estimates is far above zero, and the two tiers overlap closely."
    )),
    ("b)", (
        "The gain divided by the number of evaluated genes (nats per gene), so that bigger or smaller test sets do not masquerade as a "
        "stronger or weaker effect. The near-flat lines show the effect does not depend on the paralogs (final test "
        f"{drop_mm['VAULT_FINAL']} ORFs; validation {drop_mm['VAL_DEV']}) or the amino-acid 7-mer homologs (final test {drop_aa7['VAULT_FINAL']} "
        f"ORFs in total; validation {drop_aa7['VAL_DEV']}) that the purges remove; it dips only slightly under the strictest filter. "
        "Shaded bands = 95% CI divided by the same gene count. Evaluated gene counts (validation/final test, pooled) are printed under the axis."
    )),
    ("c)", (
        "Every head-to-head contrast in the study, validation holdout (x) against final test set (y), paralog-purged subset, all three designs. Points on the "
        f"dashed diagonal replicated exactly; {n_same_sign}/{len(pairs)} keep their sign across tiers. "
        + "".join(f"The exception is {lab_} {dl} ({fmt(a)} on validation → {fmt(b)} on final test). " for lab_, dl, a, b in flips)
        + "The structured and GBDT contrasts hug the diagonal; the ungated neural contrasts (orange) scatter furthest from it. "
        f"The pooled MLP 3-seed deficit is present in both tiers ({fmt(vdp['v06_vs_MLP_3seed']['dLL'])} → {fmt(vfp['v06_vs_MLP_3seed']['dLL'])})."
    )),
    ("d)", (
        "For each contrast and design: left square = validation holdout (Val), right = final test set (Test); purple = 95% CI above zero (RiboTriad reliably "
        f"better), orange = below zero (reliably worse), grey = spans zero. All {n_gated_stable} non-neural cells are purple in both tiers. "
        "Dashed outlines mark verdicts that changed between tiers: " + "; ".join(f"{a} {b}" for a, b in changed) + "."
    )),
]

fig, place = S.make_figure(4.95, paras,
                          title="Extended Data Fig. 3 | The Order-3 gain replicates across held-out gene sets and is stable under homology purging.")

# ========================= panel a =========================================
axa = place(0.55, 2.55, 4.05, 2.15)
S.panel_label(axa, "a", "Order-3 gain (RiboTriad − all-pairs) replicates across tiers and purges", x=-0.12, y=1.05)
S.clean(axa, "y")
xpos = []
xt, xl = [], []
for gi, d in enumerate(S.DESIGNS):
    for si, sub in enumerate(S.SUBSETS):
        x = gi * 3.8 + si * 1.1
        for ti, (tn, J) in enumerate(TIER.items()):
            r = blk(J, d, sub)["v06_vs_Dense21"]
            xx = x + (ti - 0.5) * 0.36
            axa.plot([xx, xx], r["ci95"], color=TIER_COLOR[tn], lw=1.5, solid_capstyle="butt", zorder=2)
            axa.plot(xx, r["dLL"], S.DESIGN_MARKER[d], ms=4.4, mfc=TIER_COLOR[tn] if tn == "VAULT_FINAL" else "white",
                     mec=TIER_COLOR[tn], mew=0.9, zorder=3)
        xt.append(x)
        xl.append(["unpurged", "paralog", "7-mer"][si])
    axa.text(gi * 3.8 + 1.1, 1.0, S.DESIGN_LABEL[d], transform=axa.get_xaxis_transform(), ha="center", va="bottom",
             fontsize=S.SMALL_FS + 0.4, fontweight="bold", color=S.DESIGN_COLOR[d])
    if gi:
        axa.axvline(gi * 3.8 - 0.75, color=S.LIGHT_GREY, lw=0.6)
axa.set_xticks(xt)
axa.set_xticklabels(xl, fontsize=S.SMALL_FS)
axa.tick_params(axis="x", length=0)
axa.set_ylim(0, None)
axa.set_ylabel("Held-out ΔLL (nats)")
axa.yaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
axa.set_xlim(-0.6, 2 * 3.8 + 2.8)
hk = [Line2D([], [], marker="o", ls="-", color=S.GREY, mfc="white", mec=S.GREY, ms=4.2, label="Validation holdout"),
      Line2D([], [], marker="o", ls="-", color=S.PURPLE, mfc=S.PURPLE, mec=S.PURPLE, ms=4.2, label="Final test set")]
axa.legend(handles=hk, loc="upper right", frameon=False, fontsize=S.SMALL_FS, handlelength=1.4)

# ========================= panel b =========================================
axb = place(5.25, 2.55, 1.70, 2.15)
S.panel_label(axb, "b", "Gain per evaluated gene", x=-0.40, y=1.05)
S.clean(axb, "y")
for d in S.DESIGNS:
    for tn, J in TIER.items():
        ys, lo, hi = [], [], []
        for sub in S.SUBSETS:
            r = blk(J, d, sub)["v06_vs_Dense21"]
            n = r["n_eval_genes"]
            ys.append(r["dLL"] / n)
            lo.append(r["ci95"][0] / n)
            hi.append(r["ci95"][1] / n)
        xs = [0, 1, 2]
        axb.fill_between(xs, lo, hi, color=S.DESIGN_COLOR[d], alpha=0.07 if tn == "VAL_DEV" else 0.13, lw=0)
        axb.plot(xs, ys, ls="-" if tn == "VAULT_FINAL" else (0, (2, 1.5)), color=S.DESIGN_COLOR[d], lw=1.1)
        axb.plot(xs, ys, S.DESIGN_MARKER[d], ms=3.6, mfc=S.DESIGN_COLOR[d] if tn == "VAULT_FINAL" else "white",
                 mec=S.DESIGN_COLOR[d], mew=0.8)
axb.set_xticks([0, 1, 2])
lab = []
for sub in S.SUBSETS:
    nv = blk(VD, "pooled", sub)["v06_vs_Dense21"]["n_eval_genes"]
    nf = blk(VF, "pooled", sub)["v06_vs_Dense21"]["n_eval_genes"]
    lab.append(f"{['unpurged', 'paralog', '7-mer'][S.SUBSETS.index(sub)]}\n{nv}/{nf}")
axb.set_xticklabels(lab, fontsize=S.SMALL_FS - 0.3)
axb.set_ylim(0, None)
axb.set_xlim(-0.3, 2.3)
axb.set_ylabel("nats per evaluated gene")
hb = [Line2D([], [], color=S.INK, lw=1.1, ls="-", label="Final test set"),
      Line2D([], [], color=S.INK, lw=1.1, ls=(0, (2, 1.5)), label="Validation holdout")]
hb += [Line2D([], [], marker=S.DESIGN_MARKER[d], ls="none", mfc=S.DESIGN_COLOR[d], mec=S.DESIGN_COLOR[d], ms=3.6,
              label=S.DESIGN_LABEL[d]) for d in S.DESIGNS]
axb.legend(handles=hb, loc="lower center", ncol=2, frameon=False, fontsize=S.SMALL_FS - 0.5, handlelength=1.5,
           columnspacing=0.6, labelspacing=0.25)

# ========================= panel c =========================================
axc = place(0.72, 0.36, 1.62, 1.62)
S.panel_label(axc, "c", "Every head-to-head contrast: validation vs final test", x=-0.42, y=1.05)
S.clean(axc, "both")
vals = []
for key, lab_, col in CONTRASTS:
    for d in S.DESIGNS:
        a = blk(VD, d)[key]["dLL"]
        b = blk(VF, d)[key]["dLL"]
        vals += [a, b]
        axc.plot(a, b, S.DESIGN_MARKER[d], ms=4.0, mfc=col, mec="white", mew=0.4, zorder=3)
lo_, hi_ = min(vals) - 120, max(vals) + 120
axc.plot([lo_, hi_], [lo_, hi_], color=S.INK, lw=0.6, ls=(0, (3, 2)), zorder=1)
axc.axhline(0, color=S.GREY, lw=0.5)
axc.axvline(0, color=S.GREY, lw=0.5)
axc.set_xlim(lo_, hi_)
axc.set_ylim(lo_, hi_)
axc.set_aspect("equal")
axc.set_xlabel("Validation holdout ΔLL (nats)")
axc.set_ylabel("Final test set ΔLL")
f = lambda v, _: f"{v:+,.0f}".replace("-", "−") if v else "0"  # noqa: E731
axc.xaxis.set_major_formatter(f)
axc.xaxis.set_major_locator(mpl.ticker.MultipleLocator(1000))
axc.yaxis.set_major_locator(mpl.ticker.MultipleLocator(500))
axc.yaxis.set_major_formatter(f)
hc = [Line2D([], [], marker="o", ls="none", mfc=col, mec="white", ms=4.6, label=lab_) for _, lab_, col in CONTRASTS]
axc.legend(handles=hc, loc="upper left", bbox_to_anchor=(1.05, 1.0), ncol=1, frameon=False, fontsize=S.SMALL_FS,
           handletextpad=0.2, labelspacing=0.42, title="RiboTriad minus …\n(shape = design, as in a)",
           title_fontsize=S.SMALL_FS - 0.2, alignment="left")

# ========================= panel d: CI sign matrix ==========================
axd = place(4.95, 0.36, 1.95, 1.62)
S.panel_label(axd, "d", "95% CI verdict, tier by tier", x=-0.62, y=1.05)
STATE_COL = {"pos": S.PURPLE, "neg": S.ORANGE, "span": S.LIGHT_GREY}


def state(r):
    return "pos" if r["ci95"][0] > 0 else ("neg" if r["ci95"][1] < 0 else "span")


for i, (key, lab_, col) in enumerate(CONTRASTS):
    for j, d in enumerate(S.DESIGNS):
        for k, (tn, J) in enumerate(TIER.items()):
            st = state(blk(J, d)[key])
            axd.add_patch(plt.Rectangle((j + k * 0.42 - 0.42, i - 0.38), 0.40, 0.76, fc=STATE_COL[st], ec="white", lw=0.6))
        if state(blk(VD, d)[key]) != state(blk(VF, d)[key]):
            axd.add_patch(plt.Rectangle((j - 0.44, i - 0.42), 0.86, 0.84, fill=False, ec=S.INK, lw=0.9, ls=(0, (2, 1))))
axd.set_xlim(-0.55, 2.5)
axd.set_ylim(len(CONTRASTS) - 0.5, -0.5)
axd.set_xticks([0, 1, 2])
axd.set_xticklabels([S.DESIGN_LABEL[d] for d in S.DESIGNS], fontsize=S.SMALL_FS)
for t, d in zip(axd.get_xticklabels(), S.DESIGNS):
    t.set_color(S.DESIGN_COLOR[d])
axd.set_yticks(range(len(CONTRASTS)))
axd.set_yticklabels([c[1] for c in CONTRASTS], fontsize=S.SMALL_FS - 0.2)
axd.tick_params(length=0)
for sp in axd.spines.values():
    sp.set_visible(False)
axd.text(0.0, -0.62, "Val | Test", ha="center", va="bottom", fontsize=S.SMALL_FS - 0.8, color=S.DARK_GREY)
hd = [plt.Rectangle((0, 0), 1, 1, fc=STATE_COL["pos"], label="CI > 0"),
      plt.Rectangle((0, 0), 1, 1, fc=STATE_COL["neg"], label="CI < 0"),
      plt.Rectangle((0, 0), 1, 1, fc=STATE_COL["span"], label="CI spans 0"),
      plt.Rectangle((0, 0), 1, 1, fill=False, ec=S.INK, ls=(0, (2, 1)), label="verdict changed")]
axd.legend(handles=hd, loc="upper center", bbox_to_anchor=(0.45, -0.07), ncol=2, frameon=False,
           fontsize=S.SMALL_FS - 0.4, handlelength=0.9, columnspacing=0.7, handletextpad=0.3, labelspacing=0.25)

S.save(fig, "fig4_replication_purge_stability")
