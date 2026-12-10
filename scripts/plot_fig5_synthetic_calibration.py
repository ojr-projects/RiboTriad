"""Figure 5 -- Synthetic Type-I calibration under realistic Ribo-seq nuisance.

Sources (read-only):
  results/v05_ribo_synth_cal_pass2.json    o2_pure_null_200, naive_skat_oracle_fail_30, dense_o2_to_o3_leakage_100
  results/v06_ribo_o3_fresh_seed_check.json  harm64 / skat1 / omnibus, params, sim_seed_range
All rates, rejection counts and Clopper-Pearson CIs are read verbatim from the artifacts.
"""
from __future__ import annotations

import matplotlib.pyplot as plt

import ribotriad_figstyle as S

S.setup_rc()
SC = S.load("v05_ribo_synth_cal_pass2.json")
FS = S.load("v06_ribo_o3_fresh_seed_check.json")
ALPHA = 0.05  # nominal test level of the calibrated procedures

nv = SC["naive_skat_oracle_fail_30"]
naive = nv["oracle_fail_naive_skat"]
qb_h = nv["method_qb_gene_harm16"]
qb_s = nv["method_qb_gene_skat1"]
o2 = SC["o2_pure_null_200"]
lk = SC["dense_o2_to_o3_leakage_100"]

# rows of panel b: (scenario, test label, record, n, kind)
ROWS = [
    ("Same 30 null datasets", "Naive SKAT (site-level, Fisher)", naive, nv["n_reps"], "naive"),
    ("Same 30 null datasets", "QB + gene-cluster 16-df", qb_h, nv["n_reps"], "cal"),
    ("Same 30 null datasets", "QB + gene-cluster 1-df SKAT", qb_s, nv["n_reps"], "cal"),
    ("Order-2 pure null", "16-df harmonic", o2["harm16"], o2["n_reps"], "cal"),
    ("Order-2 pure null", "1-df SKAT", o2["skat1"], o2["n_reps"], "cal"),
    ("Order-2 pure null", "Omnibus", o2["omnibus"], o2["n_reps"], "cal"),
    ("Dense O2→O3 leakage", "64-df harmonic (uncapped)", lk["uncapped_harm64"], lk["n_reps_uncapped"], "cal"),
    ("Dense O2→O3 leakage", "1-df SKAT (uncapped)", lk["uncapped_skat1"], lk["n_reps_uncapped"], "cal"),
    ("Dense O2→O3 leakage", "Omnibus (uncapped)", lk["uncapped_omnibus"], lk["n_reps_uncapped"], "cal"),
    ("Dense O2→O3 leakage", "64-df harmonic (capped)", lk["capped_oracle_harm64"], lk["n_reps_capped_oracle"], "cal"),
    ("Dense O2→O3 leakage", "1-df SKAT (capped)", lk["capped_oracle_skat1"], lk["n_reps_capped_oracle"], "cal"),
    ("Fresh-seed O3 leakage", "64-df harmonic", FS["harm64"], FS["n_reps"], "cal"),
    ("Fresh-seed O3 leakage", "1-df SKAT", FS["skat1"], FS["n_reps"], "cal"),
    ("Fresh-seed O3 leakage", "Omnibus", FS["omnibus"], FS["n_reps"], "cal"),
]
SCEN_COLOR = {"Same 30 null datasets": S.DARK_GREY, "Order-2 pure null": S.TEAL, "Dense O2→O3 leakage": S.MID_PURPLE,
              "Fresh-seed O3 leakage": S.PURPLE}

cal = [r for r in ROWS if r[4] == "cal"]
max_cal = max(cal, key=lambda r: r[2]["rate"])
n_point_le = sum(r[2]["rate"] <= ALPHA for r in cal)
n_ci_cover = sum(r[2]["ci95"][0] <= ALPHA for r in cal)
P = FS["params"]
pf = lambda r: f"{r['rate']:.3f} [{r['ci95'][0]:.3f}, {r['ci95'][1]:.3f}]"  # noqa: E731
paras = [
    ("Idea", (
        "Before trusting a significance test on real data, we fed it simulated ribosome-profiling data in which the true effect is ZERO, "
        "but with the nuisances real data have: a few genes dominating the reads (Zipf skew), extra-binomial noise (Beta-Binomial "
        "overdispersion), nonlinear nuclease cutting bias and correlated neighbouring codons (AR(1)). A well-behaved test at the 5% level "
        "should then 'find' an effect in about 5 of every 100 simulated datasets (its false-positive rate); a broken test finds one almost every time. "
        "Note: this calibration checks the harmonic / SKAT hypothesis-testing machinery from the earlier development framework, "
        "not the RiboTriad held-out likelihood comparisons of Figs 2–4 and Extended Data Fig. 3 directly."
    )),
    ("a", (
        f"The same {nv['n_reps']} null datasets analysed two ways. Each square is one dataset; filled red = the test wrongly declared an effect. "
        f"Treating every codon site as an independent observation (naive SKAT) rejects {naive['rej']}/{nv['n_reps']} = "
        f"{naive['rate']:.3f} [{naive['ci95'][0]:.3f}, {naive['ci95'][1]:.3f}]. Our quasi-binomial (QB) variance cap with HC2 leverage "
        f"correction and gene-clustered wild bootstrap rejects {qb_h['rej']}/{nv['n_reps']} (16-df harmonic) and {qb_s['rej']}/{nv['n_reps']} (1-df SKAT)."
    )),
    ("b", (
        "False-positive rate of every calibrated test in every scenario, with exact 95% Clopper–Pearson binomial CIs (wider for fewer "
        "simulated datasets, n printed per row). Red dashed line = the nominal 5% level. "
        f"{n_point_le}/{len(cal)} calibrated point estimates sit at or below 5%; the highest is {max_cal[1]} on the "
        f"{max_cal[0].lower()} (n = {max_cal[3]}) at {pf(max_cal[2])}, and all {n_ci_cover}/{len(cal)} CIs include values ≤ 5%. Key results: Order-2 pure null (n = {o2['n_reps']}) "
        f"16-df harmonic {pf(o2['harm16'])}, 1-df SKAT {pf(o2['skat1'])}; dense Order-2→Order-3 leakage (n = {lk['n_reps_uncapped']}) 64-df harmonic "
        f"{pf(lk['uncapped_harm64'])}; fresh-seed Order-3 leakage (n = {FS['n_reps']}) 1-df SKAT {pf(FS['skat1'])}. "
        "The naive test is drawn on a broken axis to keep both scales honest. Caveats: the Order-2 pure-null and dense-leakage "
        "panels reuse the simulation seeds on which an earlier miscalibration was found and fixed, so the fresh-seed rows (new, disjoint "
        "seeds) are the clean check; the 'capped' leakage rows are a comparison variant, not an oracle (they do not reproduce the capped "
        "test's failure on real data)."
    )),
]

PH = 3.42
fig, place = S.make_figure(PH, paras)

# ===================== panel a: waffles =====================================
axa = place(0.12, 0.40, 2.05, 2.70)
S.panel_label(axa, "a", f"One set of {nv['n_reps']} null datasets", x=0.0, y=1.02)
axa.set_xlim(-0.2, 6.6)
axa.set_ylim(17.0, -1.4)
axa.axis("off")
panels = [("Naive SKAT", naive, S.RED, 0.0), ("QB + HC2 + gene-cluster\nbootstrap: 16-df harmonic", qb_h, S.PURPLE, 6.2),
          ("QB + HC2 + gene-cluster\nbootstrap: 1-df SKAT", qb_s, S.PURPLE, 11.4)]
n = nv["n_reps"]
ncol = 10
for title, rec, col, y0 in panels:
    axa.text(0.0, y0, title, ha="left", va="bottom", fontsize=S.SMALL_FS, fontweight="bold",
             color=S.RED if col == S.RED else S.INK)
    for k in range(n):
        r, c = divmod(k, ncol)
        hit = k < rec["rej"]
        axa.add_patch(plt.Rectangle((c * 0.5, y0 + 0.35 + r * 0.55), 0.42, 0.45,
                                    fc=S.RED if hit else "white", ec="white" if hit else S.GREY, lw=0.6))
    axa.text(5.15, y0 + 0.35 + 1.0 * 0.55 + 0.22, f"{rec['rej']}/{n}", ha="left", va="center", fontsize=S.LABEL_FS + 1.5,
             fontweight="bold", color=col)
    axa.text(5.15, y0 + 0.35 + 2.0 * 0.55 + 0.30, f"rate {rec['rate']:.2f}", ha="left", va="center",
             fontsize=S.SMALL_FS - 0.4, color=S.DARK_GREY)
axa.add_patch(plt.Rectangle((0.0, 16.0), 0.42, 0.45, fc=S.RED, ec="white", lw=0.6))
axa.text(0.55, 16.22, "wrongly 'significant'", ha="left", va="center", fontsize=S.SMALL_FS - 0.4, color=S.DARK_GREY)
axa.add_patch(plt.Rectangle((3.2, 16.0), 0.42, 0.45, fc="white", ec=S.GREY, lw=0.6))
axa.text(3.75, 16.22, "correctly null", ha="left", va="center", fontsize=S.SMALL_FS - 0.4, color=S.DARK_GREY)

# ===================== panel b: forest with broken axis =====================
yb, hb = 0.50, 2.60
axb = place(3.85, yb, 2.25, hb)
axn = place(6.22, yb, 0.62, hb, sharey=axb)
S.panel_label(axb, "b", "False-positive rate vs the 5% level (95% Clopper–Pearson CI)", x=-0.73, y=1.015)
nrow = len(ROWS)
YS, HEAD = [], []
y, prev_s = 0.0, None
for r in ROWS:
    if r[0] != prev_s:
        HEAD.append((y, r[0]))
        y += 0.85
        prev_s = r[0]
    YS.append(y)
    y += 1.0
prev = None
for i, (yy, (scen, lab, rec, nn, kind)) in enumerate(zip(YS, ROWS)):
    i = yy
    col = S.RED if kind == "naive" else SCEN_COLOR[scen]
    for ax in (axb, axn):
        ax.plot(rec["ci95"], [i, i], color=col, lw=1.4, solid_capstyle="butt", zorder=2, clip_on=True)
        ax.plot(rec["rate"], i, "o", ms=4.2, mfc=col, mec="white", mew=0.4, zorder=3, clip_on=True)
    axb.text(0.262, i, f"{rec['rej']}/{nn}", ha="right", va="center", fontsize=S.SMALL_FS - 0.4, color=S.DARK_GREY,
             transform=axb.transData)
for k, (yh, scen) in enumerate(HEAD):
    if k:
        for ax in (axb, axn):
            ax.axhline(yh - 0.55, color=S.LIGHT_GREY, lw=0.6)
    axb.text(-0.012, yh + 0.05, scen, ha="right", va="center", fontsize=S.SMALL_FS - 0.1, fontweight="bold",
             color=SCEN_COLOR[scen], transform=axb.get_yaxis_transform(), clip_on=False)
axb.set_yticks(YS)
axb.set_yticklabels([r[1] for r in ROWS], fontsize=S.SMALL_FS - 0.2)
axb.get_yticklabels()[0].set_color(S.RED)
axb.tick_params(axis="y", length=0)
axb.set_ylim(YS[-1] + 0.6, -0.9)
for ax in (axb, axn):
    ax.axvline(ALPHA, color=S.RED, lw=0.8, ls=(0, (3, 2)), zorder=1)
    ax.grid(axis="x", color="#e5e7eb", lw=0.45)
    ax.set_axisbelow(True)
axb.set_xlim(0, 0.27)
axb.set_xticks([0, 0.05, 0.10, 0.15, 0.20, 0.25])
axb.set_xticklabels(["0", "0.05", "0.10", "0.15", "0.20", "0.25"])
axn.set_xlim(0.86, 1.02)
axn.set_xticks([0.9, 1.0])
axn.set_xticklabels(["0.90", "1.00"])
axn.tick_params(axis="y", left=False, labelleft=False)
axn.spines["left"].set_visible(False)
axb.spines["right"].set_visible(False)
# break marks
d = 0.018
for ax, xs in ((axb, [1, 1]), (axn, [0, 0])):
    kw = dict(transform=ax.transAxes, color=S.INK, clip_on=False, lw=0.7)
    ax.plot([xs[0] - d * (0.6 if ax is axb else 2.0), xs[0] + d * (0.6 if ax is axb else 2.0)], [-d * 1.5, d * 1.5], **kw)
axb.text(ALPHA, -0.75, "nominal 5%", ha="center", va="bottom", fontsize=S.SMALL_FS - 0.4, color=S.RED)
axb.text(0.262, -0.75, "rej/n", ha="right", va="bottom", fontsize=S.SMALL_FS - 0.4, color=S.DARK_GREY, fontstyle="italic")
fig.text((3.85 + 6.84) / 2 / S.FULL_W, (yb - 0.25 + fig.get_figheight() - PH) / fig.get_figheight(),
         "False-positive rate (true effect = 0)", ha="center", va="top", fontsize=S.LABEL_FS)
axn.text(0.5, 1.01, "naive\n(broken axis)", transform=axn.transAxes, ha="center", va="bottom", fontsize=S.SMALL_FS - 0.4,
         color=S.RED)

S.save(fig, "fig5_synthetic_calibration")
