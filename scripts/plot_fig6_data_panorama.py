#!/usr/bin/env python3
"""Fig. 6 -- Shape of the data: genome-wide split topography, development-set
footprint structure, and how the quasi-binomial weight cap tames read-depth skew.

Sources (read-only):
  splits/yeast_paralog_clusters.json        -- 5,577 valid ORFs, split labels, paralog families
  splits/vault_final_paralog_purge.json     -- final-test paralog / 7-mer purge flags
  results/v01_ribo_gateB_yeast_dev.json     -- frozen A-site calibration, 173,239 sites, top-50 share
  results/v02_ribo_yeast_dev.json           -- development-set rho-hat (CV folds, batch-stratified scan)
  figures/data/dev_footprint_panorama.json  -- development-set-only footprint summary written by
                                               scripts/derive_dev_footprint_panorama.py (parity-asserted
                                               against the v01 JSON above)
Every footprint drawn here comes from development-set ORFs (T05-S35); validation-holdout
and final-test ORFs are drawn by genome position only.
"""
from __future__ import annotations

import json
from collections import defaultdict

import numpy as np
import matplotlib.patches as mpatches
from matplotlib.path import Path as MPath

import ribotriad_figstyle as S

S.setup_rc()
ROOT = S.ROOT
clus = json.loads((ROOT / "splits" / "yeast_paralog_clusters.json").read_text())
purge = json.loads((ROOT / "splits" / "vault_final_paralog_purge.json").read_text())
pan = json.loads((ROOT / "figures" / "data" / "dev_footprint_panorama.json").read_text())
v01 = S.load("v01_ribo_gateB_yeast_dev.json")
v02 = S.load("v02_ribo_yeast_dev.json")

# ---------------------------------------------------------------- parity asserts
cs, ps = clus["summary"], purge["summary"]
oc = cs["orf_counts"]
assert (oc["total_nuclear_orfs"], oc["valid_single_exon_total"]) == (6008, 5577)
assert (oc["DEV_valid"], oc["VAL_DEV_valid"], oc["VAULT_FINAL_valid"]) == (2806, 1415, 1356)
assert (cs["n_total_families"], cs["n_multigene_families"], cs["n_multigene_orfs"], cs["max_family_size"]) == (5269, 140, 448, 44)
assert (ps["n_vault_final_paralog_purged"], ps["n_primary_multi_mapping_purged_retained"],
        ps["n_aa7mer_sensitivity_ge_020_retained"], ps["n_dropped_aa7_ge_020_including_mm"]) == (92, 1264, 1234, 122)
assert pan["asite_calibration"] == v01["asite_calibration"]
assert pan["n_dev_sites"] == v01["n_dev_sites"] == 173239 and pan["n_dev_genes"] == v01["n_dev_genes"] == 1983
assert pan["top50_gene_read_share"] == v01["top50_gene_read_share"] == 0.5258
orfs = clus["orfs"]
split_n = defaultdict(int)
for o in orfs.values():
    split_n[o["split"]] += 1
assert dict(split_n) == {"DEV": 2806, "VAL_DEV": 1415, "VAULT_FINAL": 1356}
vf = purge["vault_final_orfs"]
par_purged = {k for k, o in vf.items() if o["vault_final_paralog_purged"]}
aa_purged = {k for k, o in vf.items() if o["aa7mer_ge_020_purged"]}
assert len(par_purged) == 92 and len(aa_purged) == 122 and par_purged <= aa_purged
aa_only = aa_purged - par_purged
val_purged = {k for k, o in orfs.items() if o["val_dev_paralog_purged"]}
assert len(val_purged) == cs["n_val_dev_paralog_purged"] == 85

cal = pan["asite_calibration"]
assert (cal["start_onset_cliff_nt"], cal["calibrated_asite_delta_nt"]) == (15, 12)
assert (cal["stop_at_asite_delta"], cal["stop_after_asite_delta"]) == (1837, 126)
FRAME0 = cal["frame_periodicity"]
assert FRAME0 == 0.8955

rho_folds = [f["rho_hat"] for f in v02["cv_5fold_v02_ablation"]["folds"]]
rho_lo, rho_hi = min(rho_folds), round(v02["batch_stratified_o2_scan"]["rho_hat"], 4)
assert pan["rhos"] == [rho_lo, max(rho_folds), rho_hi] == [0.0761, 0.0789, 0.0945]
RHO_MID = "0.0789"

g_reads = np.array(pan["gene_reads"], float)
g_sites = np.array(pan["gene_sites"], float)
g_w = {r: np.array(w) for r, w in pan["gene_capped_weight"].items()}
order = np.argsort(-g_reads, kind="stable")
top50 = order[:50]
share_reads = g_reads[top50].sum() / g_reads.sum()
share_sites = g_sites[top50].sum() / g_sites.sum()
share_w = {r: w[top50].sum() / w.sum() for r, w in g_w.items()}
assert round(share_reads, 4) == 0.5258
site_vals = np.array(pan["site_reads_values"])
site_cnt = np.array(pan["site_reads_counts"])
assert site_cnt.sum() == 173239
med_n = int(np.repeat(site_vals, site_cnt)[site_cnt.sum() // 2])
max_n = int(site_vals.max())

# genome coordinates (annotation only)
chroms = pan["chrom_order"]
GAP = 70_000
off, x0 = {}, 0
for c in chroms:
    off[c] = x0
    x0 += pan["chrom_len"][c] + GAP
G_END = x0 - GAP
mid = {k: off[c] + (s + e) / 2 for k, (c, s, e) in pan["orf_coords"].items()}
assert set(mid) == set(orfs)
dev_reads = dict(zip(pan["gene_orf"], g_reads))
top50_ids = {pan["gene_orf"][i] for i in top50}
fam = defaultdict(list)
for k, o in orfs.items():
    fam[o["family_id"]].append(k)
multi = {f: sorted(m, key=lambda k: mid[k]) for f, m in fam.items() if len(m) > 1}
assert len(multi) == 140 and sum(map(len, multi.values())) == 448

COL = {"DEV": S.SLATE, "VAL_DEV": S.GREY, "VAULT_FINAL": S.PURPLE}
TIER = {"DEV": "development", "VAL_DEV": "validation", "VAULT_FINAL": "final test"}
HOT = S.ORANGE

# ---------------------------------------------------------------- legend
paras = [
    ("What", "The raw material behind every other figure, before any model is fitted. Panel a is the whole yeast "
             "genome; b counts how it was divided; c–e use ribosome footprints from the development set ONLY "
             f"({oc['DEV_valid']:,} ORFs, {pan['n_dev_sites']:,} codon sites with ≥ 20 reads in {pan['n_dev_genes']:,} "
             "genes). The validation holdout and final test set appear only as positions on the genome: their "
             "footprints are never shown, so the locked test results stay untouched. Development-set exploratory."),
    ("a", f"Every one of the {oc['valid_single_exon_total']:,} valid single-exon ORFs on the 16 chromosomes. Above "
          "the line: one bar per development-set ORF, height = total footprint reads (log scale); the 50 "
          f"most-read genes (orange) carry {share_reads * 100:.1f}% of all reads. Below the line: where the "
          "development, validation and final-test ORFs sit (the split is a hash of the systematic ORF name, so the three "
          "sets interleave evenly along every chromosome). Hanging arcs join members of the 140 multi-gene "
          f"paralog families ({cs['n_multigene_orfs']} ORFs, up to {cs['max_family_size']} members); orange arcs "
          f"touch the {len(par_purged)} final-test ORFs removed because a relative sat in the training genes, and "
          f"orange ticks mark the {len(aa_only)} further ORFs removed by the stricter 7-mer filter."),
    ("b", f"From {oc['total_nuclear_orfs']:,} nuclear ORFs to the scored sets: {oc['valid_single_exon_total']:,} pass "
          f"the single-exon / length / start–stop checks, then split {oc['DEV_valid']:,} / {oc['VAL_DEV_valid']:,} / "
          f"{oc['VAULT_FINAL_valid']:,}. The final test set loses {len(par_purged)} paralogs (→ "
          f"{ps['n_primary_multi_mapping_purged_retained']:,}) and {len(aa_only)} more by 7-mer similarity "
          f"(→ {ps['n_aa7mer_sensitivity_ge_020_retained']:,}); the validation holdout lost {len(val_purged)} paralogs."),
    ("c", "Where footprint ends pile up around the start and stop codon, summed over development-set ORFs (WT1 "
          "library, as used for calibration). Dark bars = reading frame 0. Reads switch on sharply 15 nt after the "
          "start codon (the first ribosome, with AUG in its P-site), so a read's A-site codon sits 12 nt in; at the "
          f"stop codon the A-site position holds {cal['stop_at_asite_delta']:,} reads and the next codon only "
          f"{cal['stop_after_asite_delta']:,}. {FRAME0 * 100:.2f}% of gene-body reads fall in frame 0: the data "
          "really is codon-resolved."),
    ("d", "Genes ranked from most to least read (left to right) and the running share they hold. Reads (orange) "
          f"are extremely skewed: the top 50 genes hold {share_reads * 100:.1f}% of reads but only "
          f"{share_sites * 100:.1f}% of codon sites (grey). After the weight cap of panel e (purple) the same 50 "
          f"genes carry {share_w[RHO_MID] * 100:.1f}% of the statistical weight, close to their share of sites, so "
          "a few very highly expressed genes cannot dominate the fit."),
    ("e", "The cap itself. A plain binomial model trusts a site with n reads n-fold (orange line). The quasi-binomial "
          "weight w = n / (1 + ρ(n − 1)) (purple) grows like n for shallow sites but flattens towards 1/ρ, because "
          "reads at the same site are not independent draws (overdispersion ρ, estimated on the development set at "
          f"{rho_lo:.4f}–{rho_hi:.4f}; band). Grey bars: how many sites have each read depth (median {med_n} reads, "
          f"maximum {max_n:,}); the deepest site counts {1 + rho_lo * (max_n - 1):,.0f}× less than under the binomial "
          f"(at ρ = {rho_lo:.4f})."),
]

PLOT_H = 6.77
fig, place = S.make_figure(PLOT_H, paras)
W = S.FULL_W

# ================================================================= a: genome panorama
axa = place(1.02, 4.05, W - 1.10, 2.47)
S.panel_label(axa, "a", "Whole genome: development-set read depth, the three-way split, and paralog links",
              x=-0.105, y=1.03)
YL = {"DEV": -0.55, "VAL_DEV": -1.05, "VAULT_FINAL": -1.55}
ARC0 = -2.0
for i, c in enumerate(chroms):
    if i % 2 == 0:
        axa.axvspan(off[c], off[c] + pan["chrom_len"][c], color=S.BG, zorder=0, lw=0)
    axa.text(off[c] + pan["chrom_len"][c] / 2, 7.05, c[3:], ha="center", va="bottom", fontsize=S.SMALL_FS,
             color=S.DARK_GREY)
axa.axhline(0, color=S.INK, lw=0.5, zorder=2)
# skyline (development-set footprints only)
dev_ids = [k for k in orfs if orfs[k]["split"] == "DEV"]
xs_dev = np.array([mid[k] for k in dev_ids])
hs_dev = np.array([np.log10(dev_reads[k]) if k in dev_reads else 0.0 for k in dev_ids])
is_top = np.array([k in top50_ids for k in dev_ids])
axa.vlines(xs_dev[~is_top], 0, hs_dev[~is_top], color=S.SLATE, lw=0.32, alpha=0.75, zorder=3)
axa.vlines(xs_dev[is_top], 0, hs_dev[is_top], color=HOT, lw=0.9, zorder=4)
for i in top50[:5]:
    k = pan["gene_orf"][i]
    axa.text(mid[k] + 25_000, np.log10(g_reads[i]) - 0.05, orfs[k]["gene_name"], ha="left", va="center",
             fontsize=S.SMALL_FS - 0.5, color=HOT, zorder=5,
             bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.85))
# split rugs (positions only for the sealed tiers)
for sp, y in YL.items():
    xs = [mid[k] for k in orfs if orfs[k]["split"] == sp]
    axa.vlines(xs, y - 0.19, y + 0.19, color=COL[sp], lw=0.3, alpha=0.9, zorder=3)
    axa.text(-0.012, y, f"{TIER[sp]} ({split_n[sp]:,})", transform=axa.get_yaxis_transform(), ha="right",
             va="center", fontsize=S.SMALL_FS - 0.3, color=COL[sp])
axa.vlines([mid[k] for k in sorted(aa_only)], YL["VAULT_FINAL"] - 0.3, YL["VAULT_FINAL"] + 0.3, color=S.MID_ORANGE,
           lw=0.9, zorder=5)
axa.plot([mid[k] for k in sorted(par_purged)], [YL["VAULT_FINAL"] - 0.34] * len(par_purged), "v", ms=2.2, color=HOT,
         mec="none", zorder=6)
axa.text(-0.012, -4.5, "paralog\nfamilies", transform=axa.get_yaxis_transform(), ha="right", va="center",
         fontsize=S.SMALL_FS - 0.3, color=S.DARK_GREY)


def arc(xa, xb, hot):
    d = abs(xb - xa)
    depth = 0.35 + 4.2 * min(d / 3.0e6, 1.0) ** 0.5
    verts = [(xa, ARC0), ((xa + xb) / 2, ARC0 - 2 * depth), (xb, ARC0)]
    pth = MPath(verts, [MPath.MOVETO, MPath.CURVE3, MPath.CURVE3])
    axa.add_patch(mpatches.PathPatch(pth, fc="none", ec=HOT if hot else "#b3b3be", lw=0.5 if hot else 0.35,
                                     alpha=0.9 if hot else 0.75, zorder=4 if hot else 2))


# grey: every multi-gene family chained in genome order; orange: each purged final-test ORF
# linked to its nearest relative among the training genes (development + validation)
for f, mem in sorted(multi.items()):
    for a_, b_ in zip(mem[:-1], mem[1:]):
        arc(mid[a_], mid[b_], False)
n_hot = 0
for k in sorted(par_purged):
    rel = [m for m in fam[orfs[k]["family_id"]] if orfs[m]["split"] != "VAULT_FINAL"]
    assert rel, k
    near = min(rel, key=lambda m: abs(mid[m] - mid[k]))
    arc(mid[k], mid[near], True)
    n_hot += 1
assert n_hot == len(par_purged)
axa.set_xlim(-GAP * 0.3, G_END + GAP * 0.3)
axa.set_ylim(-7.6, 7.7)
axa.set_yticks([0, 2, 4, 6])
axa.set_yticklabels(["1", "10²", "10⁴", "10⁶"])
axa.set_ylabel("reads per ORF", labelpad=2)
axa.yaxis.set_label_coords(-0.04, 0.765)
axa.spines["bottom"].set_visible(False)
axa.spines["left"].set_bounds(0, 6.3)
axa.set_xticks([])
axa.text(G_END, -7.55, "orange bars: 50 most-read genes  ·  ▾ final-test ORF purged as a paralog (orange arc → its "
                      "nearest training relative)  ·  orange tick: removed by the 7-mer filter",
         ha="right", va="bottom", fontsize=S.SMALL_FS - 0.4, color=HOT)

# ================================================================= b: split ledger
axb = place(0.10, 2.05, 2.90, 1.55)
S.panel_label(axb, "b", "From genome to scored sets (ORFs)", x=0.0, y=1.02)
FT_SCALE = oc["valid_single_exon_total"] / oc["VAULT_FINAL_valid"]
rows = [
    (3.0, 1.0, "6,008 nuclear ORFs", [(oc["valid_single_exon_total"], S.DARK_GREY, f"{oc['valid_single_exon_total']:,} valid"),
                                      (oc["total_nuclear_orfs"] - oc["valid_single_exon_total"], S.LIGHT_GREY, "431")]),
    (1.85, 1.0, "split by ORF-name hash: development · validation · final test", [(oc["DEV_valid"], S.SLATE, f"{oc['DEV_valid']:,}"),
                                            (oc["VAL_DEV_valid"], S.GREY, f"{oc['VAL_DEV_valid']:,}"),
                                            (oc["VAULT_FINAL_valid"], S.PURPLE, f"{oc['VAULT_FINAL_valid']:,}")]),
    (0.7, FT_SCALE, f"final test set, enlarged ({oc['VAULT_FINAL_valid']:,})",
     [(ps["n_aa7mer_sensitivity_ge_020_retained"], S.PURPLE, f"{ps['n_aa7mer_sensitivity_ge_020_retained']:,} kept by both filters"),
      (len(aa_only), S.MID_ORANGE, ""), (len(par_purged), HOT, f"{len(par_purged)}")]),
]
assert oc["total_nuclear_orfs"] - oc["valid_single_exon_total"] == 431
for y, scale, lab, segs in rows:
    x = 0
    axb.text(0, y + 0.36, lab, ha="left", va="bottom", fontsize=S.SMALL_FS, color=S.INK)
    for n, colr, txt in segs:
        w = n * scale
        axb.barh(y, w, left=x, height=0.5, color=colr, edgecolor="white", lw=0.6)
        if txt:
            axb.text(x + w / 2, y, txt, ha="center", va="center", fontsize=S.SMALL_FS - 0.3,
                     color=S.INK if colr == S.LIGHT_GREY else "white")
        x += w
axb.text(oc["total_nuclear_orfs"] + 60, 3.0, "excluded", ha="left", va="center", fontsize=S.SMALL_FS - 0.4,
         color=S.GREY)
x30 = ps["n_aa7mer_sensitivity_ge_020_retained"] * FT_SCALE + len(aa_only) * FT_SCALE / 2
axb.annotate(f"{len(aa_only)} 7-mer", xy=(x30, 0.45), xytext=(x30 - 250, 0.0), fontsize=S.SMALL_FS - 0.4,
             color=S.MID_ORANGE, ha="right", va="center",
             arrowprops=dict(arrowstyle="-", lw=0.5, color=S.MID_ORANGE))
axb.text(oc["valid_single_exon_total"] + 60, 0.7, "paralogs", ha="left", va="center", fontsize=S.SMALL_FS - 0.4,
         color=HOT)
axb.text(0, -0.55, f"{cs['n_total_families']:,} paralog families, {cs['n_multigene_families']} with ≥ 2 members "
                   f"(largest {cs['max_family_size']});\nthe validation holdout lost {len(val_purged)} paralogs",
         ha="left", va="center", fontsize=S.SMALL_FS - 0.4, color=S.DARK_GREY)
axb.set_xlim(0, 6008 * 1.13)
axb.set_ylim(-0.85, 3.55)
axb.axis("off")

# ================================================================= c: metagene
rs = np.array(pan["metagene_rel_start_nt"])
rt = np.array(pan["metagene_rel_stop_nt"])
ms = np.array(pan["metagene_start"]["WT1"], float)
mt = np.array(pan["metagene_stop"]["WT1"], float)
assert int(mt[list(rt).index(12)]) == 1837 and int(mt[list(rt).index(15)]) == 126
axc1 = place(3.62, 2.12, 1.58, 1.38)
axc2 = place(5.33, 2.12, 1.62, 1.38, sharey=axc1)
S.panel_label(axc1, "c", "Codon-resolved footprints (development set, WT1)", x=-0.36, y=1.10)
for ax, r, m, lab in ((axc1, rs, ms, "nt from start codon (A of AUG = 0)"),
                      (axc2, rt, mt, "nt from stop codon")):
    fr = np.mod(r, 3) == 0
    ax.bar(r[fr], m[fr] / 1e3, width=0.85, color=S.SLATE, lw=0, zorder=3)
    ax.bar(r[~fr], m[~fr] / 1e3, width=0.85, color="#b8c6d4", lw=0, zorder=3)
    ax.set_xlabel(lab, labelpad=1.5)
    S.clean(ax, "y")
axc1.set_ylabel("reads (thousands)", labelpad=2)
axc2.tick_params(labelleft=False)
axc1.set_xlim(-21, 40)
axc2.set_xlim(-41, 20)
axc1.set_ylim(0, 38)
axc1.annotate("+15: first ribosome\n(AUG in P-site)\n→ A-site offset +12", xy=(14.2, 33.6), xytext=(-19, 33.6),
              fontsize=S.SMALL_FS - 0.4, color=S.INK, ha="left", va="center",
              arrowprops=dict(arrowstyle="-|>", lw=0.6, color=S.INK, mutation_scale=6))
axc1.text(-19, 17, f"{FRAME0 * 100:.2f}% of\ngene-body reads\nin frame 0 (dark)", ha="left", va="center",
          fontsize=S.SMALL_FS - 0.4, color=S.SLATE)
axc2.annotate(f"A-site on stop: {cal['stop_at_asite_delta']:,}\nnext codon: {cal['stop_after_asite_delta']}",
              xy=(12.3, 2.6), xytext=(19.5, 35.5), fontsize=S.SMALL_FS - 0.4, color=S.INK, ha="right", va="top",
              arrowprops=dict(arrowstyle="-|>", lw=0.6, color=S.INK, mutation_scale=6, shrinkA=0,
                              relpos=(0.93, 0.0)))

# ================================================================= d: skew (cumulative share)
axd = place(0.42, 0.30, 3.05, 1.30)
S.panel_label(axd, "d", "Read-depth skew, before and after the weight cap", x=-0.12, y=1.04)
rank = np.arange(1, len(g_reads) + 1)


def cum(v):
    return np.cumsum(v[order]) / v.sum()


axd.plot(rank, cum(g_reads) * 100, color=HOT, lw=1.3, label="reads (binomial weight)", zorder=4)
lo, hi = cum(g_w["0.0761"]), cum(g_w["0.0945"])
axd.fill_between(rank, np.minimum(lo, hi) * 100, np.maximum(lo, hi) * 100, color=S.LIGHT_PURPLE, lw=0, zorder=2)
axd.plot(rank, cum(g_w[RHO_MID]) * 100, color=S.PURPLE, lw=1.3, label="capped weight", zorder=4)
axd.plot(rank, cum(g_sites) * 100, color=S.GREY, lw=1.0, ls=(0, (3, 1.6)), label="codon sites", zorder=3)
axd.axvline(50, color=S.DARK_GREY, lw=0.6, ls=":", zorder=1)
for v, colr, (tx, ty, ha) in ((share_reads, HOT, (60, share_reads * 100 - 1, "left")),
                              (share_w[RHO_MID], S.PURPLE, (42, 23, "right")),
                              (share_sites, S.GREY, (42, 15, "right"))):
    axd.plot(50, v * 100, "o", ms=3.2, color=colr, zorder=5)
    axd.text(tx, ty, f"{v * 100:.1f}%", ha=ha, va="center", fontsize=S.SMALL_FS, color=colr, fontweight="bold")
axd.text(56, 97, "top 50 genes", ha="left", va="top", fontsize=S.SMALL_FS - 0.3, color=S.DARK_GREY)
axd.set_xscale("log")
axd.set_xlim(1, len(g_reads))
axd.set_ylim(0, 100)
axd.set_xlabel(f"genes ranked by reads (1 … {len(g_reads):,}, log scale)", labelpad=1.5)
axd.set_ylabel("cumulative share (%)")
axd.legend(loc="upper left", frameon=False, fontsize=S.SMALL_FS, handlelength=1.8, borderaxespad=0.1)
S.clean(axd, "y")

# ================================================================= e: the cap
axe = place(4.0, 0.30, 2.62, 1.30)
S.panel_label(axe, "e", "Quasi-binomial weight cap per site", x=-0.15, y=1.04)
nn = np.logspace(0, np.log10(1.2e5), 300)
axe2 = axe.twinx()
edges = np.logspace(np.log10(20), np.log10(1.0e5), 34)
h, _ = np.histogram(site_vals, bins=edges, weights=site_cnt)
axe2.bar(edges[:-1], h, width=np.diff(edges), align="edge", color="#e4e4ea", edgecolor="white", lw=0.3, zorder=0)
axe2.set_yscale("log")
axe2.set_ylim(1, 4e6)
axe2.set_yticks([1e1, 1e3, 1e5])
axe2.set_yticklabels(["10", "10³", "10⁵"])
axe2.tick_params(axis="y", colors=S.GREY, labelsize=S.TICK_FS - 0.4)
axe2.set_ylabel("sites per depth bin", color=S.GREY, labelpad=1)
axe2.spines["right"].set_visible(True)
axe2.spines["right"].set_color(S.GREY)
axe2.spines["top"].set_visible(False)
axe.set_zorder(axe2.get_zorder() + 1)
axe.patch.set_visible(False)
axe.plot(nn, nn, color=HOT, lw=1.2, label="binomial: w = n")
wl = nn / (1 + rho_lo * (nn - 1))
wh = nn / (1 + rho_hi * (nn - 1))
axe.fill_between(nn, wh, wl, color=S.LIGHT_PURPLE, lw=0)
axe.plot(nn, nn / (1 + float(RHO_MID) * (nn - 1)), color=S.PURPLE, lw=1.3, label="capped: w = n / (1 + ρ(n−1))")
axe.text(9e4, 1 / rho_lo * 1.35, f"ceiling 1/ρ = {1 / rho_hi:.1f}–{1 / rho_lo:.1f}", fontsize=S.SMALL_FS - 0.2,
         color=S.PURPLE, va="bottom", ha="right")
axe.axvline(20, color=S.DARK_GREY, lw=0.5, ls=":")
axe.text(23, 1.15, "≥ 20 reads to enter", fontsize=S.SMALL_FS - 0.6, color=S.DARK_GREY, va="bottom")
axe.set_xscale("log")
axe.set_yscale("log")
axe.set_xlim(1, 1.2e5)
axe.set_ylim(0.8, 1.5e5)
axe.set_xlabel("reads at one codon site, n (log scale)", labelpad=1.5)
axe.set_ylabel("weight in the fit (log)")
axe.legend(loc="upper left", frameon=False, fontsize=S.SMALL_FS, handlelength=1.6, borderaxespad=0.1)
axe.spines["top"].set_visible(False)

S.save(fig, "fig6_data_panorama")
