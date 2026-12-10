"""Extended Data Fig. 1 -- research and audit governance behind RiboTriad (procedural context for Methods 4.1).

Modelled on weft-repair/figures/edfig1_governance (docs/MANUSCRIPT_PROTOCOL.md section 1.4).
Not an empirical result. Every count is parsed from committed files, with assert checks:
  docs/audit/AUDIT_LOG_TRACK05_ARCHIVE.md   audit passes, verdicts, dates, audited commits, numbered steers
                                            (BLOCKING / WORDING), O.J.R. waivers, closed-claim figures
  results/v06_vault_final_confirmatory.json final-test gate ledger (scorecard), demoted MLP gate as written
  results/v06_val_dev_confirmatory.json     validation-holdout demoted MLP gate as written
Steer categories (square colours) are our own grouping of the auditor's steers (STEER_KIND below).
"""
from __future__ import annotations

import re

import matplotlib as mpl
import matplotlib.patches as mpatches
import numpy as np

import ribotriad_figstyle as S

S.setup_rc()
ARCH = (S.ROOT / "docs" / "audit" / "AUDIT_LOG_TRACK05_ARCHIVE.md").read_text(encoding="utf-8")
VF = S.load("v06_vault_final_confirmatory.json")
VD = S.load("v06_val_dev_confirmatory.json")

# ------------------------------------------------------------------ parse the audit archive
sections = re.split(r"^## Track 05 .*$", ARCH, flags=re.M)[1:]
heads = re.findall(r"^## Track 05 \(`05_weft_ribo`\) — (.+?) — (\d{4}-\d{2}-\d{2}) — Verdict: \*\*(.+?)\*\*", ARCH, flags=re.M)
assert len(sections) == len(heads) == 6, (len(sections), len(heads))
STEER_RE = re.compile(r"^(?:- )?\*\*(?:\[|`)(T05-S(\d+))(?:\]|`) (?:\[|`\[)(BLOCKING|WORDING)\]`?", re.M)
PASS_KEYS = ["A1·1", "A1·2", "A1·3", "A2", "PU", "A3"]
passes = []
for key, (name, date, verdict), body in zip(PASS_KEYS, heads, sections):
    steers = [(int(n), tag) for _, n, tag in STEER_RE.findall(body)]
    v = verdict.upper()
    kind = "nogo" if v.startswith("NO-GO") else "go"
    passes.append(dict(key=key, name=name, date=date, verdict=verdict, kind=kind, steers=steers))
all_steers = [s for p in passes for s in p["steers"]]
assert [n for n, _ in all_steers] == list(range(1, 36)), [n for n, _ in all_steers]
assert [len(p["steers"]) for p in passes] == [13, 7, 5, 4, 3, 3]
N_STEER = len(all_steers)
N_BLOCK = sum(t == "BLOCKING" for _, t in all_steers)
WAIVED = sorted({int(m) for m in re.findall(r"`T05-S(\d+)` `\[BLOCKING\]` \| [^|]*\| [^|]*\[WAIVED — O\.J\.R\.\]", ARCH)})
assert WAIVED == [4, 5, 6], WAIVED
assert [p["kind"] for p in passes] == ["nogo", "nogo", "go", "go", "go", "go"]

COMMIT_V03 = re.search(r"Audited:\*\* frozen `([0-9a-f]{7})` \(`v0\.3`\)", ARCH).group(1)
COMMIT_V05 = re.search(r"Audited:\*\* commit `([0-9a-f]{7})` \(`WEFT-Ribo v0\.5`\)", ARCH).group(1)
COMMIT_V06 = re.search(r"Audited:\*\* commit `([0-9a-f]{7})` \(`WEFT-Ribo v0\.6`\)", ARCH).group(1)
COMMIT_VD = re.search(r"`([0-9a-f]{7})` \(raw unseal output\)", ARCH).group(1)
COMMIT_VF = "350e7b1"
assert COMMIT_VF in sections[5]
VD_GATES = tuple(int(x) for x in re.search(r"\((\d+)/(\d+) gates under the pre-registration", ARCH).groups())
V03_LOSS = re.search(r"the `v0\.3` loss \((−[\d,]+\.\d+), 0/5\)", ARCH).group(1)
HARM_FOLDS = re.search(r"it has (\d/\d) in `B1→B2`", ARCH).group(1)
MLP_ALLOW = re.search(r"original parity bar allowed (−[\d.]+)", ARCH).group(1)

sc = VF["scorecard"]
VF_PASS, VF_N = sc["counts"]["joint_pass"], sc["counts"]["n_primary_gated"]
VF_SEC, VF_SEC_N = sc["counts"]["secondary_harm128_joint_pass"], sc["counts"]["secondary_harm128_total"]
assert (VF_PASS, VF_N, VF_SEC, VF_SEC_N) == (30, 30, 3, 3)
mlp_vd = VD["P1_pooled"]["subsets"][S.PRIM]["v06_vs_MLP_3seed"]
mlp_vf = VF["P1_pooled"]["subsets"][S.PRIM]["v06_vs_MLP_3seed"]
allow = float(MLP_ALLOW.replace("−", "-"))
# the demoted gate as originally written: dLL >= allowance and ci_hi > 0
for m in (mlp_vd, mlp_vf):
    assert not (m["dLL"] >= allow and m["ci95"][1] > 0)

# steer kind = our own grouping (square colour)
KIND = {
    "prereg": ("held-out data & pre-registration", "#1f6fb4"),
    "infer": ("statistical inference", "#6cb4e4"),
    "ctrl": ("controls, nulls & baselines", "#1b9e77"),
    "prov": ("provenance & reproducibility", "#e0a019"),
    "select": ("selective reporting", "#cc79a7"),
    "word": ("claim wording", "#8c8c8c"),
}
STEER_KIND = {1: "prov", 2: "infer", 3: "infer", 4: "ctrl", 5: "infer", 6: "infer", 7: "prereg", 8: "prereg",
              9: "word", 10: "word", 11: "word", 12: "select", 13: "word", 14: "ctrl", 15: "ctrl", 16: "prereg",
              17: "select", 18: "select", 19: "word", 20: "word", 21: "prereg", 22: "ctrl", 23: "word", 24: "word",
              25: "prov", 26: "prereg", 27: "select", 28: "word", 29: "prov", 30: "prereg", 31: "word", 32: "word",
              33: "word", 34: "word", 35: "word"}
assert sorted(STEER_KIND) == list(range(1, 36))

NOGO, GO = "#d95f02", S.INK
RED_X, ORANGE_X = "#c0392b", "#d98c1a"
fmt_day = lambda d: f"{int(d[8:])} Dec"  # noqa: E731

# ------------------------------------------------------------------ legend text
paras = [
    ("", (
        "How RiboTriad was built and checked, read left to right: open exploration on the development set only, with "
        "read-only audits by a separate AI model family that had to say GO before the validation holdout and then the final "
        "test set were each opened once. Procedural context for Methods 4.1 and Extended Data Note 1, not a result in its own right."
    )),
    ("a)", (
        "Arms. Lines above the rail are ideas pursued alongside the main model (dashed = exploratory). Red × = failed on data; "
        "orange × = claim withdrawn, demoted or narrowed after an audit; grey ring = dropped from scope. Labels hanging under the "
        "rail list further claims closed or qualified at that point."
    )),
    ("b)", (
        f"Audits. Circles 1–6 are the audit passes in order (1–3 before the validation run, 4 after it, 5 before the final test, 6 after it; orange = NO-GO, black = GO). The small squares under each circle are the auditor's "
        f"numbered requests ('steers', {N_STEER} in total, all parsed from the committed audit log). Square colour = the kind of "
        f"problem raised (our own grouping); filled = BLOCKING, the next step could not go ahead until it was fixed ({N_BLOCK} of "
        f"them); outline = WORDING, a change to how a result may be described; black dot = partly waived by O.J.R. "
        f"({len(WAIVED)}, all about the E. coli cohorts that were then excluded)."
    )),
    ("c)", (
        f"Tests and data tiers. Dots above each one-shot run are its pre-registered gates (filled = passed; small grey = secondary ablation checks). The "
        f"open red dot is the 3-seed neural-network parity gate, demoted to a reported comparison before the validation run; scored "
        f"as originally written it would have failed in both tiers ({S.fmt_signed(mlp_vd['dLL'])} and {S.fmt_signed(mlp_vf['dLL'])} "
        f"nats against an allowance of {MLP_ALLOW}). Padlocks = SHA256-locked pre-registration before a look. Lanes at the bottom "
        "show each data tier sealed (hatched), looked at once (white dot) and spent (black)."
    )),
]

fig, place = S.make_figure(4.95, paras,
                          title="Extended Data Fig. 1 | Development and audit chronology of RiboTriad.")
W = S.FULL_W
ax_w, ax_h = W - 0.12, 4.80
ax = place(0.06, 0.08, ax_w, ax_h)
UX = 100.0 / ax_w                       # data units per inch (x)
Y0, Y1 = -31.0, -31.0 + ax_h * UX       # equal aspect: 1 y-unit == 1 x-unit
ax.set_xlim(0, 100)
ax.set_ylim(Y0, Y1)
ax.axis("off")

# ------------------------------------------------------------------ column bands
COLS = [
    (0.0, 17.5, "DEVELOPMENT", "open climbing"),
    (17.5, 51.0, "AUDIT 1", "read-only review; GO needed to open the validation holdout"),
    (51.0, 65.0, "VALIDATION", "one locked look"),
    (65.0, 84.5, "FINAL TEST", "one look, then spent"),
    (84.5, 100.0, "PROMOTION", "repo & manuscript"),
]
for i, (a, b, t, sub) in enumerate(COLS):
    if i % 2 == 0:
        ax.add_patch(mpatches.Rectangle((a, Y0 + 0.5), b - a, Y1 - Y0 - 1.0, fc="#f1f1f3", ec="none", zorder=0))
    ax.text((a + b) / 2, Y1 - 1.2, t, ha="center", va="top", fontsize=S.LABEL_FS, fontweight="bold", color=S.INK)
    ax.text((a + b) / 2, Y1 - 3.6, sub, ha="center", va="top", fontsize=S.SMALL_FS - 0.4, color=S.DARK_GREY)

RAIL = 0.0
ax.plot([0.8, 99.2], [RAIL, RAIL], color=S.INK, lw=1.6, zorder=1, solid_capstyle="butt")
ax.annotate("", xy=(99.8, RAIL), xytext=(98.6, RAIL), arrowprops=dict(arrowstyle="-|>", color=S.INK, lw=1.2), zorder=1)


def box(x, label, sub="", fc="#fdf3dc", ec="#b8860b", tc=S.INK, w=5.2, h=4.2, bold=True, commit=""):
    ax.add_patch(mpatches.FancyBboxPatch((x - w / 2, RAIL - h / 2), w, h, boxstyle="round,pad=0.05,rounding_size=0.6",
                                         fc=fc, ec=ec, lw=0.9, zorder=4))
    if commit:
        ax.text(x, RAIL - h / 2 - 0.5, commit, ha="center", va="top", fontsize=S.SMALL_FS - 1.1, color=S.GREY,
                family="DejaVu Sans Mono", zorder=5)
    ax.text(x, RAIL + (0.75 if sub else 0), label, ha="center", va="center", fontsize=S.SMALL_FS - 0.3, color=tc,
            fontweight="bold" if bold else None, zorder=5)
    if sub:
        ax.text(x, RAIL - 0.95, sub, ha="center", va="center", fontsize=S.SMALL_FS - 1.1, color=tc, zorder=5)


def padlock(x, y):
    ax.add_patch(mpatches.Rectangle((x - 0.75, y - 0.6), 1.5, 1.2, fc=S.GOLD, ec="#9a6d00", lw=0.6, zorder=6))
    t = np.linspace(0, np.pi, 30)
    ax.plot(x + 0.5 * np.cos(t), y + 0.6 + 0.65 * np.sin(t), color="#9a6d00", lw=1.0, zorder=6)


def audit(x, p, label):
    col = NOGO if p["kind"] == "nogo" else GO
    ax.add_patch(mpatches.Circle((x, RAIL), 2.0, fc=col, ec="white", lw=1.0, zorder=5))
    ax.text(x, RAIL, label, ha="center", va="center", fontsize=S.SMALL_FS - 0.4, color="white", fontweight="bold", zorder=6)
    ax.text(x, RAIL + 2.6, fmt_day(p["date"]), ha="center", va="bottom", fontsize=S.SMALL_FS - 0.9, color=S.GREY,
            fontstyle="italic", zorder=6)
    # steer waffle
    st = p["steers"]
    ncol = 4 if len(st) > 6 else 3
    sq, gap = 1.25, 0.32
    w_tot = ncol * sq + (ncol - 1) * gap
    for k, (n, tag) in enumerate(st):
        r, c = divmod(k, ncol)
        x0 = x - w_tot / 2 + c * (sq + gap)
        y0 = RAIL - 3.3 - r * (sq + gap) - sq
        colr = KIND[STEER_KIND[n]][1]
        ax.add_patch(mpatches.Rectangle((x0, y0), sq, sq, fc=colr if tag == "BLOCKING" else "white", ec=colr,
                                        lw=0.9, zorder=5))
        if n in WAIVED:
            ax.add_patch(mpatches.Circle((x0 + sq / 2, y0 + sq / 2), 0.28, fc=S.INK, ec="none", zorder=6))
    return RAIL - 3.3 - ((len(st) - 1) // ncol + 1) * (sq + gap)


def ledger(x, n_pass, n_sec, n_fail, y=5.0, per_row=11):
    dots = ["p"] * n_pass + ["s"] * n_sec + ["f"] * n_fail
    d = 0.95
    rows = (len(dots) - 1) // per_row + 1
    for k, kind in enumerate(dots):
        r, c = divmod(k, per_row)
        xx = x - (per_row - 1) * d / 2 + c * d
        yy = y + (rows - 1 - r) * d
        if kind == "p":
            ax.add_patch(mpatches.Circle((xx, yy), 0.36, fc=S.INK, ec="none", zorder=6))
        elif kind == "s":
            ax.add_patch(mpatches.Circle((xx, yy), 0.26, fc=S.GREY, ec="none", zorder=6))
        else:
            ax.add_patch(mpatches.Circle((xx, yy), 0.34, fc="white", ec=RED_X, lw=1.0, zorder=6))
    return y + rows * d


# ------------------------------------------------------------------ rail nodes
X = dict(weft=3.6, v02=9.6, v03=15.0, p1=21.5, v05=28.0, p2=34.0, v06=40.5, p3=46.5, lockvd=49.5, vd=56.4, a2=63.0,
         lockvf=67.0, pu=70.5, vf=76.6, a3=82.6, repo=88.6, modec=95.2)
box(X["weft"], "WEFT", "ideas")
box(X["v02"], "v0.2", "engine")
box(X["v03"], "v0.3", "frozen", commit=COMMIT_V03)
padlock(X["v03"], RAIL + 3.4)
bot = {}
bot["p1"] = audit(X["p1"], passes[0], "1")
box(X["v05"], "v0.5", "dense pairs", w=6.2, commit=COMMIT_V05)
bot["p2"] = audit(X["p2"], passes[1], "2")
box(X["v06"], "v0.6", "double-triad", w=6.2, fc="#ece2f5", ec=S.PURPLE, commit=COMMIT_V06)
padlock(X["v06"], RAIL + 3.4)
bot["p3"] = audit(X["p3"], passes[2], "3")
padlock(X["lockvd"], RAIL + 3.4)
box(X["vd"], "validation", f"{VD_GATES[0]}/{VD_GATES[1]} gates", fc=S.INK, ec=S.INK, tc="white", w=7.0, commit=COMMIT_VD)
bot["a2"] = audit(X["a2"], passes[3], "4")
padlock(X["lockvf"], RAIL + 3.4)
bot["pu"] = audit(X["pu"], passes[4], "5")
box(X["vf"], "final test", f"{VF_PASS}/{VF_N} gates", fc=S.INK, ec=S.INK, tc="white", w=7.0, commit=COMMIT_VF)
bot["a3"] = audit(X["a3"], passes[5], "6")
box(X["repo"], "RiboTriad", "own repo", fc="#e3f3ec", ec=S.TEAL, w=6.2)
box(X["modec"], "Paper", "manuscript", fc="#e3f3ec", ec=S.TEAL, w=6.2)

# pre-registered test ledgers above the two one-shot runs
ledger(X["vd"], VD_GATES[0], 0, 1, per_row=11)
ledger(X["vf"], VF_PASS, VF_SEC, 1, per_row=12)

# ------------------------------------------------------------------ investigation arms (above the rail)


def arm(x0, x1, y, label, end, note="", dashed=True, col=S.GREY, note_dx=0.8, lab_x=None):
    t = np.linspace(0, 1, 30)
    xs = x0 + 2.2 * t
    ys = (RAIL + 2.1) + (y - RAIL - 2.1) * (3 * t ** 2 - 2 * t ** 3)
    ls = (0, (3, 2)) if dashed else "-"
    ax.plot(xs, ys, color=col, lw=1.1, ls=ls, zorder=2)
    ax.plot([x0 + 2.2, x1], [y, y], color=col, lw=1.1, ls=ls, zorder=2)
    ax.text(lab_x if lab_x is not None else x0 + 2.8, y + 0.55, label, ha="left", va="bottom",
            fontsize=S.SMALL_FS - 0.4, color=col if col != S.GREY else S.DARK_GREY, zorder=3)
    if end == "red":
        ax.plot(x1, y, marker="x", ms=5.5, mew=1.8, color=RED_X, zorder=4)
    elif end == "orange":
        ax.plot(x1, y, marker="x", ms=5.5, mew=1.8, color=ORANGE_X, zorder=4)
    elif end == "ring":
        ax.plot(x1, y, marker="o", ms=4.6, mfc="white", mec=S.GREY, mew=1.2, zorder=4)
    if note:
        ax.text(x1 + note_dx, y, note, ha="left", va="center", fontsize=S.SMALL_FS - 0.6,
                color=RED_X if end == "red" else (ORANGE_X if end == "orange" else S.GREY), zorder=4)


TOP = Y1 - 8.2
arm(X["v02"] - 1.9, X["p1"], TOP - 0.5, "E. coli cohorts & cross-kingdom transfer", "ring", "excluded from scope (S5)")
arm(X["v02"] - 0.6, X["p1"], TOP - 3.1, "Amari 2×2 'double dissociation'", "orange", "withdrawn (S6)")
arm(X["v02"] + 0.7, X["p2"], TOP - 5.7, "single-library p-values as evidence", "orange", "withdrawn; held-out ΔLL instead (S2)")
arm(X["v03"] - 1.0, X["v05"], TOP - 8.3, "sparse empirical-Bayes screening", "red",
    f"lost to dense all-pairs, {V03_LOSS} nats, 0/5 folds")
# harmonics: demoted at pass 3, then carried as a secondary ablation to the final test
arm(X["v05"], X["a3"], TOP - 10.9, "128 biophysical harmonics", None, "")
ax.plot(X["p3"] - 1.0, TOP - 10.9, marker="x", ms=5.5, mew=1.8, color=ORANGE_X, zorder=4)
ax.text(X["p3"] - 0.2, TOP - 10.4, f"demoted to secondary ({HARM_FOLDS} folds B1→B2)", ha="left", va="bottom",
        fontsize=S.SMALL_FS - 0.6, color=ORANGE_X)
ax.text(X["a3"] + 0.6, TOP - 10.9, f"+{VF['P1_pooled']['subsets'][S.PRIM]['Harm128Tri2_vs_Tri2']['dLL']:.2f} nats, "
        f"{VF_SEC}/{VF_SEC_N}", ha="left", va="center", fontsize=S.SMALL_FS - 0.6, color=S.DARK_GREY)
arm(X["v06"] - 1.0, X["lockvd"] + 0.6, TOP - 13.5, "3-seed neural parity gate", "orange",
    "demoted to a reported comparison before the validation run (S23, S27)", lab_x=X["v06"] + 1.8)

# ------------------------------------------------------------------ closed-claim comb (below the waffles)
COMB_Y = min(bot.values()) - 1.0
ax.plot([18.5, 86.0], [COMB_Y, COMB_Y], color=S.LIGHT_GREY, lw=0.8, zorder=1)
comb = [
    (X["p1"] - 0.9, "orange", "'cancels every bias'"),
    (X["p1"] + 0.9, "orange", "non-commutativity"),
    (X["p2"] - 0.9, "orange", "uncapped O3 test"),
    (X["p2"] + 0.9, "orange", "calibration 'oracle'"),
    (X["p3"], "orange", "'beats the MLP'"),
    (X["a2"], "orange", "O2 concordance"),
    (X["a3"] - 1.3, "orange", "O2 Spearman < null"),
    (X["a3"], "orange", "MLP leads pooled"),
    (X["a3"] + 1.3, "ring", "E. coli, Amari"),
]
for x, kind, lab in comb:
    if kind == "ring":
        ax.plot(x, COMB_Y, marker="o", ms=3.8, mfc="white", mec=S.GREY, mew=1.0, zorder=3)
    else:
        ax.plot(x, COMB_Y, marker="x", ms=4.2, mew=1.4, color=ORANGE_X if kind == "orange" else RED_X, zorder=3)
    ax.text(x, COMB_Y - 0.9, lab, rotation=90, ha="center", va="top", fontsize=S.SMALL_FS - 0.9,
            color=ORANGE_X if kind == "orange" else S.GREY)

# panel letters keyed to the legend: a) arms, b) audits, c) tests and data tiers
for letter, yy in (("a", TOP + 0.4), ("b", RAIL - 4.2), ("c", Y0 + 10.6)):
    ax.text(0.5, yy, letter, ha="left", va="center", fontsize=10, fontweight="bold", color=S.INK, zorder=8)

# ------------------------------------------------------------------ data-tier seal lanes
LANE_Y = Y0 + 7.6
lh, lg = 1.25, 0.55
lanes = [
    ("development set · open throughout", None),
    ("validation holdout · sealed", X["vd"]),
    ("final test set · sealed", X["vf"]),
]
for i, (lab, xlook) in enumerate(lanes):
    y = LANE_Y - i * (lh + lg)
    if xlook is None:
        ax.add_patch(mpatches.Rectangle((1.0, y), 98.0, lh, fc="#dcdce0", ec="none", zorder=2))
    else:
        ax.add_patch(mpatches.Rectangle((1.0, y), xlook - 1.0, lh, fc="white", ec=S.GREY, lw=0.5, hatch="//////",
                                        zorder=2))
        ax.add_patch(mpatches.Rectangle((xlook, y), 99.0 - xlook, lh, fc=S.INK, ec="none", zorder=2))
        ax.add_patch(mpatches.Circle((xlook, y + lh / 2), 0.85, fc="white", ec=S.INK, lw=0.8, zorder=4))
        ax.text(xlook + 1.4, y + lh / 2, "looked at once, then spent", ha="left", va="center",
                fontsize=S.SMALL_FS - 1.0, color="white", zorder=4)
    ax.text(1.6, y + lh / 2, lab, ha="left", va="center", fontsize=S.SMALL_FS - 1.0, color=S.INK, zorder=4,
            bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.9) if xlook else None)

# ------------------------------------------------------------------ key (measured text widths, two rows)
from matplotlib.font_manager import FontProperties  # noqa: E402
_kp = FontProperties(family="DejaVu Sans", size=S.SMALL_FS - 0.8)
tw = lambda t: S._text_width_pt(t, _kp) / 72.0 * UX  # noqa: E731


def key_row(y, title, items):
    kx = 1.0
    ax.text(kx, y, title, ha="left", va="center", fontsize=S.SMALL_FS - 0.8, fontweight="bold")
    kx += 10.0
    for lab, draw in items:
        draw(kx + 0.55, y)
        ax.text(kx + 1.5, y, lab, ha="left", va="center", fontsize=S.SMALL_FS - 0.8)
        kx += 1.5 + tw(lab) + 1.3
    assert kx < 100.5, (title, kx)


def sqr(colr, filled=True):
    return lambda x, y: ax.add_patch(mpatches.Rectangle((x - 0.55, y - 0.55), 1.1, 1.1, fc=colr if filled else "white",
                                                        ec=colr, lw=0.9, zorder=5))


def circ(colr, r=0.7, fc=None, lw=0.9):
    return lambda x, y: ax.add_patch(mpatches.Circle((x, y), r, fc=fc or colr, ec=colr, lw=lw, zorder=5))


def xmark(colr):
    return lambda x, y: ax.plot(x, y, marker="x", ms=4.4, mew=1.5, color=colr, zorder=5)


key_row(Y0 + 2.5, "Steer kind:", [(KIND[k][0], sqr(KIND[k][1])) for k in ["prereg", "infer", "ctrl", "prov", "select", "word"]])
key_row(Y0 + 0.7, "Tags & marks:", [
    ("BLOCKING", sqr(S.GREY)), ("WORDING", sqr(S.GREY, False)), ("partly waived", lambda x, y: (sqr(S.GREY, False)(x, y),
                                                                                      circ(S.INK, 0.26)(x, y))),
    ("NO-GO", circ(NOGO)), ("GO", circ(GO)), ("failed on data", xmark(RED_X)), ("withdrawn / demoted", xmark(ORANGE_X)),
    ("dropped", circ(S.GREY, 0.55, fc="white", lw=1.1)), ("gate passed / failed", lambda x, y: (
        circ(S.INK, 0.36)(x - 0.75, y), circ(RED_X, 0.34, fc="white")(x + 0.15, y))),
])

S.save(fig, "edfig1_governance")
