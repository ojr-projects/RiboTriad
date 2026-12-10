#!/usr/bin/env python3
"""Derive the development-set footprint summary behind Fig. 6 (data panorama).

Development-set exploratory only (T05-S35). Footprints are read for the 2,806
development-set ORFs and nothing else: the wig reader keeps a value only if its
coordinate lies inside a development-set ORF window (+/- 61 nt flank). Values at
validation-holdout or final-test coordinates are skipped without being stored.
Genome-wide ORF coordinates for the 5,577 valid ORFs come from the sacCer3
annotation alone (no footprint counts), as in splits/yeast_paralog_clusters.json.

The frozen v0.1 functions (scripts/ribo_v01_gateB_yeast_dev.py) are reused by
import, read-only, so the A-site calibration and site extraction are exactly the
committed ones. Parity with results/v01_ribo_gateB_yeast_dev.json is asserted
(frame totals, stop-codon cliff, 173,239 sites, 1,983 genes, top-50 share).

Inputs (git-ignored raw data, read-only): scratch/data/GSE89704_RAW.tar,
scratch/data/sacCer3.fna.gz, scratch/data/sacCer3.gff.gz.
Output: figures/data/dev_footprint_panorama.json (small, committed).

Run: PYTHONDONTWRITEBYTECODE=1 python scripts/derive_dev_footprint_panorama.py
"""
from __future__ import annotations

import gzip
import json
import re
import sys
import tarfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ribo_v01_gateB_yeast_dev as v01  # noqa: E402  (frozen; functions reused read-only)

DATA = ROOT / "scratch" / "data"
v01.FASTA_GZ = DATA / "sacCer3.fna.gz"   # module globals only; the frozen file is not edited
v01.GFF_GZ = DATA / "sacCer3.gff.gz"
TAR = DATA / "GSE89704_RAW.tar"
OUT = ROOT / "figures" / "data" / "dev_footprint_panorama.json"

LIBS = {
    "WT1": ("GSM2387084_WT1HS_plus.wig.gz", "GSM2387084_WT1HS_minus.wig.gz"),
    "WT2": ("GSM2532891_WT2HS_plus.wig.gz", "GSM2532891_WT2HS_minus.wig.gz"),
    "d1": ("GSM2387085_eIF5Ad1HS_plus.wig.gz", "GSM2387085_eIF5Ad1HS_minus.wig.gz"),
    "d2": ("GSM2532892_eIF5Ad2HS_plus.wig.gz", "GSM2532892_eIF5Ad2HS_minus.wig.gz"),
}
FLANK = 61
RHOS = [0.0761, 0.0789, 0.0945]  # development-set rho-hat range (v0.2 CV folds .. batch-stratified scan)


def dev_masks(dev_orfs, chrom_lens):
    m = {c: np.zeros(n, dtype=bool) for c, n in chrom_lens.items()}
    for o in dev_orfs:
        m[o["chrom"]][max(o["s1"] - 1 - FLANK, 0): o["e1"] + FLANK] = True
    return m


def load_wig_dev_only(tf, member, chrom_lens, mask):
    """Like v01.load_wig_integer_counts, but stores values at development-set coordinates only.

    The RPM quantum is the smallest positive value seen inside the development-set
    windows; it is asserted equal to the committed genome-wide quantum below."""
    arrs = {c: np.zeros(n, dtype=np.float32) for c, n in chrom_lens.items()}  # float32 as in v01
    cur = None
    cm = None
    pos = 0
    q = float("inf")
    with gzip.open(tf.extractfile(tf.getmember(member)), "rt", encoding="utf-8") as fh:
        for line in fh:
            if line[0] == "t":
                continue
            if line[0] == "f":
                c = re.search(r"chrom=(\S+)", line).group(1)
                pos = int(re.search(r"start=(\d+)", line).group(1)) - 1
                cur, cm = (arrs[c], mask[c]) if c in arrs else (None, None)
                continue
            if cur is not None:
                if pos < len(cur) and cm[pos]:
                    v = float(line)
                    if v > 0.0:
                        cur[pos] = v
                        if v < q:
                            q = v
                pos += 1
    return {c: np.rint(a / q).astype(np.int32) for c, a in arrs.items()}, q


def all_valid_orf_coords(acc_to_chr, ids):
    coords = {}
    with gzip.open(v01.GFF_GZ, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "CDS":
                continue
            c = acc_to_chr.get(p[0])
            m = re.search(r"locus_tag=([^;]+)", p[8]) or re.search(r"Name=([^;]+)", p[8])
            if c is None or c == "chrM" or not m:
                continue
            oid = m.group(1).strip()
            if oid in ids:
                assert oid not in coords, f"{oid} is not single-exon"
                coords[oid] = (c, int(p[3]), int(p[4]), p[6])
    assert set(coords) == ids, len(ids - set(coords))
    return coords


def main() -> None:
    ref = json.loads((ROOT / "results" / "v01_ribo_gateB_yeast_dev.json").read_text())
    clus = json.loads((ROOT / "splits" / "yeast_paralog_clusters.json").read_text())

    genome, acc_to_chr = v01.load_saccer3_genome()
    chrom_lens = {k: len(v) for k, v in genome.items()}
    dev_orfs, counts = v01.load_dev_single_exon_orfs(genome, acc_to_chr)
    assert counts == ref["orf_counts"], counts
    dev_ids = {o["orf_id"] for o in dev_orfs}
    assert dev_ids == {k for k, v in clus["orfs"].items() if v["split"] == "DEV"}
    mask = dev_masks(dev_orfs, chrom_lens)

    lib = {}
    with tarfile.open(TAR, "r") as tf:
        for key, (fp, fm) in LIBS.items():
            p, qp = load_wig_dev_only(tf, fp, chrom_lens, mask)
            m, qm = load_wig_dev_only(tf, fm, chrom_lens, mask)
            for q, side in ((qp, "plus"), (qm, "minus")):
                assert round(q, 6) == ref["rpm_quanta"][key][f"{side}_rpm_quantum"], (key, side, q)
            lib[key] = (p, m)
            print(f"  {key}: quanta ok", flush=True)

    # --- frozen A-site calibration on the development-set metagene (WT1) ---------
    cal = v01.calibrate_asite_offset(dev_orfs, lib["WT1"][0], lib["WT1"][1])
    assert cal == ref["asite_calibration"], cal
    # metagene arrays (same windows as the frozen calibration), all four libraries
    start = {k: np.zeros(60) for k in LIBS}
    stop = {k: np.zeros(60) for k in LIBS}
    for k, (pc, mc) in lib.items():
        for o in dev_orfs:
            if o["strand"] == "+":
                a = pc[o["chrom"]]; s0 = o["s1"] - 1; e0 = o["e1"] - 3
                start[k] += a[s0 - 20: s0 + 40]; stop[k] += a[e0 - 40: e0 + 20]
            else:
                a = mc[o["chrom"]]; s0 = o["e1"] - 1; e0 = o["s1"] + 1
                start[k] += a[s0 + 20: s0 - 40: -1]; stop[k] += a[e0 + 40: e0 - 20: -1]
    # codon-level frame check over the gene body (frozen definition, WT1)
    ds = v01.extract_codon_window_dataset(dev_orfs, lib, cal["calibrated_asite_delta_nt"], min_tot_reads=20)
    assert len(ds["X"]) == ref["n_dev_sites"] and ds["n_genes"] == ref["n_dev_genes"]
    assert ds["top50_gene_read_share"] == ref["top50_gene_read_share"]

    n = ds["n_tot"]
    gid = ds["gene_id"]
    g_reads = np.bincount(gid, weights=n, minlength=ds["n_genes"])
    g_sites = np.bincount(gid, minlength=ds["n_genes"])
    w_by_rho = {f"{r:.4f}": np.bincount(gid, weights=n / (1.0 + r * (n - 1.0)), minlength=ds["n_genes"]).round(4).tolist()
                for r in RHOS}
    uniq, cnt = np.unique(n.astype(np.int64), return_counts=True)

    # genome-wide coordinates of every valid ORF (annotation only)
    coords = all_valid_orf_coords(acc_to_chr, set(clus["orfs"]))
    chroms = [f"chr{r}" for r in ["I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X", "XI", "XII",
                                  "XIII", "XIV", "XV", "XVI"]]
    out = {
        "provenance": "development-set exploratory (T05-S35); derived by scripts/derive_dev_footprint_panorama.py; "
                      "footprints read only inside development-set ORF windows; parity-asserted against "
                      "results/v01_ribo_gateB_yeast_dev.json",
        "asite_calibration": cal,
        "metagene_rel_start_nt": list(range(-20, 40)),
        "metagene_rel_stop_nt": list(range(-40, 20)),
        "metagene_start": {k: v.astype(int).tolist() for k, v in start.items()},
        "metagene_stop": {k: v.astype(int).tolist() for k, v in stop.items()},
        "n_dev_sites": int(len(ds["X"])),
        "n_dev_genes": int(ds["n_genes"]),
        "top50_gene_read_share": ds["top50_gene_read_share"],
        "gene_orf": ds["orf_names"],
        "gene_reads": g_reads.astype(int).tolist(),
        "gene_sites": g_sites.astype(int).tolist(),
        "rhos": RHOS,
        "gene_capped_weight": w_by_rho,
        "site_reads_values": uniq.tolist(),
        "site_reads_counts": cnt.tolist(),
        "chrom_order": chroms,
        "chrom_len": {c: chrom_lens[c] for c in chroms},
        "orf_coords": {k: [c, s, e] for k, (c, s, e, _) in sorted(coords.items())},
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, separators=(",", ":"), sort_keys=True) + "\n", encoding="utf-8")
    print(f"wrote {OUT.relative_to(ROOT)} ({OUT.stat().st_size / 1e3:.0f} kB)")


if __name__ == "__main__":
    main()
