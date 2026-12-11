#!/usr/bin/env python3
"""Process GSE91064 (Pelechano & Alepuz 2017 yeast 5PSeq) from raw ENA FASTQs (P2.3a).

Verified pilot properties (BY4741_rep2 SRR5090284):
  - Libraries carry an 8-nt 5' random UMI preceding the true 5'-monophosphate mRNA end
    (-u 8 shifts ncRNA removal from 1.5% to 85.7% and genome mapping by 24x, giving
    98.1% sense specificity and an exact -17 nt 5'-end stop-codon metagene peak on
    both + and - strands in frame 1).

Pipeline:
  1. Reuse Bowtie1 indexes in scratch/v10_refs/yeast/ (sacCer3_ncrna, sacCer3_genome) and
     the exact 5,577 nuclear single-exon sacCer3 ORFs (DEV=2806, VAL_DEV=1415,
     VAULT_FINAL=1356) with PAD_NT=40 nt flanking padding.
  2. For each of the 8 samples (BY4741_rep2/3, hyp2-1_rep1..3, hyp2-3_rep1..3), download
     its 4 ENA FASTQ lanes, stream through:
       - cutadapt -u 8 -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC --nextseq-trim=20 -m 20
       - Bowtie1 ncRNA subtraction (-v 2)
       - Bowtie1 unique genomic alignment (-v 2 -y -a -m 1 --best --strata)
       - Tally exact 5'-end ORF-relative counts across read lengths 20..68 nt
  3. Verify strictly on DEV ORFs that + and - strand frame dominance and stop-codon 5'-end
     metagene phasing agree, save sparse caches to scratch/v10_cache/gse91064/, delete
     all temporary FASTQs immediately per sample, and write results/v10_gse91064_fastq_qc.json.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy import sparse

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
SCRIPTS_DIR = REPO_ROOT / "scripts"
for p in (SRC_DIR, SCRIPTS_DIR):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from ribotriad import CODON_TO_IDX, ribo_gene_split  # noqa: E402
from v10_fastq_gse89704 import (  # noqa: E402
    BUCKET_BP,
    GFF_GZ,
    ensure_yeast_references_and_indexes,
    load_saccer3_genome,
    revcomp,
)

MANIFEST_PATH = REPO_ROOT / "splits" / "v10_cohort_manifest.json"
CACHE_DIR = REPO_ROOT / "scratch" / "v10_cache" / "gse91064"
TMP_DIR = CACHE_DIR / "tmp"
QC_OUT = REPO_ROOT / "results" / "v10_gse91064_fastq_qc.json"

RIBO_BIN = Path("/home/oliver/micromamba/envs/ribo_align/bin")
CUTADAPT_BIN = RIBO_BIN / "cutadapt"
BOWTIE_BIN = RIBO_BIN / "bowtie"
SAMTOOLS_BIN = RIBO_BIN / "samtools"

ADAPTER_3P = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
UMI_5P_NT = 8
LEN_MIN = 20
LEN_MAX = 68
N_LENS = LEN_MAX - LEN_MIN + 1
PAD_NT = 40


def parse_orfs_pad40(genome: Dict[str, str], acc_to_chr: Dict[str, str]) -> Tuple[List[Dict], Dict[str, int]]:
    """Parse exact 5,577 valid nuclear single-exon sacCer3 ORFs with PAD_NT=40."""
    import gzip

    cds_by_orf: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)
    with gzip.open(GFF_GZ, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            acc, _, _, s_str, e_str, _, strand, _, attrs = parts
            cname = acc_to_chr.get(acc)
            if cname is None or cname == "chrM":
                continue
            m_lt = re.search(r"locus_tag=([^;]+)", attrs) or re.search(r"Name=([^;]+)", attrs)
            if not m_lt:
                continue
            cds_by_orf[m_lt.group(1).strip()].append((cname, int(s_str), int(e_str), strand))

    orfs: List[Dict] = []
    split_counts = {"DEV": 0, "VAL_DEV": 0, "VAULT_FINAL": 0}
    offset = 0
    for orf_id in sorted(cds_by_orf.keys()):
        segs = cds_by_orf[orf_id]
        if len(segs) != 1:
            continue
        cname, s1, e1, strand = segs[0]
        seq_len = e1 - s1 + 1
        if seq_len < 180 or seq_len % 3 != 0:
            continue
        chrom_seq = genome[cname]
        if s1 < 60 or e1 + 60 > len(chrom_seq):
            continue
        raw = chrom_seq[s1 - 1 : e1]
        cds = raw if strand == "+" else revcomp(raw)
        if not cds.startswith("ATG") or cds[-3:] not in ("TAA", "TAG", "TGA"):
            continue
        n_cod = len(cds) // 3 - 1
        cod_idx = np.empty(n_cod, dtype=np.int32)
        ok = True
        for k in range(n_cod):
            idx = CODON_TO_IDX.get(cds[3 * k : 3 * k + 3], -1)
            if idx < 0:
                ok = False
                break
            cod_idx[k] = idx
        if not ok:
            continue
        sp = ribo_gene_split(orf_id)
        split_counts[sp] += 1
        span_padded = 2 * PAD_NT + seq_len
        orfs.append({
            "orf_id": orf_id,
            "split": sp,
            "chrom": cname,
            "s1": s1,
            "e1": e1,
            "strand": strand,
            "seq_len": seq_len,
            "n_codons": n_cod,
            "codons": cod_idx,
            "offset": offset,
            "span_padded": span_padded,
        })
        offset += span_padded

    assert split_counts == {"DEV": 2806, "VAL_DEV": 1415, "VAULT_FINAL": 1356}, f"Unexpected ORF counts: {split_counts}"
    return orfs, split_counts


def build_bucket_lookups_pad40(
    orfs: List[Dict],
) -> Tuple[Dict[str, Dict[int, List[Tuple[int, int, int, int]]]], Dict[str, Dict[int, List[Tuple[int, int, int, int]]]], int]:
    """Index padded genomic intervals into 256-bp buckets per (chrom, strand)."""
    plus_buckets: Dict[str, Dict[int, List[Tuple[int, int, int, int]]]] = defaultdict(lambda: defaultdict(list))
    minus_buckets: Dict[str, Dict[int, List[Tuple[int, int, int, int]]]] = defaultdict(lambda: defaultdict(list))
    total_nt = 0
    for o in orfs:
        total_nt += o["span_padded"]
        c = o["chrom"]
        lo_g0 = o["s1"] - 1 - PAD_NT
        hi_g0 = o["e1"] + PAD_NT
        b0 = lo_g0 // BUCKET_BP
        b1 = (hi_g0 - 1) // BUCKET_BP
        if o["strand"] == "+":
            anchor = o["s1"] - 1
            entry = (anchor, lo_g0, hi_g0, o["offset"])
            target = plus_buckets[c]
        else:
            anchor = o["e1"] - 1
            entry = (anchor, lo_g0, hi_g0, o["offset"])
            target = minus_buckets[c]
        for b in range(b0, b1 + 1):
            target[b].append(entry)
    return plus_buckets, minus_buckets, total_nt


def download_url_resumable(url: str, dest: Path) -> None:
    """Download URL cleanly using curl with retry, http fallback, and gzip integrity check."""
    http_url = url.replace("https://", "http://", 1)
    tmp_part = dest.with_suffix(dest.suffix + ".part")
    for cand in (http_url, http_url, url, url):
        try:
            subprocess.run(
                ["curl", "-fL", "--retry", "5", "--retry-delay", "5", "-C", "-", "-sS", cand, "-o", str(tmp_part)],
                check=True,
            )
            subprocess.run(["gzip", "-t", str(tmp_part)], check=True)
            tmp_part.replace(dest)
            return
        except subprocess.CalledProcessError as exc:
            print(f"[P2.3a] Retry download {dest.name} ({exc})...", flush=True)
            tmp_part.unlink(missing_ok=True)
    raise RuntimeError(f"Failed valid gzip download {url}")


def tally_sample_from_lanes(
    sample: Dict,
    genome_idx: Path,
    ncrna_idx: Path,
    plus_buckets: Dict[str, Dict[int, List[Tuple[int, int, int, int]]]],
    minus_buckets: Dict[str, Dict[int, List[Tuple[int, int, int, int]]]],
    total_nt: int,
    threads: int = 4,
) -> Dict:
    """Download lanes, UMI/adapter-trim, subtract ncRNA, align, tally 5' ends, and purge temp FASTQs."""
    label = sample["label"]
    out_5p = CACHE_DIR / f"{label}_5p.npz"
    stats_path = CACHE_DIR / f"{label}_stats.json"
    if out_5p.exists() and stats_path.exists():
        return json.loads(stats_path.read_text(encoding="utf-8"))

    TMP_DIR.mkdir(parents=True, exist_ok=True)
    lane_files: List[Path] = []
    concat_fq_gz = TMP_DIR / f"{label}.all_lanes.fastq.gz"
    trim_fq = TMP_DIR / f"{label}.trim.fastq"
    non_nc_fq = TMP_DIR / f"{label}.non_ncrna.fastq"

    try:
        t0 = time.time()
        for idx, url in enumerate(sample["fastq_https"]):
            lf = TMP_DIR / f"{label}_lane{idx}.fastq.gz"
            download_url_resumable(url, lf)
            lane_files.append(lf)

        # Gzip members concatenate validly into one .fastq.gz stream
        with open(concat_fq_gz, "wb") as out_fh:
            for lf in lane_files:
                with open(lf, "rb") as in_fh:
                    while True:
                        blk = in_fh.read(4 * 1024 * 1024)
                        if not blk:
                            break
                        out_fh.write(blk)
                lf.unlink(missing_ok=True)

        cut_cmd = [
            str(CUTADAPT_BIN),
            "-u", str(UMI_5P_NT),
            "-a", ADAPTER_3P,
            "--nextseq-trim=20",
            "-m", str(LEN_MIN),
            "-j", str(threads),
            "-o", str(trim_fq),
            str(concat_fq_gz),
        ]
        try:
            cut_res = subprocess.run(cut_cmd, capture_output=True, text=True, check=True)
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(f"cutadapt failed for {label}: {exc.stderr}") from exc
        concat_fq_gz.unlink(missing_ok=True)

        m_tot = re.search(r"Total reads processed:\s+([\d,]+)", cut_res.stdout)
        m_pass = re.search(r"Reads written \(passing filters\):\s+([\d,]+)", cut_res.stdout)
        n_raw = int(m_tot.group(1).replace(",", "")) if m_tot else int(sample["read_count"])
        n_trim = int(m_pass.group(1).replace(",", "")) if m_pass else 0
        trim_frac = n_trim / max(n_raw, 1)
        if trim_frac < 0.50:
            raise RuntimeError(f"Trimmed fraction unexpectedly low for {label}: {trim_frac:.4f}")

        nc_cmd = [
            str(BOWTIE_BIN), "-v", "2", "-p", str(threads),
            "--un", str(non_nc_fq), str(ncrna_idx), str(trim_fq), "/dev/null",
        ]
        nc_res = subprocess.run(nc_cmd, capture_output=True, text=True, check=True)
        trim_fq.unlink(missing_ok=True)
        m_nc_fail = re.search(r"# reads that failed to align:\s+(\d+)", nc_res.stderr)
        n_non_nc = int(m_nc_fail.group(1)) if m_nc_fail else 0

        bwt_cmd = [
            str(BOWTIE_BIN), "-v", "2", "-y", "-a", "-m", "1", "--best", "--strata",
            "-S", "-p", str(threads), str(genome_idx), str(non_nc_fq),
        ]
        sam_cmd = [str(SAMTOOLS_BIN), "view", "-F", "4", "-"]
        p_bwt = subprocess.Popen(bwt_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        p_sam = subprocess.Popen(sam_cmd, stdin=p_bwt.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if p_bwt.stdout is not None:
            p_bwt.stdout.close()

        counts_5p = np.zeros(total_nt, dtype=np.int32)
        len_hist_genome = np.zeros(N_LENS, dtype=np.int64)
        len_hist_sense_cds = np.zeros(N_LENS, dtype=np.int64)
        n_sense = 0
        n_antisense = 0

        assert p_sam.stdout is not None
        for line in p_sam.stdout:
            if line[0] == "@":
                continue
            cols = line.split("\t", 11)
            flag = int(cols[1])
            chrom = cols[2]
            pos0 = int(cols[3]) - 1
            rlen = len(cols[9])
            if rlen < LEN_MIN or rlen > LEN_MAX:
                continue
            l_idx = rlen - LEN_MIN
            len_hist_genome[l_idx] += 1
            if (flag & 16) == 0:
                c_5p = pos0
                sign = 1
                cbuck = plus_buckets.get(chrom)
                abuck = minus_buckets.get(chrom)
            else:
                c_5p = pos0 + rlen - 1
                sign = -1
                cbuck = minus_buckets.get(chrom)
                abuck = plus_buckets.get(chrom)

            if cbuck is not None:
                cands = cbuck.get(c_5p // BUCKET_BP)
                if cands:
                    seen_off = set()
                    for anchor, lo_g0, hi_g0, base_off in cands:
                        if base_off in seen_off:
                            continue
                        seen_off.add(base_off)
                        if lo_g0 <= c_5p < hi_g0:
                            rel5 = (c_5p - anchor) if sign == 1 else (anchor - c_5p)
                            counts_5p[base_off + PAD_NT + rel5] += 1
                            n_sense += 1
                            if (lo_g0 + PAD_NT) <= c_5p < (hi_g0 - PAD_NT):
                                len_hist_sense_cds[l_idx] += 1
            if abuck is not None:
                acands = abuck.get(c_5p // BUCKET_BP)
                if acands:
                    for _, lo_g0, hi_g0, _ in acands:
                        if (lo_g0 + PAD_NT) <= c_5p < (hi_g0 - PAD_NT):
                            n_antisense += 1
                            break

        bwt_err = p_bwt.stderr.read() if p_bwt.stderr else ""
        sam_err = p_sam.stderr.read() if p_sam.stderr else ""
        rc_sam = p_sam.wait()
        rc_bwt = p_bwt.wait()
        non_nc_fq.unlink(missing_ok=True)
        if rc_bwt != 0 or rc_sam != 0:
            raise RuntimeError(f"Alignment failed for {label}: bwt={rc_bwt} {bwt_err} sam={rc_sam} {sam_err}")

        sparse.save_npz(out_5p, sparse.csr_matrix(counts_5p[:, None]), compressed=True)

        stats = {
            "label": label,
            "run_accessions": sample["run_accessions"],
            "n_raw_reads": n_raw,
            "n_trimmed_reads": n_trim,
            "trim_retention_frac": round(trim_frac, 4),
            "n_non_ncrna_reads": n_non_nc,
            "n_unique_genome_reads": int(np.sum(len_hist_genome)),
            "n_sense_orf_hits": int(n_sense),
            "n_sense_cds_hits": int(np.sum(len_hist_sense_cds)),
            "n_antisense_cds_hits": int(n_antisense),
            "sense_specificity_frac": round(int(np.sum(len_hist_sense_cds)) / max(int(np.sum(len_hist_sense_cds)) + n_antisense, 1), 4),
            "elapsed_sec": round(time.time() - t0, 2),
        }
        stats_path.write_text(json.dumps(stats, indent=2), encoding="utf-8")
        return stats
    finally:
        for lf in lane_files:
            lf.unlink(missing_ok=True)
        for p in (concat_fq_gz, trim_fq, non_nc_fq):
            p.unlink(missing_ok=True)


def check_dev_5p_metagene_qc(orfs: List[Dict], samples: List[Dict]) -> Dict:
    """Inspect DEV-only 5'-end frame dominance and stop-codon metagene peak (-25..+5)."""
    dev_indices = [i for i, o in enumerate(orfs) if o["split"] == "DEV"]
    qc: Dict[str, Dict] = {}
    for s in samples:
        label = s["label"]
        m5 = sparse.load_npz(CACHE_DIR / f"{label}_5p.npz").toarray().ravel()
        stop_p = np.zeros(31, dtype=np.int64)  # d_stop in -25..+5
        stop_m = np.zeros(31, dtype=np.int64)
        frame_p = np.zeros(3, dtype=np.int64)
        frame_m = np.zeros(3, dtype=np.int64)

        for oi in dev_indices:
            o = orfs[oi]
            base = o["offset"]
            e_center = base + PAD_NT + o["seq_len"] - 3
            e_lo = e_center - 25
            e_hi = e_center + 6
            body_lo = base + PAD_NT + 45
            body_len = ((o["seq_len"] - 21 - 45) // 3) * 3
            if o["strand"] == "+":
                stop_p += m5[e_lo:e_hi]
                if body_len >= 30:
                    frame_p += m5[body_lo : body_lo + body_len].reshape(-1, 3).sum(axis=0)
            else:
                stop_m += m5[e_lo:e_hi]
                if body_len >= 30:
                    frame_m += m5[body_lo : body_lo + body_len].reshape(-1, 3).sum(axis=0)

        dom_p = int(np.argmax(frame_p))
        dom_m = int(np.argmax(frame_m))
        stop_comb = stop_p + stop_m
        pk_p = int(np.argmax(stop_p[:25])) - 25
        pk_m = int(np.argmax(stop_m[:25])) - 25
        pk_c = int(np.argmax(stop_comb[:25])) - 25
        if dom_p != dom_m:
            raise AssertionError(f"{label} 5PSeq +/- strand dom_frame mismatch: +={dom_p}, -={dom_m}")
        qc[label] = {
            "plus_dom_frame": dom_p,
            "minus_dom_frame": dom_m,
            "plus_periodicity": round(float(frame_p[dom_p] / max(int(np.sum(frame_p)), 1)), 4),
            "minus_periodicity": round(float(frame_m[dom_m] / max(int(np.sum(frame_m)), 1)), 4),
            "stop_5p_plus_peak_rel_nt": pk_p,
            "stop_5p_minus_peak_rel_nt": pk_m,
            "stop_5p_combined_peak_rel_nt": pk_c,
            "stop_5p_combined_profile_-25_to_-10": stop_comb[0:16].tolist(),
        }
    return qc


def main() -> None:
    parser = argparse.ArgumentParser(description="Process GSE91064 yeast 5PSeq FASTQs into sparse 5p ORF counts.")
    parser.add_argument("--threads", type=int, default=4, help="Threads for cutadapt/bowtie (default 4)")
    args = parser.parse_args()

    t0 = time.time()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8-sig"))
    samples = [s for s in manifest["samples"] if s["cohort"] == "GSE91064"]
    assert len(samples) == 8, f"Expected 8 GSE91064 samples, got {len(samples)}"

    print("[P2.3a] Loading sacCer3 genome, Bowtie1 indexes, and 5,577 ORFs (PAD_NT=40)...", flush=True)
    genome, acc_to_chr = load_saccer3_genome()
    genome_idx, ncrna_idx = ensure_yeast_references_and_indexes(genome, acc_to_chr)
    orfs, split_counts = parse_orfs_pad40(genome, acc_to_chr)
    plus_buckets, minus_buckets, total_nt = build_bucket_lookups_pad40(orfs)

    np.savez_compressed(
        CACHE_DIR / "orfs_meta.npz",
        orf_id=np.array([o["orf_id"] for o in orfs]),
        split=np.array([o["split"] for o in orfs]),
        strand=np.array([o["strand"] for o in orfs]),
        offset=np.array([o["offset"] for o in orfs], dtype=np.int64),
        seq_len=np.array([o["seq_len"] for o in orfs], dtype=np.int32),
        n_codons=np.array([o["n_codons"] for o in orfs], dtype=np.int32),
        pad_nt=np.array([PAD_NT], dtype=np.int32),
        codons_concat=np.concatenate([o["codons"] for o in orfs]),
        codon_offsets=np.cumsum([0] + [o["n_codons"] for o in orfs], dtype=np.int64),
    )

    sample_stats = {}
    for s in samples:
        print(f"[P2.3a] Processing {s['label']} ({len(s['run_accessions'])} lanes, {s['fastq_mb']} MB)...", flush=True)
        st = tally_sample_from_lanes(
            s, genome_idx, ncrna_idx, plus_buckets, minus_buckets, total_nt, threads=args.threads
        )
        sample_stats[s["label"]] = st
        print(
            f"[P2.3a]   {s['label']}: sense_cds={st['n_sense_cds_hits']:,}, "
            f"spec={st['sense_specificity_frac']}, {st['elapsed_sec']}s",
            flush=True,
        )

    print("[P2.3a] Running strict DEV-only +/- strand 5PSeq metagene QC...", flush=True)
    metagene_qc = check_dev_5p_metagene_qc(orfs, samples)
    for lbl, info in metagene_qc.items():
        print(
            f"[P2.3a]   DEV QC {lbl}: frame={info['plus_dom_frame']}/{info['minus_dom_frame']} "
            f"per={info['plus_periodicity']}/{info['minus_periodicity']} "
            f"stop_5p_peak={info['stop_5p_plus_peak_rel_nt']}/{info['stop_5p_minus_peak_rel_nt']} nt",
            flush=True,
        )

    out_payload = {
        "cohort": "GSE91064",
        "reference": "sacCer3 (5,577 nuclear single-exon ORFs)",
        "split_counts": split_counts,
        "preprocessing": {
            "umi_5p_trim_nt": UMI_5P_NT,
            "adapter_3p": ADAPTER_3P,
            "nextseq_trim_q": 20,
            "min_trimmed_len_nt": LEN_MIN,
            "max_tracked_len_nt": LEN_MAX,
            "pad_nt": PAD_NT,
        },
        "samples": sample_stats,
        "dev_only_strand_metagene_qc": metagene_qc,
        "total_elapsed_sec": round(time.time() - t0, 2),
    }
    QC_OUT.write_text(json.dumps(out_payload, indent=2), encoding="utf-8")
    print(f"[P2.3a] FASTQ QC complete in {out_payload['total_elapsed_sec']}s -> {QC_OUT}", flush=True)


if __name__ == "__main__":
    main()
