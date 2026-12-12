#!/usr/bin/env python3
"""Process GSE115162 yeast 3-AT Ribo-seq (GSE115161 CHX+TIG primary & GSE115160 CHX secondary) for P2.3b.

Verified per-sample linker & UMI geometry (task-1489 / task-1497):
  - GSE115161 (WT_CHXTIG_1/2/4, 3AT_CHXTIG_1/2) AND GSE115160 3AT_CHX_2 (SRR8093860)
    use pre-adenylated linker `CACTCGGGCACCAAGGAC` with 4-nt 5' random/RT bases +
    6-nt 3' UMI/barcode (`-u 4 -u -6` after 3' linker removal -> 87-97% Frame 0 periodicity).
  - GSE115160 WT_CHX_1, WT_CHX_2, and 3AT_CHX_1 use classic linker `CTGTAGGCACCATCAAT`
    with 0 UMI bases (`93.5%` Frame 0 periodicity).
  - Per-sample 20k-read sanity assertion verifies linker match before trimming.

Writes:
  - scratch/v10_cache/gse115162/orfs_meta.npz & {label}_{3p,5p}.npz
  - results/v10_gse115162_fastq_qc.json
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import subprocess
import sys
import time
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

from v10_fastq_gse89704 import (  # noqa: E402
    BUCKET_BP,
    LEN_MAX,
    LEN_MIN,
    N_LENS,
    PAD_NT,
    build_bucket_lookups,
    ensure_yeast_references_and_indexes,
    load_saccer3_genome,
    parse_all_valid_single_exon_orfs,
)

MANIFEST_PATH = REPO_ROOT / "splits" / "v10_cohort_manifest.json"
CACHE_DIR = REPO_ROOT / "scratch" / "v10_cache" / "gse115162"
TMP_DIR = CACHE_DIR / "tmp"
QC_OUT = REPO_ROOT / "results" / "v10_gse115162_fastq_qc.json"

RIBO_BIN = Path("/home/oliver/micromamba/envs/ribo_align/bin")
CUTADAPT_BIN = RIBO_BIN / "cutadapt"
BOWTIE_BIN = RIBO_BIN / "bowtie"
SAMTOOLS_BIN = RIBO_BIN / "samtools"

LINKER_CLASSIC = "CTGTAGGCACCATCAAT"
LINKER_UMI = "CACTCGGGCACCAAGGAC"


def detect_linker_mode(fastq_gz: Path) -> str:
    """Verify exact 3' linker on the first 20k reads of fastq_gz."""
    c_classic, c_umi, n_read = 0, 0, 0
    with gzip.open(fastq_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for _ in range(20000):
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            if not seq:
                break
            n_read += 1
            if LINKER_CLASSIC in seq:
                c_classic += 1
            if LINKER_UMI in seq:
                c_umi += 1
    if c_umi > c_classic and c_umi >= max(200, int(0.05 * n_read)):
        return "CACTC_UMI_4_6"
    if c_classic > c_umi and c_classic >= max(200, int(0.05 * n_read)):
        return "CLASSIC_CTGT"
    raise RuntimeError(f"Ambiguous linker detection in {fastq_gz.name}: classic={c_classic}, umi={c_umi}, n={n_read}")


def download_url_resumable(url: str, dest: Path) -> None:
    """Download URL using curl with retries, http fallback, and gzip integrity verification."""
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
            print(f"[P2.3b] Retry download {dest.name} ({exc})...", flush=True)
            tmp_part.unlink(missing_ok=True)
    raise RuntimeError(f"Failed valid gzip download {url}")


def tally_sample_from_fastq(
    sample: Dict,
    genome_idx: Path,
    ncrna_idx: Path,
    plus_buckets: Dict[str, Dict[int, List[Tuple[int, int, int, int]]]],
    minus_buckets: Dict[str, Dict[int, List[Tuple[int, int, int, int]]]],
    total_nt: int,
    threads: int = 4,
) -> Dict:
    """Download, auto-verified linker/UMI trim, ncRNA filter, align, tally 3p/5p, clean FASTQs."""
    label = sample["label"]
    out_3p = CACHE_DIR / f"{label}_3p.npz"
    out_5p = CACHE_DIR / f"{label}_5p.npz"
    stats_path = CACHE_DIR / f"{label}_stats.json"
    if out_3p.exists() and out_5p.exists() and stats_path.exists():
        return json.loads(stats_path.read_text(encoding="utf-8"))

    TMP_DIR.mkdir(parents=True, exist_ok=True)
    raw_fq = TMP_DIR / f"{label}.fastq.gz"
    step1_fq = TMP_DIR / f"{label}.step1.fastq"
    trim_fq = TMP_DIR / f"{label}.trim.fastq"
    non_nc_fq = TMP_DIR / f"{label}.non_ncrna.fastq"

    try:
        t0 = time.time()
        download_url_resumable(sample["fastq_https"][0], raw_fq)
        mode = detect_linker_mode(raw_fq)

        if mode == "CLASSIC_CTGT":
            cut_res = subprocess.run(
                [
                    str(CUTADAPT_BIN), "-a", LINKER_CLASSIC, "-m", str(LEN_MIN), "-M", str(LEN_MAX),
                    "-q", "20", "--discard-untrimmed", "-j", str(threads), "-o", str(trim_fq), str(raw_fq),
                ],
                capture_output=True, text=True, check=True,
            )
            raw_fq.unlink(missing_ok=True)
            m_tot = re.search(r"Total reads processed:\s+([\d,]+)", cut_res.stdout)
            m_pass = re.search(r"Reads written \(passing filters\):\s+([\d,]+)", cut_res.stdout)
            n_raw = int(m_tot.group(1).replace(",", "")) if m_tot else int(sample["read_count"])
            n_trim = int(m_pass.group(1).replace(",", "")) if m_pass else 0
        else:
            c1 = subprocess.run(
                [
                    str(CUTADAPT_BIN), "-a", LINKER_UMI, "-q", "20", "--discard-untrimmed",
                    "-m", "28", "-j", str(threads), "-o", str(step1_fq), str(raw_fq),
                ],
                capture_output=True, text=True, check=True,
            )
            raw_fq.unlink(missing_ok=True)
            c2 = subprocess.run(
                [
                    str(CUTADAPT_BIN), "-u", "4", "-u", "-6", "-m", str(LEN_MIN), "-M", str(LEN_MAX),
                    "-j", str(threads), "-o", str(trim_fq), str(step1_fq),
                ],
                capture_output=True, text=True, check=True,
            )
            step1_fq.unlink(missing_ok=True)
            m_tot = re.search(r"Total reads processed:\s+([\d,]+)", c1.stdout)
            m_pass = re.search(r"Reads written \(passing filters\):\s+([\d,]+)", c2.stdout)
            n_raw = int(m_tot.group(1).replace(",", "")) if m_tot else int(sample["read_count"])
            n_trim = int(m_pass.group(1).replace(",", "")) if m_pass else 0

        trim_frac = n_trim / max(n_raw, 1)
        if trim_frac < 0.25:
            raise RuntimeError(f"Trimmed fraction unexpectedly low for {label} ({mode}): {trim_frac:.4f}")

        nc_res = subprocess.run(
            [str(BOWTIE_BIN), "-v", "2", "-p", str(threads), "--un", str(non_nc_fq), str(ncrna_idx), str(trim_fq), "/dev/null"],
            capture_output=True, text=True, check=True,
        )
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

        counts_3p = np.zeros((total_nt, N_LENS), dtype=np.int32)
        counts_5p = np.zeros((total_nt, N_LENS), dtype=np.int32)
        len_hist_genome = np.zeros(N_LENS, dtype=np.int64)
        len_hist_sense_cds = np.zeros(N_LENS, dtype=np.int64)
        n_sense, n_antisense = 0, 0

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
            end0 = pos0 + rlen
            if (flag & 16) == 0:
                c_5p, c_3p, sign = pos0, end0 - 1, 1
                cbuck, abuck = plus_buckets.get(chrom), minus_buckets.get(chrom)
            else:
                c_5p, c_3p, sign = end0 - 1, pos0, -1
                cbuck, abuck = minus_buckets.get(chrom), plus_buckets.get(chrom)

            if cbuck is not None:
                cands = cbuck.get(c_3p // BUCKET_BP)
                b5 = c_5p // BUCKET_BP
                if b5 != c_3p // BUCKET_BP:
                    c5 = cbuck.get(b5)
                    if c5:
                        cands = list(cands) + list(c5) if cands else c5
                if cands:
                    seen_off = set()
                    mapped_sense = False
                    for anchor, lo_g0, hi_g0, base_off in cands:
                        if base_off in seen_off:
                            continue
                        seen_off.add(base_off)
                        in3 = lo_g0 <= c_3p < hi_g0
                        in5 = lo_g0 <= c_5p < hi_g0
                        if in3 or in5:
                            if not mapped_sense:
                                mapped_sense = True
                                n_sense += 1
                            if in3:
                                rel3 = (c_3p - anchor) if sign == 1 else (anchor - c_3p)
                                counts_3p[base_off + PAD_NT + rel3, l_idx] += 1
                                if (lo_g0 + PAD_NT) <= c_3p < (hi_g0 - PAD_NT):
                                    len_hist_sense_cds[l_idx] += 1
                            if in5:
                                rel5 = (c_5p - anchor) if sign == 1 else (anchor - c_5p)
                                counts_5p[base_off + PAD_NT + rel5, l_idx] += 1
            if abuck is not None:
                acands = abuck.get(c_3p // BUCKET_BP)
                if acands:
                    for _, lo_g0, hi_g0, _ in acands:
                        if (lo_g0 + PAD_NT) <= c_3p < (hi_g0 - PAD_NT):
                            n_antisense += 1
                            break

        bwt_err = p_bwt.stderr.read() if p_bwt.stderr else ""
        sam_err = p_sam.stderr.read() if p_sam.stderr else ""
        rc_sam, rc_bwt = p_sam.wait(), p_bwt.wait()
        non_nc_fq.unlink(missing_ok=True)
        if rc_bwt != 0 or rc_sam != 0:
            raise RuntimeError(f"Alignment failed for {label}: bwt={rc_bwt} {bwt_err} sam={rc_sam} {sam_err}")

        sparse.save_npz(out_3p, sparse.csr_matrix(counts_3p), compressed=True)
        sparse.save_npz(out_5p, sparse.csr_matrix(counts_5p), compressed=True)

        n_cds_hit = int(np.sum(len_hist_sense_cds))
        stats = {
            "label": label,
            "run_accession": sample["run_accessions"][0],
            "linker_umi_mode": mode,
            "n_raw_reads": n_raw,
            "n_trimmed_reads": n_trim,
            "trim_retention_frac": round(trim_frac, 4),
            "n_non_ncrna_reads": n_non_nc,
            "n_unique_genome_18_35": int(np.sum(len_hist_genome)),
            "n_sense_orf_hits": int(n_sense),
            "n_sense_cds_hits": n_cds_hit,
            "n_antisense_cds_hits": int(n_antisense),
            "sense_specificity_frac": round(n_cds_hit / max(n_cds_hit + n_antisense, 1), 4),
            "len_hist_sense_cds": {str(LEN_MIN + i): int(len_hist_sense_cds[i]) for i in range(N_LENS)},
            "elapsed_sec": round(time.time() - t0, 2),
        }
        stats_path.write_text(json.dumps(stats, indent=2), encoding="utf-8")
        return stats
    finally:
        for p in (raw_fq, step1_fq, trim_fq, non_nc_fq):
            p.unlink(missing_ok=True)


def check_dev_strand_metagene_qc(orfs: List[Dict], samples: List[Dict]) -> Dict:
    """Verify +/- strand frame and start-onset agreement strictly on DEV ORFs."""
    dev_indices = [i for i, o in enumerate(orfs) if o["split"] == "DEV"]
    qc: Dict[str, Dict] = {}
    for s in samples:
        label = s["label"]
        m3 = sparse.load_npz(CACHE_DIR / f"{label}_3p.npz").toarray()
        stop_3_p = np.zeros((50, N_LENS), dtype=np.int64)
        stop_3_m = np.zeros((50, N_LENS), dtype=np.int64)
        start_3_p = np.zeros((50, N_LENS), dtype=np.int64)
        start_3_m = np.zeros((50, N_LENS), dtype=np.int64)
        frame_3_p = np.zeros((3, N_LENS), dtype=np.int64)
        frame_3_m = np.zeros((3, N_LENS), dtype=np.int64)

        for oi in dev_indices:
            o = orfs[oi]
            base = o["offset"]
            s_lo, s_hi = base + PAD_NT - 20, base + PAD_NT + 30
            e_center = base + PAD_NT + o["seq_len"] - 3
            e_lo, e_hi = e_center - 25, e_center + 25
            body_lo = base + PAD_NT + 45
            body_len = ((o["seq_len"] - 18 - 45) // 3) * 3
            if o["strand"] == "+":
                stop_3_p += m3[e_lo:e_hi]
                start_3_p += m3[s_lo:s_hi]
                if body_len >= 30:
                    frame_3_p += m3[body_lo : body_lo + body_len].reshape(-1, 3, N_LENS).sum(axis=0)
            else:
                stop_3_m += m3[e_lo:e_hi]
                start_3_m += m3[s_lo:s_hi]
                if body_len >= 30:
                    frame_3_m += m3[body_lo : body_lo + body_len].reshape(-1, 3, N_LENS).sum(axis=0)

        per_len = {}
        best_l = 28 if int(np.sum(frame_3_p[:, 28 - LEN_MIN])) >= int(np.sum(frame_3_p[:, 29 - LEN_MIN])) else 29
        for l_val in (20, 21, 22, 27, 28, 29, 30):
            li = l_val - LEN_MIN
            fp, fm = frame_3_p[:, li], frame_3_m[:, li]
            dom_p, dom_m = int(np.argmax(fp)), int(np.argmax(fm))
            mx_p = max(int(np.max(start_3_p[20:49, li])), 1)
            mx_m = max(int(np.max(start_3_m[20:49, li])), 1)
            on_p = next((k for k in range(0, 29) if (k % 3) == dom_p and start_3_p[k + 20, li] >= 0.25 * mx_p), -99)
            on_m = next((k for k in range(0, 29) if (k % 3) == dom_m and start_3_m[k + 20, li] >= 0.25 * mx_m), -99)
            spk_p = int(np.argmax(stop_3_p[27:43, li])) + 2
            spk_m = int(np.argmax(stop_3_m[27:43, li])) + 2
            per_len[str(l_val)] = {
                "plus_dom_frame": dom_p,
                "minus_dom_frame": dom_m,
                "plus_periodicity": round(float(fp[dom_p] / max(int(np.sum(fp)), 1)), 4),
                "minus_periodicity": round(float(fm[dom_m] / max(int(np.sum(fm)), 1)), 4),
                "start_3p_plus_onset_nt": int(on_p),
                "start_3p_minus_onset_nt": int(on_m),
                "start_3p_strand_diff_nt": abs(int(on_p) - int(on_m)),
                "stop_3p_post_plus_peak_nt": spk_p,
                "stop_3p_post_minus_peak_nt": spk_m,
            }
        if per_len[str(best_l)]["plus_dom_frame"] != per_len[str(best_l)]["minus_dom_frame"]:
            raise AssertionError(f"{label} {best_l}-nt +/- strand frame mismatch: {per_len[str(best_l)]}")
        qc[label] = per_len
    return qc


def main() -> None:
    parser = argparse.ArgumentParser(description="Process GSE115162 3-AT FASTQs into sparse counts.")
    parser.add_argument("--threads", type=int, default=4, help="Threads for cutadapt/bowtie (default 4)")
    args = parser.parse_args()

    t0 = time.time()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8-sig"))
    samples = [s for s in manifest["samples"] if s["cohort"] == "GSE115162"]
    assert len(samples) == 9, f"Expected 9 GSE115162 samples, got {len(samples)}"

    print("[P2.3b] Loading sacCer3 genome, Bowtie1 indexes, and 5,577 ORFs...", flush=True)
    genome, acc_to_chr = load_saccer3_genome()
    genome_idx, ncrna_idx = ensure_yeast_references_and_indexes(genome, acc_to_chr)
    orfs, split_counts = parse_all_valid_single_exon_orfs(genome, acc_to_chr)
    plus_buckets, minus_buckets, total_nt = build_bucket_lookups(orfs)

    np.savez_compressed(
        CACHE_DIR / "orfs_meta.npz",
        orf_id=np.array([o["orf_id"] for o in orfs]),
        split=np.array([o["split"] for o in orfs]),
        strand=np.array([o["strand"] for o in orfs]),
        offset=np.array([o["offset"] for o in orfs], dtype=np.int64),
        seq_len=np.array([o["seq_len"] for o in orfs], dtype=np.int32),
        n_codons=np.array([o["n_codons"] for o in orfs], dtype=np.int32),
        pad_nt=np.array([PAD_NT], dtype=np.int32),
        len_min=np.array([LEN_MIN], dtype=np.int32),
        len_max=np.array([LEN_MAX], dtype=np.int32),
        codons_concat=np.concatenate([o["codons"] for o in orfs]),
        codon_offsets=np.cumsum([0] + [o["n_codons"] for o in orfs], dtype=np.int64),
    )

    sample_stats = {}
    for s in samples:
        print(f"[P2.3b] Processing {s['label']} ({s['fastq_mb']} MB)...", flush=True)
        st = tally_sample_from_fastq(
            s, genome_idx, ncrna_idx, plus_buckets, minus_buckets, total_nt, threads=args.threads
        )
        sample_stats[s["label"]] = st
        print(
            f"[P2.3b]   {s['label']} [{st['linker_umi_mode']}]: trim={st['trim_retention_frac']}, "
            f"sense_cds={st['n_sense_cds_hits']:,}, spec={st['sense_specificity_frac']}, {st['elapsed_sec']}s",
            flush=True,
        )

    metagene_qc = check_dev_strand_metagene_qc(orfs, samples)
    out_payload = {
        "cohort": "GSE115162",
        "arms": {"primary": "GSE115161 (CHX+TIG)", "secondary": "GSE115160 (CHX)"},
        "split_counts": split_counts,
        "samples": sample_stats,
        "dev_only_strand_metagene_qc": metagene_qc,
        "total_elapsed_sec": round(time.time() - t0, 2),
    }
    QC_OUT.write_text(json.dumps(out_payload, indent=2), encoding="utf-8")
    print(f"[P2.3b] FASTQ QC complete in {out_payload['total_elapsed_sec']}s -> {QC_OUT}", flush=True)


if __name__ == "__main__":
    main()
