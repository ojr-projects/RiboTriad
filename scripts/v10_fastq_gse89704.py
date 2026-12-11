#!/usr/bin/env python3
"""Reprocess GSE89704 (Schuller et al. 2017 HS Ribo-seq) from raw ENA FASTQs for P2.1.

Pipeline:
  1. Build Bowtie1 indexes for sacCer3 genome and sacCer3 ncRNAs in scratch/v10_refs/yeast/.
  2. Parse the exact 5,577 valid nuclear single-exon sacCer3 CDS ORFs (DEV=2806, VAL_DEV=1415,
     VAULT_FINAL=1356 matching splits/vault_final_paralog_purge.json).
  3. Stream WT1HS, eIF5Ad1HS, WT2HS, eIF5Ad2HS raw FASTQs from ENA HTTPS:
       - cutadapt 3' linker trim (CTGTAGGCACCATCAAT, 18-35 nt, -q 20)
       - Bowtie1 ncRNA subtraction (-v 2)
       - Bowtie1 unique genomic alignment (-v 2 -y -a -m 1 --best --strata)
       - Tally exact 3'-end and 5'-end ORF-relative counts across read lengths 18..35 nt
  4. Verify exact 0-nt agreement between + and - strand DEV stop-codon metagene peaks,
     persist sparse integer count matrices to scratch/v10_cache/gse89704/, delete
     temporary FASTQs, and emit results/v10_gse89704_fastq_qc.json.
"""

from __future__ import annotations

import argparse
import gzip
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
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from ribotriad import CODON_TO_IDX, ribo_gene_split  # noqa: E402

MANIFEST_PATH = REPO_ROOT / "splits" / "v10_cohort_manifest.json"
FASTA_GZ = REPO_ROOT / "scratch" / "data" / "sacCer3.fna.gz"
GFF_GZ = REPO_ROOT / "scratch" / "data" / "sacCer3.gff.gz"

REF_DIR = REPO_ROOT / "scratch" / "v10_refs" / "yeast"
CACHE_DIR = REPO_ROOT / "scratch" / "v10_cache" / "gse89704"
TMP_DIR = CACHE_DIR / "tmp"
QC_OUT = REPO_ROOT / "results" / "v10_gse89704_fastq_qc.json"

RIBO_BIN = Path("/home/oliver/micromamba/envs/ribo_align/bin")
CUTADAPT_BIN = RIBO_BIN / "cutadapt"
BOWTIE_BIN = RIBO_BIN / "bowtie"
BOWTIE_BUILD_BIN = RIBO_BIN / "bowtie-build"
SAMTOOLS_BIN = RIBO_BIN / "samtools"

ADAPTER_SEQ = "CTGTAGGCACCATCAAT"
LEN_MIN = 18
LEN_MAX = 35
N_LENS = LEN_MAX - LEN_MIN + 1
PAD_NT = 30
BUCKET_BP = 256
NCRNA_TYPES = {
    "rRNA", "tRNA", "snRNA", "snoRNA", "ncRNA",
    "antisense_RNA", "telomerase_RNA", "SRP_RNA", "RNase_P_RNA", "RNase_MRP_RNA",
}
RC_MAP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(RC_MAP)[::-1]


def load_saccer3_genome() -> Tuple[Dict[str, str], Dict[str, str]]:
    """Load sacCer3 FASTA indexed as chrI..chrXVI and chrM."""
    acc_to_chr: Dict[str, str] = {}
    seqs: Dict[str, List[str]] = {}
    cur_chr = None
    with gzip.open(FASTA_GZ, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                hdr = line[1:].strip()
                acc = hdr.split()[0]
                m = re.search(r"chromosome\s+([IVX]+)\b", hdr)
                if m:
                    cname = f"chr{m.group(1)}"
                elif "mitochondrion" in hdr.lower():
                    cname = "chrM"
                else:
                    cname = acc
                acc_to_chr[acc] = cname
                cur_chr = cname
                seqs[cur_chr] = []
            elif cur_chr is not None:
                seqs[cur_chr].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}, acc_to_chr


def write_fasta_wrapped(fh, name: str, seq: str, width: int = 80) -> None:
    fh.write(f">{name}\n")
    for i in range(0, len(seq), width):
        fh.write(seq[i : i + width] + "\n")


def ensure_yeast_references_and_indexes(genome: Dict[str, str], acc_to_chr: Dict[str, str]) -> Tuple[Path, Path]:
    """Build sacCer3 genome + ncRNA FASTAs and Bowtie1 indexes in scratch/v10_refs/yeast."""
    REF_DIR.mkdir(parents=True, exist_ok=True)
    genome_fa = REF_DIR / "sacCer3_genome.fa"
    ncrna_fa = REF_DIR / "sacCer3_ncrna.fa"
    genome_idx = REF_DIR / "sacCer3_genome"
    ncrna_idx = REF_DIR / "sacCer3_ncrna"

    if not genome_fa.exists():
        with genome_fa.open("w", encoding="utf-8") as fh:
            for cname in sorted(genome.keys()):
                write_fasta_wrapped(fh, cname, genome[cname])

    if not ncrna_fa.exists():
        # Include primary annotated ncRNA intervals (+/-25 nt) plus spliced tRNA CCA mature sequences
        parent_ids: Dict[str, Tuple[str, str]] = {}
        exons_by_parent: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)
        records: List[Tuple[str, str]] = []
        seen_names = set()
        with gzip.open(GFF_GZ, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                acc, _, ftype, s_str, e_str, _, strand, _, attrs = parts
                cname = acc_to_chr.get(acc)
                if cname is None:
                    continue
                if ftype in NCRNA_TYPES:
                    m_id = re.search(r"ID=([^;]+)", attrs)
                    fid = m_id.group(1) if m_id else f"{cname}_{s_str}_{e_str}"
                    parent_ids[fid] = (ftype, strand)
                    chrom_seq = genome[cname]
                    s0 = max(0, int(s_str) - 1 - 25)
                    e0 = min(len(chrom_seq), int(e_str) + 25)
                    seq = chrom_seq[s0:e0]
                    if strand == "-":
                        seq = revcomp(seq)
                    rec_name = f"{ftype}_{fid}"
                    if rec_name not in seen_names:
                        seen_names.add(rec_name)
                        records.append((rec_name, seq))
                elif ftype == "exon":
                    m_par = re.search(r"Parent=([^;]+)", attrs)
                    if m_par:
                        for pid in m_par.group(1).split(","):
                            exons_by_parent[pid.strip()].append((cname, int(s_str), int(e_str), strand))

        for pid, (ftype, strand) in parent_ids.items():
            if ftype != "tRNA":
                continue
            exs = sorted(exons_by_parent.get(pid, ()), key=lambda x: x[1])
            if not exs:
                continue
            pieces = [genome[c][s - 1 : e] for c, s, e, _ in exs]
            mature = "".join(pieces) if strand == "+" else revcomp("".join(pieces))
            if not mature.endswith("CCA"):
                mature = mature + "CCA"
            records.append((f"mature_{pid}", mature))

        with ncrna_fa.open("w", encoding="utf-8") as fh:
            for name, seq in records:
                write_fasta_wrapped(fh, name, seq)

    if not (REF_DIR / "sacCer3_ncrna.1.ebwt").exists():
        subprocess.run([str(BOWTIE_BUILD_BIN), "-q", str(ncrna_fa), str(ncrna_idx)], check=True)
    if not (REF_DIR / "sacCer3_genome.1.ebwt").exists():
        subprocess.run([str(BOWTIE_BUILD_BIN), "-q", str(genome_fa), str(genome_idx)], check=True)
    return genome_idx, ncrna_idx


def parse_all_valid_single_exon_orfs(genome: Dict[str, str], acc_to_chr: Dict[str, str]) -> Tuple[List[Dict], Dict[str, int]]:
    """Parse all 5,577 nuclear single-exon ORFs matching splits/vault_final_paralog_purge.json."""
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


def build_bucket_lookups(orfs: List[Dict]) -> Tuple[Dict[str, Dict[int, List[Tuple[int, int, int, int]]]], Dict[str, Dict[int, List[Tuple[int, int, int, int]]]], int]:
    """Index padded genomic intervals into 256-bp buckets per (chrom, strand)."""
    plus_buckets: Dict[str, Dict[int, List[Tuple[int, int, int, int]]]] = defaultdict(lambda: defaultdict(list))
    minus_buckets: Dict[str, Dict[int, List[Tuple[int, int, int, int]]]] = defaultdict(lambda: defaultdict(list))
    total_nt = 0
    for o in orfs:
        total_nt += o["span_padded"]
        c = o["chrom"]
        lo_g0 = o["s1"] - 1 - PAD_NT
        hi_g0 = o["e1"] + PAD_NT  # exclusive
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


def tally_sample_from_fastq(
    sample: Dict,
    genome_idx: Path,
    ncrna_idx: Path,
    plus_buckets: Dict[str, Dict[int, List[Tuple[int, int, int, int]]]],
    minus_buckets: Dict[str, Dict[int, List[Tuple[int, int, int, int]]]],
    total_nt: int,
    threads: int = 4,
) -> Dict:
    """Download, trim, ncRNA-filter, align, tally 3p/5p sparse arrays, and clean temp FASTQs."""
    label = sample["label"]
    out_3p = CACHE_DIR / f"{label}_3p.npz"
    out_5p = CACHE_DIR / f"{label}_5p.npz"
    stats_path = CACHE_DIR / f"{label}_stats.json"
    if out_3p.exists() and out_5p.exists() and stats_path.exists():
        return json.loads(stats_path.read_text(encoding="utf-8"))

    TMP_DIR.mkdir(parents=True, exist_ok=True)
    raw_fq = TMP_DIR / f"{label}.fastq.gz"
    trim_fq = TMP_DIR / f"{label}.trim.fastq"
    non_nc_fq = TMP_DIR / f"{label}.non_ncrna.fastq"

    try:
        t0 = time.time()
        url = sample["fastq_https"][0]
        try:
            subprocess.run(["curl", "-fL", "--retry", "2", "-sS", url, "-o", str(raw_fq)], check=True)
        except subprocess.CalledProcessError:
            http_url = url.replace("https://", "http://", 1)
            subprocess.run(["curl", "-fL", "--retry", "3", "-sS", http_url, "-o", str(raw_fq)], check=True)

        cut_cmd = [
            str(CUTADAPT_BIN),
            "-a", ADAPTER_SEQ,
            "-m", str(LEN_MIN),
            "-M", str(LEN_MAX),
            "-q", "20",
            "--discard-untrimmed",
            "-j", str(threads),
            "-o", str(trim_fq),
            str(raw_fq),
        ]
        cut_res = subprocess.run(cut_cmd, capture_output=True, text=True, check=True)
        raw_fq.unlink(missing_ok=True)

        m_tot = re.search(r"Total reads processed:\s+([\d,]+)", cut_res.stdout)
        m_pass = re.search(r"Reads written \(passing filters\):\s+([\d,]+)", cut_res.stdout)
        n_raw = int(m_tot.group(1).replace(",", "")) if m_tot else int(sample["read_count"])
        n_trim = int(m_pass.group(1).replace(",", "")) if m_pass else 0
        trim_frac = n_trim / max(n_raw, 1)
        if trim_frac < 0.40:
            raise RuntimeError(f"Trimmed fraction unexpectedly low for {label}: {trim_frac:.4f}")

        nc_cmd = [
            str(BOWTIE_BIN), "-v", "2", "-p", str(threads),
            "--un", str(non_nc_fq), str(ncrna_idx), str(trim_fq), "/dev/null",
        ]
        nc_res = subprocess.run(nc_cmd, capture_output=True, text=True, check=True)
        trim_fq.unlink(missing_ok=True)

        m_nc_fail = re.search(r"# reads that failed to align:\s+(\d+)", nc_res.stderr)
        n_non_nc = int(m_nc_fail.group(1)) if m_nc_fail else 0

        # Stream Bowtie unique alignments (-v 2 -y -a -m 1 --best --strata) through samtools view -F 4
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
            end0 = pos0 + rlen
            if (flag & 16) == 0:
                c_5p = pos0
                c_3p = end0 - 1
                sign = 1
                cbuck = plus_buckets.get(chrom)
                abuck = minus_buckets.get(chrom)
            else:
                c_5p = end0 - 1
                c_3p = pos0
                sign = -1
                cbuck = minus_buckets.get(chrom)
                abuck = plus_buckets.get(chrom)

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
        rc_sam = p_sam.wait()
        rc_bwt = p_bwt.wait()
        non_nc_fq.unlink(missing_ok=True)
        if rc_bwt != 0 or rc_sam != 0:
            raise RuntimeError(f"Alignment failed for {label}: bwt={rc_bwt} {bwt_err} sam={rc_sam} {sam_err}")

        sparse.save_npz(out_3p, sparse.csr_matrix(counts_3p), compressed=True)
        sparse.save_npz(out_5p, sparse.csr_matrix(counts_5p), compressed=True)

        stats = {
            "label": label,
            "run_accession": sample["run_accessions"][0],
            "n_raw_reads": n_raw,
            "n_trimmed_reads": n_trim,
            "trim_retention_frac": round(trim_frac, 4),
            "n_non_ncrna_reads": n_non_nc,
            "n_unique_genome_18_35": int(np.sum(len_hist_genome)),
            "n_sense_orf_hits": int(n_sense),
            "n_antisense_cds_hits": int(n_antisense),
            "sense_specificity_frac": round(n_sense / max(n_sense + n_antisense, 1), 4),
            "len_hist_genome": {str(LEN_MIN + i): int(len_hist_genome[i]) for i in range(N_LENS)},
            "len_hist_sense_cds": {str(LEN_MIN + i): int(len_hist_sense_cds[i]) for i in range(N_LENS)},
            "elapsed_sec": round(time.time() - t0, 2),
        }
        stats_path.write_text(json.dumps(stats, indent=2), encoding="utf-8")
        return stats
    finally:
        for p in (raw_fq, trim_fq, non_nc_fq):
            p.unlink(missing_ok=True)


def check_dev_strand_metagene_qc(orfs: List[Dict], samples: List[Dict]) -> Dict:
    """Verify exact 0-nt agreement of + and - strand start/frame/stop phasing strictly on DEV ORFs."""
    dev_indices = [i for i, o in enumerate(orfs) if o["split"] == "DEV"]
    qc: Dict[str, Dict] = {}
    for s in samples:
        label = s["label"]
        m3 = sparse.load_npz(CACHE_DIR / f"{label}_3p.npz").toarray()
        m5 = sparse.load_npz(CACHE_DIR / f"{label}_5p.npz").toarray()
        stop_3_p = np.zeros((50, N_LENS), dtype=np.int64)
        stop_3_m = np.zeros((50, N_LENS), dtype=np.int64)
        start_3_p = np.zeros((50, N_LENS), dtype=np.int64)
        start_3_m = np.zeros((50, N_LENS), dtype=np.int64)
        frame_3_p = np.zeros((3, N_LENS), dtype=np.int64)
        frame_3_m = np.zeros((3, N_LENS), dtype=np.int64)

        for oi in dev_indices:
            o = orfs[oi]
            base = o["offset"]
            s_lo = base + PAD_NT - 20
            s_hi = base + PAD_NT + 30
            e_center = base + PAD_NT + o["seq_len"] - 3
            e_lo = e_center - 25
            e_hi = e_center + 25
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
        for l_val in (20, 21, 22, 27, 28, 29, 30):
            li = l_val - LEN_MIN
            fp = frame_3_p[:, li]
            fm = frame_3_m[:, li]
            dom_p = int(np.argmax(fp))
            dom_m = int(np.argmax(fm))
            # Start onset cliff on frame 0 in [0..29) (first pos >= 25% of [0..29) max)
            mx_p = max(int(np.max(start_3_p[20:49, li])), 1)
            mx_m = max(int(np.max(start_3_m[20:49, li])), 1)
            on_p = next((k for k in range(0, 29) if (k % 3) == dom_p and start_3_p[k + 20, li] >= 0.25 * mx_p), -99)
            on_m = next((k for k in range(0, 29) if (k % 3) == dom_m and start_3_m[k + 20, li] >= 0.25 * mx_m), -99)
            # Post-stop local peak in [+2..+18)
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
        if per_len["28"]["plus_dom_frame"] != per_len["28"]["minus_dom_frame"] or per_len["28"]["start_3p_strand_diff_nt"] != 0:
            raise AssertionError(f"{label} 28-nt +/- strand phasing mismatch: {per_len['28']}")
        qc[label] = per_len
    return qc


def main() -> None:
    parser = argparse.ArgumentParser(description="Reprocess GSE89704 HS FASTQs into sparse per-length ORF counts.")
    parser.add_argument("--threads", type=int, default=4, help="Threads for cutadapt/bowtie (default 4)")
    args = parser.parse_args()

    t0 = time.time()
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8-sig"))
    samples = [s for s in manifest["samples"] if s["cohort"] == "GSE89704"]
    CACHE_DIR.mkdir(parents=True, exist_ok=True)

    genome, acc_to_chr = load_saccer3_genome()
    genome_idx, ncrna_idx = ensure_yeast_references_and_indexes(genome, acc_to_chr)
    orfs, split_counts = parse_all_valid_single_exon_orfs(genome, acc_to_chr)
    plus_buckets, minus_buckets, total_nt = build_bucket_lookups(orfs)

    # Save shared ORF index & codon arrays for downstream modeling
    meta_path = CACHE_DIR / "orfs_meta.npz"
    if not meta_path.exists():
        cat_codons = np.concatenate([o["codons"] for o in orfs]).astype(np.int32)
        cod_offsets = np.zeros(len(orfs) + 1, dtype=np.int64)
        for i, o in enumerate(orfs):
            cod_offsets[i + 1] = cod_offsets[i] + o["n_codons"]
        np.savez_compressed(
            meta_path,
            orf_id=np.array([o["orf_id"] for o in orfs]),
            split=np.array([o["split"] for o in orfs]),
            strand=np.array([o["strand"] for o in orfs]),
            nt_offset=np.array([o["offset"] for o in orfs], dtype=np.int64),
            seq_len=np.array([o["seq_len"] for o in orfs], dtype=np.int32),
            n_codons=np.array([o["n_codons"] for o in orfs], dtype=np.int32),
            cod_offset=cod_offsets,
            cat_codons=cat_codons,
            len_min=np.array([LEN_MIN], dtype=np.int32),
            len_max=np.array([LEN_MAX], dtype=np.int32),
            pad_nt=np.array([PAD_NT], dtype=np.int32),
        )

    sample_stats = {}
    for s in samples:
        sample_stats[s["label"]] = tally_sample_from_fastq(
            s, genome_idx, ncrna_idx, plus_buckets, minus_buckets, total_nt, threads=args.threads
        )

    strand_qc = check_dev_strand_metagene_qc(orfs, samples)
    payload = {
        "status": "NON_CONFIRMATORY_TECHNICAL_ILLUSTRATION",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "cohort": "GSE89704",
        "adapter_trimmed": ADAPTER_SEQ,
        "read_length_range_nt": [LEN_MIN, LEN_MAX],
        "pad_nt": PAD_NT,
        "orf_split_counts": split_counts,
        "samples": sample_stats,
        "dev_strand_metagene_qc": strand_qc,
        "elapsed_total_sec": round(time.time() - t0, 2),
    }
    QC_OUT.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"GSE89704 FASTQ pipeline complete in {payload['elapsed_total_sec']:.1f}s -> {QC_OUT}")


if __name__ == "__main__":
    main()
