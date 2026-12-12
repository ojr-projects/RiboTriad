#!/usr/bin/env python3
"""Process GSE132007 (Manjunath et al. 2019 HCT116 EIF5A/DOHH KO Ribo-seq) from ENA FASTQs (P2.3c).

Verified per-sample McGlincy & Ingolia (2017) barcode/UMI geometry (task-1489 / task-1688):
  - All 6 samples carry Illumina 3' adapter `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC`
    preceded by a sample-specific 5-nt barcode + 5-nt 3' UMI (`-u -10` total after
    adapter removal) and a 2-nt 5' UMI (`-u 2`; stripping `-u 2` increases unique
    human mRNA alignments by +37.5% and centers canonical footprints at 28-30 nt).
  - Verifies exact 5-nt sample barcode on first 20k step-1 reads per sample:
      NT_g1=GATCA, NT_g2=GCATA, EIF5A_g1=ATCGT, EIF5A_g2=AGCTA, DOHH_g1=CGTAA, DOHH_g2=CTAGA

RAM-safe streaming & disk hygiene:
  - Uses chunked COO->CSR flushing (~500 MB peak RAM even for 393M-read EIF5A_g1).
  - Verifies gzip integrity (`gzip -t`) on every downloaded lane and deletes all raw
    and intermediate FASTQ files immediately after caching `{label}_{3p,5p}.npz`.
  - Evaluates metagene periodicity & start/stop cliffs strictly on human DEV genes (9,778).

Writes:
  - scratch/v10_cache/gse132007/genes_meta.npz & {label}_{3p,5p}.npz
  - results/v10_gse132007_fastq_qc.json
"""

from __future__ import annotations

import argparse
import collections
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
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from ribotriad import CODON_TO_IDX  # noqa: E402

MANIFEST_PATH = REPO_ROOT / "splits" / "v10_cohort_manifest.json"
PARALOG_PATH = REPO_ROOT / "splits" / "v10_human_paralog_clusters.json"
REF_DIR = REPO_ROOT / "scratch" / "v10_refs" / "human"
CANON_FA_GZ = REF_DIR / "gencode_v47_canonical_pc.fa.gz"
NCRNA_IDX = REF_DIR / "human_ncrna"
PC_IDX = REF_DIR / "gencode_v47_canonical_pc"

CACHE_DIR = REPO_ROOT / "scratch" / "v10_cache" / "gse132007"
TMP_DIR = CACHE_DIR / "tmp"
QC_OUT = REPO_ROOT / "results" / "v10_gse132007_fastq_qc.json"

RIBO_BIN = Path("/home/oliver/micromamba/envs/ribo_align/bin")
CUTADAPT_BIN = RIBO_BIN / "cutadapt"
BOWTIE_BIN = RIBO_BIN / "bowtie"
SAMTOOLS_BIN = RIBO_BIN / "samtools"

ADAPTER_3P = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
EXPECTED_BARCODES = {
    "NT_g1": "GATCA",
    "NT_g2": "GCATA",
    "EIF5A_g1": "ATCGT",
    "EIF5A_g2": "AGCTA",
    "DOHH_g1": "CGTAA",
    "DOHH_g2": "CTAGA",
}
LEN_MIN = 18
LEN_MAX = 35
N_LENS = LEN_MAX - LEN_MIN + 1
PAD_NT = 30
FLUSH_CHUNK = 2_000_000


def load_canonical_human_genes() -> Tuple[List[Dict], Dict[str, Tuple[int, int, int, int, int]], int]:
    """Load exact 19,456 canonical human genes + codon arrays + padded coordinate offsets."""
    paralog_genes = json.loads(PARALOG_PATH.read_text(encoding="utf-8"))["genes"]
    genes: List[Dict] = []
    tx_lookup: Dict[str, Tuple[int, int, int, int, int]] = {}
    total_nt = 0

    def add_gene(hdr: str, chunks: List[str]) -> None:
        nonlocal total_nt
        if not hdr:
            return
        fields = hdr.split("|")
        gid_base = fields[0]
        pinfo = paralog_genes[gid_base]
        seq = "".join(chunks).upper()
        cs = int(pinfo["cds_start_0"])
        ce = int(pinfo["cds_end_0"])
        cds_len = ce - cs
        n_cod = cds_len // 3 - 1
        assert n_cod == int(pinfo["n_codons"]), f"Codon length mismatch for {gid_base}"
        cds = seq[cs:ce]
        cod_idx = np.fromiter(
            (CODON_TO_IDX[cds[3 * i : 3 * i + 3]] for i in range(n_cod)),
            dtype=np.int32,
            count=n_cod,
        )
        # Flank padding bounded strictly inside transcript boundaries (missing 5'/3' UTR capped at PAD_NT)
        span_padded = 2 * PAD_NT + cds_len
        gi = len(genes)
        genes.append({
            "gene_id": gid_base,
            "family_id": pinfo["family_id"],
            "split": pinfo["split"],
            "cds_start_0": cs,
            "cds_end_0": ce,
            "cds_len_nt": cds_len,
            "n_codons": n_cod,
            "offset": total_nt,
            "span_padded": span_padded,
            "codons": cod_idx,
        })
        tx_lookup[gid_base] = (gi, total_nt, cs, ce, len(seq))
        total_nt += span_padded

    cur_hdr = ""
    buf: List[str] = []
    with gzip.open(CANON_FA_GZ, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                add_gene(cur_hdr, buf)
                cur_hdr = line[1:].strip()
                buf = []
            else:
                buf.append(line.strip())
        add_gene(cur_hdr, buf)

    assert len(genes) == 19456, f"Expected 19,456 human genes, got {len(genes)}"
    return genes, tx_lookup, total_nt


def download_url_resumable(url: str, dest: Path) -> None:
    """Download URL using curl with stall detection, byte-range resume, and gzip verification."""
    if dest.exists() and dest.stat().st_size > 0:
        if subprocess.run(["gzip", "-t", str(dest)]).returncode == 0:
            print(f"[P2.3c]   Reusing valid lane {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)", flush=True)
            return
        dest.unlink(missing_ok=True)
    http_url = url.replace("https://", "http://", 1)
    tmp_part = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(12):
        cand = url if (attempt % 2 == 0) else http_url
        try:
            subprocess.run(
                [
                    "curl", "-fL", "--connect-timeout", "30",
                    "--speed-limit", "20000", "--speed-time", "45",
                    "--retry", "2", "--retry-delay", "5", "-C", "-", "-sS", cand, "-o", str(tmp_part),
                ],
                check=True,
            )
            if subprocess.run(["gzip", "-t", str(tmp_part)]).returncode == 0:
                tmp_part.replace(dest)
                print(f"[P2.3c]   Downloaded {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)", flush=True)
                return
            print(f"[P2.3c]   Corrupt gzip in {dest.name}, clearing .part and retrying...", flush=True)
            tmp_part.unlink(missing_ok=True)
        except subprocess.CalledProcessError as exc:
            print(f"[P2.3c]   Retry {attempt + 1}/8 {dest.name} ({exc})...", flush=True)
            if exc.returncode in (22, 33, 36):
                tmp_part.unlink(missing_ok=True)
    raise RuntimeError(f"Failed valid gzip download {url}")


def verify_sample_barcode(step1_fq: Path, expected_bc: str, label: str) -> str:
    """Verify dominant 5-nt suffix on step-1 adapter-trimmed reads matches expected barcode."""
    cnt = collections.Counter()
    with open(step1_fq, "r", encoding="utf-8", errors="replace") as fh:
        for _ in range(25000):
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            if len(seq) >= 5:
                cnt[seq[-5:]] += 1
    top_bc, top_n = cnt.most_common(1)[0] if cnt else ("?", 0)
    if top_bc != expected_bc:
        raise AssertionError(f"Barcode mismatch for {label}: expected {expected_bc}, got {top_bc} ({cnt.most_common(3)})")
    return f"{top_bc} ({top_n})"


def tally_sample_from_lanes(
    sample: Dict,
    tx_lookup: Dict[str, Tuple[int, int, int, int, int]],
    total_nt: int,
    threads: int = 4,
) -> Dict:
    """Download lanes, UMI/adapter trim, ncRNA subtract, align --norc, chunk-CSR tally, clean FASTQs."""
    label = sample["label"]
    out_3p = CACHE_DIR / f"{label}_3p.npz"
    out_5p = CACHE_DIR / f"{label}_5p.npz"
    stats_path = CACHE_DIR / f"{label}_stats.json"
    if out_3p.exists() and out_5p.exists() and stats_path.exists():
        return json.loads(stats_path.read_text(encoding="utf-8"))

    TMP_DIR.mkdir(parents=True, exist_ok=True)
    lane_files: List[Path] = []
    concat_fq_gz = TMP_DIR / f"{label}.all_lanes.fastq.gz"
    step1_fq = TMP_DIR / f"{label}.step1.fastq"
    trim_fq = TMP_DIR / f"{label}.trim.fastq"
    non_nc_fq = TMP_DIR / f"{label}.non_ncrna.fastq"

    try:
        t0 = time.time()
        for idx, url in enumerate(sample["fastq_https"]):
            lf = TMP_DIR / f"{label}_lane{idx}.fastq.gz"
            download_url_resumable(url, lf)
            lane_files.append(lf)

        with open(concat_fq_gz, "wb") as out_fh:
            for lf in lane_files:
                with open(lf, "rb") as in_fh:
                    while True:
                        blk = in_fh.read(4 * 1024 * 1024)
                        if not blk:
                            break
                        out_fh.write(blk)
                lf.unlink(missing_ok=True)

        c1 = subprocess.run(
            [
                str(CUTADAPT_BIN), "-a", ADAPTER_3P, "--discard-untrimmed",
                "-q", "20", "-m", "28", "-j", str(threads), "-o", str(step1_fq), str(concat_fq_gz),
            ],
            capture_output=True, text=True, check=True,
        )
        concat_fq_gz.unlink(missing_ok=True)
        bc_check = verify_sample_barcode(step1_fq, EXPECTED_BARCODES[label], label)

        c2 = subprocess.run(
            [
                str(CUTADAPT_BIN), "-u", "2", "-u", "-10",
                "-m", str(LEN_MIN), "-M", str(LEN_MAX), "-j", str(threads),
                "-o", str(trim_fq), str(step1_fq),
            ],
            capture_output=True, text=True, check=True,
        )
        step1_fq.unlink(missing_ok=True)

        m_tot = re.search(r"Total reads processed:\s+([\d,]+)", c1.stdout)
        m_pass = re.search(r"Reads written \(passing filters\):\s+([\d,]+)", c2.stdout)
        n_raw = int(m_tot.group(1).replace(",", "")) if m_tot else int(sample["read_count"])
        n_trim = int(m_pass.group(1).replace(",", "")) if m_pass else 0
        trim_frac = n_trim / max(n_raw, 1)
        if trim_frac < 0.20:
            raise RuntimeError(f"Trimmed fraction unexpectedly low for {label}: {trim_frac:.4f}")

        nc_res = subprocess.run(
            [str(BOWTIE_BIN), "-v", "2", "-p", str(threads), "--un", str(non_nc_fq), str(NCRNA_IDX), str(trim_fq), "/dev/null"],
            capture_output=True, text=True, check=True,
        )
        trim_fq.unlink(missing_ok=True)
        m_nc_fail = re.search(r"# reads that failed to align:\s+(\d+)", nc_res.stderr)
        n_non_nc = int(m_nc_fail.group(1)) if m_nc_fail else 0

        # Sense-only unique alignment (--norc) onto canonical coding transcripts
        bwt_cmd = [
            str(BOWTIE_BIN), "--norc", "-v", "2", "-m", "1", "--best", "--strata",
            "-S", "-p", str(threads), str(PC_IDX), str(non_nc_fq),
        ]
        sam_cmd = [str(SAMTOOLS_BIN), "view", "-F", "4", "-"]
        p_bwt = subprocess.Popen(bwt_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        p_sam = subprocess.Popen(sam_cmd, stdin=p_bwt.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if p_bwt.stdout is not None:
            p_bwt.stdout.close()

        acc_3p = sparse.csr_matrix((total_nt, N_LENS), dtype=np.int32)
        acc_5p = sparse.csr_matrix((total_nt, N_LENS), dtype=np.int32)
        r3_buf = np.empty(FLUSH_CHUNK, dtype=np.int32)
        c3_buf = np.empty(FLUSH_CHUNK, dtype=np.int32)
        r5_buf = np.empty(FLUSH_CHUNK, dtype=np.int32)
        c5_buf = np.empty(FLUSH_CHUNK, dtype=np.int32)
        n3, n5 = 0, 0
        ones = np.ones(FLUSH_CHUNK, dtype=np.int32)

        def flush_3p(cnt: int) -> None:
            nonlocal acc_3p
            if cnt > 0:
                acc_3p = acc_3p + sparse.coo_matrix(
                    (ones[:cnt], (r3_buf[:cnt], c3_buf[:cnt])), shape=(total_nt, N_LENS), dtype=np.int32
                ).tocsr()

        def flush_5p(cnt: int) -> None:
            nonlocal acc_5p
            if cnt > 0:
                acc_5p = acc_5p + sparse.coo_matrix(
                    (ones[:cnt], (r5_buf[:cnt], c5_buf[:cnt])), shape=(total_nt, N_LENS), dtype=np.int32
                ).tocsr()

        len_hist_tx = np.zeros(N_LENS, dtype=np.int64)
        len_hist_cds = np.zeros(N_LENS, dtype=np.int64)
        n_tx_hits = 0

        assert p_sam.stdout is not None
        for line in p_sam.stdout:
            if line[0] == "@":
                continue
            cols = line.split("\t", 11)
            rlen = len(cols[9])
            if rlen < LEN_MIN or rlen > LEN_MAX:
                continue
            gid_base = cols[2].split("|", 1)[0]
            meta_t = tx_lookup.get(gid_base)
            if meta_t is None:
                continue
            _, base_off, cs, ce, _ = meta_t
            pos0 = int(cols[3]) - 1
            l_idx = rlen - LEN_MIN
            len_hist_tx[l_idx] += 1
            n_tx_hits += 1

            rel5 = pos0 - cs
            rel3 = (pos0 + rlen - 1) - cs
            cds_len = ce - cs
            if -PAD_NT <= rel3 < cds_len + PAD_NT:
                r3_buf[n3] = base_off + PAD_NT + rel3
                c3_buf[n3] = l_idx
                n3 += 1
                if n3 == FLUSH_CHUNK:
                    flush_3p(n3); n3 = 0
                if 0 <= rel3 < cds_len:
                    len_hist_cds[l_idx] += 1
            if -PAD_NT <= rel5 < cds_len + PAD_NT:
                r5_buf[n5] = base_off + PAD_NT + rel5
                c5_buf[n5] = l_idx
                n5 += 1
                if n5 == FLUSH_CHUNK:
                    flush_5p(n5); n5 = 0

        flush_3p(n3)
        flush_5p(n5)
        bwt_err = p_bwt.stderr.read() if p_bwt.stderr else ""
        sam_err = p_sam.stderr.read() if p_sam.stderr else ""
        rc_sam, rc_bwt = p_sam.wait(), p_bwt.wait()
        non_nc_fq.unlink(missing_ok=True)
        if rc_bwt != 0 or rc_sam != 0:
            raise RuntimeError(f"Alignment failed for {label}: bwt={rc_bwt} {bwt_err} sam={rc_sam} {sam_err}")

        sparse.save_npz(out_3p, acc_3p, compressed=True)
        sparse.save_npz(out_5p, acc_5p, compressed=True)

        stats = {
            "label": label,
            "run_accessions": sample["run_accessions"],
            "verified_barcode": bc_check,
            "n_raw_reads": n_raw,
            "n_trimmed_reads": n_trim,
            "trim_retention_frac": round(trim_frac, 4),
            "n_non_ncrna_reads": n_non_nc,
            "n_unique_canonical_tx_18_35": int(n_tx_hits),
            "n_sense_cds_hits": int(np.sum(len_hist_cds)),
            "len_hist_sense_cds": {str(LEN_MIN + i): int(len_hist_cds[i]) for i in range(N_LENS)},
            "elapsed_sec": round(time.time() - t0, 2),
        }
        stats_path.write_text(json.dumps(stats, indent=2), encoding="utf-8")
        return stats
    finally:
        for lf in lane_files:
            lf.unlink(missing_ok=True)
        for p in (concat_fq_gz, step1_fq, trim_fq, non_nc_fq):
            p.unlink(missing_ok=True)


def check_dev_metagene_qc(genes: List[Dict], samples: List[Dict]) -> Dict:
    """Summarize 3' and 5' periodicity strictly on human DEV genes (9,778 genes)."""
    dev_idx = [i for i, g in enumerate(genes) if g["split"] == "DEV"]
    qc: Dict[str, Dict] = {}
    for s in samples:
        lbl = s["label"]
        m3 = sparse.load_npz(CACHE_DIR / f"{lbl}_3p.npz").tocsr()
        m5 = sparse.load_npz(CACHE_DIR / f"{lbl}_5p.npz").tocsr()
        f3 = np.zeros((3, N_LENS), dtype=np.int64)
        f5 = np.zeros((3, N_LENS), dtype=np.int64)
        for gi in dev_idx:
            g = genes[gi]
            b = g["offset"] + PAD_NT + 45
            blen = ((g["cds_len_nt"] - 18 - 45) // 3) * 3
            if blen >= 30:
                f3 += m3[b : b + blen].toarray().reshape(-1, 3, N_LENS).sum(axis=0)
                f5 += m5[b : b + blen].toarray().reshape(-1, 3, N_LENS).sum(axis=0)
        qc[lbl] = {}
        for L in (27, 28, 29, 30, 31, 32):
            li = L - LEN_MIN
            d3 = int(np.argmax(f3[:, li]))
            d5 = int(np.argmax(f5[:, li]))
            qc[lbl][str(L)] = {
                "3p_reads": int(np.sum(f3[:, li])),
                "3p_dom_frame": d3,
                "3p_periodicity": round(float(f3[d3, li] / max(int(np.sum(f3[:, li])), 1)), 4),
                "5p_dom_frame": d5,
                "5p_periodicity": round(float(f5[d5, li] / max(int(np.sum(f5[:, li])), 1)), 4),
            }
    return qc


def main() -> None:
    parser = argparse.ArgumentParser(description="Process GSE132007 human Ribo-seq FASTQs.")
    parser.add_argument("--threads", type=int, default=4, help="Threads for cutadapt/bowtie (default 4)")
    args = parser.parse_args()

    t0 = time.time()
    assert (REF_DIR / "human_ncrna.1.ebwt").exists() and (REF_DIR / "gencode_v47_canonical_pc.1.ebwt").exists()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8-sig"))
    samples = [s for s in manifest["samples"] if s["cohort"] == "GSE132010"]
    assert len(samples) == 6, f"Expected 6 GSE132010 samples, got {len(samples)}"

    print("[P2.3c] Loading 19,456 canonical human genes & codon metadata...", flush=True)
    genes, tx_lookup, total_nt = load_canonical_human_genes()
    split_counts = {
        sp: sum(1 for g in genes if g["split"] == sp) for sp in ("DEV", "VAL_DEV", "VAULT_FINAL")
    }

    np.savez_compressed(
        CACHE_DIR / "genes_meta.npz",
        gene_id=np.array([g["gene_id"] for g in genes]),
        family_id=np.array([g["family_id"] for g in genes]),
        split=np.array([g["split"] for g in genes]),
        offset=np.array([g["offset"] for g in genes], dtype=np.int64),
        cds_len_nt=np.array([g["cds_len_nt"] for g in genes], dtype=np.int32),
        n_codons=np.array([g["n_codons"] for g in genes], dtype=np.int32),
        pad_nt=np.array([PAD_NT], dtype=np.int32),
        len_min=np.array([LEN_MIN], dtype=np.int32),
        len_max=np.array([LEN_MAX], dtype=np.int32),
        codons_concat=np.concatenate([g["codons"] for g in genes]),
        codon_offsets=np.cumsum([0] + [g["n_codons"] for g in genes], dtype=np.int64),
    )

    sample_stats = {}
    for s in samples:
        print(f"[P2.3c] Processing {s['label']} ({len(s['run_accessions'])} lanes, {s['fastq_mb']} MB)...", flush=True)
        st = tally_sample_from_lanes(s, tx_lookup, total_nt, threads=args.threads)
        sample_stats[s["label"]] = st
        print(
            f"[P2.3c]   {s['label']} [bc={st['verified_barcode']}]: trim={st['trim_retention_frac']}, "
            f"cds_hits={st['n_sense_cds_hits']:,}, {st['elapsed_sec']}s",
            flush=True,
        )

    dev_qc = check_dev_metagene_qc(genes, samples)
    out_payload = {
        "cohort": "GSE132007 (GSE132010)",
        "reference": "GENCODE v47 / GRCh38.p14 (19,456 canonical nuclear protein-coding genes)",
        "split_counts": split_counts,
        "preprocessing": {
            "adapter_3p": ADAPTER_3P,
            "umi_5p_nt": 2,
            "umi_plus_barcode_3p_nt": 10,
            "len_min": LEN_MIN,
            "len_max": LEN_MAX,
            "pad_nt": PAD_NT,
        },
        "samples": sample_stats,
        "dev_only_metagene_qc": dev_qc,
        "total_elapsed_sec": round(time.time() - t0, 2),
    }
    QC_OUT.write_text(json.dumps(out_payload, indent=2), encoding="utf-8")
    print(f"[P2.3c] Human FASTQ QC complete in {out_payload['total_elapsed_sec']}s -> {QC_OUT}", flush=True)


if __name__ == "__main__":
    main()
