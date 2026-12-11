#!/usr/bin/env python3
"""Sequence & Annotation-Only Human (GRCh38.p14 / GENCODE v47) Canonical CDS & Paralog Clustering.

STRICT SEQUENCE-ONLY ISOLATION:
  - Operates exclusively on GENCODE Release 47 human protein-coding reference annotations
    and transcript FASTA sequences (`gencode.v47.pc_transcripts.fa.gz`,
    `gencode.v47.basic.annotation.gtf.gz`).
  - Performs ZERO sequencing read, count, FASTQ, or BAM I/O.
  - Builds canonical one-transcript-per-gene coding sequences, clusters human paralogs
    via exact 28-bp CDS k-mers (Rule A) + filtered protein AA 7-mer homology (Rule B),
    assigns splits strictly at the connected-component paralog-family level using
    `ribo_gene_split(family_id, salt="ribotriad_hs_v10")`, and performs an unfiltered
    AA 7-mer containment sensitivity audit of VAULT_FINAL vs DEV + VAL_DEV.

Writes:
  - scratch/v10_refs/human/gencode_v47_canonical_pc.fa.gz (gitignored alignment reference)
  - splits/v10_human_paralog_clusters.json
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Set, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from ribotriad.encoding import CODON_TO_AA, CODON_TO_IDX, ribo_gene_split  # noqa: E402

REF_DIR = ROOT / "scratch" / "v10_refs" / "human"
SPLITS_DIR = ROOT / "splits"
OUT_JSON = SPLITS_DIR / "v10_human_paralog_clusters.json"
CANON_FA_GZ = REF_DIR / "gencode_v47_canonical_pc.fa.gz"

PC_TRANSCRIPTS_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/"
    "gencode.v47.pc_transcripts.fa.gz"
)
BASIC_GTF_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/"
    "gencode.v47.basic.annotation.gtf.gz"
)
PC_TRANSCRIPTS_GZ = REF_DIR / "gencode.v47.pc_transcripts.fa.gz"
BASIC_GTF_GZ = REF_DIR / "gencode.v47.basic.annotation.gtf.gz"

SPLIT_SALT = "ribotriad_hs_v10"
NUCLEAR_CHROMS: Set[str] = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
STOP_CODONS: Set[str] = {"TAA", "TAG", "TGA"}

# ASCII A/C/G/T lookup -> 0..3 (invalid = 255)
_BASE_LUT = np.full(256, 255, dtype=np.uint64)
_BASE_LUT[ord("A")] = 0
_BASE_LUT[ord("C")] = 1
_BASE_LUT[ord("G")] = 2
_BASE_LUT[ord("T")] = 3


def sha256_file(path: Path) -> str:
    """Return lowercase hex SHA256 digest of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            blk = fh.read(1024 * 1024)
            if not blk:
                break
            h.update(blk)
    return h.hexdigest()


def download_if_needed(url: str, dest: Path) -> None:
    """Idempotently download URL to dest via atomic .part staging using curl."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1_000_000:
        print(f"[P2.2] Using cached {dest.name} ({dest.stat().st_size / 1e6:.2f} MB)", flush=True)
        return
    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"[P2.2] Downloading {url} ...", flush=True)
    subprocess.run(
        ["curl", "-fsSL", "--retry", "3", "--connect-timeout", "30", "-o", str(tmp), url],
        check=True,
    )
    tmp.replace(dest)
    print(f"[P2.2] Downloaded {dest.name} ({dest.stat().st_size / 1e6:.2f} MB)", flush=True)


def parse_gtf_transcripts(gtf_gz: Path) -> Dict[str, Dict]:
    """Parse nuclear protein-coding transcript metadata from GENCODE basic GTF."""
    re_gene_id = re.compile(r'gene_id\s+"([^"]+)"')
    re_tx_id = re.compile(r'transcript_id\s+"([^"]+)"')
    re_gene_name = re.compile(r'gene_name\s+"([^"]+)"')
    re_gene_type = re.compile(r'gene_type\s+"([^"]+)"')
    re_tx_type = re.compile(r'transcript_type\s+"([^"]+)"')
    re_tags = re.compile(r'tag\s+"([^"]+)"')

    tx_meta: Dict[str, Dict] = {}
    with gzip.open(gtf_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "transcript":
                continue
            chrom = parts[0]
            if chrom not in NUCLEAR_CHROMS:
                continue
            attrs = parts[8]
            m_gt = re_gene_type.search(attrs)
            m_tt = re_tx_type.search(attrs)
            if not m_gt or not m_tt:
                continue
            if m_gt.group(1) != "protein_coding" or m_tt.group(1) != "protein_coding":
                continue
            m_gid = re_gene_id.search(attrs)
            m_tid = re_tx_id.search(attrs)
            if not m_gid or not m_tid:
                continue
            gene_id = m_gid.group(1)
            tx_id = m_tid.group(1)
            if "_PAR_Y" in gene_id or "_PAR_Y" in tx_id:
                continue
            gene_id_base = gene_id.split(".")[0]
            m_gn = re_gene_name.search(attrs)
            gene_name = m_gn.group(1) if m_gn else gene_id_base
            tags = set(re_tags.findall(attrs))
            tx_meta[tx_id] = {
                "gene_id_base": gene_id_base,
                "gene_name": gene_name,
                "chrom": chrom,
                "is_mane_select": "MANE_Select" in tags,
                "is_ensembl_canonical": "Ensembl_canonical" in tags,
                "is_appris_p1": "appris_principal_1" in tags,
            }
    return tx_meta


def select_canonical_coding_genes(
    pc_fa_gz: Path, tx_meta: Dict[str, Dict]
) -> Tuple[List[Dict], Dict[str, int]]:
    """Select one validated canonical coding transcript per nuclear ENSG gene."""
    re_cds = re.compile(r"^CDS:(\d+)-(\d+)$")
    best_by_gene: Dict[str, Dict] = {}
    stats = {
        "fasta_records_total": 0,
        "skipped_not_in_nuclear_basic_gtf": 0,
        "skipped_missing_cds_tag": 0,
        "skipped_invalid_cds_or_codons": 0,
    }

    def evaluate_record(hdr: str, seq_chunks: List[str]) -> None:
        if not hdr:
            return
        stats["fasta_records_total"] += 1
        fields = hdr.split("|")
        tx_id = fields[0].strip()
        gene_id = fields[1].strip() if len(fields) > 1 else ""
        if "_PAR_Y" in tx_id or "_PAR_Y" in gene_id or tx_id not in tx_meta:
            stats["skipped_not_in_nuclear_basic_gtf"] += 1
            return

        cds_s, cds_e = None, None
        for f in fields[2:]:
            m = re_cds.match(f)
            if m:
                cds_s, cds_e = int(m.group(1)), int(m.group(2))
                break
        if cds_s is None or cds_e is None or cds_s < 1:
            stats["skipped_missing_cds_tag"] += 1
            return

        seq = "".join(seq_chunks).upper()
        cds_start_0 = cds_s - 1
        cds_end_0 = cds_e
        if cds_end_0 > len(seq):
            stats["skipped_invalid_cds_or_codons"] += 1
            return
        cds = seq[cds_start_0:cds_end_0]
        cds_len = len(cds)
        if cds_len < 180 or (cds_len % 3) != 0:
            stats["skipped_invalid_cds_or_codons"] += 1
            return
        if cds[:3] != "ATG" or cds[-3:] not in STOP_CODONS:
            stats["skipped_invalid_cds_or_codons"] += 1
            return

        n_cod = cds_len // 3 - 1
        cod_idx = np.empty(n_cod, dtype=np.int32)
        for i in range(n_cod):
            c_i = CODON_TO_IDX.get(cds[3 * i : 3 * i + 3], -1)
            if c_i < 0:
                stats["skipped_invalid_cds_or_codons"] += 1
                return
            cod_idx[i] = c_i

        meta = tx_meta[tx_id]
        g_base = meta["gene_id_base"]
        rank = (
            int(meta["is_mane_select"]),
            int(meta["is_ensembl_canonical"]),
            int(meta["is_appris_p1"]),
            cds_len,
            len(seq),
        )
        cur = best_by_gene.get(g_base)
        if cur is not None:
            if rank < cur["rank"] or (rank == cur["rank"] and tx_id >= cur["transcript_id"]):
                return

        if meta["is_mane_select"]:
            tier = "MANE_Select"
        elif meta["is_ensembl_canonical"]:
            tier = "Ensembl_canonical"
        elif meta["is_appris_p1"]:
            tier = "APPRIS_P1"
        else:
            tier = "longest_cds"

        best_by_gene[g_base] = {
            "gene_id_base": g_base,
            "transcript_id": tx_id,
            "gene_name": meta["gene_name"],
            "chrom": meta["chrom"],
            "cds_start_0": cds_start_0,
            "cds_end_0": cds_end_0,
            "cds_len_nt": cds_len,
            "n_codons": n_cod,
            "tx_len_nt": len(seq),
            "selection_tier": tier,
            "rank": rank,
            "seq": seq,
            "cds": cds,
            "codons": cod_idx,
        }

    cur_hdr = ""
    chunks: List[str] = []
    with gzip.open(pc_fa_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                evaluate_record(cur_hdr, chunks)
                cur_hdr = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.strip())
        evaluate_record(cur_hdr, chunks)

    genes = [best_by_gene[k] for k in sorted(best_by_gene.keys())]
    return genes, stats


def write_canonical_fasta(genes: List[Dict], out_fa_gz: Path) -> None:
    """Write canonical spliced protein-coding mRNAs to compressed FASTA."""
    out_fa_gz.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_fa_gz.with_suffix(out_fa_gz.suffix + ".part")
    with gzip.open(tmp, "wt", encoding="utf-8") as fh:
        for g in genes:
            hdr = (
                f">{g['gene_id_base']}|{g['transcript_id']}|{g['gene_name']}|"
                f"{g['chrom']}|{g['cds_start_0']}|{g['cds_end_0']}|{g['tx_len_nt']}\n"
            )
            fh.write(hdr)
            seq = g["seq"]
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")
    tmp.replace(out_fa_gz)


def encode_28mer_cds_unique(cds: str) -> np.ndarray:
    """Vectorized 56-bit uint64 unique 28-bp CDS k-mers."""
    raw = _BASE_LUT[np.frombuffer(cds.encode("ascii"), dtype=np.uint8)]
    if np.any(raw > 3):
        raise ValueError("Non-ACGT base encountered in validated CDS")
    n = len(raw)
    m = n - 27
    keys = raw[:m].copy()
    for off in range(1, 28):
        keys = (keys << np.uint64(2)) | raw[off : off + m]
    return np.unique(keys)


def encode_aa7_filtered_unique(codons: np.ndarray) -> np.ndarray:
    """Vectorized 35-bit uint64 unique AA 7-mers with >= 3 distinct amino acids."""
    aa = CODON_TO_AA[codons].astype(np.uint64)
    w = np.lib.stride_tricks.sliding_window_view(aa, 7)
    ws = np.sort(w, axis=1)
    n_distinct = 1 + np.sum(ws[:, 1:] != ws[:, :-1], axis=1)
    wv = w[n_distinct >= 3]
    if len(wv) == 0:
        return np.empty(0, dtype=np.uint64)
    keys = wv[:, 0].copy()
    for j in range(1, 7):
        keys = (keys << np.uint64(5)) | wv[:, j]
    return np.unique(keys)


def encode_aa7_unfiltered_unique(codons: np.ndarray) -> np.ndarray:
    """Vectorized 35-bit uint64 unique AA 7-mers without complexity filtering."""
    aa = CODON_TO_AA[codons].astype(np.uint64)
    w = np.lib.stride_tricks.sliding_window_view(aa, 7)
    keys = w[:, 0].copy()
    for j in range(1, 7):
        keys = (keys << np.uint64(5)) | w[:, j]
    return np.unique(keys)


def aggregate_shared_kmer_pairs(
    per_gene_kmers: List[np.ndarray],
    max_run_len: int,
    n_genes: int,
    label: str,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Invert sorted per-gene uint64 k-mer sets and count exact shared pairs."""
    t0 = time.time()
    all_k = np.concatenate(per_gene_kmers)
    lens = np.array([len(x) for x in per_gene_kmers], dtype=np.int32)
    all_g = np.repeat(np.arange(n_genes, dtype=np.int32), lens)

    order = np.argsort(all_k, kind="mergesort")
    sk = all_k[order]
    sg = all_g[order]
    del all_k, all_g, order

    if len(sk) == 0:
        empty_i = np.empty(0, dtype=np.int32)
        return empty_i, empty_i, empty_i, 0

    diff = np.flatnonzero(sk[1:] != sk[:-1]) + 1
    bounds = np.concatenate(([0], diff, [len(sk)]))
    run_lens = bounds[1:] - bounds[:-1]
    skipped_repeats = int(np.sum(run_lens > max_run_len))
    active_runs = np.flatnonzero((run_lens >= 2) & (run_lens <= max_run_len))

    pair_keys_buf: List[np.ndarray] = []
    pair_cnts_buf: List[np.ndarray] = []
    cur_pairs: List[np.ndarray] = []
    cur_buf_elems = 0
    stride = np.uint64(n_genes)

    def flush_chunk() -> None:
        nonlocal cur_pairs, cur_buf_elems
        if not cur_pairs:
            return
        cat = np.concatenate(cur_pairs)
        u_p, c_p = np.unique(cat, return_counts=True)
        pair_keys_buf.append(u_p)
        pair_cnts_buf.append(c_p.astype(np.int32))
        cur_pairs = []
        cur_buf_elems = 0

    for r_i in active_runs:
        s0, s1 = int(bounds[r_i]), int(bounds[r_i + 1])
        grp = sg[s0:s1]
        # grp is already strictly ascending because sg is ordered by gene index
        L = len(grp)
        idx_u, idx_v = np.triu_indices(L, k=1)
        p_keys = grp[idx_u].astype(np.uint64) * stride + grp[idx_v].astype(np.uint64)
        cur_pairs.append(p_keys)
        cur_buf_elems += len(p_keys)
        if cur_buf_elems >= 4_000_000:
            flush_chunk()

    flush_chunk()
    del sk, sg, diff, bounds, run_lens

    if not pair_keys_buf:
        empty_i = np.empty(0, dtype=np.int32)
        return empty_i, empty_i, empty_i, skipped_repeats

    all_pk = np.concatenate(pair_keys_buf)
    all_pc = np.concatenate(pair_cnts_buf)
    del pair_keys_buf, pair_cnts_buf

    p_ord = np.argsort(all_pk, kind="mergesort")
    spk = all_pk[p_ord]
    spc = all_pc[p_ord]
    del all_pk, all_pc, p_ord

    p_diff = np.flatnonzero(spk[1:] != spk[:-1]) + 1
    p_starts = np.concatenate(([0], p_diff))
    u_keys = spk[p_starts]
    tot_cnts = np.add.reduceat(spc, p_starts).astype(np.int32)

    u_idx = (u_keys // stride).astype(np.int32)
    v_idx = (u_keys % stride).astype(np.int32)
    print(
        f"[P2.2] {label}: {len(u_idx):,} candidate pairs "
        f"(skipped_repeats={skipped_repeats}) in {time.time() - t0:.1f}s",
        flush=True,
    )
    return u_idx, v_idx, tot_cnts, skipped_repeats


def union_find_components(n: int, edges: Set[Tuple[int, int]]) -> List[List[int]]:
    """Compute sorted connected components via path-compressed union-find."""
    parent = list(range(n))
    size = [1] * n

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for u, v in edges:
        ru, rv = find(u), find(v)
        if ru == rv:
            continue
        if size[ru] < size[rv]:
            ru, rv = rv, ru
        parent[rv] = ru
        size[ru] += size[rv]

    comps_map: Dict[int, List[int]] = {}
    for i in range(n):
        comps_map.setdefault(find(i), []).append(i)
    return list(comps_map.values())


def audit_vault_unfiltered_aa7(
    genes: List[Dict],
    splits: List[str],
    train_indices: List[int],
    vault_indices: List[int],
) -> Dict[int, float]:
    """Compute exact unfiltered AA 7-mer max containment of VAULT_FINAL vs DEV+VAL_DEV."""
    t0 = time.time()
    n_train = len(train_indices)
    t_sets = [encode_aa7_unfiltered_unique(genes[gi]["codons"]) for gi in train_indices]
    t_lens = np.array([len(x) for x in t_sets], dtype=np.float64)

    all_tk = np.concatenate(t_sets)
    all_tg = np.repeat(np.arange(n_train, dtype=np.int32), np.array([len(x) for x in t_sets], dtype=np.int32))
    del t_sets

    ord_t = np.argsort(all_tk, kind="mergesort")
    stk = all_tk[ord_t]
    stg = all_tg[ord_t]
    del all_tk, all_tg, ord_t

    diff = np.flatnonzero(stk[1:] != stk[:-1]) + 1
    bounds = np.concatenate(([0], diff, [len(stk)]))
    uniq_tk = stk[bounds[:-1]]
    starts = bounds[:-1]
    ends = bounds[1:]
    max_t_mult = int(np.max(ends - starts)) if len(starts) > 0 else 0

    max_cont: Dict[int, float] = {}
    for gi in vault_indices:
        ek = encode_aa7_unfiltered_unique(genes[gi]["codons"])
        n_v = float(len(ek))
        if n_v <= 0.0:
            max_cont[gi] = 0.0
            continue
        pos = np.searchsorted(uniq_tk, ek)
        valid = pos < len(uniq_tk)
        if not np.any(valid):
            max_cont[gi] = 0.0
            continue
        pos_v = pos[valid]
        matched = uniq_tk[pos_v] == ek[valid]
        pos_m = pos_v[matched]
        if len(pos_m) == 0:
            max_cont[gi] = 0.0
            continue
        hit_slices = [stg[int(starts[p]) : int(ends[p])] for p in pos_m]
        hits = np.concatenate(hit_slices)
        u_t, c_t = np.unique(hits, return_counts=True)
        denoms = np.minimum(n_v, t_lens[u_t])
        max_cont[gi] = float(np.max(c_t.astype(np.float64) / denoms))

    print(
        f"[P2.2] Unfiltered VAULT_FINAL AA 7-mer sensitivity audit complete for "
        f"{len(vault_indices):,} genes vs {n_train:,} train genes (max_kmer_mult={max_t_mult}) "
        f"in {time.time() - t0:.1f}s",
        flush=True,
    )
    return max_cont


def main() -> None:
    t_start = time.time()
    SPLITS_DIR.mkdir(parents=True, exist_ok=True)
    REF_DIR.mkdir(parents=True, exist_ok=True)

    download_if_needed(PC_TRANSCRIPTS_URL, PC_TRANSCRIPTS_GZ)
    download_if_needed(BASIC_GTF_URL, BASIC_GTF_GZ)

    print("[P2.2] Parsing GENCODE v47 basic nuclear protein-coding GTF...", flush=True)
    tx_meta = parse_gtf_transcripts(BASIC_GTF_GZ)
    print(f"[P2.2] GTF nuclear protein-coding transcripts parsed: {len(tx_meta):,}", flush=True)

    print("[P2.2] Selecting canonical valid CDS transcript per nuclear ENSG gene...", flush=True)
    genes, sel_stats = select_canonical_coding_genes(PC_TRANSCRIPTS_GZ, tx_meta)
    n_genes = len(genes)
    print(f"[P2.2] Canonical coding genes selected: {n_genes:,} ({sel_stats})", flush=True)

    print(f"[P2.2] Writing canonical transcriptome FASTA -> {CANON_FA_GZ}...", flush=True)
    write_canonical_fasta(genes, CANON_FA_GZ)

    # Rule A: Exact 28-bp CDS k-mers
    print("[P2.2] Computing Rule A (28-bp sense CDS k-mers)...", flush=True)
    cds28_list = [encode_28mer_cds_unique(g["cds"]) for g in genes]
    au, av, ac, skip_a = aggregate_shared_kmer_pairs(cds28_list, max_run_len=50, n_genes=n_genes, label="RuleA_28nt")
    del cds28_list
    rule_a_mask = ac >= 5
    edges_a: Set[Tuple[int, int]] = {(int(u), int(v)) for u, v in zip(au[rule_a_mask], av[rule_a_mask])}
    del au, av, ac, rule_a_mask

    # Rule B: Protein AA 7-mers (>= 3 distinct amino acids per 7-mer)
    print("[P2.2] Computing Rule B (AA 7-mer homology >= 0.20)...", flush=True)
    aa7_list = [encode_aa7_filtered_unique(g["codons"]) for g in genes]
    aa7_lens = np.array([len(x) for x in aa7_list], dtype=np.float64)
    bu, bv, bc, skip_b = aggregate_shared_kmer_pairs(aa7_list, max_run_len=500, n_genes=n_genes, label="RuleB_AA7")
    del aa7_list
    if len(bu) > 0:
        denom_b = np.minimum(aa7_lens[bu], aa7_lens[bv])
        rule_b_mask = (denom_b > 0.0) & ((bc.astype(np.float64) / denom_b) >= 0.20)
        edges_b: Set[Tuple[int, int]] = {(int(u), int(v)) for u, v in zip(bu[rule_b_mask], bv[rule_b_mask])}
    else:
        edges_b = set()
    del bu, bv, bc

    edges_union = edges_a | edges_b
    comps = union_find_components(n_genes, edges_union)
    comps.sort(key=lambda c: (-len(c), genes[c[0]]["gene_id_base"]))

    family_ids = [""] * n_genes
    family_sizes = [0] * n_genes
    splits = [""] * n_genes
    for comp in comps:
        comp_sorted = sorted(comp)
        fam_id = genes[comp_sorted[0]]["gene_id_base"]
        f_size = len(comp_sorted)
        sp = ribo_gene_split(fam_id, salt=SPLIT_SALT)
        for gi in comp_sorted:
            family_ids[gi] = fam_id
            family_sizes[gi] = f_size
            splits[gi] = sp

    # Strict cross-split assertions
    cross_split_families = sum(1 for c in comps if len({splits[gi] for gi in c}) != 1)
    cross_split_a = sum(1 for u, v in edges_a if splits[u] != splits[v])
    cross_split_b = sum(1 for u, v in edges_b if splits[u] != splits[v])
    assert cross_split_families == 0, f"Cross-split paralog family leak: {cross_split_families}"
    assert cross_split_a == 0, f"Cross-split Rule A edge leak: {cross_split_a}"
    assert cross_split_b == 0, f"Cross-split Rule B edge leak: {cross_split_b}"

    train_indices = [i for i, sp in enumerate(splits) if sp in ("DEV", "VAL_DEV")]
    vault_indices = [i for i, sp in enumerate(splits) if sp == "VAULT_FINAL"]
    max_cont_map = audit_vault_unfiltered_aa7(genes, splits, train_indices, vault_indices)

    tier_counts: Dict[str, int] = {}
    split_counts = {"DEV": 0, "VAL_DEV": 0, "VAULT_FINAL": 0}
    for i, g in enumerate(genes):
        tier_counts[g["selection_tier"]] = tier_counts.get(g["selection_tier"], 0) + 1
        split_counts[splits[i]] += 1

    multigene_fams = [c for c in comps if len(c) > 1]
    top_15 = [
        {
            "family_id": genes[min(c)]["gene_id_base"],
            "family_size": len(c),
            "split": splits[c[0]],
            "example_genes": [genes[gi]["gene_name"] for gi in sorted(c)[:8]],
        }
        for c in comps[:15]
    ]

    n_unfilt_ge020 = sum(1 for gi in vault_indices if max_cont_map[gi] >= 0.20)
    n_unfilt_ge010 = sum(1 for gi in vault_indices if max_cont_map[gi] >= 0.10)

    # Free heavy in-memory sequences after verification
    genes_out: Dict[str, Dict] = {}
    for i, g in enumerate(genes):
        sp = splits[i]
        if sp == "VAULT_FINAL":
            mc = round(max_cont_map[i], 6)
            p20 = bool(max_cont_map[i] >= 0.20)
            p10 = bool(max_cont_map[i] >= 0.10)
        else:
            mc = None
            p20 = False
            p10 = False
        genes_out[g["gene_id_base"]] = {
            "transcript_id": g["transcript_id"],
            "gene_name": g["gene_name"],
            "chrom": g["chrom"],
            "cds_len_nt": g["cds_len_nt"],
            "n_codons": g["n_codons"],
            "tx_len_nt": g["tx_len_nt"],
            "cds_start_0": g["cds_start_0"],
            "cds_end_0": g["cds_end_0"],
            "selection_tier": g["selection_tier"],
            "family_id": family_ids[i],
            "family_size": family_sizes[i],
            "split": sp,
            "vault_final_unfiltered_aa7_max_cont": mc,
            "vault_final_aa7_ge020_purged": p20,
            "vault_final_aa7_ge010_purged": p10,
        }

    ref_hashes = {
        "gencode.v47.pc_transcripts.fa.gz": {
            "url": PC_TRANSCRIPTS_URL,
            "sha256": sha256_file(PC_TRANSCRIPTS_GZ),
        },
        "gencode.v47.basic.annotation.gtf.gz": {
            "url": BASIC_GTF_URL,
            "sha256": sha256_file(BASIC_GTF_GZ),
        },
        "gencode_v47_canonical_pc.fa.gz": {
            "path": "scratch/v10_refs/human/gencode_v47_canonical_pc.fa.gz",
            "sha256": sha256_file(CANON_FA_GZ),
        },
    }

    payload = {
        "policy": "Sequence & annotation only (GENCODE Release 47 / GRCh38.p14; zero Ribo-seq counts touched).",
        "split_salt": SPLIT_SALT,
        "reference_files": ref_hashes,
        "clustering_rules": {
            "canonical_selection": "One nuclear protein-coding ENSG transcript (excluding chrM and _PAR_Y; valid ATG..stop CDS >= 180 nt divisible by 3, zero N/internal stops), ranked by (MANE_Select, Ensembl_canonical, appris_principal_1, cds_len_nt, tx_len_nt, lex_min transcript_id).",
            "rule_a": ">= 5 shared exact 28-bp sense CDS nucleotide k-mers (excluding ubiquitous repeats > 50 genes).",
            "rule_b": "AA 7-mer min-containment |K_u & K_v| / min(|K_u|, |K_v|) >= 0.20 on 7-mers with >= 3 distinct amino acids (excluding repeats > 500 genes).",
            "family_split": f"Connected component split via ribo_gene_split(family_id, salt='{SPLIT_SALT}'), where family_id is lexicographically smallest gene_id_base in component (DEV < 50, VAL_DEV < 75, VAULT_FINAL < 100).",
            "unfiltered_sensitivity_audit": "Exact post-split unfiltered AA 7-mer max containment (including low-complexity 7-mers and all frequencies) of each VAULT_FINAL gene against DEV + VAL_DEV.",
        },
        "summary": {
            "elapsed_sec": round(time.time() - t_start, 2),
            "selection_stats": sel_stats,
            "gene_counts": {
                "total_canonical_nuclear_pc": n_genes,
                "DEV": split_counts["DEV"],
                "VAL_DEV": split_counts["VAL_DEV"],
                "VAULT_FINAL": split_counts["VAULT_FINAL"],
                "DEV_frac": round(split_counts["DEV"] / n_genes, 4),
                "VAL_DEV_frac": round(split_counts["VAL_DEV"] / n_genes, 4),
                "VAULT_FINAL_frac": round(split_counts["VAULT_FINAL"] / n_genes, 4),
            },
            "selection_tiers": tier_counts,
            "edge_counts": {
                "rule_a_shared_28nt_ge5": len(edges_a),
                "rule_b_aa7_ge20pct": len(edges_b),
                "union_edges": len(edges_union),
                "skipped_28nt_repeats_gt50": skip_a,
                "skipped_aa7_repeats_gt500": skip_b,
            },
            "family_counts": {
                "total_families": len(comps),
                "multigene_families": len(multigene_fams),
                "multigene_genes": sum(len(c) for c in multigene_fams),
                "max_family_size": len(comps[0]) if comps else 0,
                "top_15_families": top_15,
            },
            "cross_split_families_count": cross_split_families,
            "cross_split_rule_a_edges": cross_split_a,
            "cross_split_rule_b_edges": cross_split_b,
            "vault_final_unfiltered_aa7_ge020_count": n_unfilt_ge020,
            "vault_final_unfiltered_aa7_ge010_count": n_unfilt_ge010,
        },
        "genes": genes_out,
    }

    # Compact per-gene lines keep the JSON clean, inspectable, and well under 10 MB
    tmp_json = OUT_JSON.with_suffix(".json.part")
    header_payload = {k: v for k, v in payload.items() if k != "genes"}
    header_str = json.dumps(header_payload, indent=2)
    assert header_str.endswith("\n}")
    with open(tmp_json, "w", encoding="utf-8") as fh:
        fh.write(header_str[:-2])
        fh.write(',\n  "genes": {\n')
        gene_keys = list(genes_out.keys())
        last_idx = len(gene_keys) - 1
        for idx, gid in enumerate(gene_keys):
            comma = "," if idx < last_idx else ""
            fh.write(f"    {json.dumps(gid)}: {json.dumps(genes_out[gid], separators=(',', ':'))}{comma}\n")
        fh.write("  }\n}\n")
    tmp_json.replace(OUT_JSON)

    print(
        f"[P2.2] Wrote {OUT_JSON} ({OUT_JSON.stat().st_size / 1e6:.2f} MB) in "
        f"{time.time() - t_start:.1f}s",
        flush=True,
    )


if __name__ == "__main__":
    main()
