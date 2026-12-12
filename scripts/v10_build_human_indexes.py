#!/usr/bin/env python3
"""Build Bowtie1 indexes for Human rRNA/ncRNA subtraction and GENCODE v47 canonical mRNAs (P2.3c).

Builds in scratch/v10_refs/human/:
  1. human_ncrna.{1..4,rev.1..2}.ebwt from:
       - NCBI RefSeq human 45S pre-rRNA (NR_046235.3)
       - NCBI RefSeq human 5S rRNA (NR_023363.1)
       - NCBI RefSeq human chrM (NC_012920.1)
       - GENCODE v47 non-coding RNA transcripts (rRNA, rRNA_pseudogene, Mt_rRNA, tRNA,
         Mt_tRNA, snRNA, snoRNA, scaRNA, scRNA, misc_RNA, ribozyme, sRNA)
  2. gencode_v47_canonical_pc.{1..4,rev.1..2}.ebwt from the locked
     scratch/v10_refs/human/gencode_v47_canonical_pc.fa.gz (19,456 canonical genes).
"""

from __future__ import annotations

import gzip
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Set

REPO_ROOT = Path(__file__).resolve().parents[1]
REF_DIR = REPO_ROOT / "scratch" / "v10_refs" / "human"
CANON_FA_GZ = REF_DIR / "gencode_v47_canonical_pc.fa.gz"
BOWTIE_BUILD_BIN = Path("/home/oliver/micromamba/envs/ribo_align/bin/bowtie-build")

GENCODE_ALL_TX_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/"
    "gencode.v47.transcripts.fa.gz"
)
NCRNA_BIOTYPES: Set[str] = {
    "rRNA", "rRNA_pseudogene", "Mt_rRNA", "tRNA", "Mt_tRNA",
    "snRNA", "snoRNA", "scaRNA", "scRNA", "misc_RNA", "ribozyme", "sRNA",
}
REFSEQ_NCRNAS = {
    "NR_046235.3": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NR_046235.3&rettype=fasta&retmode=text",
    "NR_023363.1": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NR_023363.1&rettype=fasta&retmode=text",
    "NC_012920.1": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_012920.1&rettype=fasta&retmode=text",
}


def main() -> None:
    t0 = time.time()
    REF_DIR.mkdir(parents=True, exist_ok=True)
    assert CANON_FA_GZ.exists(), f"Missing locked {CANON_FA_GZ}; run P2.2 first."

    nc_fa = REF_DIR / "human_ncrna.fa"
    nc_idx = REF_DIR / "human_ncrna"
    pc_fa = REF_DIR / "gencode_v47_canonical_pc.fa"
    pc_idx = REF_DIR / "gencode_v47_canonical_pc"
    all_tx_gz = REF_DIR / "gencode.v47.transcripts.fa.gz"

    if not (REF_DIR / "human_ncrna.1.ebwt").exists():
        print("[P2.3c] Fetching human rRNA/chrM/ncRNA references...", flush=True)
        n_recs = 0
        with open(nc_fa, "w", encoding="utf-8") as out:
            for acc, url in REFSEQ_NCRNAS.items():
                tmp_acc = REF_DIR / f"{acc}.fa"
                subprocess.run(["curl", "-fsSL", "--retry", "4", "--retry-delay", "3", url, "-o", str(tmp_acc)], check=True)
                txt = tmp_acc.read_text(encoding="utf-8").strip()
                assert txt.startswith(">"), f"Invalid FASTA from NCBI for {acc}"
                out.write(txt + "\n")
                tmp_acc.unlink(missing_ok=True)
                n_recs += 1

            tmp_part = all_tx_gz.with_suffix(".gz.part")
            subprocess.run(
                ["curl", "-fL", "--retry", "5", "--retry-delay", "5", "-C", "-", "-sS", GENCODE_ALL_TX_URL, "-o", str(tmp_part)],
                check=True,
            )
            subprocess.run(["gzip", "-t", str(tmp_part)], check=True)
            tmp_part.replace(all_tx_gz)

            keep = False
            with gzip.open(all_tx_gz, "rt", encoding="utf-8") as fh:
                for line in fh:
                    if line.startswith(">"):
                        # Last pipe-delimited tokens include biotype tags in GENCODE transcripts FASTA
                        tokens = line[1:].strip().split("|")
                        keep = any(t in NCRNA_BIOTYPES for t in tokens)
                        if keep:
                            n_recs += 1
                            out.write(f">nc_{n_recs}_{tokens[0]}\n")
                    elif keep:
                        out.write(line)
            all_tx_gz.unlink(missing_ok=True)

        print(f"[P2.3c] Building Bowtie1 index human_ncrna ({n_recs:,} records)...", flush=True)
        subprocess.run([str(BOWTIE_BUILD_BIN), "-q", "--threads", "4", str(nc_fa), str(nc_idx)], check=True)
    else:
        print("[P2.3c] Using cached human_ncrna Bowtie1 index.", flush=True)

    if not (REF_DIR / "gencode_v47_canonical_pc.1.ebwt").exists():
        print("[P2.3c] Decompressing canonical human mRNA FASTA & building Bowtie1 index...", flush=True)
        with gzip.open(CANON_FA_GZ, "rb") as src, open(pc_fa, "wb") as dst:
            shutil.copyfileobj(src, dst)
        subprocess.run([str(BOWTIE_BUILD_BIN), "-q", "--threads", "4", str(pc_fa), str(pc_idx)], check=True)
        pc_fa.unlink(missing_ok=True)
    else:
        print("[P2.3c] Using cached gencode_v47_canonical_pc Bowtie1 index.", flush=True)

    print(f"[P2.3c] Human Bowtie1 indexes ready in {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
