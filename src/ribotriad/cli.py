"""Command-line interface for RiboTriad."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.special import expit

from .encoding import CODON_TO_AA, CODON_TO_IDX
from .model import RiboTriadConfig, RiboTriadModel, bootstrap_family_contrasts


def _simulate_planted_cohort(
    n_train_genes: int = 100,
    n_test_genes: int = 80,
    sites_per_gene: int = 120,
    seed: int = 202606,
) -> Tuple[Dict, Dict]:
    """Generate synthetic Zipf-skewed ribosome profiling data with planted (-2,-1,0):G-D-L Order-3 signal."""
    rng = np.random.default_rng(seed)
    c_g = CODON_TO_IDX["GGT"]
    c_a = CODON_TO_IDX["GCT"]
    c_d = CODON_TO_IDX["GAT"]
    c_v = CODON_TO_IDX["GTT"]
    c_l = CODON_TO_IDX["TTG"]
    c_k = CODON_TO_IDX["AAG"]
    c_e = CODON_TO_IDX["GAG"]

    aa_g, aa_a = int(CODON_TO_AA[c_g]), int(CODON_TO_AA[c_a])
    aa_d, aa_v = int(CODON_TO_AA[c_d]), int(CODON_TO_AA[c_v])
    aa_l, aa_k = int(CODON_TO_AA[c_l]), int(CODON_TO_AA[c_k])
    aa_e = int(CODON_TO_AA[c_e])

    def make_split(n_genes: int, gid_offset: int) -> Dict:
        n_sites = n_genes * sites_per_gene
        X = rng.integers(0, 61, size=(n_sites, 7), dtype=np.int32)
        gid = np.repeat(np.arange(n_genes, dtype=np.int32), sites_per_gene)

        # Pure 3-way Order-3 interaction in E-P-A (-2,-1,0) + non-adjacent (-4,-2):K-E pair;
        # pad neutral A-A-A so G-D-L is never the most frequent reference cell dropped by encoding
        c_aaa = CODON_TO_IDX["GCT"]
        u = rng.random(n_sites)
        m_ref = u < 0.08
        m1 = (u >= 0.08) & (u < 0.125)
        m2 = (u >= 0.125) & (u < 0.170)
        m3 = (u >= 0.170) & (u < 0.215)
        m4 = (u >= 0.215) & (u < 0.260)
        mpair = (u >= 0.260) & (u < 0.330)

        X[m_ref, 4:7] = [c_aaa, c_aaa, c_aaa]
        X[m1, 4:7] = [c_g, c_d, c_l]
        X[m2, 4:7] = [c_a, c_v, c_l]
        X[m3, 4:7] = [c_g, c_v, c_l]
        X[m4, 4:7] = [c_a, c_d, c_l]
        X[mpair, 2] = c_k
        X[mpair, 4] = c_e

        Xa = CODON_TO_AA[X]
        is_gdl = (Xa[:, 4] == aa_g) & (Xa[:, 5] == aa_d) & (Xa[:, 6] == aa_l)
        is_avl = (Xa[:, 4] == aa_a) & (Xa[:, 5] == aa_v) & (Xa[:, 6] == aa_l)
        is_gvl = (Xa[:, 4] == aa_g) & (Xa[:, 5] == aa_v) & (Xa[:, 6] == aa_l)
        is_adl = (Xa[:, 4] == aa_a) & (Xa[:, 5] == aa_d) & (Xa[:, 6] == aa_l)
        is_ke = (Xa[:, 2] == aa_k) & (Xa[:, 4] == aa_e)

        gene_bias = rng.normal(0.0, 0.25, size=n_genes)[gid]
        eta = (
            -0.10
            + gene_bias
            + 1.6 * is_gdl
            + 1.6 * is_avl
            - 1.6 * is_gvl
            - 1.6 * is_adl
            + 1.1 * is_ke
        )
        p_true = expit(eta)
        n_tot = np.clip(rng.pareto(1.8, size=n_sites) * 30.0 + 40.0, 40, 400).astype(np.int32)
        rho = 0.04
        conc = (1.0 - rho) / rho
        p_draw = rng.beta(np.maximum(p_true * conc, 1e-3), np.maximum((1.0 - p_true) * conc, 1e-3))
        k_treat = rng.binomial(n_tot, p_draw)
        fams = [f"fam_{gid_offset + g}" for g in range(n_genes)]
        return {"X": X, "k": k_treat, "n": n_tot, "gid": gid, "fams": fams}

    return make_split(n_train_genes, 0), make_split(n_test_genes, n_train_genes)


def _find_repo_root() -> Optional[Path]:
    candidates = [Path.cwd(), *Path.cwd().parents, Path(__file__).resolve().parents[2]]
    for cand in candidates:
        if (cand / "scripts" / "verify_ribotriad_integrity.py").exists():
            return cand
    return None


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(prog="ribotriad", description="RiboTriad CLI")
    parser.add_argument("--version", action="store_true", help="Print package version and exit")
    sub = parser.add_subparsers(dest="cmd")

    p_demo = sub.add_parser("demo", help="Run a synthetic planted-tripeptide unseen-gene demo")
    p_demo.add_argument("--json", action="store_true", help="Emit JSON summary instead of text")

    sub.add_parser("verify", help="Run frozen confirmatory SHA256 integrity verification (inside repo)")

    args = parser.parse_args(argv)
    if args.version:
        from . import __version__
        print(f"ribotriad {__version__}")
        return 0

    if args.cmd == "demo":
        tr, te = _simulate_planted_cohort()
        model = RiboTriadModel(RiboTriadConfig()).fit(tr["X"], tr["k"], tr["n"], tr["gid"])
        s_o1 = model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="o1")
        s_o2 = model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="all_pairs")
        s_o3 = model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="ribotriad")
        boot = bootstrap_family_contrasts(
            {"o1": s_o1["gene_qll"], "all_pairs": s_o2["gene_qll"], "ribotriad": s_o3["gene_qll"]},
            te["fams"],
            [("ribotriad_vs_all_pairs", "ribotriad", "all_pairs"), ("ribotriad_vs_o1", "ribotriad", "o1")],
            n_boot=500,
        )
        top = model.top_motifs("tri2", top_k=5)
        payload = {
            "rho_hat": round(model.rho_hat_, 4),
            "ribotriad_vs_all_pairs": boot["ribotriad_vs_all_pairs"],
            "ribotriad_vs_o1": boot["ribotriad_vs_o1"],
            "top_tri2_motifs": top,
        }
        if args.json:
            print(json.dumps(payload, indent=2))
        else:
            r3 = payload["ribotriad_vs_all_pairs"]
            r1 = payload["ribotriad_vs_o1"]
            print(f"RiboTriad synthetic demo (estimated rho_hat={payload['rho_hat']:.4f})")
            print(f"  Held-out dLL (ribotriad - all_pairs): {r3['dLL']:+.2f} [{r3['ci95'][0]:+.2f}, {r3['ci95'][1]:+.2f}] nats")
            print(f"  Held-out dLL (ribotriad - o1):        {r1['dLL']:+.2f} [{r1['ci95'][0]:+.2f}, {r1['ci95'][1]:+.2f}] nats")
            print(f"  Top recovered Order-3 motif: {top[0]['label']} (weight={top[0]['weight']:+.3f})")
        return 0

    if args.cmd == "verify":
        root = _find_repo_root()
        if root is None:
            print("error: scripts/verify_ribotriad_integrity.py not found under current directory or package root", file=sys.stderr)
            return 1
        proc = subprocess.run([sys.executable, "-B", str(root / "scripts" / "verify_ribotriad_integrity.py")], check=False)
        return int(proc.returncode)

    parser.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
