"""Unit and exact-parity tests for the installable ribotriad package."""

from __future__ import annotations

import io
import json
import sys
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.special import expit

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import ribotriad  # noqa: E402
from ribotriad.cli import main as cli_main  # noqa: E402


def _simulate_order3_dataset(
    n_train_genes: int = 100,
    n_test_genes: int = 80,
    sites_per_gene: int = 120,
    plant_order3: bool = True,
    seed: int = 42,
):
    rng = np.random.default_rng(seed)
    c_g, c_a = ribotriad.CODON_TO_IDX["GGT"], ribotriad.CODON_TO_IDX["GCT"]
    c_d, c_v = ribotriad.CODON_TO_IDX["GAT"], ribotriad.CODON_TO_IDX["GTT"]
    c_l, c_p = ribotriad.CODON_TO_IDX["TTG"], ribotriad.CODON_TO_IDX["CCT"]
    c_t, c_h = ribotriad.CODON_TO_IDX["ACT"], ribotriad.CODON_TO_IDX["CAT"]
    c_s, c_q = ribotriad.CODON_TO_IDX["TCT"], ribotriad.CODON_TO_IDX["CAA"]

    aa_g, aa_a = int(ribotriad.CODON_TO_AA[c_g]), int(ribotriad.CODON_TO_AA[c_a])
    aa_d, aa_v = int(ribotriad.CODON_TO_AA[c_d]), int(ribotriad.CODON_TO_AA[c_v])
    aa_l, aa_p = int(ribotriad.CODON_TO_AA[c_l]), int(ribotriad.CODON_TO_AA[c_p])
    aa_t, aa_h = int(ribotriad.CODON_TO_AA[c_t]), int(ribotriad.CODON_TO_AA[c_h])
    aa_s, aa_q = int(ribotriad.CODON_TO_AA[c_s]), int(ribotriad.CODON_TO_AA[c_q])

    def make_split(n_genes: int, fam_offset: int):
        n_sites = n_genes * sites_per_gene
        X = rng.integers(0, 61, size=(n_sites, 7), dtype=np.int32)
        gid = np.repeat(np.arange(n_genes, dtype=np.int32), sites_per_gene)
        if plant_order3:
            # Neutral A-A-A/A-A-A reference cells (8%) ensure neither G-D-L nor T-H-P is dropped as ref
            u = rng.random(n_sites)
            m_ref1 = u < 0.08
            m_ref2 = (u >= 0.08) & (u < 0.16)
            X[m_ref1, 4:7] = [c_a, c_a, c_a]
            X[m_ref2, 3:6] = [c_a, c_a, c_a]
            step = 0.04
            base = 0.16
            m = [(u >= base + i * step) & (u < base + (i + 1) * step) for i in range(8)]
            X[m[0], 4:7] = [c_g, c_d, c_l]
            X[m[1], 4:7] = [c_a, c_v, c_l]
            X[m[2], 4:7] = [c_g, c_v, c_l]
            X[m[3], 4:7] = [c_a, c_d, c_l]
            X[m[4], 3:6] = [c_t, c_h, c_p]
            X[m[5], 3:6] = [c_s, c_q, c_p]
            X[m[6], 3:6] = [c_t, c_q, c_p]
            X[m[7], 3:6] = [c_s, c_h, c_p]

        Xa = ribotriad.CODON_TO_AA[X]
        hit_gdl = ((Xa[:, 4] == aa_g) & (Xa[:, 5] == aa_d) & (Xa[:, 6] == aa_l)).astype(np.float64)
        hit_avl = ((Xa[:, 4] == aa_a) & (Xa[:, 5] == aa_v) & (Xa[:, 6] == aa_l)).astype(np.float64)
        hit_gvl = ((Xa[:, 4] == aa_g) & (Xa[:, 5] == aa_v) & (Xa[:, 6] == aa_l)).astype(np.float64)
        hit_adl = ((Xa[:, 4] == aa_a) & (Xa[:, 5] == aa_d) & (Xa[:, 6] == aa_l)).astype(np.float64)
        hit_thp = ((Xa[:, 3] == aa_t) & (Xa[:, 4] == aa_h) & (Xa[:, 5] == aa_p)).astype(np.float64)
        hit_sqp = ((Xa[:, 3] == aa_s) & (Xa[:, 4] == aa_q) & (Xa[:, 5] == aa_p)).astype(np.float64)
        hit_tqp = ((Xa[:, 3] == aa_t) & (Xa[:, 4] == aa_q) & (Xa[:, 5] == aa_p)).astype(np.float64)
        hit_shp = ((Xa[:, 3] == aa_s) & (Xa[:, 4] == aa_h) & (Xa[:, 5] == aa_p)).astype(np.float64)

        alpha = rng.normal(0.0, 0.25, size=n_genes)[gid]
        eta = -0.1 + alpha
        if plant_order3:
            eta = eta + 1.6 * (hit_gdl + hit_avl - hit_gvl - hit_adl) + 1.6 * (hit_tqp + hit_shp - hit_thp - hit_sqp)
        p_true = expit(eta)
        n_tot = np.clip(rng.pareto(2.0, size=n_sites) * 28.0 + 40.0, 40, 350).astype(np.int32)
        rho = 0.04
        conc = (1.0 - rho) / rho
        p_draw = rng.beta(np.maximum(p_true * conc, 1e-3), np.maximum((1.0 - p_true) * conc, 1e-3))
        k_treat = rng.binomial(n_tot, p_draw).astype(np.int32)
        fams = [f"fam_{fam_offset + g}" for g in range(n_genes)]
        return {"X": X, "k": k_treat, "n": n_tot, "gid": gid, "fams": fams}

    return make_split(n_train_genes, 0), make_split(n_test_genes, n_train_genes)


class TestEncodingAndSplits(unittest.TestCase):
    def test_encode_codon_windows_and_validation(self):
        dna_win = "ATGGGTGGTGATTTGGCTGCT"  # 7 codons = 21 nt
        tok_win = ["AUG", "GGU", "GGU", "GAU", "UUG", "GCU", "GCU"]
        arr1 = ribotriad.encode_codon_windows([dna_win])
        arr2 = ribotriad.encode_codon_windows([tok_win])
        self.assertEqual(arr1.shape, (1, 7))
        np.testing.assert_array_equal(arr1, arr2)

        with self.assertRaises(ValueError):
            ribotriad.encode_codon_windows(["ATGGGT"])
        with self.assertRaises(ValueError):
            ribotriad.encode_codon_windows(["ATGGGTGGTGATTTGTAAGCT"])  # stop codon TAA

    def test_split_hash_determinism(self):
        # Verify deterministic assignment stays invariant across runs
        self.assertIn(ribotriad.ribo_gene_split("YAL001C"), {"DEV", "VAL_DEV", "VAULT_FINAL"})
        self.assertEqual(ribotriad.ribo_gene_split("YAL001C"), ribotriad.ribo_gene_split("YAL001C"))
        self.assertEqual(ribotriad.ribo_gene_split("YGR192C"), ribotriad.ribo_gene_split("YGR192C"))


class TestFrozenScriptParity(unittest.TestCase):
    def test_exact_mathematical_parity_with_frozen_v06(self):
        if not (SCRIPTS_DIR / "ribo_v06_yeast_pass3.py").exists():
            self.skipTest("Frozen repository scripts directory not present")
        if str(SCRIPTS_DIR) not in sys.path:
            sys.path.insert(0, str(SCRIPTS_DIR))

        from ribo_v01_gate import CODON_TO_AA as FROZEN_C2A, estimate_qb_weights as frozen_qb
        from ribo_v02_harmonic_skat_gate import build_sparse_o1_csr as frozen_o1
        from ribo_v06_yeast_pass3 import (
            build_all21_aa_csr as frozen_o2,
            build_triads_csr as frozen_tri2,
            fit_hybrid_lbfgs_logged as frozen_fit,
        )
        from ribo_v06_val_dev_runner import (
            bootstrap_family_contrasts as frozen_boot,
            eval_qll_per_gene_given_offset as frozen_eval_pg,
        )

        tr, te = _simulate_order3_dataset(n_train_genes=50, n_test_genes=40, sites_per_gene=70, seed=123)
        cfg = ribotriad.RiboTriadConfig(min_o1_count=5, min_o2_count=10, min_tri2_count=2)
        pkg_model = ribotriad.RiboTriadModel(cfg).fit(tr["X"], tr["k"], tr["n"], tr["gid"])

        # Reference frozen pipeline on exact same train/test arrays
        X_all = np.vstack([tr["X"], te["X"]])
        tr_mask = np.zeros(len(X_all), dtype=bool)
        tr_mask[: len(tr["X"])] = True
        te_mask = ~tr_mask
        Xa_all = FROZEN_C2A[X_all]
        kt_tr = tr["k"].astype(np.float64)
        nt_tr = tr["n"].astype(np.float64)
        gid_tr = tr["gid"]
        ng_tr = int(gid_tr.max()) + 1

        Z1 = frozen_o1(X_all, tr_mask=tr_mask)
        D_tr0 = np.empty((len(tr["X"]), 0), dtype=np.float64)
        D_rd0 = np.empty(0, dtype=np.float64)
        m0 = frozen_fit(Z1[tr_mask], D_tr0, kt_tr, nt_tr, gid_tr, ng_tr, np.minimum(nt_tr, 25.0), 20.0, D_rd0, max_iter=500, alpha_ridge=1e-6)
        w_tr, rho_frozen = frozen_qb(kt_tr, nt_tr, m0["p"])

        self.assertAlmostEqual(pkg_model.rho_hat_, rho_frozen, places=10)

        m1 = frozen_fit(Z1[tr_mask], D_tr0, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, 40.0, D_rd0, max_iter=2500, alpha_ridge=1e-6, init_alpha=m0["alpha_g"], init_beta_sparse=m0["beta_sparse"])
        D21, _ = frozen_o2(Xa_all, tr_mask, min_cell_n=cfg.min_o2_count)
        Z2 = sparse.hstack([Z1, D21], format="csr")
        r2 = np.concatenate([np.full(Z1.shape[1], 40.0), np.full(D21.shape[1], 200.0)])
        m2 = frozen_fit(Z2[tr_mask], D_tr0, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, r2, D_rd0, max_iter=2500, alpha_ridge=1e-6, init_alpha=m1["alpha_g"], init_beta_sparse=np.concatenate([m1["beta_sparse"], np.zeros(D21.shape[1])]))
        D3, _ = frozen_tri2(Xa_all, tr_mask, list(cfg.triads), min_cell_n=cfg.min_tri2_count)
        Z3 = sparse.hstack([Z2, D3], format="csr")
        r3 = np.concatenate([r2, np.full(D3.shape[1], 50.0)])
        m3 = frozen_fit(Z3[tr_mask], D_tr0, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, r3, D_rd0, max_iter=2500, alpha_ridge=1e-6, init_alpha=m2["alpha_g"], init_beta_sparse=np.concatenate([m2["beta_sparse"], np.zeros(D3.shape[1])]))

        np.testing.assert_allclose(pkg_model.beta_o1_, m1["beta_sparse"], atol=1e-8)
        np.testing.assert_allclose(pkg_model.beta_all_pairs_, m2["beta_sparse"], atol=1e-8)
        np.testing.assert_allclose(pkg_model.beta_ribotriad_, m3["beta_sparse"], atol=1e-8)

        kt_te = te["k"].astype(np.float64)
        nt_te = te["n"].astype(np.float64)
        y_te = kt_te / nt_te
        w_te = nt_te / (1.0 + rho_frozen * np.maximum(nt_te - 1.0, 0.0))
        gid_te = te["gid"]
        ng_te = int(gid_te.max()) + 1

        pg_o1_frozen = frozen_eval_pg(Z1[te_mask].dot(m1["beta_sparse"]), y_te, w_te, gid_te, ng_te)
        pg_o2_frozen = frozen_eval_pg(Z2[te_mask].dot(m2["beta_sparse"]), y_te, w_te, gid_te, ng_te)
        pg_o3_frozen = frozen_eval_pg(Z3[te_mask].dot(m3["beta_sparse"]), y_te, w_te, gid_te, ng_te)

        s1 = pkg_model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="o1")
        s2 = pkg_model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="all_pairs")
        s3 = pkg_model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="ribotriad")

        np.testing.assert_allclose(s1["gene_qll"], pg_o1_frozen, atol=1e-8)
        np.testing.assert_allclose(s2["gene_qll"], pg_o2_frozen, atol=1e-8)
        np.testing.assert_allclose(s3["gene_qll"], pg_o3_frozen, atol=1e-8)
        self.assertAlmostEqual(s3["total_qll"], float(np.sum(pg_o3_frozen)), places=8)

        keep = np.ones(ng_te, dtype=bool)
        boot_frozen = frozen_boot(
            {"all_pairs": pg_o2_frozen, "ribotriad": pg_o3_frozen},
            keep,
            te["fams"],
            [("o3_vs_o2", "ribotriad", "all_pairs")],
            n_boot=250,
            seed=202606,
        )
        boot_pkg = ribotriad.bootstrap_family_contrasts(
            {"all_pairs": s2["gene_qll"], "ribotriad": s3["gene_qll"]},
            te["fams"],
            [("o3_vs_o2", "ribotriad", "all_pairs")],
            n_boot=250,
            seed=202606,
        )
        self.assertEqual(boot_pkg, boot_frozen)


class TestBehaviorEdgeCasesAndCLI(unittest.TestCase):
    def test_planted_order3_and_null_separation(self):
        tr, te = _simulate_order3_dataset(plant_order3=True, seed=7)
        cfg = ribotriad.RiboTriadConfig()
        model = ribotriad.RiboTriadModel(cfg).fit(tr["X"], tr["k"], tr["n"], tr["gid"])
        self.assertTrue(all(v["success"] for v in model.lbfgs_status_.values()))

        s_o1 = model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="o1")
        s_o2 = model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="all_pairs")
        s_o3 = model.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="ribotriad")
        boot = ribotriad.bootstrap_family_contrasts(
            {"o1": s_o1["gene_qll"], "all_pairs": s_o2["gene_qll"], "ribotriad": s_o3["gene_qll"]},
            te["fams"],
            [("o3_vs_o2", "ribotriad", "all_pairs"), ("o3_vs_o1", "ribotriad", "o1")],
            n_boot=400,
        )
        self.assertTrue(boot["o3_vs_o2"]["ci_strictly_pos"])
        self.assertGreater(boot["o3_vs_o1"]["dLL"], boot["o3_vs_o2"]["dLL"])

        top_labels = {row["label"] for row in model.top_motifs("tri2", top_k=10)}
        self.assertIn("(-2,-1,0):G-D-L", top_labels)
        self.assertIn("(-3,-2,-1):T-H-P", top_labels)

        # Negative control under zero planted Order-3 signal
        tr0, te0 = _simulate_order3_dataset(plant_order3=False, seed=9)
        null_model = ribotriad.RiboTriadModel(cfg).fit(tr0["X"], tr0["k"], tr0["n"], tr0["gid"])
        n2 = null_model.score_heldout(te0["X"], te0["k"], te0["n"], te0["gid"], level="all_pairs")
        n3 = null_model.score_heldout(te0["X"], te0["k"], te0["n"], te0["gid"], level="ribotriad")
        self.assertLessEqual(n3["total_qll"] - n2["total_qll"], 0.0)

    def test_empty_blocks_and_arbitrary_gene_ids(self):
        rng = np.random.default_rng(11)
        X = rng.integers(0, 61, size=(120, 7), dtype=np.int32)
        gene_ids = np.array([f"ORF_{i // 30}" for i in range(120)])
        n = np.full(120, 20, dtype=np.int32)
        k = rng.binomial(n, 0.5).astype(np.int32)

        # High thresholds yield zero active columns in pairs/tri2; fit and score must succeed cleanly
        cfg = ribotriad.RiboTriadConfig(min_o1_count=999, min_o2_count=999, min_tri2_count=999)
        m = ribotriad.RiboTriadModel(cfg).fit(X, k, n, gene_ids)
        self.assertEqual(len(m.top_motifs("tri2")), 0)
        res = m.score_heldout(X, k, n, gene_ids, level="ribotriad")
        self.assertEqual(res["n_genes"], 4)
        self.assertTrue(np.isfinite(res["total_qll"]))
        self.assertEqual(m.top_motifs("tri2", top_k=0), [])
        with self.assertRaises(ValueError):
            m.top_motifs("tri2", top_k=-1)

    def test_validation_and_mapping_alignment(self):
        # Negative and out-of-range codon/AA indices rejected
        with self.assertRaises(ValueError):
            ribotriad.build_sparse_indicator_matrix(np.array([-1, 0, 1]), np.array([0, 1]))
        X_neg = np.zeros((10, 7), dtype=np.int32)
        X_neg[0, 0] = -1
        with self.assertRaises(ValueError):
            ribotriad.SparseCodonO1Encoder().fit(X_neg)
        X_oob = np.zeros((10, 7), dtype=np.int32)
        X_oob[0, 6] = 61
        with self.assertRaises(ValueError):
            ribotriad.RiboTriadModel().fit(X_oob, np.ones(10), np.full(10, 2), np.arange(10))

        # Unfitted encoder transform raises RuntimeError
        with self.assertRaises(RuntimeError):
            ribotriad.SparseCodonO1Encoder().transform(np.zeros((4, 7), dtype=np.int32))
        with self.assertRaises(RuntimeError):
            ribotriad.SparseAAPairEncoder().transform(np.zeros((4, 7), dtype=np.int32))
        with self.assertRaises(RuntimeError):
            ribotriad.SparseAATriadEncoder().transform(np.zeros((4, 7), dtype=np.int32))

        # Unsorted string gene_ids + Mapping-based family alignment + length checks
        rng = np.random.default_rng(19)
        X_g = rng.integers(0, 61, size=(40, 7), dtype=np.int32)
        gids = np.array(["G10"] * 20 + ["G2"] * 20)
        n_g = np.full(40, 30, dtype=np.int32)
        k_g = rng.binomial(n_g, 0.5).astype(np.int32)
        m = ribotriad.RiboTriadModel(ribotriad.RiboTriadConfig(min_o1_count=1, min_o2_count=5, min_tri2_count=2)).fit(X_g, k_g, n_g, gids)
        s1 = m.score_heldout(X_g, k_g, n_g, gids, level="o1")
        s3 = m.score_heldout(X_g, k_g, n_g, gids, level="ribotriad")
        self.assertEqual(list(s3["gene_ids"]), ["G10", "G2"])

        fam_map = {"G2": "fam_a", "G10": "fam_b"}
        boot_map = ribotriad.bootstrap_family_contrasts(
            {"o1": s1["gene_qll"], "ribotriad": s3["gene_qll"]},
            fam_map,
            [("o3_vs_o1", "ribotriad", "o1")],
            gene_ids=s3["gene_ids"],
            n_boot=20,
        )
        self.assertEqual(boot_map["o3_vs_o1"]["n_eval_families"], 2)

        with self.assertRaises(ValueError):
            ribotriad.bootstrap_family_contrasts({"a": np.zeros(5)}, ["f", "g"], [("c", "a", "a")])
        with self.assertRaises(ValueError):
            ribotriad.bootstrap_family_contrasts(
                {"a": np.zeros(2)}, ["f", "g"], [("c", "a", "a")], gene_keep_mask=np.array([True, False, True])
            )

    def test_phase2_position_covariate_deviance_and_motif_table(self):
        rng = np.random.default_rng(77)

        def make_variable_length_split(n_genes: int, fam_offset: int):
            lengths = [60 if g % 2 == 0 else 180 for g in range(n_genes)]
            n_sites = sum(lengths)
            tr, _ = _simulate_order3_dataset(
                n_train_genes=1, n_test_genes=1, sites_per_gene=n_sites, plant_order3=True, seed=77 + fam_offset
            )
            X = tr["X"]
            n_tot = tr["n"]
            gid = np.concatenate([np.full(L, g, dtype=np.int32) for g, L in enumerate(lengths)])
            dist_start = np.concatenate([np.arange(L, dtype=np.float64) for L in lengths])
            dist_stop = np.concatenate([np.arange(L - 1, -1, -1, dtype=np.float64) for L in lengths])
            p_old = np.clip(tr["k"] / np.maximum(n_tot, 1), 0.02, 0.98)
            eta = (
                np.log(p_old / (1.0 - p_old))
                + 1.5 * np.exp(-dist_start / 20.0)
                + 1.0 * np.exp(-dist_stop / 15.0)
            )
            k_new = rng.binomial(n_tot, expit(eta)).astype(np.int32)
            return {
                "X": X,
                "k": k_new,
                "n": n_tot,
                "gid": gid,
                "ds": dist_start,
                "de": dist_stop,
                "fams": [f"fam_{fam_offset + g}" for g in range(n_genes)],
            }

        tr_g = make_variable_length_split(60, 0)
        te_g = make_variable_length_split(40, 100)
        m_nopos = ribotriad.RiboTriadModel().fit(tr_g["X"], tr_g["k"], tr_g["n"], tr_g["gid"])
        m_pos = ribotriad.RiboTriadModel().fit(
            tr_g["X"], tr_g["k"], tr_g["n"], tr_g["gid"], pos_coords=(tr_g["ds"], tr_g["de"])
        )

        s_nopos = m_nopos.score_heldout(te_g["X"], te_g["k"], te_g["n"], te_g["gid"])
        s_pos = m_pos.score_heldout(
            te_g["X"], te_g["k"], te_g["n"], te_g["gid"], pos_coords=(te_g["ds"], te_g["de"])
        )
        # Absorbing absolute 5'/3' polarity ramps reduces overdispersion and raises deviance & per-gene r
        self.assertLess(m_pos.rho_hat_, m_nopos.rho_hat_)
        self.assertGreater(s_pos["deviance_explained"], s_nopos["deviance_explained"])
        self.assertGreater(s_pos["gene_pearson_r_median"], s_nopos["gene_pearson_r_median"])
        self.assertGreater(s_pos["gene_pearson_r_median"], 0.1)
        # At matched site weights (common rho_hat), position-aware model gains substantial held-out QLL
        off_nopos = m_nopos.predict_offset(te_g["X"])
        s_nopos_matched = ribotriad.eval_heldout_qll(
            off_nopos, te_g["k"], te_g["n"], te_g["gid"], rho_hat=m_pos.rho_hat_
        )
        self.assertGreater(s_pos["total_qll"], s_nopos_matched["total_qll"] + 50.0)
        self.assertIn("null_qll", s_pos)
        self.assertIn("saturated_qll", s_pos)

        # Mismatched pos_coords flag must raise cleanly
        with self.assertRaises(ValueError):
            m_pos.score_heldout(te_g["X"], te_g["k"], te_g["n"], te_g["gid"])
        with self.assertRaises(ValueError):
            m_nopos.score_heldout(
                te_g["X"], te_g["k"], te_g["n"], te_g["gid"], pos_coords=(te_g["ds"], te_g["de"])
            )

        # Shrunken total per-motif decomposition sum identity
        tbl_epa = m_pos.motif_effect_table(triad="epa", sort_by="total", top_k=20)
        self.assertGreater(len(tbl_epa), 0)
        for row in tbl_epa:
            self.assertTrue(row["is_shrunken"])
            self.assertAlmostEqual(
                row["shrunken_o1_aa_mean"] + row["shrunken_o2_pair_sum"] + row["shrunken_o3_residual"],
                row["shrunken_total_log_odds"],
                delta=5e-3,
            )
            self.assertAlmostEqual(
                row["shrunken_total_fold_change"], float(np.exp(row["shrunken_total_log_odds"])), delta=5e-3
            )

        # Proximal window & top_motifs with pos_coords active
        tbl_prox = m_pos.motif_effect_table(triad="proximal", sort_by="o3", top_k=10)
        self.assertGreater(len(tbl_prox), 0)
        top_with_pos = m_pos.top_motifs("pairs", top_k=5)
        self.assertEqual(len(top_with_pos), 5)

        # make_position_basis & eval_heldout_qll edge validation
        basis = ribotriad.make_position_basis(np.array([0.0, 15.0, 200.0]), np.array([100.0, 10.0, 0.0]))
        self.assertEqual(basis.shape, (3, 5))
        with self.assertRaises(ValueError):
            ribotriad.make_position_basis(np.array([0.5, 1.0]), np.array([1.0]))
        with self.assertRaises(ValueError):
            ribotriad.make_position_basis(np.array([-0.1]), np.array([1.0]))
        with self.assertRaises(ValueError):
            ribotriad.make_position_basis(np.array([1.0]), np.array([np.nan]))
        with self.assertRaises(ValueError):
            ribotriad.eval_heldout_qll(np.zeros(4), np.ones(4), np.full(4, 5), np.arange(4), rho_hat=-0.1)
        small_qll = ribotriad.eval_heldout_qll(np.zeros(4), np.ones(4), np.full(4, 5), np.arange(4), rho_hat=0.05)
        self.assertEqual(small_qll["n_corr_genes"], 0)

    def test_refit_motifs_heldout_unshrunken_recovery(self):
        tr, te = _simulate_order3_dataset(n_train_genes=80, n_test_genes=80, sites_per_gene=120, seed=55)
        ds_tr = np.tile(np.arange(120, dtype=np.float64), 80)
        de_tr = np.tile(np.arange(119, -1, -1, dtype=np.float64), 80)
        ds_te = np.tile(np.arange(120, dtype=np.float64), 80)
        de_te = np.tile(np.arange(119, -1, -1, dtype=np.float64), 80)

        # Cover fit_cv + refit_motifs_heldout with pos_coords and proximal triad
        fam_tr = {g: tr["fams"][g] for g in range(80)}
        fam_te = {g: te["fams"][g] for g in range(80)}
        m_cv = ribotriad.RiboTriadModel().fit_cv(
            tr["X"], tr["k"], tr["n"], tr["gid"],
            family_id=fam_tr, pos_coords=(ds_tr, de_tr),
            ridge_o2_grid=(50.0, 200.0), ridge_tri2_grid=(25.0, 100.0), n_folds=3,
        )
        shrunk = {row["motif"]: row for row in m_cv.motif_effect_table(triad="epa", sort_by="total", top_k=200)}
        refit = m_cv.refit_motifs_heldout(
            ["G-D-L", "G-V-L"],
            te["X"], te["k"], te["n"], te["gid"],
            family_id=fam_te, triad="epa", pos_coords=(ds_te, de_te),
            n_boot=60, seed=42,
        )
        by_m = {row["motif"]: row for row in refit}
        for m in ("G-D-L", "G-V-L"):
            self.assertFalse(by_m[m]["is_shrunken"])
            self.assertGreater(by_m[m]["n_heldout_sites"], 0)
            self.assertGreater(by_m[m]["n_contrast_genes"], 0)
            self.assertEqual(by_m[m]["n_boot_valid"], 60)
            self.assertEqual(by_m[m]["boot_dropped_frac"], 0.0)
            self.assertTrue(by_m[m]["boot_ci_reliable"])
            self.assertGreaterEqual(by_m[m]["boot_success_rate"], 0.95)
            if m in shrunk:
                self.assertGreater(
                    abs(by_m[m]["unshrunken_log_odds"]),
                    abs(shrunk[m]["shrunken_total_log_odds"]) - 0.15,
                )
        self.assertGreater(by_m["G-D-L"]["log_odds_ci95"][0], 0.8)
        self.assertLess(by_m["G-V-L"]["log_odds_ci95"][1], -0.8)

        prox_refit = m_cv.refit_motifs_heldout(
            ["T-H-P", "T-Q-P"], te["X"], te["k"], te["n"], te["gid"],
            family_id=fam_te, triad="proximal", pos_coords=(ds_te, de_te), n_boot=40, seed=7,
        )
        self.assertLess(prox_refit[0]["unshrunken_log_odds"], 0.0)
        self.assertGreater(prox_refit[1]["unshrunken_log_odds"], 0.0)

        # Absent motif and single-site zero-contrast gene must return None (never fabricated CI)
        X_edge = te["X"][:205].copy()
        k_edge = te["k"][:205].copy()
        n_edge = te["n"][:205].copy()
        g_edge = np.concatenate([te["gid"][:200], np.full(5, 999, dtype=np.int32)])
        # Ensure W-W-W does not appear in background genes, and set single-gene 999 sites all to Y-Y-Y (no contrast)
        c_y = ribotriad.CODON_TO_IDX["TAC"]
        X_edge[:200, 4:7] = ribotriad.CODON_TO_IDX["GCT"]
        X_edge[200:, 4:7] = c_y
        # Plant rare F-F-F solely inside family 0 (gene 0) with within-gene contrast
        c_f = ribotriad.CODON_TO_IDX["TTT"]
        X_edge[:8, 4:7] = c_f
        ds_e = np.tile(np.arange(205, dtype=np.float64), 1)
        de_e = np.tile(np.arange(204, -1, -1, dtype=np.float64), 1)
        m_nopos = ribotriad.RiboTriadModel().fit(tr["X"], tr["k"], tr["n"], tr["gid"])
        edge_res = {
            r["motif"]: r
            for r in m_nopos.refit_motifs_heldout(
                ["W-W-W", "Y-Y-Y", "F-F-F"], X_edge, k_edge, n_edge, g_edge, n_boot=25, seed=3
            )
        }
        self.assertEqual(edge_res["W-W-W"]["n_heldout_sites"], 0)
        self.assertIsNone(edge_res["W-W-W"]["unshrunken_log_odds"])
        self.assertEqual(edge_res["W-W-W"]["log_odds_ci95"], [None, None])
        self.assertEqual(edge_res["W-W-W"]["boot_dropped_frac"], 1.0)
        self.assertFalse(edge_res["W-W-W"]["boot_ci_reliable"])
        self.assertEqual(edge_res["Y-Y-Y"]["n_heldout_genes"], 1)
        self.assertEqual(edge_res["Y-Y-Y"]["n_contrast_genes"], 0)
        self.assertIsNone(edge_res["Y-Y-Y"]["unshrunken_log_odds"])
        self.assertEqual(edge_res["Y-Y-Y"]["boot_dropped_frac"], 1.0)
        self.assertFalse(edge_res["Y-Y-Y"]["boot_ci_reliable"])
        self.assertEqual(edge_res["F-F-F"]["n_contrast_genes"], 1)
        self.assertLess(edge_res["F-F-F"]["n_boot_valid"], 25)
        self.assertGreater(edge_res["F-F-F"]["boot_dropped_frac"], 0.05)
        self.assertFalse(edge_res["F-F-F"]["boot_ci_reliable"])

        # Validation guards including pos_coords mismatch and max_dropped_frac
        with self.assertRaises(ValueError):
            m_nopos.refit_motifs_heldout(["G-D-L"], X_edge, k_edge, n_edge, g_edge, max_dropped_frac=-0.1)
        with self.assertRaises(ValueError):
            m_nopos.refit_motifs_heldout(["G-D-L"], X_edge, k_edge, n_edge, g_edge, max_dropped_frac=1.5)
        with self.assertRaises(ValueError):
            m_cv.refit_motifs_heldout(["G-D-L"], te["X"], te["k"], te["n"], te["gid"])
        with self.assertRaises(ValueError):
            m_nopos.refit_motifs_heldout(["G-D-L"], X_edge, k_edge, n_edge, g_edge, pos_coords=(ds_e, de_e))
        with self.assertRaises(ValueError):
            m_nopos.refit_motifs_heldout(["G-D-L", "G-D-L"], X_edge, k_edge, n_edge, g_edge)
        with self.assertRaises(ValueError):
            m_nopos.refit_motifs_heldout(["G-X-L"], X_edge, k_edge, n_edge, g_edge)
        with self.assertRaises(ValueError):
            m_nopos.refit_motifs_heldout(["G-D-L"], X_edge, k_edge, n_edge, g_edge, triad="bad")
        bad_fams = ["A" if i == 0 else "B" for i in range(len(X_edge))]
        with self.assertRaises(ValueError):
            m_nopos.refit_motifs_heldout(["G-D-L"], X_edge, k_edge, n_edge, g_edge, family_id=bad_fams)

    def test_fit_cv_adaptive_ridge_and_null_vs_signal(self):
        tr, te = _simulate_order3_dataset(n_train_genes=60, n_test_genes=40, sites_per_gene=80, seed=101)
        fam_map = {g: tr["fams"][g] for g in range(60)}
        m_cv = ribotriad.RiboTriadModel().fit_cv(
            tr["X"], tr["k"], tr["n"], tr["gid"],
            family_id=fam_map,
            ridge_o2_grid=(50.0, 200.0),
            ridge_tri2_grid=(25.0, 200.0),
            n_folds=3,
        )
        self.assertIn(m_cv.cv_scores_["ridge_o2"], (50.0, 200.0))
        self.assertIn(m_cv.cv_scores_["ridge_tri2"], (25.0, 200.0))
        s3 = m_cv.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="ribotriad")
        s2 = m_cv.score_heldout(te["X"], te["k"], te["n"], te["gid"], level="all_pairs")
        self.assertGreater(s3["total_qll"], s2["total_qll"])

        # Empty grid and split-gene family_id rejected upfront
        with self.assertRaises(ValueError):
            ribotriad.RiboTriadModel().fit_cv(tr["X"], tr["k"], tr["n"], tr["gid"], ridge_o2_grid=())
        bad_fams = ["A" if i == 0 else "B" for i in range(len(tr["X"]))]
        with self.assertRaises(ValueError):
            ribotriad.RiboTriadModel().fit_cv(tr["X"], tr["k"], tr["n"], tr["gid"], family_id=bad_fams)

    def test_cli_version_and_demo_json(self):
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = cli_main(["--version"])
        self.assertEqual(rc, 0)
        self.assertIn(ribotriad.__version__, buf.getvalue())

        buf2 = io.StringIO()
        with redirect_stdout(buf2):
            rc2 = cli_main(["demo", "--json"])
        self.assertEqual(rc2, 0)
        payload = json.loads(buf2.getvalue())
        self.assertTrue(payload["ribotriad_vs_all_pairs"]["ci_strictly_pos"])
        demo_top = {row["label"]: row["weight"] for row in payload["top_tri2_motifs"]}
        self.assertIn("(-2,-1,0):G-D-L", demo_top)
        self.assertGreater(demo_top["(-2,-1,0):G-D-L"], 0.5)


if __name__ == "__main__":
    unittest.main()
