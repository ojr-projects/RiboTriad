#!/usr/bin/env python3
"""PyTorch CUDA GPU Worker for Leak-Free Riboformer & 3-Seed MLP Comparators (P2.3d).

Runs under `/home/oliver/micromamba/envs/spliceai/bin/python3` (`torch 2.6.0+cu124` + CUDA).
ZERO published Riboformer weights are ever loaded; every network is randomly initialized
and trained strictly from scratch on DEV + VAL_DEV genes with family-grouped inner
validation early stopping, then evaluated on VAULT_FINAL.
"""

from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np
from scipy.special import expit
import torch
import torch.nn as nn
import torch.nn.functional as F


def eval_qll_given_offset(
    off_te: np.ndarray,
    y_te: np.ndarray,
    w_te: np.ndarray,
    gid_te: np.ndarray,
    ng_te: int,
) -> float:
    """Profile unseen gene intercepts via 10 Newton steps matching RiboTriad eval_heldout_qll."""
    a_te = np.zeros(ng_te, dtype=np.float64)
    for _ in range(10):
        p = expit(np.clip(a_te[gid_te] + off_te, -12.0, 12.0))
        v = w_te * np.maximum(p * (1.0 - p), 1e-5)
        r = w_te * (y_te - p)
        a_te += np.clip(
            np.bincount(gid_te, weights=r, minlength=ng_te)
            / np.maximum(np.bincount(gid_te, weights=v, minlength=ng_te) + 1e-4, 1e-12),
            -2.0,
            2.0,
        )
    p = np.clip(expit(np.clip(a_te[gid_te] + off_te, -12.0, 12.0)), 1e-7, 1.0 - 1e-7)
    return float(np.sum(w_te * (y_te * np.log(p) + (1.0 - y_te) * np.log(1.0 - p))))


class RiboformerMHA(nn.Module):
    """Exact Keras-equivalent MultiHeadAttention(num_heads=10, key_dim=8, embed_dim=8)."""

    def __init__(self, embed_dim: int = 8, num_heads: int = 10, key_dim: int = 8, ff_dim: int = 64, dropout: float = 0.1):
        super().__init__()
        self.num_heads = num_heads
        self.key_dim = key_dim
        inner_dim = num_heads * key_dim
        self.q_proj = nn.Linear(embed_dim, inner_dim)
        self.k_proj = nn.Linear(embed_dim, inner_dim)
        self.v_proj = nn.Linear(embed_dim, inner_dim)
        self.out_proj = nn.Linear(inner_dim, embed_dim)
        self.drop = nn.Dropout(dropout)
        self.norm = nn.LayerNorm(embed_dim, eps=1e-6)
        self.mlp = nn.Sequential(nn.Linear(embed_dim, ff_dim), nn.ReLU(), nn.Linear(ff_dim, embed_dim))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        B, T, _ = x.shape
        q = self.q_proj(x).view(B, T, self.num_heads, self.key_dim).transpose(1, 2)
        k = self.k_proj(x).view(B, T, self.num_heads, self.key_dim).transpose(1, 2)
        v = self.v_proj(x).view(B, T, self.num_heads, self.key_dim).transpose(1, 2)
        att = torch.matmul(q, k.transpose(-2, -1)) / math.sqrt(self.key_dim)
        att = F.softmax(att, dim=-1)
        ctx = torch.matmul(att, v).transpose(1, 2).contiguous().view(B, T, self.num_heads * self.key_dim)
        mha_out = self.drop(self.out_proj(ctx)) + x
        return self.mlp(self.norm(mha_out))


class RiboformerNet(nn.Module):
    """From-scratch PyTorch implementation of Shao et al. (Nat Commun 2024) Riboformer."""

    def __init__(self, wsize: int = 40, vocab_size: int = 64, embed_dim: int = 8, n_genes_fe: int = 1, nonneg_head: bool = False):
        super().__init__()
        self.wsize = wsize
        self.nonneg_head = nonneg_head
        self.tok_emb = nn.Embedding(vocab_size, embed_dim)
        self.pos_emb = nn.Embedding(wsize, embed_dim)

        # ConvTower('2D', [32,32,32,32,32], k=5) + BN
        c2_layers = []
        in_c = 1
        for _ in range(5):
            c2_layers += [nn.Conv2d(in_c, 32, kernel_size=5, padding=2), nn.ReLU(), nn.BatchNorm2d(32)]
            in_c = 32
        self.conv_tower1 = nn.Sequential(*c2_layers)

        # ConvTower('1D', [32,32,32,32,8], k=9) + BN
        c1_layers = []
        in_1d = 1
        for f_out in (32, 32, 32, 32, 8):
            c1_layers += [nn.Conv1d(in_1d, f_out, kernel_size=9, padding=4), nn.ReLU(), nn.BatchNorm1d(f_out)]
            in_1d = f_out
        self.conv_tower2 = nn.Sequential(*c1_layers)

        self.tx1 = RiboformerMHA(embed_dim=embed_dim, num_heads=10, key_dim=8, ff_dim=64, dropout=0.1)
        self.tx2 = RiboformerMHA(embed_dim=embed_dim, num_heads=10, key_dim=8, ff_dim=64, dropout=0.1)

        self.head1 = nn.Sequential(nn.Flatten(), nn.Dropout(0.4), nn.Linear(wsize * embed_dim, 32), nn.ReLU())
        self.head2 = nn.Sequential(nn.Flatten(), nn.Dropout(0.4), nn.Linear(wsize * embed_dim, 32), nn.ReLU())
        self.final_dense = nn.Linear(32, 1)
        self.ag = nn.Embedding(max(n_genes_fe, 1), 1)
        nn.init.zeros_(self.ag.weight)

    def forward_seq_exp(self, seq_idx: torch.Tensor, exp_prof: torch.Tensor) -> torch.Tensor:
        B = seq_idx.shape[0]
        pos_ids = torch.arange(self.wsize, device=seq_idx.device).unsqueeze(0).expand(B, self.wsize)
        emb = self.tok_emb(seq_idx) + self.pos_emb(pos_ids)  # (B, 40, 8)
        x = emb.unsqueeze(1)  # (B, 1, 40, 8) -> Conv2d
        x = self.conv_tower1(x)  # (B, 32, 40, 8)
        x = x.mean(dim=1)  # reduce mean across channel dim -> (B, 40, 8) matching Keras axis=-1
        x = self.tx1(x)
        x = self.head1(x)

        y = exp_prof.unsqueeze(1)  # (B, 1, 40) -> Conv1d
        y = self.conv_tower2(y).transpose(1, 2)  # (B, 40, 8)
        y = self.tx2(y)
        y = self.head2(y)

        out = self.final_dense(x * y).squeeze(-1)
        return F.relu(out) if self.nonneg_head else out


class SeqPosMLP(nn.Module):
    """3-seed PyTorch Sequence+Position MLP baseline matched to RiboTriad inputs."""

    def __init__(self, in_dim: int, n_genes_fe: int, hidden: Tuple[int, int] = (128, 64)):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(in_dim, hidden[0]),
            nn.ReLU(),
            nn.Dropout(0.1),
            nn.Linear(hidden[0], hidden[1]),
            nn.ReLU(),
            nn.Linear(hidden[1], 1),
        )
        self.ag = nn.Embedding(n_genes_fe, 1)
        nn.init.zeros_(self.ag.weight)

    def forward_seq(self, x: torch.Tensor) -> torch.Tensor:
        return self.net(x).squeeze(-1)


def build_seqpos_features(X7: np.ndarray, ds: np.ndarray, de: np.ndarray) -> np.ndarray:
    """One-hot 7x61 codons (427) + 5 absolute start/stop position basis features (432)."""
    N = len(X7)
    out = np.zeros((N, 7 * 61 + 5), dtype=np.float32)
    rows = np.arange(N)
    for j in range(7):
        out[rows, j * 61 + X7[:, j]] = 1.0
    pos_b = 7 * 61
    out[:, pos_b + 0] = np.exp(-ds / 15.0)
    out[:, pos_b + 1] = np.exp(-ds / 60.0)
    out[:, pos_b + 2] = np.log1p(ds) / np.log1p(500.0)
    out[:, pos_b + 3] = np.exp(-de / 15.0)
    out[:, pos_b + 4] = np.exp(-de / 60.0)
    return out


def predict_batched_rf(model: RiboformerNet, device: torch.device, seq: np.ndarray, exp: np.ndarray, bs: int = 2048) -> np.ndarray:
    model.eval()
    preds = []
    with torch.no_grad():
        for i in range(0, len(seq), bs):
            sb = torch.from_numpy(seq[i : i + bs]).long().to(device)
            eb = torch.from_numpy(exp[i : i + bs]).float().to(device)
            preds.append(model.forward_seq_exp(sb, eb).cpu().numpy())
    return np.concatenate(preds).astype(np.float64)


def train_riboformer_density(
    device: torch.device,
    seq_tr: np.ndarray, exp_tr: np.ndarray, y_tr: np.ndarray,
    seq_val: np.ndarray, exp_val: np.ndarray, y_val: np.ndarray,
    seq_te: np.ndarray, exp_te: np.ndarray,
    seed: int, epochs: int = 12, bs: int = 512,
) -> Tuple[np.ndarray, float]:
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = RiboformerNet(wsize=seq_tr.shape[1], vocab_size=64, embed_dim=8, nonneg_head=False).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=5e-4, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    best_val = float("inf")
    best_te = np.zeros(len(seq_te), dtype=np.float64)
    n_tr = len(seq_tr)
    rng = np.random.default_rng(seed)

    for _ in range(epochs):
        model.train()
        perm = rng.permutation(n_tr)
        for i in range(0, n_tr, bs):
            idx = perm[i : i + bs]
            sb = torch.from_numpy(seq_tr[idx]).long().to(device)
            eb = torch.from_numpy(exp_tr[idx]).float().to(device)
            yb = torch.from_numpy(y_tr[idx]).float().to(device)
            opt.zero_grad()
            pred = model.forward_seq_exp(sb, eb)
            loss = F.mse_loss(pred, yb)
            loss.backward()
            opt.step()
        sched.step()
        pv = predict_batched_rf(model, device, seq_val, exp_val)
        v_mse = float(np.mean((pv - y_val) ** 2))
        if v_mse < best_val:
            best_val = v_mse
            best_te = predict_batched_rf(model, device, seq_te, exp_te)
    return best_te, best_val


def train_riboformer_qll(
    device: torch.device,
    seq_tr: np.ndarray, exp_tr: np.ndarray, y_tr: np.ndarray, w_tr: np.ndarray, gid_tr: np.ndarray, ng_tr: int,
    seq_val: np.ndarray, exp_val: np.ndarray, y_val: np.ndarray, w_val: np.ndarray, gid_val: np.ndarray, ng_val: int,
    seq_te: np.ndarray, exp_te: np.ndarray,
    seed: int, epochs: int = 12, bs: int = 512,
) -> Tuple[np.ndarray, float]:
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = RiboformerNet(wsize=seq_tr.shape[1], vocab_size=64, embed_dim=8, n_genes_fe=ng_tr, nonneg_head=False).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=5e-4, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    best_qll = -float("inf")
    best_te = np.zeros(len(seq_te), dtype=np.float64)
    n_tr = len(seq_tr)
    rng = np.random.default_rng(seed)

    for _ in range(epochs):
        model.train()
        perm = rng.permutation(n_tr)
        for i in range(0, n_tr, bs):
            idx = perm[i : i + bs]
            sb = torch.from_numpy(seq_tr[idx]).long().to(device)
            eb = torch.from_numpy(exp_tr[idx]).float().to(device)
            gb = torch.from_numpy(gid_tr[idx]).long().to(device)
            yb = torch.from_numpy(y_tr[idx]).float().to(device)
            wb = torch.from_numpy(w_tr[idx]).float().to(device)
            opt.zero_grad()
            eta = model.forward_seq_exp(sb, eb) + model.ag(gb).squeeze(-1)
            bce = F.binary_cross_entropy_with_logits(eta, yb, reduction="none")
            loss = torch.mean(wb * bce) + 1e-6 * torch.mean(model.ag.weight ** 2)
            loss.backward()
            opt.step()
        sched.step()
        pv = predict_batched_rf(model, device, seq_val, exp_val)
        vq = eval_qll_given_offset(pv, y_val, w_val, gid_val, ng_val)
        if vq > best_qll:
            best_qll = vq
            best_te = predict_batched_rf(model, device, seq_te, exp_te)
    return best_te, best_qll


def train_mlp_seed(
    device: torch.device,
    X_tr: np.ndarray, y_tr: np.ndarray, w_tr: np.ndarray, gid_tr: np.ndarray, ng_tr: int,
    X_val: np.ndarray, y_val: np.ndarray, w_val: np.ndarray, gid_val: np.ndarray, ng_val: int,
    X_te: np.ndarray, seed: int, wd: float = 1e-4, epochs: int = 16, bs: int = 1024,
) -> Tuple[np.ndarray, float]:
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = SeqPosMLP(X_tr.shape[1], n_genes_fe=ng_tr).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=wd)
    best_qll = -float("inf")
    best_te = np.zeros(len(X_te), dtype=np.float64)
    n_tr = len(X_tr)
    rng = np.random.default_rng(seed)

    def pred_mlp(arr: np.ndarray) -> np.ndarray:
        model.eval()
        out = []
        with torch.no_grad():
            for j in range(0, len(arr), 4096):
                xb = torch.from_numpy(arr[j : j + 4096]).float().to(device)
                out.append(model.forward_seq(xb).cpu().numpy())
        return np.concatenate(out).astype(np.float64)

    for _ in range(epochs):
        model.train()
        perm = rng.permutation(n_tr)
        for i in range(0, n_tr, bs):
            idx = perm[i : i + bs]
            xb = torch.from_numpy(X_tr[idx]).float().to(device)
            gb = torch.from_numpy(gid_tr[idx]).long().to(device)
            yb = torch.from_numpy(y_tr[idx]).float().to(device)
            wb = torch.from_numpy(w_tr[idx]).float().to(device)
            opt.zero_grad()
            eta = model.forward_seq(xb) + model.ag(gb).squeeze(-1)
            bce = F.binary_cross_entropy_with_logits(eta, yb, reduction="none")
            loss = torch.mean(wb * bce) + 1e-6 * torch.mean(model.ag.weight ** 2)
            loss.backward()
            opt.step()
        pv = pred_mlp(X_val)
        vq = eval_qll_given_offset(pv, y_val, w_val, gid_val, ng_val)
        if vq > best_qll:
            best_qll = vq
            best_te = pred_mlp(X_te)
    return best_te, best_qll


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--in-npz", required=True)
    parser.add_argument("--out-npz", required=True)
    args = parser.parse_args()

    t0 = time.time()
    d = np.load(args.in_npz, allow_pickle=False)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    X40_tr, exp_tr = d["X40_tr"], d["exp_tr"]
    X40_te, exp_te = d["X40_te"], d["exp_te"]
    y_tr, w_tr, gid_tr = d["y_tr"], d["w_tr"], d["gid_tr"]
    in_tr_mask = d["inner_tr_mask"].astype(bool)
    in_val_mask = ~in_tr_mask

    # Remap inner train and inner val gene IDs cleanly to contiguous 0..G-1
    _, g_tr_idx = np.unique(gid_tr[in_tr_mask], return_inverse=True)
    _, g_val_idx = np.unique(gid_tr[in_val_mask], return_inverse=True)
    ng_tr = int(g_tr_idx.max()) + 1
    ng_val = int(g_val_idx.max()) + 1

    # 1. From-scratch Riboformer cross-replicate density predictor (if rep1/rep2 available)
    has_xrep = bool(int(d["has_xrep"][0]))
    if has_xrep:
        mu_t2, mse_t2 = train_riboformer_density(
            device,
            X40_tr[in_tr_mask], exp_tr[in_tr_mask], d["yt2_tr"][in_tr_mask],
            X40_tr[in_val_mask], exp_tr[in_val_mask], d["yt2_tr"][in_val_mask],
            X40_te, exp_te, seed=202621,
        )
        mu_c2, mse_c2 = train_riboformer_density(
            device,
            X40_tr[in_tr_mask], exp_tr[in_tr_mask], d["yc2_tr"][in_tr_mask],
            X40_tr[in_val_mask], exp_tr[in_val_mask], d["yc2_tr"][in_val_mask],
            X40_te, exp_te, seed=202622,
        )
        eta_rf_xrep = np.log(np.maximum(np.expm1(mu_t2), 0.0) + 0.05) - np.log(np.maximum(np.expm1(mu_c2), 0.0) + 0.05)
    else:
        eta_rf_xrep = np.zeros(len(X40_te), dtype=np.float64)
        mse_t2, mse_c2 = -1.0, -1.0

    # 2. From-scratch Riboformer end-to-end QLL (strictly zero test-site denominator info)
    exp_qll_tr = exp_tr if has_xrep else np.ones_like(exp_tr, dtype=np.float32)
    exp_qll_te = exp_te if has_xrep else np.ones_like(exp_te, dtype=np.float32)
    eta_rf_qll, val_rf_qll = train_riboformer_qll(
        device,
        X40_tr[in_tr_mask], exp_qll_tr[in_tr_mask], y_tr[in_tr_mask], w_tr[in_tr_mask], g_tr_idx, ng_tr,
        X40_tr[in_val_mask], exp_qll_tr[in_val_mask], y_tr[in_val_mask], w_tr[in_val_mask], g_val_idx, ng_val,
        X40_te, exp_qll_te, seed=202623,
    )

    # 3. 3-Seed Sequence+Position MLP (matched to RiboTriad O1+pos features)
    F_tr = build_seqpos_features(d["X7_tr"], d["ds_tr"], d["de_tr"])
    F_te = build_seqpos_features(d["X7_te"], d["ds_te"], d["de_te"])
    seed_preds = []
    seed_vals = []
    for sd in (101, 202, 303):
        p_s, v_s = train_mlp_seed(
            device,
            F_tr[in_tr_mask], y_tr[in_tr_mask], w_tr[in_tr_mask], g_tr_idx, ng_tr,
            F_tr[in_val_mask], y_tr[in_val_mask], w_tr[in_val_mask], g_val_idx, ng_val,
            F_te, seed=sd,
        )
        seed_preds.append(p_s)
        seed_vals.append(v_s)
    eta_mlp_3seed = np.mean(seed_preds, axis=0)

    np.savez_compressed(
        args.out_npz,
        eta_riboformer_xrep=eta_rf_xrep,
        eta_riboformer_qll=eta_rf_qll,
        eta_mlp_3seed=eta_mlp_3seed,
        eta_mlp_per_seed=np.stack(seed_preds, axis=0),
        meta_json=np.array([json.dumps({
            "device": str(device),
            "mse_t2_val": round(mse_t2, 5),
            "mse_c2_val": round(mse_c2, 5),
            "rf_qll_val": round(val_rf_qll, 2),
            "mlp_seed_val_qll": [round(x, 2) for x in seed_vals],
            "elapsed_sec": round(time.time() - t0, 2),
        })]),
    )


if __name__ == "__main__":
    main()
