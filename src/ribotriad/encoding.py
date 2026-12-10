"""Genetic-code maps, deterministic hash splits, and sparse sequence encoders."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from itertools import combinations
from typing import Iterable, List, Optional, Sequence, Tuple, Union

import numpy as np
from scipy import sparse

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
CODONS_61: Tuple[str, ...] = tuple(sorted(CODON_TABLE.keys()))
CODON_TO_IDX = {c: i for i, c in enumerate(CODONS_61)}
AA_20: Tuple[str, ...] = tuple(sorted(set(CODON_TABLE.values())))
AA_TO_IDX = {a: i for i, a in enumerate(AA_20)}

G6_MAP = {
    "D": 0, "E": 0,
    "K": 1, "R": 1, "H": 1,
    "P": 2, "G": 2,
    "A": 3, "V": 3, "I": 3, "L": 3, "M": 3,
    "S": 4, "T": 4, "N": 4, "Q": 4, "C": 4,
    "F": 5, "W": 5, "Y": 5,
}
G6_NAMES = ("Acidic", "Basic", "ProGly", "Hydrophob", "Polar", "Aromatic")

CODON_TO_AA = np.array([AA_TO_IDX[CODON_TABLE[c]] for c in CODONS_61], dtype=np.int32)
CODON_TO_G6 = np.array([G6_MAP[CODON_TABLE[c]] for c in CODONS_61], dtype=np.int32)
AA_TO_G6 = np.array([G6_MAP[a] for a in AA_20], dtype=np.int32)


def ribo_gene_split(gene_id: str, salt: str = "weft_ribo_v01") -> str:
    """Assign an ORF deterministically to DEV, VAL_DEV, or VAULT_FINAL by SHA256 hash."""
    h = int(hashlib.sha256(f"{salt}:{gene_id}".encode("utf-8")).hexdigest()[:8], 16) % 100
    if h < 50:
        return "DEV"
    if h < 75:
        return "VAL_DEV"
    return "VAULT_FINAL"


def encode_codon_windows(windows: Iterable[Union[str, Sequence[str]]]) -> np.ndarray:
    """Convert 21-nt DNA strings or 7-codon sequences into an `(N, 7)` int32 codon index array."""
    rows: List[List[int]] = []
    for item in windows:
        if isinstance(item, str):
            seq = item.strip().upper().replace("U", "T")
            if len(seq) != 21:
                raise ValueError(f"Expected 21-nt window string, got length {len(seq)}: {item!r}")
            cods = [seq[3 * j: 3 * j + 3] for j in range(7)]
        else:
            if len(item) != 7:
                raise ValueError(f"Expected 7-codon window sequence, got length {len(item)}")
            cods = [str(c).strip().upper().replace("U", "T") for c in item]
        row: List[int] = []
        for cod in cods:
            idx = CODON_TO_IDX.get(cod)
            if idx is None:
                raise ValueError(f"Invalid or stop/ambiguous sense codon: {cod!r}")
            row.append(idx)
        rows.append(row)
    if not rows:
        return np.empty((0, 7), dtype=np.int32)
    return np.asarray(rows, dtype=np.int32)


def _validate_discrete_matrix(arr: np.ndarray, upper_bound: int, name: str) -> np.ndarray:
    """Validate an `(N, 7)` integer matrix with entries in `0 <= x < upper_bound`."""
    mat = np.asarray(arr)
    if mat.ndim != 2 or mat.shape[1] != 7:
        raise ValueError(f"Expected {name} shape (N, 7), got {mat.shape}")
    if not np.issubdtype(mat.dtype, np.integer):
        raise ValueError(f"Expected integer dtype for {name}, got {mat.dtype}")
    mat_i = mat.astype(np.int32, copy=False)
    if len(mat_i) > 0 and (np.any(mat_i < 0) or np.any(mat_i >= upper_bound)):
        raise ValueError(f"{name} indices must lie in [0, {upper_bound - 1}]")
    return mat_i


def build_sparse_indicator_matrix(
    codes: np.ndarray,
    active_ids: np.ndarray,
    dtype: np.dtype = np.float64,
) -> sparse.csr_matrix:
    """Build a sparse CSR one-hot matrix `(N, len(active_ids))` for active discrete codes."""
    codes_arr = np.asarray(codes, dtype=np.int64)
    act_arr = np.asarray(active_ids, dtype=np.int64)
    n = len(codes_arr)
    p = len(act_arr)
    if n > 0 and np.any(codes_arr < 0):
        raise ValueError("codes must be non-negative")
    if p > 0 and np.any(act_arr < 0):
        raise ValueError("active_ids must be non-negative")
    if p == 0 or n == 0:
        return sparse.csr_matrix((n, p), dtype=dtype)
    max_code = max(int(np.max(codes_arr)), int(np.max(act_arr))) + 1
    remap = np.full(max_code, -1, dtype=np.int32)
    remap[act_arr] = np.arange(p, dtype=np.int32)
    col = remap[codes_arr]
    keep = col >= 0
    rows = np.flatnonzero(keep).astype(np.int32)
    cols = col[keep].astype(np.int32)
    data = np.ones(len(rows), dtype=dtype)
    return sparse.csr_matrix((data, (rows, cols)), shape=(n, p), dtype=dtype)


@dataclass
class SparseCodonO1Encoder:
    """Sparse Order-1 sense-codon encoder across the 7-codon `-6..0` window."""

    min_count: int = 5
    active_by_pos_: List[np.ndarray] = field(default_factory=list, init=False)
    labels_: List[str] = field(default_factory=list, init=False)
    _fitted: bool = field(default=False, init=False, repr=False)

    def fit(self, X_codons: np.ndarray) -> "SparseCodonO1Encoder":
        X = _validate_discrete_matrix(X_codons, 61, "X_codons")
        self.active_by_pos_ = []
        self.labels_ = []
        for j in range(7):
            cnt = np.bincount(X[:, j], minlength=61)
            act = np.flatnonzero((np.arange(61) >= 1) & (cnt >= self.min_count))
            self.active_by_pos_.append(act)
            pos = j - 6
            self.labels_.extend(f"({pos}):{CODONS_61[int(cid)]}" for cid in act)
        self._fitted = True
        return self

    def transform(self, X_codons: np.ndarray) -> sparse.csr_matrix:
        if not self._fitted:
            raise RuntimeError("SparseCodonO1Encoder must be fitted before calling transform()")
        X = _validate_discrete_matrix(X_codons, 61, "X_codons")
        blocks = [build_sparse_indicator_matrix(X[:, j], act) for j, act in enumerate(self.active_by_pos_)]
        return sparse.hstack(blocks, format="csr") if blocks else sparse.csr_matrix((len(X), 0), dtype=np.float64)

    def fit_transform(self, X_codons: np.ndarray) -> sparse.csr_matrix:
        return self.fit(X_codons).transform(X_codons)


@dataclass
class SparseAAPairEncoder:
    """Sparse Order-2 amino-acid pair encoder across 21 position pairs (dropping most-frequent ref cell)."""

    pairs: Optional[Sequence[Tuple[int, int]]] = None
    min_count: int = 15
    pair_specs_: List[Tuple[int, int, np.ndarray]] = field(default_factory=list, init=False)
    labels_: List[str] = field(default_factory=list, init=False)
    _fitted: bool = field(default=False, init=False, repr=False)

    def fit(self, X_aa: np.ndarray) -> "SparseAAPairEncoder":
        Xa = _validate_discrete_matrix(X_aa, 20, "X_aa")
        pair_list = list(combinations(range(7), 2)) if self.pairs is None else list(self.pairs)
        self.pair_specs_ = []
        self.labels_ = []
        for i, j in pair_list:
            codes = Xa[:, i] * 20 + Xa[:, j]
            cnt = np.bincount(codes, minlength=400)
            act = np.flatnonzero(cnt >= self.min_count)
            if len(act) > 1:
                ref_c = act[int(np.argmax(cnt[act]))]
                act = act[act != ref_c]
                self.pair_specs_.append((i, j, act))
                pi, pj = i - 6, j - 6
                for cid in act:
                    a1, a2 = divmod(int(cid), 20)
                    self.labels_.append(f"({pi},{pj}):{AA_20[a1]}-{AA_20[a2]}")
        self._fitted = True
        return self

    def transform(self, X_aa: np.ndarray) -> sparse.csr_matrix:
        if not self._fitted:
            raise RuntimeError("SparseAAPairEncoder must be fitted before calling transform()")
        Xa = _validate_discrete_matrix(X_aa, 20, "X_aa")
        if not self.pair_specs_:
            return sparse.csr_matrix((len(Xa), 0), dtype=np.float64)
        blocks = [
            build_sparse_indicator_matrix(Xa[:, i] * 20 + Xa[:, j], act)
            for i, j, act in self.pair_specs_
        ]
        return sparse.hstack(blocks, format="csr")

    def fit_transform(self, X_aa: np.ndarray) -> sparse.csr_matrix:
        return self.fit(X_aa).transform(X_aa)


@dataclass
class SparseAATriadEncoder:
    """Sparse Order-3 amino-acid tripeptide encoder (dropping most-frequent ref cell per triad)."""

    triads: Sequence[Tuple[int, int, int]] = ((4, 5, 6), (3, 4, 5))
    min_count: int = 1
    triad_specs_: List[Tuple[int, int, int, np.ndarray]] = field(default_factory=list, init=False)
    labels_: List[str] = field(default_factory=list, init=False)
    _fitted: bool = field(default=False, init=False, repr=False)

    def fit(self, X_aa: np.ndarray) -> "SparseAATriadEncoder":
        Xa = _validate_discrete_matrix(X_aa, 20, "X_aa")
        self.triad_specs_ = []
        self.labels_ = []
        for i, j, k in self.triads:
            codes = Xa[:, i] * 400 + Xa[:, j] * 20 + Xa[:, k]
            cnt = np.bincount(codes, minlength=8000)
            act = np.flatnonzero(cnt >= self.min_count)
            if len(act) > 1:
                ref_c = act[int(np.argmax(cnt[act]))]
                act = act[act != ref_c]
                self.triad_specs_.append((i, j, k, act))
                pi, pj, pk = i - 6, j - 6, k - 6
                for cid in act:
                    a1, rem = divmod(int(cid), 400)
                    a2, a3 = divmod(rem, 20)
                    self.labels_.append(f"({pi},{pj},{pk}):{AA_20[a1]}-{AA_20[a2]}-{AA_20[a3]}")
        self._fitted = True
        return self

    def transform(self, X_aa: np.ndarray) -> sparse.csr_matrix:
        if not self._fitted:
            raise RuntimeError("SparseAATriadEncoder must be fitted before calling transform()")
        Xa = _validate_discrete_matrix(X_aa, 20, "X_aa")
        if not self.triad_specs_:
            return sparse.csr_matrix((len(Xa), 0), dtype=np.float64)
        blocks = [
            build_sparse_indicator_matrix(Xa[:, i] * 400 + Xa[:, j] * 20 + Xa[:, k], act)
            for i, j, k, act in self.triad_specs_
        ]
        return sparse.hstack(blocks, format="csr")

    def fit_transform(self, X_aa: np.ndarray) -> sparse.csr_matrix:
        return self.fit(X_aa).transform(X_aa)
