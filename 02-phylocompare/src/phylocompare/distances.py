"""Tree distances: Robinson–Foulds (raw, normalized), weighted RF and branch score."""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass

import numpy as np
from scipy.spatial.distance import cdist

from .splits import SplitSet, TaxonSet, compatible, split_label, split_size, tree_splits


@dataclass
class PairDistance:
    n_taxa: int
    splits_a: int
    splits_b: int
    shared: int
    only_a: int
    only_b: int
    rf: int
    max_rf: int
    rf_normalized: float
    weighted_rf: float | None
    branch_score: float | None

    def to_dict(self) -> dict:
        return asdict(self)


def rf_distance(a: SplitSet, b: SplitSet) -> int:
    """Robinson–Foulds distance: number of splits found in only one of the two trees."""
    return len(a.keys ^ b.keys)


def max_rf(a: SplitSet, b: SplitSet) -> int:
    """Largest RF possible given how resolved the two trees are (= 2(n-3) for binary unrooted trees)."""
    return len(a) + len(b)


def normalized_rf(a: SplitSet, b: SplitSet) -> float:
    """RF / (|S_a| + |S_b|), in [0, 1]. 0 = same topology, 1 = no internal split in common."""
    m = max_rf(a, b)
    return rf_distance(a, b) / m if m else 0.0


def _has_lengths(s: SplitSet) -> bool:
    vals = list(s.internal.values()) + list(s.terminal.values())
    return bool(vals) and all(v is not None for v in vals)


def weighted_rf(a: SplitSet, b: SplitSet) -> float:
    """Weighted RF (Robinson & Foulds 1979): sum over all edges of |l_a - l_b|, absent edge = 0."""
    la, lb = a.all_lengths(), b.all_lengths()
    return float(sum(abs(la.get(k, 0.0) - lb.get(k, 0.0)) for k in la.keys() | lb.keys()))


def branch_score(a: SplitSet, b: SplitSet) -> float:
    """Kuhner–Felsenstein (1994) branch score distance: Euclidean version of the weighted RF."""
    la, lb = a.all_lengths(), b.all_lengths()
    return math.sqrt(sum((la.get(k, 0.0) - lb.get(k, 0.0)) ** 2 for k in la.keys() | lb.keys()))


def pair_distance(a: SplitSet, b: SplitSet) -> PairDistance:
    sa, sb = a.keys, b.keys
    lengths = _has_lengths(a) and _has_lengths(b)
    return PairDistance(
        n_taxa=len(a.taxa), splits_a=len(sa), splits_b=len(sb), shared=len(sa & sb),
        only_a=len(sa - sb), only_b=len(sb - sa), rf=len(sa ^ sb), max_rf=max_rf(a, b),
        rf_normalized=normalized_rf(a, b),
        weighted_rf=weighted_rf(a, b) if lengths else None,
        branch_score=branch_score(a, b) if lengths else None)


def classify_splits(a: SplitSet, b: SplitSet) -> list[dict]:
    """Every internal split of A and B, tagged as shared, conflicting or compatible-but-unresolved.

    A split of A that B lacks is 'conflict' if it contradicts at least one split of B
    (the trees disagree), or 'unresolved' if B could accept it (B is just less resolved there).
    """
    taxa, full, rooted = a.taxa, a.taxa.full, a.rooted
    rows = []
    for mine, other, tag in ((a, b, "A"), (b, a, "B")):
        for m in sorted(mine.internal, key=lambda k: (split_size(k, taxa, rooted), k)):
            if m in other.internal:
                if tag == "B":
                    continue
                status, where = "shared", "both"
            else:
                clash = any(not compatible(m, o, full, rooted) for o in other.internal)
                status, where = ("conflict" if clash else "unresolved"), f"only {tag}"
            rows.append({"split": split_label(m, taxa, rooted), "size": split_size(m, taxa, rooted),
                         "in": where, "status": status, "mask": m,
                         "length_a": a.internal.get(m), "length_b": b.internal.get(m)})
    return rows


# ---------------------------------------------------------------- many trees


def split_matrix(splitsets: list[SplitSet], weighted: bool = False):
    """Trees x unique-splits matrix (presence 0/1, or branch lengths if weighted)."""
    keys: dict[int, int] = {}
    for s in splitsets:
        src = s.all_lengths() if weighted else s.internal
        for k in src:
            keys.setdefault(k, len(keys))
    M = np.zeros((len(splitsets), len(keys)), dtype=float)
    for i, s in enumerate(splitsets):
        src = s.all_lengths() if weighted else s.internal
        for k, v in src.items():
            M[i, keys[k]] = v if weighted else 1.0
    return M, list(keys)


def rf_matrix(splitsets: list[SplitSet], normalized: bool = False) -> np.ndarray:
    """Pairwise RF for many trees at once: |A|+|B|-2|A∩B| via a matrix product."""
    M, _ = split_matrix(splitsets)
    sizes = M.sum(axis=1)
    shared = M @ M.T
    D = sizes[:, None] + sizes[None, :] - 2 * shared
    if normalized:
        denom = sizes[:, None] + sizes[None, :]
        D = np.divide(D, denom, out=np.zeros_like(D), where=denom > 0)
    np.fill_diagonal(D, 0)
    return D


def weighted_matrix(splitsets: list[SplitSet], metric: str = "wrf") -> np.ndarray:
    """Pairwise weighted RF ('wrf', L1) or branch score ('kf', L2)."""
    M, _ = split_matrix(splitsets, weighted=True)
    return cdist(M, M, "cityblock" if metric == "wrf" else "euclidean")


def encode_all(trees, taxa: TaxonSet, rooted: bool = False) -> list[SplitSet]:
    return [tree_splits(t.tree if hasattr(t, "tree") else t, taxa, rooted) for t in trees]
