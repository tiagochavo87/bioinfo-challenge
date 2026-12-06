"""Tree-space summaries: ordination of a distance matrix and clustering order."""
from __future__ import annotations

import numpy as np
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform


def pcoa(D: np.ndarray, k: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """Classical multidimensional scaling (principal coordinates).

    Returns (coordinates n x k, fraction of positive-eigenvalue variance explained per axis).
    """
    n = D.shape[0]
    if n < 2:
        return np.zeros((n, k)), np.zeros(k)
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ (D ** 2) @ J
    vals, vecs = np.linalg.eigh(B)
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    pos = vals.clip(min=0)
    coords = vecs[:, :k] * np.sqrt(pos[:k])
    total = pos.sum()
    explained = pos[:k] / total if total > 0 else np.zeros(k)
    if coords.shape[1] < k:
        coords = np.pad(coords, ((0, 0), (0, k - coords.shape[1])))
        explained = np.pad(explained, (0, k - explained.size))
    return coords, explained


def cluster_order(D: np.ndarray, method: str = "average") -> list[int]:
    """Leaf order of a hierarchical clustering (UPGMA by default), for heatmaps."""
    if D.shape[0] < 3:
        return list(range(D.shape[0]))
    return leaves_list(linkage(squareform(D, checks=False), method=method)).tolist()


def group_summary(D: np.ndarray, groups: list[str]) -> list[dict]:
    """Mean distance within each group and between every pair of groups (e.g. MCMC runs)."""
    g = np.asarray(groups)
    names = list(dict.fromkeys(groups))
    rows = []
    for i, a in enumerate(names):
        for b in names[i:]:
            ia, ib = np.where(g == a)[0], np.where(g == b)[0]
            block = D[np.ix_(ia, ib)]
            if a == b:
                vals = block[np.triu_indices(len(ia), k=1)]
            else:
                vals = block.ravel()
            if vals.size == 0:
                continue
            rows.append({"group_a": a, "group_b": b, "kind": "within" if a == b else "between",
                         "n_pairs": int(vals.size), "mean": float(vals.mean()),
                         "median": float(np.median(vals)), "max": float(vals.max())})
    return rows
