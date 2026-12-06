"""Attack tolerance: how fast the network falls apart when nodes are removed.

Albert, Jeong & Barabási (2000, Nature 406:378) showed that networks with a heavy-tailed
degree distribution survive random failures but break quickly when hubs are removed. Here
nodes are removed in order of a centrality (computed once, on the intact network) or at
random, and the size of the largest connected component is recorded after each step.
"""
from __future__ import annotations

import networkx as nx
import numpy as np
import pandas as pd
from scipy.sparse import csgraph


def _lcc_fraction(A, keep: np.ndarray, n_total: int) -> float:
    idx = np.flatnonzero(keep)
    if len(idx) == 0:
        return 0.0
    sub = A[idx][:, idx]
    _, lab = csgraph.connected_components(sub, directed=False)
    return float(np.bincount(lab).max()) / n_total


def attack_curves(g: nx.Graph, nodes: pd.DataFrame, orders=("degree", "betweenness"), max_fraction: float = 0.5,
                  steps: int = 50, n_random: int = 5, seed: int = 1) -> pd.DataFrame:
    """Largest-component fraction after removing the top x% of nodes by each order, and at random."""
    names = list(g.nodes)
    pos = {v: i for i, v in enumerate(names)}
    A = nx.to_scipy_sparse_array(g, nodelist=names, weight=None, format="csr")
    n = len(names)
    fracs = np.linspace(0, max_fraction, steps + 1)
    counts = np.unique((fracs * n).round().astype(int))
    rows = []
    for order in orders:
        ranked = [pos[v] for v in nodes.sort_values(order, ascending=False).index]
        for c in counts:
            keep = np.ones(n, dtype=bool)
            keep[ranked[:c]] = False
            rows.append({"strategy": order, "removed": int(c), "removed_fraction": c / n,
                         "lcc_fraction": _lcc_fraction(A, keep, n)})
    rng = np.random.default_rng(seed)
    rand = np.zeros((n_random, len(counts)))
    for r in range(n_random):
        perm = rng.permutation(n)
        for j, c in enumerate(counts):
            keep = np.ones(n, dtype=bool)
            keep[perm[:c]] = False
            rand[r, j] = _lcc_fraction(A, keep, n)
    for j, c in enumerate(counts):
        rows.append({"strategy": "random", "removed": int(c), "removed_fraction": c / n,
                     "lcc_fraction": float(rand[:, j].mean()),
                     "lcc_sd": float(rand[:, j].std(ddof=1)) if n_random > 1 else 0.0})
    return pd.DataFrame(rows)


def half_life(curves: pd.DataFrame) -> dict:
    """Fraction of nodes whose removal halves the starting largest component, per strategy."""
    out = {}
    for s, t in curves.groupby("strategy", sort=False):
        start = t.lcc_fraction.iloc[0]
        hit = t[t.lcc_fraction <= start / 2]
        out[s] = float(hit.removed_fraction.iloc[0]) if len(hit) else None
    return out
