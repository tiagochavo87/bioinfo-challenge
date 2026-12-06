"""Network-level summaries and node centralities.

NetworkX does the graph work. Two pieces are delegated to SciPy because pure-Python loops
are too slow on a 17,000-protein interactome: closeness (all-pairs BFS in compiled code, row
blocks at a time) and connected components during the robustness scan. Betweenness is exact
with Brandes' algorithm written as sparse-matrix breadth-first search over batches of
sources (exact up to ``exact_limit`` nodes, otherwise estimated from random sources with a
fixed seed; Brandes & Pich 2007).
"""
from __future__ import annotations

import math

import networkx as nx
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse import csgraph

# ---------------------------------------------------------------------------------- whole network


def induced(g: nx.Graph, nodes) -> nx.Graph:
    """Induced subgraph that keeps the parent's node and edge order.

    ``g.subgraph(set)`` can iterate in the set's order, which for string names changes with
    Python's per-process hash seed; anything order-dependent downstream (sampled sources,
    Louvain, layouts, tie-breaking) would then vary between identical runs.
    """
    keep = set(nodes)
    h = nx.Graph()
    h.add_nodes_from((v, d) for v, d in g.nodes(data=True) if v in keep)
    h.add_edges_from((a, b, d) for a, b, d in g.edges(data=True) if a in keep and b in keep)
    return h


def summary(g: nx.Graph, seed: int = 1, path_samples: int = 300) -> dict:
    n, m = g.number_of_nodes(), g.number_of_edges()
    comps = sorted((len(c) for c in nx.connected_components(g)), reverse=True)
    degs = np.array([d for _, d in g.degree()], dtype=float)
    lcc = induced(g, max(nx.connected_components(g), key=len)) if n else g
    out = {
        "nodes": n,
        "edges": m,
        "density": nx.density(g),
        "mean_degree": float(degs.mean()) if n else 0.0,
        "median_degree": float(np.median(degs)) if n else 0.0,
        "max_degree": int(degs.max()) if n else 0,
        "components": len(comps),
        "lcc_nodes": comps[0] if comps else 0,
        "lcc_fraction": comps[0] / n if n else 0.0,
        "isolated_pairs": sum(1 for c in comps if c == 2),
        "average_clustering": nx.average_clustering(g),
        "transitivity": nx.transitivity(g),
        "degree_assortativity": _safe(lambda: nx.degree_assortativity_coefficient(g)),
    }
    out.update(path_stats(lcc, samples=path_samples, seed=seed))
    out.update({f"powerlaw_{k}": v for k, v in powerlaw_fit(degs).items()})
    return out


def _safe(f):
    try:
        v = f()
        return None if v is None or (isinstance(v, float) and math.isnan(v)) else float(v)
    except Exception:  # noqa: BLE001 - assortativity is undefined on regular graphs
        return None


def _csr(g: nx.Graph, nodes=None):
    nodes = list(g.nodes) if nodes is None else nodes
    return nx.to_scipy_sparse_array(g, nodelist=nodes, weight=None, format="csr").astype(np.int8), nodes


def path_stats(lcc: nx.Graph, samples: int = 300, seed: int = 1) -> dict:
    """Mean shortest path and diameter of the largest component.

    Exact when the component has at most ``samples`` nodes; otherwise BFS from ``samples``
    random sources (the mean is then an unbiased estimate and the diameter a lower bound).
    """
    n = lcc.number_of_nodes()
    if n < 2:
        return {"mean_path_length": None, "diameter": None, "path_sources": 0}
    A, nodes = _csr(lcc)
    rng = np.random.default_rng(seed)
    src = np.arange(n) if n <= samples else rng.choice(n, size=samples, replace=False)
    d = csgraph.shortest_path(A, unweighted=True, directed=False, indices=src)
    finite = d[np.isfinite(d) & (d > 0)]
    return {"mean_path_length": float(finite.mean()), "diameter": int(finite.max()),
            "path_sources": int(len(src)), "path_exact": bool(n <= samples)}


def powerlaw_fit(degrees, kmin_max: int = 50) -> dict:
    """Discrete power-law tail fit P(k) ~ k^-alpha by maximum likelihood (Clauset et al. 2009).

    kmin is chosen by minimising the Kolmogorov-Smirnov distance; alpha uses the continuous
    approximation alpha = 1 + n / sum(ln(k / (kmin - 1/2))), accurate for kmin >= 6.
    Biological networks rarely follow a strict power law: the KS distance is reported so the
    fit can be judged, not assumed.
    """
    k = np.asarray(degrees, dtype=float)
    k = k[k > 0]
    if len(k) < 20:
        return {"alpha": None, "kmin": None, "ks": None, "n_tail": 0}
    best = None
    for kmin in np.unique(k):
        if kmin > kmin_max:
            break
        tail = np.sort(k[k >= kmin])
        if len(tail) < 50:
            break
        alpha = 1 + len(tail) / np.sum(np.log(tail / (kmin - 0.5)))
        emp = np.arange(1, len(tail) + 1) / len(tail)
        theo = 1 - (tail / kmin) ** (1 - alpha)
        ks = float(np.max(np.abs(emp - theo)))
        if best is None or ks < best[2]:
            best = (float(alpha), int(kmin), ks, int(len(tail)))
    if best is None:
        return {"alpha": None, "kmin": None, "ks": None, "n_tail": 0}
    return dict(zip(("alpha", "kmin", "ks", "n_tail"), best))


def degree_distribution(g: nx.Graph) -> pd.DataFrame:
    degs = pd.Series(dict(g.degree()))
    t = degs.value_counts().sort_index()
    df = pd.DataFrame({"degree": t.index.astype(int), "nodes": t.to_numpy()})
    df["fraction"] = df.nodes / df.nodes.sum()
    df["ccdf"] = df.nodes[::-1].cumsum()[::-1] / df.nodes.sum()
    return df


# ---------------------------------------------------------------------------------- node centralities

CENTRALITIES = ["degree", "strength", "betweenness", "closeness", "eigenvector", "pagerank", "clustering",
                "core"]


def closeness(g: nx.Graph, block: int = 512) -> dict:
    """Wasserman-Faust closeness (NetworkX's default with wf_improved=True), via SciPy BFS."""
    A, nodes = _csr(g)
    n = len(nodes)
    out = np.zeros(n)
    for start in range(0, n, block):
        idx = np.arange(start, min(n, start + block))
        d = csgraph.shortest_path(A, unweighted=True, directed=False, indices=idx)
        reach = np.isfinite(d)
        tot = np.where(reach, d, 0).sum(axis=1)
        r = reach.sum(axis=1) - 1                       # reachable nodes excluding self
        with np.errstate(divide="ignore", invalid="ignore"):
            c = np.where(tot > 0, r / tot, 0.0)
        if n > 1:
            c = c * (r / (n - 1))
        out[idx] = c
    return dict(zip(nodes, out))


def brandes(g: nx.Graph, sources=None, batch: int | None = None, nodes=None) -> np.ndarray:
    """Brandes' betweenness with sparse-matrix breadth-first search, many sources at a time.

    Each batch of sources is a dense n x b block: path counts move one BFS level per sparse
    matrix product (forward pass) and dependencies flow back the same way (backward pass), so
    the inner loops run in compiled SciPy code instead of Python. Returns the raw
    (unnormalised, undirected) sum of dependencies from the given sources.
    """
    nodes = list(g.nodes) if nodes is None else nodes
    n = len(nodes)
    A = sparse.csr_matrix(nx.to_scipy_sparse_array(g, nodelist=nodes, weight=None, format="csr").astype(np.float64))
    sources = np.arange(n) if sources is None else np.asarray(sources)
    batch = batch or int(max(16, min(256, 2_000_000 // max(n, 1))))
    bc = np.zeros(n)
    for start in range(0, len(sources), batch):
        src = sources[start:start + batch]
        b = len(src)
        cols = np.arange(b)
        dist = np.full((n, b), -1, dtype=np.int32)
        sigma = np.zeros((n, b))
        dist[src, cols] = 0
        sigma[src, cols] = 1.0
        front = sigma.copy()
        depth = 0
        while True:                                   # forward: count shortest paths level by level
            nxt = A @ front
            new = (nxt > 0) & (dist < 0)
            if not new.any():
                break
            depth += 1
            dist[new] = depth
            sigma[new] = nxt[new]
            front = np.where(new, sigma, 0.0)
        delta = np.zeros((n, b))
        with np.errstate(divide="ignore", invalid="ignore"):
            for lev in range(depth, 0, -1):           # backward: accumulate dependencies
                t = np.where(dist == lev, (1.0 + delta) / sigma, 0.0)
                q = A @ t
                m = dist == lev - 1
                delta[m] += sigma[m] * q[m]
        delta[src, cols] = 0.0
        bc += delta.sum(axis=1)
    return bc


def betweenness(g: nx.Graph, k: int | None = None, exact_limit: int = 25000, seed: int = 1) -> tuple[dict, str]:
    """Normalised betweenness, as ``networkx.betweenness_centrality(g)``.

    Exact up to ``exact_limit`` nodes (a 16,000-gene interactome takes 2-3 minutes); above it,
    or when ``k`` is given, estimated from ``k`` random source nodes scaled by n/k.
    """
    nodes = list(g.nodes)
    n = len(nodes)
    if n < 3:
        return dict.fromkeys(nodes, 0.0), "exact"
    if (k is None and n <= exact_limit) or (k is not None and k >= n):
        raw, how = brandes(g, nodes=nodes), "exact (Brandes)"
    else:
        k = k or 2000
        src = np.sort(np.random.default_rng(seed).choice(n, size=k, replace=False))
        raw, how = brandes(g, sources=src, nodes=nodes) * (n / k), f"estimated from {k} random source genes"
    scale = 1.0 / ((n - 1) * (n - 2))                 # undirected: /2 for double counting, x2/((n-1)(n-2))
    return dict(zip(nodes, raw * scale)), how


def eigenvector(g: nx.Graph) -> dict:
    """Eigenvector centrality of the largest component (unit norm); other components get 0.

    On a disconnected graph the leading eigenvector of the adjacency matrix lives on a single
    component, so scores are only comparable inside the largest one.
    """
    lcc = max(nx.connected_components(g), key=len)
    sub = induced(g, lcc)
    try:
        ev = nx.eigenvector_centrality_numpy(sub, weight=None)
    except Exception:  # noqa: BLE001
        ev = nx.eigenvector_centrality(sub, max_iter=1000, weight=None)
    out = dict.fromkeys(g.nodes, 0.0)
    out.update({k: abs(v) for k, v in ev.items()})
    return out


def node_table(g: nx.Graph, betweenness_k: int | None = None, exact_limit: int = 25000, seed: int = 1,
               log=None) -> tuple[pd.DataFrame, dict]:
    """One row per node with every centrality and its rank (1 = most central)."""
    say = log or (lambda s: None)
    nodes = list(g.nodes)
    df = pd.DataFrame(index=pd.Index(nodes, name="gene"))
    df["degree"] = pd.Series(dict(g.degree()))
    df["strength"] = pd.Series(dict(g.degree(weight="weight")))
    say("  betweenness …")
    bc, how = betweenness(g, k=betweenness_k, exact_limit=exact_limit, seed=seed)
    df["betweenness"] = pd.Series(bc)
    say("  closeness …")
    df["closeness"] = pd.Series(closeness(g))
    say("  eigenvector, PageRank, clustering, k-core …")
    df["eigenvector"] = pd.Series(eigenvector(g))
    df["pagerank"] = pd.Series(nx.pagerank(g, weight="weight"))
    df["clustering"] = pd.Series(nx.clustering(g))
    df["core"] = pd.Series(nx.core_number(g))
    comp = {}
    for i, c in enumerate(sorted(nx.connected_components(g), key=len, reverse=True)):
        for v in c:
            comp[v] = i
    df["component"] = pd.Series(comp)
    for c in ["degree", "strength", "betweenness", "closeness", "eigenvector", "pagerank"]:
        # rank on 10 significant digits: iterative solvers leave ~1e-15 noise between genes that
        # are structurally identical (e.g. histone paralogues), which must not reorder them
        key = df[c].map(lambda x: float(f"{x:.10g}"))
        df[f"{c}_rank"] = key.rank(ascending=False, method="min").astype(int)
    rank_cols = [f"{c}_rank" for c in ["degree", "betweenness", "closeness", "eigenvector", "pagerank"]]
    df["mean_rank"] = df[rank_cols].mean(axis=1)
    df = (df.assign(_name=df.index.astype(str))
          .sort_values(["mean_rank", "degree", "_name"], ascending=[True, False, True], kind="mergesort")
          .drop(columns="_name"))
    return df, {"betweenness": how, "closeness": "Wasserman-Faust (NetworkX default)",
                "eigenvector": "largest component, unweighted", "pagerank": "weighted, alpha 0.85"}


def centrality_correlation(nodes: pd.DataFrame, cols=None) -> pd.DataFrame:
    cols = cols or ["degree", "strength", "betweenness", "closeness", "eigenvector", "pagerank", "clustering",
                    "core"]
    return nodes[cols].corr(method="spearman")


# ---------------------------------------------------------------------------------- null model


def clustering_null(g: nx.Graph, n_random: int = 5, swaps_per_edge: float = 2.0, seed: int = 1,
                    max_edges: int = 60000) -> dict:
    """Clustering of degree-preserving rewired copies (double edge swaps).

    Tells whether the observed clustering is more than the degree sequence alone produces.
    Above ``max_edges`` the test is skipped: the swaps run in pure Python and would take
    many minutes on a whole interactome.
    """
    m = g.number_of_edges()
    if m > max_edges or m < 10:
        return {"skipped": True, "reason": f"{m:,} edges (limit {max_edges:,})"}
    rng = np.random.default_rng(seed)
    obs = nx.transitivity(g)
    vals = []
    for _ in range(n_random):
        h = g.copy()
        nx.double_edge_swap(h, nswap=int(swaps_per_edge * m), max_tries=int(swaps_per_edge * m * 20),
                            seed=int(rng.integers(1 << 31)))
        vals.append(nx.transitivity(h))
    vals = np.array(vals)
    return {"skipped": False, "observed_transitivity": obs, "random_mean": float(vals.mean()),
            "random_sd": float(vals.std(ddof=1)) if len(vals) > 1 else 0.0,
            "fold": float(obs / vals.mean()) if vals.mean() > 0 else None, "n_random": n_random}
