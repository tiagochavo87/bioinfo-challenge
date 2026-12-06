"""Compare two networks built over the same genes (two databases, two score cut-offs,
functional vs physical links)."""
from __future__ import annotations

import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats


def edge_set(g: nx.Graph) -> set:
    return {tuple(sorted((str(a), str(b)))) for a, b in g.edges}


def compare_graphs(g1: nx.Graph, g2: nx.Graph, top_fraction: float = 0.05) -> tuple[dict, pd.DataFrame]:
    n1, n2 = set(g1.nodes), set(g2.nodes)
    shared = n1 & n2
    e1, e2 = edge_set(g1), edge_set(g2)
    # edges counted only among genes present in both networks, so that coverage differences
    # (one database knowing more genes) do not masquerade as disagreement
    e1s = {e for e in e1 if e[0] in shared and e[1] in shared}
    e2s = {e for e in e2 if e[0] in shared and e[1] in shared}
    both = e1s & e2s
    order = sorted(shared, key=str)                  # fixed order: ties break by name, run after run
    d1 = pd.Series({v: g1.degree(v) for v in order}, dtype=float)
    d2 = pd.Series({v: g2.degree(v) for v in order}, dtype=float)
    rho, p = stats.spearmanr(d1, d2.loc[d1.index]) if len(shared) > 2 else (np.nan, np.nan)
    k = max(1, int(round(len(shared) * top_fraction)))
    h1 = set(d1.sort_values(ascending=False, kind="mergesort").index[:k])
    h2 = set(d2.sort_values(ascending=False, kind="mergesort").index[:k])
    hub_both = h1 & h2
    hyper_p = float(stats.hypergeom.sf(len(hub_both) - 1, len(shared), k, k)) if shared else np.nan
    out = {
        "nodes_1": len(n1), "nodes_2": len(n2), "shared_nodes": len(shared),
        "edges_1": len(e1), "edges_2": len(e2),
        "edges_1_among_shared": len(e1s), "edges_2_among_shared": len(e2s), "shared_edges": len(both),
        "edge_jaccard": len(both) / len(e1s | e2s) if e1s | e2s else None,
        "fraction_of_1_in_2": len(both) / len(e1s) if e1s else None,
        "fraction_of_2_in_1": len(both) / len(e2s) if e2s else None,
        "degree_spearman": float(rho), "degree_spearman_p": float(p),
        "top_k": k, "shared_hubs": len(hub_both), "hub_jaccard": len(hub_both) / len(h1 | h2),
        "hub_overlap_expected": k * k / len(shared) if shared else None, "hub_overlap_p": hyper_p,
    }
    rows = pd.DataFrame({"gene": d1.index, "degree_1": d1.to_numpy(), "degree_2": d2.loc[d1.index].to_numpy()})
    rows["hub_1"] = rows.gene.isin(h1)
    rows["hub_2"] = rows.gene.isin(h2)
    rows["rank_1"] = rows.degree_1.rank(ascending=False, method="min").astype(int)
    rows["rank_2"] = rows.degree_2.rank(ascending=False, method="min").astype(int)
    rows = rows.sort_values(["hub_1", "hub_2", "degree_1"], ascending=False).reset_index(drop=True)
    return out, rows
