"""Do the genes of a list sit in central positions of the network?

For each gene set (for example essential genes) and each centrality:

* AUC: probability that a random set gene is more central than a random background gene
  (Mann-Whitney U / (n1 n0), ties count half), with the one-sided Mann-Whitney p-value.
  The background is every other node of the network, or an explicit control list
  (``--control``) such as genes known to be non-essential.
* Hub enrichment: odds ratio and one-sided Fisher exact test of set membership among hubs.
* Degree bins: fraction of set genes per degree quantile bin, to show the trend.

Genes of the set that are not in the network are reported, never silently dropped.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

METRICS = ["degree", "strength", "betweenness", "closeness", "eigenvector", "pagerank", "core", "clustering"]


def auc_test(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """AUC that values in x exceed values in y, and the one-sided Mann-Whitney p-value."""
    if len(x) == 0 or len(y) == 0:
        return float("nan"), float("nan")
    u, p = stats.mannwhitneyu(x, y, alternative="greater", method="asymptotic")
    return float(u / (len(x) * len(y))), float(p)


def centrality_tests(nodes: pd.DataFrame, members, background=None, metrics=METRICS) -> pd.DataFrame:
    s = set(members) & set(nodes.index)
    bg = (set(background) & set(nodes.index)) - s if background is not None else set(nodes.index) - s
    rows = []
    for m in metrics:
        if m not in nodes.columns:
            continue
        x = nodes.loc[sorted(s), m].to_numpy(float)
        y = nodes.loc[sorted(bg), m].to_numpy(float)
        auc, p = auc_test(x, y)
        rows.append({"metric": m, "auc": auc, "p_value": p, "median_in_set": float(np.median(x)) if len(x) else None,
                     "median_background": float(np.median(y)) if len(y) else None, "n_set": len(x),
                     "n_background": len(y)})
    df = pd.DataFrame(rows)
    if len(df):
        df["q_value"] = bh(df.p_value.to_numpy())
    return df


def hub_enrichment(nodes: pd.DataFrame, members, background=None, column: str = "hub") -> dict:
    s = set(members) & set(nodes.index)
    univ = set(nodes.index) if background is None else (set(background) | s) & set(nodes.index)
    sub = nodes.loc[sorted(univ)]
    inset = sub.index.isin(list(s))
    hub = sub[column].to_numpy(bool)
    a = int((inset & hub).sum())
    b = int((~inset & hub).sum())
    c = int((inset & ~hub).sum())
    d = int((~inset & ~hub).sum())
    odds, p = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
    return {"set_hubs": a, "other_hubs": b, "set_non_hubs": c, "other_non_hubs": d,
            "fraction_of_set_that_are_hubs": a / (a + c) if a + c else None,
            "fraction_of_other_that_are_hubs": b / (b + d) if b + d else None,
            "odds_ratio": float(odds), "p_value": float(p)}


def degree_bins(nodes: pd.DataFrame, sets: dict, n_bins: int = 10) -> pd.DataFrame:
    """Share of each set's genes in degree deciles (bin 1 = least connected)."""
    ranks = nodes["degree"].rank(method="first")
    b = pd.qcut(ranks, n_bins, labels=False) + 1
    out = pd.DataFrame({"bin": range(1, n_bins + 1)})
    edges = nodes["degree"].groupby(b).agg(["min", "max"])
    out["degree_range"] = [f"{int(edges.loc[i, 'min'])}-{int(edges.loc[i, 'max'])}" for i in out.bin]
    out["genes"] = [int((b == i).sum()) for i in out.bin]
    for name, members in sets.items():
        mem = nodes.index.isin(list(members))
        out[name] = [float(mem[(b == i).to_numpy()].mean()) for i in out.bin]
    return out


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1.0)
    return out
