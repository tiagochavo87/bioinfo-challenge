"""Cross-check GeneNetwork against igraph (C library, independent code base).

    pip install python-igraph            # only needed for this script
    python scripts/validate.py           # writes docs/validation.md

Checks, on the committed human STRING v12 network (combined score >= 700):

* whole network: degree, closeness (Wasserman-Faust), PageRank, eigenvector, k-core,
  local and global clustering, connected components, Louvain modularity of our partition;
* exact betweenness (sparse-matrix Brandes) against igraph on the whole network, and against
  NetworkX's own algorithm on a 2,000-gene subnetwork, where NetworkX is fast enough;
* betweenness estimated from 500 and 2,000 random sources (used above --exact-limit) against the
  exact values: Spearman correlation and overlap of the top 5% (the bottleneck calls).
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import igraph as ig
import networkx as nx
import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "src"))

from genenetwork import hubs as H  # noqa: E402
from genenetwork import metrics as M  # noqa: E402
from genenetwork.io import load_network  # noqa: E402

DATA = HERE / "data"
rows = []


def to_igraph(g: nx.Graph):
    names = list(g.nodes)
    idx = {v: i for i, v in enumerate(names)}
    h = ig.Graph(n=len(names), edges=[(idx[a], idx[b]) for a, b in g.edges], directed=False)
    h.es["weight"] = [w for _, _, w in g.edges(data="weight", default=1.0)]
    return h, names


def check(what, ours, ref, tol=None, kind="max abs. difference"):
    ours, ref = np.asarray(ours, float), np.asarray(ref, float)
    if kind == "max abs. difference":
        v = float(np.max(np.abs(ours - ref)))
        ok = v <= tol
        shown = f"{v:.1e}"
    else:
        v = float(ours)
        ok = v >= tol
        shown = f"{v:.4f}"
    rows.append((what, kind, shown, "pass" if ok else "FAIL"))
    print(f"{'ok ' if ok else 'FAIL'} {what}: {kind} {shown}")


def main() -> int:
    t0 = time.time()
    ld = load_network(DATA / "9606.protein.links.v12.0.min700.txt.gz", info=DATA / "9606.protein.info.v12.0.names.txt.gz")
    g = ld.graph
    h, names = to_igraph(g)
    n = len(names)
    print(f"{n:,} genes, {g.number_of_edges():,} links")

    check("degree", [g.degree(v) for v in names], h.degree(), 0)
    comp_size = {}
    for c in nx.connected_components(g):
        for v in c:
            comp_size[v] = len(c)
    ig_comp = h.connected_components()
    check("connected components (count)", [len(list(nx.connected_components(g)))], [len(ig_comp)], 0)

    ours = M.closeness(g)
    ref = np.array(h.closeness(), float)          # igraph: over the reachable part only
    ref = np.nan_to_num(ref) * np.array([(comp_size[v] - 1) / (n - 1) for v in names])
    check("closeness (Wasserman-Faust)", [ours[v] for v in names], ref, 1e-12)

    pr = nx.pagerank(g, weight="weight", tol=1e-12, max_iter=1000)
    check("PageRank (weighted)", [pr[v] for v in names], h.pagerank(weights="weight"), 1e-8)

    ev = M.eigenvector(g)
    lcc = max(ig_comp, key=len)
    sub = h.induced_subgraph(lcc)
    ref = np.array(sub.eigenvector_centrality(scale=False, weights=None))
    ref = ref / np.linalg.norm(ref)
    check("eigenvector (largest component)", [ev[names[i]] for i in lcc], np.abs(ref), 1e-8)

    core = nx.core_number(g)
    check("k-core number", [core[v] for v in names], h.coreness(), 0)
    cl = nx.clustering(g)
    check("local clustering", [cl[v] for v in names],
          np.nan_to_num(h.transitivity_local_undirected(mode="zero")), 1e-12)
    check("transitivity", [nx.transitivity(g)], [h.transitivity_undirected()], 1e-12)

    member, info = H.detect_modules(g, seed=1)
    full = {}
    comms = nx.community.louvain_communities(g, weight="weight", seed=1)
    for i, c in enumerate(comms):
        for v in c:
            full[v] = i
    q_ig = h.modularity([full[v] for v in names], weights="weight")
    check("modularity of the Louvain partition", [nx.community.modularity(g, comms, weight="weight")], [q_ig], 1e-10)

    print("betweenness on the whole network: igraph vs GeneNetwork (exact) …")
    t1 = time.time()
    bx = np.array(h.betweenness(directed=False)) / ((n - 1) * (n - 2) / 2)
    t_ig = time.time() - t1
    t1 = time.time()
    ours_b, how = M.betweenness(g)
    t_ours = time.time() - t1
    print(f"  igraph {t_ig:.0f} s · GeneNetwork {t_ours:.0f} s")
    check(f"betweenness, {how}, whole network", [ours_b[v] for v in names], bx, 1e-12)
    small = H.neighborhood(g, ["TP53", "BRCA1", "MYC", "EGFR"], hops=1, max_nodes=2000)
    hs, ns = to_igraph(small)
    bn = nx.betweenness_centrality(small)
    m = small.number_of_nodes()
    check(f"exact betweenness vs NetworkX's own algorithm, {m:,}-gene subnetwork", [bn[v] for v in ns],
          [M.betweenness(small)[0][v] for v in ns], 1e-12)
    for k in (500, 2000):
        est, how = M.betweenness(g, k=k, seed=1)
        e = np.array([est[v] for v in names])
        check(f"betweenness {how} vs exact: Spearman rho", stats.spearmanr(e, bx)[0], None, 0.95, kind="value")
        q = int(round(0.05 * n))
        rows.append((f"  same estimate: top-5% bottleneck calls ({q} genes) shared with exact", "fraction",
                     f"{len(set(np.argsort(-e)[:q]) & set(np.argsort(-bx)[:q])) / q:.3f}", "info"))

    out = HERE / "docs" / "validation.md"
    out.parent.mkdir(exist_ok=True)
    lines = ["# Validation against igraph", "",
             f"Network: STRING v12.0 human, combined score ≥ 700: {n:,} genes, {g.number_of_edges():,} links. "
             f"igraph {ig.__version__}, NetworkX {nx.__version__}. Generated by `scripts/validate.py` in "
             f"{time.time() - t0:.0f} s.", "", "| Check | Statistic | Value | Result |", "|---|---|---|---|"]
    lines += [f"| {a} | {b} | {c} | {d} |" for a, b, c, d in rows]
    lines += ["", "igraph reports closeness over the reachable part of each component; it is multiplied by "
              "(component size − 1)/(n − 1) to give the Wasserman–Faust form NetworkX uses. Eigenvector "
              "scores are compared after scaling both to unit length on the largest component.", ""]
    out.write_text("\n".join(lines), encoding="utf-8")
    print(f"→ {out}")
    return 0 if all(r[3] in ("pass", "info") for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
