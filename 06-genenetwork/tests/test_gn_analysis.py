import networkx as nx
import numpy as np
import pandas as pd
import pytest
from scipy import stats

from genenetwork import compare as C
from genenetwork import genesets as GS
from genenetwork import hubs as H
from genenetwork import metrics as M
from genenetwork import robustness as R


def test_attack_on_a_star():
    g = nx.star_graph(50)
    nodes, _ = M.node_table(g)
    c = R.attack_curves(g, nodes, orders=("degree",), max_fraction=0.1, steps=5, n_random=3)
    deg = c[c.strategy == "degree"]
    assert deg.lcc_fraction.iloc[0] == 1.0 and deg.lcc_fraction.iloc[1] == pytest.approx(1 / 51)
    rnd = c[c.strategy == "random"].lcc_fraction.to_numpy()
    assert rnd[-1] > 0.8
    assert R.half_life(c)["degree"] < 0.05


def test_hub_attack_beats_random_on_scale_free_graph():
    g = nx.barabasi_albert_graph(1000, 2, seed=1)
    nodes, _ = M.node_table(g, exact_limit=10, betweenness_k=100)
    c = R.attack_curves(g, nodes, max_fraction=0.2, steps=10, n_random=3)
    last = c.groupby("strategy").lcc_fraction.last()
    assert last["degree"] < last["random"] - 0.3


def test_auc_matches_brute_force():
    rng = np.random.default_rng(0)
    x, y = rng.integers(0, 10, 30), rng.integers(0, 8, 40)
    brute = np.mean([(a > b) + 0.5 * (a == b) for a in x for b in y])
    auc, p = GS.auc_test(x, y)
    assert auc == pytest.approx(brute) and 0 < p < 0.05


def test_centrality_tests_and_hub_enrichment():
    g = nx.barabasi_albert_graph(400, 3, seed=4)
    nodes = H.call_hubs(M.node_table(g)[0], 0.05)
    top = nodes.sort_values("degree", ascending=False).index[:20].tolist()
    t = GS.centrality_tests(nodes, top)
    assert t.set_index("metric").loc["degree", "auc"] > 0.95 and (t.q_value >= t.p_value - 1e-15).all()
    bg = nodes.sort_values("degree").index[:100].tolist()
    t2 = GS.centrality_tests(nodes, top, background=bg)
    assert t2.n_background.iloc[0] == 100
    e = GS.hub_enrichment(nodes, top)
    a, b, c, d = e["set_hubs"], e["other_hubs"], e["set_non_hubs"], e["other_non_hubs"]
    assert a + b + c + d == 400 and e["p_value"] == pytest.approx(
        stats.fisher_exact([[a, b], [c, d]], alternative="greater")[1])


def test_bh_and_degree_bins():
    p = np.array([0.01, 0.04, 0.03, 0.2, 0.5, 0.001])
    assert GS.bh(p) == pytest.approx(stats.false_discovery_control(p))
    nodes = pd.DataFrame({"degree": np.arange(100)}, index=[f"g{i}" for i in range(100)])
    b = GS.degree_bins(nodes, {"top": [f"g{i}" for i in range(90, 100)]})
    assert b.genes.sum() == 100 and b["top"].iloc[-1] == 1.0 and b["top"].iloc[0] == 0.0


def test_compare_graphs_counts_only_shared_genes():
    g1 = nx.Graph([("A", "B"), ("B", "C"), ("C", "D"), ("D", "X")])
    g2 = nx.Graph([("A", "B"), ("B", "C"), ("A", "D"), ("Y", "A")])
    r, rows = C.compare_graphs(g1, g2, top_fraction=0.25)
    assert r["shared_nodes"] == 4 and r["edges_1_among_shared"] == 3 and r["edges_2_among_shared"] == 3
    assert r["shared_edges"] == 2 and r["edge_jaccard"] == pytest.approx(0.5)
    assert r["top_k"] == 1 and len(rows) == 4
