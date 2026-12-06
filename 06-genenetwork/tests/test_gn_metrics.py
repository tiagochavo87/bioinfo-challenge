import networkx as nx
import numpy as np
import pytest

from genenetwork import metrics as M


@pytest.fixture(scope="module")
def karate():
    return nx.karate_club_graph()


def test_known_karate_values(karate):
    df, how = M.node_table(karate)
    assert how["betweenness"].startswith("exact")
    assert df.loc[33, "degree"] == 17 and df.loc[0, "degree"] == 16
    assert df.loc[0, "betweenness"] == pytest.approx(0.43763528, abs=1e-7)   # published value (normalised)
    assert df.index[0] in (0, 33)
    assert df.loc[0, "core"] == 4


def test_closeness_matches_networkx_on_disconnected_graph():
    g = nx.disjoint_union(nx.karate_club_graph(), nx.path_graph(5))
    g.add_node("lonely")
    ours = M.closeness(g, block=7)
    ref = nx.closeness_centrality(g)
    assert max(abs(ours[v] - ref[v]) for v in g) < 1e-12


def test_eigenvector_on_largest_component():
    g = nx.disjoint_union(nx.karate_club_graph(), nx.path_graph(3))
    ev = M.eigenvector(g)
    ref = nx.eigenvector_centrality_numpy(nx.karate_club_graph())
    assert max(abs(ev[v] - ref[v]) for v in range(34)) < 1e-8
    assert ev[34] == ev[35] == ev[36] == 0.0


def test_batched_brandes_equals_networkx():
    g = nx.disjoint_union(nx.barabasi_albert_graph(300, 2, seed=3), nx.path_graph(6))
    g.add_node("lonely")
    ours, how = M.betweenness(g)
    ref = nx.betweenness_centrality(g)
    assert how == "exact (Brandes)" and max(abs(ours[v] - ref[v]) for v in g) < 1e-12
    raw = M.brandes(g, batch=7)                      # batch size must not change the result
    assert np.allclose(raw * (1 / (len(g) - 1) / (len(g) - 2)), [ref[v] for v in g])


def test_estimated_betweenness_tracks_exact():
    g = nx.barabasi_albert_graph(1500, 3, seed=2)
    est, how = M.betweenness(g, exact_limit=100, k=300)
    ex = nx.betweenness_centrality(g)
    v = list(g)
    assert "300 random source" in how
    assert np.corrcoef([est[x] for x in v], [ex[x] for x in v])[0, 1] > 0.95


def test_path_stats_exact_and_sampled():
    g = nx.path_graph(5)
    s = M.path_stats(g, samples=10)
    assert s["diameter"] == 4 and s["mean_path_length"] == pytest.approx(2.0) and s["path_exact"]
    s2 = M.path_stats(nx.barabasi_albert_graph(800, 2, seed=1), samples=100)
    assert not s2["path_exact"] and 2 < s2["mean_path_length"] < 8


def test_powerlaw_fit_recovers_exponent():
    rng = np.random.default_rng(3)
    k = np.floor(5 * (1 - rng.random(20000)) ** (-1 / 1.5)).astype(int)   # P(k) ~ k^-2.5 above 5
    f = M.powerlaw_fit(k)
    assert f["alpha"] == pytest.approx(2.5, abs=0.12) and f["ks"] < 0.05
    assert M.powerlaw_fit([1, 2, 3])["alpha"] is None


def test_summary_and_distribution(karate):
    s = M.summary(karate)
    assert s["nodes"] == 34 and s["edges"] == 78 and s["components"] == 1 and s["lcc_fraction"] == 1.0
    assert s["transitivity"] == pytest.approx(nx.transitivity(karate))
    d = M.degree_distribution(karate)
    assert d.nodes.sum() == 34 and d.ccdf.iloc[0] == 1.0


def test_clustering_null(karate):
    r = M.clustering_null(karate, n_random=4)
    assert not r["skipped"] and r["fold"] > 1
    assert M.clustering_null(karate, max_edges=10)["skipped"]
