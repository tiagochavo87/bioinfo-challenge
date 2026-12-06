import networkx as nx
import pandas as pd

from genenetwork import hubs as H
from genenetwork import metrics as M


def test_top_fraction_includes_ties():
    s = pd.Series({"a": 5, "b": 4, "c": 4, "d": 1, "e": 0})
    assert H.top_fraction(s, 0.4).sum() == 3


def test_hub_classes():
    g = nx.barbell_graph(6, 1)     # two 6-cliques joined through one node
    nodes, _ = M.node_table(g)
    h = H.call_hubs(nodes, fraction=0.2)
    bridge = 6
    assert h.loc[bridge, "bottleneck"] and not h.loc[bridge, "hub"]
    assert set(h.hub_class) <= set(H.HUB_CLASSES)


def test_modules_and_roles_on_two_cliques():
    g = nx.disjoint_union(nx.complete_graph(8), nx.complete_graph(8))
    g.add_edge(0, 8)
    member, info = H.detect_modules(g, seed=1)
    assert info["modules"] == 2 and info["modularity"] > 0.4
    assert len({member[v] for v in range(8)}) == 1 and member[0] != member[8]
    roles = H.module_roles(g, member)
    assert roles.loc[1, "participation"] == 0.0 and roles.loc[1, "role"] == "ultra-peripheral"
    assert roles.loc[0, "participation"] > 0
    mods = H.module_table(g, M.node_table(g)[0], member)
    assert mods.genes.tolist() == [8, 8] and mods.boundary_edges.tolist() == [1, 1]


def test_role_thresholds():
    assert H._role(3.0, 0.1) == "provincial hub" and H._role(3.0, 0.5) == "connector hub"
    assert H._role(3.0, 0.8) == "kinless hub" and H._role(0.0, 0.0) == "ultra-peripheral"
    assert H._role(0.0, 0.7) == "connector" and H._role(float("nan"), 0.1) == "unassigned"


def test_neighborhood_hops_and_cap():
    g = nx.path_graph(10)
    assert set(H.neighborhood(g, [5], hops=1)) == {4, 5, 6}
    assert set(H.neighborhood(g, [5], hops=2)) == {3, 4, 5, 6, 7}
    star = nx.star_graph(20)
    assert H.neighborhood(star, [0], hops=1, max_nodes=6).number_of_nodes() == 6
    assert H.neighborhood(g, ["absent"]).number_of_nodes() == 0
