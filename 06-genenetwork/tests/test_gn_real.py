"""Checks on the committed STRING v12 slices and the Hart et al. gene lists."""
import gzip

import pytest

from genenetwork.io import load_network, read_gene_table

from gn_helpers import ALIASES, CEG, INFO, LINKS, NEG, PHYSICAL


@pytest.fixture(scope="module")
def human():
    return load_network(LINKS, info=INFO, aliases=ALIASES)


def test_committed_slices_match_their_description(human):
    g = human.graph
    assert g.number_of_nodes() == 16201 and g.number_of_edges() == 236930
    assert g.degree("TP53") == 766 and min(w for _, _, w in g.edges(data="weight")) >= 0.7
    with gzip.open(PHYSICAL, "rt", encoding="utf-8") as fh:
        assert sum(1 for _ in fh) - 1 == 210667


def test_old_symbols_reach_current_names(human):
    genes, hgnc = read_gene_table(CEG)
    mapped, table = human.resolver.map_genes(genes, hgnc)
    assert len(genes) == 684 and len(mapped) >= 680
    how = dict(zip(table.input, table.node))
    assert how["AARS"] == "AARS1" and how["HIST2H2AA3"].startswith("H2AC")
    neg, nh = read_gene_table(NEG)
    _, t2 = human.resolver.map_genes(neg, nh)
    assert t2.node.notna().sum() >= 900 and t2.has_links.sum() < t2.node.notna().sum()
