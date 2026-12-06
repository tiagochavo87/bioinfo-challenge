"""Cross-check PhyloCompare against DendroPy, an independent reference implementation.

Uses the real Pythonidae trees in data/. Skipped if DendroPy is not installed.
"""
import gzip
import itertools
import random
from pathlib import Path

import pytest

from phylocompare.consensus import consensus
from phylocompare.distances import encode_all, pair_distance, rf_matrix
from phylocompare.io import read_many, read_trees, tree_from_string
from phylocompare.splits import common_taxa, tree_splits

dendropy = pytest.importorskip("dendropy")
from dendropy.calculate import treecompare  # noqa: E402

SINGLE = ["pythonidae_ml.nex", "pythonidae_mrbayes_con.nex", "pythonidae_beast_mcc.nex",
          "gene_trees/CR_nj.nwk", "gene_trees/CYTB_nj.nwk", "gene_trees/12S_nj.nwk", "gene_trees/16S_nj.nwk",
          "gene_trees/concatenated_nj.nwk"]


def _dp_tree(path, tns):
    text = path.read_text(encoding="utf-8")
    schema = "nexus" if text.lstrip().upper().startswith("#NEXUS") else "newick"
    return dendropy.Tree.get(data=text, schema=schema, taxon_namespace=tns, preserve_underscores=True,
                             rooting="force-unrooted")


def _dp_mcmc(path, tns, burnin):
    text = gzip.decompress(path.read_bytes()).decode("utf-8")
    tl = dendropy.TreeList.get(data=text, schema="nexus", taxon_namespace=tns, preserve_underscores=True,
                               rooting="force-unrooted")
    return list(tl)[burnin:]


DATA = Path(__file__).resolve().parents[1] / "data"


@pytest.fixture(scope="module")
def pairs():
    tns = dendropy.TaxonNamespace()
    mine = [read_trees(DATA / p).trees[0] for p in SINGLE]
    theirs = [_dp_tree(DATA / p, tns) for p in SINGLE]
    run = read_trees(DATA / "mrbayes" / "run1.t.gz", burnin=25).trees
    mine += random.Random(7).sample(run, 12)
    sampled_idx = [t.index for t in mine[len(SINGLE):]]
    all_run = _dp_mcmc(DATA / "mrbayes" / "run1.t.gz", tns, 0)
    theirs += [all_run[i] for i in sampled_idx]
    taxa, _ = common_taxa(mine)
    return taxa, encode_all(mine, taxa), theirs


def test_rf_matches_dendropy(pairs):
    taxa, ss, dps = pairs
    for i, j in itertools.combinations(range(len(ss)), 2):
        assert pair_distance(ss[i], ss[j]).rf == treecompare.symmetric_difference(dps[i], dps[j])


def test_weighted_rf_and_branch_score_match_dendropy(pairs):
    taxa, ss, dps = pairs
    for i, j in itertools.combinations(range(len(ss)), 2):
        d = pair_distance(ss[i], ss[j])
        assert d.weighted_rf == pytest.approx(treecompare.weighted_robinson_foulds_distance(dps[i], dps[j]),
                                              rel=1e-9, abs=1e-9)
        assert d.branch_score == pytest.approx(treecompare.euclidean_distance(dps[i], dps[j]),
                                               rel=1e-9, abs=1e-9)


def test_matrix_matches_dendropy(pairs):
    taxa, ss, dps = pairs
    M = rf_matrix(ss)
    for i, j in itertools.combinations(range(len(ss)), 2):
        assert M[i, j] == treecompare.symmetric_difference(dps[i], dps[j])


def test_majority_consensus_matches_dendropy(data_dir):
    paths = sorted((data_dir / "mrbayes").glob("run*.t.gz"))
    trees, _ = read_many(paths, burnin=25)
    taxa, _ = common_taxa(trees)
    cons, _, _ = consensus(encode_all(trees, taxa))
    tns = dendropy.TaxonNamespace()
    tl = dendropy.TreeList(taxon_namespace=tns)
    for p in paths:
        tl.extend(_dp_mcmc(p, tns, 25))
    assert len(tl) == len(trees) == 304
    ref = tl.consensus(min_freq=0.5)
    ref_mine = tree_from_string(ref.as_string("newick", suppress_rooting=True))
    assert tree_splits(cons, taxa).keys == tree_splits(ref_mine, taxa).keys
