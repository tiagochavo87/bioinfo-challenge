"""Hand-checked cases for splits, RF and its variants."""
import math

import pytest

from phylocompare.distances import (branch_score, classify_splits, normalized_rf, pair_distance, rf_distance,
                                    rf_matrix, weighted_rf)
from phylocompare.io import tree_from_string as T
from phylocompare.splits import TaxonSet, common_taxa, compatible, leaf_names, tree_splits


def S(newick, taxa=None, rooted=False):
    t = T(newick)
    taxa = taxa or TaxonSet.from_names(leaf_names(t))
    return tree_splits(t, taxa, rooted)


def test_identical_trees_have_zero_distance():
    a = S("((A,B),(C,D),(E,F));")
    assert rf_distance(a, a) == 0 and normalized_rf(a, a) == 0


def test_binary_six_taxa_has_n_minus_3_splits():
    assert len(S("((A,B),(C,D),(E,F));")) == 3
    assert len(S("(((A,B),C),(D,(E,F)));")) == 3  # rooted input: root edge counted once


def test_rerooting_does_not_change_unrooted_splits():
    taxa = TaxonSet.from_names("ABCDEF")
    a = S("((A,B),(C,D),(E,F));", taxa)
    b = S("(((C,D),(E,F)),(A,B));", taxa)
    c = S("(A,(B,((C,D),(E,F))));", taxa)
    assert a.keys == b.keys == c.keys


def test_known_rf_values():
    taxa = TaxonSet.from_names("ABCDE")
    a = S("((A,B),C,(D,E));", taxa)
    b = S("((A,C),B,(D,E));", taxa)
    assert rf_distance(a, b) == 2  # {A,B} vs {A,C}; {D,E} shared
    assert normalized_rf(a, b) == pytest.approx(0.5)
    taxa6 = TaxonSet.from_names("ABCDEF")
    x = S("((A,B),(C,D),(E,F));", taxa6)
    y = S("((A,C),(B,E),(D,F));", taxa6)
    assert rf_distance(x, y) == 6 and normalized_rf(x, y) == 1.0  # maximal: 2(n-3)


def test_rooted_mode_sees_root_position():
    taxa = TaxonSet.from_names("ABCD")
    a = S("((A,B),(C,D));", taxa, rooted=True)
    b = S("(A,(B,(C,D)));", taxa, rooted=True)
    assert rf_distance(a, b) == 2  # clusters {A,B} vs {B,C,D}
    au, bu = S("((A,B),(C,D));", taxa), S("(A,(B,(C,D)));", taxa)
    assert rf_distance(au, bu) == 0  # same unrooted tree


def test_polytomy_counts_as_missing_split():
    taxa = TaxonSet.from_names("ABCDEF")
    binary = S("((A,B),(C,D),(E,F));", taxa)
    star = S("(A,B,C,D,E,F);", taxa)
    d = pair_distance(binary, star)
    assert d.rf == 3 and d.max_rf == 3 and d.rf_normalized == 1.0


def test_conflict_vs_unresolved():
    taxa = TaxonSet.from_names("ABCDEF")
    a = S("((A,B),(C,D),(E,F));", taxa)
    b = S("((A,C),B,D,(E,F));", taxa)  # {A,C} contradicts {A,B} and {C,D}; b is unresolved elsewhere
    rows = {(r["split"], r["in"]): r["status"] for r in classify_splits(a, b)}
    assert rows[("{E, F}", "both")] == "shared"
    assert rows[("{A, B}", "only A")] == "conflict"
    assert rows[("{C, D}", "only A")] == "conflict"
    assert rows[("{A, C}", "only B")] == "conflict"
    c = S("((A,B),C,D,E,F);", taxa)
    rows = {(r["split"], r["in"]): r["status"] for r in classify_splits(a, c)}
    assert rows[("{C, D}", "only A")] == "unresolved"


def test_weighted_rf_and_branch_score_by_hand():
    taxa = TaxonSet.from_names("ABCD")
    a = S("((A:1,B:1):2,(C:1,D:1):0);", taxa)  # internal edge = 2 + 0
    b = S("((A:1,C:1):1,(B:1,D:2):0);", taxa)
    # terminal diffs: D 1; internal: {A,B} 2 vs 0 and {A,C} 0 vs 1 -> stored as complements
    assert weighted_rf(a, b) == pytest.approx(1 + 2 + 1)
    assert branch_score(a, b) == pytest.approx(math.sqrt(1 + 4 + 1))


def test_missing_lengths_give_no_weighted_value():
    taxa = TaxonSet.from_names("ABCD")
    d = pair_distance(S("((A,B),(C,D));", taxa), S("((A,C),(B,D));", taxa))
    assert d.weighted_rf is None and d.branch_score is None


def test_pruning_to_common_taxa():
    from phylocompare.io import NamedTree
    t1, t2 = T("((A,B),(C,D),(E,X));"), T("((A,B),(C,E),D);")
    taxa, dropped = common_taxa([NamedTree("t1", t1), NamedTree("t2", t2)])
    assert taxa.names == tuple("ABCDE") and dropped == {"t1": ["X"]}
    a, b = tree_splits(t1, taxa), tree_splits(t2, taxa)
    assert len(a) == 2 and rf_distance(a, b) == 2


def test_duplicate_labels_are_rejected():
    with pytest.raises(ValueError, match="duplicated"):
        leaf_names(T("((A,B),(A,C));"))


def test_compatibility_rules():
    full = 0b11111
    assert compatible(0b00011, 0b00111, full)       # nested
    assert compatible(0b00011, 0b01100, full)       # disjoint
    assert not compatible(0b00110, 0b01100, full)   # overlap


def test_matrix_matches_pairwise():
    taxa = TaxonSet.from_names("ABCDEFG")
    nwk = ["((A,B),(C,D),(E,(F,G)));", "((A,C),(B,D),(E,(F,G)));", "(A,B,C,D,E,F,G);", "((A,G),(B,F),(C,(D,E)));"]
    ss = [S(n, taxa) for n in nwk]
    M = rf_matrix(ss)
    for i in range(4):
        for j in range(4):
            assert M[i, j] == rf_distance(ss[i], ss[j])


def test_genus_monophyly():
    from phylocompare.splits import monophyly_table
    taxa = TaxonSet.from_names(["Aa_x", "Aa_y", "Bb_x", "Bb_y", "Cc_x", "Cc_y"])
    t1 = S("((Aa_x,Aa_y),(Bb_x,Bb_y),(Cc_x,Cc_y));", taxa)
    t2 = S("((Aa_x,Bb_y),(Bb_x,Aa_y),(Cc_x,Cc_y));", taxa)
    rows = {r["genus"]: r["fraction"] for r in monophyly_table([t1, t2], taxa)}
    assert rows == {"Aa": 0.5, "Bb": 0.5, "Cc": 1.0}
