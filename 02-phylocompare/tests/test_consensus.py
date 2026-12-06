from phylocompare.consensus import annotate_tree, consensus, select_splits, split_frequencies, support_on_reference
from phylocompare.io import tree_from_string as T
from phylocompare.splits import TaxonSet, tree_splits

TAXA = TaxonSet.from_names("ABCDEF")


def ss(nwks):
    return [tree_splits(T(n), TAXA) for n in nwks]


def test_majority_rule_keeps_splits_above_half():
    trees = ss(["((A,B),(C,D),(E,F));", "((A,B),(C,E),(D,F));", "((A,B),(C,D),(E,F));"])
    cons, chosen, freqs = consensus(trees)
    labels = {c.mask for c in chosen}
    s = tree_splits(cons, TAXA)
    assert s.keys == labels
    assert len(chosen) == 3  # {A,B} 3/3, {C,D} 2/3, {E,F} 2/3


def test_strict_consensus_needs_every_tree():
    trees = ss(["((A,B),(C,D),(E,F));", "((A,B),(C,E),(D,F));"])
    cons, chosen, _ = consensus(trees, min_freq=1.0)
    assert len(chosen) == 1


def test_exactly_half_is_not_majority():
    trees = ss(["((A,B),(C,D),(E,F));", "((A,C),(B,D),(E,F));"])
    _, chosen, _ = consensus(trees)
    assert len(chosen) == 1  # only {E,F}; {A,B} and {A,C} are at 0.5 and conflict


def test_greedy_adds_compatible_minority_splits():
    trees = ss(["((A,B),(C,D),(E,F));", "((A,B),(C,D),(E,F));", "((A,C),(B,D),(E,F));",
                "((A,E),(B,D),(C,F));", "((A,B),(C,E),(D,F));"])
    freqs = split_frequencies(trees)
    strict = select_splits(freqs, TAXA, 0.5)
    greedy = select_splits(freqs, TAXA, 0.5, greedy=True)
    assert len(greedy) > len(strict) and len(greedy) <= 3


def test_support_mapping_on_reference():
    ref_tree = T("((A,B),(C,D),(E,F));")
    ref = tree_splits(ref_tree, TAXA)
    trees = ss(["((A,B),(C,D),(E,F));", "((A,B),(C,E),(D,F));"])
    sup = support_on_reference(ref, trees)
    assert sorted(sup.values()) == [0.5, 0.5, 1.0]
    annotate_tree(ref_tree, TAXA, sup)
    vals = sorted(c.confidence for c in ref_tree.get_nonterminals() if c.confidence is not None)
    assert vals == [0.5, 0.5, 1.0]
