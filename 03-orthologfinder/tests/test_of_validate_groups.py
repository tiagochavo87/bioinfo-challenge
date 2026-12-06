import pandas as pd
import pytest

from orthologfinder.groups import occupancy_summary, ortholog_groups, presence_matrix
from orthologfinder.validate import (norm_product, product_similarity, read_truth_pairs, validate_by_label,
                                     validate_by_pairs)


def test_product_normalization():
    assert norm_product("hypothetical protein") == ""
    assert norm_product("Expressed protein of unknown function") == ""
    assert norm_product("Putative DNA gyrase, A subunit") == "dna gyrase a subunit"
    assert product_similarity("dna gyrase a subunit", "dna gyrase subunit a") == 1.0
    assert product_similarity("chaperonin groel", "60 kda chaperonin cpn60") == 0.5
    assert product_similarity("gtp pyrophosphokinase", "guanosine polyphosphate pyrophosphohydrolases") == 0


def test_validate_by_gene():
    ta = pd.DataFrame({"gene": ["psbA", "rbcL", "", "atpA"], "product": ""}, index=["a1", "a2", "a3", "a4"])
    tb = pd.DataFrame({"gene": ["PSBA", "atpB", "x", "atpA"], "product": ""}, index=["b1", "b2", "b3", "b4"])
    rbh = pd.DataFrame({"a": ["a1", "a2", "a3"], "b": ["b1", "b2", "b3"]})
    s, df = validate_by_label(rbh, ta, tb, "gene")
    assert df["agreement"].tolist() == ["match", "mismatch", "unlabelled"]
    assert s["precision"] == 0.5 and s["shared_labels"] == 2 and s["recall"] == 0.5
    assert s["missed_labels"] == ["atpa"]


def test_validate_by_pairs(tmp_path):
    f = tmp_path / "truth.tsv"
    f.write_text("id_a\tid_b\na1\tb1\na2\tb9\nzz\tb2\n", encoding="utf-8")
    truth = read_truth_pairs(f)
    assert ("a1", "b1") in truth and len(truth) == 3
    rbh = pd.DataFrame({"a": ["a1", "a2"], "b": ["b1", "b2"]})
    s, _ = validate_by_pairs(rbh, truth, {"a1", "a2"}, {"b1", "b2", "b9"})
    assert s["reference_pairs"] == 2 and s["precision"] == 0.5 and s["recall"] == 0.5


def test_groups_from_rbh():
    t = lambda pairs: pd.DataFrame(pairs, columns=["a", "b"]).assign(bitscore=100.0)  # noqa: E731
    rbh = {("X", "Y"): t([("x1", "y1"), ("x2", "y2")]),
           ("X", "Z"): t([("x1", "z1"), ("x2", "z2"), ("x2", "z3")]),
           ("Y", "Z"): t([("y1", "z1")])}
    groups, members = ortholog_groups(rbh, {"X": ["x1", "x2", "x3"], "Y": ["y1", "y2"], "Z": ["z1", "z2", "z3"]})
    g = groups.set_index("X")
    assert g.loc["x1", "single_copy"] and g.loc["x1", "density"] == 1.0          # full triangle
    assert not g.loc["x2", "single_copy"] and g.loc["x2", "Z"] == "z2,z3"
    assert g.loc["x2", "density"] == pytest.approx(3 / 6)
    assert g.loc["x3", "size"] == 1
    pm = presence_matrix(groups, ["X", "Y", "Z"])
    assert pm.loc[g.loc["x2", "group"]].tolist() == [1, 1, 2]
    occ = occupancy_summary(groups, 3)
    assert occ["core_all_proteomes"] == 2 and occ["core_single_copy"] == 1 and occ["singletons"] == 1
    assert len(members) == 8
