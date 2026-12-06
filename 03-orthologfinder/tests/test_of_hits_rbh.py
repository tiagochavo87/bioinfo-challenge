import pandas as pd
import pytest

from orthologfinder.hits import HitFilter, _union_length, apply_filter, merge_hsps, read_tabular
from orthologfinder.rbh import best_hits, category_counts, classify, reciprocal_best_hits

from of_helpers import write_hits


def test_union_length():
    import numpy as np
    assert _union_length(np.array([1, 50]), np.array([60, 100])) == 100     # overlapping
    assert _union_length(np.array([1, 81]), np.array([40, 100])) == 60      # disjoint
    assert _union_length(np.array([100]), np.array([51])) == 50             # minus strand order


def test_read_12_and_14_columns(tmp_path):
    f14 = write_hits(tmp_path / "h14.tsv", [("a1", "b1", 90, 100, 1, 100, 1, 100, 1e-50, 200, 100, 110)])
    d = read_tabular(f14)
    assert d.loc[0, "slen"] == 110
    f12 = tmp_path / "h12.tsv"
    f12.write_text("a1\tb1\t90\t100\t0\t0\t1\t100\t1\t100\t1e-50\t200\n", encoding="utf-8")
    with pytest.raises(ValueError):
        read_tabular(f12)
    d = read_tabular(f12, qlen={"a1": 100}, slen={"b1": 120})
    assert d.loc[0, "slen"] == 120
    bad = tmp_path / "bad.tsv"
    bad.write_text("a\tb\tc\n", encoding="utf-8")
    with pytest.raises(ValueError):
        read_tabular(bad)


def test_merge_hsps_coverage(tmp_path):
    f = write_hits(tmp_path / "h.tsv", [
        ("a1", "b1", 80, 50, 1, 50, 1, 50, 1e-20, 100, 100, 100),     # two HSPs: coverage is their union
        ("a1", "b1", 60, 40, 61, 100, 61, 100, 1e-5, 40, 100, 100),
        ("a1", "b2", 90, 30, 1, 30, 1, 30, 1e-8, 60, 100, 300),
    ])
    m = merge_hsps(read_tabular(f)).set_index(["query", "subject"])
    assert m.loc[("a1", "b1"), "bitscore"] == 100 and m.loc[("a1", "b1"), "pident"] == 80
    assert m.loc[("a1", "b1"), "qcov"] == pytest.approx(0.9)
    assert m.loc[("a1", "b1"), "n_hsps"] == 2
    assert m.loc[("a1", "b2"), "scov"] == pytest.approx(0.1)
    kept = apply_filter(m.reset_index(), HitFilter(1e-5, 0, 0.5))
    assert list(kept["subject"]) == ["b1"]
    assert apply_filter(m.reset_index(), HitFilter(1e-5, 85, 0.0))["subject"].tolist() == ["b2"]


def _pairs(rows):
    return pd.DataFrame(rows, columns=["query", "subject", "bitscore"]).assign(
        pident=50.0, evalue=1e-10, qcov=1.0, scov=1.0, aln_length=100, n_hsps=1, qlen=100, slen=100)


def test_rbh_ties_and_nonreciprocal():
    # a1<->b1 clear RBH; a2 has two identical best hits b2/b3 (e.g. IR copies) that both point back to a2;
    # a3's best hit is b1, but b1 prefers a1 -> not reciprocal; a4 has nothing.
    ab = _pairs([("a1", "b1", 300), ("a1", "b2", 50), ("a2", "b2", 200), ("a2", "b3", 200), ("a3", "b1", 120)])
    ba = _pairs([("b1", "a1", 310), ("b1", "a3", 118), ("b2", "a2", 205), ("b3", "a2", 205)])
    assert best_hits(ab).groupby("query").size().to_dict() == {"a1": 1, "a2": 2, "a3": 1}
    r = reciprocal_best_hits(ab, ba)
    assert set(zip(r["a"], r["b"])) == {("a1", "b1"), ("a2", "b2"), ("a2", "b3")}
    assert r.set_index("b").loc["b2", "tie"] and not r.set_index("b").loc["b1", "tie"]
    assert r.set_index("b").loc["b1", "bitscore"] == 300           # the lower of the two directions
    st = classify(["a1", "a2", "a3", "a4"], ab, set(r["a"]))
    assert st.set_index("id")["status"].to_dict() == {
        "a1": "RBH", "a2": "RBH", "a3": "best hit not reciprocal", "a4": "no hit"}
    assert category_counts(st) == {"RBH": 2, "best hit not reciprocal": 1, "no hit": 1}
    # with a tolerance, near-ties also count
    assert best_hits(_pairs([("q", "x", 100), ("q", "y", 99.5)]), tie_tolerance=1).shape[0] == 2


def test_rbh_empty():
    empty = _pairs([])
    assert reciprocal_best_hits(empty, empty).empty
