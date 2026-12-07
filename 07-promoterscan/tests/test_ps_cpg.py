import numpy as np
import pytest

from promoterscan.composition import oe_ratio, seq_stats
from promoterscan.cpg import Rules, find_islands, island_table, overlap_bp
from promoterscan.seqio import Record, encode
from ps_helpers import background, cpg_rich, no_cpg


def test_oe_formula_gardiner_garden():
    # 10 C, 10 G, 5 CpG in 100 bp -> 5 * 100 / (10 * 10) = 5
    assert oe_ratio(5, 10, 10, 100) == pytest.approx(5.0)
    st = seq_stats("CGCGAATT")
    assert st["cpg"] == 2 and st["cpg_oe"] == pytest.approx(2 * 8 / (2 * 2))


def test_planted_island_found_with_bounds():
    left, isl, right = background(3000, 1), cpg_rich(1000, 2), background(3000, 3)
    s = left + isl + right
    for crit in ("ggf", "tj"):
        hits = find_islands(s, Rules.named(crit))
        assert len(hits) == 1
        a, b = hits[0]
        assert abs(a - 3000) < 60 and abs(b - 4000) < 60
        assert s[a:a + 2] == "CG" and s[b - 2:b] == "CG"     # trimmed to CpG ends


def test_no_island_in_cpg_depleted_gc_rich_dna():
    rng = np.random.default_rng(5)
    s = "".join(rng.choice(list("ACGT"), size=4000, p=[.15, .35, .35, .15]))  # GC-rich
    s = no_cpg(s)
    assert find_islands(s, Rules.named("ggf")) == []


@pytest.mark.parametrize("crit", ["ggf", "tj"])
def test_every_island_meets_its_criteria(crit):
    rules = Rules.named(crit)
    s = "".join(background(800, i) + cpg_rich(300 + 100 * i, i) for i in range(8))
    tab = island_table([Record("x", s)], rules)
    assert len(tab) > 0
    assert (tab.length >= rules.min_len).all()
    assert bool(rules.passes(tab.gc.to_numpy(), tab.cpg_oe.to_numpy()).all())


def test_takai_jones_is_stricter_than_ggf():
    s = "".join(background(600, i) + cpg_rich(260 + 120 * (i % 5), 10 + i) for i in range(20))
    ggf = find_islands(s, Rules.named("ggf"))
    tj = find_islands(s, Rules.named("tj"))
    assert len(tj) < len(ggf)
    assert min(b - a for a, b in tj) >= 500
    short = [(a, b) for a, b in ggf if b - a < 500]
    assert short and overlap_bp(short, tj) < sum(b - a for a, b in short)   # short GGF islands are dropped


def test_soft_masked_repeats_can_be_ignored():
    isl = cpg_rich(1000, 4)
    s = background(1000, 1) + isl.lower() + background(1000, 2)
    assert len(find_islands(s, Rules.named("ggf"))) == 1
    assert find_islands(s, Rules.named("ggf"), mask_lower=True) == []
    assert find_islands(encode(s, True), Rules.named("ggf")) == []


def test_n_runs_split_islands():
    isl = cpg_rich(1200, 7)
    s = isl[:600] + "N" * 50 + isl[600:]
    hits = find_islands(s, Rules.named("ggf"))
    assert len(hits) == 2 and all("N" not in s[a:b] for a, b in hits)


def test_custom_rules_override():
    r = Rules.named("ggf", min_len=500)
    assert r.min_len == 500 and r.gc == 0.5
    with pytest.raises(ValueError):
        Rules.named("ucsc")


def test_overlap_bp():
    assert overlap_bp([(0, 10), (20, 30)], [(5, 25)]) == 10
