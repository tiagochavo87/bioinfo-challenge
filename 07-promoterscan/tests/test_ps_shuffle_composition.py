from collections import Counter

import numpy as np
import pytest

from promoterscan.composition import dinucleotide_freq, positional_profile, promoter_class
from promoterscan.shuffle import dinuc_shuffle
from ps_helpers import cpg_rich, random_seq


def _di(s):
    return Counter(a + b for a, b in zip(s, s[1:]) if "N" not in a + b)


@pytest.mark.parametrize("seed", range(5))
def test_shuffle_keeps_dinucleotides(seed):
    s = random_seq(700, 0.55, seed) + cpg_rich(300, seed)
    t = dinuc_shuffle(s, seed)
    assert len(t) == len(s) and _di(s) == _di(t) and t != s
    assert t[0] == s[0] and t[-1] == s[-1]


def test_shuffle_keeps_n_in_place_and_is_seeded():
    s = random_seq(200, 0.5, 1) + "NNNNN" + random_seq(200, 0.5, 2)
    t = dinuc_shuffle(s, 3)
    assert t[200:205] == "NNNNN" and t == dinuc_shuffle(s, 3) and t != dinuc_shuffle(s, 4)


def test_promoter_classes():
    assert promoter_class(cpg_rich(1000, 1))[0] == "HCP"
    assert promoter_class(random_seq(1000, 0.4, 1).replace("CG", "CA"))[0] == "LCP"


def test_positional_profile_sees_gc_rise():
    seqs = [random_seq(500, 0.35, i) + cpg_rich(500, i) for i in range(10)]
    pr = positional_profile(seqs, 50, 50)
    assert pr.gc.iloc[-1] > pr.gc.iloc[0] + 0.2 and pr.cpg_oe.iloc[-1] > 0.6


def test_cpg_depletion_rho():
    rng = np.random.default_rng(0)
    s = "".join(rng.choice(list("ACGT"), 5000)).replace("CG", "TG")
    d = dinucleotide_freq([s]).set_index("dinucleotide")
    assert d.loc["CG", "rho"] < 0.05 < d.loc["TG", "rho"]
