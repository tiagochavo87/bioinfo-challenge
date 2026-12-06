import math

import numpy as np
import pytest

from genoqc.metrics import (assembly_stats, dinucleotide_rho, longest_run, n_runs, nx_stats,
                            predict_ori_ter, sequence_stats, sliding_windows)


def test_gc_ignores_n_and_ambiguous():
    s = sequence_stats("x", "GGCCAATTNNNNRY")
    assert s.gc_percent == 50.0
    assert s.n_count == 4 and s.ambiguous_count == 2 and s.invalid_count == 0
    assert s.n_gaps == 1 and s.longest_n_run == 4
    assert s.composition == {"A": 2, "C": 2, "G": 2, "T": 2, "N": 4, "other": 2}


def test_skews_and_lowercase():
    s = sequence_stats("x", "gggcAAAT")
    assert s.gc_skew == pytest.approx((3 - 1) / 4)
    assert s.at_skew == pytest.approx((3 - 1) / 4)
    assert s.lowercase_percent == 50.0


def test_invalid_chars_counted():
    s = sequence_stats("x", "ACGT-*XACGT")
    assert s.invalid_count == 3


def test_empty_sequence_is_nan_not_crash():
    s = sequence_stats("x", "")
    assert s.length == 0 and math.isnan(s.gc_percent)


def test_longest_run_and_n_runs():
    assert longest_run("ACGTTTTTGAAAC") == (5, "T")
    assert n_runs("NNACNNNA") == [(0, 2), (4, 7)]


def test_dinucleotide_rho_uniform_random_close_to_one():
    rng = np.random.default_rng(0)
    seq = "".join(rng.choice(list("ACGT"), 200_000))
    rho = dinucleotide_rho(seq)
    assert all(abs(v - 1) < 0.05 for v in rho.values())


def test_cpg_depletion_detected():
    # sequence with no CG at all
    seq = "CAGT" * 1000
    assert sequence_stats("x", seq).cpg_obs_exp == 0.0


@pytest.mark.parametrize("lengths,n50,l50", [
    ([100], 100, 1),
    ([80, 70, 50, 40, 30, 20], 70, 2),   # total 290, half 145: 80+70=150
    ([10, 10, 10, 10], 10, 2),
])
def test_nx(lengths, n50, l50):
    assert nx_stats(lengths, 50) == (n50, l50)


def test_assembly_stats_aggregate():
    stats = [sequence_stats("a", "GGGG"), sequence_stats("b", "AAAANNNN")]
    a = assembly_stats(stats)
    assert a["total_length"] == 12 and a["n_sequences"] == 2
    assert a["gc_percent"] == 50.0
    assert a["n_percent"] == pytest.approx(100 * 4 / 12, abs=1e-3)


def test_sliding_windows_linear_matches_naive():
    rng = np.random.default_rng(1)
    seq = "".join(rng.choice(list("ACGTN"), 5000, p=[.3, .2, .2, .29, .01]))
    w = sliding_windows(seq, 300, 100)
    assert len(w["gc"]) == (5000 - 300) // 100 + 1
    for i, st in enumerate(w["start"][:10]):
        sub = seq[st:st + 300]
        gc = sub.count("G") + sub.count("C")
        valid = sum(sub.count(b) for b in "ACGT")
        assert w["gc"][i] == pytest.approx(100 * gc / valid)
        assert w["skew"][i] == pytest.approx((sub.count("G") - sub.count("C")) / gc)


def test_sliding_windows_circular_wraps():
    seq = "G" * 50 + "A" * 900 + "C" * 50
    w = sliding_windows(seq, 100, 50, circular=True)
    assert len(w["start"]) == 20
    last = w["start"].tolist().index(950)
    assert w["gc"][last] == pytest.approx(100.0)     # 50 C + 50 G (wrap)
    assert w["skew"][last] == pytest.approx(0.0)


def test_windows_mostly_n_are_nan():
    w = sliding_windows("N" * 80 + "ACGT" * 5, 100, 100)
    assert np.isnan(w["gc"][0])


def test_window_larger_than_sequence():
    w = sliding_windows("ACGT", 1000, 500)
    assert len(w["gc"]) == 1 and w["gc"][0] == 50.0


def test_bad_window_raises():
    with pytest.raises(ValueError):
        sliding_windows("ACGT", 0, 1)


def test_ori_ter_on_synthetic_bacterial_skew():
    # leading strand G-rich in the 1st half, C-rich in the 2nd -> cumulative min at ~0, max at ~middle
    half = "G" * 30 + "C" * 20 + "AT" * 25
    other = "C" * 30 + "G" * 20 + "AT" * 25
    seq = half * 100 + other * 100
    ot = predict_ori_ter(sliding_windows(seq, 1000, 500, circular=True))
    assert abs(ot["ter_estimate"] - len(seq) / 2) <= 1000
