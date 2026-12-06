"""Selection calls, FDR, bootstrap and sliding windows."""
import numpy as np
import pandas as pd
import pytest

from er_helpers import simulate_pair
from evorate.codon import genetic_code
from evorate.io import encode, pair_table
from evorate.methods import ng86
from evorate.selection import Options, analyze_pair, bh, bootstrap_omega, classify, site_contributions, windows

GC = genetic_code(1)


def test_benjamini_hochberg():
    p = pd.Series([0.01, 0.04, 0.03, 0.2, np.nan])
    q = bh(p)
    assert q.iloc[0] == pytest.approx(0.04)
    assert q.iloc[1] == pytest.approx(0.16 / 3) and q.iloc[2] == pytest.approx(0.16 / 3)
    assert q.iloc[3] == pytest.approx(0.2) and np.isnan(q.iloc[4])


def test_bootstrap_is_reproducible_and_brackets_estimate():
    s1, s2 = simulate_pair(0.4, 2.0, 0.3, 400, seed=5)
    F = pair_table(encode(s1, GC), encode(s2, GC), GC.n)
    b1, b2 = bootstrap_omega(F, GC, 100, seed=7), bootstrap_omega(F, GC, 100, seed=7)
    assert np.array_equal(b1, b2)
    w = ng86(F, GC)["omega"]
    assert np.quantile(b1, 0.025) < w < np.quantile(b1, 0.975)


def test_classify_calls():
    rows = []
    for omega, seed in [(0.1, 1), (3.0, 2)]:
        s1, s2 = simulate_pair(0.5, 2.0, omega, 800, seed=seed)
        F = pair_table(encode(s1, GC), encode(s2, GC), GC.n)
        rows.append(analyze_pair(F, GC, Options(bootstrap=0)))
    x = encode("ATGGCT" * 50, GC)
    rows.append(analyze_pair(pair_table(x, x, GC.n), GC, Options(bootstrap=0)))
    df = classify(pd.DataFrame(rows), Options())
    assert df["selection"].tolist() == ["purifying", "positive", "identical"]


def test_full_length_window_equals_whole_gene():
    s1, s2 = simulate_pair(0.3, 2.0, 0.5, 120, seed=9)
    x, y = encode(s1, GC), encode(s2, GC)
    con = site_contributions(np.vstack([x, y]), GC)
    w = windows(con, size=120, step=10)
    whole = ng86(pair_table(x, y, GC.n), GC)
    assert len(w) == 1
    assert w["dN"].iloc[0] == pytest.approx(whole["dN"]) and w["dS"].iloc[0] == pytest.approx(whole["dS"])
    assert len(windows(con, size=30, step=10)) == 10
