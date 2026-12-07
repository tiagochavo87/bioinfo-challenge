import numpy as np
import pandas as pd
import pytest

from proteinstability import analysis as A
from proteinstability.core import Proteome


def _table(seqs, names=None):
    p = Proteome(seqs)
    return p.table(names=names or [""] * len(seqs)), p.composition()


def test_summary_and_drivers():
    rng = np.random.default_rng(1)
    seqs = ["M" + "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 150)) for _ in range(60)]
    df, comp = _table(seqs)
    s = A.summarize(df)
    assert s["proteins"] == 60 and 0 <= s["unstable_fraction"] <= 1
    d = A.instability_drivers(df, comp)
    assert len(d) == 20 and d.rho.abs().is_monotonic_decreasing


def test_shared_families_and_sign_test():
    # one family whose charged fraction rises with the trait in every proteome
    tables, trait = {}, {}
    for i, t in enumerate([10, 30, 50, 70, 90]):
        seq = "M" + "K" * (5 + 5 * i) + "G" * (60 - 5 * i)
        tables[f"p{i}"] = _table([seq, "MSSSSSGGGG"], ["fam", "other"])[0]
        trait[f"p{i}"] = t
    fam = A.shared_families(tables, pd.Series(trait), min_proteomes=5)
    r = fam[(fam.family == "fam") & (fam["index"] == "charged")].rho.iloc[0]
    assert r == pytest.approx(1.0)
    assert set(fam.family) == {"fam", "other"}


def test_trait_correlation_direction():
    per = pd.DataFrame({"proteome": list("abcde"), "trait": [1, 2, 3, 4, 5]})
    for c in list(A.INDICES) + ["unstable_fraction", "acidic_fraction"]:
        per[c] = per.trait * (-1 if c == "instability" else 1)
    cor = A.trait_correlations(per, "trait").set_index("column")
    assert cor.loc["instability", "spearman_rho"] == pytest.approx(-1)
    assert cor.loc["ivywrel", "spearman_rho"] == pytest.approx(1)


def test_tm_statistics():
    rng = np.random.default_rng(3)
    seqs = ["M" + "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), int(rng.integers(80, 400)))) for _ in range(120)]
    df, comp = _table(seqs)
    df["tm"] = 60 - 0.2 * df.instability + rng.normal(0, 1, len(df))
    df["organism"] = "x"
    cor = A.tm_correlations(df).set_index("column")
    assert cor.loc["instability", "spearman_rho"] < -0.5
    sv = A.stable_vs_unstable(df)
    assert sv["difference (C)"].iloc[0] > 0
    m = A.tm_model(df.reset_index(drop=True), comp, folds=4)
    assert m["scores"]["instability"]["r2"] > 0.3 and len(m["predicted"]) == len(df)
    res = A.residue_tm_correlations(df, comp)
    assert res.shape == (20, 1)


def test_partial_spearman_removes_confounder():
    rng = np.random.default_rng(0)
    z = rng.normal(size=500)
    x, y = z + rng.normal(0, 0.1, 500), z + rng.normal(0, 0.1, 500)
    assert abs(A._partial_spearman(x, y, z)) < 0.15
