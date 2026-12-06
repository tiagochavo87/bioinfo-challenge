import math

import numpy as np
import pandas as pd
import pytest

from variantscope import popgen


def test_hudson_fst_by_hand():
    num, den = popgen.hudson_fst(np.array([0.5]), np.array([10]), np.array([0.1]), np.array([10]))
    exp_num = 0.16 - 0.25 / 9 - 0.09 / 9
    exp_den = 0.5 * 0.9 + 0.1 * 0.5
    assert num[0] == pytest.approx(exp_num) and den[0] == pytest.approx(exp_den)


def test_pairwise_fst_identical_and_fixed():
    a = pd.DataFrame({"type": ["SNV"] * 3, "multiallelic": [False] * 3,
                      "AF_P": [0.0, 1.0, 0.5], "AN_P": [100] * 3, "AF_Q": [1.0, 0.0, 0.5], "AN_Q": [100] * 3})
    mat, long = popgen.pairwise_fst(a, ["P", "Q"])
    # two fixed differences and one shared site: Fst = (2·1 − 0.5/99·2) / (2·1 + 0.5)
    assert mat.loc["P", "Q"] == pytest.approx((2 - 2 * 0.25 / 99) / 2.5)
    assert long["sites"].iloc[0] == 3


def test_tajima_d_sign_and_zero():
    a1 = sum(1 / i for i in range(1, 10))
    assert popgen.tajima_d(16 / a1, 16, 10) == pytest.approx(0.0, abs=1e-9)      # π equals Watterson's θ
    assert popgen.tajima_d(2.0, 16, 10) < 0 < popgen.tajima_d(9.0, 16, 10)      # excess rare / intermediate
    assert math.isnan(popgen.tajima_d(1.0, 0, 10))


def test_pca_separates_two_groups():
    rng = np.random.default_rng(1)
    pA, pB = rng.uniform(0.05, 0.95, 300), rng.uniform(0.05, 0.95, 300)
    G = np.hstack([rng.binomial(2, pA[:, None], (300, 40)), rng.binomial(2, pB[:, None], (300, 40))]).astype(np.int8)
    df, var = popgen.pca(G, [f"s{i}" for i in range(80)], ["A"] * 40 + ["B"] * 40)
    m = df.groupby("group")["PC1"].mean()
    assert abs(m["A"] - m["B"]) > 3 * df["PC1"].std() * 0.5 and var[0] > var[1]


def test_windows_and_spectrum_shapes():
    a = pd.DataFrame({"chrom": ["c"] * 4, "pos": [5, 15, 25, 26], "type": ["SNV", "SNV", "DEL", "SNV"],
                      "multiallelic": [False] * 4, "tstv": ["ts", "tv", "", "ts"],
                      "spectrum": ["C>T", "C>A", "", "T>C"], "ref": ["C", "C", "AT", "T"], "alt": ["T", "A", "A", "C"],
                      "AF_P": [0.5, 0.1, 0.2, 0.0], "AN_P": [10] * 4})
    w = popgen.windows(a, ["P"], 10, 1, 30)
    assert w["variants"].tolist() == [1, 1, 2] and w["indel"].tolist() == [0, 0, 1]
    assert w.loc[0, "pi_per_kb_P"] == pytest.approx(2 * 0.25 * 10 / 9 / 10 * 1000)
    s = popgen.spectrum(a)
    assert s.set_index("class").loc["C>T", "count"] == 1 and s["count"].sum() == 3


def test_frequency_classes_use_counts_for_singletons():
    ac = pd.Series([1, 2, 3, 40, 999, 0, 1990])
    an = pd.Series([1000, 1000, 1000, 1000, 2000, 1000, 2000])
    cls = popgen.af_class(ac, an).tolist()
    assert cls[:5] == ["singleton", "doubleton", "rare (<1%)", "1–5%", "25–50%"]
    assert pd.isna(cls[5]) and cls[6] == "rare (<1%)"      # ALT at 99.5%: the minor allele is REF, MAF 0.5%
