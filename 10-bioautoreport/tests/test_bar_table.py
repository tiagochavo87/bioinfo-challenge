"""Statistics of the table command, checked against SciPy and by hand."""
import json

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from bar_helpers import CHALLENGE
from bioautoreport import tablestats as TS
from bioautoreport.cli import main


def test_bh_matches_scipy():
    p = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216, np.nan])
    q = TS.bh(p)
    assert np.isnan(q[-1])
    assert np.allclose(q[:-1], stats.false_discovery_control(p[:-1]))


def test_kinds():
    df = pd.DataFrame({"id": [f"s{i}" for i in range(30)], "grp": ["a", "b", "c"] * 10,
                       "x": np.arange(30) * 1.5, "flag": [0, 1] * 15, "same": [1] * 30,
                       "idx": range(30), "txtnum": [str(i * 0.5) for i in range(30)]})
    k = {c: TS.kind_of(df[c]) for c in df}
    assert k == {"id": "identifier", "grp": "categorical", "x": "numeric", "flag": "categorical",
                 "same": "constant", "idx": "index", "txtnum": "numeric"}


def test_group_tests_two_and_three_groups():
    rng = np.random.default_rng(1)
    a, b, c = rng.normal(0, 1, 40), rng.normal(1, 1, 40), rng.normal(2, 1, 40)
    df = pd.DataFrame({"g": ["A"] * 40 + ["B"] * 40, "v": np.r_[a, b]})
    t, _ = TS.group_tests(df, "g", ["v"])
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    assert t.loc[0, "p"] == pytest.approx(p) and t.loc[0, "effect"] == pytest.approx(u / 1600)
    df3 = pd.DataFrame({"g": ["A"] * 40 + ["B"] * 40 + ["C"] * 40, "v": np.r_[a, b, c]})
    t3, med = TS.group_tests(df3, "g", ["v"])
    h, p3 = stats.kruskal(a, b, c)
    assert t3.loc[0, "statistic"] == pytest.approx(h) and t3.loc[0, "effect"] == pytest.approx(h / 119)
    assert t3.loc[0, "highest median"].startswith("C") and list(med.columns) == ["column", "A", "B", "C"]


def test_target_drops_the_target_itself_and_its_copies():
    x = np.arange(50.0)
    df = pd.DataFrame({"y": x, "copy": x * 2, "noise": np.random.default_rng(2).normal(size=50), "neg": -x ** 2})
    t = TS.against_target(df, "y", ["y", "copy", "noise", "neg"])
    assert list(t["column"]) == ["noise"] or set(t["column"]) == {"noise"}


def test_table_report_on_real_1000_genomes_samples(tmp_path):
    f = CHALLENGE / "05-variantscope" / "examples" / "phase3_superpopulations" / "samples.tsv"
    if not f.exists():
        pytest.skip("needs the VariantScope example")
    out = tmp_path / "t"
    assert main(["table", str(f), "--group", "group", "--exclude", "called,missing,missing_rate", "-o",
                 str(out)]) == 0
    d = json.loads((out / "bioautoreport_table.json").read_text(encoding="utf-8"))
    assert d["summary"]["rows"] == 2504
    het = next(r for r in d["group_tests"] if r["column"] == "het")
    assert het["highest median"].startswith("AFR") and het["q"] < 1e-100   # African samples carry most diversity
    assert (out / "plots" / "groups.png").exists() and (out / "group_tests.tsv").exists()


def test_bad_column_is_reported(tmp_path, capsys):
    f = tmp_path / "x.tsv"
    f.write_text("a\tb\n1\t2\n", encoding="utf-8")
    assert main(["table", str(f), "--group", "nope", "-o", str(tmp_path / "o")]) == 2
    assert "is not a column" in capsys.readouterr().err
