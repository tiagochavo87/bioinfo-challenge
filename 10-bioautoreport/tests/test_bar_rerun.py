"""Comparing a rerun with the committed report."""
import importlib.util
import json
import shutil

import pytest

from bar_helpers import CHALLENGE
from bioautoreport import collect as C
from bioautoreport import rerun as R
from bioautoreport.cli import main


def test_identical_and_ignored_keys():
    a = {"x": 1, "y": [1.5, "a"], "meta": {"date": 1}, "date": "today"}
    b = {"x": 1, "y": [1.5, "a"], "meta": {"date": 2}, "date": "tomorrow"}
    c = R.compare_json(a, b)
    assert (c.leaves, c.identical, c.verdict) == (3, 3, "identical")


def test_tolerance_drift_and_text():
    assert R.compare_json({"x": 1.0}, {"x": 1.0 + 1e-9}).verdict == "reproduced (within tolerance)"
    assert R.compare_json({"p": 1e-216}, {"p": 1.002e-216}).verdict == "reproduced (within tolerance)"
    d = R.compare_json({"x": 0.161357, "k": "purifying"}, {"x": 0.161350, "k": "purifying"})
    assert d.verdict == "numbers drift" and d.different == 1 and d.text_different == 0
    assert d.max_rel_diff == pytest.approx(7e-6 / 0.161357, rel=1e-6)
    t = R.compare_json({"k": "purifying"}, {"k": "positive"})
    assert t.verdict == "different" and t.examples[0] == ("/k", "purifying", "positive", None)


def test_structure_changes():
    c = R.compare_json({"a": [1, 2, 3], "b": 1}, {"a": [1, 2], "c": 1})
    assert (c.only_committed, c.only_rerun, c.verdict) == (2, 1, "different")


def test_nan_equals_nan():
    assert R.compare_json({"x": float("nan")}, {"x": float("nan")}).verdict == "identical"


def test_skip_reasons(tmp_path):
    from bar_helpers import toolbox
    runs = {r.example: r for r in C.collect([toolbox(tmp_path)])}
    assert R.can_rerun(runs["big"]) == (False, "input not on disk: data/large/huge.t.gz")
    ok, why = R.can_rerun(runs["ab"])
    assert ok and "changed" in why


@pytest.mark.skipif(importlib.util.find_spec("genoqc") is None
                    or not (CHALLENGE / "01-genoqc" / "examples" / "ecoli_k12_10kb").is_dir(),
                    reason="needs GenoQC installed and its committed example")
def test_real_genoqc_example_reproduces_bit_for_bit(tmp_path):
    src = CHALLENGE / "01-genoqc"
    dst = tmp_path / "01-genoqc"
    shutil.copytree(src / "data", dst / "data")
    shutil.copytree(src / "examples" / "ecoli_k12_10kb", dst / "examples" / "ecoli_k12_10kb")
    (dst / "pyproject.toml").write_text("", encoding="utf-8")
    out = tmp_path / "rr"
    assert main(["rerun", str(tmp_path), "-o", str(out)]) == 0
    d = json.loads((out / "bioautoreport_rerun.json").read_text(encoding="utf-8"))
    run = d["runs"][0]
    assert run["status"] == "rerun" and run["verdict"] == "identical", run
    assert run["values compared"] > 50 and run["tables identical"] == "2/2"
