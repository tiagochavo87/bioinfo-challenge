"""The committed reports of tools 01-09 (skipped when this folder is used outside the toolbox)."""
import pytest

from bar_helpers import CHALLENGE
from bioautoreport import collect as C

pytestmark = pytest.mark.skipif(not (CHALLENGE / "01-genoqc" / "examples").is_dir(), reason="needs the toolbox")


@pytest.fixture(scope="module")
def runs():
    return C.collect([CHALLENGE], exclude=["10-bioautoreport"])


def test_every_tool_is_found(runs):
    assert {r.tool for r in runs} == set(C.TOOLS)
    assert len(runs) >= 30


def test_no_committed_input_has_changed(runs):
    changed = [(r.id, f.path) for r in runs for f in r.prov.inputs if f.status == "changed"]
    assert changed == []


def test_the_chloroplast_genbank_is_shared(runs):
    lin = C.lineage(runs)
    row = lin[lin["sha256_full"].str.startswith("a8b5d8239001")].iloc[0]
    assert row["tools"] >= 4 and set(row["file"].split(" = ")) == {"A_thaliana.gb", "NC_000932.gb"}


def test_every_headline_is_written(runs):
    assert all(r.headline for r in runs), [r.id for r in runs if not r.headline]
