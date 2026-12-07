"""Collecting reports, checking input hashes, lineage and the collect report."""
import json

from bar_helpers import GENBANK, sha, toolbox
from bioautoreport import collect as C
from bioautoreport.cli import main


def test_runs_inputs_and_hash_checks(tmp_path):
    root = toolbox(tmp_path)
    runs = C.collect([root])
    assert [r.id for r in runs] == ["01-genoqc/examples/chloro", "02-phylocompare/examples/ab",
                                    "02-phylocompare/examples/big"]
    g, ab, big = runs
    assert g.prov.command_source == "reconstructed" and g.subcommand == "qc"
    assert g.prov.command.startswith("genoqc data/NC_000932.gb -w 500 -s 250")
    status = {f.path: f.status for f in ab.prov.inputs}
    assert status == {"a.nwk": "match", "b.nwk": "changed"}          # found under data/ through the command
    assert {f.resolved: f.status for f in big.prov.inputs} == {"data/large/huge.t.gz": "missing",
                                                                "data/copy_of_chloro.gb": "match"}
    assert ab.unhashed == ["data/labels.tsv"] and not ab.checks["inputs hashed"]
    assert ab.shell_safe is False                                     # --name A vs B (toy)
    assert g.checks["command"] is False and g.checks["library versions"] is False
    assert "RF 2 of 2" in ab.headline


def test_lineage_joins_copies_by_hash(tmp_path):
    runs = C.collect([toolbox(tmp_path)])
    lin = C.lineage(runs)
    top = lin.iloc[0]
    assert top["sha256_full"] == sha(GENBANK)
    assert top["file"] == "NC_000932.gb = copy_of_chloro.gb"
    assert (top["runs"], top["tools"], top["copies"]) == (2, 2, 2)
    assert C.name_conflicts(runs).empty


def test_versions_table(tmp_path):
    vt = C.versions_table(C.collect([toolbox(tmp_path)]))
    assert list(vt["pandas"].fillna("")) == ["", "3.0.5", "3.1.2"]


def test_collect_report(tmp_path):
    root = toolbox(tmp_path)
    out = tmp_path / "out"
    assert main(["collect", str(root), "-o", str(out), "--name", "Toy box"]) == 0
    html = (out / "bioautoreport_collect.html").read_text(encoding="utf-8")
    d = json.loads((out / "bioautoreport_collect.json").read_text(encoding="utf-8"))
    assert d["summary"] == {"runs": 3, "tools": 2, "inputs": 5, "inputs_match": 3, "complete_provenance": 1}
    f = " ".join(d["findings"])
    assert "no longer match" in f and "b.nwk" in f
    assert "not on disk" in f
    assert "without recording a SHA-256" in f
    assert html.index("Key findings") < html.index("All runs") < html.index("Data lineage")
    assert "class='sortable'" in html and "input class='filter'" in html
    assert "../box/01-genoqc/examples/chloro/genoqc_report.html" in html          # card links the original
    ps = (out / "replay.ps1").read_text(encoding="utf-8")
    assert "--name 'A vs B (toy)'" in ps
    sh = (out / "replay.sh").read_text(encoding="utf-8")
    assert "--name 'A vs B (toy)'" in sh and "needs data/large/huge.t.gz" in sh
    assert "**PhyloCompare 0.1.0** (`compare`)" in (out / "methods.md").read_text(encoding="utf-8")
    for name in ("runs", "inputs", "lineage", "provenance", "versions"):
        assert (out / f"{name}.tsv").exists()
    assert not any(tag in html for tag in ("src='http", 'src="http', "<link "))  # self-contained


def test_no_reports_is_an_error(tmp_path, capsys):
    (tmp_path / "empty").mkdir()
    assert main(["collect", str(tmp_path / "empty"), "-o", str(tmp_path / "o")]) == 2
    assert "no report JSON" in capsys.readouterr().err
