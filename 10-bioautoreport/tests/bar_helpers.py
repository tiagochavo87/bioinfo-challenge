"""A miniature toolbox: two tool folders with data, reports and HTML, built in a temporary directory."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CHALLENGE = ROOT.parent


def sha(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


GENBANK = "LOCUS toy\n//\n"
TREE = "((a,b),(c,d));\n"


def toolbox(tmp: Path) -> Path:
    """01-genoqc with one report (old-style provenance), 02-phylocompare with two (full provenance),
    a shared input stored twice, one changed input, one missing input and one unhashed input."""
    root = tmp / "box"
    g = root / "01-genoqc"
    write(g / "pyproject.toml", "")
    write(g / "data" / "NC_000932.gb", GENBANK)
    write(g / "examples" / "chloro" / "genoqc_report.json", json.dumps({
        "status": "PASS", "input": {"path": "data/NC_000932.gb", "sha256": sha(GENBANK)},
        "parameters": {"window": 500, "step": 250, "thresholds": {"max_n_percent_warn": 1.0}},
        "assembly": {"n_sequences": 1, "total_length": 154478, "N50": 154478, "gc_percent": 36.29},
        "sequences": [{"status": "PASS", "gc_percent": 36.29}],
        "meta": {"genoqc_version": "0.1.0", "python": "3.13.18", "timestamp_utc": "2026-12-06T11:09:50+00:00"}}))
    write(g / "examples" / "chloro" / "genoqc_report.html", "<html></html>")
    p = root / "02-phylocompare"
    write(p / "pyproject.toml", "")
    write(p / "data" / "copy_of_chloro.gb", GENBANK)            # same bytes, other name
    write(p / "data" / "trees" / "a.nwk", TREE)
    write(p / "data" / "trees" / "b.nwk", "((a,c),(b,d));\n")    # changed after the report
    write(p / "data" / "labels.tsv", "a\tA\n")                  # read but not hashed
    write(p / "examples" / "ab" / "phylocompare_report.json", json.dumps({
        "tree_a": "a", "tree_b": "b", "distance": {"n_taxa": 4, "rf": 2, "max_rf": 2, "rf_normalized": 1.0},
        "n_conflicting": 1, "n_unresolved": 0,
        "meta": {"phylocompare_version": "0.1.0", "timestamp_utc": "2026-12-06T13:26:21Z",
                 "inputs": [{"path": "a.nwk", "sha256": sha(TREE)}, {"path": "b.nwk", "sha256": sha(TREE)}],
                 "parameters": {"rooted": False},
                 "software": {"python": "3.13.18", "numpy": "2.5.3", "pandas": "3.0.5"},
                 "command": "phylocompare compare data/trees/a.nwk data/trees/b.nwk --labels data/labels.tsv "
                            "--name A vs B (toy) -o examples/ab"}}))
    write(p / "examples" / "big" / "phylocompare_report.json", json.dumps({
        "n_trees": 3, "rf_mean": 1.5, "rf_min": 0, "rf_max": 2, "medoid": "x",
        "meta": {"phylocompare_version": "0.1.0", "timestamp_utc": "2026-12-06T13:26:22Z",
                 "inputs": [{"path": "large/huge.t.gz", "sha256": "0" * 64},
                            {"path": "copy_of_chloro.gb", "sha256": sha(GENBANK)}],
                 "parameters": {}, "software": {"python": "3.13.18", "numpy": "2.5.5", "pandas": "3.1.2"},
                 "command": "phylocompare matrix data/large/huge.t.gz data/copy_of_chloro.gb -o examples/big"}}))
    return root
