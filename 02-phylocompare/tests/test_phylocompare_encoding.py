"""Ensure PhyloCompare does not depend on the system's default encoding.

On Windows, open()/write_text() without encoding use cp1252, which lacks
characters such as the en dash in "Robinson–Foulds". We reproduce this by
running the CLI in a subprocess with a forced ASCII locale.
"""
import ast
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_all_text_io_declares_encoding():
    """Every open/write_text/read_text call in text mode must pass encoding=."""
    offenders = []
    for py in list((ROOT / "src").rglob("*.py")) + list((ROOT / "scripts").glob("*.py")):
        tree = ast.parse(py.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            f = node.func
            name = f.attr if isinstance(f, ast.Attribute) else getattr(f, "id", "")
            if name not in {"open", "write_text", "read_text"}:
                continue
            mode = next((a.value for a in node.args[1:2] if isinstance(a, ast.Constant)), "r")
            mode = next((k.value.value for k in node.keywords if k.arg == "mode"), mode)
            if "b" in str(mode):
                continue
            if not any(k.arg == "encoding" for k in node.keywords):
                offenders.append(f"{py.name}:{node.lineno}")
    assert not offenders, f"Text I/O without encoding=: {offenders}"


def test_cli_runs_with_non_utf8_locale(tmp_path):
    data = ROOT / "data"
    env = {**os.environ, "PYTHONUTF8": "0", "PYTHONCOERCECLOCALE": "0", "LC_ALL": "C", "LANG": "C",
           "PYTHONIOENCODING": "ascii", "MPLBACKEND": "Agg"}
    r = subprocess.run([sys.executable, "-X", "utf8=0", "-m", "phylocompare", "compare",
                        str(data / "pythonidae_ml.nex"), str(data / "gene_trees" / "CR_nj.nwk"),
                        "-o", str(tmp_path / "o")],
                       env=env, capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stderr
    assert "Robinson–Foulds" in (tmp_path / "o" / "phylocompare_report.html").read_text(encoding="utf-8")
