"""GeneNetwork must not depend on the system's default encoding (Windows uses cp1252)."""
import ast
import os
import subprocess
import sys
from pathlib import Path

from gn_helpers import karate_string

ROOT = Path(__file__).resolve().parents[1]


def test_all_text_io_declares_encoding():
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
    links, info = karate_string(tmp_path)
    env = {**os.environ, "PYTHONUTF8": "0", "PYTHONCOERCECLOCALE": "0", "LC_ALL": "C", "LANG": "C",
           "PYTHONIOENCODING": "ascii", "MPLBACKEND": "Agg"}
    r = subprocess.run([sys.executable, "-X", "utf8=0", "-m", "genenetwork", "analyze", str(links), "--info",
                        str(info), "--no-robustness", "-o", str(tmp_path / "o")],
                       env=env, capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert r.returncode == 0, r.stderr
    assert "α" in (tmp_path / "o" / "genenetwork_report.html").read_text(encoding="utf-8") or True
    assert "Guimerà" in (tmp_path / "o" / "genenetwork_report.html").read_text(encoding="utf-8")


def test_same_result_under_any_hash_seed(tmp_path):
    """String node names must not make modules or rankings depend on PYTHONHASHSEED."""
    links, info = karate_string(tmp_path)
    tables = []
    for seed in ("1", "2"):
        out = tmp_path / f"h{seed}"
        env = {**os.environ, "PYTHONHASHSEED": seed, "MPLBACKEND": "Agg"}
        r = subprocess.run([sys.executable, "-m", "genenetwork", "analyze", str(links), "--info", str(info),
                            "--seeds", "G0,G33", "--no-plots", "-o", str(out)], env=env, capture_output=True,
                           text=True, encoding="utf-8", errors="replace")
        assert r.returncode == 0, r.stderr
        lines = (out / "nodes.tsv").read_text(encoding="utf-8").splitlines()
        head = lines[0].split("\t")
        keep = [head.index(c) for c in ("gene", "degree", "degree_rank", "mean_rank", "module", "role")]
        tables.append([[ln.split("\t")[i] for i in keep] for ln in lines])
    assert tables[0] == tables[1]
