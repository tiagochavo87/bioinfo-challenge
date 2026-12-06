"""Garante que o GenoQC não depende da codificação padrão do sistema.

No Windows, open()/write_text() sem encoding usam cp1252, que não tem
caracteres como '−' (U+2212) presentes nos relatórios. Reproduzimos isso
rodando a CLI num subprocesso com codificação ASCII forçada.
"""
import ast
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def test_all_text_io_declares_encoding():
    """Toda chamada open/write_text/read_text em modo texto deve passar encoding=."""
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
    assert not offenders, f"I/O de texto sem encoding=: {offenders}"


def test_cli_runs_with_non_utf8_locale(tmp_path):
    seq = "".join(np.random.default_rng(0).choice(list("ACGT"), 5000))
    fa = tmp_path / "x.fa"
    fa.write_text(f">x\n{seq}\n", encoding="utf-8")
    env = {**os.environ, "PYTHONUTF8": "0", "PYTHONCOERCECLOCALE": "0", "LC_ALL": "C", "LANG": "C",
           "PYTHONIOENCODING": "utf-8", "MPLBACKEND": "Agg"}
    r = subprocess.run([sys.executable, "-X", "utf8=0", "-m", "genoqc", str(fa), "-o", str(tmp_path / "o")],
                       env=env, capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stderr
    assert "−" in (tmp_path / "o" / "genoqc_report.html").read_text(encoding="utf-8")
