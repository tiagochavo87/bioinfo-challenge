"""Helpers and fixtures shared by the OrthologFinder tests.

(No conftest.py here: the three toolbox projects are often tested in one pytest call, and several
``conftest`` modules on sys.path shadow each other.)
"""
import os
from pathlib import Path

import pytest

os.environ.setdefault("MPLBACKEND", "Agg")
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


@pytest.fixture
def data_dir() -> Path:
    return DATA


def write_hits(path: Path, rows: list[tuple]) -> Path:
    """rows: (q, s, pident, length, qstart, qend, sstart, send, evalue, bitscore, qlen, slen)."""
    with open(path, "w", encoding="utf-8") as fh:
        for q, s, pid, ln, qs, qe, ss, se, ev, bs, ql, sl in rows:
            fh.write(f"{q}\t{s}\t{pid}\t{ln}\t0\t0\t{qs}\t{qe}\t{ss}\t{se}\t{ev}\t{bs}\t{ql}\t{sl}\n")
    return path
