"""Orchestrates reading -> metrics -> windows -> QC."""
from __future__ import annotations

import datetime as _dt
import hashlib
import platform
from dataclasses import dataclass, field
from pathlib import Path

from . import __version__
from .io import read_sequences
from .metrics import SequenceStats, assembly_stats, predict_ori_ter, sequence_stats, sliding_windows
import numpy as np

from .qc import Check, Thresholds, evaluate_sequence, robust_center, worst


@dataclass
class SequenceResult:
    stats: SequenceStats
    windows: dict
    checks: list[Check]
    gc_outliers: list[dict]
    ori_ter: dict

    @property
    def status(self) -> str:
        return worst(c.status for c in self.checks)


@dataclass
class QCResult:
    input_path: str
    input_sha256: str
    window: int
    step: int
    thresholds: Thresholds
    sequences: list[SequenceResult]
    assembly: dict
    meta: dict = field(default_factory=dict)

    @property
    def status(self) -> str:
        return worst(r.status for r in self.sequences)


def sha256sum(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _library_versions() -> dict:
    from importlib.metadata import PackageNotFoundError, version
    out = {"python": platform.python_version()}
    for pkg in ("numpy", "pandas", "biopython", "matplotlib"):
        try:
            out[pkg] = version(pkg)
        except PackageNotFoundError:
            out[pkg] = None
    return out


def run_qc(path: str | Path, window: int = 1000, step: int = 500,
           fmt: str | None = None, thresholds: Thresholds | None = None,
           circular: bool | None = None) -> QCResult:
    """Run the full QC.

    circular=None uses the topology declared in the GenBank file (FASTA = linear).
    """
    th = thresholds or Thresholds()
    computed = []
    for rec in read_sequences(path, fmt):
        topo = rec.topology if circular is None else ("circular" if circular else "linear")
        st = sequence_stats(rec.id, rec.seq, topo)
        win = sliding_windows(rec.seq, window, step, circular=(topo == "circular"))
        computed.append((st, win))
    # GC reference = all windows in the file (flags contigs/regions that are atypical
    # relative to the whole genome, e.g. contamination, genomic islands, rRNA)
    ref = robust_center(np.concatenate([w["gc"] for _, w in computed]))
    results: list[SequenceResult] = []
    for st, win in computed:
        checks, outliers = evaluate_sequence(st, win, th, ref)
        results.append(SequenceResult(st, win, checks, outliers, predict_ori_ter(win)))
    asm = assembly_stats([r.stats for r in results])
    meta = {
        "genoqc_version": __version__,
        "python": platform.python_version(),
        "timestamp_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "versions": _library_versions(),
    }
    return QCResult(str(path), sha256sum(path), window, step, th, results, asm, meta)
