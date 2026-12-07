"""Run a recorded command again and compare what it writes with what was committed."""
from __future__ import annotations

import gzip
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path

from . import provenance as P
from .collect import Run

IGNORE_KEYS = {"meta", "timestamp_utc", "date", "timestamp"}
TEXT_SUFFIXES = (".tsv", ".tsv.gz", ".csv", ".nwk", ".fa", ".faa", ".gff3", ".gtf", ".bed", ".vcf", ".vcf.gz",
                 ".graphml", ".txt")


@dataclass
class Comparison:
    leaves: int = 0
    identical: int = 0
    within_tolerance: int = 0
    different: int = 0
    only_committed: int = 0
    only_rerun: int = 0
    text_different: int = 0
    max_rel_diff: float = 0.0
    rel_diffs: list = field(default_factory=list)
    examples: list = field(default_factory=list)  # (path, committed, rerun, rel diff)

    @property
    def verdict(self) -> str:
        if self.leaves == 0:
            return "nothing to compare"
        if self.only_committed or self.only_rerun or self.text_different:
            return "different"
        if self.different:
            return "numbers drift"
        return "identical" if self.within_tolerance == 0 else "reproduced (within tolerance)"


def compare_json(a, b, rtol: float = 1e-6, atol: float = 1e-12, path: str = "", c: Comparison | None = None,
                 max_examples: int = 25) -> Comparison:
    """Leaf-by-leaf comparison of two JSON documents; numbers within rtol/atol count as reproduced."""
    c = c or Comparison()

    def note(p, x, y, rel):
        if len(c.examples) < max_examples:
            c.examples.append((p or "/", _short(x), _short(y), rel))

    if isinstance(a, dict) and isinstance(b, dict):
        for k in a:
            if k in IGNORE_KEYS:
                continue
            if k not in b:
                c.only_committed += 1
                note(f"{path}/{k}", a[k], "(absent)", None)
            else:
                compare_json(a[k], b[k], rtol, atol, f"{path}/{k}", c, max_examples)
        for k in b:
            if k not in a and k not in IGNORE_KEYS:
                c.only_rerun += 1
                note(f"{path}/{k}", "(absent)", b[k], None)
        return c
    if isinstance(a, list) and isinstance(b, list):
        for i in range(max(len(a), len(b))):
            if i >= len(b):
                c.only_committed += 1
                note(f"{path}[{i}]", a[i], "(absent)", None)
            elif i >= len(a):
                c.only_rerun += 1
                note(f"{path}[{i}]", "(absent)", b[i], None)
            else:
                compare_json(a[i], b[i], rtol, atol, f"{path}[{i}]", c, max_examples)
        return c
    c.leaves += 1
    if a == b or (_isnan(a) and _isnan(b)):
        c.identical += 1
        return c
    if _num(a) and _num(b):
        diff = abs(a - b)
        rel = diff / max(abs(a), abs(b))
        if diff <= atol:  # e.g. two p-values of 1e-216 that differ in the last bits
            c.within_tolerance += 1
            return c
        if rel <= rtol:
            c.within_tolerance += 1
            c.max_rel_diff = max(c.max_rel_diff, rel)
            c.rel_diffs.append(rel)
            return c
        c.different += 1
        c.max_rel_diff = max(c.max_rel_diff, rel)
        c.rel_diffs.append(rel)
        note(path, a, b, rel)
        return c
    c.different += 1
    c.text_different += 1
    note(path, a, b, None)
    return c


def _num(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and not _isnan(x)


def _isnan(x) -> bool:
    return isinstance(x, float) and math.isnan(x)


def _short(x, n: int = 70) -> str:
    s = json.dumps(x, ensure_ascii=False) if not isinstance(x, str) else x
    return s if len(s) <= n else s[: n - 1] + "…"


def _text(path: Path) -> bytes:
    raw = path.read_bytes()
    return gzip.decompress(raw) if path.suffix == ".gz" else raw


def compare_files(committed: Path, rerun: Path) -> list[dict]:
    """Tables and other text outputs: identical content (gzip compared after decompression)?"""
    rows = []
    for f in sorted(committed.rglob("*")):
        if not f.is_file() or not f.name.endswith(TEXT_SUFFIXES):
            continue
        rel = f.relative_to(committed)
        g = rerun / rel
        if not g.exists():
            rows.append({"file": rel.as_posix(), "result": "not written by the rerun"})
            continue
        try:
            a, b = _text(f), _text(g)
        except OSError:
            rows.append({"file": rel.as_posix(), "result": "unreadable"})
            continue
        if a == b:
            rows.append({"file": rel.as_posix(), "result": "identical"})
        else:
            la, lb = a.splitlines(), b.splitlines()
            same = sum(x == y for x, y in zip(la, lb))
            rows.append({"file": rel.as_posix(), "result": f"different ({same:,} of {max(len(la), len(lb)):,} "
                                                           "lines identical)"})
    return rows


@dataclass
class RerunResult:
    run: Run
    status: str  # rerun / skipped / failed
    reason: str = ""
    seconds: float = 0.0
    argv: list = field(default_factory=list)
    comparison: Comparison | None = None
    files: list = field(default_factory=list)
    stderr_tail: str = ""


def can_rerun(r: Run) -> tuple[bool, str]:
    if not r.prov.command:
        return False, "no command recorded"
    if r.subcommand == "convert":
        return False, "convert writes a single file"
    missing = [f.resolved or f.path for f in r.prov.inputs if f.status in ("missing", "unresolved")]
    if missing:
        return False, f"input not on disk: {', '.join(missing[:2])}" + (" …" if len(missing) > 2 else "")
    unhashed_missing = [u for u in r.unhashed if not (r.project / u).exists()]
    if unhashed_missing:
        return False, f"input not on disk: {unhashed_missing[0]}"
    if any(f.status == "changed" for f in r.prov.inputs):
        return True, "an input changed since the report (expect differences)"
    return True, ""


def rerun(r: Run, workdir: Path | None = None, timeout: int = 900, rtol: float = 1e-6, keep: bool = False,
          log=lambda s: None) -> RerunResult:
    ok, why = can_rerun(r)
    if not ok:
        return RerunResult(run=r, status="skipped", reason=why)
    argv = r.argv
    tmp_root = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="bioautoreport_"))
    out = (tmp_root / r.id.replace("/", "__")).resolve()
    out.mkdir(parents=True, exist_ok=True)
    new = P.replace_outdir(argv, str(out))
    cmd = [sys.executable, "-m", r.tool] + new[1:]
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONHASHSEED": "0", "PYTHONIOENCODING": "utf-8"}
    log(f"  rerun {r.id}: {P.quote_posix(new)}")
    t0 = time.perf_counter()
    try:
        p = subprocess.run(cmd, cwd=r.project, env=env, capture_output=True, text=True, encoding="utf-8",
                           errors="replace", timeout=timeout)
    except subprocess.TimeoutExpired:
        return RerunResult(run=r, status="failed", reason=f"timed out after {timeout} s", argv=new,
                           seconds=time.perf_counter() - t0)
    secs = time.perf_counter() - t0
    tail = "\n".join((p.stderr or "").strip().splitlines()[-6:])
    produced = out / r.json_path.name
    if not produced.exists():  # a non-zero exit with a report is a verdict (GenoQC exits 2 on FAIL), not a crash
        reason = "No module named" in (p.stderr or "") and f"{r.tool} is not installed" or \
            f"exit code {p.returncode}"
        return RerunResult(run=r, status="failed", reason=reason, argv=new, seconds=secs, stderr_tail=tail)
    a = json.loads(r.json_path.read_text(encoding="utf-8"))
    b = json.loads(produced.read_text(encoding="utf-8"))
    if p.returncode:
        why = (why + "; " if why else "") + f"exit code {p.returncode} (the tool's verdict)"
    res = RerunResult(run=r, status="rerun", reason=why, argv=new, seconds=secs, stderr_tail=tail,
                      comparison=compare_json(a, b, rtol=rtol), files=compare_files(r.json_path.parent, out))
    if not keep and not workdir:
        import shutil
        shutil.rmtree(tmp_root, ignore_errors=True)
    return res
