"""CpG island detection on sequences of any size (vectorised with prefix sums).

Two published rule sets are built in:

  ggf  Gardiner-Garden & Frommer 1987 (J Mol Biol 196:261):  length >= 200 bp, GC > 50 %, CpG o/e > 0.6
  tj   Takai & Jones 2002 (PNAS 99:3740):                    length >= 500 bp, GC >= 55 %, CpG o/e >= 0.65

Procedure (the scanning scheme of Takai & Jones, applied to either rule set):
  1. slide a window of the minimum length one base at a time and keep windows meeting the GC and o/e
     thresholds (windows with N are skipped);
  2. merge overlapping windows into candidate regions;
  3. trim each candidate so that it starts and ends on a CpG, then re-test the whole region; while it
     fails, drop one base from the end whose removal raises CpG o/e x GC more, until it passes or is
     too short;
  4. join neighbouring islands separated by less than `gap` bp (100 in Takai & Jones) when the joined
     region still passes.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .composition import counts_cumsum, oe_ratio
from .seqio import encode

CRITERIA = {
    "ggf": {"min_len": 200, "gc": 0.50, "oe": 0.60, "strict": True, "gap": 0,
            "label": "Gardiner-Garden & Frommer 1987 (>=200 bp, GC > 50 %, o/e > 0.6)"},
    "tj": {"min_len": 500, "gc": 0.55, "oe": 0.65, "strict": False, "gap": 100,
           "label": "Takai & Jones 2002 (>=500 bp, GC >= 55 %, o/e >= 0.65)"},
}


@dataclass
class Rules:
    min_len: int
    gc: float
    oe: float
    strict: bool = False      # strict ">" (GGF) instead of ">=" (TJ)
    gap: int = 0

    @classmethod
    def named(cls, name: str, **override) -> "Rules":
        if name not in CRITERIA:
            raise ValueError(f"unknown CpG criteria {name!r}; choose from {sorted(CRITERIA)}")
        d = {k: v for k, v in CRITERIA[name].items() if k != "label"}
        d.update({k: v for k, v in override.items() if v is not None})
        return cls(**d)

    def passes(self, gc, oe):
        if self.strict:
            return (gc > self.gc) & (oe > self.oe)
        return (gc >= self.gc - 1e-12) & (oe >= self.oe - 1e-12)


class _Counter:
    """Prefix sums over codes[offset:offset+len]; positions passed to stats() are absolute."""

    def __init__(self, codes, offset: int = 0):
        self.C, self.G, self.CG, self.V = counts_cumsum(codes)
        self.off = offset

    def stats(self, a, b):
        """GC fraction, CpG o/e, CpG count, valid bases of codes[a:b] (CpG must lie inside)."""
        a, b = a - self.off, b - self.off
        nc, ng, v = self.C[b] - self.C[a], self.G[b] - self.G[a], self.V[b] - self.V[a]
        ncg = self.CG[b - 1] - self.CG[a] if b - a >= 2 else 0
        gc = (nc + ng) / v if v else 0.0
        return gc, float(oe_ratio(ncg, nc, ng, v)), int(ncg), int(v)


def _region_counter(codes, a, b):
    return _Counter(codes[a:b], offset=a)


def _passes_region(cnt, rules, a, b):
    gc, oe, _, v = cnt.stats(a, b)
    return v == b - a and b - a >= rules.min_len and bool(rules.passes(gc, oe))


def _refine(codes, rules, a, b):
    """Trim to CpG ends and shrink until the region passes. Returns (a, b) or None."""
    cg = np.flatnonzero((codes[a:b - 1] == 1) & (codes[a + 1:b] == 2))
    if len(cg) == 0:
        return None
    a, b = a + int(cg[0]), a + int(cg[-1]) + 2
    cnt = _region_counter(codes, a, b)
    while b - a >= rules.min_len:
        if _passes_region(cnt, rules, a, b):
            return a, b
        gl, ol, _, _ = cnt.stats(a + 1, b)
        gr, orr, _, _ = cnt.stats(a, b - 1)
        if gl * ol >= gr * orr:
            a += 1
        else:
            b -= 1
    return None


def _passing_windows(codes, rules, chunk: int = 4_000_000) -> np.ndarray:
    """Start of every window of length min_len that meets the thresholds, computed chunk by chunk so
    that a 250-Mb chromosome needs well under 1 GB of working memory."""
    n, w = len(codes), rules.min_len
    out = []
    for s in range(0, n - w + 1, chunk):
        e = min(s + chunk, n - w + 1)                    # window starts handled in this chunk
        C, G, CG, V = counts_cumsum(codes[s:e + w])
        nc, ng, v = C[w:] - C[:-w], G[w:] - G[:-w], V[w:] - V[:-w]
        ncg = CG[w - 1:-1] - CG[:-w]
        gc = (nc + ng) / w
        ok = (v == w) & rules.passes(gc, oe_ratio(ncg, nc, ng, v))
        out.append(np.flatnonzero(ok[:e - s]) + s)
    return np.concatenate(out) if out else np.array([], dtype=np.int64)


def find_islands(seq: str | np.ndarray, rules: Rules, mask_lower: bool = False) -> list[tuple[int, int]]:
    codes = encode(seq, mask_lower) if isinstance(seq, str) else seq
    w = rules.min_len
    if len(codes) < w:
        return []
    starts = _passing_windows(codes, rules)
    if len(starts) == 0:
        return []
    # merge overlapping windows [s, s+w)
    breaks = np.flatnonzero(np.diff(starts) > w) + 1
    seg_s = np.concatenate(([0], breaks))
    seg_e = np.concatenate((breaks, [len(starts)])) - 1
    islands = []
    for i, j in zip(seg_s, seg_e):
        r = _refine(codes, rules, int(starts[i]), int(starts[j]) + w)
        if r:
            islands.append(r)
    if rules.gap > 0 and len(islands) > 1:
        merged = [islands[0]]
        for a, b in islands[1:]:
            pa, pb = merged[-1]
            if a - pb < rules.gap and _passes_region(_region_counter(codes, pa, b), rules, pa, b):
                merged[-1] = (pa, b)
            else:
                merged.append((a, b))
        islands = merged
    return islands


def island_table(records, rules: Rules, mask_lower: bool = False) -> pd.DataFrame:
    rows = []
    for r in records:
        codes = encode(r.seq, mask_lower)
        for k, (a, b) in enumerate(find_islands(codes, rules), 1):
            gc, oe, ncg, _ = _region_counter(codes, a, b).stats(a, b)
            rows.append({"seq": r.id, "start": a, "end": b, "length": b - a, "gc": gc, "cpg_oe": oe,
                         "n_cpg": ncg, "name": f"CGI_{r.id}_{k}"})
    cols = ["seq", "start", "end", "length", "gc", "cpg_oe", "n_cpg", "name"]
    df = pd.DataFrame(rows, columns=cols)
    return df.astype({"start": "int64", "end": "int64", "length": "int64", "gc": "float64", "cpg_oe": "float64",
                      "n_cpg": "int64"})


def overlap_bp(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> int:
    """Total overlap of two sorted, non-overlapping interval lists."""
    i = j = tot = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if hi > lo:
            tot += hi - lo
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return tot
