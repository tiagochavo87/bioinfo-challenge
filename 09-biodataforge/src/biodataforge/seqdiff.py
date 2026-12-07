"""How two versions of one contig differ: k-mer anchors, collinear runs, coordinate drift and substitutions.

Alignment-free and linear in sequence length, so whole yeast chromosomes take well under a second. Two sequences
that share a name but not a digest are anchored by the 31-mers that occur exactly once in each; anchors with the
same offset (position in B minus position in A) form runs, each run is a gap-free stretch where bases can be
compared one by one, and a change of offset between consecutive runs is an insertion or deletion that shifts
every coordinate downstream. Rearrangements show up as runs that break the order, which are reported, not chained.
"""
from __future__ import annotations

from bisect import bisect_left

import numpy as np
import pandas as pd

K = 31
_LUT = np.full(256, 4, dtype=np.uint8)
for _i, _c in enumerate(b"ACGT"):
    _LUT[_c] = _i
    _LUT[_c + 32] = _i


def encode(seq: str) -> np.ndarray:
    return _LUT[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


def kmers(codes: np.ndarray, k: int = K) -> tuple[np.ndarray, np.ndarray]:
    """2-bit packed k-mers (k <= 32) and their start positions, skipping any window with a non-ACGT base."""
    n = len(codes) - k + 1
    if n <= 0:
        return np.zeros(0, np.uint64), np.zeros(0, np.int64)
    bad = np.convolve((codes > 3).astype(np.int32), np.ones(k, np.int32), "valid") > 0
    c = np.minimum(codes, 3).astype(np.uint64)
    v = np.zeros(n, dtype=np.uint64)
    for j in range(k):
        v = (v << np.uint64(2)) | c[j:j + n]
    pos = np.nonzero(~bad)[0]
    return v[pos], pos


def _unique(v: np.ndarray, pos: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    u, idx, cnt = np.unique(v, return_index=True, return_counts=True)
    keep = cnt == 1
    return u[keep], pos[idx[keep]]


def anchors(a: np.ndarray, b: np.ndarray, k: int = K) -> tuple[np.ndarray, np.ndarray]:
    ua, pa = _unique(*kmers(a, k))
    ub, pb = _unique(*kmers(b, k))
    _, ia, ib = np.intersect1d(ua, ub, assume_unique=True, return_indices=True)
    o = np.argsort(pa[ia], kind="stable")
    return pa[ia][o], pb[ib][o]


def runs(pa: np.ndarray, pb: np.ndarray, k: int = K, min_anchors: int = 3) -> pd.DataFrame:
    """Gap-free collinear stretches: consecutive anchors (in A order) with one offset."""
    if len(pa) == 0:
        return pd.DataFrame(columns=["a_start", "a_end", "offset", "anchors"])
    off = pb - pa
    brk = np.nonzero(np.diff(off) != 0)[0] + 1
    starts = np.r_[0, brk]
    ends = np.r_[brk, len(pa)]
    df = pd.DataFrame({"a_start": pa[starts], "a_end": pa[ends - 1] + k, "offset": off[starts],
                       "anchors": ends - starts})
    return df[df.anchors >= min_anchors].reset_index(drop=True)


def _chain(r: pd.DataFrame) -> np.ndarray:
    """Longest chain of runs increasing in both A and B (weighted by length, greedy LIS on B start)."""
    b = (r.a_start + r.offset).to_numpy()
    tails, tail_idx, prev = [], [], np.full(len(r), -1)
    for i, x in enumerate(b):
        j = bisect_left(tails, x)
        if j == len(tails):
            tails.append(x)
            tail_idx.append(i)
        else:
            tails[j] = x
            tail_idx[j] = i
        prev[i] = tail_idx[j - 1] if j else -1
    out, i = [], tail_idx[-1] if tail_idx else -1
    while i >= 0:
        out.append(i)
        i = prev[i]
    return np.array(out[::-1], dtype=int)


def compare(seq_a: str, seq_b: str, k: int = K) -> dict:
    """Summary of how B differs from A, plus the run table (for drift plots)."""
    a, b = encode(seq_a.upper()), encode(seq_b.upper())
    pa, pb = anchors(a, b, k)
    r = runs(pa, pb, k)
    out = {"length_a": len(a), "length_b": len(b), "anchors": int(len(pa))}
    if len(r) == 0:
        return out | {"aligned_bp": 0, "aligned_percent_a": 0.0, "substitutions": None, "indel_events": None,
                      "max_shift": None, "out_of_order_runs": 0, "first_difference": 1, "runs": r}
    keep = _chain(r)
    chained = r.iloc[keep].reset_index(drop=True)
    # trim overlaps between consecutive runs so no base is counted twice
    subs, aligned, mism_pos = 0, 0, []
    last_end = -1
    for row in chained.itertuples():
        s = max(row.a_start, last_end)
        e = row.a_end
        if e <= s:
            continue
        sa, sb = a[s:e], b[s + row.offset:e + row.offset]
        n = min(len(sa), len(sb))
        d = np.nonzero(sa[:n] != sb[:n])[0]
        subs += len(d)
        mism_pos.extend((s + d).tolist())
        aligned += n
        last_end = e
    shifts = int((np.diff(chained.offset.to_numpy()) != 0).sum())
    first_shift = None
    if shifts:
        i = int(np.nonzero(np.diff(chained.offset.to_numpy()) != 0)[0][0])
        first_shift = int(chained.a_end.iloc[i])
    cands = ([mism_pos[0]] if mism_pos else []) + ([first_shift] if first_shift is not None else [])
    first_diff = min(cands) if cands else None
    return out | {"aligned_bp": int(aligned), "aligned_percent_a": round(100 * aligned / max(len(a), 1), 3),
                  "substitutions": int(subs), "indel_events": shifts,
                  "max_shift": int(np.abs(chained.offset).max()),
                  "net_length_change": int(len(b) - len(a)),
                  "out_of_order_runs": int(len(r) - len(chained)),
                  "first_difference": None if first_diff is None else int(first_diff) + 1,
                  "runs": chained, "substitution_positions": np.array(mism_pos, dtype=np.int64)}
