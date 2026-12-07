"""Base composition, CpG observed/expected ratio and promoter CpG classes.

CpG o/e follows Gardiner-Garden & Frommer (1987):  o/e = N_CpG * L / (N_C * N_G),
where L counts only unambiguous bases. Promoter classes follow Weber et al. (2007, Nat Genet 39:457):
  HCP (high-CpG)  some 500-bp window has CpG o/e > 0.75 and GC > 55 %
  LCP (low-CpG)   no 500-bp window has CpG o/e > 0.48
  ICP             everything else
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .seqio import encode


def counts_cumsum(codes: np.ndarray):
    """Prefix sums of C, G, CpG (counted at the C) and valid bases, each of length n+1."""
    n = len(codes)
    c = codes == 1
    g = codes == 2
    cg = np.zeros(n, dtype=bool)
    if n > 1:
        cg[:-1] = c[:-1] & g[1:]
    v = codes < 4
    dt = np.int32 if n < 2**31 - 1 else np.int64
    z = lambda a: np.concatenate((np.zeros(1, dt), np.cumsum(a, dtype=dt)))  # noqa: E731
    return z(c), z(g), z(cg), z(v)


def oe_ratio(n_cpg, n_c, n_g, n_valid):
    n_cpg, n_c, n_g, n_valid = (np.asarray(x, dtype=float) for x in (n_cpg, n_c, n_g, n_valid))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(n_c * n_g > 0, n_cpg * n_valid / (n_c * n_g), 0.0)


def seq_stats(seq: str) -> dict:
    codes = encode(seq)
    n = len(codes)
    valid = int((codes < 4).sum())
    cnt = np.bincount(codes, minlength=5)
    cpg = int(((codes[:-1] == 1) & (codes[1:] == 2)).sum()) if n > 1 else 0
    gc = (cnt[1] + cnt[2]) / valid if valid else np.nan
    return {"length": n, "valid": valid, "gc": gc, "cpg": cpg,
            "cpg_oe": float(oe_ratio(cpg, cnt[1], cnt[2], valid)) if valid else np.nan,
            "n_frac": 1 - valid / n if n else np.nan}


def window_profile(codes: np.ndarray, window: int):
    """GC fraction and CpG o/e for every window start (length n-window+1)."""
    C, G, CG, V = counts_cumsum(codes)
    w = window
    nc, ng, v = C[w:] - C[:-w], G[w:] - G[:-w], V[w:] - V[:-w]
    # a CpG counted at the last base of the window would need the next base: exclude it
    ncg = CG[w - 1:-1] - CG[:-w] if len(codes) >= w else np.array([])
    with np.errstate(divide="ignore", invalid="ignore"):
        gc = np.where(v > 0, (nc + ng) / np.maximum(v, 1), np.nan)
    return gc, oe_ratio(ncg, nc, ng, v), v


def promoter_class(seq: str, window: int = 500, step: int = 5) -> tuple[str, float, float]:
    """Weber et al. 2007 class plus the best window's o/e and GC."""
    codes = encode(seq)
    if len(codes) < window:
        window = len(codes)
    gc, oe, v = window_profile(codes, window)
    ok = v >= 0.9 * window
    gc, oe = gc[::step][ok[::step]], oe[::step][ok[::step]]
    if len(oe) == 0:
        return "NA", np.nan, np.nan
    high = (oe > 0.75) & (gc > 0.55)
    if high.any():
        i = int(np.argmax(np.where(high, oe, -1)))
        return "HCP", float(oe[i]), float(gc[i])
    i = int(np.argmax(oe))
    return ("LCP" if oe[i] <= 0.48 else "ICP"), float(oe[i]), float(gc[i])


def positional_profile(seqs: list[str], window: int = 50, step: int = 10) -> pd.DataFrame:
    """Mean GC and CpG o/e along aligned sequences of equal length (one row per window centre)."""
    L = min(len(s) for s in seqs)
    starts = np.arange(0, L - window + 1, step)
    gc_sum = np.zeros(len(starts))
    oe_sum = np.zeros(len(starts))
    cpg_sum = np.zeros(len(starts))
    n = np.zeros(len(starts))
    for s in seqs:
        codes = encode(s[:L])
        gc, oe, v = window_profile(codes, window)
        gc, oe, v = gc[starts], oe[starts], v[starts]
        ok = v >= 0.9 * window
        gc_sum += np.where(ok, gc, 0)
        oe_sum += np.where(ok, oe, 0)
        C, G, CG, V = counts_cumsum(codes)
        cpg_sum += np.where(ok, (CG[starts + window - 1] - CG[starts]) / window * 100, 0)
        n += ok
    with np.errstate(invalid="ignore"):
        return pd.DataFrame({"start": starts, "centre": starts + window / 2, "gc": gc_sum / n,
                             "cpg_oe": oe_sum / n, "cpg_per_100bp": cpg_sum / n, "n": n})


def dinucleotide_freq(seqs: list[str]) -> pd.DataFrame:
    tot = np.zeros(16)
    mono = np.zeros(4)
    for s in seqs:
        c = encode(s)
        ok = (c[:-1] < 4) & (c[1:] < 4)
        tot += np.bincount((c[:-1] * 4 + c[1:])[ok], minlength=16)[:16]
        mono += np.bincount(c[c < 4], minlength=4)[:4]
    f = tot / tot.sum()
    p = mono / mono.sum()
    rows = []
    for i, a in enumerate("ACGT"):
        for j, b in enumerate("ACGT"):
            rows.append({"dinucleotide": a + b, "freq": f[i * 4 + j], "rho": f[i * 4 + j] / (p[i] * p[j])})
    return pd.DataFrame(rows)
