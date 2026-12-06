"""Composition and quality metrics for nucleotide sequences."""
from __future__ import annotations

import re
from collections import Counter
from dataclasses import asdict, dataclass, field
from itertools import product

import numpy as np

CANONICAL = "ACGT"
IUPAC_AMBIGUOUS = set("RYSWKMBDHV")  # N is handled separately
VALID = set(CANONICAL) | IUPAC_AMBIGUOUS | {"N"}
DINUCLEOTIDES = ["".join(p) for p in product(CANONICAL, repeat=2)]


@dataclass
class SequenceStats:
    id: str
    length: int
    topology: str
    gc_percent: float          # GC / (A+C+G+T), ignores N and ambiguous bases
    at_percent: float
    gc_skew: float             # (G-C)/(G+C) global
    at_skew: float             # (A-T)/(A+T) global
    n_count: int
    n_percent: float
    ambiguous_count: int       # IUPAC ambiguity codes except N
    invalid_count: int         # characters outside the IUPAC alphabet
    lowercase_percent: float   # soft-masking proxy
    longest_homopolymer: int
    longest_homopolymer_base: str
    longest_n_run: int
    n_gaps: int                # contiguous runs of N
    composition: dict[str, int] = field(default_factory=dict)
    cpg_obs_exp: float = float("nan")
    dinucleotide_rho: dict[str, float] = field(default_factory=dict)

    def to_dict(self) -> dict:
        return asdict(self)


def _safe_div(a: float, b: float) -> float:
    return a / b if b else float("nan")


def longest_run(seq: str) -> tuple[int, str]:
    """Longest homopolymer of a canonical base (A/C/G/T)."""
    best, best_base = 0, ""
    for m in re.finditer(r"A+|C+|G+|T+", seq):
        L = m.end() - m.start()
        if L > best:
            best, best_base = L, m.group(0)[0]
    return best, best_base


def n_runs(seq: str) -> list[tuple[int, int]]:
    """[start, end) intervals of N runs (0-based)."""
    return [(m.start(), m.end()) for m in re.finditer(r"N+", seq)]


def dinucleotide_rho(seq: str) -> dict[str, float]:
    """Observed/expected dinucleotide ratio (Karlin's rho).

    rho_XY = f(XY) / (f(X) * f(Y)), counting canonical pairs only.
    """
    mono = Counter(c for c in seq if c in CANONICAL)
    total_mono = sum(mono.values())
    pairs = Counter(
        seq[i:i + 2] for i in range(len(seq) - 1)
        if seq[i] in CANONICAL and seq[i + 1] in CANONICAL
    )
    total_pairs = sum(pairs.values())
    out = {}
    for d in DINUCLEOTIDES:
        fx = _safe_div(mono[d[0]], total_mono)
        fy = _safe_div(mono[d[1]], total_mono)
        fxy = _safe_div(pairs[d], total_pairs)
        out[d] = round(_safe_div(fxy, fx * fy), 4) if total_pairs else float("nan")
    return out


def sequence_stats(seq_id: str, raw_seq: str, topology: str = "linear") -> SequenceStats:
    lower = sum(1 for c in raw_seq if c.islower())
    seq = raw_seq.upper()
    L = len(seq)
    counts = Counter(seq)
    a, c, g, t = (counts.get(b, 0) for b in CANONICAL)
    acgt = a + c + g + t
    n = counts.get("N", 0)
    amb = sum(v for k, v in counts.items() if k in IUPAC_AMBIGUOUS)
    invalid = sum(v for k, v in counts.items() if k not in VALID)
    hp_len, hp_base = longest_run(seq)
    gaps = n_runs(seq)
    rho = dinucleotide_rho(seq)
    composition = {b: counts.get(b, 0) for b in CANONICAL}
    composition["N"] = n
    composition["other"] = L - acgt - n
    return SequenceStats(
        id=seq_id,
        length=L,
        topology=topology,
        gc_percent=round(100 * _safe_div(g + c, acgt), 4),
        at_percent=round(100 * _safe_div(a + t, acgt), 4),
        gc_skew=round(_safe_div(g - c, g + c), 5),
        at_skew=round(_safe_div(a - t, a + t), 5),
        n_count=n,
        n_percent=round(100 * _safe_div(n, L), 4),
        ambiguous_count=amb,
        invalid_count=invalid,
        lowercase_percent=round(100 * _safe_div(lower, L), 4),
        longest_homopolymer=hp_len,
        longest_homopolymer_base=hp_base,
        longest_n_run=max((e - s for s, e in gaps), default=0),
        n_gaps=len(gaps),
        composition=composition,
        cpg_obs_exp=rho.get("CG", float("nan")),
        dinucleotide_rho=rho,
    )


def nx_stats(lengths: list[int], x: float = 50) -> tuple[int, int]:
    """Return (Nx, Lx). E.g. x=50 -> (N50, L50)."""
    if not lengths:
        return 0, 0
    s = sorted(lengths, reverse=True)
    target = sum(s) * x / 100
    acc = 0
    for i, L in enumerate(s, start=1):
        acc += L
        if acc >= target:
            return L, i
    return s[-1], len(s)  # pragma: no cover


def assembly_stats(stats: list[SequenceStats]) -> dict:
    lengths = [s.length for s in stats]
    total = sum(lengths)
    comp = Counter()
    for s in stats:
        comp.update(s.composition)
    acgt = sum(comp[b] for b in CANONICAL)
    n50, l50 = nx_stats(lengths, 50)
    n90, l90 = nx_stats(lengths, 90)
    arr = np.array(lengths) if lengths else np.array([0])
    return {
        "n_sequences": len(stats),
        "total_length": total,
        "min_length": int(arr.min()),
        "max_length": int(arr.max()),
        "mean_length": round(float(arr.mean()), 2),
        "median_length": float(np.median(arr)),
        "N50": n50, "L50": l50, "N90": n90, "L90": l90,
        "gc_percent": round(100 * _safe_div(comp["G"] + comp["C"], acgt), 4),
        "n_count": comp["N"],
        "n_percent": round(100 * _safe_div(comp["N"], total), 4),
        "n_per_100kb": round(_safe_div(comp["N"] * 100_000, total), 2),
        "ambiguous_count": sum(s.ambiguous_count for s in stats),
        "invalid_count": sum(s.invalid_count for s in stats),
        "composition": {k: comp.get(k, 0) for k in ["A", "C", "G", "T", "N", "other"]},
    }


def sliding_windows(seq: str, window: int, step: int, circular: bool = False):
    """Compute GC% and GC skew in sliding windows, plus the cumulative skew.

    Returns a dict of numpy arrays: start, end, mid, gc, skew, cum_skew.
    Windows with < 50% canonical bases get NaN.
    Vectorized implementation using cumulative sums (O(n)).
    """
    seq = seq.upper()
    L = len(seq)
    if window <= 0 or step <= 0:
        raise ValueError("window and step must be > 0")
    if L == 0:
        empty = np.array([], dtype=float)
        return {"start": empty, "end": empty, "mid": empty, "gc": empty, "skew": empty, "cum_skew": empty}
    window = min(window, L)
    ext = seq + seq[: window - 1] if circular else seq
    b = np.frombuffer(ext.encode("ascii"), dtype=np.uint8)
    is_g = (b == ord("G")).astype(np.int64)
    is_c = (b == ord("C")).astype(np.int64)
    is_acgt = np.isin(b, np.frombuffer(b"ACGT", dtype=np.uint8)).astype(np.int64)
    cg = np.concatenate([[0], np.cumsum(is_g)])
    cc = np.concatenate([[0], np.cumsum(is_c)])
    ca = np.concatenate([[0], np.cumsum(is_acgt)])
    last_start = L - 1 if circular else L - window
    starts = np.arange(0, last_start + 1, step)
    ends = starts + window
    G = cg[ends] - cg[starts]
    C = cc[ends] - cc[starts]
    V = ca[ends] - ca[starts]
    with np.errstate(divide="ignore", invalid="ignore"):
        gc = np.where(V >= window * 0.5, 100.0 * (G + C) / V, np.nan)
        skew = np.where((G + C) > 0, (G - C) / (G + C), np.nan)
    skew = np.where(V >= window * 0.5, skew, np.nan)
    cum = np.nancumsum(np.nan_to_num(skew, nan=0.0))
    mid = starts + window / 2  # in circular genomes this can exceed L (window that wraps around)
    return {"start": starts, "end": ends % L if circular else ends, "mid": mid,
            "gc": gc, "skew": skew, "cum_skew": cum}


def predict_ori_ter(win: dict) -> dict:
    """Estimate origin/terminus from the minimum/maximum of the cumulative GC skew.

    Meaningful mainly for circular bacterial chromosomes; for other genomes
    it is descriptive only.
    """
    cum = win["cum_skew"]
    if len(cum) < 3:
        return {"ori_estimate": None, "ter_estimate": None}
    return {
        "ori_estimate": int(win["mid"][int(np.argmin(cum))]),
        "ter_estimate": int(win["mid"][int(np.argmax(cum))]),
    }
