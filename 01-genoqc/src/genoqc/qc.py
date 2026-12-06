"""Regras de QC (PASS/WARN/FAIL) e detecção de janelas com GC atípico."""
from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
from scipy.stats import median_abs_deviation

from .metrics import SequenceStats


@dataclass
class Thresholds:
    max_n_percent_warn: float = 1.0
    max_n_percent_fail: float = 5.0
    max_ambiguous_warn: int = 0
    max_invalid_fail: int = 0
    min_length_warn: int = 500
    gc_outlier_z: float = 3.5       # z robusto (mediana/MAD)
    max_outlier_windows_warn: float = 5.0   # % de janelas atípicas
    max_homopolymer_warn: int = 20

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class Check:
    name: str
    status: str   # PASS | WARN | FAIL
    value: str
    rule: str

    def to_dict(self) -> dict:
        return asdict(self)


_RANK = {"PASS": 0, "WARN": 1, "FAIL": 2}


def worst(statuses) -> str:
    statuses = list(statuses)
    return max(statuses, key=_RANK.__getitem__) if statuses else "PASS"


def robust_center(values: np.ndarray) -> tuple[float, float]:
    """(mediana, MAD) ignorando NaN."""
    v = np.asarray(values, dtype=float)
    v = v[~np.isnan(v)]
    if v.size < 3:
        return float("nan"), float("nan")
    return float(np.median(v)), float(median_abs_deviation(v, scale=1.0))


def robust_z(values: np.ndarray, reference: tuple[float, float] | None = None) -> np.ndarray:
    """z-score robusto: 0.6745*(x - mediana)/MAD (Iglewicz & Hoaglin).

    reference=(mediana, MAD) permite comparar com a distribuição do genoma inteiro.
    """
    v = np.asarray(values, dtype=float)
    ok = ~np.isnan(v)
    z = np.full_like(v, np.nan)
    med, mad = reference if reference is not None else robust_center(v)
    if np.isnan(med) or ok.sum() == 0:
        return z
    if mad == 0:
        z[ok] = 0.0
        return z
    z[ok] = 0.6745 * (v[ok] - med) / mad
    return z


def gc_outlier_windows(win: dict, z_cut: float, reference=None) -> list[dict]:
    z = robust_z(win["gc"], reference)
    idx = np.where(np.abs(np.nan_to_num(z, nan=0.0)) > z_cut)[0]
    return [
        {"start": int(win["start"][i]), "end": int(win["end"][i]), "mid": float(win["mid"][i]),
         "gc_percent": round(float(win["gc"][i]), 2), "robust_z": round(float(z[i]), 2)}
        for i in idx
    ]


def evaluate_sequence(s: SequenceStats, win: dict, th: Thresholds,
                      gc_reference: tuple[float, float] | None = None) -> tuple[list[Check], list[dict]]:
    """Aplica as regras. gc_reference=(mediana, MAD) do GC das janelas de TODO o
    arquivo; se None, usa só as janelas desta sequência."""
    checks: list[Check] = []

    st = "PASS"
    if s.n_percent > th.max_n_percent_fail:
        st = "FAIL"
    elif s.n_percent > th.max_n_percent_warn:
        st = "WARN"
    checks.append(Check("N content", st, f"{s.n_percent:.3f}% ({s.n_gaps} gaps)",
                        f"WARN > {th.max_n_percent_warn}%, FAIL > {th.max_n_percent_fail}%"))

    checks.append(Check("IUPAC ambiguous bases",
                        "WARN" if s.ambiguous_count > th.max_ambiguous_warn else "PASS",
                        str(s.ambiguous_count), f"WARN > {th.max_ambiguous_warn}"))

    checks.append(Check("Invalid characters",
                        "FAIL" if s.invalid_count > th.max_invalid_fail else "PASS",
                        str(s.invalid_count), f"FAIL > {th.max_invalid_fail}"))

    checks.append(Check("Sequence length",
                        "WARN" if s.length < th.min_length_warn else "PASS",
                        f"{s.length:,} bp", f"WARN < {th.min_length_warn} bp"))

    checks.append(Check("Longest homopolymer",
                        "WARN" if s.longest_homopolymer > th.max_homopolymer_warn else "PASS",
                        f"{s.longest_homopolymer} ({s.longest_homopolymer_base})",
                        f"WARN > {th.max_homopolymer_warn}"))

    outliers = gc_outlier_windows(win, th.gc_outlier_z, gc_reference)
    n_valid = int(np.sum(~np.isnan(win["gc"]))) if len(win["gc"]) else 0
    pct = 100 * len(outliers) / n_valid if n_valid else 0.0
    checks.append(Check("GC outlier windows",
                        "WARN" if pct > th.max_outlier_windows_warn else "PASS",
                        f"{len(outliers)}/{n_valid} ({pct:.2f}%)",
                        f"abs(robust z) > {th.gc_outlier_z} vs. genome-wide windows; WARN if > {th.max_outlier_windows_warn}% of windows"))
    return checks, outliers
