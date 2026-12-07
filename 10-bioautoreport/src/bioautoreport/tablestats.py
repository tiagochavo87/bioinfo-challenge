"""Automatic statistics for any table: column profiles, distributions, rank correlations, group differences.

Every test is rank-based (no normality assumed) and every family of tests is corrected with Benjamini-Hochberg.
"""
from __future__ import annotations

import csv
import gzip
import io
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def read_table(path: Path, sep: str | None = None) -> pd.DataFrame:
    path = Path(path)
    raw = path.read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    text = raw.decode("utf-8-sig", errors="replace")
    if sep is None:
        name = path.name.lower().removesuffix(".gz")
        if name.endswith(".csv"):
            sep = ","
        elif name.endswith((".tsv", ".tab", ".txt", ".panel")):
            sep = "\t"
        else:
            try:
                sep = csv.Sniffer().sniff(text[:20000], delimiters="\t,;").delimiter
            except csv.Error:
                sep = "\t"
    df = pd.read_csv(io.StringIO(text), sep=sep, low_memory=False)
    first = df.columns[0]
    if str(first).startswith("Unnamed") or first == "":
        df = df.rename(columns={first: "row"})
    return df


def bh(p) -> np.ndarray:
    """Benjamini-Hochberg q-values (NaN kept)."""
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    if ok.sum() == 0:
        return q
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def kind_of(s: pd.Series) -> str:
    nonnull = s.dropna()
    if len(nonnull) == 0:
        return "empty"
    if pd.api.types.is_bool_dtype(s):
        return "categorical"
    if pd.api.types.is_numeric_dtype(s):
        if nonnull.nunique() == 1:
            return "constant"
        if pd.api.types.is_integer_dtype(s) and nonnull.is_unique and nonnull.is_monotonic_increasing \
                and len(nonnull) > 20:
            return "index"
        if nonnull.nunique() <= 2:
            return "categorical"
        return "numeric"
    num = pd.to_numeric(nonnull.replace({"inf": np.inf, "-inf": -np.inf}), errors="coerce")
    if num.notna().mean() > 0.95 and num.nunique() > 2:
        return "numeric"
    if nonnull.nunique() == len(nonnull) and len(nonnull) > 20:
        return "identifier"
    if nonnull.nunique() <= max(30, len(nonnull) ** 0.5):
        return "categorical"
    return "text"


def as_numeric(s: pd.Series) -> pd.Series:
    x = pd.to_numeric(s.replace({"inf": np.inf, "-inf": -np.inf}), errors="coerce").astype(float)
    return x.replace([np.inf, -np.inf], np.nan)


def profile(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for c in df.columns:
        s = df[c]
        k = kind_of(s)
        row = {"column": c, "kind": k, "values": int(s.notna().sum()), "missing": int(s.isna().sum()),
               "distinct": int(s.nunique())}
        if k == "numeric":
            x = as_numeric(s).dropna()
            q1, med, q3 = np.percentile(x, [25, 50, 75]) if len(x) else (np.nan,) * 3
            mad = stats.median_abs_deviation(x, scale="normal") if len(x) else np.nan
            rz = (x - med) / mad if mad and mad > 0 else pd.Series(dtype=float)
            row.update({"mean": x.mean(), "sd": x.std(), "median": med, "IQR": q3 - q1, "min": x.min(),
                        "max": x.max(), "skew": stats.skew(x) if len(x) > 2 else np.nan,
                        "outliers (|robust z| > 3.5)": int((rz.abs() > 3.5).sum()),
                        "non-finite": int(as_numeric(s.dropna()).isna().sum())})
        elif k in ("categorical", "text", "identifier"):
            vc = s.value_counts()
            row["top value"] = f"{vc.index[0]} ({vc.iloc[0]:,})" if len(vc) else ""
        rows.append(row)
    return pd.DataFrame(rows)


def numeric_columns(df: pd.DataFrame, exclude=(), max_cols: int = 40) -> list[str]:
    cols = [c for c in df.columns if c not in exclude and kind_of(df[c]) == "numeric"]
    return cols[:max_cols]


def correlations(df: pd.DataFrame, cols: list[str], min_n: int = 8) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Spearman ρ for every pair of numeric columns, with BH q-values over all pairs."""
    X = pd.DataFrame({c: as_numeric(df[c]) for c in cols})
    rho = X.corr(method="spearman", min_periods=min_n)
    rows = []
    for i, a in enumerate(cols):
        for b in cols[i + 1:]:
            pair = X[[a, b]].dropna()
            if len(pair) < min_n or pair[a].nunique() < 3 or pair[b].nunique() < 3:
                continue
            r, p = stats.spearmanr(pair[a], pair[b])
            rows.append({"column 1": a, "column 2": b, "n": len(pair), "spearman_rho": r, "p": p})
    pairs = pd.DataFrame(rows, columns=["column 1", "column 2", "n", "spearman_rho", "p"])
    if len(pairs):
        pairs["q"] = bh(pairs["p"])
        pairs["redundant (|ρ| ≥ 0.95)"] = pairs["spearman_rho"].abs() >= 0.95
        pairs = pairs.reindex(pairs["spearman_rho"].abs().sort_values(ascending=False).index).reset_index(drop=True)
    return rho, pairs


def against_target(df: pd.DataFrame, target: str, cols: list[str], min_n: int = 8) -> pd.DataFrame:
    y = as_numeric(df[target])
    rows = []
    for c in cols:
        if c == target:
            continue
        pair = pd.DataFrame({"x": as_numeric(df[c]), "y": y}).dropna()
        if len(pair) < min_n or pair["x"].nunique() < 3:
            continue
        r, p = stats.spearmanr(pair["x"], pair["y"])
        rows.append({"column": c, "n": len(pair), "spearman_rho": r, "p": p,
                     "note": "same quantity as the target (|ρ| ≥ 0.99)" if abs(r) >= 0.99 else ""})
    out = pd.DataFrame(rows, columns=["column", "n", "spearman_rho", "p", "note"])
    out = out[out["note"] == ""].drop(columns="note").reset_index(drop=True) if len(out) else out.drop(columns="note")
    if len(out):
        out["q"] = bh(out["p"])
        out = out.reindex(out["spearman_rho"].abs().sort_values(ascending=False).index).reset_index(drop=True)
    return out


def group_tests(df: pd.DataFrame, group: str, cols: list[str], min_per_group: int = 3) -> tuple[pd.DataFrame,
                                                                                                    pd.DataFrame]:
    """Kruskal-Wallis (k > 2) or Mann-Whitney (k = 2) for each numeric column, with effect sizes and BH q.

    Effect sizes: epsilon² = H / (n - 1) for Kruskal-Wallis; for two groups the AUC (probability that a value of
    the first group exceeds one of the second), 0.5 meaning no difference.
    """
    g = df[group].astype("string")
    counts = g.value_counts()
    keep = counts[counts >= min_per_group].index.tolist()
    keep = sorted(keep, key=str)
    rows, med = [], []
    for c in cols:
        if c == group:
            continue
        x = as_numeric(df[c])
        samples = [x[(g == k) & x.notna()].to_numpy() for k in keep]
        ok = [(k, s) for k, s in zip(keep, samples) if len(s) >= min_per_group]
        if len(ok) < 2 or np.unique(np.concatenate([s for _, s in ok])).size < 2:
            continue
        n = sum(len(s) for _, s in ok)
        if len(ok) == 2:
            (ka, a), (kb, b) = ok
            u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
            eff, eff_name = u / (len(a) * len(b)), f"AUC ({ka} > {kb})"
            stat = u
            test = "Mann-Whitney U"
        else:
            h, p = stats.kruskal(*[s for _, s in ok])
            eff, eff_name = h / (n - 1), "epsilon²"
            stat = h
            test = "Kruskal-Wallis H"
        meds = {k: float(np.median(s)) for k, s in ok}
        hi = max(meds, key=meds.get)
        lo = min(meds, key=meds.get)
        rows.append({"column": c, "test": test, "statistic": stat, "groups": len(ok), "n": n, "p": p,
                     "effect": eff, "effect size": eff_name, "highest median": f"{hi} ({meds[hi]:.4g})",
                     "lowest median": f"{lo} ({meds[lo]:.4g})"})
        med.append({"column": c, **{k: meds.get(k, np.nan) for k in keep}})
    tests = pd.DataFrame(rows)
    if len(tests):
        tests["q"] = bh(tests["p"])
        strength = np.where(tests["test"].str.startswith("Mann"), (tests["effect"] - 0.5).abs() * 2, tests["effect"])
        tests = tests.assign(_s=strength).sort_values("_s", ascending=False).drop(columns="_s").reset_index(drop=True)
    return tests, pd.DataFrame(med)


@dataclass
class TableStats:
    path: Path
    df: pd.DataFrame
    profile: pd.DataFrame
    numeric: list[str]
    rho: pd.DataFrame
    pairs: pd.DataFrame
    group: str | None = None
    group_counts: pd.Series | None = None
    tests: pd.DataFrame = field(default_factory=pd.DataFrame)
    medians: pd.DataFrame = field(default_factory=pd.DataFrame)
    target: str | None = None
    target_table: pd.DataFrame = field(default_factory=pd.DataFrame)


def analyse(path: Path, group: str | None = None, target: str | None = None, sep: str | None = None,
            columns: list[str] | None = None, exclude: list[str] | None = None, max_cols: int = 40) -> TableStats:
    df = read_table(path, sep)
    for name, col in (("--group", group), ("--target", target)):
        if col and col not in df.columns:
            raise KeyError(f"{name} {col!r} is not a column; columns: {', '.join(map(str, df.columns[:30]))}")
    prof = profile(df)
    skip = set(exclude or []) | ({group} if group else set())
    num = [c for c in (columns or numeric_columns(df, skip, max_cols)) if c in df.columns and c not in skip]
    rho, pairs = correlations(df, num)
    ts = TableStats(path=Path(path), df=df, profile=prof, numeric=num, rho=rho, pairs=pairs)
    if group:
        ts.group = group
        ts.group_counts = df[group].astype("string").value_counts()
        ts.tests, ts.medians = group_tests(df, group, num)
    if target:
        if kind_of(df[target]) != "numeric":
            raise ValueError(f"--target {target!r} is not numeric")
        ts.target = target
        ts.target_table = against_target(df, target, num)
    return ts
