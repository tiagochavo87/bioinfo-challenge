"""Parse tabular hits (BLAST/DIAMOND outfmt 6), merge HSPs per protein pair and apply filters."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .search import FIELDS

STD12 = FIELDS[:12]
PAIR_COLS = ["query", "subject", "pident", "evalue", "bitscore", "qcov", "scov", "aln_length", "n_hsps",
             "qlen", "slen"]


@dataclass
class HitFilter:
    evalue: float = 1e-5
    min_identity: float = 0.0      # percent, of the best HSP
    min_coverage: float = 0.5      # fraction, applied to BOTH query and subject

    def as_dict(self) -> dict:
        return {"evalue": self.evalue, "min_identity": self.min_identity, "min_coverage": self.min_coverage}


def read_tabular(path: str | Path, id_map_q: dict | None = None, id_map_s: dict | None = None,
                 qlen: dict | None = None, slen: dict | None = None) -> pd.DataFrame:
    """Read outfmt 6 with either the 12 standard columns or the 14 used here (… qlen slen).

    ``id_map_*`` translate search ids back to protein ids; ``qlen``/``slen`` fill lengths for 12-column files.
    """
    df = pd.read_csv(path, sep="\t", header=None, comment="#", dtype={0: str, 1: str})
    if df.empty:
        return pd.DataFrame(columns=FIELDS)
    if df.shape[1] == 12:
        df.columns = STD12
        if qlen is None or slen is None:
            raise ValueError(f"{path}: 12-column output needs the proteomes to know sequence lengths")
        df["qlen"] = df["qseqid"].map(qlen)
        df["slen"] = df["sseqid"].map(slen)
    elif df.shape[1] >= 14:
        df = df.iloc[:, :14]
        df.columns = FIELDS
    else:
        raise ValueError(f"{path}: expected 12 or 14 tab-separated columns, found {df.shape[1]}")
    if id_map_q:
        df["qseqid"] = df["qseqid"].map(lambda x: id_map_q.get(x, x))
    if id_map_s:
        df["sseqid"] = df["sseqid"].map(lambda x: id_map_s.get(x, x))
    return df


def _union_length(starts: np.ndarray, ends: np.ndarray) -> int:
    lo, hi = np.minimum(starts, ends), np.maximum(starts, ends)
    order = np.argsort(lo)
    total, cur_lo, cur_hi = 0, None, None
    for a, b in zip(lo[order], hi[order]):
        if cur_hi is None or a > cur_hi + 1:
            if cur_hi is not None:
                total += cur_hi - cur_lo + 1
            cur_lo, cur_hi = a, b
        else:
            cur_hi = max(cur_hi, b)
    if cur_hi is not None:
        total += cur_hi - cur_lo + 1
    return int(total)


def merge_hsps(hsps: pd.DataFrame) -> pd.DataFrame:
    """One row per (query, subject): scores of the best HSP, coverage of the union of all HSPs."""
    if hsps.empty:
        return pd.DataFrame(columns=PAIR_COLS)
    h = hsps.sort_values("bitscore", ascending=False)
    best = h.drop_duplicates(["qseqid", "sseqid"]).set_index(["qseqid", "sseqid"])
    n = h.groupby(["qseqid", "sseqid"]).size()
    multi = n[n > 1].index
    qcov_len = best["qend"].sub(best["qstart"]).abs() + 1
    scov_len = best["send"].sub(best["sstart"]).abs() + 1
    if len(multi):
        sub = h.set_index(["qseqid", "sseqid"]).loc[multi]
        for key, g in sub.groupby(level=[0, 1]):
            qcov_len.loc[key] = _union_length(g["qstart"].to_numpy(), g["qend"].to_numpy())
            scov_len.loc[key] = _union_length(g["sstart"].to_numpy(), g["send"].to_numpy())
    out = pd.DataFrame({
        "pident": best["pident"].astype(float),
        "evalue": best["evalue"].astype(float),
        "bitscore": best["bitscore"].astype(float),
        "qcov": (qcov_len / best["qlen"]).clip(upper=1.0).astype(float),
        "scov": (scov_len / best["slen"]).clip(upper=1.0).astype(float),
        "aln_length": best["length"].astype(int),
        "n_hsps": n.reindex(best.index).astype(int),
        "qlen": best["qlen"].astype(int),
        "slen": best["slen"].astype(int),
    })
    out.index.names = ["query", "subject"]
    return out.reset_index()[PAIR_COLS]


def apply_filter(pairs: pd.DataFrame, f: HitFilter) -> pd.DataFrame:
    keep = ((pairs["evalue"] <= f.evalue) & (pairs["pident"] >= f.min_identity)
            & (pairs["qcov"] >= f.min_coverage) & (pairs["scov"] >= f.min_coverage))
    return pairs[keep].reset_index(drop=True)
