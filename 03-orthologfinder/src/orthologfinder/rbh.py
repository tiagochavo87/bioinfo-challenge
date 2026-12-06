"""Best hits and Reciprocal Best Hits (RBH) between two proteomes."""
from __future__ import annotations

import pandas as pd

CATEGORIES = ["RBH", "best hit not reciprocal", "no hit"]


def best_hits(pairs: pd.DataFrame, tie_tolerance: float = 0.0) -> pd.DataFrame:
    """Keep, for every query, the subject(s) with the top bit score.

    Subjects within ``tie_tolerance`` bits of the top are kept too (ties, e.g. the two identical copies of a
    gene in a chloroplast inverted repeat). Column ``n_best`` counts them.
    """
    if pairs.empty:
        return pairs.assign(n_best=pd.Series(dtype=int))
    top = pairs.groupby("query")["bitscore"].transform("max")
    b = pairs[pairs["bitscore"] >= top - tie_tolerance - 1e-9].copy()
    b["n_best"] = b.groupby("query")["subject"].transform("size")
    return b.reset_index(drop=True)


def reciprocal_best_hits(pairs_ab: pd.DataFrame, pairs_ba: pd.DataFrame,
                         tie_tolerance: float = 0.0) -> pd.DataFrame:
    """RBH pairs (a, b): b is a best hit of a in B and a is a best hit of b in A.

    Returns one row per pair with the scores of both directions; ``tie`` is True when a or b has more than
    one best hit (the pair is then one of several equally good candidates).
    """
    ab = best_hits(pairs_ab, tie_tolerance).rename(columns={"query": "a", "subject": "b"})
    ba = best_hits(pairs_ba, tie_tolerance).rename(columns={"query": "b", "subject": "a"})
    m = ab.merge(ba, on=["a", "b"], suffixes=("_ab", "_ba"))
    cols = ["a", "b", "pident_ab", "pident_ba", "evalue_ab", "evalue_ba", "bitscore_ab", "bitscore_ba",
            "qcov_ab", "scov_ab", "qcov_ba", "scov_ba", "n_best_ab", "n_best_ba", "qlen_ab", "slen_ab"]
    if m.empty:
        return pd.DataFrame(columns=["a", "b", "pident", "evalue", "bitscore", "cov_a", "cov_b", "len_a",
                                     "len_b", "tie"])
    m = m[cols]
    out = pd.DataFrame({
        "a": m["a"], "b": m["b"],
        "pident": (m["pident_ab"] + m["pident_ba"]) / 2,
        "evalue": m[["evalue_ab", "evalue_ba"]].max(axis=1),
        "bitscore": m[["bitscore_ab", "bitscore_ba"]].min(axis=1),
        "cov_a": m[["qcov_ab", "scov_ba"]].max(axis=1),
        "cov_b": m[["scov_ab", "qcov_ba"]].max(axis=1),
        "len_a": m["qlen_ab"].astype(int), "len_b": m["slen_ab"].astype(int),
        "tie": (m["n_best_ab"] > 1) | (m["n_best_ba"] > 1),
    })
    return out.sort_values(["bitscore", "a"], ascending=[False, True]).reset_index(drop=True)


def classify(ids: list[str], pairs: pd.DataFrame, rbh_ids: set[str], tie_tolerance: float = 0.0,
             side: str = "a") -> pd.DataFrame:
    """Status of every protein of one proteome: RBH, best hit not reciprocal, or no hit after filters."""
    best = best_hits(pairs, tie_tolerance).sort_values(["query", "bitscore", "subject"],
                                                       ascending=[True, False, True])
    top = best.drop_duplicates("query").set_index("query")
    rows = []
    for pid in ids:
        if pid in rbh_ids:
            status = "RBH"
        elif pid in top.index:
            status = "best hit not reciprocal"
        else:
            status = "no hit"
        r = {"id": pid, "status": status}
        if pid in top.index:
            t = top.loc[pid]
            r.update(best_hit=t["subject"], best_bitscore=t["bitscore"], best_pident=t["pident"],
                     n_best=int(t["n_best"]))
        rows.append(r)
    out = pd.DataFrame(rows)
    for c in ("best_hit", "best_bitscore", "best_pident", "n_best"):
        if c not in out:
            out[c] = pd.NA
    return out


def category_counts(status: pd.DataFrame) -> dict[str, int]:
    vc = status["status"].value_counts()
    return {c: int(vc.get(c, 0)) for c in CATEGORIES}
