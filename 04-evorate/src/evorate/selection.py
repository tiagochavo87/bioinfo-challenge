"""From estimates to biology: one row per pair, selection calls, FDR, sliding windows and site profiles."""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .codon import GeneticCode
from .methods import NAN, _jc, lwl85, ml_with_lrt, ng86, ng86_from_parts

CLASSES = ["purifying", "not significant", "positive", "too few synonymous changes", "identical"]


@dataclass
class Options:
    methods: tuple[str, ...] = ("ng86", "lwl85", "ml")
    bootstrap: int = 200
    seed: int = 1
    alpha: float = 0.05
    min_ds: float = 0.01        # below this dS (or < 1 synonymous difference) omega is not interpreted
    saturation: float = 3.0     # dS above this: synonymous sites saturated, estimates unreliable


def bootstrap_omega(F: np.ndarray, gc: GeneticCode, reps: int, seed: int) -> np.ndarray:
    """NG86 omega over codon-bootstrap replicates (dS = 0 with dN > 0 counts as +inf)."""
    L = int(round(F.sum()))
    if L == 0 or reps <= 0:
        return np.array([])
    rng = np.random.default_rng(seed)
    flat = F.ravel() / F.sum()
    s_c = gc.ng_syn / 3.0
    n_c = 3.0 - gc.ng_stop / 3.0 - s_c
    out = []
    for _ in range(reps):
        Fb = rng.multinomial(L, flat).reshape(gc.n, gc.n).astype(float)
        r, c = Fb.sum(1), Fb.sum(0)
        res = ng86_from_parts(L, 0.5 * (r @ s_c + c @ s_c), 0.5 * (r @ n_c + c @ n_c),
                              float((Fb * gc.ng_sd).sum()), float((Fb * gc.ng_nd).sum()))
        dn, ds = res["dN"], res["dS"]
        if ds == 0 and dn > 0:
            out.append(math.inf)
        elif ds == ds and dn == dn and ds > 0:
            out.append(dn / ds)
    return np.array(out)


def analyze_pair(F: np.ndarray, gc: GeneticCode, opts: Options) -> dict:
    """All requested estimates for one pair, flattened into one row."""
    row: dict = {}
    ng = ng86(F, gc)
    row.update({f"ng86_{k}": v for k, v in ng.items()})
    row["codons"] = ng["codons"]
    if "lwl85" in opts.methods:
        lw = lwl85(F, gc)
        row.update({"lwl85_dN": lw["dN"], "lwl85_dS": lw["dS"], "lwl85_omega": lw["omega"]})
    if "ml" in opts.methods:
        t0 = 3 * (ng["S"] * ng["dS"] + ng["N"] * ng["dN"]) / (ng["S"] + ng["N"]) if ng["S"] == ng["S"] else None
        ml = ml_with_lrt(F, gc, t0=t0 if t0 == t0 else None)
        row.update({f"ml_{k}": v for k, v in ml.items()})
    if opts.bootstrap:
        b = bootstrap_omega(F, gc, opts.bootstrap, opts.seed)
        if len(b) >= 10:
            # no interpolation: replicates with dS = 0 are +inf
            row["ng86_omega_lo"] = float(np.quantile(b, 0.025, method="lower")) + 0.0
            row["ng86_omega_hi"] = float(np.quantile(b, 0.975, method="higher")) + 0.0
        else:
            row["ng86_omega_lo"] = row["ng86_omega_hi"] = NAN
    return row


def bh(p: pd.Series) -> pd.Series:
    """Benjamini-Hochberg q-values (NaN kept)."""
    q = pd.Series(np.nan, index=p.index)
    ok = p.dropna()
    if ok.empty:
        return q
    order = ok.sort_values()
    m = len(order)
    vals = order.values * m / np.arange(1, m + 1)
    vals = np.minimum.accumulate(vals[::-1])[::-1]
    q[order.index] = np.minimum(vals, 1.0)
    return q


def primary(df: pd.DataFrame) -> str:
    return "ml" if "ml_omega" in df.columns else "ng86"


def classify(df: pd.DataFrame, opts: Options) -> pd.DataFrame:
    """Selection call per pair. ML: LRT of omega = 1; otherwise the NG86 Z-test. BH-corrected over pairs."""
    df = df.copy()
    m = primary(df)
    p = df["ml_p_lrt"] if m == "ml" else df["ng86_p_z"]
    df["q"] = bh(p)
    df["omega"] = df[f"{m}_omega"]
    df["dN"], df["dS"] = df[f"{m}_dN"], df[f"{m}_dS"]
    calls, notes = [], []
    for _, r in df.iterrows():
        note = []
        if r["ng86_Sd"] + r["ng86_Nd"] == 0:
            calls.append("identical")
        elif r["ng86_Sd"] < 1 or not (r["dS"] == r["dS"]) or r["dS"] < opts.min_ds:
            calls.append("too few synonymous changes")
        elif r["q"] < opts.alpha:
            calls.append("purifying" if r["omega"] < 1 else "positive")
        else:
            calls.append("not significant")
        if r["dS"] == r["dS"] and r["dS"] > opts.saturation or (r["ng86_dS"] != r["ng86_dS"] and r["ng86_Sd"] > 0):
            note.append("dS saturated")
        if r["codons"] < 50:
            note.append("short (<50 codons)")
        notes.append("; ".join(note))
    df["selection"], df["flags"] = calls, notes
    return df


# ------------------------------------------------------------------ along the gene


def site_contributions(X: np.ndarray, gc: GeneticCode, pairs: list[tuple[int, int]] | None = None) -> dict:
    """Per codon column, NG86 sites and differences summed over the given pairs (default: all pairs).

    X: (nseq, ncodons) encoded alignment. Returns arrays S, N, Sd, Nd, L (valid pair-codons) per column.
    """
    ns, nc = X.shape
    if pairs is None:
        pairs = [(a, b) for a in range(ns) for b in range(a)]
    s_c = gc.ng_syn / 3.0
    n_c = 3.0 - gc.ng_stop / 3.0 - s_c
    S, N, Sd, Nd, L = (np.zeros(nc) for _ in range(5))
    for a, b in pairs:
        x, y = X[a], X[b]
        ok = (x >= 0) & (y >= 0)
        xi, yi = x[ok], y[ok]
        S[ok] += 0.5 * (s_c[xi] + s_c[yi])
        N[ok] += 0.5 * (n_c[xi] + n_c[yi])
        Sd[ok] += gc.ng_sd[xi, yi]
        Nd[ok] += gc.ng_nd[xi, yi]
        L[ok] += 1
    return dict(S=S, N=N, Sd=Sd, Nd=Nd, L=L, npairs=len(pairs))


def windows(contrib: dict, size: int, step: int) -> pd.DataFrame:
    """NG86 pN, pS, dN, dS and omega in sliding windows of `size` codons (pooled over pairs)."""
    nc = len(contrib["S"])
    size = max(1, min(size, nc))
    rows = []
    for start in range(0, max(nc - size, 0) + 1, max(step, 1)):
        sl = slice(start, start + size)
        L = contrib["L"][sl].sum()
        res = ng86_from_parts(L, contrib["S"][sl].sum(), contrib["N"][sl].sum(),
                              contrib["Sd"][sl].sum(), contrib["Nd"][sl].sum())
        rows.append(dict(start=start + 1, end=start + size, mid=start + (size + 1) / 2,
                         pair_codons=L, Sd=res["Sd"], Nd=res["Nd"], pS=res["pS"], pN=res["pN"],
                         dS=res["dS"], dN=res["dN"], omega=res["omega"],
                         pN_gt_pS=bool(res["pN"] > res["pS"]) if res["pS"] == res["pS"] else False))
    return pd.DataFrame(rows)


def site_table(contrib: dict) -> pd.DataFrame:
    """Per codon: pooled differences and the cumulative synonymous / nonsynonymous curves (SNAP-style)."""
    df = pd.DataFrame({"codon": np.arange(1, len(contrib["S"]) + 1), "pair_codons": contrib["L"],
                       "S": contrib["S"], "N": contrib["N"], "Sd": contrib["Sd"], "Nd": contrib["Nd"]})
    with np.errstate(divide="ignore", invalid="ignore"):
        df["pS"] = df["Sd"] / df["S"]
        df["pN"] = df["Nd"] / df["N"]
    df["cum_Sd"] = df["Sd"].cumsum()
    df["cum_Nd"] = df["Nd"].cumsum()
    # per-site scale: the curves end at the pooled pS and pN, so their slopes are comparable
    df["cum_pS"] = df["cum_Sd"] / max(df["S"].sum(), 1e-12)
    df["cum_pN"] = df["cum_Nd"] / max(df["N"].sum(), 1e-12)
    return df


def jc_or_nan(p: float) -> float:
    return _jc(p) if p == p else NAN


# ------------------------------------------------------------------ chloroplast gene classes

CHLOROPLAST_CLASSES = [
    ("Photosystem I", ("psa", "ycf3", "ycf4")),
    ("Photosystem II", ("psb",)),
    ("Cytochrome b6f", ("pet",)),
    ("ATP synthase", ("atp",)),
    ("Rubisco", ("rbcL",)),
    ("NADH dehydrogenase", ("ndh",)),
    ("Ribosomal proteins", ("rpl", "rps")),
    ("RNA polymerase", ("rpo",)),
    ("Other / unknown function", ("matK", "accD", "clpP", "ccsA", "cemA", "infA", "ycf", "orf", "lhb")),
]


def gene_class(gene: str) -> str:
    g = gene or ""
    for name, prefixes in CHLOROPLAST_CLASSES:
        if any(g.startswith(p) for p in prefixes):
            return name
    return "Other / unknown function"
