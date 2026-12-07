"""Statistics on motif hits in promoters aligned on their TSS.

* enrichment   hits in the real promoters against hits in dinucleotide-shuffled copies of the same
               promoters (site counts with a binomial test; promoters with >= 1 site with Fisher's test)
* positional   where the sites sit relative to the TSS, and whether they pile up in a narrow window
               more than a uniform spread would allow (windows compared with their own
               neighbourhood, binomial tail, Bonferroni over windows; in the spirit of CentriMo,
               Bailey & Machanick 2012)
* by class     how often each motif occurs in high-CpG vs low-CpG promoters (Fisher's test)
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def bh(p) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    out = np.full(len(p), np.nan)
    ok = ~np.isnan(p)
    if ok.sum() == 0:
        return out
    q = p[ok]
    order = np.argsort(q)
    ranked = q[order] * len(q) / np.arange(1, len(q) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty(len(q))
    res[order] = np.minimum(ranked, 1)
    out[ok] = res
    return out


def per_motif_counts(hits: pd.DataFrame, motif_ids, n_seqs: int) -> pd.DataFrame:
    if len(hits) == 0:
        return pd.DataFrame({"motif": list(motif_ids), "sites": 0, "seqs": 0})
    g = hits.groupby("motif", observed=False)
    sites = g.size()
    seqs = g["seq_idx"].nunique()
    df = pd.DataFrame({"sites": sites, "seqs": seqs}).reindex(list(motif_ids)).fillna(0).astype(int)
    return df.rename_axis("motif").reset_index()


def enrichment(fg: pd.DataFrame, bg: pd.DataFrame, motif_table: pd.DataFrame, n_fg: int, n_bg: int) -> pd.DataFrame:
    a = per_motif_counts(fg, motif_table.motif, n_fg)
    b = per_motif_counts(bg, motif_table.motif, n_bg)
    df = motif_table[["motif", "tf"]].merge(a, on="motif").merge(b, on="motif", suffixes=("", "_shuffled"))
    ratio = n_fg / n_bg
    df["fold"] = (df.sites + 1) / (df.sites_shuffled * ratio + 1)
    df["log2_fold"] = np.log2(df.fold)
    df["pct_promoters"] = 100 * df.seqs / n_fg
    df["pct_shuffled"] = 100 * df.seqs_shuffled / n_bg
    p_sites, p_seqs = [], []
    for s, sb, q, qb in zip(df.sites, df.sites_shuffled, df.seqs, df.seqs_shuffled):
        p_sites.append(stats.binomtest(int(s), int(s + sb), n_fg / (n_fg + n_bg)).pvalue if s + sb else 1.0)
        p_seqs.append(stats.fisher_exact([[q, n_fg - q], [qb, n_bg - qb]])[1])
    df["p_sites"] = p_sites
    df["p_promoters"] = p_seqs
    df["q_sites"] = bh(df.p_sites)
    df["q_promoters"] = bh(df.p_promoters)
    df["direction"] = np.where(df.q_sites < 0.05, np.where(df.log2_fold > 0, "enriched", "depleted"), "n.s.")
    order = df.direction.map({"enriched": 0, "depleted": 1, "n.s.": 2})
    key = np.where(df.direction == "depleted", df.log2_fold, -df.log2_fold)
    return df.assign(_o=order, _k=key).sort_values(["_o", "_k"]).drop(columns=["_o", "_k"]).reset_index(drop=True)


def nonoverlapping(hits: pd.DataFrame, motif_table: pd.DataFrame) -> pd.DataFrame:
    """Collapse overlapping sites of the same motif in the same sequence (either strand) to the best one.

    A run of A/T can give a TATA motif five overlapping hits on two strands; counted separately they would
    look like a positional cluster. Greedy: best score first, drop anything overlapping a kept site."""
    if len(hits) == 0:
        return hits
    L = hits["motif"].astype(str).map(dict(zip(motif_table.motif, motif_table.length))).to_numpy()
    h = hits.assign(_L=L).sort_values(["motif", "seq_idx", "start"], kind="stable")
    keys = h["motif"].astype(str).to_numpy()
    seq = h["seq_idx"].to_numpy()
    st = h["start"].to_numpy()
    ln = h["_L"].to_numpy()
    sc = h["score"].to_numpy()
    # clusters: consecutive sites of one motif/sequence that overlap the previous one
    new = np.ones(len(h), bool)
    new[1:] = (keys[1:] != keys[:-1]) | (seq[1:] != seq[:-1]) | (st[1:] >= st[:-1] + ln[:-1])
    cid = np.cumsum(new)
    best = pd.Series(sc).groupby(cid).idxmax().to_numpy()
    return h.iloc[best].drop(columns="_L")


def site_positions(hits: pd.DataFrame, motif_table: pd.DataFrame, tss: int) -> np.ndarray:
    """Centre of every site relative to the TSS (negative = upstream)."""
    L = hits["motif"].map(dict(zip(motif_table.motif, motif_table.length))).astype(float).to_numpy()
    return hits["start"].to_numpy() + L / 2 - tss


def positional(hits: pd.DataFrame, motif_table: pd.DataFrame, seq_len: int, tss: int,
               widths=(10, 20, 40), flank: int = 100, step: int = 5, min_sites: int = 20) -> pd.DataFrame:
    """Sharpest local pile-up of sites for each motif.

    For a window of width w centred at c, the k sites inside it are compared with the n sites in the
    window plus `flank` bp on each side: under no positional preference k ~ Binomial(n, w / (w + 2 flank)).
    Comparing with the neighbourhood rather than the whole promoter makes the test insensitive to the
    slow rise of GC content towards the TSS, which alone would favour GC-rich motifs near it.
    The smallest p over all windows is Bonferroni-corrected for the number of windows tried.
    """
    rows = []
    cols = ["motif", "tf", "sites", "median_position", "peak", "window", "sites_in_window", "expected",
            "enrichment", "p_position", "q_position"]
    if len(hits) == 0:
        return pd.DataFrame(columns=cols)
    hits = nonoverlapping(hits, motif_table)
    pos = site_positions(hits, motif_table, tss)
    by = pd.Series(pos).groupby(hits["motif"].astype(str).to_numpy())
    Ls = dict(zip(motif_table.motif, motif_table.length))
    for m in motif_table.itertuples():
        if m.motif not in by.groups:
            continue
        x = np.sort(by.get_group(m.motif).to_numpy())
        n = len(x)
        lo, hi = -tss + Ls[m.motif] / 2, seq_len - tss - Ls[m.motif] / 2    # range a centre can take
        best = (1.0, None, None, 0, 0.0)
        n_tests = 0
        if n >= min_sites:
            count = lambda a, b: np.searchsorted(x, b, side="right") - np.searchsorted(x, a, side="left")  # noqa: E731
            for w in widths:
                centres = np.arange(lo + w / 2, hi - w / 2 + 1e-9, step)
                if len(centres) == 0:
                    continue
                a, b = centres - w / 2, centres + w / 2
                fa, fb = np.maximum(a - flank, lo), np.minimum(b + flank, hi)
                k = count(a, b)
                nf = count(fa, fb)
                frac = w / np.maximum(fb - fa, w)
                p = np.where(nf > 0, stats.binom.sf(k - 1, np.maximum(nf, 1), frac), 1.0)
                n_tests += len(centres)
                i = int(np.argmin(p))
                if p[i] < best[0]:
                    best = (float(p[i]), float(centres[i]), w, int(k[i]), float(nf[i] * frac[i]))
        rows.append({"motif": m.motif, "tf": m.tf, "sites": n, "median_position": float(np.median(x)),
                     "peak": best[1], "window": best[2], "sites_in_window": best[3], "expected": best[4],
                     "enrichment": best[3] / best[4] if best[4] else np.nan,
                     "p_position": min(1.0, best[0] * max(n_tests, 1))})
    df = pd.DataFrame(rows, columns=cols[:-1])
    df["q_position"] = bh(df.p_position)
    return df.sort_values(["p_position", "enrichment"], ascending=[True, False]).reset_index(drop=True)


def position_matrix(hits, motif_table, motif_ids, seq_len, tss, bin_size=10) -> pd.DataFrame:
    """Sites per bin (rows = motifs, columns = bin centres relative to TSS)."""
    edges = np.arange(-tss, seq_len - tss + bin_size, bin_size)
    sub = hits[hits["motif"].astype(str).isin(motif_ids)]
    pos = site_positions(sub, motif_table, tss)
    out = {}
    mids = sub["motif"].astype(str).to_numpy()
    for m in motif_ids:
        out[m] = np.histogram(pos[mids == m], bins=edges)[0]
    return pd.DataFrame(out, index=(edges[:-1] + bin_size / 2)).T


def by_class(hits, motif_table, classes: pd.Series, a: str = "HCP", b: str = "LCP") -> pd.DataFrame:
    """Per motif: % of class-a and class-b promoters with >= 1 site, log2 ratio b/a and Fisher p."""
    cls = classes.to_numpy()
    na, nb = int((cls == a).sum()), int((cls == b).sum())
    rows = []
    has = hits.groupby("motif", observed=False)["seq_idx"].unique() if len(hits) else pd.Series(dtype=object)
    for m in motif_table.itertuples():
        idx = has.get(m.motif, np.array([], dtype=int))
        idx = np.asarray(idx, dtype=int)
        ka = int((cls[idx] == a).sum()) if len(idx) else 0
        kb = int((cls[idx] == b).sum()) if len(idx) else 0
        p = stats.fisher_exact([[ka, na - ka], [kb, nb - kb]])[1] if na and nb else np.nan
        fa, fb = (ka / na if na else np.nan), (kb / nb if nb else np.nan)
        rows.append({"motif": m.motif, "tf": m.tf, f"pct_{a}": 100 * fa, f"pct_{b}": 100 * fb,
                     f"log2_{b}_vs_{a}": np.log2((fb + 1e-3) / (fa + 1e-3)), "p": p})
    df = pd.DataFrame(rows)
    df["q"] = bh(df.p)
    return df.sort_values("p").reset_index(drop=True)


def window_rate(hits, motif_table, motif_id, classes, tss, lo, hi) -> dict:
    """% of promoters of each class with a site of `motif_id` centred in [lo, hi] relative to the TSS."""
    sub = hits[hits["motif"].astype(str) == motif_id]
    pos = site_positions(sub, motif_table, tss)
    idx = np.unique(sub["seq_idx"].to_numpy()[(pos >= lo) & (pos <= hi)])
    cls = classes.to_numpy()
    out = {}
    for c in pd.unique(cls):
        n = int((cls == c).sum())
        out[c] = 100 * int((cls[idx] == c).sum()) / n if n else np.nan
    return out
