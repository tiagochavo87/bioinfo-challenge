"""Population-level summaries computed from the allele table: spectra, diversity, differentiation, PCA."""
from __future__ import annotations

import itertools
import math

import numpy as np
import pandas as pd

from . import classify as C

AF_LABELS = ["singleton", "doubleton", "rare (<1%)", "1–5%", "5–10%", "10–25%", "25–50%"]


def af_class(ac: pd.Series, an: pd.Series) -> pd.Series:
    """Frequency class of each allele from its minor-allele count: singletons and doubletons by count
    (their frequency depends on the sample size), the rest by minor allele frequency."""
    k = np.minimum(ac, an - ac)
    maf = k / an.where(an > 0)
    cls = pd.Series(np.select([k == 1, k == 2, maf < 0.01, maf < 0.05, maf < 0.10, maf < 0.25],
                              AF_LABELS[:6], AF_LABELS[6]), index=ac.index)
    return cls.where(k > 0)


def summary_counts(alleles: pd.DataFrame, sites: pd.DataFrame) -> dict:
    """Headline counts in the same terms as `bcftools stats` (records, SNVs, indels, Ts/Tv, multiallelic)."""
    if alleles.empty:
        return {"records": int(len(sites)), "alleles": 0}
    by_site = alleles.groupby("site")["type"].agg(set)
    snv_sites = int(by_site.map(lambda s: "SNV" in s).sum())
    indel_sites = int(by_site.map(lambda s: bool(s & C.INDEL_TYPES)).sum())
    ts = int((alleles["tstv"] == "ts").sum())
    tv = int((alleles["tstv"] == "tv").sum())
    multi = sites[sites["n_alt"] > 1]
    multi_snv = int(by_site.loc[by_site.index.isin(multi["site"])].map(lambda s: s == {"SNV"}).sum())
    tc = alleles["type"].value_counts()
    shared_pos = sites.groupby(["chrom", "pos"]).size()
    return {
        "records": int(len(sites)), "alleles": int(len(alleles)),
        "snv_sites": snv_sites, "indel_sites": indel_sites,
        "mnp_alleles": int(tc.get("MNP", 0)), "snv_alleles": int(tc.get("SNV", 0)),
        "insertions": int(tc.get("INS", 0)), "deletions": int(tc.get("DEL", 0)),
        "complex": int(tc.get("COMPLEX", 0)), "sv_alleles": int(tc.get("SV", 0)),
        "star_alleles": int(tc.get("STAR", 0)),
        "multiallelic_sites": int(len(multi)), "multiallelic_snv_sites": multi_snv,
        "positions_with_several_records": int((shared_pos > 1).sum()),
        "ts": ts, "tv": tv, "ts_tv": ts / tv if tv else None,
    }


def tstv_by_filter(alleles: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for flt, a in alleles.groupby("filter"):
        ts, tv = int((a["tstv"] == "ts").sum()), int((a["tstv"] == "tv").sum())
        rows.append({"filter": flt, "alleles": int(len(a)), "snv": ts + tv,
                     "indel": int(a["type"].isin(list(C.INDEL_TYPES)).sum()), "ts": ts, "tv": tv,
                     "ts_tv": ts / tv if tv else math.nan})
    return pd.DataFrame(rows).sort_values("alleles", ascending=False).reset_index(drop=True)


def focus_table(alleles: pd.DataFrame, keys: list[str], groups: list[str]) -> pd.DataFrame:
    """Rows for variants named by rsID or CHROM:POS, with their per-group frequencies."""
    if not keys or alleles.empty:
        return pd.DataFrame()
    want_ids = {k for k in keys if ":" not in k}
    want_pos = {int(k.split(":")[1].replace(",", "")) for k in keys if ":" in k}
    ids = alleles["id"].astype(str)
    hit = ids.apply(lambda s: bool(set(s.split(";")) & want_ids)) | alleles["pos"].isin(want_pos)
    cols = ["chrom", "pos", "id", "ref", "alt", "type", "filter"] + (["AF"] if "AF" in alleles else []) + \
        [f"AF_{g}" for g in groups if f"AF_{g}" in alleles]
    return alleles.loc[hit, cols].reset_index(drop=True)


def spectrum(alleles: pd.DataFrame) -> pd.DataFrame:
    s = alleles.loc[alleles["spectrum"] != "", "spectrum"].value_counts()
    df = pd.DataFrame({"class": C.SPECTRUM_CLASSES})
    df["count"] = [int(s.get(c, 0)) for c in C.SPECTRUM_CLASSES]
    df["fraction"] = df["count"] / max(1, df["count"].sum())
    return df


def substitutions12(alleles: pd.DataFrame) -> pd.DataFrame:
    snv = alleles[alleles["tstv"] != ""]
    ch = snv.apply(lambda r: "".join(C.snv_change(r["ref"], r["alt"]) or ("", "")), axis=1) if len(snv) else []
    vc = pd.Series(list(ch)).value_counts() if len(snv) else pd.Series(dtype=int)
    rows = []
    for r in "ACGT":
        for a in "ACGT":
            if r != a:
                rows.append({"ref": r, "alt": a, "count": int(vc.get(r + a, 0)),
                             "kind": "ts" if C.is_transition(r, a) else "tv"})
    return pd.DataFrame(rows)


def contexts96(alleles: pd.DataFrame) -> pd.DataFrame | None:
    if "context" not in alleles or not (alleles["context"].str.contains(r"\[", regex=True)).any():
        return None
    vc = alleles.loc[alleles["context"].str.contains(r"\[", regex=True), "context"].value_counts()
    ch = C.context_channels()
    return pd.DataFrame({"channel": ch, "class": [c[2:5] for c in ch], "count": [int(vc.get(c, 0)) for c in ch]})


def indel_lengths(alleles: pd.DataFrame, cap: int = 20) -> pd.DataFrame:
    ind = alleles[alleles["type"].isin(["INS", "DEL"])]
    L = ind["indel_len"].clip(-cap, cap)
    vc = L.value_counts().sort_index()
    out = pd.DataFrame({"length": vc.index.astype(int), "count": vc.values.astype(int)})
    out["frameshift"] = out["length"] % 3 != 0
    return out


def af_spectrum(alleles: pd.DataFrame, groups: list[str]) -> pd.DataFrame:
    """Alleles per frequency class, overall and per group (only alleles segregating in that group)."""
    out = []
    cols = [("ALL", "AF", "AC")] + [(g, f"AF_{g}", f"AC_{g}") for g in groups]
    for g, afc, acc in cols:
        if afc not in alleles:
            continue
        anc = "AN" if g == "ALL" else f"AN_{g}"
        seg = alleles[acc] > 0
        cls = af_class(alleles.loc[seg, acc], alleles.loc[seg, anc])
        vc = cls.value_counts().reindex(AF_LABELS, fill_value=0)
        out.append({"group": g, **{k: int(v) for k, v in vc.items()}, "segregating": int(seg.sum())})
    return pd.DataFrame(out)


def sfs(alleles: pd.DataFrame, group: str = "ALL", folded: bool = True, max_bins: int = 40) -> pd.DataFrame:
    acc, anc = ("AC", "AN") if group == "ALL" else (f"AC_{group}", f"AN_{group}")
    a = alleles[(alleles[acc] > 0) & (alleles["type"] == "SNV") & ~alleles["multiallelic"]]
    if a.empty:
        return pd.DataFrame(columns=["count_class", "alleles"])
    ac, an = a[acc].astype(int), a[anc].astype(int)
    k = np.minimum(ac, an - ac) if folded else ac
    vc = pd.Series(k).value_counts().sort_index()
    vc = vc[vc.index > 0]
    head = vc[vc.index <= max_bins]
    tail = int(vc[vc.index > max_bins].sum())
    df = pd.DataFrame({"count_class": head.index.astype(str), "alleles": head.values.astype(int)})
    if tail:
        df.loc[len(df)] = [f">{max_bins}", tail]
    return df


# ----------------------------------------------------------------------------------------------- groups


def _biallelic_snv(alleles: pd.DataFrame) -> pd.DataFrame:
    return alleles[(alleles["type"] == "SNV") & ~alleles["multiallelic"]]


def group_summary(alleles: pd.DataFrame, groups: list[str], sample_stats: pd.DataFrame,
                  length_bp: int) -> pd.DataFrame:
    rows = []
    present = {g: alleles[f"AC_{g}"] > 0 for g in groups}
    for g in groups:
        ac, an = alleles[f"AC_{g}"], alleles[f"AN_{g}"]
        seg = (ac > 0) & (ac < an)
        others = [present[h] for h in groups if h != g]
        private = present[g] & ~np.logical_or.reduce(others) if others else present[g]
        snv = _biallelic_snv(alleles)
        p = snv[f"AF_{g}"]
        n = snv[f"AN_{g}"]
        pi_site = (2 * p * (1 - p) * n / (n - 1)).where(n > 1, 0).fillna(0)
        ts = ((alleles["tstv"] == "ts") & seg).sum()
        tv = ((alleles["tstv"] == "tv") & seg).sum()
        ss = sample_stats[sample_stats["group"] == g]
        rows.append({
            "group": g, "samples": int(len(ss)) if len(sample_stats) else None, "segregating_alleles": int(seg.sum()),
            "private_alleles": int(private.sum()), "singletons": int((ac == 1).sum()),
            "common_alleles_5pct": int(((alleles[f"AF_{g}"] >= 0.05) & (alleles[f"AF_{g}"] <= 0.95)).sum()),
            "ts_tv": ts / tv if tv else math.nan,
            "pi_per_kb": float(pi_site.sum() / length_bp * 1000) if length_bp else math.nan,
            "mean_het_per_sample": float(ss["het"].mean()) if "het" in ss and len(ss) else math.nan,
            "mean_nonref_sites": float(ss["nonref_sites"].mean()) if "nonref_sites" in ss and len(ss) else math.nan,
            "median_F": float(ss["F_inbreeding"].median()) if "F_inbreeding" in ss and len(ss) else math.nan,
        })
    return pd.DataFrame(rows)


def hudson_fst(p1, n1, p2, n2):
    """Per-site numerator and denominator of Hudson's Fst (Bhatia et al. 2013, eq. 10)."""
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
    den = p1 * (1 - p2) + p2 * (1 - p1)
    return num, den


def pairwise_fst(alleles: pd.DataFrame, groups: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Ratio-of-averages Hudson Fst for every pair of groups over biallelic SNVs, as a matrix and a long table."""
    snv = _biallelic_snv(alleles)
    mat = pd.DataFrame(0.0, index=groups, columns=groups)
    rows = []
    for a, b in itertools.combinations(groups, 2):
        p1, n1, p2, n2 = snv[f"AF_{a}"], snv[f"AN_{a}"], snv[f"AF_{b}"], snv[f"AN_{b}"]
        ok = (n1 > 1) & (n2 > 1) & ((p1 + p2) > 0) & ((p1 + p2) < 2)
        num, den = hudson_fst(p1[ok], n1[ok], p2[ok], n2[ok])
        fst = float(num.sum() / den.sum()) if den.sum() > 0 else math.nan
        mat.loc[a, b] = mat.loc[b, a] = fst
        rows.append({"group_1": a, "group_2": b, "fst_hudson": fst, "sites": int(ok.sum())})
    return mat, pd.DataFrame(rows)


def top_differentiated(alleles: pd.DataFrame, groups: list[str], top: int = 25) -> pd.DataFrame:
    """Alleles with the largest frequency gap between any two groups (biallelic SNVs and indels)."""
    if len(groups) < 2 or alleles.empty:
        return pd.DataFrame()
    a = alleles[~alleles["multiallelic"]].copy()
    afs = a[[f"AF_{g}" for g in groups]]
    a["max_af_group"] = afs.idxmax(axis=1).str[3:]
    a["min_af_group"] = afs.idxmin(axis=1).str[3:]
    a["delta_af"] = afs.max(axis=1) - afs.min(axis=1)
    a = a.sort_values("delta_af", ascending=False).head(top)
    cols = ["chrom", "pos", "id", "ref", "alt", "type", "AF"] + [f"AF_{g}" for g in groups] + \
        ["max_af_group", "min_af_group", "delta_af"]
    return a[cols].reset_index(drop=True)


def private_shared(alleles: pd.DataFrame, groups: list[str]) -> pd.DataFrame:
    """How many groups carry each allele: 1 = private to one group, len(groups) = shared by all."""
    if len(groups) < 2:
        return pd.DataFrame()
    pres = np.column_stack([alleles[f"AC_{g}"] > 0 for g in groups])
    k = pres.sum(axis=1)
    vc = pd.Series(k[k > 0]).value_counts().sort_index()
    return pd.DataFrame({"groups_carrying": vc.index.astype(int), "alleles": vc.values.astype(int)})


# ----------------------------------------------------------------------------------------------- windows


def tajima_d(pi: float, S: int, n: int) -> float:
    if S == 0 or n < 4:
        return math.nan
    a1 = sum(1 / i for i in range(1, n))
    a2 = sum(1 / i ** 2 for i in range(1, n))
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n ** 2 + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
    e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2)
    return (pi - S / a1) / math.sqrt(e1 * S + e2 * S * (S - 1))


def windows(alleles: pd.DataFrame, groups: list[str], size: int, start: int | None = None,
            end: int | None = None) -> pd.DataFrame:
    """Per-window counts by type, Ts/Tv, and per-group nucleotide diversity π (per kb) and Tajima's D."""
    if alleles.empty:
        return pd.DataFrame()
    out = []
    for chrom, a in alleles.groupby("chrom", sort=False):
        lo = start if start is not None else int(a["pos"].min())
        lo = (lo - 1) // size * size + 1
        hi = end if end is not None else int(a["pos"].max())
        w_id = (a["pos"] - lo) // size
        snv = (a["type"] == "SNV") & ~a["multiallelic"]
        for w in range(int((hi - lo) // size) + 1):
            sel = w_id == w
            b = a[sel]
            r = {"chrom": chrom, "start": lo + w * size, "end": lo + (w + 1) * size - 1,
                 "variants": int(len(b)), "snv": int((b["type"] == "SNV").sum()),
                 "indel": int(b["type"].isin(list(C.INDEL_TYPES)).sum()),
                 "ts": int((b["tstv"] == "ts").sum()), "tv": int((b["tstv"] == "tv").sum())}
            r["ts_tv"] = r["ts"] / r["tv"] if r["tv"] else math.nan
            bs = a[sel & snv]
            for g in groups:
                if f"AF_{g}" not in bs:
                    continue
                p, n = bs[f"AF_{g}"], bs[f"AN_{g}"]
                seg = (p > 0) & (p < 1)
                pi = float((2 * p * (1 - p) * n / (n - 1)).where(n > 1, 0)[seg].sum())
                n_med = int(n[seg].median()) if seg.any() else 0
                r[f"pi_per_kb_{g}"] = pi / size * 1000
                r[f"tajima_d_{g}"] = tajima_d(pi, int(seg.sum()), n_med)
            out.append(r)
    return pd.DataFrame(out)


# ----------------------------------------------------------------------------------------------- PCA


def pca(matrix: np.ndarray, samples: list[str], groups: list[str], k: int = 4) -> tuple[pd.DataFrame, list[float]]:
    """Patterson-style PCA: centre each SNV, scale by sqrt(p(1-p)), SVD. Missing dosages set to the mean."""
    X = matrix.astype(np.float64)
    X[X < 0] = np.nan
    mu = np.nanmean(X, axis=1, keepdims=True)
    X = np.where(np.isnan(X), mu, X)
    p = mu / 2
    sd = np.sqrt(p * (1 - p))
    sd[sd == 0] = 1
    Z = (X - mu) / sd                       # sites x samples
    U, s, Vt = np.linalg.svd(Z.T, full_matrices=False)
    k = min(k, len(s))
    var = (s ** 2) / (s ** 2).sum()
    pcs = U[:, :k] * s[:k]
    df = pd.DataFrame(pcs, columns=[f"PC{i + 1}" for i in range(k)])
    df.insert(0, "group", groups)
    df.insert(0, "sample", samples)
    return df, [float(v) for v in var[:k]]
