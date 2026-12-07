"""Statistics on top of the per-protein table: proteome summaries, proteome comparisons, melting temperatures."""
from __future__ import annotations

import re

import numpy as np
import pandas as pd
from scipy import stats

from . import scales as S

# indices compared across proteomes and against melting temperature, with readable labels
INDICES = {
    "instability": "instability index",
    "aliphatic": "aliphatic index",
    "gravy": "GRAVY",
    "pi": "isoelectric point",
    "ivywrel": "IVYWREL fraction",
    "cvp_bias": "CvP bias (%)",
    "charged": "charged fraction (DEKR)",
    "aromaticity": "aromaticity",
    "disorder_promoting": "disorder-promoting fraction",
    "length": "length",
}
HIGHER_IS_HOTTER = {"aliphatic": "Ikai 1980", "ivywrel": "Zeldovich et al. 2007", "cvp_bias": "Suhre & Claverie 2003",
                    "charged": "Cambillau & Claverie 2000"}


# ------------------------------------------------------------------------------------------ one proteome

def summarize(df: pd.DataFrame) -> dict:
    pi = df.pi.to_numpy()
    h, edges = np.histogram(pi, bins=np.arange(3, 13.01, 0.25))
    centres = (edges[:-1] + edges[1:]) / 2
    acid = centres < 7.4
    return {
        "proteins": int(len(df)),
        "residues": int(df.length.sum()),
        "median_length": float(df.length.median()),
        "median_mw_kda": float(df.mw.median() / 1000),
        "median_pi": float(np.median(pi)),
        "acidic_fraction": float(np.mean(pi < 7)),
        "acidic_mode": float(centres[acid][np.argmax(h[acid])]) if acid.any() else None,
        "basic_mode": float(centres[~acid][np.argmax(h[~acid])]) if (~acid).any() else None,
        "median_instability": float(df.instability.median()),
        "unstable_fraction": float(np.mean(df.instability >= 40)),
        "median_gravy": float(df.gravy.median()),
        "hydrophobic_fraction": float(np.mean(df.gravy > 0)),
        "membrane_fraction": float(np.mean(df.tm_segments > 0)),
        "median_aliphatic": float(df.aliphatic.median()),
        "uv_invisible": int(((df.ext_reduced == 0) & (df.ext_cystines == 0)).sum()),
        "nonstandard_proteins": int((df.nonstandard > 0).sum()),
    }


def index_correlations(df: pd.DataFrame) -> pd.DataFrame:
    cols = [c for c in INDICES if c in df]
    return df[cols].corr(method="spearman").rename(index=INDICES, columns=INDICES)


def instability_drivers(df: pd.DataFrame, comp: pd.DataFrame) -> pd.DataFrame:
    """Spearman correlation of the instability index with each residue's percentage."""
    rows = []
    for a in S.STANDARD:
        r, p = stats.spearmanr(comp[a], df.instability)
        rows.append({"residue": a, "rho": r, "p": p, "median_pct_unstable": comp.loc[~df.stable.to_numpy(), a].median(),
                     "median_pct_stable": comp.loc[df.stable.to_numpy(), a].median()})
    return pd.DataFrame(rows).sort_values("rho", ascending=False, key=abs)


def membrane_vs_soluble(df: pd.DataFrame) -> pd.DataFrame:
    tm = df.tm_segments > 0
    rows = []
    for c in ("gravy", "instability", "aliphatic", "pi"):
        a, b = df.loc[tm, c], df.loc[~tm, c]
        p = stats.mannwhitneyu(a, b).pvalue if len(a) and len(b) else np.nan
        rows.append({"index": INDICES.get(c, c), "membrane (median)": a.median(), "soluble (median)": b.median(),
                     "Mann-Whitney p": p})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------ several proteomes

def per_proteome(tables: dict[str, pd.DataFrame], meta: pd.DataFrame | None) -> pd.DataFrame:
    rows = []
    for key, df in tables.items():
        r = {"proteome": key, "proteins": len(df)}
        for c in INDICES:
            r[c] = df[c].median()
        r["unstable_fraction"] = float(np.mean(df.instability >= 40))
        r["acidic_fraction"] = float(np.mean(df.pi < 7))
        r["membrane_fraction"] = float(np.mean(df.tm_segments > 0))
        rows.append(r)
    out = pd.DataFrame(rows)
    if meta is not None:
        extra = meta[[c for c in meta.columns if c == "key" or c not in out.columns]]
        out = out.merge(extra, left_on="proteome", right_on="key", how="left").drop(columns=["key"])
    return out


def trait_correlations(per: pd.DataFrame, trait: str, exclude: list[str] | None = None) -> pd.DataFrame:
    d = per[~per.proteome.isin(exclude or [])].dropna(subset=[trait])
    rows = []
    for c in list(INDICES) + ["unstable_fraction", "acidic_fraction"]:
        r, p = stats.spearmanr(d[trait], d[c])
        rows.append({"index": INDICES.get(c, c), "column": c, "spearman_rho": r, "p": p, "proteomes": len(d),
                     "expected_up_with_temperature": HIGHER_IS_HOTTER.get(c, "")})
    return pd.DataFrame(rows).sort_values("p")


def composition_by_proteome(comps: dict[str, pd.DataFrame], tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Residue percentages of each proteome (pooled over all residues)."""
    rows = {}
    for key, comp in comps.items():
        w = tables[key].length.to_numpy()[:, None]
        rows[key] = (comp.to_numpy() * w).sum(axis=0) / w.sum()
    return pd.DataFrame(rows, index=list(S.STANDARD)).T


_NOISE = re.compile(r"\b(protein|putative|probable|uncharacterized)\b", re.I)


def shared_families(tables: dict[str, pd.DataFrame], trait: pd.Series, min_proteomes: int = 8) -> pd.DataFrame:
    """Proteins with the same Swiss-Prot name in many proteomes: each index against the trait within a family.

    Returns one row per (family, index) with the Spearman rho across the proteomes that have the family.
    """
    rec = []
    for key, df in tables.items():
        if key not in trait.index or pd.isna(trait[key]):
            continue
        d = df[df.name.astype(str).str.len() > 0]
        d = d[~d.name.str.contains("Uncharacterized", case=False)]
        g = d.groupby("name").first()  # one protein per family and proteome
        for name, row in g.iterrows():
            rec.append({"family": name, "proteome": key, "trait": trait[key], **{c: row[c] for c in INDICES}})
    long = pd.DataFrame(rec)
    if long.empty:
        return long
    counts = long.groupby("family").proteome.nunique()
    keep = counts[counts >= min_proteomes].index
    long = long[long.family.isin(keep)]
    out = []
    for fam, g in long.groupby("family"):
        if g.trait.nunique() < 3:
            continue
        for c in INDICES:
            r = stats.spearmanr(g.trait, g[c])[0]
            out.append({"family": fam, "index": c, "rho": r, "proteomes": g.proteome.nunique()})
    return pd.DataFrame(out)


def family_summary(fam: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for c, g in fam.groupby("index"):
        r = g.rho.dropna()
        pos, n = int((r > 0).sum()), int((r != 0).sum())
        p = stats.binomtest(pos, n).pvalue if n else np.nan
        rows.append({"index": INDICES.get(c, c), "column": c, "families": len(r), "median_rho": r.median(),
                     "families_rising": pos, "sign_test_p": p})
    return pd.DataFrame(rows).sort_values("median_rho", ascending=False)


# ------------------------------------------------------------------------------------------ melting temperature

def _partial_spearman(x, y, z) -> float:
    """Spearman correlation of x and y after removing the (rank-)linear effect of z."""
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    A_ = np.column_stack([np.ones_like(rz), rz])
    ex = rx - A_ @ np.linalg.lstsq(A_, rx, rcond=None)[0]
    ey = ry - A_ @ np.linalg.lstsq(A_, ry, rcond=None)[0]
    return float(np.corrcoef(ex, ey)[0, 1])


def tm_correlations(df: pd.DataFrame, group: str | None = "organism") -> pd.DataFrame:
    rows = []
    # pooling organisms would mix species-level Tm offsets, so with a group column report each organism
    groups = list(df.groupby(group)) if group and group in df else [("all", df)]
    for gname, g in groups:
        for c in INDICES:
            r, p = stats.spearmanr(g[c], g.tm)
            pr = _partial_spearman(g[c], g.tm, g.length) if c != "length" else np.nan
            rows.append({"organism": gname, "index": INDICES[c], "column": c, "proteins": len(g),
                         "spearman_rho": r, "p": p, "rho_given_length": pr})
    return pd.DataFrame(rows)


def residue_tm_correlations(df: pd.DataFrame, comp: pd.DataFrame, group: str | None = "organism") -> pd.DataFrame:
    """Spearman rho between each residue's percentage and Tm, per organism (rows: residues)."""
    groups = list(df.groupby(group)) if group and group in df else [("all", df)]
    out = {}
    for gname, g in groups:
        c = comp.loc[g.index]
        out[gname] = [stats.spearmanr(c[a], g.tm)[0] for a in S.STANDARD]
    return pd.DataFrame(out, index=list(S.STANDARD))


def stable_vs_unstable(df: pd.DataFrame, group: str | None = "organism") -> pd.DataFrame:
    rows = []
    groups = list(df.groupby(group)) if group and group in df else [("all", df)]
    for gname, g in groups:
        st, un = g.loc[g.instability < 40, "tm"], g.loc[g.instability >= 40, "tm"]
        p = stats.mannwhitneyu(st, un).pvalue if len(st) and len(un) else np.nan
        rows.append({"organism": gname, "stable (II < 40)": len(st), "unstable (II >= 40)": len(un),
                     "median Tm stable": st.median(), "median Tm unstable": un.median(),
                     "difference (C)": st.median() - un.median(), "Mann-Whitney p": p})
    return pd.DataFrame(rows)


def tm_model(df: pd.DataFrame, comp: pd.DataFrame, folds: int = 5, seed: int = 0) -> dict:
    """Cross-validated ridge regression of Tm on composition (+ length), against single-index baselines."""
    from sklearn.linear_model import LinearRegression, RidgeCV
    from sklearn.model_selection import KFold, cross_val_predict
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    y = df.tm.to_numpy()
    feats = {"composition": np.column_stack([comp.to_numpy(), np.log10(df.length.to_numpy())])}
    for c in ("instability", "aliphatic", "gravy", "ivywrel", "cvp_bias"):
        feats[c] = df[[c]].to_numpy()
    cv = KFold(folds, shuffle=True, random_state=seed)
    res, pred = {}, None
    for name, X in feats.items():
        model = make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 3, 13)) if name == "composition"
                              else LinearRegression())
        p = cross_val_predict(model, X, y, cv=cv)
        res[name] = {"r2": float(1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)),
                     "spearman": float(stats.spearmanr(p, y)[0])}
        if name == "composition":
            pred = p
    return {"scores": res, "predicted": pred, "proteins": int(len(y))}
