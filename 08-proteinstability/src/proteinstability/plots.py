"""Figures for the proteome, comparison, melting-temperature and single-protein reports."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm  # noqa: E402

from . import scales as S  # noqa: E402
from .analysis import INDICES  # noqa: E402

# palette shared with the other tools of the toolbox
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#8b6fd6", "#6b7280", "#0e7490"]
INK, MUTED, GRID, NEUTRAL = "#1f2937", "#6b7280", "#e5e7eb", "#cbd5e1"
STABLE, UNSTABLE = "#2a9d8f", "#e4572e"
TEMP = LinearSegmentedColormap.from_list("temp", ["#2b6cb0", "#7fb3e6", "#f2c14e", "#f47230", "#b2182b"])
DIVERGING = LinearSegmentedColormap.from_list("div", ["#2b6cb0", "#ffffff", "#c0392b"])
SEQUENTIAL = LinearSegmentedColormap.from_list("seq", ["#ffffff", "#c7e9f1", "#2a9d8f", "#0b3d3a"])
RESIDUE_CLASS = {**{a: "#f2a600" for a in "AVILMFWC"}, **{a: "#e4572e" for a in "DE"}, **{a: "#257de0" for a in "KRH"},
                 **{a: "#00b894" for a in "STNQY"}, **{a: "#8b6fd6" for a in "GP"}}

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.titleweight": "bold",
                     "axes.titlesize": 12, "axes.spines.top": False, "axes.spines.right": False})


def _save(fig, path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def _fmt_p(p: float) -> str:
    if p is None or not np.isfinite(p):
        return "p = –"
    return "p < 1e-300" if p == 0 else (f"p = {p:.1e}" if p < 1e-3 else f"p = {p:.3f}")


# ---------------------------------------------------------------------------------------------- one proteome

def virtual_gel(df: pd.DataFrame, path: Path, title: str = "") -> Path:
    """Theoretical 2-D gel: pI on x, molecular weight (log) on y, coloured by the instability index."""
    fig, ax = plt.subplots(figsize=(10, 6.2))
    d = df[(df.mw > 3000)]
    order = np.argsort(np.abs(d.instability.to_numpy() - 40))
    d = d.iloc[order]
    sc = ax.scatter(d.pi, d.mw / 1000, c=d.instability, cmap=LinearSegmentedColormap.from_list(
        "ii", [STABLE, "#f1f5f4", UNSTABLE]), norm=TwoSlopeNorm(40, 0, 80), s=5 if len(d) > 5000 else 10,
        alpha=0.75, lw=0, rasterized=True)
    ax.set_yscale("log")
    ax.set_ylim(3, min(d.mw.max() / 1000 * 1.3, 4000))
    ticks = [t for t in (3, 10, 30, 100, 300, 1000, 3000) if t < d.mw.max() / 1000 * 1.3]
    ax.set_yticks(ticks, [str(t) for t in ticks])
    ax.minorticks_off()
    ax.set_xlim(2.5, 13.5)
    ax.set_xlabel("theoretical isoelectric point")
    ax.set_ylabel("molecular weight (kDa, log scale)")
    ax.axvline(7, color=MUTED, lw=0.8, ls=":")
    for kda in ticks:
        ax.axhline(kda, color=GRID, lw=0.6, zorder=0)
    cb = fig.colorbar(sc, ax=ax, pad=0.01, extend="max")
    cb.set_label("instability index (≥ 40: predicted unstable)")
    ax.set_title(title or "Theoretical 2-D gel of the proteome")
    return _save(fig, path)


def distributions(df: pd.DataFrame, path: Path, title: str = "") -> Path:
    fig, axs = plt.subplots(2, 2, figsize=(12, 7.4))
    specs = [("pi", np.arange(2.5, 13.6, 0.2), 7.0, "isoelectric point"),
             ("instability", np.arange(-10, 111, 2.5), 40, "instability index"),
             ("gravy", np.arange(-2.5, 1.81, 0.05), 0, "GRAVY (Kyte-Doolittle)"),
             ("aliphatic", np.arange(0, 181, 3), None, "aliphatic index")]
    for ax, (c, bins, cut, lab) in zip(axs.ravel(), specs):
        v = df[c].clip(bins[0], bins[-1] - 1e-9)
        if c == "instability":
            ax.hist(v[v < 40], bins=bins, color=STABLE, label=f"stable  {np.mean(df[c] < 40):.0%}")
            ax.hist(v[v >= 40], bins=bins, color=UNSTABLE, label=f"unstable  {np.mean(df[c] >= 40):.0%}")
            ax.legend(frameon=False)
        else:
            ax.hist(v, bins=bins, color=SERIES[0] if c != "gravy" else SERIES[6], alpha=0.9)
        if cut is not None:
            ax.axvline(cut, color=INK, lw=0.9, ls="--")
        ax.axvline(df[c].median(), color=SERIES[1], lw=1.4)
        ax.text(0.98, 0.95, f"median {df[c].median():.3g}", transform=ax.transAxes, ha="right", va="top",
                color=SERIES[1], fontsize=9)
        ax.set_xlabel(lab)
        ax.set_ylabel("proteins")
    if "pi" in df:
        axs[0, 0].set_title("Acidic and basic proteins form two peaks")
    axs[0, 1].set_title("Guruprasad's 40 cut-off")
    axs[1, 0].set_title("Hydropathy")
    axs[1, 1].set_title("Relative volume of aliphatic side chains")
    if title:
        fig.suptitle(title, fontweight="bold", y=1.01)
    fig.tight_layout()
    return _save(fig, path)


def instability_drivers(drv: pd.DataFrame, path: Path, title: str = "") -> Path:
    d = drv.sort_values("rho")
    fig, ax = plt.subplots(figsize=(10, 4.2))
    ax.bar(d.residue, d.rho, color=[RESIDUE_CLASS[a] for a in d.residue])
    ax.axhline(0, color=INK, lw=0.8)
    ax.set_ylabel("Spearman ρ with the instability index")
    ax.set_xlabel("residue (percentage in each protein)")
    ax.set_title(title or "Which residues push a protein over the line")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=c, label=lab) for c, lab in
                       [("#f2a600", "hydrophobic"), ("#e4572e", "acidic"), ("#257de0", "basic"),
                        ("#00b894", "polar"), ("#8b6fd6", "Gly / Pro")]], frameon=False, ncol=5, fontsize=8,
              loc="upper left")
    return _save(fig, path)


def index_heatmap(corr: pd.DataFrame, path: Path, title: str = "") -> Path:
    fig, ax = plt.subplots(figsize=(8.2, 6.8))
    im = ax.imshow(corr.to_numpy(), cmap=DIVERGING, vmin=-1, vmax=1)
    ax.set_xticks(range(len(corr)), corr.columns, rotation=40, ha="right")
    ax.set_yticks(range(len(corr)), corr.index)
    for i in range(len(corr)):
        for j in range(len(corr)):
            v = corr.iat[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7.5, color="white" if abs(v) > 0.6 else INK)
    fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="Spearman ρ across proteins")
    ax.set_title(title or "How the indices relate to each other")
    ax.spines[:].set_visible(False)
    return _save(fig, path)


def composition_bars(pct: pd.Series, path: Path, title: str = "", reference: pd.Series | None = None) -> Path:
    fig, ax = plt.subplots(figsize=(10, 3.8))
    x = np.arange(len(pct))
    ax.bar(x, pct.to_numpy(), color=[RESIDUE_CLASS[a] for a in pct.index], width=0.75)
    if reference is not None:
        ax.scatter(x, reference.reindex(pct.index), marker="_", s=260, color=INK, lw=2, label=reference.name, zorder=3)
        ax.legend(frameon=False)
    ax.set_xticks(x, pct.index)
    ax.set_ylabel("% of residues")
    ax.set_title(title or "Amino acid composition")
    return _save(fig, path)


# ---------------------------------------------------------------------------------------------- several proteomes

def _order(per: pd.DataFrame, trait: str | None) -> list[str]:
    if trait and trait in per:
        return per.sort_values([trait, "proteome"]).proteome.tolist()
    return per.proteome.tolist()


def _colors(per: pd.DataFrame, trait: str | None):
    if trait and trait in per and per[trait].notna().any():
        norm = Normalize(per[trait].min(), per[trait].max())
        return {k: TEMP(norm(v)) if pd.notna(v) else NEUTRAL for k, v in zip(per.proteome, per[trait])}, norm
    return {k: SERIES[i % len(SERIES)] for i, k in enumerate(per.proteome)}, None


def _label(per: pd.DataFrame, k: str, trait: str | None) -> str:
    row = per.set_index("proteome").loc[k]
    name = row.get("organism", k) if "organism" in per else k
    short = " ".join(str(name).split()[:2]) if isinstance(name, str) else k
    if trait and trait in per and pd.notna(row[trait]):
        return f"{short} ({row[trait]:g})"
    return short


def indices_by_proteome(tables: dict[str, pd.DataFrame], per: pd.DataFrame, path: Path, trait: str | None,
                        cols=("ivywrel", "cvp_bias", "charged", "aliphatic", "instability", "pi")) -> Path:
    order = _order(per, trait)
    colors, _ = _colors(per, trait)
    fig, axs = plt.subplots(len(cols), 1, figsize=(12, 2.05 * len(cols)), sharex=True)
    for ax, c in zip(axs, cols):
        data = [tables[k][c].dropna().to_numpy() for k in order]
        bp = ax.boxplot(data, showfliers=False, widths=0.62, patch_artist=True, medianprops={"color": INK})
        for patch, k in zip(bp["boxes"], order):
            patch.set_facecolor(colors[k])
            patch.set_edgecolor("white")
        ax.set_ylabel(INDICES[c], fontsize=9)
        if c == "instability":
            ax.axhline(40, color=INK, ls="--", lw=0.8)
        if c == "pi":
            ax.axhline(7, color=INK, ls=":", lw=0.8)
    axs[-1].set_xticks(range(1, len(order) + 1), [_label(per, k, trait) for k in order], rotation=35, ha="right",
                       fontsize=8.5)
    axs[0].set_title("Per-protein distributions, proteomes ordered by " + (trait.replace("ogt_c", "growth temperature (°C)") if trait else "input order"))
    fig.tight_layout()
    return _save(fig, path)


def trait_trends(per: pd.DataFrame, cor: pd.DataFrame, path: Path, trait: str,
                 cols=("charged", "cvp_bias", "ivywrel", "aliphatic", "instability", "unstable_fraction")) -> Path:
    colors, _ = _colors(per, trait)
    fig, axs = plt.subplots(2, 3, figsize=(13.5, 7.6))
    cr = cor.set_index("column")
    for ax, c in zip(axs.ravel(), cols):
        for _, r in per.iterrows():
            ax.scatter(r[trait], r[c], s=70, color=colors[r.proteome], edgecolor="white", lw=0.8, zorder=3)
            ax.annotate(_label(per, r.proteome, None).split()[0][0] + ". " + _label(per, r.proteome, None).split()[-1][:5]
                        if " " in _label(per, r.proteome, None) else r.proteome, (r[trait], r[c]), fontsize=6.5,
                        color=MUTED, xytext=(4, 3), textcoords="offset points")
        if c in cr.index:
            ax.set_title(f"{INDICES.get(c, c.replace('_', ' '))}\nρ = {cr.loc[c, 'spearman_rho']:.2f}, "
                         f"{_fmt_p(cr.loc[c, 'p'])}", fontsize=10.5)
        ax.set_xlabel(trait.replace("_", " ").replace("ogt c", "optimal growth temperature (°C)"))
        ax.set_ylabel("proteome median" if c != "unstable_fraction" else "share with II ≥ 40")
    fig.suptitle("Proteome medians against " + trait.replace("ogt_c", "growth temperature"), fontweight="bold")
    fig.tight_layout()
    return _save(fig, path)


def family_rhos(fam: pd.DataFrame, summ: pd.DataFrame, path: Path) -> Path:
    order = summ.column.tolist()[::-1]
    fig, ax = plt.subplots(figsize=(11, 0.62 * len(order) + 1.6))
    rng = np.random.default_rng(0)
    for i, c in enumerate(order):
        r = fam.loc[fam["index"] == c, "rho"].dropna().to_numpy()
        y = i + rng.uniform(-0.22, 0.22, len(r))
        ax.scatter(r, y, s=9, alpha=0.55, lw=0, color=np.where(r > 0, "#c0392b", "#2b6cb0"))
        ax.plot([np.median(r)] * 2, [i - 0.32, i + 0.32], color=INK, lw=2.2)
        s = summ.set_index("column").loc[c]
        ax.text(1.04, i, f"{int(s.families_rising)}/{int(s.families)} rise · {_fmt_p(s.sign_test_p)}",
                va="center", fontsize=8.5, color=INK, transform=ax.get_yaxis_transform())
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_yticks(range(len(order)), [INDICES.get(c, c) for c in order])
    ax.set_xlim(-1.05, 1.05)
    ax.set_xlabel("Spearman ρ with growth temperature, within one protein family")
    ax.set_title("Same protein, hotter host: each dot is one family found in ≥ 8 proteomes")
    return _save(fig, path)


def composition_heatmap(comp: pd.DataFrame, per: pd.DataFrame, path: Path, trait: str | None) -> Path:
    order = _order(per, trait)
    c = comp.loc[order]
    z = (c - c.mean()) / c.std(ddof=0)
    from scipy import stats
    rho = pd.Series({a: stats.spearmanr(per.set_index("proteome").loc[order, trait], c[a])[0] for a in c.columns}) \
        if trait else None
    cols = rho.sort_values().index.tolist() if rho is not None else list(c.columns)
    fig, ax = plt.subplots(figsize=(12, 0.36 * len(order) + 2.2))
    im = ax.imshow(z[cols].to_numpy(), cmap=DIVERGING, vmin=-2.5, vmax=2.5, aspect="auto")
    ax.set_xticks(range(len(cols)), [f"{a}\n{rho[a]:+.2f}" if rho is not None else a for a in cols], fontsize=8.5)
    ax.set_yticks(range(len(order)), [_label(per, k, trait) for k in order], fontsize=8.5)
    for j, a in enumerate(cols):
        for i, k in enumerate(order):
            ax.text(j, i, f"{c.loc[k, a]:.1f}", ha="center", va="center", fontsize=6.3,
                    color="white" if abs(z.loc[k, a]) > 1.6 else INK)
    fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01, label="z-score across proteomes")
    ax.set_title("Residue % per proteome (columns sorted by ρ with " + (trait or "") + ", shown under each letter)")
    ax.spines[:].set_visible(False)
    return _save(fig, path)


def pi_ridges(tables: dict[str, pd.DataFrame], per: pd.DataFrame, path: Path, trait: str | None) -> Path:
    order = _order(per, trait)[::-1]
    colors, _ = _colors(per, trait)
    grid = np.linspace(2.5, 13.5, 400)
    fig, ax = plt.subplots(figsize=(10, 0.55 * len(order) + 1.6))
    from scipy.stats import gaussian_kde
    for i, k in enumerate(order):
        v = tables[k].pi.to_numpy()
        dens = gaussian_kde(v, bw_method=0.08)(grid)
        dens = dens / dens.max() * 0.95
        ax.fill_between(grid, i, i + dens, color=colors[k], alpha=0.85, lw=0)
        ax.plot(grid, i + dens, color="white", lw=0.8)
        ax.text(2.45, i + 0.15, _label(per, k, trait), ha="right", fontsize=8.5, color=INK)
    ax.axvline(7, color=INK, lw=0.8, ls=":")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(2.5, 13.5)
    ax.set_xlabel("theoretical isoelectric point")
    ax.set_title("pI landscape of each proteome")
    return _save(fig, path)


# ---------------------------------------------------------------------------------------------- melting temperature

BINS = [-np.inf, 20, 30, 40, 50, 60, np.inf]
BIN_LABELS = ["< 20", "20-30", "30-40", "40-50", "50-60", "≥ 60"]


def tm_by_instability(df: pd.DataFrame, sv: pd.DataFrame, path: Path) -> Path:
    groups = list(df.groupby("organism")) if "organism" in df else [("all", df)]
    fig, axs = plt.subplots(1, len(groups), figsize=(4.1 * len(groups), 4.6), sharey=True, squeeze=False)
    svi = sv.set_index("organism")
    for ax, (name, g) in zip(axs[0], groups):
        b = pd.cut(g.instability, BINS, labels=BIN_LABELS)
        data = [g.tm[b == lab].to_numpy() for lab in BIN_LABELS]
        bp = ax.boxplot(data, showfliers=False, widths=0.6, patch_artist=True, medianprops={"color": INK})
        for patch, lab in zip(bp["boxes"], BIN_LABELS):
            patch.set_facecolor(STABLE if lab in BIN_LABELS[:3] else UNSTABLE)
            patch.set_alpha(0.85)
            patch.set_edgecolor("white")
        for j, d in enumerate(data):
            ax.text(j + 1, 0.01, f"{len(d)}", transform=ax.get_xaxis_transform(), ha="center", fontsize=7,
                    color=MUTED)
        ax.set_xticks(range(1, 7), BIN_LABELS, rotation=30, fontsize=8)
        ax.set_xlabel("instability index")
        s = svi.loc[name] if name in svi.index else None
        sub = f"\nstable − unstable: {s['difference (C)']:+.1f} °C" if s is not None else ""
        ax.set_title(f"{name}  (n = {len(g):,}){sub}", fontsize=10.5)
    axs[0, 0].set_ylabel("measured melting temperature (°C)")
    fig.suptitle("Do proteins called unstable melt earlier?", fontweight="bold", y=1.03)
    fig.tight_layout()
    return _save(fig, path)


def tm_correlation_heatmap(cor: pd.DataFrame, path: Path) -> Path:
    m = cor.pivot(index="index", columns="organism", values="spearman_rho")
    m = m.reindex(m.abs().max(axis=1).sort_values(ascending=False).index)
    fig, ax = plt.subplots(figsize=(1.3 * m.shape[1] + 3.5, 0.45 * len(m) + 1.4))
    im = ax.imshow(m.to_numpy(), cmap=DIVERGING, vmin=-0.5, vmax=0.5, aspect="auto")
    ax.set_xticks(range(m.shape[1]), m.columns)
    ax.set_yticks(range(len(m)), m.index)
    for i in range(len(m)):
        for j in range(m.shape[1]):
            ax.text(j, i, f"{m.iat[i, j]:+.2f}", ha="center", va="center", fontsize=8.5)
    fig.colorbar(im, ax=ax, fraction=0.05, pad=0.02, label="Spearman ρ with Tm")
    ax.set_title("Sequence indices against measured melting temperature")
    ax.spines[:].set_visible(False)
    return _save(fig, path)


def tm_prediction(df: pd.DataFrame, models: dict, path: Path) -> Path:
    orgs = list(models)
    fig, axs = plt.subplots(1, len(orgs) + 1, figsize=(3.9 * (len(orgs) + 1), 4.2), squeeze=False)
    for ax, org in zip(axs[0], orgs):
        g = df[df.organism == org] if "organism" in df else df
        p = models[org]["predicted"]
        ax.hexbin(g.tm, p, gridsize=35, cmap=SEQUENTIAL, mincnt=1, linewidths=0)
        lo, hi = g.tm.min(), g.tm.max()
        ax.plot([lo, hi], [lo, hi], color=MUTED, lw=0.8, ls="--")
        sc = models[org]["scores"]["composition"]
        ax.set_title(f"{org}: R² = {sc['r2']:.2f}, ρ = {sc['spearman']:.2f}", fontsize=10.5)
        ax.set_xlabel("measured Tm (°C)")
        ax.set_ylabel("predicted from composition (5-fold CV)")
    ax = axs[0, -1]
    feats = ["composition", "instability", "aliphatic", "gravy", "ivywrel", "cvp_bias"]
    w = 0.8 / len(orgs)
    for i, org in enumerate(orgs):
        r2 = [max(models[org]["scores"][f]["r2"], 0) for f in feats]
        ax.bar(np.arange(len(feats)) + i * w - 0.4 + w / 2, r2, width=w, color=SERIES[i % len(SERIES)], label=org)
    ax.set_xticks(range(len(feats)), ["20 residues\n+ length", "II", "aliphatic", "GRAVY", "IVYWREL", "CvP"],
                  fontsize=8)
    ax.set_ylabel("cross-validated R²")
    ax.legend(frameon=False, fontsize=8)
    ax.set_title("What each predictor explains", fontsize=10.5)
    fig.tight_layout()
    return _save(fig, path)


def residue_tm_heatmap(m: pd.DataFrame, path: Path) -> Path:
    m = m.reindex(m.mean(axis=1).sort_values().index)
    fig, ax = plt.subplots(figsize=(12, 0.5 * m.shape[1] + 1.6))
    im = ax.imshow(m.T.to_numpy(), cmap=DIVERGING, vmin=-0.3, vmax=0.3, aspect="auto")
    ax.set_xticks(range(len(m)), m.index)
    ax.set_yticks(range(m.shape[1]), m.columns)
    for i in range(m.shape[1]):
        for j in range(len(m)):
            ax.text(j, i, f"{m.iat[j, i]:+.2f}", ha="center", va="center", fontsize=6.8)
    fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01, label="Spearman ρ with Tm")
    ax.set_title("Residues that go with heat-resistant (red) or heat-sensitive (blue) proteins")
    ax.spines[:].set_visible(False)
    return _save(fig, path)


# ---------------------------------------------------------------------------------------------- one protein

def protein_card(seq: str, row: pd.Series, prof: dict, titration: tuple, path: Path, title: str) -> Path:
    fig = plt.figure(figsize=(13, 8.4))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.15, 1, 1], hspace=0.55, wspace=0.32)
    x = np.arange(1, len(seq) + 1)
    ax = fig.add_subplot(gs[0, :])
    ax.axhline(0, color=GRID, lw=0.8)
    ax.axhline(1.6, color=MUTED, lw=0.8, ls=":")
    ax.plot(x, prof["kd9"], color=SERIES[0], lw=1.0, label="Kyte-Doolittle, window 9")
    ax.plot(x, prof["kd19"], color=SERIES[6], lw=1.6, label="window 19 (membrane criterion > 1.6)")
    for a, b in prof["tm"]:
        ax.axvspan(a, b, color="#f2a600", alpha=0.25, lw=0)
    ax.set_xlim(1, len(seq))
    ax.set_ylabel("hydropathy")
    ax.legend(frameon=False, fontsize=8, ncol=2, loc="upper right")
    ax.set_title(f"Hydropathy profile · {len(prof['tm'])} hydrophobic segment(s) shaded")
    ax2 = fig.add_subplot(gs[1, :], sharex=ax)
    li = prof["instability"]
    ax2.fill_between(x, 40, np.where(li > 40, li, 40), color=UNSTABLE, alpha=0.35, lw=0)
    ax2.fill_between(x, np.where(li < 40, li, 40), 40, color=STABLE, alpha=0.35, lw=0)
    ax2.plot(x, li, color=INK, lw=0.9)
    ax2.axhline(40, color=INK, ls="--", lw=0.8)
    ax2.set_ylabel(f"local II\n(window {prof['ii_window']})")
    ax2.set_xlabel("residue")
    ax2.set_title(f"Where the instability comes from · whole protein II = {row.instability:.2f}")
    ax3 = fig.add_subplot(gs[2, 0])
    ph, q = titration
    ax3.plot(ph, q, color=SERIES[0], lw=1.8)
    ax3.axhline(0, color=GRID, lw=0.8)
    ax3.axvline(row.pi, color=SERIES[1], lw=1.2, ls="--")
    ax3.text(row.pi, ax3.get_ylim()[1] * 0.8, f" pI {row.pi:.2f}", color=SERIES[1], fontsize=9)
    ax3.set_xlabel("pH")
    ax3.set_ylabel("net charge")
    ax3.set_title("Titration curve")
    ax4 = fig.add_subplot(gs[2, 1:])
    comp = pd.Series({a: 100 * seq.count(a) / len(seq) for a in S.STANDARD})
    ax4.bar(comp.index, comp.to_numpy(), color=[RESIDUE_CLASS[a] for a in comp.index])
    ax4.set_ylabel("% of residues")
    ax4.set_title("Composition")
    fig.suptitle(title, fontweight="bold", y=0.98)
    return _save(fig, path)
