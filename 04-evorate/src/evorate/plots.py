"""Figures: ω per gene, dN vs dS, ω by functional class, method comparison, heat map, sliding windows."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402

# same palette as the other tools of the toolbox (fixed categorical order)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#8b6fd6", "#6b7280", "#0e7490"]
INK, MUTED, GRID, NEUTRAL = "#1f2937", "#6b7280", "#e5e7eb", "#cbd5e1"
SEL_COLORS = {"purifying": "#257de0", "not significant": "#9ca3af", "positive": "#e4572e",
              "too few synonymous changes": "#f2a600", "identical": "#d1d5db"}
OMEGA_CMAP = LinearSegmentedColormap.from_list(
    "omega", ["#0e3d7e", "#2370cd", "#6aabf1", "#cce3fd", "#fff7ec", "#fdbb84", "#ef6548", "#b30000"])
W_MIN = 1e-3

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.titleweight": "bold",
                     "axes.titlesize": 12, "axes.spines.top": False, "axes.spines.right": False})


def _save(fig, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def _clip(v):
    return np.clip(np.asarray(v, dtype=float), W_MIN, 1e3)


def _omega_axis(ax, axis="x"):
    (ax.set_xscale if axis == "x" else ax.set_yscale)("log")
    (ax.axvline if axis == "x" else ax.axhline)(1, color=INK, lw=1, ls="--", zorder=1)


def omega_rank(df: pd.DataFrame, path: Path, method: str) -> Path:
    """One row per gene, sorted by ω; grey bar = NG86 bootstrap 95 % interval; colour = selection call."""
    d = df[df["omega"].notna() & (df["selection"] != "identical")].sort_values("omega")
    n = len(d)
    fig, ax = plt.subplots(figsize=(7.8, 1.2 + 0.16 * n))
    y = np.arange(n)
    if "ng86_omega_lo" in d:
        lo, hi = _clip(d["ng86_omega_lo"].fillna(W_MIN)), _clip(d["ng86_omega_hi"].fillna(W_MIN))
        cap = 20.0
        ax.hlines(y, lo, np.minimum(hi, cap), color=NEUTRAL, lw=2.2, zorder=2,
                  label="NG86 95 % bootstrap interval")
        open_end = hi > cap
        if open_end.any():
            ax.scatter(np.full(open_end.sum(), cap), y[open_end], marker=">", s=22, color=NEUTRAL, zorder=2)
    for cls, color in SEL_COLORS.items():
        m = (d["selection"] == cls).values
        if m.any():
            ax.scatter(_clip(d["omega"][m]), y[m], s=26, color=color, edgecolor="white", lw=0.6, zorder=3,
                       label=f"{cls} ({int(m.sum())})")
    ax.set_yticks(y, d["gene"], fontsize=6.5 if n > 50 else 8)
    ax.set_ylim(-1, n)
    _omega_axis(ax)
    ax.set_xlim(W_MIN / 1.6, 32)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_xlabel(f"ω = dN/dS ({method.upper()}; values below {W_MIN} drawn at {W_MIN})")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.set_title("Selection on each gene")
    return _save(fig, path)


def dn_ds_scatter(df: pd.DataFrame, path: Path, hue: str = "category") -> Path:
    d = df[(df["dS"] > 0) & (df["dN"] > 0)]
    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    groups = list(SEL_COLORS) if hue == "selection" else sorted(d[hue].unique())
    colors = SEL_COLORS if hue == "selection" else {g: SERIES[i % len(SERIES)] for i, g in enumerate(groups)}
    for g in groups:
        m = d[hue] == g
        if m.any():
            ax.scatter(d.loc[m, "dS"], d.loc[m, "dN"], s=30, color=colors[g], alpha=0.85, edgecolor="white",
                       lw=0.6, label=f"{g} ({int(m.sum())})", zorder=3)
    if len(d):
        lo = min(d["dS"].min(), d["dN"].min()) / 2
        hi = max(d["dS"].max(), d["dN"].max()) * 2
        xs = np.array([lo, hi])
        for w, ls in [(1, "--"), (0.1, ":"), (0.01, ":")]:
            ax.plot(xs, w * xs, color=INK if w == 1 else MUTED, lw=1, ls=ls, zorder=1)
            ax.text(hi / 1.3, w * hi / 1.3, f"ω = {w:g}", fontsize=8, color=MUTED, ha="right", va="bottom")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("dS (synonymous substitutions per synonymous site)")
    ax.set_ylabel("dN (nonsynonymous substitutions per nonsynonymous site)")
    ax.grid(color=GRID, lw=0.5)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.set_title("dN against dS")
    return _save(fig, path)


def omega_by_category(df: pd.DataFrame, path: Path) -> Path:
    d = df[df["selection"].isin(["purifying", "positive", "not significant"])]
    order = d.groupby("category")["omega"].median().sort_values().index.tolist()
    fig, ax = plt.subplots(figsize=(8.4, 0.9 + 0.48 * len(order)))
    rng = np.random.default_rng(0)
    for i, cat in enumerate(order):
        v = _clip(d.loc[d["category"] == cat, "omega"])
        style = dict(positions=[i], widths=0.55, showfliers=False, medianprops={"color": INK, "lw": 1.6},
                     boxprops={"color": NEUTRAL}, whiskerprops={"color": NEUTRAL}, capprops={"color": NEUTRAL})
        try:
            ax.boxplot([v], orientation="horizontal", **style)      # matplotlib >= 3.10
        except TypeError:
            ax.boxplot([v], vert=False, **style)
        ax.scatter(v, i + rng.uniform(-0.17, 0.17, len(v)), s=18, color=SERIES[i % len(SERIES)], alpha=0.85,
                   edgecolor="white", lw=0.5, zorder=3)
    ax.set_yticks(range(len(order)), [f"{c} ({int((d['category'] == c).sum())})" for c in order], fontsize=9)
    _omega_axis(ax)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_xlabel("ω = dN/dS")
    ax.set_title("Constraint differs between functional classes")
    return _save(fig, path)


def method_comparison(df: pd.DataFrame, path: Path) -> Path:
    have = [k for k in ("ml", "ng86", "lwl85") if f"{k}_omega" in df]
    ref = have[0]
    others = have[1:]
    fig, axes = plt.subplots(1, len(others), figsize=(4.6 * len(others), 4.4), squeeze=False)
    for ax, o in zip(axes[0], others):
        d = df[[f"{ref}_omega", f"{o}_omega"]].replace([np.inf, -np.inf], np.nan).dropna()
        d = d[(d > 0).all(axis=1)]
        ax.scatter(d.iloc[:, 0], d.iloc[:, 1], s=20, color=SERIES[0], alpha=0.8, edgecolor="white", lw=0.5)
        if len(d):
            lo, hi = d.values.min() / 2, d.values.max() * 2
            ax.plot([lo, hi], [lo, hi], color=INK, lw=1, ls="--")
            ax.set_xlim(lo, hi)
            ax.set_ylim(lo, hi)
            rho = d.corr(method="spearman").iloc[0, 1]
            ax.text(0.04, 0.94, f"Spearman ρ = {rho:.3f}\nn = {len(d)}", transform=ax.transAxes, fontsize=9,
                    va="top", color=INK)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(f"ω, {ref.upper()}")
        ax.set_ylabel(f"ω, {o.upper()}")
        ax.grid(color=GRID, lw=0.5)
    fig.suptitle("Three estimators, one answer?", fontweight="bold")
    return _save(fig, path)


def omega_heatmap(M: pd.DataFrame, path: Path, method: str) -> Path:
    n = len(M)
    fig, ax = plt.subplots(figsize=(1.6 + 0.32 * n, 1.0 + 0.3 * n))
    vals = M.values.astype(float)
    finite = vals[np.isfinite(vals) & (vals > 0)]
    vmax = min(10.0, max(4.0, float(np.nanmax(finite)))) if finite.size else 4.0
    im = ax.imshow(np.where(vals > 0, vals, np.nan), cmap=OMEGA_CMAP,
                   norm=LogNorm(vmin=1 / vmax, vmax=vmax), interpolation="nearest")
    labels = [s.replace("_", " ") for s in M.index]
    ax.set_xticks(range(n), labels, rotation=90, fontsize=7)
    ax.set_yticks(range(n), labels, fontsize=7)
    ax.spines[:].set_visible(False)
    cb = fig.colorbar(im, ax=ax, shrink=0.7)
    cb.set_label(f"ω = dN/dS ({method.upper()}); red > 1 > blue")
    ax.set_title("Pairwise ω")
    return _save(fig, path)


def window_plot(win: pd.DataFrame, sites: pd.DataFrame, path: Path, title: str, size: int) -> Path:
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 6.2), sharex=True, gridspec_kw={"height_ratios": [1.3, 1]})
    a1.plot(win["mid"], win["dN"], color=SERIES[1], lw=1.8, label="dN")
    a1.plot(win["mid"], win["dS"], color=SERIES[0], lw=1.8, label="dS")
    a1.set_ylabel("substitutions per site")
    a1.grid(color=GRID, lw=0.5)
    ax2 = a1.twinx()
    w = win["omega"].replace([np.inf], np.nan)
    ax2.fill_between(win["mid"], 0, w.fillna(0), color=SERIES[6], alpha=0.18, lw=0, step=None)
    ax2.plot(win["mid"], w, color=SERIES[6], lw=1.2, label="ω")
    ax2.axhline(1, color=INK, ls="--", lw=1)
    ax2.set_ylabel("ω = dN/dS", color=SERIES[6])
    ax2.spines["right"].set_visible(True)
    ax2.set_ylim(0, max(1.5, float(np.nanmax(w)) * 1.1) if w.notna().any() else 2)
    h1, l1 = a1.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    a1.legend(h1 + h2, l1 + l2, frameon=False, fontsize=8, loc="upper left", ncol=3)
    a1.set_title(f"{title} · windows of {size} codons")
    a2.step(sites["codon"], sites["cum_pN"], where="mid", color=SERIES[1], lw=1.8,
            label="nonsynonymous (per nonsynonymous site)")
    a2.step(sites["codon"], sites["cum_pS"], where="mid", color=SERIES[0], lw=1.8,
            label="synonymous (per synonymous site)")
    a2.set_ylabel("cumulative differences")
    a2.set_xlabel("codon position in the alignment")
    a2.grid(color=GRID, lw=0.5)
    a2.legend(frameon=False, fontsize=8, loc="upper left")
    return _save(fig, path)


def omega_vs_divergence(df: pd.DataFrame, path: Path, method: str) -> Path:
    d = df[(df["dS"] > 0) & df["omega"].notna()]
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for cls, color in SEL_COLORS.items():
        m = d["selection"] == cls
        if m.any():
            ax.scatter(d.loc[m, "dS"], _clip(d.loc[m, "omega"]), s=24, color=color, alpha=0.85, edgecolor="white",
                       lw=0.5, label=f"{cls} ({int(m.sum())})", zorder=3)
    u = d[d["selection"].isin(["purifying", "positive", "not significant"])]
    if len(u) >= 10:
        bins = np.quantile(u["dS"], np.linspace(0, 1, 7))
        mid, med = [], []
        for lo, hi in zip(bins[:-1], bins[1:]):
            v = u[(u["dS"] >= lo) & (u["dS"] <= hi)]
            if len(v):
                mid.append(np.sqrt(max(lo, 1e-4) * hi))
                med.append(v["omega"].median())
        ax.plot(mid, _clip(med), color=INK, lw=1.6, marker="s", ms=4, label="median per divergence bin", zorder=4)
    ax.set_xscale("log")
    _omega_axis(ax, "y")
    ax.set_xlabel("dS (divergence at silent sites)")
    ax.set_ylabel(f"ω = dN/dS ({method.upper()})")
    ax.grid(color=GRID, lw=0.5)
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.set_title("ω against divergence")
    return _save(fig, path)
