"""Figures: protein status bars, identity/coverage, gene-order dot plot, lengths, filter sweep, groups."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

# same palette as the other tools of the toolbox (fixed categorical order)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#8b6fd6", "#6b7280"]
INK, MUTED, GRID, NEUTRAL = "#1f2937", "#6b7280", "#e5e7eb", "#cbd5e1"
STATUS_COLORS = {"RBH": SERIES[0], "best hit not reciprocal": SERIES[1], "no hit": NEUTRAL}
BLUES = LinearSegmentedColormap.from_list(
    "blues", ["#f7fbff", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"])

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.titleweight": "bold",
                     "axes.titlesize": 12, "axes.spines.top": False, "axes.spines.right": False})


def _save(fig, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def _pretty(name: str) -> str:
    return name.replace("_", " ")


def status_bars(counts: dict[str, dict[str, int]], path: Path) -> Path:
    """One horizontal stacked bar per proteome: RBH / best hit not reciprocal / no hit."""
    names = list(counts)
    fig, ax = plt.subplots(figsize=(8.6, 0.9 + 0.75 * len(names)))
    for y, n in enumerate(names):
        total, left = sum(counts[n].values()), 0
        for cat, color in STATUS_COLORS.items():
            v = counts[n].get(cat, 0)
            if v:
                ax.barh(y, v, left=left, color=color, height=0.56, edgecolor="white", linewidth=2)
                if v / total > 0.06:
                    ax.text(left + v / 2, y, f"{v}", ha="center", va="center", fontsize=9,
                            color="white" if cat != "no hit" else INK)
            left += v
        ax.text(left + total * 0.01, y, f"{counts[n].get('RBH', 0) / total:.0%} with an RBH ortholog",
                va="center", fontsize=9, color=MUTED)
    ax.set_yticks(range(len(names)), [_pretty(n) for n in names])
    ax.invert_yaxis()
    ax.set_xlabel("proteins")
    ax.set_xlim(0, max(sum(c.values()) for c in counts.values()) * 1.35)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in STATUS_COLORS.values()]
    ax.legend(handles, list(STATUS_COLORS), loc="upper center", bbox_to_anchor=(0.45, -0.28 - 0.05 * len(names)),
              ncol=3, frameon=False, fontsize=9)
    ax.set_title("What happened to each protein")
    return _save(fig, path)


def identity_coverage(best_a: pd.DataFrame, rbh_pairs: set, path: Path) -> Path:
    """Every best hit of proteome A: identity vs. the smaller of the two coverages; RBH in blue."""
    fig, (ax, axh) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.6, 1]})
    is_rbh = np.array([(q, s) in rbh_pairs for q, s in zip(best_a["query"], best_a["subject"])], dtype=bool)
    cov = np.minimum(best_a["qcov"], best_a["scov"]) * 100
    for mask, color, label, z in [(~is_rbh, SERIES[1], "best hit, not reciprocal", 2), (is_rbh, SERIES[0], "RBH", 3)]:
        ax.scatter(cov[mask], best_a["pident"][mask], s=22, color=color, alpha=0.75, edgecolor="white",
                   linewidth=0.6, label=f"{label} (n={int(mask.sum())})", zorder=z)
    ax.set_xlabel("alignment coverage, min(query, subject) (%)")
    ax.set_ylabel("identity of best HSP (%)")
    ax.set_xlim(0, 102)
    ax.set_ylim(0, 102)
    ax.grid(color=GRID, lw=0.6)
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    ax.set_title("Best hits: identity vs coverage")
    vals = best_a.loc[is_rbh, "pident"]
    axh.hist(vals, bins=np.arange(0, 102.5, 5), color=SERIES[0], edgecolor="white", linewidth=1.5)
    if len(vals):
        med = float(np.median(vals))
        axh.axvline(med, color=INK, lw=1.2, ls="--")
        right = med > 60
        axh.text(med + (-1.5 if right else 1.5), axh.get_ylim()[1] * 0.97, f"median {med:.1f}%", fontsize=9,
                 color=INK, va="top", ha="right" if right else "left")
    axh.set_xlabel("identity (%)")
    axh.set_ylabel("RBH pairs")
    axh.set_title("RBH identity")
    fig.tight_layout()
    return _save(fig, path)


def gene_order(rbh: pd.DataFrame, pos_a: pd.Series, pos_b: pd.Series, name_a: str, name_b: str,
               path: Path, unit: str) -> Path:
    """Dot plot of RBH pairs by position in each genome: diagonals = conserved gene order (synteny)."""
    fig, ax = plt.subplots(figsize=(6.4, 6.2))
    x = rbh["a"].map(pos_a).to_numpy(dtype=float)
    y = rbh["b"].map(pos_b).to_numpy(dtype=float)
    tie = rbh["tie"].to_numpy(dtype=bool)
    ax.scatter(x[~tie], y[~tie], s=18, color=SERIES[0], alpha=0.8, edgecolor="white", linewidth=0.5,
               label="RBH (unique best hit)")
    if tie.any():
        ax.scatter(x[tie], y[tie], s=26, color=SERIES[1], marker="D", edgecolor="white", linewidth=0.5,
                   label="RBH among tied best hits")
    ax.set_xlabel(f"{_pretty(name_a)}: {unit}")
    ax.set_ylabel(f"{_pretty(name_b)}: {unit}")
    ax.grid(color=GRID, lw=0.6)
    ax.legend(frameon=False, fontsize=9, loc="upper left", bbox_to_anchor=(0, -0.12), ncol=2)
    ax.set_title("Gene order of orthologs")
    return _save(fig, path)


def lengths(rbh: pd.DataFrame, name_a: str, name_b: str, path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(5.6, 5.2))
    ax.scatter(rbh["len_a"], rbh["len_b"], s=18, color=SERIES[0], alpha=0.75, edgecolor="white", linewidth=0.5)
    lim = [max(10, min(rbh["len_a"].min(), rbh["len_b"].min()) * 0.8),
           max(rbh["len_a"].max(), rbh["len_b"].max()) * 1.25]
    ax.plot(lim, lim, color=MUTED, lw=1, ls="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel(f"{_pretty(name_a)} protein length (aa)")
    ax.set_ylabel(f"{_pretty(name_b)} protein length (aa)")
    ax.grid(color=GRID, lw=0.6)
    ax.set_title("Ortholog lengths (dashed: equal length)")
    return _save(fig, path)


def threshold_sweep(sweep: pd.DataFrame, path: Path) -> Path:
    """RBH count, and precision when a reference exists, as the identity cut-off rises (two panels)."""
    has_prec = "precision" in sweep and sweep["precision"].notna().any()
    fig, axes = plt.subplots(1, 2 if has_prec else 1, figsize=(10.5 if has_prec else 5.6, 3.8), squeeze=False)
    ax = axes[0, 0]
    ax.plot(sweep["min_identity"], sweep["rbh_pairs"], color=SERIES[0], lw=2, marker="o", ms=5)
    ax.set_xlabel("minimum identity (%)")
    ax.set_ylabel("RBH pairs")
    ax.set_ylim(0, None)
    ax.grid(color=GRID, lw=0.6)
    ax.set_title("Pairs kept vs identity cut-off")
    if has_prec:
        ax2 = axes[0, 1]
        ax2.plot(sweep["min_identity"], sweep["precision"] * 100, color=SERIES[0], lw=2, marker="o", ms=5,
                 label="precision")
        ax2.plot(sweep["min_identity"], sweep["recall"] * 100, color=SERIES[1], lw=2, marker="s", ms=5,
                 label="recall")
        ax2.set_xlabel("minimum identity (%)")
        ax2.set_ylabel("% vs reference")
        ax2.set_ylim(0, 105)
        ax2.grid(color=GRID, lw=0.6)
        ax2.legend(frameon=False, fontsize=9, loc="lower left")
        ax2.set_title("Agreement with the reference")
    fig.tight_layout()
    return _save(fig, path)


def occupancy(groups: pd.DataFrame, n: int, path: Path) -> Path:
    """Number of multi-member groups by how many proteomes they span; core single-copy share highlighted."""
    multi = groups[groups["size"] > 1]
    ks = list(range(2, n + 1))
    single = [int(((multi["n_proteomes"] == k) & multi["single_copy"]).sum()) for k in ks]
    multi_c = [int(((multi["n_proteomes"] == k) & ~multi["single_copy"]).sum()) for k in ks]
    fig, ax = plt.subplots(figsize=(6.6, 3.9))
    ax.bar(ks, single, color=SERIES[0], width=0.62, edgecolor="white", linewidth=2, label="single-copy")
    ax.bar(ks, multi_c, bottom=single, color=SERIES[1], width=0.62, edgecolor="white", linewidth=2,
           label="with extra copies")
    for k, s, m in zip(ks, single, multi_c):
        ax.text(k, s + m, f"{s + m}", ha="center", va="bottom", fontsize=9, color=INK)
    ax.set_xticks(ks, [f"{k} of {n}" for k in ks])
    ax.set_xlabel("proteomes represented in the group")
    ax.set_ylabel("ortholog groups")
    ax.legend(frameon=False, fontsize=9)
    ax.set_title("Ortholog groups by occupancy")
    return _save(fig, path)


def pair_heatmap(mat: pd.DataFrame, path: Path, title: str, fmt: str = "{:.0f}") -> Path:
    n = len(mat)
    fig, ax = plt.subplots(figsize=(1.3 * n + 2.2, 1.1 * n + 1.4))
    vals = mat.to_numpy(dtype=float)
    im = ax.imshow(vals, cmap=BLUES, vmin=0)
    for i in range(n):
        for j in range(n):
            v = vals[i, j]
            if not np.isnan(v):
                ax.text(j, i, fmt.format(v), ha="center", va="center", fontsize=10,
                        color="white" if v > np.nanmax(vals) * 0.6 else INK)
    labels = [_pretty(x) for x in mat.index]
    ax.set_xticks(range(n), labels, rotation=30, ha="right")
    ax.set_yticks(range(n), labels)
    ax.spines[:].set_visible(False)
    fig.colorbar(im, ax=ax, shrink=0.8)
    ax.set_title(title)
    return _save(fig, path)
