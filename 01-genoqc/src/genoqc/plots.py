"""Figuras do relatório (matplotlib, backend Agg)."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from .metrics import DINUCLEOTIDES  # noqa: E402

BASE_COLORS = {"A": "#2a9d8f", "C": "#457b9d", "G": "#e9c46a", "T": "#e76f51", "N": "#8d99ae", "other": "#adb5bd"}
plt.rcParams.update({"figure.dpi": 110, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.alpha": 0.3, "font.size": 9})


def _save(fig, path: Path) -> Path:
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_windows(res, outdir: Path) -> Path:
    s, w = res.stats, res.windows
    mid = w["mid"] / 1000
    fig, axes = plt.subplots(3, 1, figsize=(9, 6.5), sharex=True)
    ax = axes[0]
    ax.plot(mid, w["gc"], lw=0.8, color="#264653")
    ax.axhline(s.gc_percent, ls="--", lw=0.8, color="#e76f51", label=f"global {s.gc_percent:.2f}%")
    if res.gc_outliers:
        ox = [o["mid"] / 1000 for o in res.gc_outliers]
        oy = [o["gc_percent"] for o in res.gc_outliers]
        ax.scatter(ox, oy, s=10, color="#d62828", zorder=3, label="outlier")
    ax.set_ylabel("GC (%)")
    ax.legend(loc="upper right", fontsize=8)
    ax.set_title(f"{s.id}: {s.length:,} bp, {s.topology}")
    axes[1].fill_between(mid, w["skew"], 0, where=np.nan_to_num(w["skew"]) >= 0, color="#2a9d8f", lw=0)
    axes[1].fill_between(mid, w["skew"], 0, where=np.nan_to_num(w["skew"]) < 0, color="#e76f51", lw=0)
    axes[1].set_ylabel("GC skew\n(G−C)/(G+C)")
    axes[2].plot(mid, w["cum_skew"], color="#6a4c93", lw=1)
    ot = res.ori_ter
    if ot.get("ori_estimate") is not None:
        axes[2].axvline(ot["ori_estimate"] / 1000, color="#1d3557", ls=":", lw=1, label="min (ori?)")
        axes[2].axvline(ot["ter_estimate"] / 1000, color="#d62828", ls=":", lw=1, label="max (ter?)")
        axes[2].legend(loc="best", fontsize=8)
    axes[2].set_ylabel("cumulative\nGC skew")
    axes[2].set_xlabel("position (kb)")
    return _save(fig, outdir / f"windows_{_safe(s.id)}.png")


def plot_composition(result, outdir: Path) -> Path:
    comp = result.assembly["composition"]
    keys = [k for k in ["A", "C", "G", "T", "N", "other"] if comp.get(k, 0) > 0 or k in "ACGT"]
    total = sum(comp.values()) or 1
    vals = [100 * comp[k] / total for k in keys]
    fig, ax = plt.subplots(figsize=(5, 3))
    bars = ax.bar(keys, vals, color=[BASE_COLORS[k] for k in keys])
    ax.bar_label(bars, fmt="%.2f", fontsize=8)
    ax.set_ylabel("% of bases")
    ax.set_title("Nucleotide composition (all sequences)")
    return _save(fig, outdir / "composition.png")


def plot_gc_hist(result, outdir: Path) -> Path:
    allgc = np.concatenate([r.windows["gc"] for r in result.sequences]) if result.sequences else np.array([])
    allgc = allgc[~np.isnan(allgc)]
    fig, ax = plt.subplots(figsize=(5, 3))
    if allgc.size:
        ax.hist(allgc, bins=min(60, max(10, allgc.size // 5)), color="#457b9d", edgecolor="white", lw=0.3)
        ax.axvline(result.assembly["gc_percent"], color="#e76f51", ls="--", lw=1)
    ax.set_xlabel(f"GC % per {result.window} bp window")
    ax.set_ylabel("windows")
    ax.set_title("GC distribution")
    return _save(fig, outdir / "gc_hist.png")


def plot_lengths(result, outdir: Path) -> Path:
    L = sorted((r.stats.length for r in result.sequences), reverse=True)
    fig, ax = plt.subplots(figsize=(5, 3))
    cum = np.cumsum(L)
    ax.step(np.arange(1, len(L) + 1), cum / 1000, where="post", color="#264653")
    ax.axhline(cum[-1] / 2000, ls="--", lw=0.8, color="#e76f51", label=f"50% → N50 = {result.assembly['N50']:,}")
    ax.set_xlabel("sequences (sorted by length)")
    ax.set_ylabel("cumulative length (kb)")
    ax.set_title("Cumulative length (Nx plot)")
    ax.legend(fontsize=8)
    return _save(fig, outdir / "lengths.png")


def plot_dinuc(result, outdir: Path) -> Path:
    # rho agregado ponderado pelo comprimento
    total = sum(r.stats.length for r in result.sequences) or 1
    rho = {d: np.nansum([r.stats.dinucleotide_rho[d] * r.stats.length for r in result.sequences]) / total
           for d in DINUCLEOTIDES}
    m = np.array([[rho[a + b] for b in "ACGT"] for a in "ACGT"])
    fig, ax = plt.subplots(figsize=(3.8, 3.3))
    im = ax.imshow(m, cmap="RdBu_r", vmin=0.5, vmax=1.5)
    ax.set_xticks(range(4), list("ACGT"))
    ax.set_yticks(range(4), list("ACGT"))
    ax.set_xlabel("2nd base")
    ax.set_ylabel("1st base")
    ax.grid(False)
    for i in range(4):
        for j in range(4):
            ax.text(j, i, f"{m[i, j]:.2f}", ha="center", va="center", fontsize=8)
    fig.colorbar(im, ax=ax, shrink=0.8, label="obs/exp (ρ)")
    ax.set_title("Dinucleotide relative abundance")
    return _save(fig, outdir / "dinucleotide_rho.png")


def _safe(s: str) -> str:
    return "".join(c if c.isalnum() or c in "._-" else "_" for c in s)


def make_all(result, outdir: Path, max_window_plots: int = 10) -> dict[str, Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    figs = {
        "composition": plot_composition(result, outdir),
        "gc_hist": plot_gc_hist(result, outdir),
        "lengths": plot_lengths(result, outdir),
        "dinucleotide_rho": plot_dinuc(result, outdir),
    }
    longest = sorted(result.sequences, key=lambda r: r.stats.length, reverse=True)[:max_window_plots]
    for r in longest:
        if len(r.windows["gc"]) >= 2:
            figs[f"windows:{r.stats.id}"] = plot_windows(r, outdir)
    return figs
