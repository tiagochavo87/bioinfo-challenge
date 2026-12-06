"""Figures: variant types, substitution spectrum, indel lengths, AF spectrum, density, samples, PCA, Fst, QUAL."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

from . import classify as C  # noqa: E402

# same palette as the other tools of the toolbox (fixed categorical order)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#8b6fd6", "#6b7280", "#0e7490"]
INK, MUTED, GRID, NEUTRAL = "#1f2937", "#6b7280", "#e5e7eb", "#cbd5e1"
TYPE_COLORS = {"SNV": "#257de0", "MNP": "#0e7490", "INS": "#00b894", "DEL": "#f47230", "COMPLEX": "#f2a600",
               "SV": "#8b6fd6", "STAR": "#9ca3af"}
SPECTRUM_COLORS = {"C>A": "#03bcee", "C>G": "#010101", "C>T": "#e32926", "T>A": "#cac9c9", "T>C": "#a1ce63",
                   "T>G": "#ebc6c4"}     # the conventional mutational-signature colours
SEQ = LinearSegmentedColormap.from_list("vs", ["#f8fafc", "#cce3fd", "#6aabf1", "#2370cd", "#0e3d7e"])

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.titleweight": "bold",
                     "axes.titlesize": 12, "axes.spines.top": False, "axes.spines.right": False})


def group_colors(groups: list[str]) -> dict[str, str]:
    pal = SERIES if len(groups) <= len(SERIES) else [matplotlib.colors.to_hex(c)
                                                      for c in plt.get_cmap("tab20").colors] * 2
    return {g: pal[i % len(pal)] for i, g in enumerate(groups)}


def _save(fig, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def _bar_labels(ax, bars, fmt="{:,}"):
    for b in bars:
        h = b.get_height()
        if h > 0:
            ax.annotate(fmt.format(int(h)), (b.get_x() + b.get_width() / 2, h), ha="center", va="bottom",
                        fontsize=8, color=INK, xytext=(0, 2), textcoords="offset points")


# ----------------------------------------------------------------------------------------------- composition


def overview(summary: dict, spec: pd.DataFrame, path: Path) -> Path:
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 3.8), gridspec_kw={"width_ratios": [1.1, 1]})
    types = [("SNV", summary.get("snv_alleles", 0)), ("MNP", summary.get("mnp_alleles", 0)),
             ("INS", summary.get("insertions", 0)), ("DEL", summary.get("deletions", 0)),
             ("COMPLEX", summary.get("complex", 0)), ("SV", summary.get("sv_alleles", 0)),
             ("STAR", summary.get("star_alleles", 0))]
    types = [t for t in types if t[1] > 0] or [("SNV", 0)]
    bars = a1.bar([t for t, _ in types], [v for _, v in types], color=[TYPE_COLORS[t] for t, _ in types])
    a1.set_yscale("log")
    a1.set_ylabel("ALT alleles (log scale)")
    a1.set_title("Variant types")
    _bar_labels(a1, bars)
    a1.grid(axis="y", color=GRID, lw=0.6)
    bars = a2.bar(spec["class"], spec["count"], color=[SPECTRUM_COLORS[c] for c in spec["class"]],
                  edgecolor=[INK if c == "C>G" else "none" for c in spec["class"]])
    _bar_labels(a2, bars)
    tstv = summary.get("ts_tv")
    a2.set_title("SNV substitution classes" + (f"  ·  Ts/Tv = {tstv:.2f}" if tstv else ""))
    a2.set_ylabel("SNV alleles")
    a2.grid(axis="y", color=GRID, lw=0.6)
    fig.tight_layout()
    return _save(fig, path)


def contexts96(df: pd.DataFrame, path: Path, title: str = "Trinucleotide context of SNVs (96 channels)") -> Path:
    fig, ax = plt.subplots(figsize=(13, 3.4))
    x = np.arange(len(df))
    ax.bar(x, df["count"], color=[SPECTRUM_COLORS[c] for c in df["class"]], width=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([c[0] + c[2] + c[-1] for c in df["channel"]], rotation=90, fontsize=5.5,
                       family="DejaVu Sans Mono")
    ymax = max(1, df["count"].max())
    for i, cls in enumerate(C.SPECTRUM_CLASSES):
        ax.add_patch(plt.Rectangle((i * 16 - 0.5, ymax * 1.04), 16, ymax * 0.05, color=SPECTRUM_COLORS[cls],
                                   clip_on=False))
        ax.text(i * 16 + 7.5, ymax * 1.12, cls, ha="center", fontsize=9, fontweight="bold", color=INK)
    ax.set_xlim(-0.8, 95.8)
    ax.set_ylim(0, ymax * 1.2)
    ax.set_ylabel("SNVs")
    ax.set_title(title, pad=22)
    return _save(fig, path)


def indel_lengths(df: pd.DataFrame, path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(8, 3.6))
    if not df.empty:
        col = ["#f47230" if L < 0 else "#00b894" for L in df["length"]]
        ax.bar(df["length"], df["count"], color=col, edgecolor=[INK if f else "none" for f in df["frameshift"]],
               linewidth=0.4)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_xlabel("net length change (bp; − deletion, + insertion; clipped at ±20)")
    ax.set_ylabel("alleles")
    ax.set_title("Indel length distribution")
    ax.grid(axis="y", color=GRID, lw=0.6)
    return _save(fig, path)


# ----------------------------------------------------------------------------------------------- frequencies


def af_spectrum(df: pd.DataFrame, path: Path) -> Path:
    from .popgen import AF_LABELS
    groups = list(df["group"])
    cols = group_colors([g for g in groups if g != "ALL"])
    cols["ALL"] = INK
    fig, ax = plt.subplots(figsize=(10, 3.8))
    w = 0.8 / max(1, len(groups))
    x = np.arange(len(AF_LABELS))
    for i, (_, r) in enumerate(df.iterrows()):
        tot = max(1, r["segregating"])
        ax.bar(x + i * w - 0.4 + w / 2, [r[b] / tot for b in AF_LABELS], w, label=r["group"],
               color=cols[r["group"]], alpha=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(AF_LABELS)
    ax.set_xlabel("minor allele count / frequency within the group")
    ax.set_ylabel("fraction of segregating alleles")
    ax.set_title("Allele-frequency spectrum: most variants are rare")
    ax.legend(frameon=False, ncol=min(6, len(groups)), fontsize=8)
    ax.grid(axis="y", color=GRID, lw=0.6)
    return _save(fig, path)


def density(win: pd.DataFrame, groups: list[str], path: Path, highlight: list[tuple[str, int, int]] | None = None
            ) -> Path:
    pi_cols = [g for g in groups if f"pi_per_kb_{g}" in win]
    n_rows = 3 if pi_cols else 1
    fig, axes = plt.subplots(n_rows, 1, figsize=(12, 2.6 * n_rows), sharex=True)
    axes = np.atleast_1d(axes)
    mid = (win["start"] + win["end"]) / 2 / 1e6
    width = (win["end"].iloc[0] - win["start"].iloc[0] + 1) / 1e6 if len(win) else 0.01
    ax = axes[0]
    ax.bar(mid, win["snv"], width=width, color=TYPE_COLORS["SNV"], label="SNV")
    ax.bar(mid, win["indel"], width=width, bottom=win["snv"], color=TYPE_COLORS["DEL"], label="indel")
    ax.set_ylabel("variants / window")
    ax.set_title(f"Variant density along {win['chrom'].iloc[0]} ({int(width * 1e3)} kb windows)")
    ax.legend(frameon=False, fontsize=8, ncol=2)
    if pi_cols:
        cols = group_colors(groups)
        for g in pi_cols:
            axes[1].plot(mid, win[f"pi_per_kb_{g}"], color=cols[g], lw=1.2, label=g)
            axes[2].plot(mid, win[f"tajima_d_{g}"], color=cols[g], lw=1.0, label=g)
        axes[1].set_ylabel("π per kb")
        axes[1].legend(frameon=False, fontsize=8, ncol=min(6, len(pi_cols)))
        axes[2].axhline(0, color=MUTED, lw=0.8)
        axes[2].set_ylabel("Tajima's D")
    for a in axes:
        a.grid(axis="y", color=GRID, lw=0.6)
        for name, s, e in highlight or []:
            a.axvspan(s / 1e6, e / 1e6, color="#e4572e", alpha=0.12, lw=0)
            if a is axes[0]:
                a.text((e / 1e6) + width * 0.15, a.get_ylim()[1] * 0.97, name, ha="left", va="top", fontsize=8,
                       color="#b42318", fontweight="bold")
    axes[-1].set_xlabel("position (Mb)")
    fig.tight_layout()
    return _save(fig, path)


# ----------------------------------------------------------------------------------------------- samples


def sample_boxes(ss: pd.DataFrame, groups: list[str], path: Path) -> Path:
    metrics = [("nonref_sites", "non-reference sites"), ("het", "heterozygous genotypes"),
               ("singleton", "singletons carried"), ("F_inbreeding", "inbreeding F (within group)")]
    metrics = [m for m in metrics if m[0] in ss]
    fig, axes = plt.subplots(1, len(metrics), figsize=(3.2 * len(metrics), 3.8))
    axes = np.atleast_1d(axes)
    cols = group_colors(groups)
    for ax, (m, lab) in zip(axes, metrics):
        data = [ss.loc[ss["group"] == g, m].dropna().values for g in groups]
        bp = ax.boxplot(data, patch_artist=True, widths=0.6, showfliers=False)
        for patch, g in zip(bp["boxes"], groups):
            patch.set_facecolor(cols[g])
            patch.set_alpha(0.75)
            patch.set_edgecolor(INK)
        for med in bp["medians"]:
            med.set_color(INK)
        ax.set_xticks(range(1, len(groups) + 1))
        ax.set_xticklabels(groups, rotation=45 if len(groups) > 6 else 0, fontsize=8)
        ax.set_title(lab, fontsize=10)
        ax.grid(axis="y", color=GRID, lw=0.6)
    fig.suptitle("Per-sample genotype statistics by group", fontweight="bold", color=INK)
    fig.tight_layout()
    return _save(fig, path)


def pca_plot(df: pd.DataFrame, var: list[float], groups: list[str], path: Path, n_sites: int) -> Path:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    cols = group_colors(groups)
    for ax, (a, b) in zip(axes, [("PC1", "PC2"), ("PC3", "PC4")]):
        if b not in df:
            ax.axis("off")
            continue
        for g in groups:
            s = df[df["group"] == g]
            ax.scatter(s[a], s[b], s=9, alpha=0.7, color=cols[g], label=g, lw=0)
        ia, ib = int(a[2:]) - 1, int(b[2:]) - 1
        ax.set_xlabel(f"{a} ({var[ia] * 100:.1f}%)")
        ax.set_ylabel(f"{b} ({var[ib] * 100:.1f}%)")
        ax.grid(color=GRID, lw=0.5)
    axes[0].legend(frameon=False, fontsize=8, markerscale=2)
    fig.suptitle(f"Genotype PCA on {n_sites:,} common biallelic SNVs (MAF ≥ 5%)", fontweight="bold", color=INK)
    fig.tight_layout()
    return _save(fig, path)


def fst_heatmap(mat: pd.DataFrame, path: Path) -> Path:
    n = len(mat)
    fig, ax = plt.subplots(figsize=(1.0 + 0.75 * n, 0.8 + 0.65 * n))
    v = mat.values.astype(float)
    im = ax.imshow(v, cmap=SEQ, vmin=0, vmax=max(0.01, np.nanmax(v)))
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(mat.columns, rotation=45 if n > 6 else 0, fontsize=8)
    ax.set_yticklabels(mat.index, fontsize=8)
    if n <= 12:
        for i in range(n):
            for j in range(n):
                if i != j:
                    ax.text(j, i, f"{v[i, j]:.3f}", ha="center", va="center", fontsize=7,
                            color="white" if v[i, j] > np.nanmax(v) * 0.6 else INK)
    ax.set_title("Pairwise Hudson F$_{ST}$")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    for s in ax.spines.values():
        s.set_visible(False)
    return _save(fig, path)


def top_diff(df: pd.DataFrame, groups: list[str], path: Path) -> Path:
    d = df.head(20)
    lab = [f"{r['id'] if r['id'] != '.' else ''} {r['pos']:,} {r['ref'][:6]}>{r['alt'][:6]}" for _, r in d.iterrows()]
    v = d[[f"AF_{g}" for g in groups]].values.astype(float)
    fig, ax = plt.subplots(figsize=(1.6 + 0.55 * len(groups), 0.8 + 0.3 * len(d)))
    im = ax.imshow(v, cmap=SEQ, vmin=0, vmax=1, aspect="auto")
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels(lab, fontsize=7, family="DejaVu Sans Mono")
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(groups, rotation=45 if len(groups) > 6 else 0, fontsize=8)
    for i in range(v.shape[0]):
        for j in range(v.shape[1]):
            ax.text(j, i, f"{v[i, j]:.2f}", ha="center", va="center", fontsize=6.5,
                    color="white" if v[i, j] > 0.6 else INK)
    ax.set_title("Most differentiated alleles (ALT frequency)")
    fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    return _save(fig, path)


# ----------------------------------------------------------------------------------------------- QUAL / FILTER


def qual_filter(sites: pd.DataFrame, filter_counts: dict, path: Path, min_qual: float | None = None) -> Path:
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 3.8), gridspec_kw={"width_ratios": [1.3, 1]})
    q = sites["qual"].replace([np.inf, -np.inf], np.nan).dropna()
    q = q[q > 0]
    if len(q) and q.nunique() > 1:
        bins = np.logspace(np.log10(q.min()), np.log10(q.max() + 1), 50)
        for t, col in (("SNV", TYPE_COLORS["SNV"]), ("indel", TYPE_COLORS["DEL"]), ("other", MUTED)):
            st = sites["site_type"]
            sel = st.eq("SNV") if t == "SNV" else (st.isin(["INS", "DEL", "COMPLEX"]) if t == "indel"
                                                    else ~st.isin(["SNV", "INS", "DEL", "COMPLEX"]))
            qq = sites.loc[sel, "qual"].dropna()
            qq = qq[qq > 0]
            if len(qq):
                a1.hist(qq, bins=bins, color=col, alpha=0.6, label=f"{t} ({len(qq):,})")
        a1.set_xscale("log")
        if min_qual:
            a1.axvline(min_qual, color="#e4572e", ls="--", lw=1)
        a1.legend(frameon=False, fontsize=8)
    else:
        a1.text(0.5, 0.5, "QUAL is constant in this file" + (f" ({q.iloc[0]:g})" if len(q) else ""),
                ha="center", va="center", transform=a1.transAxes, color=MUTED)
    a1.set_xlabel("QUAL (log scale)")
    a1.set_ylabel("sites")
    a1.set_title("QUAL distribution")
    fc = pd.Series(filter_counts).sort_values()
    labels = [s if len(s) < 34 else s[:31] + "…" for s in fc.index]
    a2.barh(labels, fc.values, color=["#00b894" if s == "PASS" else "#f2a600" for s in fc.index])
    a2.set_xscale("log")
    a2.set_xlim(left=0.8)
    a2.set_title("FILTER values (all records read)")
    a2.tick_params(axis="y", labelsize=7)
    for i, v in enumerate(fc.values):
        a2.text(v, i, f" {v:,}", va="center", fontsize=7, color=INK)
    fig.tight_layout()
    return _save(fig, path)


def vaf_hist(alleles: pd.DataFrame, samples: list[str], path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(8, 3.6))
    cols = group_colors(samples)
    for s in samples:
        v = alleles.get(f"VAF:{s}")
        if v is None:
            continue
        v = v.dropna()
        v = v[v > 0]
        if len(v):
            ax.hist(v, bins=np.linspace(0, 1, 41), alpha=0.6, color=cols[s], label=f"{s} ({len(v):,})")
    ax.set_xlabel("variant allele fraction (AD alt / total)")
    ax.set_ylabel("alleles")
    ax.set_title("Variant allele fraction per sample")
    ax.legend(frameon=False, fontsize=8)
    return _save(fig, path)
