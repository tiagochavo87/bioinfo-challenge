"""Figures for the promoter, CpG island and motif reports."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import FancyArrow, Rectangle  # noqa: E402

# same palette as the other tools of the toolbox (fixed categorical order)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#8b6fd6", "#6b7280", "#0e7490"]
INK, MUTED, GRID, NEUTRAL = "#1f2937", "#6b7280", "#e5e7eb", "#cbd5e1"
CLASS_COLORS = {"HCP": "#257de0", "ICP": "#f2a600", "LCP": "#e4572e", "NA": "#cbd5e1"}
MOTIF_COLORS = ["#257de0", "#e4572e", "#00b894", "#8b6fd6", "#f2a600", "#ee7fac", "#0b3d3a", "#6b7280",
                "#008a17", "#0e7490"]
SEQUENTIAL = LinearSegmentedColormap.from_list("seq", ["#ffffff", "#c7e9f1", "#2a9d8f", "#0b3d3a"])

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.titleweight": "bold",
                     "axes.titlesize": 12, "axes.spines.top": False, "axes.spines.right": False})


def _save(fig, path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def _tss_line(ax):
    ax.axvline(0, color=INK, lw=0.8, ls="--", alpha=0.6)


# ------------------------------------------------------------------------------- composition

def cpg_bimodality(st: pd.DataFrame, path: Path) -> Path:
    """Histogram of CpG o/e (the classic bimodal split of mammalian promoters) and GC vs o/e."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.4), gridspec_kw={"width_ratios": [1.1, 1]})
    bins = np.linspace(0, 1.3, 66)
    bottom = np.zeros(len(bins) - 1)
    for c in ("LCP", "ICP", "HCP"):
        h = np.histogram(st.loc[st.cpg_class == c, "cpg_oe"].clip(upper=1.299), bins=bins)[0]
        a1.bar(bins[:-1], h, width=np.diff(bins), bottom=bottom, align="edge", color=CLASS_COLORS[c],
               label=f"{c} ({(st.cpg_class == c).sum():,})", edgecolor="white", lw=0.3)
        bottom += h
    a1.set_xlabel("CpG observed / expected in the whole promoter")
    a1.set_ylabel("promoters")
    a1.set_title("Promoters fall into two CpG populations")
    a1.legend(frameon=False, title="Weber class", fontsize=9)
    for c in ("LCP", "ICP", "HCP"):
        s = st[st.cpg_class == c]
        a2.scatter(100 * s.gc, s.cpg_oe, s=3, alpha=0.35, color=CLASS_COLORS[c], lw=0, rasterized=True)
    a2.axhline(0.6, color=MUTED, lw=0.8, ls=":")
    a2.axvline(50, color=MUTED, lw=0.8, ls=":")
    a2.text(51, 1.22, "CpG-island-like\n(GC > 50 %, o/e > 0.6)", fontsize=8, color=MUTED, va="top")
    a2.set_xlabel("GC content (%)")
    a2.set_ylabel("CpG o/e")
    a2.set_ylim(0, 1.3)
    a2.set_title("GC content vs CpG o/e, one dot per promoter")
    return _save(fig, path)


def tss_profiles(profiles: dict[str, pd.DataFrame], path: Path) -> Path:
    """Mean GC % and CpG o/e along the promoter, one line per promoter class."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4))
    for c, prof in profiles.items():
        col = CLASS_COLORS.get(c, SERIES[0])
        a1.plot(prof.position, 100 * prof.gc, color=col, lw=2, label=c)
        a2.plot(prof.position, prof.cpg_oe, color=col, lw=2, label=c)
    for ax, lab, t in ((a1, "GC (%)", "GC content around the TSS"), (a2, "CpG o/e", "CpG o/e around the TSS")):
        _tss_line(ax)
        ax.set_xlabel("position relative to the TSS (bp, 50-bp windows)")
        ax.set_ylabel(lab)
        ax.set_title(t)
        ax.grid(alpha=0.3, color=GRID)
    a2.legend(frameon=False, title="class")
    return _save(fig, path)


# ------------------------------------------------------------------------------- motifs

def volcano(enr: pd.DataFrame, path: Path, label_n: int = 16) -> Path:
    """Fold enrichment over shuffles against how common the motif is in promoters."""
    fig, ax = plt.subplots(figsize=(10, 6))
    col = np.where(enr.direction == "enriched", "#e4572e", np.where(enr.direction == "depleted", "#257de0", NEUTRAL))
    ax.scatter(enr.pct_promoters.clip(lower=0.1), enr.log2_fold, c=col, s=14, lw=0, alpha=0.85)
    key = enr["family"].where(enr["family"].astype(str) != "", enr.tf) if "family" in enr else enr.tf
    e = enr.assign(_k=key.fillna(enr.tf))
    top = pd.concat([e[(e.direction == "enriched") & (e.pct_promoters >= 2)].sort_values("log2_fold", ascending=False)
                     .drop_duplicates("_k").head(label_n),
                     e[e.direction == "depleted"].sort_values("log2_fold").drop_duplicates("_k").head(5)])
    for k, r in enumerate(top.itertuples()):
        ax.annotate(r.tf, (max(r.pct_promoters, 0.1), r.log2_fold), fontsize=7.5, color=INK,
                    xytext=(4, 6 if k % 2 else -9), textcoords="offset points",
                    arrowprops={"arrowstyle": "-", "color": MUTED, "lw": 0.4})
    ax.set_xscale("log")
    ticks = [t for t in (0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100) if t >= enr.pct_promoters.clip(lower=0.1).min() / 1.5]
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xlabel("% of promoters with >= 1 site (log scale)")
    ax.set_ylabel("log2 (sites in promoters / sites in shuffled promoters)")
    ne, nd = (enr.direction == "enriched").sum(), (enr.direction == "depleted").sum()
    ax.set_title(f"Motifs against a composition-matched background: {ne} enriched, {nd} depleted (q < 0.05)")
    ax.grid(alpha=0.3, color=GRID)
    return _save(fig, path)


def positional_heatmap(mat: pd.DataFrame, labels: list[str], path: Path, title: str) -> Path:
    """Rows = motifs, columns = position bins; colour = sites in the bin / mean sites per bin of that motif."""
    m = mat.to_numpy(dtype=float)
    m = m / np.maximum(m.mean(1, keepdims=True), 1e-9)
    fig, ax = plt.subplots(figsize=(11, 0.3 * len(mat) + 1.8))
    x = mat.columns.to_numpy(dtype=float)
    step = x[1] - x[0] if len(x) > 1 else 10
    im = ax.imshow(m, aspect="auto", cmap=SEQUENTIAL, vmin=0, vmax=4,
                   extent=[x[0] - step / 2, x[-1] + step / 2, len(mat) - 0.5, -0.5], interpolation="nearest")
    ax.set_yticks(range(len(mat)), labels, fontsize=8)
    _tss_line(ax)
    ax.set_xlabel("site centre relative to the TSS (bp, 10-bp bins)")
    ax.set_title(title)
    ax.spines[:].set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
    cb.set_label("sites / motif's average per bin", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    return _save(fig, path)


def positional_panels(series: dict[str, dict[str, pd.Series]], path: Path, ncol: int = 4) -> Path:
    """Small multiples: sites per 1,000 promoters per bin, one line per class, for chosen motifs."""
    n = len(series)
    nrow = -(-n // ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 2.5 * nrow), squeeze=False, sharex=True)
    for ax, (title, by_cls) in zip(axes.flat, series.items()):
        for c, s in by_cls.items():
            ax.plot(s.index, s.to_numpy(), color=CLASS_COLORS.get(c, SERIES[0]), lw=1.6, label=c)
        _tss_line(ax)
        ax.set_title(title, fontsize=9.5)
        ax.grid(alpha=0.3, color=GRID)
        ax.tick_params(labelsize=7.5)
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    for ax in axes[-1]:
        ax.set_xlabel("position vs TSS (bp)", fontsize=8)
    for ax in axes[:, 0]:
        ax.set_ylabel("sites / 1,000 promoters", fontsize=8)
    axes.flat[0].legend(frameon=False, fontsize=7.5)
    fig.suptitle("Where the sites of key motifs sit, by promoter class", fontweight="bold", y=1.0)
    fig.tight_layout()
    return _save(fig, path)


def class_scatter(bc: pd.DataFrame, a: str, b: str, path: Path, label_n: int = 10) -> Path:
    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    xa, xb = bc[f"pct_{a}"], bc[f"pct_{b}"]
    sig = bc.q < 0.05
    ax.scatter(xa[~sig], xb[~sig], s=10, color=NEUTRAL, lw=0)
    col = np.where(bc.loc[sig, f"log2_{b}_vs_{a}"] > 0, CLASS_COLORS.get(b, "#e4572e"), CLASS_COLORS.get(a, "#257de0"))
    ax.scatter(xa[sig], xb[sig], s=14, c=col, lw=0, alpha=0.85)
    lim = max(xa.max(), xb.max()) * 1.05
    ax.plot([0, lim], [0, lim], color=MUTED, lw=0.8, ls=":")
    lab = pd.concat([bc[sig].nlargest(label_n, f"log2_{b}_vs_{a}"), bc[sig].nsmallest(label_n, f"log2_{b}_vs_{a}")])
    for r in lab.drop_duplicates("motif").itertuples():
        ax.annotate(r.tf, (getattr(r, f"pct_{a}"), getattr(r, f"pct_{b}")), fontsize=7.5, xytext=(3, 2),
                    textcoords="offset points")
    ax.set_xlabel(f"% of {a} promoters with >= 1 site")
    ax.set_ylabel(f"% of {b} promoters with >= 1 site")
    ax.set_title(f"Motifs that separate {a} from {b} promoters")
    return _save(fig, path)


def motif_logo(ax, motif, title=None):
    """Simple information-content logo drawn with stacked letters."""
    from matplotlib.font_manager import FontProperties
    from matplotlib.patheffects import withStroke  # noqa: F401
    from matplotlib.textpath import TextPath
    from matplotlib.patches import PathPatch
    from matplotlib.transforms import Affine2D
    colors = {"A": "#00b894", "C": "#257de0", "G": "#f2a600", "T": "#e4572e"}
    p = motif.probabilities(0.0)
    ic = motif.ic()
    fp = FontProperties(family="DejaVu Sans", weight="bold")
    for i, (row, h) in enumerate(zip(p, ic)):
        y = 0.0
        for j in np.argsort(row):
            ht = row[j] * h
            if ht < 0.01:
                continue
            L = "ACGT"[j]
            tp = TextPath((0, 0), L, size=1, prop=fp)
            bb = tp.get_extents()
            tr = Affine2D().translate(-bb.x0, -bb.y0).scale(0.9 / bb.width, ht / bb.height).translate(i + 0.05, y)
            ax.add_patch(PathPatch(tr.transform_path(tp), color=colors[L], lw=0))
            y += ht
    ax.set_xlim(0, len(p))
    ax.set_ylim(0, 2)
    ax.set_xticks([])
    ax.set_yticks([0, 1, 2])
    ax.tick_params(labelsize=6)
    if title:
        ax.set_title(title, fontsize=8.5)


def logos(motifs, path: Path, ncol: int = 4) -> Path:
    n = len(motifs)
    nrow = -(-n // ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.2 * ncol, 1.3 * nrow), squeeze=False)
    for ax, m in zip(axes.flat, motifs):
        motif_logo(ax, m, m.label)
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    fig.tight_layout()
    return _save(fig, path)


# ------------------------------------------------------------------------------- per-sequence maps

def gene_tracks(items: list[dict], path: Path, motif_colors: dict[str, str]) -> Path:
    """One panel per promoter: CpG o/e and GC along the sequence, CpG islands, motif sites, TSS arrow.

    item = {"name", "tss", "length", "gc", "oe", "x", "islands": [(a, b)], "sites": [(start, end, strand, tf)]}
    """
    n = len(items)
    fig, axes = plt.subplots(n, 1, figsize=(12, 1.85 * n + 0.6), squeeze=False)
    for ax, it in zip(axes[:, 0], items):
        tss = it["tss"]
        x = np.asarray(it["x"]) - tss
        ax.fill_between(x, 0, it["oe"], color="#c7e9f1", lw=0)
        ax.plot(x, it["oe"], color="#2a9d8f", lw=1.2)
        ax.plot(x, it["gc"], color=MUTED, lw=0.9, ls="--")
        ax.set_ylim(-0.75, 1.45)
        ax.set_xlim(-tss, it["length"] - tss)
        for a, b in it.get("repeats", []):
            ax.add_patch(Rectangle((a - tss, -0.75), b - a, 1.4 + 0.75, color="#f3f4f6", lw=0, zorder=0))
        for a, b in it["islands"]:
            ax.add_patch(Rectangle((a - tss, -0.18), b - a, 0.12, color="#0b3d3a", lw=0))
        lanes = {}
        for s, e, strand, tf in it["sites"]:
            lane = lanes.setdefault(tf, len(lanes) % 3)
            y = -0.34 - 0.13 * lane
            ax.add_patch(Rectangle((s - tss, y), max(e - s, 4), 0.1, color=motif_colors.get(tf, MUTED), lw=0))
        ax.add_patch(FancyArrow(0, 1.1, it["length"] * 0.04, 0, width=0.05, head_width=0.18,
                                head_length=it["length"] * 0.012, color=INK, length_includes_head=True))
        ax.set_yticks([0, 0.6, 1.2])
        ax.tick_params(labelsize=7)
        ax.text(0.003, 0.97, it["name"], transform=ax.transAxes, fontsize=10, fontweight="bold", va="top")
        if it.get("note"):
            ax.text(0.997, 0.97, it["note"], transform=ax.transAxes, fontsize=8, va="top", ha="right", color=MUTED)
        ax.axhline(0.6, color=GRID, lw=0.6)
    axes[-1, 0].set_xlabel("position relative to the TSS (bp)")
    handles = [plt.Line2D([], [], color="#2a9d8f", lw=2, label="CpG o/e (100-bp window)"),
               plt.Line2D([], [], color=MUTED, lw=1, ls="--", label="GC fraction"),
               Rectangle((0, 0), 1, 1, color="#0b3d3a", label="CpG island")]
    if any(it.get("repeats") for it in items):
        handles.append(Rectangle((0, 0), 1, 1, color="#e5e7eb", label="repeat (soft-masked)"))
    handles += [Rectangle((0, 0), 1, 1, color=c, label=t) for t, c in motif_colors.items()]
    fig.legend(handles=handles, loc="upper center", ncol=min(6, len(handles)), frameon=False, fontsize=8,
               bbox_to_anchor=(0.5, 1.0 + 0.25 / n))
    fig.tight_layout()
    return _save(fig, path)


def site_map(items: list[dict], path: Path, motif_colors: dict[str, str]) -> Path:
    """Scan report: each sequence as a line, sites as boxes above (+) or below (-) it."""
    n = len(items)
    fig, ax = plt.subplots(figsize=(12, 0.42 * n + 1.4))
    Lmax = max(it["length"] for it in items)
    for k, it in enumerate(items):
        y = n - k
        ax.plot([0, it["length"]], [y, y], color=NEUTRAL, lw=1.2)
        for s, e, strand, tf in it["sites"]:
            ax.add_patch(Rectangle((s, y + (0.02 if strand == "+" else -0.3)), max(e - s, Lmax / 400), 0.28,
                                   color=motif_colors.get(tf, MUTED), lw=0))
        ax.text(-Lmax * 0.01, y, it["name"], ha="right", va="center", fontsize=8)
        if it.get("tss") is not None:
            ax.plot([it["tss"]], [y + 0.36], marker="v", color=INK, ms=5)
    ax.set_xlim(-Lmax * 0.01, Lmax * 1.01)
    ax.set_ylim(0.4, n + 0.6)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("position (bp); boxes above the line: + strand, below: - strand; ▼ annotated TSS")
    handles = [Rectangle((0, 0), 1, 1, color=c, label=t) for t, c in motif_colors.items()]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.0 + 0.6 / max(n, 3)),
              ncol=min(8, len(handles)), frameon=False, fontsize=8)
    return _save(fig, path)


def hits_per_motif(tab: pd.DataFrame, path: Path, n: int = 30) -> Path:
    t = tab.nlargest(n, "sites").iloc[::-1]
    fig, ax = plt.subplots(figsize=(8, 0.25 * len(t) + 1.2))
    ax.barh([f"{r.tf} ({r.motif})" for r in t.itertuples()], t.sites, color=SERIES[0])
    ax.set_xlabel("sites (both strands)")
    ax.set_title("Motifs with the most sites")
    ax.tick_params(axis="y", labelsize=8)
    return _save(fig, path)


# ------------------------------------------------------------------------------- CpG islands

def island_summary(isl: pd.DataFrame, path: Path, label: str) -> Path:
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4))
    a1.hist(np.log10(isl.length), bins=50, color="#2a9d8f")
    ticks = [200, 500, 1000, 2000, 5000, 10000]
    a1.set_xticks(np.log10(ticks), [f"{t:,}" for t in ticks])
    a1.set_xlabel("island length (bp, log scale)")
    a1.set_ylabel("islands")
    a1.set_title(f"{len(isl):,} CpG islands, {label}")
    a2.scatter(100 * isl.gc, isl.cpg_oe, s=4, alpha=0.4, color="#0b3d3a", lw=0, rasterized=True)
    a2.set_xlabel("GC content (%)")
    a2.set_ylabel("CpG o/e")
    a2.set_title("Composition of each island")
    return _save(fig, path)


def islands_by_sequence(per: pd.DataFrame, path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(max(6, 0.38 * len(per) + 2), 4))
    ax.bar(per.seq, per.per_mb, color="#2a9d8f")
    ax.set_ylabel("CpG islands per Mb")
    ax.set_title("Island density per sequence")
    ax.tick_params(axis="x", rotation=60, labelsize=8)
    return _save(fig, path)


def chromosome_track(length: int, islands: pd.DataFrame, tss: np.ndarray | None, path: Path, name: str,
                     bin_size: int = 250_000) -> Path:
    """Islands and gene starts along one long sequence (a chromosome)."""
    edges = np.arange(0, length + bin_size, bin_size)
    mid = (edges[:-1] + bin_size / 2) / 1e6
    ci = np.histogram((islands.start + islands.end) / 2, bins=edges)[0]
    fig, ax = plt.subplots(figsize=(12, 3.4))
    ax.bar(mid, ci, width=bin_size / 1e6, color="#2a9d8f", label="CpG islands")
    if tss is not None and len(tss):
        ct = np.histogram(tss, bins=edges)[0]
        ax.plot(mid, ct, color="#e4572e", lw=1.2, label="gene TSSs (RefSeq)")
    ax.set_xlabel(f"{name} position (Mb)")
    ax.set_ylabel(f"count per {bin_size / 1e3:.0f} kb")
    ax.set_title(f"CpG islands follow genes along {name}")
    ax.legend(frameon=False)
    return _save(fig, path)


def tss_overlap_bar(tab: pd.DataFrame, path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    ax.barh(tab.label[::-1], tab.pct[::-1], color=[SERIES[i % len(SERIES)] for i in range(len(tab))][::-1])
    for i, v in enumerate(tab.pct[::-1]):
        ax.text(v + 0.8, i, f"{v:.1f} %", va="center", fontsize=9)
    ax.set_xlim(0, 105)
    ax.set_xlabel("% of TSSs inside or within 500 bp of an island")
    ax.set_title("How many gene starts carry a CpG island")
    return _save(fig, path)
