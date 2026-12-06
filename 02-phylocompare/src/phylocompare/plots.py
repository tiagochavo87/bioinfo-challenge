"""Figures: tanglegram, consensus tree, RF heatmap, tree-space PCoA, trace and split frequencies."""
from __future__ import annotations

import copy
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from .splits import TaxonSet  # noqa: E402

# categorical slots (fixed order), status-like roles and a one-hue sequential ramp
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#8b6fd6", "#6b7280"]
INK, MUTED, GRID = "#1f2937", "#6b7280", "#e5e7eb"
SHARED, CONFLICT, UNRESOLVED = "#4b5563", "#e4572e", "#f2a600"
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


# ------------------------------------------------------------------ tree layout


def prepare_for_drawing(tree, taxa: TaxonSet, outgroup: list[str] | None):
    """Copy, prune to the shared taxa and root on the outgroup (drawing only)."""
    t = copy.deepcopy(tree)
    keep = set(taxa.names)
    for leaf in [c for c in t.get_terminals() if c.name not in keep]:
        t.prune(leaf)
    og = [o for o in (outgroup or []) if o in keep]
    if og:
        try:
            t.root_with_outgroup(*og) if len(og) > 1 else t.root_with_outgroup(og[0])
        except ValueError:
            pass
    return t


def _mask(clade, idx, full) -> int:
    m = 0
    for leaf in clade.get_terminals():
        m |= 1 << idx[leaf.name]
    return full ^ m if m & 1 else m


def _heights(tree) -> dict[int, int]:
    h = {}
    for c in reversed(list(tree.find_clades(order="level"))):
        h[id(c)] = 0 if c.is_terminal() else 1 + max(h[id(ch)] for ch in c.clades)
    return h


def _rotate(tree, target_pos: dict[str, float]) -> None:
    """Reorder children so each subtree sits near the mean position of its leaves in the other tree."""
    def key(c):
        ys = [target_pos[t.name] for t in c.get_terminals() if t.name in target_pos]
        return float(np.mean(ys)) if ys else 0.0
    for c in tree.get_nonterminals(order="postorder"):
        c.clades.sort(key=key)


def _leaf_pos(tree) -> dict[str, float]:
    return {leaf.name: float(i) for i, leaf in enumerate(tree.get_terminals())}


def _layout(tree):
    h = _heights(tree)
    H = h[id(tree.root)] or 1
    pos = {}
    for i, leaf in enumerate(tree.get_terminals()):
        pos[id(leaf)] = (1.0, float(i))
    for c in tree.get_nonterminals(order="postorder"):
        ys = [pos[id(ch)][1] for ch in c.clades]
        pos[id(c)] = (1.0 - h[id(c)] / H, (min(ys) + max(ys)) / 2)
    return pos


def _draw(ax, tree, pos, x0, width, mirror, colors, lw=1.6, support=False):
    def X(x):
        return x0 + (width - x * width if mirror else x * width)
    for c in tree.find_clades(order="preorder"):
        x, y = pos[id(c)]
        if not c.is_terminal():
            ys = [pos[id(ch)][1] for ch in c.clades]
            ax.plot([X(x), X(x)], [min(ys), max(ys)], color=SHARED, lw=lw, solid_capstyle="round")
            for ch in c.clades:
                cx, cy = pos[id(ch)]
                col = colors.get(id(ch), SHARED)
                ax.plot([X(x), X(cx)], [cy, cy], color=col, lw=lw if col == SHARED else lw + 1.2,
                        solid_capstyle="round")
                if support and not ch.is_terminal() and ch.confidence is not None:
                    ax.text(X(cx) - 0.004, cy - 0.15, f"{ch.confidence:.2f}".rstrip("0").rstrip("."),
                            fontsize=7, color=MUTED, ha="right", va="bottom")


def _edge_colors(tree, taxa, status: dict[int, str]) -> dict[int, str]:
    idx, full = taxa.index, taxa.full
    out = {}
    for c in tree.get_nonterminals():
        if c is tree.root:
            continue
        s = status.get(_mask(c, idx, full))
        if s == "conflict":
            out[id(c)] = CONFLICT
        elif s == "unresolved":
            out[id(c)] = UNRESOLVED
    return out


def tanglegram(tree_a, tree_b, taxa: TaxonSet, status_a: dict[int, str], status_b: dict[int, str],
               path: Path, label_a="A", label_b="B", outgroup=None, title=None) -> Path:
    """Two trees face to face; lines join the same taxon; edges missing from the other tree are colored."""
    a = prepare_for_drawing(tree_a, taxa, outgroup)
    b = prepare_for_drawing(tree_b, taxa, outgroup)
    for _ in range(3):  # a few alternating passes of child rotation reduce crossings
        _rotate(b, _leaf_pos(a))
        _rotate(a, _leaf_pos(b))
    _rotate(b, _leaf_pos(a))
    pa, pb = _layout(a), _layout(b)
    n = len(taxa)
    fig, ax = plt.subplots(figsize=(13, max(4, 0.26 * n + 1.6)))
    W, GAP = 0.26, 0.48
    _draw(ax, a, pa, 0.0, W, False, _edge_colors(a, taxa, status_a))
    _draw(ax, b, pb, 1 - W, W, True, _edge_colors(b, taxa, status_b))
    ya = {leaf.name: pa[id(leaf)][1] for leaf in a.get_terminals()}
    yb = {leaf.name: pb[id(leaf)][1] for leaf in b.get_terminals()}
    for nm in taxa.names:
        ax.text(W + 0.008, ya[nm], _pretty(nm), fontsize=8, style="italic", va="center", color=INK)
        ax.text(1 - W - 0.008, yb[nm], _pretty(nm), fontsize=8, style="italic", va="center", ha="right",
                color=INK)
        moved = abs(ya[nm] - yb[nm]) > 1.5  # shifted by more than a neighbour
        ax.plot([W + GAP / 2 - 0.035, 1 - W - GAP / 2 + 0.035], [ya[nm], yb[nm]],
                color=CONFLICT if moved else "#cbd5e1", lw=1.1 if moved else 0.8, alpha=0.9)
    ax.text(0, n + 0.2, label_a, fontsize=11, fontweight="bold", color=INK, va="bottom")
    ax.text(1, n + 0.2, label_b, fontsize=11, fontweight="bold", color=INK, va="bottom", ha="right")
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(n + 1.2, -1.0)
    ax.axis("off")
    handles = [Line2D([], [], color=SHARED, lw=2, label="edge in both trees"),
               Line2D([], [], color=CONFLICT, lw=3, label="split contradicted by the other tree"),
               Line2D([], [], color=UNRESOLVED, lw=3, label="split absent but compatible (polytomy)")]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.06), ncol=3, frameon=False,
              fontsize=9)
    if title:
        ax.set_title(title, loc="left", color=INK)
    return _save(fig, path)


def draw_tree(tree, taxa: TaxonSet, path: Path, title: str, outgroup=None, support=True) -> Path:
    t = prepare_for_drawing(tree, taxa, outgroup)
    t.ladderize()
    pos = _layout(t)
    n = len(taxa)
    fig, ax = plt.subplots(figsize=(8, max(3.5, 0.24 * n + 1.2)))
    _draw(ax, t, pos, 0.0, 0.62, False, {}, support=support)
    for leaf in t.get_terminals():
        ax.text(0.63, pos[id(leaf)][1], _pretty(leaf.name), fontsize=8, style="italic", va="center", color=INK)
    ax.set_xlim(-0.02, 1.0)
    ax.set_ylim(n, -1)
    ax.axis("off")
    ax.set_title(title, loc="left", color=INK)
    if support:
        ax.text(0, n - 0.2, "numbers = fraction of input trees containing the split", fontsize=8,
                color=MUTED, va="top")
    return _save(fig, path)


# ------------------------------------------------------------------ many trees


def rf_heatmap(D: np.ndarray, labels: list[str], order: list[int], path: Path, title: str,
               cbar_label: str = "Robinson–Foulds distance") -> Path:
    n = len(labels)
    Do = D[np.ix_(order, order)]
    size = min(11, max(4.5, 0.38 * n + 2.5))
    fig, ax = plt.subplots(figsize=(size + 1.2, size))
    im = ax.imshow(Do, cmap=BLUES, vmin=0, interpolation="nearest")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label(cbar_label, color=INK)
    cb.outline.set_visible(False)
    if n <= 60:
        lab = [labels[i] for i in order]
        ax.set_xticks(range(n), lab, rotation=90, fontsize=8)
        ax.set_yticks(range(n), lab, fontsize=8)
    else:
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel(f"{n} trees (clustered order)")
    if n <= 16:
        vmax = Do.max() or 1
        for i in range(n):
            for j in range(n):
                v = Do[i, j]
                txt = f"{v:.0f}" if float(v).is_integer() else f"{v:.2f}"
                ax.text(j, i, txt, ha="center", va="center", fontsize=8,
                        color="white" if v > 0.55 * vmax else INK)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title(title, loc="left", color=INK)
    return _save(fig, path)


def pcoa_plot(coords: np.ndarray, explained: np.ndarray, groups: list[str], path: Path, title: str,
              labels: list[str] | None = None) -> Path:
    fig, ax = plt.subplots(figsize=(7, 5.5))
    names = list(dict.fromkeys(groups))
    g = np.asarray(groups)
    for k, name in enumerate(names):
        sel = g == name
        many = sel.sum() > 20
        ax.scatter(coords[sel, 0], coords[sel, 1], s=18 if many else 70, alpha=0.55 if many else 0.95,
                   color=SERIES[k % len(SERIES)] if k < len(SERIES) else SERIES[-1],
                   edgecolor="white", linewidth=0.8 if many else 1.5, label=f"{name} (n={sel.sum()})", zorder=3)
    if labels is not None and len(labels) <= 20:
        for (x, y), lab in zip(coords, labels):
            ax.annotate(lab, (x, y), xytext=(5, 4), textcoords="offset points", fontsize=8, color=INK)
    ax.set_xlabel(f"PCoA 1 ({explained[0] * 100:.1f} %)")
    ax.set_ylabel(f"PCoA 2 ({explained[1] * 100:.1f} %)")
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    if len(names) > 1:
        ax.legend(frameon=False, fontsize=8, loc="best")
    ax.set_title(title, loc="left", color=INK)
    return _save(fig, path)


def trace_plot(series: dict[str, tuple[list[int], list[float]]], burnin: dict[str, int], path: Path,
               title: str, ylabel: str = "RF distance to consensus") -> Path:
    fig, ax = plt.subplots(figsize=(9, 3.8))
    for k, (name, (x, y)) in enumerate(series.items()):
        ax.plot(x, y, lw=1.0, color=SERIES[k % len(SERIES)], label=name, alpha=0.85)
    bmax = max(burnin.values()) if burnin else 0
    if bmax:
        ax.axvspan(0, bmax, color="#f3f4f6", zorder=0)
        ax.text(bmax / 2, ax.get_ylim()[1] * 0.97, "burn-in (discarded)", ha="center", va="top", fontsize=9, color=MUTED)
    ax.set_xlabel("tree index in file")
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", color=GRID, lw=0.6)
    if len(series) > 1:
        ax.legend(frameon=False, fontsize=8, ncol=min(4, len(series)), loc="upper center",
                  bbox_to_anchor=(0.5, -0.2))
    ax.set_title(title, loc="left", color=INK)
    return _save(fig, path)


def split_frequency_plot(rows: list[dict], threshold: float, path: Path, title: str, top: int = 25) -> Path:
    rows = rows[:top]
    labels = []
    for r in rows:
        s = r["split"]
        labels.append(s if len(s) <= 70 else s[:67] + "…}")
    vals = [r["frequency"] for r in rows]
    fig, ax = plt.subplots(figsize=(10, max(3, 0.3 * len(rows) + 1)))
    colors = [SERIES[0] if v > threshold or v >= 1 else "#cbd5e1" for v in vals]
    ax.barh(range(len(rows)), vals, color=colors, height=0.7)
    ax.set_yticks(range(len(rows)), [_pretty(x) for x in labels], fontsize=7)
    ax.invert_yaxis()
    ax.axvline(threshold, color=MUTED, ls="--", lw=1)
    ax.set_xlim(0, 1)
    ax.set_xlabel("fraction of trees containing the split")
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_title(title, loc="left", color=INK)
    return _save(fig, path)
