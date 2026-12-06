"""Figures: degree distribution, centrality correlations, hub map, modules, roles, robustness, gene sets."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import networkx as nx  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

# same palette as the other tools of the toolbox (fixed categorical order)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#8b6fd6", "#6b7280", "#0e7490"]
INK, MUTED, GRID, NEUTRAL = "#1f2937", "#6b7280", "#e5e7eb", "#cbd5e1"
CLASS_COLORS = {"hub-bottleneck": "#e4572e", "hub (not bottleneck)": "#257de0", "bottleneck (not hub)": "#f2a600",
                "other": "#cbd5e1"}
STRATEGY_COLORS = {"degree": "#257de0", "betweenness": "#f47230", "random": "#6b7280"}
DIVERGING = LinearSegmentedColormap.from_list("div", ["#b2182b", "#f4a582", "#f7f7f7", "#92c5de", "#2166ac"])

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.titleweight": "bold",
                     "axes.titlesize": 12, "axes.spines.top": False, "axes.spines.right": False})


def _save(fig, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def degree_plot(dist: pd.DataFrame, fit: dict, path: Path) -> Path:
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4))
    a1.bar(dist.degree.clip(upper=60), dist.nodes, width=0.85, color=SERIES[0])
    a1.set_xlabel("degree (60 = 60 or more)")
    a1.set_ylabel("genes")
    a1.set_title("How many partners each gene has")
    a2.loglog(dist.degree, dist.ccdf, "o", ms=3.5, color=SERIES[0], mec="white", mew=0.4, label="observed")
    if fit.get("alpha"):
        k0 = fit["kmin"]
        ks = np.logspace(np.log10(k0), np.log10(dist.degree.max()), 50)
        at = dist.loc[dist.degree >= k0, "ccdf"].iloc[0]
        a2.loglog(ks, at * (ks / k0) ** (1 - fit["alpha"]), color=SERIES[1], lw=2,
                  label=f"power-law tail, α = {fit['alpha']:.2f} (k ≥ {k0}, KS {fit['ks']:.3f})")
    a2.set_xlabel("degree k")
    a2.set_ylabel("fraction of genes with degree ≥ k")
    a2.set_title("Degree distribution, log-log")
    a2.legend(frameon=False, fontsize=8.5)
    a2.grid(alpha=0.3, which="major", color=GRID)
    return _save(fig, path)


def correlation_heatmap(corr: pd.DataFrame, path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    im = ax.imshow(corr.to_numpy(), cmap=DIVERGING, vmin=-1, vmax=1)
    ax.set_xticks(range(len(corr)), corr.columns, rotation=40, ha="right")
    ax.set_yticks(range(len(corr)), corr.index)
    for i in range(len(corr)):
        for j in range(len(corr)):
            v = corr.iat[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8, color="white" if abs(v) > 0.6 else INK)
    ax.set_title("Spearman correlation between centralities")
    fig.colorbar(im, ax=ax, shrink=0.8, label="ρ")
    ax.spines[:].set_visible(False)
    return _save(fig, path)


def hub_scatter(nodes: pd.DataFrame, path: Path, label: int = 12) -> Path:
    fig, ax = plt.subplots(figsize=(7.8, 5.6))
    for cls in ["other", "bottleneck (not hub)", "hub (not bottleneck)", "hub-bottleneck"]:
        t = nodes[nodes.hub_class == cls]
        ax.scatter(t.degree, t.betweenness + 1e-7, s=10 if cls == "other" else 18, c=CLASS_COLORS[cls],
                   label=f"{cls} ({len(t):,})", edgecolors="white", linewidths=0.3, alpha=0.9)
    ax.set_xscale("log")
    ax.set_yscale("log")
    top = nodes.sort_values("mean_rank").head(label)
    for g, r in top.iterrows():
        ax.annotate(str(g), (r.degree, r.betweenness + 1e-7), fontsize=7.5, color=INK, xytext=(3, 3),
                    textcoords="offset points")
    ax.set_xlabel("degree (log)")
    ax.set_ylabel("betweenness (log)")
    ax.set_title("Hubs (many partners) and bottlenecks (on many shortest paths)")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.grid(alpha=0.3, color=GRID)
    return _save(fig, path)


def hub_network(g: nx.Graph, nodes: pd.DataFrame, member: dict, path: Path, top: int = 40, seed: int = 1) -> Path:
    """The ``top`` genes by mean centrality rank and the links among them, coloured by module."""
    keep = list(nodes.sort_values("mean_rank").index[:top])
    from .metrics import induced
    sub = induced(g, keep)
    pos = nx.spring_layout(sub, seed=seed, k=1.2 / np.sqrt(max(1, len(keep))), weight="weight")
    mods = [m for m, _ in pd.Series([member.get(v, 0) for v in keep]).value_counts().items()]
    col = {m: SERIES[i] if i < len(SERIES) - 1 else NEUTRAL for i, m in enumerate(mods)}
    fig, ax = plt.subplots(figsize=(9, 7.2))
    keep = [v for v in keep if v in sub]
    nx.draw_networkx_edges(sub, pos, ax=ax, edge_color=NEUTRAL, width=0.6, alpha=0.8)
    deg = nodes.loc[keep, "degree"].to_numpy(float)
    size = 80 + 900 * (deg - deg.min()) / max(1.0, deg.max() - deg.min())
    nx.draw_networkx_nodes(sub, pos, ax=ax, nodelist=keep, node_size=size, node_color=[col[member.get(v, 0)] for v in keep],
                           edgecolors="white", linewidths=1.2)
    nx.draw_networkx_labels(sub, pos, ax=ax, font_size=7.5, font_color=INK)
    for m in mods[:len(SERIES) - 1]:
        ax.scatter([], [], c=col[m], s=60, label=f"module {m}" if m else "small modules")
    if len(mods) > len(SERIES) - 1:
        ax.scatter([], [], c=NEUTRAL, s=60, label=f"{len(mods) - len(SERIES) + 1} other modules")
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1, 1), title="Louvain module",
              title_fontsize=8.5)
    ax.set_title(f"The {len(keep)} most central genes (size = degree, links among them only)")
    ax.axis("off")
    return _save(fig, path)


def module_sizes(mods: pd.DataFrame, path: Path, top: int = 25) -> Path:
    t = mods.head(top).iloc[::-1]
    fig, ax = plt.subplots(figsize=(9, max(3.5, 0.3 * len(t) + 1)))
    ax.barh([f"M{m}" for m in t.module], t.genes, color=SERIES[0], height=0.7)
    for y, (n, lab) in enumerate(zip(t.genes, t.top_genes)):
        ax.text(n, y, f"  {lab}", va="center", fontsize=7.2, color=MUTED)
    ax.set_xlabel("genes in module")
    ax.set_title("Largest modules and their best-connected genes")
    ax.set_xlim(0, t.genes.max() * 1.9)
    return _save(fig, path)


def role_plot(roles: pd.DataFrame, nodes: pd.DataFrame, path: Path, label: int = 10) -> Path:
    r = roles.dropna(subset=["within_z"])
    fig, ax = plt.subplots(figsize=(7.4, 5.2))
    hub = r.within_z >= 2.5
    ax.scatter(r.participation[~hub], r.within_z[~hub], s=6, c=NEUTRAL, label="non-hubs")
    ax.scatter(r.participation[hub & (r.participation <= 0.3)], r.within_z[hub & (r.participation <= 0.3)], s=16,
               c=SERIES[0], label="provincial hubs", edgecolors="white", linewidths=0.3)
    ax.scatter(r.participation[hub & (r.participation > 0.3)], r.within_z[hub & (r.participation > 0.3)], s=16,
               c=SERIES[1], label="connector / kinless hubs", edgecolors="white", linewidths=0.3)
    ax.axhline(2.5, color=MUTED, lw=0.8, ls="--")
    ax.axvline(0.3, color=MUTED, lw=0.8, ls=":")
    top = r[hub].sort_values("within_z", ascending=False).head(label)
    for g, row in top.iterrows():
        ax.annotate(str(g), (row.participation, row.within_z), fontsize=7.2, color=INK, xytext=(3, 2),
                    textcoords="offset points")
    ax.set_xlabel("participation coefficient P (0 = all links inside the module)")
    ax.set_ylabel("within-module degree z")
    ax.set_title("Role of each gene inside its module")
    ax.legend(frameon=False, fontsize=8)
    return _save(fig, path)


def robustness_plot(curves: pd.DataFrame, path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    for s, t in curves.groupby("strategy", sort=False):
        c = STRATEGY_COLORS.get(s, SERIES[len(STRATEGY_COLORS) % len(SERIES)])
        lab = "random failure" if s == "random" else f"attack by {s}"
        ax.plot(100 * t.removed_fraction, t.lcc_fraction, color=c, lw=2, label=lab)
        if s == "random" and "lcc_sd" in t:
            ax.fill_between(100 * t.removed_fraction, t.lcc_fraction - t.lcc_sd, t.lcc_fraction + t.lcc_sd,
                            color=c, alpha=0.15, lw=0)
    ax.set_xlabel("genes removed (%)")
    ax.set_ylabel("largest component (fraction of all genes)")
    ax.set_ylim(0, 1.02)
    ax.set_title("Largest component as genes are removed: targeted vs random")
    ax.legend(frameon=False, fontsize=8.5)
    ax.grid(alpha=0.3, color=GRID)
    return _save(fig, path)


def geneset_auc(tests: pd.DataFrame, path: Path) -> Path:
    sets = list(dict.fromkeys(tests.gene_set))
    metrics = list(dict.fromkeys(tests.metric))
    fig, ax = plt.subplots(figsize=(8.6, 0.42 * len(metrics) * max(1, len(sets)) / 1.6 + 1.6))
    h = 0.8 / len(sets)
    for i, s in enumerate(sets):
        t = tests[tests.gene_set == s].set_index("metric").loc[metrics]
        y = np.arange(len(metrics)) + i * h
        ax.barh(y, t.auc - 0.5, left=0.5, height=h * 0.9, color=SERIES[i], label=s)
        for yy, v in zip(y, t.auc):
            ax.text(v + (0.005 if v >= 0.5 else -0.005), yy, f"{v:.2f}", va="center",
                    ha="left" if v >= 0.5 else "right", fontsize=7.5, color=INK)
    ax.axvline(0.5, color=MUTED, lw=1)
    ax.set_yticks(np.arange(len(metrics)) + h * (len(sets) - 1) / 2, metrics)
    ax.invert_yaxis()
    lo = min(0.35, tests.auc.min() - 0.05)
    hi = max(0.65, tests.auc.max() + 0.06)
    ax.set_xlim(lo, hi)
    ax.set_xlabel("AUC: chance that a gene of the set is more central than a background gene (0.5 = no difference)")
    ax.set_title("Are the genes of each set more central than the background?")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")
    return _save(fig, path)


def degree_bin_plot(bins: pd.DataFrame, sets: list[str], path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(8.4, 4))
    w = 0.8 / max(1, len(sets))
    x = np.arange(len(bins))
    for i, s in enumerate(sets):
        ax.bar(x + i * w - 0.4 + w / 2, 100 * bins[s], width=w * 0.92, color=SERIES[i], label=s)
    ax.set_xticks(x, [f"D{b}\n{r}" for b, r in zip(bins.bin, bins.degree_range)], fontsize=7.5)
    ax.set_xlabel("degree decile (D1 = least connected; degree range below)")
    ax.set_ylabel("% of genes in the bin")
    ax.set_title("Gene-set membership along the degree scale")
    ax.legend(frameon=False, fontsize=8.5)
    return _save(fig, path)


def compare_plot(rows: pd.DataFrame, labels: tuple[str, str], path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(6.6, 5.6))
    both = rows.hub_1 & rows.hub_2
    only = rows.hub_1 ^ rows.hub_2
    ax.scatter(rows.degree_1[~(both | only)] + 1, rows.degree_2[~(both | only)] + 1, s=5, c=NEUTRAL,
               label="neither top set")
    ax.scatter(rows.degree_1[only] + 1, rows.degree_2[only] + 1, s=10, c=SERIES[3], label="hub in one only")
    ax.scatter(rows.degree_1[both] + 1, rows.degree_2[both] + 1, s=14, c=SERIES[0], label="hub in both")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(f"degree + 1 in {labels[0]}")
    ax.set_ylabel(f"degree + 1 in {labels[1]}")
    ax.set_title("Same genes, two networks")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.3, color=GRID)
    return _save(fig, path)


def module_map(g: nx.Graph, member: dict, mods: pd.DataFrame, path: Path, top: int = 16, seed: int = 1) -> Path:
    """The whole network seen from above: modules on a circle (area = genes), chords = links between modules."""
    keep = list(mods.sort_values("genes", ascending=False).module[:top])
    ks = set(keep)
    between: dict = {}
    for a, b in g.edges:
        ma, mb = member.get(a, 0), member.get(b, 0)
        if ma != mb and ma in ks and mb in ks:
            k = (min(ma, mb), max(ma, mb))
            between[k] = between.get(k, 0) + 1
    info = mods.set_index("module")
    ang = {m: np.pi / 2 - 2 * np.pi * i / len(keep) for i, m in enumerate(keep)}
    pos = {m: (np.cos(a), np.sin(a)) for m, a in ang.items()}
    fig, ax = plt.subplots(figsize=(10.5, 10.5))
    wmax = max(between.values()) if between else 1
    for (a, b), w in sorted(between.items(), key=lambda t: t[1]):
        if w < 0.03 * wmax:
            continue
        (x0, y0), (x1, y1) = pos[a], pos[b]
        t = np.linspace(0, 1, 40)                      # quadratic Bezier bent towards the centre
        cx, cy = 0.15 * (x0 + x1), 0.15 * (y0 + y1)
        xs = (1 - t) ** 2 * x0 + 2 * (1 - t) * t * cx + t ** 2 * x1
        ys = (1 - t) ** 2 * y0 + 2 * (1 - t) * t * cy + t ** 2 * y1
        ax.plot(xs, ys, color="#94a3b8", lw=0.3 + 9 * w / wmax, alpha=0.25 + 0.55 * w / wmax, zorder=1,
                solid_capstyle="round")
    size = np.array([info.loc[m, "genes"] for m in keep], float)
    colors = [SERIES[i] if i < len(SERIES) - 1 else "#94a3b8" for i in range(len(keep))]
    ax.scatter([pos[m][0] for m in keep], [pos[m][1] for m in keep], s=80 + 3200 * size / size.max(), c=colors,
               edgecolors="white", linewidths=2, zorder=2)
    for m in keep:
        a = ang[m]
        r = 1.22 + 0.10 * np.sqrt(info.loc[m, "genes"] / size.max())
        genes = ", ".join(str(info.loc[m, "top_genes"]).split(", ")[:3])
        ha = "left" if np.cos(a) > 0.2 else ("right" if np.cos(a) < -0.2 else "center")
        ax.text(r * np.cos(a), r * np.sin(a), f"M{m} · {int(info.loc[m, 'genes']):,} genes\n{genes}", fontsize=8,
                color=INK, ha=ha, va="center", zorder=3)
    ax.set_xlim(-1.9, 1.9)
    ax.set_ylim(-1.75, 1.75)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(f"The network seen from above: its {len(keep)} largest modules\n"
                 "circle area = genes in the module · chord width = links between two modules", fontsize=11.5)
    return _save(fig, path)


def geneset_network(g: nx.Graph, nodes: pd.DataFrame, member: dict, genes, name: str, path: Path,
                    max_nodes: int = 150, per_module: int = 25, label: int = 4, seed: int = 1) -> Path | None:
    """Links among the best-connected genes of a set, coloured by module, sized by degree in the whole network."""
    present = [v for v in genes if v in g]
    if len(present) < 3:
        return None
    # best-connected genes, at most ``per_module`` from one module, so one dense complex (the
    # ribosome, for essential genes) does not fill the whole picture
    ranked = nodes.loc[present].sort_values(["degree", "betweenness"], ascending=False)
    taken: dict = {}
    chosen = []
    for v in ranked.index:
        m = member.get(v, 0)
        if taken.get(m, 0) < per_module:
            chosen.append(v)
            taken[m] = taken.get(m, 0) + 1
        if len(chosen) >= max_nodes:
            break
    from .metrics import induced
    sub = induced(g, chosen)
    sub.remove_nodes_from([v for v in list(sub) if sub.degree(v) == 0])
    if sub.number_of_nodes() < 3:
        return None
    vs = list(sub)
    pos = nx.spring_layout(sub, seed=seed, k=1.5 / np.sqrt(len(vs)), iterations=200)
    mods = [m for m, _ in pd.Series([member.get(v, 0) for v in vs]).value_counts().items()]
    col = {m: SERIES[i] if i < len(SERIES) - 1 else NEUTRAL for i, m in enumerate(mods)}
    fig, ax = plt.subplots(figsize=(11, 9))
    nx.draw_networkx_edges(sub, pos, ax=ax, edge_color=NEUTRAL, width=0.4, alpha=0.6)
    deg = nodes.loc[vs, "degree"].to_numpy(float)
    nx.draw_networkx_nodes(sub, pos, ax=ax, nodelist=vs, node_size=20 + 380 * deg / deg.max(),
                           node_color=[col[member.get(v, 0)] for v in vs], edgecolors="white", linewidths=0.8)
    top = set()
    for m in mods:                                     # label the best-connected genes of every module
        in_m = [v for v in vs if member.get(v, 0) == m]
        top |= set(nodes.loc[in_m].sort_values("degree", ascending=False).index[:label])
    nx.draw_networkx_labels(sub, pos, labels={v: v for v in vs if v in top}, ax=ax, font_size=7, font_color=INK)
    for m in mods[:len(SERIES) - 1]:
        ax.scatter([], [], c=col[m], s=60, label=f"module {m}" if m else "small modules")
    if len(mods) > len(SERIES) - 1:
        ax.scatter([], [], c=NEUTRAL, s=60, label=f"{len(mods) - len(SERIES) + 1} other modules")
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1, 1), title="Louvain module",
              title_fontsize=8.5)
    ax.set_title(f"{name}: {len(vs)} best-connected genes of the set (at most {per_module} per module) and their links\n"
                 f"size = degree in the whole network · colour = module · labels = top {label} per module")
    ax.axis("off")
    return _save(fig, path)
