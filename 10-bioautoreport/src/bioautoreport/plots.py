"""Figures for the collect, rerun and table reports (same palette as tools 01-09)."""
from __future__ import annotations

import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#8b6fd6", "#6b7280", "#0e7490"]
INK, MUTED, GRID, NEUTRAL = "#1f2937", "#6b7280", "#e5e7eb", "#cbd5e1"
OK, BAD, WARN, ACCENT, LIGHT = "#2a9d8f", "#e4572e", "#f2a600", "#5b3fa8", "#efedf8"

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.titleweight": "bold",
                     "axes.titlesize": 12, "axes.spines.top": False, "axes.spines.right": False})

TOOL_COLOR = {"GenoQC": SERIES[0], "PhyloCompare": SERIES[2], "OrthologFinder": SERIES[1], "EvoRate": SERIES[3],
              "VariantScope": SERIES[4], "GeneNetwork": SERIES[5], "PromoterScan": SERIES[6],
              "ProteinStability": SERIES[8], "BioDataForge": SERIES[7]}


def _save(fig, path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


# --------------------------------------------------------------------------------------------- collect

def provenance_matrix(check: pd.DataFrame, path: Path) -> Path:
    """Runs × provenance items: green recorded, red missing, grey not applicable."""
    cols = [c for c in check.columns if c not in ("run", "tool")]
    m = check[cols]
    fig, ax = plt.subplots(figsize=(1.0 + 0.95 * len(cols), 0.9 + 0.24 * len(check)))
    for i, (_, row) in enumerate(m.iterrows()):
        for j, c in enumerate(cols):
            v = row[c]
            if c == "unhashed inputs":
                col, txt = (OK, "") if v == 0 else (BAD, str(int(v)))
            elif v is None or (isinstance(v, float) and np.isnan(v)):
                col, txt = NEUTRAL, "n/a"
            else:
                col, txt = (OK, "") if bool(v) else (BAD, "")
            ax.add_patch(plt.Rectangle((j + 0.05, i + 0.1), 0.9, 0.8, color=col, lw=0))
            if txt:
                ax.text(j + 0.5, i + 0.5, txt, ha="center", va="center", fontsize=7, color="white" if col != NEUTRAL
                        else INK)
    ax.set_xlim(0, len(cols))
    ax.set_ylim(len(check), 0)
    ax.set_xticks(np.arange(len(cols)) + 0.5)
    ax.set_xticklabels([textwrap.fill(c, 12) for c in cols], fontsize=8)
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(len(check)) + 0.5)
    ax.set_yticklabels([r.split("/")[-1] for r in check["run"]], fontsize=7.5)
    for lab, tool in zip(ax.get_yticklabels(), check["tool"]):
        lab.set_color(TOOL_COLOR.get(tool, INK))
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    ax.legend(handles=[Patch(color=OK, label="recorded"), Patch(color=BAD, label="missing"),
                       Patch(color=NEUTRAL, label="not applicable (command rebuilt)")],
              loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=3, frameon=False, fontsize=8)
    ax.set_title("What each report records about how it was made", pad=34)
    return _save(fig, path)


def lineage(lin: pd.DataFrame, run_tools: dict[str, str], runs_by_sha: dict[str, list[str]], path: Path,
            min_runs: int = 2) -> Path | None:
    """Tools on the left, the input files shared by two or more runs on the right; one line per run."""
    shared = lin[lin["runs"] >= min_runs].reset_index(drop=True)
    if shared.empty:
        return None
    tools = [t for t in TOOL_COLOR if t in set(run_tools.values())]
    ny = max(len(tools), len(shared))
    fig, ax = plt.subplots(figsize=(11, 0.9 + 0.42 * ny))
    ty = {t: (i + 0.5) * ny / len(tools) for i, t in enumerate(tools)}
    fy = {r.sha256_full: (i + 0.5) * ny / len(shared) for i, r in shared.iterrows()}
    counts: dict[tuple, int] = {}
    for sha in fy:
        for rid in runs_by_sha.get(sha, []):
            t = run_tools[rid]
            counts[(t, sha)] = counts.get((t, sha), 0) + 1
    for (t, sha), n in counts.items():
        x = np.linspace(0, 1, 50)
        y = ty[t] + (fy[sha] - ty[t]) * (3 * x ** 2 - 2 * x ** 3)
        ax.plot(0.18 + 0.52 * x, y, color=TOOL_COLOR.get(t, MUTED), lw=1.2 + 1.2 * n, alpha=0.75,
                solid_capstyle="round")
    for t, y in ty.items():
        ax.text(0.17, y, t, ha="right", va="center", fontsize=10, color=TOOL_COLOR.get(t, INK), fontweight="bold")
        ax.scatter([0.18], [y], s=60, color=TOOL_COLOR.get(t, INK), zorder=3)
    for _, r in shared.iterrows():
        y = fy[r.sha256_full]
        ax.scatter([0.70], [y], s=50 + 25 * r["runs"], color=ACCENT if r["tools"] > 1 else NEUTRAL, zorder=3,
                   edgecolor="white")
        size = f"{r['bytes'] / 1e3:,.0f} kB" if pd.notna(r["bytes"]) and r["bytes"] else "not on disk"
        copies = f", {r['copies']} copies" if r["copies"] > 1 else ""
        ax.text(0.715, y, f"{textwrap.shorten(r['file'], 52)}", va="center", fontsize=8.5, color=INK)
        ax.text(0.715, y - 0.32, f"{r['sha256']}… · {size} · {r['runs']} runs{copies}", va="center", fontsize=7,
                color=MUTED)
    ax.set_xlim(0, 1.08)
    ax.set_ylim(ny, -0.2)
    ax.axis("off")
    ax.set_title("Data lineage: inputs read by more than one run (purple: by more than one tool)", loc="left")
    return _save(fig, path)


def versions(vt: pd.DataFrame, now: dict, path: Path) -> Path | None:
    """Library versions per tool, coloured where they differ from the environment the report runs in."""
    libs = [c for c in vt.columns if c not in ("run", "tool", "tool version")]
    if not libs:
        return None
    g = vt.groupby("tool", sort=False)[libs].agg(lambda s: " / ".join(sorted({str(x) for x in s if pd.notna(x)}))
                                                 or None)
    fig, ax = plt.subplots(figsize=(1.6 + 1.25 * len(libs), 0.8 + 0.42 * len(g)))
    for i, (tool, row) in enumerate(g.iterrows()):
        for j, lib in enumerate(libs):
            v = row[lib]
            if v is None or (isinstance(v, float) and np.isnan(v)) or v == "":
                v = None
            if not v:
                col, txt = "#f9fafb", "not recorded"
            else:
                col = LIGHT if str(now.get(lib)) == v else "#fde7e1"
                txt = v
            ax.add_patch(plt.Rectangle((j + 0.04, i + 0.08), 0.92, 0.84, color=col, lw=0))
            ax.text(j + 0.5, i + 0.5, txt, ha="center", va="center", fontsize=8.5 if v else 7,
                    color=INK if v else MUTED)
    ax.set_xlim(0, len(libs))
    ax.set_ylim(len(g), 0)
    ax.set_xticks(np.arange(len(libs)) + 0.5)
    ax.set_xticklabels([f"{lib}\nnow {now.get(lib) or '–'}" for lib in libs], fontsize=8.5)
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(len(g)) + 0.5)
    ax.set_yticklabels(g.index, fontsize=9.5)
    for lab in ax.get_yticklabels():
        lab.set_color(TOOL_COLOR.get(lab.get_text(), INK))
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    ax.legend(handles=[Patch(color=LIGHT, label="same as this environment"),
                       Patch(color="#fde7e1", label="different from this environment")],
              loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=2, frameon=False, fontsize=8)
    ax.set_title("Software the reports were produced with", pad=30)
    return _save(fig, path)


def inputs_status(it: pd.DataFrame, path: Path) -> Path | None:
    if it.empty:
        return None
    order = ["match", "changed", "missing", "unresolved"]
    colors = {"match": OK, "changed": BAD, "missing": WARN, "unresolved": NEUTRAL}
    t = it.groupby(["tool", "on disk"]).size().unstack(fill_value=0).reindex(columns=order, fill_value=0)
    t = t.reindex([x for x in TOOL_COLOR if x in t.index])
    fig, ax = plt.subplots(figsize=(8.5, 0.7 + 0.38 * len(t)))
    left = np.zeros(len(t))
    for c in order:
        v = t[c].to_numpy()
        if v.sum() == 0:
            continue
        ax.barh(range(len(t)), v, left=left, color=colors[c], label={"match": "SHA-256 matches the file on disk",
                                                                      "changed": "file changed since the report",
                                                                      "missing": "not on disk (large data, fetch "
                                                                                 "script)",
                                                                      "unresolved": "not found"}[c], height=0.6)
        for i, (x, w) in enumerate(zip(left, v)):
            if w:
                ax.text(x + w / 2, i, str(int(w)), ha="center", va="center", fontsize=8, color="white")
        left += v
    ax.set_yticks(range(len(t)))
    ax.set_yticklabels(t.index)
    ax.invert_yaxis()
    ax.set_xlabel("input files named in the reports")
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.12 - 0.5 / len(t)), ncol=2)
    ax.set_title("Are the inputs still the files the reports were made from?", loc="left")
    return _save(fig, path)


# ----------------------------------------------------------------------------------------------- rerun

def rerun_summary(rows: pd.DataFrame, path: Path) -> Path | None:
    """One line per rerun: share of JSON values identical / within tolerance / different; time and max drift."""
    d = rows[rows["status"] == "rerun"].reset_index(drop=True)
    if d.empty:
        return None
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 0.8 + 0.34 * len(d)), sharey=True,
                                  gridspec_kw={"width_ratios": [2.2, 1]})
    y = np.arange(len(d))
    tot = d["values compared"].replace(0, np.nan)
    parts = [("identical", OK, "identical"), ("within tolerance", "#8fd3c7", "within tolerance"),
             ("different", BAD, "different")]
    left = np.zeros(len(d))
    for col, color, lab in parts:
        v = (d[col] / tot).fillna(0).to_numpy() * 100
        ax.barh(y, v, left=left, color=color, height=0.62, label=lab)
        left += v
    ax.set_yticks(y)
    ax.set_yticklabels(d["run"].str.split("/").str[-1], fontsize=8)
    for lab, tool in zip(ax.get_yticklabels(), d["tool"]):
        lab.set_color(TOOL_COLOR.get(tool, INK))
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of the values in the JSON report")
    ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.06 - 0.6 / len(d)))
    ax.set_title("Same command, same inputs, today: is the report the same?", loc="left")
    mr = d["max relative difference"].fillna(0).to_numpy()
    xs = np.where(mr > 0, mr, 1e-16)
    ax2.scatter(xs, y, color=[BAD if v > 1e-6 else (OK if v == 0 else "#8fd3c7") for v in mr], s=36, zorder=3)
    ax2.set_xscale("log")
    ax2.set_xlim(3e-18, 1)
    ax2.axvline(1e-6, color=MUTED, lw=0.8, ls="--")
    ax2.text(1.2e-6, -0.6, "tolerance", fontsize=7, color=MUTED)
    ax2.set_xticks([1e-16, 1e-12, 1e-9, 1e-6, 1e-3])
    ax2.set_xticklabels(["0", "1e-12", "1e-9", "1e-6", "1e-3"], fontsize=8)
    ax2.set_xlabel("largest relative difference")
    for i, s in enumerate(d["seconds"]):
        ax2.text(0.7, i, f"{s:.0f} s", fontsize=7, color=MUTED, va="center", ha="right")
    ax2.grid(axis="x", color=GRID, lw=0.6)
    return _save(fig, path)


# ----------------------------------------------------------------------------------------------- table

def distributions(df: pd.DataFrame, cols: list[str], path: Path, group: str | None = None, max_cols: int = 12,
                  title: str = "") -> Path | None:
    from .tablestats import as_numeric
    cols = cols[:max_cols]
    if not cols:
        return None
    nc = min(4, len(cols))
    nr = int(np.ceil(len(cols) / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(3.2 * nc, 2.4 * nr), squeeze=False)
    groups = None
    if group:
        vc = df[group].astype("string").value_counts()
        groups = [g for g in sorted(vc.index, key=str) if vc[g] >= 3][:9]
    for ax, c in zip(axes.flat, cols):
        x = as_numeric(df[c])
        fin = x.dropna()
        if fin.empty:
            ax.axis("off")
            continue
        lo, hi = np.percentile(fin, [0.5, 99.5])
        if lo == hi:
            lo, hi = fin.min() - 0.5, fin.max() + 0.5
        bins = np.linspace(lo, hi, 31)
        if groups:
            for i, gname in enumerate(groups):
                v = x[(df[group].astype("string") == gname)].dropna()
                ax.hist(v.clip(lo, hi), bins=bins, histtype="step", lw=1.3, color=SERIES[i % len(SERIES)],
                        density=True, label=str(gname))
        else:
            ax.hist(fin.clip(lo, hi), bins=bins, color=ACCENT, alpha=0.85)
            ax.axvline(fin.median(), color=INK, lw=1, ls="--")
        ax.set_title(textwrap.shorten(str(c), 34), fontsize=9.5)
        ax.tick_params(labelsize=7.5)
        ax.set_yticks([])
    for ax in list(axes.flat)[len(cols):]:
        ax.axis("off")
    if groups:
        h, lab = axes.flat[0].get_legend_handles_labels()
        fig.legend(h, lab, loc="lower center", ncol=min(9, len(groups)), frameon=False, fontsize=8,
                   bbox_to_anchor=(0.5, -0.03))
    fig.suptitle(title or "Distributions (0.5–99.5 percentile range)", fontsize=12, fontweight="bold", x=0.01,
                 ha="left")
    fig.tight_layout()
    return _save(fig, path)


def correlation_heatmap(rho: pd.DataFrame, path: Path, title: str = "") -> Path | None:
    if rho.shape[0] < 2:
        return None
    r = rho.fillna(0)
    try:
        from scipy.cluster.hierarchy import leaves_list, linkage
        from scipy.spatial.distance import squareform
        dist = np.clip(1 - np.abs(r.to_numpy()), 0, None)
        np.fill_diagonal(dist, 0)
        order = leaves_list(linkage(squareform(dist, checks=False), "average"))
        r = r.iloc[order, order]
    except (ValueError, ImportError):
        pass
    n = len(r)
    fig, ax = plt.subplots(figsize=(1.5 + 0.42 * n, 1.2 + 0.4 * n))
    im = ax.imshow(r.to_numpy(), cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels([textwrap.shorten(str(c), 22) for c in r.columns], rotation=90, fontsize=8)
    ax.set_yticklabels([textwrap.shorten(str(c), 22) for c in r.index], fontsize=8)
    if n <= 18:
        for i in range(n):
            for j in range(n):
                v = r.iat[i, j]
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6.5,
                        color="white" if abs(v) > 0.6 else INK)
    fig.colorbar(im, ax=ax, fraction=0.035, label="Spearman ρ")
    ax.set_title(title or "Rank correlations (clustered)", loc="left")
    return _save(fig, path)


def group_panels(df: pd.DataFrame, group: str, cols: list[str], path: Path, title: str = "",
                 max_cols: int = 6) -> Path | None:
    from .tablestats import as_numeric
    cols = cols[:max_cols]
    if not cols:
        return None
    vc = df[group].astype("string").value_counts()
    groups = [g for g in sorted(vc.index, key=str) if vc[g] >= 3][:12]
    nc = min(3, len(cols))
    nr = int(np.ceil(len(cols) / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(4.4 * nc, 3.2 * nr), squeeze=False)
    rng = np.random.default_rng(1)
    for ax, c in zip(axes.flat, cols):
        x = as_numeric(df[c])
        data = [x[df[group].astype("string") == g].dropna().to_numpy() for g in groups]
        bp = ax.boxplot(data, widths=0.55, showfliers=False, patch_artist=True, medianprops={"color": INK})
        for i, (patch, v) in enumerate(zip(bp["boxes"], data)):
            patch.set_facecolor(SERIES[i % len(SERIES)])
            patch.set_alpha(0.25)
            if len(v):
                sub = v if len(v) <= 400 else rng.choice(v, 400, replace=False)
                ax.scatter(i + 1 + rng.uniform(-0.18, 0.18, len(sub)), sub, s=5, alpha=0.5,
                           color=SERIES[i % len(SERIES)], lw=0)
        ax.set_xticks(range(1, len(groups) + 1))
        ax.set_xticklabels([textwrap.shorten(str(g), 14) for g in groups], fontsize=8,
                           rotation=30 if len(groups) > 5 else 0, ha="right" if len(groups) > 5 else "center")
        ax.set_title(textwrap.shorten(str(c), 40), fontsize=10)
        ax.tick_params(axis="y", labelsize=8)
        ax.grid(axis="y", color=GRID, lw=0.6)
    for ax in list(axes.flat)[len(cols):]:
        ax.axis("off")
    fig.suptitle(title or f"Largest differences by {group}", fontsize=12, fontweight="bold", x=0.01,
                 ha="left")
    fig.tight_layout()
    return _save(fig, path)


def target_panels(df: pd.DataFrame, target: str, tt: pd.DataFrame, path: Path, group: str | None = None,
                  max_cols: int = 6) -> Path | None:
    from .tablestats import as_numeric
    if tt.empty:
        return None
    rows = tt.head(max_cols)
    nc = min(3, len(rows))
    nr = int(np.ceil(len(rows) / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(4.2 * nc, 3.3 * nr), squeeze=False)
    y = as_numeric(df[target])
    gser = df[group].astype("string") if group else None
    gl = sorted(gser.dropna().unique(), key=str)[:9] if group else []
    for ax, (_, r) in zip(axes.flat, rows.iterrows()):
        x = as_numeric(df[r["column"]])
        if group:
            for i, gname in enumerate(gl):
                m = gser == gname
                ax.scatter(x[m], y[m], s=12, alpha=0.7, color=SERIES[i % len(SERIES)], lw=0, label=str(gname))
        else:
            ax.scatter(x, y, s=10, alpha=0.6, color=ACCENT, lw=0)
        ax.set_xlabel(textwrap.shorten(str(r["column"]), 36), fontsize=8.5)
        ax.set_ylabel(target, fontsize=8.5)
        ax.set_title(f"ρ = {r['spearman_rho']:.2f}, q {'< 1e-300' if r['q'] == 0 else '= ' + format(r['q'], '.2g')}, n = {int(r['n'])}", fontsize=9)
        ax.tick_params(labelsize=7.5)
    for ax in list(axes.flat)[len(rows):]:
        ax.axis("off")
    if group and gl:
        h, lab = axes.flat[0].get_legend_handles_labels()
        fig.legend(h, lab, loc="lower center", ncol=min(5, len(gl)), frameon=False, fontsize=7.5,
                   bbox_to_anchor=(0.5, -0.06))
    fig.suptitle(f"What goes with {target}", fontsize=12, fontweight="bold", x=0.01, ha="left")
    fig.tight_layout()
    return _save(fig, path)
