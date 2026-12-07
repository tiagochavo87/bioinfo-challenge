"""Figures for the contigs, annotation and variants reports."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from .contigs import name_key  # noqa: E402

# palette shared with the other tools of the toolbox
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#8b6fd6", "#6b7280", "#0e7490"]
INK, MUTED, GRID, NEUTRAL = "#1f2937", "#6b7280", "#e5e7eb", "#cbd5e1"
OK, BAD, WARN, RENAMED, ABSENT = "#2a9d8f", "#e4572e", "#f2a600", "#257de0", "#e5e7eb"

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.titleweight": "bold",
                     "axes.titlesize": 12, "axes.spines.top": False, "axes.spines.right": False})

STATUS_COLOR = {"ok": OK, "no start codon": WARN, "no stop codon": "#ee7fac", "internal stop": BAD,
                "length not a multiple of 3": "#8b6fd6", "sequence missing": NEUTRAL}


def _save(fig, path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


# ----------------------------------------------------------------------------------------------- contigs

def contig_grid(tables: dict[str, pd.DataFrame], reference: str, path: Path, title: str = "") -> Path:
    """Rows: contigs (by what their name means); columns: sources; colour: is it the reference's sequence?"""
    labels = list(tables)
    ref = tables[reference]
    rows, seen = [], set()
    for n in ref.name:
        k = name_key(n)
        if k not in seen:
            rows.append(k)
            seen.add(k)
    for lab in labels:
        for n in tables[lab].name:
            k = name_key(n)
            if k not in seen:
                rows.append(k)
                seen.add(k)
    ref_by_key = {name_key(n): (n, d) for n, d in zip(ref.name, ref.sha512t24u)}
    fig, ax = plt.subplots(figsize=(1.9 * len(labels) + 2.2, 0.34 * len(rows) + 1.6))
    for j, lab in enumerate(labels):
        t = tables[lab]
        by_key = {name_key(n): (n, d, ln) for n, d, ln in zip(t.name, t.sha512t24u, t.length)}
        by_dig = {d: n for n, d in zip(t.name, t.sha512t24u)}
        for i, k in enumerate(rows):
            rn, rd = ref_by_key.get(k, (None, None))
            if rd and rd in by_dig:
                nm = by_dig[rd]
                col = OK if nm == rn else RENAMED
                txt = nm
            elif k in by_key:
                nm, d, ln = by_key[k]
                col = BAD if rd else NEUTRAL
                txt = f"{nm}  ({ln:,} bp)" if rd else nm
            else:
                col, txt = ABSENT, "–"
            ax.add_patch(plt.Rectangle((j + 0.04, i + 0.08), 0.92, 0.84, color=col, lw=0))
            ax.text(j + 0.5, i + 0.5, txt, ha="center", va="center", fontsize=7.5,
                    color="white" if col in (OK, BAD, RENAMED) else INK)
    ax.set_xlim(0, len(labels))
    ax.set_ylim(len(rows), 0)
    ax.set_xticks(np.arange(len(labels)) + 0.5, labels, rotation=0, fontsize=9)
    ax.xaxis.tick_top()
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.legend(handles=[Patch(color=OK, label=f"same sequence and name as {reference}"),
                       Patch(color=RENAMED, label="same sequence, other name"),
                       Patch(color=BAD, label="name means the same contig, sequence differs"),
                       Patch(color=NEUTRAL, label=f"not in {reference}"), Patch(color=ABSENT, label="absent")],
              loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=2, fontsize=8, frameon=False)
    ax.set_title(title or "Contigs across sources", pad=24)
    return _save(fig, path)


def pair_matrix(pairs: pd.DataFrame, labels: list[str], path: Path, title: str = "") -> Path:
    n = len(labels)
    m = np.full((n, n), 100.0)
    tot = {}
    for r in pairs.itertuples():
        tot[r.source_a] = r.sequences_a
        tot[r.source_b] = r.sequences_b
    idx = {lab: i for i, lab in enumerate(labels)}
    shared = np.zeros((n, n), dtype=int)
    for r in pairs.itertuples():
        i, j = idx[r.source_a], idx[r.source_b]
        shared[i, j] = shared[j, i] = r.shared_sequences
        m[i, j] = m[j, i] = 100 * r.shared_sequences / max(min(r.sequences_a, r.sequences_b), 1)
    for lab in labels:
        shared[idx[lab], idx[lab]] = tot.get(lab, 0)
    fig, ax = plt.subplots(figsize=(1.3 * n + 2.5, 1.1 * n + 1.5))
    im = ax.imshow(m, cmap=matplotlib.colors.LinearSegmentedColormap.from_list("s", ["#fde7e1", "#e4572e", "#2a9d8f"])
                   if False else "YlGnBu", vmin=0, vmax=100)
    for i in range(n):
        for j in range(n):
            ax.text(j, i, f"{shared[i, j]}\n{m[i, j]:.0f}%", ha="center", va="center", fontsize=8,
                    color="white" if m[i, j] > 60 else INK)
    ax.set_xticks(range(n), labels, rotation=30, ha="right")
    ax.set_yticks(range(n), labels)
    fig.colorbar(im, ax=ax, fraction=0.04, label="identical sequences, % of the smaller set")
    ax.set_title(title or "Sequences shared between sources")
    return _save(fig, path)


# ----------------------------------------------------------------------------------------------- annotation

def cds_map(dfs: dict[str, pd.DataFrame], lengths: dict[str, int], path: Path, title: str = "") -> Path:
    """One panel per assembly: every CDS at its position on its contig, coloured by the translation check."""
    contigs = [c for c in lengths if any((d.seqid == c).any() for d in dfs.values())]
    fig, axes = plt.subplots(1, len(dfs), figsize=(6.2 * len(dfs), 0.32 * len(contigs) + 1.9), squeeze=False,
                             sharey=True)
    for ax, (lab, df) in zip(axes[0], dfs.items()):
        for i, c in enumerate(contigs):
            ax.plot([0, lengths[c] / 1e6], [i, i], color=GRID, lw=4, solid_capstyle="round", zorder=1)
            sub = df[df.seqid == c]
            for st, col in STATUS_COLOR.items():
                s = sub[sub.status == st]
                if len(s):
                    ax.scatter((s.start + s.end) / 2e6, np.full(len(s), i), marker="|", s=60, color=col,
                               lw=0.8 if st == "ok" else 1.0, zorder=3 if st != "ok" else 2)
        ok = (df.status == "ok").mean() * 100 if len(df) else 0
        ax.set_title(f"{lab}: {ok:.1f} % of CDS translate cleanly", fontsize=10.5)
        ax.set_xlabel("position (Mb)")
        ax.set_yticks(range(len(contigs)), contigs, fontsize=8)
        ax.set_ylim(len(contigs) - 0.4, -0.6)
        ax.grid(axis="x", color=GRID, lw=0.6)
    present = sorted({s for d in dfs.values() for s in d.status}, key=list(STATUS_COLOR).index)
    fig.legend(handles=[Patch(color=STATUS_COLOR[s], label=s) for s in present], loc="lower center",
               ncol=len(present), frameon=False, fontsize=9, bbox_to_anchor=(0.5, -0.04))
    fig.suptitle(title or "CDS translation check", fontweight="bold", y=1.0)
    fig.tight_layout()
    return _save(fig, path)


def status_bars(fit: pd.DataFrame, path: Path, title: str = "") -> Path:
    cols = [c for c in STATUS_COLOR if c in fit.columns]
    fig, ax = plt.subplots(figsize=(9, 0.55 * len(fit) + 1.6))
    left = np.zeros(len(fit))
    tot = fit[cols].sum(axis=1).to_numpy()
    for c in cols:
        v = fit[c].to_numpy() / np.maximum(tot, 1) * 100
        ax.barh(range(len(fit)), v, left=left, color=STATUS_COLOR[c], label=c, height=0.6)
        for i, (x, w) in enumerate(zip(left, v)):
            if w > 6:
                ax.text(x + w / 2, i, f"{fit[c].iloc[i]:,}", ha="center", va="center", fontsize=8, color="white")
        left += v
    ax.set_yticks(range(len(fit)), fit["fasta"])
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of coding transcripts")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=3, frameon=False, fontsize=8.5)
    ax.set_title(title or "Does the annotation fit the sequence?")
    return _save(fig, path)


# ----------------------------------------------------------------------------------------------- variants

def concordance(df: pd.DataFrame, path: Path, title: str = "") -> Path:
    fig, ax = plt.subplots(figsize=(8.5, 0.6 * len(df) + 1.5))
    y = np.arange(len(df))
    pct = df.match_percent.fillna(0).to_numpy()
    cols = [OK if p >= 99 else (WARN if p >= 90 else BAD) for p in pct]
    ax.barh(y, pct, color=cols, height=0.55)
    for i, r in enumerate(df.itertuples()):
        txt = f"{r.match_percent:.1f} % of {r.tested:,}" if r.tested else "no overlap"
        ax.text(min(pct[i], 100) + 1, i, txt, va="center", fontsize=8.5, color=INK)
    ax.axvline(25, color=MUTED, lw=0.8, ls=":")
    ax.text(25.5, -0.45, "chance (~25 % for SNVs)", fontsize=7.5, color=MUTED, va="bottom")
    ax.set_yticks(y, [f"{a}\nvs {b}" for a, b in zip(df["vcf"], df["reference"])], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 118)
    ax.set_xlabel("REF allele equal to the reference base(s), %")
    ax.set_title(title or "Which build is this VCF on?")
    return _save(fig, path)


def region_bars(df: pd.DataFrame, path: Path, title: str = "") -> Path:
    """Variants per region class, one bar group per annotation run."""
    from .regions import RANK
    regions = [r for r in RANK if r in set(df.region)]
    runs = list(dict.fromkeys(df.run))
    fig, ax = plt.subplots(figsize=(9, 3.8))
    w = 0.8 / len(runs)
    for k, run in enumerate(runs):
        sub = df[df.run == run]
        v = [(sub.region == r).sum() for r in regions]
        ax.bar(np.arange(len(regions)) + k * w - 0.4 + w / 2, v, width=w, color=SERIES[k % len(SERIES)], label=run)
    ax.set_xticks(range(len(regions)), regions, rotation=15)
    ax.set_ylabel("variant alleles")
    ax.legend(frameon=False, fontsize=8.5)
    ax.set_title(title or "Where the variants fall")
    return _save(fig, path)
