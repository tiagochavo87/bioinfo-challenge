"""Figures for the contigs, annotation and variants reports."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402,F401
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
        ax.set_title(f"{lab}: {ok:.2f} % of CDS translate cleanly" if 99 < ok < 100 else
                     f"{lab}: {ok:.1f} % of CDS translate cleanly", fontsize=10.5)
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
    ax.set_title(title or "Which build is this VCF on?", pad=16)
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


# ----------------------------------------------------------------------------------------------- sequence drift

def drift(items: list[tuple[str, dict]], path: Path, title: str = "") -> Path:
    """Small multiples: coordinate offset (B − A) along A, with substitutions as ticks. One panel per pair."""
    n = len(items)
    ncol = 1 if n == 1 else (2 if n <= 4 else 3)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5.2 * ncol + 0.6, 2.05 * nrow + 0.9), squeeze=False)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    for ax, (label, r) in zip(axes.flat, items):
        L = r["length_a"]
        scale, unit = (1e6, "Mb") if L > 2e6 else ((1e3, "kb") if L > 2e3 else (1, "bp"))
        runs = r["runs"]
        if len(runs):
            xs, ys = [], []
            for row in runs.itertuples():
                xs += [row.a_start / scale, row.a_end / scale]
                ys += [row.offset, row.offset]
            ax.plot(xs, ys, color=SERIES[6], lw=1.8, drawstyle="steps-post")
            lo, hi = min(ys + [0]), max(ys + [0])
        else:
            lo, hi = -1, 1
        pad = max(1, (hi - lo) * 0.25)
        subs = r.get("substitution_positions")
        if subs is not None and len(subs):
            ax.vlines(subs / scale, lo - pad, lo - pad * 0.45, color=BAD, lw=0.7)
        ax.axhline(0, color=GRID, lw=0.8, zorder=0)
        ax.set_xlim(0, L / scale)
        ax.set_ylim(lo - pad * 1.05, hi + pad)
        ax.set_title(label, fontsize=9.5, loc="left")
        s, ind = r.get("substitutions"), r.get("indel_events")
        txt = (f"{s} substitution{'' if s == 1 else 's'} · {ind} indel shift{'' if ind == 1 else 's'} · net {r.get('net_length_change', 0):+,} bp"
               if s is not None else "no shared anchors: unrelated sequences")
        ax.text(0.99, 0.95, txt, transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color=INK,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.5))
        ax.set_xlabel(f"position in first source ({unit})", fontsize=8)
        ax.set_ylabel("offset (bp)", fontsize=8)
        ax.tick_params(labelsize=7.5)
    fig.suptitle(title or "Same name, different sequence: where the coordinates drift", fontweight="bold")
    fig.text(0.5, -0.01, "purple: position in the second source minus position in the first (each step is an "
             "insertion or deletion); red ticks: substitutions", ha="center", fontsize=8.5, color=MUTED)
    fig.tight_layout()
    return _save(fig, path)


def length_gc(tables: dict[str, pd.DataFrame], path: Path, title: str = "") -> Path:
    """Length and GC of every sequence in every source (sequences shared by digest overlap exactly)."""
    fig, ax = plt.subplots(figsize=(8.5, 4.4))
    marks = "osD^v<>p"
    for k, (lab, t) in enumerate(tables.items()):
        ax.scatter(t.length, t.gc_percent, s=max(110 - 22 * k, 22), label=f"{lab} ({len(t)})",
                   marker=marks[k % len(marks)], facecolor="none", edgecolor=SERIES[k % len(SERIES)], lw=1.4)
    ax.set_xscale("log")
    ax.set_xlabel("sequence length (bp, log)")
    ax.set_ylabel("GC %")
    ax.grid(color=GRID, lw=0.6)
    ax.legend(frameon=False, fontsize=8.5)
    ax.set_title(title or "Every sequence of every source")
    return _save(fig, path)


def annotation_overview(tt: pd.DataFrame, path: Path, title: str = "") -> Path:
    """Transcripts by biotype, exons per transcript, protein length."""
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
    bt = tt.biotype.fillna("").replace("", "unspecified").value_counts().head(8)[::-1]
    axes[0].barh(bt.index, bt.values, color=SERIES[6])
    for i, v in enumerate(bt.values):
        axes[0].text(v, i, f" {v:,}", va="center", fontsize=8)
    axes[0].set_title("transcripts by biotype", fontsize=10.5)
    axes[0].set_xlim(0, bt.max() * 1.25)
    ex = tt.exons.clip(upper=12)
    cnt = ex.value_counts().sort_index()
    axes[1].bar(cnt.index, cnt.values, color=SERIES[0])
    axes[1].set_xticks(cnt.index, [str(i) if i < 12 else "12+" for i in cnt.index], fontsize=8)
    axes[1].set_yscale("log")
    axes[1].set_xlabel("exons per transcript")
    axes[1].set_title("structure", fontsize=10.5)
    cds = tt.cds_length[tt.cds_length > 0] / 3
    if len(cds):
        axes[2].hist(np.log10(cds.clip(lower=1)), bins=40, color=SERIES[2])
        ticks = [10, 30, 100, 300, 1000, 3000, 10000]
        axes[2].set_xticks(np.log10(ticks), [f"{t:,}" for t in ticks], fontsize=8)
        axes[2].axvline(np.log10(cds.median()), color=INK, lw=1, ls="--")
        axes[2].text(np.log10(cds.median()), axes[2].get_ylim()[1] * 0.92, f" median {cds.median():,.0f} aa",
                     fontsize=8)
    axes[2].set_xlabel("CDS length (codons, log)")
    axes[2].set_title("coding sequences", fontsize=10.5)
    fig.suptitle(title or "The annotation at a glance", fontweight="bold")
    fig.tight_layout()
    return _save(fig, path)


def stop_positions(checks: dict[str, pd.DataFrame], path: Path, title: str = "") -> Path:
    """Where the first premature stop falls inside the CDS, per assembly: early and uniform = frame lost."""
    fig, ax = plt.subplots(figsize=(8.8, 3.8))
    bins = np.linspace(0, 1, 21)
    for k, (lab, df) in enumerate(checks.items()):
        s = df[df.status == "internal stop"]
        if not len(s):
            continue
        rel = pd.to_numeric(s.first_internal_stop, errors="coerce") / (s.cds_nt / 3)
        rel = rel.dropna().clip(0, 1)
        ax.hist(rel, bins=bins, histtype="step", lw=2, color=SERIES[k % len(SERIES)],
                label=f"{lab}: {len(s):,} CDS with an internal stop")
    ax.set_xlabel("first premature stop, fraction of the CDS length")
    ax.set_ylabel("coding transcripts")
    ax.legend(frameon=False, fontsize=8.5)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_title(title or "Where translation breaks")
    return _save(fig, path)


def protein_agreement(fit: pd.DataFrame, primary: str, path: Path, title: str = "") -> Path:
    fig, ax = plt.subplots(figsize=(8.5, 0.6 * len(fit) + 1.4))
    v = fit[f"same_protein_as_{primary}_%"].to_numpy()
    cols = [OK if x >= 99 else (WARN if x >= 90 else BAD) for x in v]
    ax.barh(range(len(fit)), v, color=cols, height=0.55)
    for i, x in enumerate(v):
        ax.text(x + 1, i, f"{x:.1f} %", va="center", fontsize=8.5)
    ax.set_yticks(range(len(fit)), fit.fasta)
    ax.invert_yaxis()
    ax.set_xlim(0, 112)
    ax.set_xlabel(f"proteins identical to those translated from {primary}, %")
    ax.set_title(title or "Same annotation, same proteins?")
    return _save(fig, path)


# ----------------------------------------------------------------------------------------------- variants, more

def build_map(panels: list[dict], path: Path, title: str = "") -> Path:
    """One panel per (VCF, gene build): gene models of that build under the variant positions, read as if the VCF
    were on that build. panels: dict(label, ok (bool), positions, transcripts, contig)."""
    n = len(panels)
    fig, axes = plt.subplots(n, 1, figsize=(11, 2.5 * n + 0.6), squeeze=False)
    for ax, p in zip(axes[:, 0], panels):
        pos = np.asarray(p["positions"])
        if not len(pos):
            ax.set_visible(False)
            continue
        lo, hi = pos.min(), pos.max()
        pad = max(2000, (hi - lo) * 0.08)
        x0, x1 = lo - pad, hi + pad
        # gene models: longest transcript per gene
        genes = {}
        for t in p["transcripts"]:
            if t.end < x0 or t.start > x1:
                continue
            g = t.gene_name or t.gene_id
            if g not in genes or (t.end - t.start) > (genes[g].end - genes[g].start):
                genes[g] = t
        rows: list[int] = []
        lanes = []
        for g, t in sorted(genes.items(), key=lambda kv: kv[1].start):
            lane = next((i for i, e in enumerate(lanes) if e < t.start - (x1 - x0) * 0.02), len(lanes))
            if lane == len(lanes):
                lanes.append(t.end)
            else:
                lanes[lane] = t.end
            y = 1.2 + lane * 0.9
            hit = g in p.get("hit_genes", ())
            col = (OK if p["ok"] else BAD) if hit else MUTED
            ax.plot([max(t.start, x0), min(t.end, x1)], [y, y], color=col, lw=1.2)
            for s in t.exons:
                ax.add_patch(plt.Rectangle((s.start, y - 0.12), s.end - s.start + 1, 0.24, color=col, lw=0))
            for s in t.cds:
                ax.add_patch(plt.Rectangle((s.start, y - 0.22), s.end - s.start + 1, 0.44, color=col, lw=0))
            arrow = "→" if t.strand == "+" else "←"
            xm = min(max((max(t.start, x0) + min(t.end, x1)) / 2, x0), x1)
            ax.text(xm, y + 0.32, f"{g} {arrow}", ha="center", va="bottom", fontsize=8,
                    color=col, fontweight="bold" if hit else "normal")
            rows.append(lane)
        top = 1.2 + max(len(lanes), 1) * 0.9 + 0.3
        bins = np.linspace(x0, x1, 120)
        h, _ = np.histogram(pos, bins=bins)
        h = h / max(h.max(), 1) * 0.9
        ax.bar(bins[:-1], h, width=np.diff(bins), align="edge", color=SERIES[6] if p["ok"] else BAD, alpha=0.75)
        ax.set_xlim(x0, x1)
        ax.set_ylim(0, top)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1e6:.3f}"))
        ax.set_xlabel(f"{p['contig']} position (Mb)", fontsize=8.5)
        ax.set_title(p["label"], loc="left", fontsize=10, color=OK if p["ok"] else BAD)
    fig.suptitle(title or "Where the variants land on each build's genes", fontweight="bold")
    fig.text(0.5, -0.01, "bars: variant density; boxes: exons (tall = CDS) of the genes on that build; "
             "coloured genes are hit by the variants", ha="center", fontsize=8.5, color=MUTED)
    fig.tight_layout()
    return _save(fig, path)


def ref_matrix(mats: list[tuple[str, np.ndarray, bool]], path: Path, title: str = "") -> Path:
    """REF base in the VCF (rows) against the base in the reference (columns), single-base REF only."""
    n = len(mats)
    ncol = min(n, 4)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.1 * ncol, 3.0 * nrow + 0.5), squeeze=False)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    for ax, (lab, m, ok) in zip(axes.flat, mats):
        frac = m / max(m.sum(), 1)
        ax.imshow(frac, cmap="Greens" if ok else "Reds", vmin=0, vmax=max(frac.max(), 0.01))
        for i in range(4):
            for j in range(4):
                ax.text(j, i, f"{m[i, j]:,}", ha="center", va="center", fontsize=7.5,
                        color="white" if frac[i, j] > frac.max() * 0.6 else INK)
        ax.set_xticks(range(4), list("ACGT"))
        ax.set_yticks(range(4), list("ACGT"))
        ax.set_xlabel("base in the reference", fontsize=8)
        ax.set_ylabel("REF in the VCF", fontsize=8)
        ax.set_title(lab, fontsize=9, color=OK if ok else BAD)
    fig.suptitle(title or "REF alleles against the reference base", fontweight="bold")
    fig.tight_layout()
    return _save(fig, path)


def callset_profile(tidy: pd.DataFrame, path: Path, title: str = "") -> Path:
    """Allele types, indel lengths and allele-frequency spectrum, one colour per VCF."""
    vcfs = list(dict.fromkeys(tidy.vcf))
    has_af = "AF" in tidy and pd.to_numeric(tidy.AF, errors="coerce").notna().any()
    fig, axes = plt.subplots(1, 3 if has_af else 2, figsize=(13 if has_af else 9.5, 3.6))
    types = ["SNV", "insertion", "deletion", "MNP", "complex", "symbolic", "other"]
    present = [t for t in types if (tidy.type == t).any()] + sorted(set(tidy.type) - set(types))
    w = 0.8 / len(vcfs)
    for k, v in enumerate(vcfs):
        sub = tidy[tidy.vcf == v]
        c = [(sub.type == t).mean() * 100 for t in present]
        axes[0].bar(np.arange(len(present)) + k * w - 0.4 + w / 2, c, width=w, color=SERIES[k % len(SERIES)],
                    label=f"{v} ({len(sub):,})")
        ind = sub[sub.type.isin(["insertion", "deletion"])].length_change
        ind = pd.to_numeric(ind, errors="coerce").dropna().clip(-20, 20)
        if len(ind):
            axes[1].hist(ind, bins=np.arange(-20.5, 21.5, 1), histtype="step", lw=1.8,
                         color=SERIES[k % len(SERIES)], density=True)
        if has_af:
            af = pd.to_numeric(sub.AF, errors="coerce").dropna()
            af = af[af > 0]
            if len(af):
                axes[2].hist(np.log10(af), bins=np.linspace(-4, 0, 33), histtype="step", lw=1.8,
                             color=SERIES[k % len(SERIES)], density=True)
    axes[0].set_xticks(range(len(present)), present, rotation=15)
    axes[0].set_ylabel("% of alleles")
    axes[0].set_title("allele types", fontsize=10.5)
    axes[0].legend(frameon=False, fontsize=7.5)
    axes[1].set_xlabel("length change (bp; deletions < 0, clipped at ±20)")
    axes[1].set_title("indel lengths", fontsize=10.5)
    axes[1].axvline(0, color=GRID)
    if has_af:
        axes[2].set_xticks([-4, -3, -2, -1, 0], ["0.0001", "0.001", "0.01", "0.1", "1"])
        axes[2].set_xlabel("allele frequency (INFO/AF, log)")
        axes[2].set_title("frequency spectrum", fontsize=10.5)
    fig.suptitle(title or "The call sets at a glance", fontweight="bold")
    fig.tight_layout()
    return _save(fig, path)


def norm_actions(norm: pd.DataFrame, path: Path, title: str = "") -> Path:
    cols = [("unchanged", OK), ("trimmed", SERIES[0]), ("left_shifted", SERIES[6]),
            ("skipped_symbolic", NEUTRAL), ("skipped_ref_mismatch", BAD), ("skipped_no_reference", WARN)]
    cols = [(c, k) for c, k in cols if c in norm and norm[c].sum()]
    fig, ax = plt.subplots(figsize=(9, 0.6 * len(norm) + 1.5))
    left = np.zeros(len(norm))
    tot = norm[[c for c, _ in cols]].sum(axis=1).to_numpy()
    for c, col in cols:
        v = norm[c].to_numpy() / np.maximum(tot, 1) * 100
        ax.barh(range(len(norm)), v, left=left, color=col, height=0.55, label=c.replace("_", " "))
        for i, (x, w_) in enumerate(zip(left, v)):
            if w_ > 0:
                ax.text(x + w_ / 2 if w_ > 8 else x + w_ + 0.5, i, f"{int(norm[c].iloc[i]):,}",
                        ha="center" if w_ > 8 else "left", va="center", fontsize=8,
                        color="white" if w_ > 8 else INK)
        left += v
    ax.set_yticks(range(len(norm)), norm.vcf)
    ax.invert_yaxis()
    ax.set_xlim(0, 105)
    ax.set_xlabel("% of records after splitting")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=3, frameon=False, fontsize=8.5)
    ax.set_title(title or "What normalisation did")
    return _save(fig, path)


# ----------------------------------------------------------------------------------------------- tables

def table_columns(raw: pd.DataFrame, cols: pd.DataFrame, na_tokens, path: Path, title: str = "") -> Path:
    """Every original column: share of real values before tidying, and what became of it."""
    names = [str(c) if str(c).strip() else "(blank)" for c in raw.columns]
    vals = []
    for i in range(raw.shape[1]):
        s = raw.iloc[:, i].astype(str).str.strip()
        vals.append(100 * float((~s.str.lower().isin(na_tokens) & (s != "") & (s != "nan")).mean()))
    kept = set(cols.original.astype(str)) if len(cols) else set()
    kinds = dict(zip(cols.original.astype(str), cols.kind)) if len(cols) else {}
    kind_col = {"number": SERIES[0], "category": SERIES[6], "text": SERIES[7], "gene symbols?": BAD}
    fig, ax = plt.subplots(figsize=(9, 0.42 * len(names) + 1.4))
    for i, (n, v) in enumerate(zip(names, vals)):
        k = kinds.get(n)
        col = kind_col.get(k, SERIES[2]) if n in kept else ABSENT
        ax.barh(i, v, color=col, height=0.6, edgecolor=BAD if n not in kept else "none", lw=1)
        ax.text(v + 1, i, f"{v:.0f} %" + (f"  ({k})" if k else "  dropped"), va="center", fontsize=8,
                color=INK if n in kept else BAD)
    ax.set_yticks(range(len(names)), names, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 125)
    ax.set_xlabel("cells with a value (NA spellings and blanks excluded), %")
    ax.set_title(title or "Columns before tidying")
    return _save(fig, path)


def categories(df: pd.DataFrame, cols: pd.DataFrame, path: Path, title: str = "", top: int = 15) -> Path | None:
    cats = [c for c, k, d in zip(cols.column, cols.kind, cols.distinct) if k == "category" and 1 < d <= 60]
    if not cats:
        return None
    cats = cats[:4]
    fig, axes = plt.subplots(1, len(cats), figsize=(3.6 * len(cats) + 0.6, 0.26 * min(top, max(
        df[c].nunique() for c in cats)) + 1.6), squeeze=False)
    for k, (ax, c) in enumerate(zip(axes[0], cats)):
        vc = df[c].value_counts().head(top)[::-1]
        ax.barh(vc.index.astype(str), vc.values, color=SERIES[k % len(SERIES)])
        nv = df[c].nunique()
        ax.set_title(f"{c} ({nv} values" + (f", top {top} shown)" if nv > top else ")"), fontsize=10)
        ax.tick_params(labelsize=7.5)
    fig.suptitle(title or "Categories", fontweight="bold")
    fig.tight_layout()
    return _save(fig, path)


def issue_overview(issues: pd.DataFrame, path: Path, title: str = "") -> Path:
    """Issues per file, by severity."""
    sev = [("error", BAD), ("warning", WARN), ("info", NEUTRAL)]
    files = list(dict.fromkeys(issues.file))
    fig, ax = plt.subplots(figsize=(9, 0.45 * len(files) + 1.5))
    left = np.zeros(len(files))
    for s, col in sev:
        v = np.array([((issues.file == f) & (issues.severity == s)).sum() for f in files])
        ax.barh(range(len(files)), v, left=left, color=col, height=0.6, label=s)
        left += v
    ax.set_yticks(range(len(files)), files, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("kinds of issue found")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")
    ax.set_title(title or "What each file needs")
    return _save(fig, path)
