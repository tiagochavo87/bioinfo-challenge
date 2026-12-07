"""High-level analyses used by the CLI: compare two trees, compare many, build a consensus."""
from __future__ import annotations

import datetime as _dt
import platform
import shlex
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from . import plots
from .consensus import annotate_tree, consensus, frequency_table, support_on_reference
from .distances import classify_splits, encode_all, pair_distance, rf_matrix, weighted_matrix
from .io import newick_string, read_many, read_trees, write_newick
from .report import Report
from .splits import common_taxa, monophyly_table, split_label, tree_splits
from .treespace import cluster_order, group_summary, pcoa


# set by cli.main to the arguments it was given; falls back to sys.argv for direct calls
COMMAND_ARGV: list[str] | None = None


def _meta(files, params: dict) -> dict:
    import Bio
    import scipy
    return {
        "phylocompare_version": __version__,
        "timestamp_utc": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "inputs": [{"path": Path(f.path).name, "sha256": f.sha256, "format": f.format, "trees_read": f.n_read,
                    "burnin": f.burnin, "thin": f.thin, "trees_used": f.n_kept} for f in files],
        "parameters": params,
        "software": {"python": platform.python_version(), "biopython": Bio.__version__,
                     "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__},
        "command": shlex.join(["phylocompare"] + list(COMMAND_ARGV if COMMAND_ARGV is not None else sys.argv[1:])),
    }


def _taxa_or_fail(trees, min_taxa: int = 4):
    taxa, dropped = common_taxa(trees)
    if len(taxa) < min_taxa:
        raise ValueError(f"only {len(taxa)} taxa are shared by all trees; need at least {min_taxa}. "
                         "Check that leaf labels are spelled the same way in every file.")
    if dropped:
        n = sum(len(v) for v in dropped.values())
        warnings.warn(f"{n} taxon occurrence(s) not shared by all trees were pruned before comparison")
    return taxa, dropped


def _outgroup(arg: str | None, fallback: list[str]) -> list[str]:
    if arg:
        return [x.strip().replace(" ", "_") for x in arg.split(",") if x.strip()]
    return fallback[:1]


# --------------------------------------------------------------------------- compare


def run_compare(path_a, path_b, outdir, rooted=False, outgroup=None, plots_on=True, fmt=None,
                tree_index_a: int = 1, tree_index_b: int = 1) -> dict:
    outdir = Path(outdir)
    fa, fb = read_trees(path_a, fmt), read_trees(path_b, fmt)
    for f, k in ((fa, tree_index_a), (fb, tree_index_b)):
        if not 1 <= k <= f.n_kept:
            raise ValueError(f"{Path(f.path).name} has {f.n_kept} tree(s); --index {k} is out of range")
    ta, tb = fa.trees[tree_index_a - 1], fb.trees[tree_index_b - 1]
    if ta.label == tb.label:
        ta.label, tb.label = f"A:{ta.label}", f"B:{tb.label}"
    taxa, dropped = _taxa_or_fail([ta, tb])
    sa, sb = tree_splits(ta.tree, taxa, rooted), tree_splits(tb.tree, taxa, rooted)
    d = pair_distance(sa, sb)
    rows = classify_splits(sa, sb)
    df = pd.DataFrame(rows).drop(columns="mask")
    outdir.mkdir(parents=True, exist_ok=True)
    df.to_csv(outdir / "splits.tsv", sep="\t", index=False)
    n_conf = sum(r["status"] == "conflict" for r in rows)
    n_unres = sum(r["status"] == "unresolved" for r in rows)

    figs = {}
    if plots_on:
        st_a = {r["mask"]: r["status"] for r in rows if r["in"] in ("both", "only A")}
        st_b = {r["mask"]: r["status"] for r in rows if r["in"] in ("both", "only B")}
        og = _outgroup(outgroup, [c.name for c in ta.tree.get_terminals() if c.name in set(taxa.names)])
        figs["tanglegram"] = plots.tanglegram(
            ta.tree, tb.tree, taxa, st_a, st_b, outdir / "plots" / "tanglegram.png", ta.label, tb.label, og,
            title=f"RF = {d.rf} of {d.max_rf} ({d.rf_normalized:.1%})  ·  {len(taxa)} shared taxa")

    rep = Report(f"PhyloCompare: {ta.label} vs {tb.label}",
                 f"{'Rooted clusters' if rooted else 'Unrooted bipartitions'} · {len(taxa)} shared taxa")
    rep.tiles = [(f"{d.rf}", f"Robinson–Foulds (max {d.max_rf})"), (f"{d.rf_normalized:.3f}", "normalized RF"),
                 (f"{d.shared}", "shared splits"), (f"{n_conf}", "conflicting splits"),
                 (f"{n_unres}", "unresolved (compatible) splits")]
    if d.weighted_rf is not None:
        rep.tiles.append((f"{d.weighted_rf:.4g}", "weighted RF"))
    rep.h2("Distances")
    rep.table(pd.DataFrame([d.to_dict()]))
    if dropped:
        rep.text("Taxa pruned because they are not in both trees: "
                 + "; ".join(f"{k}: {', '.join(v)}" for k, v in dropped.items()))
    if "tanglegram" in figs:
        rep.h2("Tanglegram")
        rep.text("Thick colored edges mark splits that are missing from the other tree. Orange-red: the other "
                 "tree contradicts the split. Yellow: the other tree is simply less resolved there. "
                 "Red connecting lines mark taxa that change position after untangling.")
        rep.figure(figs["tanglegram"])
    rep.h2("Splits")
    rep.text("Each split is shown by its smaller side (for unrooted trees).")
    rep.table(df)
    rep.meta = _meta([fa, fb], {"rooted": rooted, "outgroup_for_drawing": outgroup,
                                "index_a": tree_index_a, "index_b": tree_index_b})
    data = {"tree_a": ta.label, "tree_b": tb.label, "taxa": list(taxa.names), "pruned": dropped,
            "distance": d.to_dict(), "n_conflicting": n_conf, "n_unresolved": n_unres,
            "splits": df.to_dict(orient="records")}
    paths = rep.write(outdir, "phylocompare_report", data)
    return {**data, "paths": {k: str(v) for k, v in paths.items()}, "figures": {k: str(v) for k, v in figs.items()}}


# --------------------------------------------------------------------------- matrix


def run_matrix(paths, outdir, burnin=0.0, thin=1, rooted=False, plots_on=True, fmt=None, first=False) -> dict:
    outdir = Path(outdir)
    trees, files = read_many(paths, fmt, burnin, thin, first)
    if len(trees) < 2:
        raise ValueError("need at least two trees")
    taxa, dropped = _taxa_or_fail(trees)
    ss = encode_all(trees, taxa, rooted)
    labels = [t.label for t in trees]
    groups = [Path(t.source).name for t in trees]
    D = rf_matrix(ss)
    Dn = rf_matrix(ss, normalized=True)
    has_len = all(v is not None for s in ss for v in list(s.internal.values()) + list(s.terminal.values()))
    outdir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(D.astype(int), index=labels, columns=labels).to_csv(outdir / "rf_matrix.tsv", sep="\t")
    pd.DataFrame(Dn.round(6), index=labels, columns=labels).to_csv(outdir / "rf_normalized_matrix.tsv", sep="\t")
    if has_len:
        pd.DataFrame(weighted_matrix(ss, "wrf"), index=labels, columns=labels).to_csv(
            outdir / "weighted_rf_matrix.tsv", sep="\t", float_format="%.6g")
        pd.DataFrame(weighted_matrix(ss, "kf"), index=labels, columns=labels).to_csv(
            outdir / "branch_score_matrix.tsv", sep="\t", float_format="%.6g")
    iu = np.triu_indices(len(trees), k=1)
    vals = D[iu]
    multi = len(set(groups)) > 1 and max(groups.count(g) for g in set(groups)) > 1
    gsum = pd.DataFrame(group_summary(D, groups)) if multi else pd.DataFrame()
    if not gsum.empty:
        gsum.to_csv(outdir / "rf_by_file.tsv", sep="\t", index=False, float_format="%.4f")
    coords, expl = pcoa(D)
    pd.DataFrame({"tree": labels, "file": groups, "pcoa1": coords[:, 0], "pcoa2": coords[:, 1]}).to_csv(
        outdir / "pcoa.tsv", sep="\t", index=False, float_format="%.6g")
    # most typical tree: smallest mean RF to all others (a "medoid")
    medoid = int(np.argmin(D.mean(axis=1)))

    figs = {}
    if plots_on:
        figs["heatmap"] = plots.rf_heatmap(D, labels, cluster_order(D), outdir / "plots" / "rf_heatmap.png",
                                           f"Pairwise RF distance · {len(trees)} trees, {len(taxa)} taxa")
        figs["pcoa"] = plots.pcoa_plot(coords, expl, groups, outdir / "plots" / "tree_space_pcoa.png",
                                       "Tree space (PCoA of RF distances)", labels if len(trees) <= 20 else None)

    rep = Report(f"PhyloCompare: {len(trees)} trees", f"{len(files)} file(s) · {len(taxa)} shared taxa · "
                 f"{'rooted' if rooted else 'unrooted'} RF")
    rep.tiles = [(f"{len(trees)}", "trees"), (f"{len(taxa)}", "shared taxa"),
                 (f"{vals.mean():.2f}", "mean RF"), (f"{int(vals.min())}–{int(vals.max())}", "RF range"),
                 (f"{Dn[iu].mean():.3f}", "mean normalized RF"), (f"{(vals == 0).mean():.1%}", "identical pairs")]
    if dropped:
        rep.text("Taxa pruned because they are not in every tree: "
                 + "; ".join(f"{k}: {', '.join(v)}" for k, v in list(dropped.items())[:20]))
    if not gsum.empty:
        rep.h2("Within vs between files")
        rep.text("For independent MCMC runs, between-run RF close to within-run RF suggests the runs sample "
                 "the same distribution of topologies.")
        rep.table(gsum.round(3))
    for k, title in (("heatmap", "RF heatmap (clustered)"), ("pcoa", "Tree space")):
        if k in figs:
            rep.h2(title)
            rep.figure(figs[k])
    rep.text(f"Most central tree (smallest mean RF to the others): {labels[medoid]}.")
    mono = monophyly_table(ss, taxa)
    if mono:
        rep.h2("Genus monophyly")
        rep.text("Genus = label text before the first underscore. A genus counts as monophyletic in an unrooted "
                 "tree when its species form one side of a split (that is, with the root placed outside it).")
        rep.table(pd.DataFrame(mono))
    if len(trees) <= 40:
        rep.h2("RF matrix")
        rep.table(pd.DataFrame(D.astype(int), index=labels, columns=labels).reset_index(names="tree"))
    rep.meta = _meta(files, {"rooted": rooted, "burnin": burnin, "thin": thin, "first_only": first})
    data = {"n_trees": len(trees), "taxa": list(taxa.names), "labels": labels, "files": groups,
            "rf_mean": float(vals.mean()), "rf_min": int(vals.min()), "rf_max": int(vals.max()),
            "nrf_mean": float(Dn[iu].mean()), "medoid": labels[medoid], "pcoa_explained": expl.tolist(),
            "by_file": gsum.to_dict(orient="records"), "genus_monophyly": mono, "pruned": dropped}
    paths = rep.write(outdir, "phylocompare_report", data)
    return {**data, "matrix": D, "paths": {k: str(v) for k, v in paths.items()},
            "figures": {k: str(v) for k, v in figs.items()}}


# --------------------------------------------------------------------------- consensus


def run_consensus(paths, outdir, burnin=0.0, thin=1, min_freq=0.5, greedy=False, reference=None,
                  outgroup=None, plots_on=True, fmt=None, first=False) -> dict:
    outdir = Path(outdir)
    trees, files = read_many(paths, fmt, burnin, thin, first)
    ref_file = read_trees(reference, fmt) if reference else None
    pool = trees + (ref_file.trees[:1] if ref_file else [])
    taxa, dropped = _taxa_or_fail(pool)
    ss = encode_all(trees, taxa)
    cons, chosen, freqs = consensus(ss, min_freq, greedy)
    outdir.mkdir(parents=True, exist_ok=True)
    write_newick(cons, outdir / "consensus.nwk")
    ftab = pd.DataFrame(frequency_table(freqs, taxa))
    ftab.to_csv(outdir / "split_frequencies.tsv", sep="\t", index=False)
    cons_ss = tree_splits(cons, taxa)
    # distance of every input tree to the consensus: a burn-in / convergence trace
    dist = [len(s.keys ^ cons_ss.keys) for s in ss]
    tr = pd.DataFrame({"tree": [t.label for t in trees], "file": [Path(t.source).name for t in trees],
                       "index": [t.index + 1 for t in trees], "rf_to_consensus": dist})
    tr.to_csv(outdir / "rf_to_consensus.tsv", sep="\t", index=False)
    og = _outgroup(outgroup, [c.name for c in trees[0].tree.get_terminals() if c.name in set(taxa.names)])

    figs, ref_info = {}, None
    if ref_file:
        rt = ref_file.trees[0]
        rss = tree_splits(rt.tree, taxa)
        sup = support_on_reference(rss, ss)
        annotated = annotate_tree(rt.tree, taxa, sup)
        write_newick(annotated, outdir / "reference_with_support.nwk")
        rows = sorted(({"split": split_label(k, taxa), "support": round(v, 4)} for k, v in sup.items()),
                      key=lambda r: r["support"])
        pd.DataFrame(rows).to_csv(outdir / "reference_support.tsv", sep="\t", index=False)
        ref_info = {"label": rt.label, "n_splits": len(sup), "mean_support": float(np.mean(list(sup.values()))),
                    "splits_below_0.5": sum(v < 0.5 for v in sup.values()),
                    "splits_at_1.0": sum(v >= 1 for v in sup.values()),
                    "rf_to_consensus": len(rss.keys ^ cons_ss.keys), "support": rows}
        if plots_on:
            figs["reference"] = plots.draw_tree(annotated, taxa, outdir / "plots" / "reference_support.png",
                                                f"{rt.label} with support from {len(trees)} trees", og)
    if plots_on:
        figs["consensus"] = plots.draw_tree(cons, taxa, outdir / "plots" / "consensus_tree.png",
                                            cons.name.capitalize(), og)
        contested = [r for r in frequency_table(freqs, taxa) if r["frequency"] < 1]
        if contested:
            n_all = sum(f.frequency >= 1 for f in freqs)
            figs["frequencies"] = plots.split_frequency_plot(
                contested, min_freq, outdir / "plots" / "split_frequencies.png",
                f"Contested splits ({n_all} more are in every tree) · blue = in consensus")
        series = {}
        series = {}
        for f in files:
            if f.n_read < 10:
                continue
            # the trace includes the burn-in trees, so you can see whether the cut was long enough
            every = read_trees(f.path, fmt, 0, 1).trees
            every_ss = encode_all(every, taxa)
            series[Path(f.path).name] = ([t.index + 1 for t in every],
                                         [len(s.keys ^ cons_ss.keys) for s in every_ss])
        if series:
            figs["trace"] = plots.trace_plot(series, {Path(f.path).name: f.burnin for f in files},
                                             outdir / "plots" / "rf_trace.png",
                                             "RF of each sampled tree to the consensus")

    n_bin = 2 * len(taxa) - 6
    rep = Report(f"PhyloCompare consensus: {len(trees)} trees", f"{cons.name} · {len(taxa)} taxa")
    rep.tiles = [(f"{len(trees)}", "trees used"), (f"{len(freqs)}", "distinct splits seen"),
                 (f"{len(chosen)} / {n_bin // 2}", "splits in consensus / binary tree"),
                 (f"{sum(f.frequency >= 1 for f in freqs)}", "splits in every tree"),
                 (f"{np.mean(dist):.2f}", "mean RF to consensus")]
    if ref_info:
        rep.tiles.append((f"{ref_info['mean_support']:.2f}", f"mean support on {ref_info['label']}"))
    if dropped:
        rep.text("Taxa pruned because they are not in every tree: "
                 + "; ".join(f"{k}: {', '.join(v)}" for k, v in list(dropped.items())[:20]))
    for k, title in (("consensus", "Consensus tree"), ("reference", "Support mapped on the reference tree"),
                     ("frequencies", "Split frequencies"), ("trace", "Trace")):
        if k in figs:
            rep.h2(title)
            rep.figure(figs[k])
    mono = monophyly_table(ss, taxa)
    if mono:
        rep.h2("Genus monophyly")
        rep.text("Fraction of input trees in which the species of each genus (label prefix) form a clade.")
        rep.table(pd.DataFrame(mono))
    rep.h2("Consensus (Newick)")
    rep.text(newick_string(cons))
    rep.h2("Split frequencies")
    rep.table(ftab, max_rows=60)
    rep.meta = _meta(files + ([ref_file] if ref_file else []),
                     {"burnin": burnin, "thin": thin, "first_only": first, "min_freq": min_freq, "greedy": greedy,
                      "reference": Path(reference).name if reference else None})
    data = {"n_trees": len(trees), "taxa": list(taxa.names), "consensus_newick": newick_string(cons),
            "n_consensus_splits": len(chosen), "n_distinct_splits": len(freqs),
            "mean_rf_to_consensus": float(np.mean(dist)), "reference": ref_info, "genus_monophyly": mono, "pruned": dropped,
            "split_frequencies": ftab.head(200).to_dict(orient="records")}
    paths = rep.write(outdir, "phylocompare_report", data)
    return {**data, "consensus": cons, "paths": {k: str(v) for k, v in paths.items()},
            "figures": {k: str(v) for k, v in figs.items()}}
