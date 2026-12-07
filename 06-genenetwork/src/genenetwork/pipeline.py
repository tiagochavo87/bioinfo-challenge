"""`analyze` and `compare`: run every step and write tables, figures and the report."""
from __future__ import annotations

import gzip
import platform
import time
from dataclasses import dataclass, field
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

from . import __version__
from . import compare as C
from . import genesets as GS
from . import hubs as H
from . import metrics as M
from . import plots as P
from . import robustness as R
from .io import Loaded, load_network, read_gene_table, sha256, write_tsv
from .report import Report


@dataclass
class NetworkOptions:
    fmt: str = "auto"
    min_score: int = 0
    info: str | None = None
    aliases: str | None = None
    organism: int | None = None
    all_biogrid: bool = False
    weight_column: str | None = None
    seeds: list[str] | None = None
    hops: int = 1
    max_nodes: int | None = None
    lcc_only: bool = False


@dataclass
class AnalyzeOptions:
    network: NetworkOptions = field(default_factory=NetworkOptions)
    hub_fraction: float = 0.05
    betweenness_k: int | None = None
    exact_limit: int = 25000
    resolution: float = 1.0
    gene_sets: list[tuple[str, str]] = field(default_factory=list)
    control: tuple[str, str] | None = None
    robustness: bool = True
    null_model: bool = True
    plots: bool = True
    graphml: bool = False
    name: str | None = None
    seed: int = 1
    top: int = 40
    command: str = ""
    log: object = print


def _versions() -> dict:
    import matplotlib
    import scipy
    return {"genenetwork": __version__, "python": platform.python_version(), "networkx": nx.__version__,
            "numpy": np.__version__, "scipy": scipy.__version__, "pandas": pd.__version__,
            "matplotlib": matplotlib.__version__}


def prepare(path: str, o: NetworkOptions, log=print) -> tuple[Loaded, nx.Graph, list[str]]:
    """Load the network and apply --seeds / --lcc. Returns the loaded data, the graph to analyse
    and notes for the report."""
    t0 = time.time()
    ld = load_network(path, fmt=o.fmt, min_score=o.min_score, info=o.info, aliases=o.aliases,
                      organism=o.organism, all_biogrid=o.all_biogrid, weight_column=o.weight_column)
    g = ld.graph
    notes = list(ld.notes)
    log(f"loaded {g.number_of_nodes():,} genes and {g.number_of_edges():,} links ({ld.fmt}) in {time.time() - t0:.0f} s")
    if o.seeds:
        mapped, table = ld.resolver.map_genes(o.seeds)
        if not mapped:
            raise ValueError("none of the --seeds genes is in the network: " + ", ".join(o.seeds[:10]))
        g = H.neighborhood(g, mapped, hops=o.hops, max_nodes=o.max_nodes)
        miss = table[table.node.isna()].input.tolist()
        notes.append(f"subnetwork: {len(mapped)} seed genes and their neighbours within {o.hops} step(s)"
                     + (f", capped at {o.max_nodes} genes" if o.max_nodes else "")
                     + (f"; not found: {', '.join(miss)}" if miss else ""))
    if o.lcc_only:
        lcc = max(nx.connected_components(g), key=len)
        notes.append(f"largest connected component only ({len(lcc):,} of {g.number_of_nodes():,} genes)")
        g = M.induced(g, lcc)
    if g.number_of_edges() == 0:
        raise ValueError("the network has no links after filtering")
    return ld, g, notes


def _safe_name(text: str) -> str:
    return "".join(c if c.isalnum() or c in "-_" else "_" for c in text)


def _fmt_p(p) -> str:
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return "–"
    return f"{p:.1e}" if p < 1e-3 else f"{p:.3f}"


def run_analyze(path: str, outdir: str | Path, o: AnalyzeOptions) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    log = o.log
    t0 = time.time()
    ld, g, notes = prepare(path, o.network, log)
    name = o.name or Path(path).name

    log("network summary …")
    summ = M.summary(g, seed=o.seed)
    log("centralities …")
    nodes, how = M.node_table(g, betweenness_k=o.betweenness_k, exact_limit=o.exact_limit, seed=o.seed, log=log)
    nodes = H.call_hubs(nodes, fraction=o.hub_fraction)
    log("modules (Louvain) …")
    member, modinfo = H.detect_modules(g, resolution=o.resolution, seed=o.seed)
    roles = H.module_roles(g, member)
    nodes = nodes.join(roles[["module", "k_within", "within_z", "participation", "role"]])
    mods = H.module_table(g, nodes, member)
    corr = M.centrality_correlation(nodes)
    dist = M.degree_distribution(g)
    null = M.clustering_null(g, seed=o.seed) if o.null_model else {"skipped": True, "reason": "--no-null"}

    curves, half = None, {}
    if o.robustness:
        log("robustness …")
        curves = R.attack_curves(g, nodes, seed=o.seed)
        half = R.half_life(curves)

    # ------------------------------------------------------------------ gene sets
    sets, mapping_rows, tests, enr = {}, [], [], []
    control_nodes = None
    # proteins the database knows but that lost every link at this cut-off are real data points
    # (degree 0), not missing values: keep them in the tests unless a subnetwork was selected
    subset = bool(o.network.seeds or o.network.lcc_only)
    isolated = sorted(ld.resolver.known - set(g.nodes)) if not subset else []
    tnodes = nodes
    if isolated:
        zero = pd.DataFrame(0.0, index=pd.Index(isolated, name="gene"), columns=GS.METRICS)
        zero["hub"] = False
        tnodes = pd.concat([nodes[GS.METRICS + ["hub"]], zero])
    all_sets = list(o.gene_sets) + ([o.control] if o.control else [])
    for nm, p in all_sets:
        genes, hgnc = read_gene_table(p)
        mapped, table = ld.resolver.map_genes(genes, hgnc)
        usable = set(tnodes.index)
        in_net = [v for v in mapped if v in usable]
        table.insert(0, "gene_set", nm)
        table["tested"] = table.node.isin(set(in_net))
        mapping_rows.append(table)
        sets[nm] = in_net
        if o.control and nm == o.control[0]:
            control_nodes = in_net
    for nm, _ in o.gene_sets:
        backgrounds = [("all other genes", None)]
        if control_nodes is not None:
            backgrounds.append((o.control[0], control_nodes))
        for bname, bg in backgrounds:
            t = GS.centrality_tests(tnodes, sets[nm], background=bg)
            t.insert(0, "background", bname)
            t.insert(0, "gene_set", nm)
            tests.append(t)
            e = GS.hub_enrichment(tnodes, sets[nm], background=bg)
            enr.append({"gene_set": nm, "background": bname, **e})
    tests_df = pd.concat(tests, ignore_index=True) if tests else pd.DataFrame()
    mapping_df = pd.concat(mapping_rows, ignore_index=True) if mapping_rows else pd.DataFrame()
    bins = GS.degree_bins(tnodes, sets) if sets else None
    if not tests_df.empty:
        nodes = nodes.copy()
        for nm in sets:
            nodes[f"in_{nm}"] = nodes.index.isin(sets[nm])

    # ------------------------------------------------------------------ tables
    tbl = nodes.reset_index()
    write_tsv(tbl, out / "nodes.tsv")
    hubs = tbl[tbl.hub | tbl.bottleneck].sort_values("mean_rank")
    write_tsv(hubs, out / "hubs.tsv")
    write_tsv(mods, out / "modules.tsv")
    write_tsv(dist, out / "degree_distribution.tsv")
    write_tsv(corr.reset_index().rename(columns={"index": "metric"}), out / "centrality_correlation.tsv")
    with gzip.open(out / "edges.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("gene_a\tgene_b\tweight\n")
        for a, b, w in g.edges(data="weight", default=1.0):
            fh.write(f"{a}\t{b}\t{w:.6g}\n")
    if curves is not None:
        write_tsv(curves, out / "robustness.tsv")
    if not tests_df.empty:
        write_tsv(tests_df, out / "geneset_tests.tsv")
        write_tsv(pd.DataFrame(enr), out / "geneset_hub_enrichment.tsv")
        write_tsv(bins, out / "geneset_degree_bins.tsv")
    if not mapping_df.empty:
        write_tsv(mapping_df, out / "geneset_mapping.tsv")
    if o.graphml:
        h = g.copy()
        keep = ["degree", "betweenness", "closeness", "eigenvector", "pagerank", "clustering", "core", "module",
                "participation", "within_z", "role", "hub_class"]
        for v, row in nodes[keep].iterrows():
            h.nodes[v].update({k: (row[k].item() if hasattr(row[k], "item") else row[k]) for k in keep
                               if row[k] == row[k]})
        nx.write_graphml(h, out / "network.graphml")

    # ------------------------------------------------------------------ figures
    figs = {}
    if o.plots:
        log("figures …")
        pd_ = out / "plots"
        figs["degree"] = P.degree_plot(dist, M.powerlaw_fit(nodes.degree.to_numpy()), pd_ / "degree.png")
        figs["hubs"] = P.hub_scatter(nodes, pd_ / "hubs.png")
        figs["network"] = P.hub_network(g, nodes, member, pd_ / "hub_network.png", top=o.top, seed=o.seed)
        figs["corr"] = P.correlation_heatmap(corr, pd_ / "centrality_correlation.png")
        if len(mods):
            figs["modules"] = P.module_sizes(mods, pd_ / "modules.png")
            if len(mods) >= 2:
                figs["module_map"] = P.module_map(g, member, mods, pd_ / "module_map.png", seed=o.seed)
        figs["roles"] = P.role_plot(roles, nodes, pd_ / "roles.png")
        if curves is not None:
            figs["robustness"] = P.robustness_plot(curves, pd_ / "robustness.png")
        if not tests_df.empty:
            main_bg = o.control[0] if o.control else "all other genes"
            figs["auc"] = P.geneset_auc(tests_df[tests_df.background == main_bg], pd_ / "geneset_auc.png")
            figs["bins"] = P.degree_bin_plot(bins, list(sets), pd_ / "geneset_degree_bins.png")
            for nm, _ in o.gene_sets:
                f = P.geneset_network(g, nodes, member, sets[nm], nm, pd_ / f"network_{_safe_name(nm)}.png",
                                      seed=o.seed)
                if f is not None:
                    figs[f"setnet:{nm}"] = f

    # ------------------------------------------------------------------ report
    rep = Report(title=f"GeneNetwork: {name}",
                 subtitle=f"{summ['nodes']:,} genes · {summ['edges']:,} links · generated by genenetwork {__version__}")
    top_hub = nodes.sort_values("degree", ascending=False).index[0]
    rep.tiles = [(f"{summ['nodes']:,}", "genes"), (f"{summ['edges']:,}", "links"),
                 (f"{summ['mean_degree']:.1f}", "mean degree"),
                 (f"{100 * summ['lcc_fraction']:.1f}%", "genes in the largest component"),
                 (f"{modinfo['modularity']:.2f}", f"modularity, {modinfo['modules']} modules"),
                 (str(top_hub), f"top hub, {int(nodes.degree.max())} partners")]
    rep.h2("Input")
    rep.text(f"{ld.source} ({ld.fmt}). " + " · ".join(notes))
    rep.h2("Network summary")
    s_rows = [("genes (nodes)", f"{summ['nodes']:,}"), ("links (edges)", f"{summ['edges']:,}"),
              ("density", f"{summ['density']:.2e}"), ("mean / median / max degree",
                                                      f"{summ['mean_degree']:.2f} / {summ['median_degree']:.0f} / {summ['max_degree']:,}"),
              ("connected components", f"{summ['components']:,} (largest: {summ['lcc_nodes']:,} genes)"),
              ("average clustering / transitivity", f"{summ['average_clustering']:.3f} / {summ['transitivity']:.3f}"),
              ("degree assortativity", "–" if summ["degree_assortativity"] is None else f"{summ['degree_assortativity']:.3f}"),
              ("mean shortest path / diameter (largest component)",
               f"{summ['mean_path_length']:.2f} / {summ['diameter']}" + ("" if summ.get("path_exact") else
                                                                       f" (from {summ['path_sources']} sources)")),
              ("power-law tail", "–" if summ["powerlaw_alpha"] is None else
               f"α = {summ['powerlaw_alpha']:.2f} for k ≥ {summ['powerlaw_kmin']} ({summ['powerlaw_n_tail']:,} genes, KS {summ['powerlaw_ks']:.3f})")]
    if not null.get("skipped"):
        s_rows.append(("transitivity vs degree-preserving random graphs",
                       f"{null['observed_transitivity']:.3f} vs {null['random_mean']:.3f} ± {null['random_sd']:.3f} "
                       f"({null['fold']:.1f}×, {null['n_random']} rewired copies)"))
    rep.table(pd.DataFrame(s_rows, columns=["measure", "value"]))
    if "degree" in figs:
        rep.figure(figs["degree"])
        rep.note("A straight line on the log-log plot is the signature of a scale-free network. The KS distance "
                 "says how well the tail follows it; values above ~0.05 mean the power law is only a rough "
                 "description, which is the usual case for curated interactomes.")

    rep.h2("Hubs and bottlenecks")
    rep.text(f"Hubs are the top {100 * o.hub_fraction:g}% of genes by degree ({int(nodes.hub.sum()):,} genes, "
             f"degree ≥ {int(nodes[nodes.hub].degree.min())}); bottlenecks the top {100 * o.hub_fraction:g}% by "
             f"betweenness ({int(nodes.bottleneck.sum()):,}). Betweenness: {how['betweenness']}.")
    cls = nodes.hub_class.value_counts().reindex(H.HUB_CLASSES).fillna(0).astype(int)
    rep.table(pd.DataFrame({"class": cls.index, "genes": cls.to_numpy()}))
    cols = ["gene", "degree", "strength", "betweenness", "closeness", "eigenvector", "pagerank", "core", "module",
            "role", "hub_class"]
    rep.table(tbl[cols].head(30))
    rep.note("Sorted by the mean of the degree, betweenness, closeness, eigenvector and PageRank ranks. "
             "Every gene is in nodes.tsv.")
    for k in ("hubs", "network", "corr"):
        if k in figs:
            rep.figure(figs[k])

    rep.h2("Modules")
    rep.text(f"Louvain (resolution {o.resolution:g}, seed {o.seed}): {modinfo['modules']} modules with at least 3 "
             f"genes, modularity Q = {modinfo['modularity']:.3f} (weighted) / {modinfo['modularity_unweighted']:.3f} "
             f"(unweighted); {modinfo['nodes_in_small_modules']:,} genes fall in modules of 1-2 genes.")
    if len(mods):
        rep.table(mods.head(25))
    rc = nodes.role.value_counts().reindex(H.ROLES).dropna().astype(int)
    rep.table(pd.DataFrame({"role (Guimerà & Amaral)": rc.index, "genes": rc.to_numpy()}))
    for k in ("module_map", "modules", "roles"):
        if k in figs:
            rep.figure(figs[k])

    if curves is not None:
        rep.h2("Robustness")
        hl = "; ".join(f"{s}: {100 * v:.1f}%" if v is not None else f"{s}: > {100 * curves.removed_fraction.max():.0f}%"
                       for s, v in half.items())
        rep.text("Share of genes that must be removed to halve the largest component — " + hl + ".")
        if "robustness" in figs:
            rep.figure(figs["robustness"])

    if not tests_df.empty:
        rep.h2("Gene sets")
        mm = mapping_df.groupby("gene_set", sort=False).agg(
            genes=("input", "size"), found=("node", lambda s: int(s.notna().sum())),
            with_links=("has_links", "sum"), tested=("tested", "sum")).reset_index()
        rep.table(mm)
        rep.note("Gene symbols are matched by name, then through HGNC ids and previous or alias symbols when "
                 "STRING aliases are given; geneset_mapping.tsv lists every gene. "
                 + (f"{len(isolated):,} proteins known to the database have no link left at this cut-off; they "
                    "enter the tests with every centrality = 0 instead of being dropped, so a list of poorly "
                    "studied genes is not made to look more central than it is." if isolated else ""))
        show = tests_df[["gene_set", "background", "metric", "auc", "p_value", "q_value", "median_in_set",
                         "median_background", "n_set", "n_background"]].copy()
        show["p_value"] = show.p_value.map(_fmt_p)
        show["q_value"] = show.q_value.map(_fmt_p)
        rep.table(show)
        e = pd.DataFrame(enr)
        e["p_value"] = e.p_value.map(_fmt_p)
        rep.table(e)
        for k in ("auc", "bins"):
            if k in figs:
                rep.figure(figs[k])
        for k in [k for k in figs if k.startswith("setnet:")]:
            rep.figure(figs[k])

    rep.meta = {"input": ld.source, "sha256": sha256(ld.source), "format": ld.fmt,
                "info": o.network.info, "info_sha256": _sha_opt(o.network.info),
                "aliases": o.network.aliases, "aliases_sha256": _sha_opt(o.network.aliases),
                "gene_sets": {n: {"path": p, "sha256": sha256(p) if Path(p).exists() else None} for n, p in all_sets},
                "parameters": {"min_score": o.network.min_score, "hub_fraction": o.hub_fraction,
                               "betweenness": how["betweenness"], "resolution": o.resolution, "seed": o.seed,
                               "seeds": o.network.seeds, "hops": o.network.hops, "lcc_only": o.network.lcc_only},
                "command": o.command, "versions": _versions(), "runtime_s": round(time.time() - t0, 1)}
    data = {"summary": summ, "modules_info": modinfo, "methods": how, "null_model": null, "half_life": half,
            "hub_classes": cls.to_dict(), "roles": rc.to_dict(),
            "top_genes": tbl[cols].head(50).to_dict("records"),
            "geneset_tests": tests_df.to_dict("records") if not tests_df.empty else [],
            "geneset_hub_enrichment": enr, "notes": notes}
    rep.write(out, "genenetwork_report", data)
    log(f"done in {time.time() - t0:.0f} s")
    return {**data, "graph": g, "nodes": nodes}


def _sha_opt(path) -> str | None:
    """SHA-256 of an optional side file (--info, --aliases); None when not given or not on disk."""
    return sha256(path) if path and Path(path).exists() else None


def run_compare(path1: str, path2: str, outdir: str | Path, o1: NetworkOptions, o2: NetworkOptions,
                labels: tuple[str, str] | None = None, top_fraction: float = 0.05, plots: bool = True,
                command: str = "", log=print) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    labels = labels or (Path(path1).name, Path(path2).name)
    ld1, g1, n1 = prepare(path1, o1, log)
    ld2, g2, n2 = prepare(path2, o2, log)
    res, rows = C.compare_graphs(g1, g2, top_fraction=top_fraction)
    write_tsv(rows, out / "shared_genes.tsv")
    figs = {}
    if plots:
        figs["scatter"] = P.compare_plot(rows, labels, out / "plots" / "degree_scatter.png")
    rep = Report(title=f"GeneNetwork comparison: {labels[0]} vs {labels[1]}",
                 subtitle=f"generated by genenetwork {__version__}")
    rep.tiles = [(f"{res['shared_nodes']:,}", "genes in both"), (f"{res['shared_edges']:,}", "links in both"),
                 (f"{res['edge_jaccard']:.2f}", "link Jaccard (shared genes)"),
                 (f"{res['degree_spearman']:.2f}", "degree Spearman ρ"),
                 (f"{res['shared_hubs']} / {res['top_k']}", f"top-{100 * top_fraction:g}% hubs shared")]
    rep.h2("Inputs")
    rep.text(f"1: {path1} — " + " · ".join(n1))
    rep.text(f"2: {path2} — " + " · ".join(n2))
    rep.h2("Overlap")
    rep.table(pd.DataFrame([(k, v) for k, v in res.items()], columns=["measure", "value"]))
    rep.note("Links are compared only among genes present in both networks, so a database that simply "
             "covers more genes is not counted as disagreeing.")
    rep.h2("Hubs")
    rep.table(rows[rows.hub_1 | rows.hub_2].head(60))
    if "scatter" in figs:
        rep.figure(figs["scatter"])
    rep.meta = {"inputs": [path1, path2], "sha256": [sha256(path1), sha256(path2)],
                "info": [o1.info, o2.info], "info_sha256": [_sha_opt(o1.info), _sha_opt(o2.info)],
                "aliases": [o1.aliases, o2.aliases], "aliases_sha256": [_sha_opt(o1.aliases), _sha_opt(o2.aliases)],
                "parameters": {"min_score": [o1.min_score, o2.min_score], "top_fraction": top_fraction},
                "command": command, "versions": _versions(), "runtime_s": round(time.time() - t0, 1)}
    rep.write(out, "genenetwork_compare", {"comparison": res, "labels": labels})
    return res
