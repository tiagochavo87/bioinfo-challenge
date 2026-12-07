"""Command-line interface: `genenetwork analyze | compare`."""
from __future__ import annotations

import argparse
import shlex
import sys
from pathlib import Path

from . import __version__


def _network_args(p: argparse.ArgumentParser, suffix: str = "") -> None:
    g = p.add_argument_group(f"network input{suffix}")
    g.add_argument(f"--format{suffix}", dest=f"format{suffix.replace('-', '_')}", default="auto",
                   choices=["auto", "string", "biogrid", "edgelist"], help="input format [auto]")
    g.add_argument(f"--min-score{suffix}", dest=f"min_score{suffix.replace('-', '_')}", type=int, default=0,
                   help="STRING combined_score cut-off, 0-1000 (400 medium, 700 high, 900 highest) [0]")
    g.add_argument(f"--info{suffix}", dest=f"info{suffix.replace('-', '_')}",
                   help="STRING protein.info file: show gene names instead of protein ids")
    g.add_argument(f"--aliases{suffix}", dest=f"aliases{suffix.replace('-', '_')}",
                   help="STRING protein.aliases file: map gene lists through HGNC ids and old symbols")


def _common(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("other inputs")
    g.add_argument("--organism", type=int, help="BioGRID: keep interactions where both partners have this NCBI taxid")
    g.add_argument("--all-biogrid", action="store_true", help="BioGRID: keep genetic interactions too (default: physical)")
    g.add_argument("--weight-column", help="edge list: name of the weight column")
    s = p.add_argument_group("subnetwork")
    s.add_argument("--seeds", help="analyse only these genes and their neighbours: comma-separated or a file")
    s.add_argument("--hops", type=int, default=1, help="neighbourhood radius around --seeds [1]")
    s.add_argument("--max-nodes", type=int, help="cap the neighbourhood, keeping neighbours most linked to the seeds")
    s.add_argument("--lcc", action="store_true", help="keep only the largest connected component")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="genenetwork",
        description="Gene interaction networks with NetworkX: centralities, hub and bottleneck genes, Louvain "
                    "modules and module roles, robustness to hub removal, and tests of whether a gene list "
                    "(for example essential genes) sits in central positions.")
    p.add_argument("-V", "--version", action="version", version=f"genenetwork {__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    an = sub.add_parser("analyze", help="full report (HTML, Markdown, JSON, TSV tables and figures)")
    an.add_argument("network", help="STRING links file, BioGRID TAB3 file, or an edge list (TSV/CSV/SIF)")
    _network_args(an)
    _common(an)
    h = an.add_argument_group("analysis")
    h.add_argument("--hub-fraction", type=float, default=0.05, help="top fraction called hubs / bottlenecks [0.05]")
    h.add_argument("--betweenness-k", type=int, help="estimate betweenness from this many random source genes "
                                                     "(default: exact up to --exact-limit genes, else 2000)")
    h.add_argument("--exact-limit", type=int, default=25000, help="largest network with exact betweenness [25000]")
    h.add_argument("--resolution", type=float, default=1.0, help="Louvain resolution; >1 gives smaller modules [1]")
    h.add_argument("--gene-set", action="append", default=[], metavar="NAME=FILE",
                   help="gene list to test for centrality (repeatable); FILE may be a comma list")
    h.add_argument("--control", metavar="NAME=FILE", help="background gene list for the tests (e.g. non-essential genes)")
    h.add_argument("--no-robustness", action="store_true", help="skip the node-removal scan")
    h.add_argument("--no-null", action="store_true", help="skip the rewired random-graph comparison")
    h.add_argument("--seed", type=int, default=1, help="random seed [1]")
    o = an.add_argument_group("output")
    o.add_argument("-o", "--outdir", default="genenetwork_out", help="output directory [genenetwork_out]")
    o.add_argument("--name", help="label for the data set (default: file name)")
    o.add_argument("--top", type=int, default=40, help="genes drawn in the hub network figure [40]")
    o.add_argument("--graphml", action="store_true", help="also write network.graphml (opens in Cytoscape/Gephi)")
    o.add_argument("--no-plots", action="store_true", help="skip figures")

    cp = sub.add_parser("compare", help="compare two networks over the same genes")
    cp.add_argument("network1")
    cp.add_argument("network2")
    _network_args(cp, "")
    _network_args(cp, "2")
    _common(cp)
    cp.add_argument("--labels", help="two names for the report, comma-separated")
    cp.add_argument("--hub-fraction", type=float, default=0.05)
    cp.add_argument("-o", "--outdir", default="genenetwork_compare")
    cp.add_argument("--no-plots", action="store_true")
    return p


def _pair(text: str) -> tuple[str, str]:
    name, sep, path = text.partition("=")
    if not sep or not name or not path:
        raise ValueError(f"expected NAME=FILE, got {text!r}")
    return name.strip(), path.strip()


def _seeds(text):
    if not text:
        return None
    from .io import read_gene_list
    return read_gene_list(text)


def main(argv: list[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    args = build_parser().parse_args(argv)
    from .pipeline import AnalyzeOptions, NetworkOptions, run_analyze, run_compare
    cmd = shlex.join(["genenetwork"] + list(sys.argv[1:] if argv is None else argv))
    log = lambda s: print(s, file=sys.stderr)  # noqa: E731
    try:
        common = dict(organism=args.organism, all_biogrid=args.all_biogrid, weight_column=args.weight_column,
                      seeds=_seeds(args.seeds), hops=args.hops, max_nodes=args.max_nodes, lcc_only=args.lcc)
        n1 = NetworkOptions(fmt=args.format, min_score=args.min_score, info=args.info, aliases=args.aliases, **common)
        if args.command == "compare":
            n2 = NetworkOptions(fmt=args.format2, min_score=args.min_score2, info=args.info2 or args.info,
                                aliases=args.aliases2 or args.aliases, **common)
            labels = tuple(args.labels.split(",", 1)) if args.labels else None
            r = run_compare(args.network1, args.network2, args.outdir, n1, n2, labels=labels,
                            top_fraction=args.hub_fraction, plots=not args.no_plots, command=cmd, log=log)
            print(f"{r['shared_nodes']:,} shared genes · {r['shared_edges']:,} shared links · link Jaccard "
                  f"{r['edge_jaccard']:.3f} · degree rho {r['degree_spearman']:.2f} · hubs shared "
                  f"{r['shared_hubs']}/{r['top_k']}")
            print(f"report: {Path(args.outdir) / 'genenetwork_compare.html'}")
            return 0
        o = AnalyzeOptions(network=n1, hub_fraction=args.hub_fraction, betweenness_k=args.betweenness_k,
                           exact_limit=args.exact_limit, resolution=args.resolution,
                           gene_sets=[_pair(x) for x in args.gene_set],
                           control=_pair(args.control) if args.control else None,
                           robustness=not args.no_robustness, null_model=not args.no_null, plots=not args.no_plots,
                           graphml=args.graphml, name=args.name, seed=args.seed, top=args.top, command=cmd, log=log)
        if not 0 < o.hub_fraction < 1:
            raise ValueError("--hub-fraction must be between 0 and 1")
        r = run_analyze(args.network, args.outdir, o)
        s = r["summary"]
        top = ", ".join(str(t["gene"]) for t in r["top_genes"][:5])
        print(f"{s['nodes']:,} genes · {s['edges']:,} links · {r['modules_info']['modules']} modules "
              f"(Q {r['modules_info']['modularity']:.2f}) · top genes: {top}")
        for t in r["geneset_tests"]:
            if t["metric"] == "degree":
                print(f"{t['gene_set']} vs {t['background']}: degree AUC {t['auc']:.3f} (p {t['p_value']:.1e})")
        print(f"report: {Path(args.outdir) / 'genenetwork_report.html'}")
    except (ValueError, FileNotFoundError, OSError, KeyError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 0
