"""Command-line interface: `phylocompare compare | matrix | consensus`."""
from __future__ import annotations

import argparse
import glob
import sys
import warnings

from . import __version__


def _common(p: argparse.ArgumentParser, many: bool = True) -> None:
    p.add_argument("-o", "--outdir", default="phylocompare_out", help="output directory [phylocompare_out]")
    p.add_argument("--format", choices=["newick", "nexus"], help="force input format (default: auto-detect)")
    p.add_argument("--no-plots", action="store_true", help="skip figures")
    if many:
        p.add_argument("--burnin", type=float, default=0,
                       help="trees to drop from the start of EACH file: a count (e.g. 250) or a fraction "
                            "(e.g. 0.25) [0]")
        p.add_argument("--thin", type=int, default=1, help="keep one tree in N after burn-in [1]")
        p.add_argument("--first", action="store_true",
                       help="use only the first tree of each file (e.g. MrBayes .con files hold two copies)")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="phylocompare",
        description="Compare phylogenetic trees: Robinson–Foulds distance (raw, normalized, weighted), "
                    "shared/conflicting splits, tanglegrams, tree-space maps and consensus trees. "
                    "Reads Newick and Nexus (MrBayes, BEAST, RAxML, IQ-TREE output), optionally gzipped.")
    p.add_argument("-V", "--version", action="version", version=f"phylocompare {__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    c = sub.add_parser("compare", help="compare two trees in detail (RF, splits, tanglegram)")
    c.add_argument("tree_a", help="first tree file")
    c.add_argument("tree_b", help="second tree file")
    c.add_argument("--index-a", type=int, default=1, help="which tree of file A to use, 1-based [1]")
    c.add_argument("--index-b", type=int, default=1, help="which tree of file B to use, 1-based [1]")
    c.add_argument("--rooted", action="store_true", help="compare rooted clusters instead of bipartitions")
    c.add_argument("--outgroup", help="taxon (or comma-separated taxa) used to root the tanglegram drawing")
    _common(c, many=False)

    m = sub.add_parser("matrix", help="pairwise RF matrix, heatmap and tree-space PCoA for many trees")
    m.add_argument("trees", nargs="+", help="one or more tree files (every tree in each file is used)")
    m.add_argument("--rooted", action="store_true", help="compare rooted clusters instead of bipartitions")
    _common(m)

    k = sub.add_parser("consensus", help="majority-rule / strict consensus and split frequencies")
    k.add_argument("trees", nargs="+", help="one or more tree files (bootstrap replicates, MCMC samples…)")
    k.add_argument("--min-freq", type=float, default=0.5,
                   help="keep splits in MORE than this fraction of trees; 0.5 = majority rule, 1 = strict [0.5]")
    k.add_argument("--greedy", action="store_true",
                   help="then add compatible lower-frequency splits (extended majority rule)")
    k.add_argument("--reference", help="map split support from the input trees onto this tree")
    k.add_argument("--outgroup", help="taxon (or comma-separated taxa) used to root the drawings")
    _common(k)
    return p


def expand(paths: list[str]) -> list[str]:
    """Expand wildcards ourselves: PowerShell and cmd.exe pass `run*.t.gz` through unexpanded."""
    out = []
    for p in paths:
        hits = sorted(glob.glob(p)) if any(ch in p for ch in "*?[") else []
        out.extend(hits or [p])
    return out


def _summary(cmd: str, res: dict) -> str:
    if cmd == "compare":
        d = res["distance"]
        line = (f"RF = {d['rf']} / {d['max_rf']} (normalized {d['rf_normalized']:.3f}) · shared splits "
                f"{d['shared']} · conflicting {res['n_conflicting']} · unresolved {res['n_unresolved']}")
        if d["weighted_rf"] is not None:
            line += f" · weighted RF {d['weighted_rf']:.4g} · branch score {d['branch_score']:.4g}"
        return line
    if cmd == "matrix":
        return (f"{res['n_trees']} trees · mean RF {res['rf_mean']:.2f} (range {res['rf_min']}–{res['rf_max']}) · "
                f"mean normalized RF {res['nrf_mean']:.3f} · most central tree: {res['medoid']}")
    line = (f"{res['n_trees']} trees · {res['n_consensus_splits']} splits in consensus · "
            f"mean RF to consensus {res['mean_rf_to_consensus']:.2f}")
    if res.get("reference"):
        r = res["reference"]
        line += f" · mean support on reference {r['mean_support']:.2f} ({r['splits_below_0.5']} splits < 0.5)"
    return line


def main(argv: list[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):  # Windows consoles may default to cp1252
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    a = build_parser().parse_args(argv)
    from . import pipeline
    from .pipeline import run_compare, run_consensus, run_matrix  # heavy imports only after parsing
    pipeline.COMMAND_ARGV = list(sys.argv[1:] if argv is None else argv)

    warnings.simplefilter("default")
    warnings.formatwarning = lambda msg, *args, **kw: f"phylocompare: warning: {msg}\n"
    try:
        if a.command == "compare":
            res = run_compare(a.tree_a, a.tree_b, a.outdir, a.rooted, a.outgroup, not a.no_plots, a.format,
                              a.index_a, a.index_b)
        elif a.command == "matrix":
            res = run_matrix(expand(a.trees), a.outdir, a.burnin, a.thin, a.rooted, not a.no_plots, a.format, a.first)
        else:
            res = run_consensus(expand(a.trees), a.outdir, a.burnin, a.thin, a.min_freq, a.greedy, a.reference,
                                a.outgroup, not a.no_plots, a.format, a.first)
    except (OSError, ValueError) as exc:
        print(f"phylocompare: error: {exc}", file=sys.stderr)
        return 1
    print(_summary(a.command, res))
    print(f"report: {res['paths']['html']}")
    return 0
