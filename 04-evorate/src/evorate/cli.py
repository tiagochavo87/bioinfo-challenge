"""Command-line interface: `evorate pairs | align`."""
from __future__ import annotations

import argparse
import shlex
import sys
from pathlib import Path

from . import __version__


def _common(p: argparse.ArgumentParser) -> None:
    m = p.add_argument_group("methods")
    m.add_argument("--methods", default="ng86,lwl85,ml",
                   help="comma-separated: ng86, lwl85, ml (ML also gives the selection test) [ng86,lwl85,ml]")
    m.add_argument("--code", type=int, help="NCBI genetic code (default: transl_table of the CDS for `pairs`, 1 "
                                            "for `align`; 11 = bacteria/plastids, 2 = vertebrate mitochondria)")
    m.add_argument("--bootstrap", type=int, default=200, help="codon bootstrap replicates for the NG86 ω interval, "
                                                              "0 = off [200]")
    m.add_argument("--seed", type=int, default=1, help="random seed for the bootstrap [1]")
    m.add_argument("--alpha", type=float, default=0.05, help="FDR level for the selection calls [0.05]")
    w = p.add_argument_group("sliding windows")
    w.add_argument("--window", type=int, default=30, help="window size in codons [30]")
    w.add_argument("--step", type=int, default=5, help="window step in codons [5]")
    p.add_argument("--threads", type=int, default=1, help="worker processes for the ML fits [1]")
    p.add_argument("-o", "--outdir", default="evorate_out", help="output directory [evorate_out]")
    p.add_argument("--no-plots", action="store_true", help="skip figures")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="evorate",
        description="dN/dS (ω) between protein-coding sequences: Nei-Gojobori, Li-Wu-Luo and codon-model maximum "
                    "likelihood, likelihood-ratio tests of ω = 1, codon bootstrap and sliding windows.")
    p.add_argument("-V", "--version", action="version", version=f"evorate {__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    r = sub.add_parser("pairs", help="orthologous genes between two annotated genomes (GenBank)")
    r.add_argument("genbank_a")
    r.add_argument("genbank_b")
    r.add_argument("--orthologs", help="ortholog pairs: orthologs.tsv from OrthologFinder (tool 03) or any TSV "
                                       "whose first two columns are protein_ids of A and B; default: genes "
                                       "with the same /gene name")
    r.add_argument("--name-a", help="label for genome A (default: file name)")
    r.add_argument("--name-b", help="label for genome B (default: file name)")
    r.add_argument("--windows", default="", help="comma-separated genes to scan with sliding windows")
    _common(r)

    a = sub.add_parser("align", help="every pair of sequences in one codon alignment (FASTA or PHYLIP/PAML)")
    a.add_argument("alignment")
    a.add_argument("--name", help="label for the data set (default: file name)")
    a.add_argument("--window-max-ds", type=float,
                   help="pool only pairs with dS at most this value in the sliding windows (default: all usable "
                        "pairs); distant pairs dilute selection that happened between close relatives")
    _common(a)
    return p


def main(argv: list[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    args = build_parser().parse_args(argv)
    from .pipeline import RunOptions, run_align, run_pairs
    from .selection import Options

    methods = tuple(m.strip().lower() for m in args.methods.split(",") if m.strip())
    bad = set(methods) - {"ng86", "lwl85", "ml"}
    if bad:
        print(f"error: unknown method(s) {sorted(bad)}; choose from ng86, lwl85, ml", file=sys.stderr)
        return 1
    opts = RunOptions(sel=Options(methods=methods, bootstrap=args.bootstrap, seed=args.seed, alpha=args.alpha),
                      threads=args.threads, window=args.window, step=args.step, plots=not args.no_plots,
                      window_max_ds=getattr(args, "window_max_ds", None),
                      code=args.code, command=shlex.join(["evorate"] + list(sys.argv[1:] if argv is None else argv)))
    try:
        if args.command == "pairs":
            s = run_pairs(args.genbank_a, args.genbank_b, args.outdir, opts, args.orthologs, args.name_a,
                          args.name_b, [g.strip() for g in args.windows.split(",") if g.strip()])
            c = s["selection_counts"]
            print(f"{s['genes_analysed']} genes · median ω {s['median_omega']:.3f} · "
                  f"purifying {c.get('purifying', 0)} · positive {c.get('positive', 0)}")
        else:
            s = run_align(args.alignment, args.outdir, opts, args.name)
            print(f"{s['pairs']} pairs · median ω {s['median_omega']:.3f} · pairs with ω > 1: "
                  f"{s['pairs_omega_gt_1']} · windows with ω > 1: {len(s['windows_omega_gt_1'])}")
        print(f"report: {Path(args.outdir) / 'evorate_report.html'}")
    except (ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 0
