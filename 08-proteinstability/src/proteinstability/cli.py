"""Command-line interface: `proteinstability profile | compare | tm | protein`."""
from __future__ import annotations

import argparse
import shlex
import sys
from pathlib import Path

from . import __version__
from .scales import HYDROPATHY, PKA


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="proteinstability",
        description="Physicochemical properties and stability indices (MW, pI, charge, GRAVY, instability and "
                    "aliphatic index, extinction coefficient, N-end rule half-life, thermal-adaptation signatures) "
                    "for single proteins and whole proteomes, ExPASy ProtParam conventions.")
    p.add_argument("-V", "--version", action="version", version=f"proteinstability {__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    pr = sub.add_parser("profile", help="every index for every protein of a proteome, with a report")
    pr.add_argument("proteins", help="protein FASTA (plain or .gz; UniProt headers understood) or TSV with id/sequence")
    pr.add_argument("-o", "--outdir", default="proteinstability_out")
    _common(pr)

    cp = sub.add_parser("compare", help="compare proteomes, optionally against a trait such as growth temperature")
    cp.add_argument("proteomes", nargs="+", help="two or more protein FASTA files; the file name (without "
                                                "extension) is the proteome's key")
    cp.add_argument("-o", "--outdir", default="proteinstability_compare")
    cp.add_argument("--meta", help="TSV with a 'key' column matching the file names, plus any traits "
                                   "(e.g. data/organisms.tsv)")
    cp.add_argument("--trait", help="numeric column of --meta to correlate with (e.g. ogt_c)")
    cp.add_argument("--min-family", type=int, default=8,
                    help="protein names shared by at least this many proteomes form a family [8]")
    _common(cp)

    tm = sub.add_parser("tm", help="sequence indices against measured melting temperatures")
    tm.add_argument("table", help="TSV with id, sequence and a melting temperature column (plain or .gz)")
    tm.add_argument("-o", "--outdir", default="proteinstability_tm")
    tm.add_argument("--tm-column", default="tm", help="column holding the melting temperature [tm]")
    tm.add_argument("--group", default="organism", help="column that splits the table into organisms [organism]")
    tm.add_argument("--folds", type=int, default=5, help="cross-validation folds [5]")
    _common(tm)

    one = sub.add_parser("protein", help="ProtParam-style card with profiles for one or a few proteins")
    one.add_argument("proteins", nargs="?", help="protein FASTA or TSV")
    one.add_argument("--id", action="append", help="accession or gene name to pick (repeatable)")
    one.add_argument("--sequence", help="a raw sequence instead of a file")
    one.add_argument("-o", "--outdir", default="proteinstability_protein")
    one.add_argument("--window", type=int, default=30, help="window of the local instability profile [30]")
    _common(one)
    return p


def _common(p):
    g = p.add_argument_group("options")
    g.add_argument("--ph", type=float, default=7.0, help="pH for the net charge column [7.0]")
    g.add_argument("--pka", choices=sorted(PKA), default="bjellqvist",
                   help="pKa set for pI and charge [bjellqvist = ExPASy]")
    g.add_argument("--hydropathy", choices=sorted(HYDROPATHY), default="kd",
                   help="scale for GRAVY [kd = Kyte-Doolittle]")
    g.add_argument("--min-length", type=int, default=1, help="skip shorter sequences [1]")
    g.add_argument("--name", help="title of the report")
    g.add_argument("--no-plots", action="store_true")


def main(argv: list[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    args = build_parser().parse_args(argv)
    from . import pipeline as PL
    cmd = shlex.join(["proteinstability"] + list(sys.argv[1:] if argv is None else argv))
    log = lambda s: print(s, file=sys.stderr)  # noqa: E731
    o = PL.Options(ph=args.ph, pka=args.pka, hydropathy=args.hydropathy, min_length=args.min_length,
                   plots=not args.no_plots, name=args.name, command=cmd, log=log)
    try:
        if args.command == "profile":
            s = PL.run_profile(args.proteins, args.outdir, o)
            print(f"{s['proteins']:,} proteins · median pI {s['median_pi']:.2f} · "
                  f"{s['unstable_fraction']:.0%} with instability index >= 40")
            print(f"report: {Path(args.outdir) / 'proteinstability_report.html'}")
        elif args.command == "compare":
            r = PL.run_compare(args.proteomes, args.outdir, o, args.meta, args.trait, args.min_family)
            line = f"{r['proteomes']} proteomes · {r['proteins']:,} proteins"
            if r["top"]:
                line += f" · strongest with {args.trait}: {r['top']['index']} (rho {r['top']['spearman_rho']:+.2f})"
            print(line)
            print(f"report: {Path(args.outdir) / 'proteinstability_compare.html'}")
        elif args.command == "tm":
            r = PL.run_tm(args.table, args.outdir, o, args.tm_column, args.group, args.folds)
            print(f"{r['proteins']:,} proteins · instability index vs Tm (Spearman): " +
                  ", ".join(f"{k} {v:+.2f}" for k, v in r["instability_rho"].items()))
            print(f"report: {Path(args.outdir) / 'proteinstability_tm.html'}")
        else:
            if not args.proteins and not args.sequence:
                raise ValueError("give a FASTA/TSV file or --sequence")
            r = PL.run_protein(args.proteins, args.outdir, o, args.id, args.sequence, args.window)
            for c in r["cards"]:
                p = c["properties"]
                print(f"{c['id']}: {p['Number of amino acids']} aa · MW {p['Molecular weight (average)']} · "
                      f"pI {p['Theoretical pI']} · II {p['Instability index']} · GRAVY {p['GRAVY']}")
            print(f"report: {Path(args.outdir) / 'proteinstability_protein.html'}")
        return 0
    except (ValueError, FileNotFoundError, KeyError) as e:
        print(f"proteinstability: error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
