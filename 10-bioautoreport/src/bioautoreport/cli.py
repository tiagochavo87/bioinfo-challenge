"""Command line: bioautoreport collect | rerun | table."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="bioautoreport",
        description="Turn analysis outputs into one reproducible report: collect the JSON reports of the "
                    "bioinfo-challenge tools (results, data lineage, input hashes, provenance, replay scripts, "
                    "methods text), rerun them to check they reproduce, or profile any table with rank-based "
                    "statistics.")
    p.add_argument("-V", "--version", action="version", version=f"bioautoreport {__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    c = sub.add_parser("collect", help="one report over every tool report found under the given folders")
    c.add_argument("roots", nargs="+", help="folders (searched recursively) or report JSON files")
    c.add_argument("--exclude", action="append", help="skip paths containing this text or matching this glob")
    c.add_argument("--rerun", action="store_true", help="also run every recorded command again and compare")
    c.add_argument("--only", action="append", help="with --rerun: only runs whose id contains this text")
    _rerun_opts(c)
    c.add_argument("-o", "--outdir", default="bioautoreport_collect")
    _common(c)

    r = sub.add_parser("rerun", help="run recorded commands again and compare with the committed reports")
    r.add_argument("roots", nargs="+")
    r.add_argument("--only", action="append", help="only runs whose id contains this text (repeatable)")
    r.add_argument("--exclude", action="append")
    r.add_argument("--keep", metavar="DIR", help="keep the rerun outputs in DIR")
    _rerun_opts(r)
    r.add_argument("-o", "--outdir", default="bioautoreport_rerun")
    _common(r)

    t = sub.add_parser("table", help="statistics and figures for any TSV/CSV (optionally by group or vs a target)")
    t.add_argument("table", help="TSV, CSV or .gz")
    t.add_argument("--group", help="categorical column: compare every numeric column between its groups")
    t.add_argument("--target", help="numeric column: correlate every other numeric column with it")
    t.add_argument("--columns", help="comma-separated numeric columns to use [all]")
    t.add_argument("--exclude", help="comma-separated columns to leave out")
    t.add_argument("--sep", help="delimiter [from the extension, else sniffed]")
    t.add_argument("--alpha", type=float, default=0.05, help="FDR level for the findings [0.05]")
    t.add_argument("-o", "--outdir", default="bioautoreport_table")
    _common(t)
    return p


def _rerun_opts(p):
    p.add_argument("--timeout", type=int, default=900, help="seconds per run [900]")
    p.add_argument("--rtol", type=float, default=1e-6, help="relative tolerance for numbers [1e-6]")


def _common(p):
    p.add_argument("--name", help="title of the report")
    p.add_argument("--no-plots", action="store_true")


def _csv(s):
    return [x.strip() for x in s.split(",") if x.strip()] if s else None


def main(argv: list[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    raw = [a.encode("utf-8", "surrogateescape").decode("utf-8", "replace")
           for a in (sys.argv[1:] if argv is None else argv)]
    args = build_parser().parse_args(raw)
    from . import pipeline as PL
    from .provenance import quote_posix
    cmd = quote_posix(["bioautoreport"] + raw)  # quoted, so it can be pasted back
    log = lambda s: print(s, file=sys.stderr)  # noqa: E731
    o = PL.Options(name=args.name, plots=not args.no_plots, command=cmd, log=log)
    try:
        if args.command == "collect":
            r = PL.run_collect(args.roots, args.outdir, o, args.exclude, args.rerun, args.only, args.timeout,
                               args.rtol)
            print(f"{r['runs']} runs of {r['tools']} tools · {r['match']}/{r['inputs']} inputs match their SHA-256 "
                  f"· {r['complete']}/{r['runs']} with complete provenance")
            if r["rerun"] is not None:
                print(r["rerun"]["verdict"].value_counts().to_string())
            print(f"report: {Path(args.outdir) / 'bioautoreport_collect.html'}")
        elif args.command == "rerun":
            r = PL.run_rerun(args.roots, args.outdir, o, args.only, args.exclude, args.timeout, args.rtol, args.keep)
            for x in r["rows"].itertuples():
                print(f"{x.run}: {x.verdict}")
            print(f"report: {Path(args.outdir) / 'bioautoreport_rerun.html'}")
        else:
            r = PL.run_table(args.table, args.outdir, o, args.group, args.target, args.sep, _csv(args.columns),
                             _csv(args.exclude), args.alpha)
            for _, t in r["findings"][:5]:
                print("- " + t.replace("**", ""))
            print(f"report: {Path(args.outdir) / 'bioautoreport_table.html'}")
        return 0
    except (ValueError, FileNotFoundError, KeyError) as e:
        print(f"bioautoreport: error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
