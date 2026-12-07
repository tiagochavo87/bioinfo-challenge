"""Command-line interface: `orthologfinder rbh | groups | check`."""
from __future__ import annotations

import argparse
import glob
import shlex
import sys
from pathlib import Path

from . import __version__
from .hits import HitFilter
from .search import DOCKER_IMAGE, SearchError, SearchOptions, status


def _common(p: argparse.ArgumentParser) -> None:
    s = p.add_argument_group("search")
    s.add_argument("--backend", default="auto", choices=["auto", "blast", "docker", "diamond"],
                   help="auto = BLAST+ on the PATH, else DIAMOND, else BLAST+ in Docker [auto]")
    s.add_argument("--threads", type=int, default=1, help="CPU threads for the search [1]")
    s.add_argument("--max-targets", type=int, default=50, help="hits kept per query by the search tool [50]")
    s.add_argument("--fast", action="store_true",
                   help="BLAST without SEG soft-masking/Smith-Waterman; DIAMOND default instead of --more-sensitive")
    s.add_argument("--docker-image", default=DOCKER_IMAGE, help=f"image for --backend docker [{DOCKER_IMAGE}]")
    f = p.add_argument_group("filters (applied to both directions before RBH)")
    f.add_argument("--evalue", type=float, default=1e-5, help="maximum E-value [1e-5]")
    f.add_argument("--min-identity", type=float, default=0.0, help="minimum identity of the best HSP, %% [0]")
    f.add_argument("--min-coverage", type=float, default=0.5,
                   help="minimum aligned fraction of BOTH proteins, 0-1 [0.5]")
    f.add_argument("--tie-tolerance", type=float, default=0.0,
                   help="bit-score margin within which several best hits count as tied [0]")
    p.add_argument("-o", "--outdir", default="orthologfinder_out", help="output directory [orthologfinder_out]")
    p.add_argument("--no-plots", action="store_true", help="skip figures")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="orthologfinder",
        description="Find orthologs between proteomes by Reciprocal Best Hits (RBH). Searches with BLAST+ "
                    "(native or the ncbi/blast Docker image) or DIAMOND, or reads tabular hits you already have. "
                    "Input: protein FASTA or annotated GenBank (CDS translations), optionally .gz.")
    p.add_argument("-V", "--version", action="version", version=f"orthologfinder {__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    r = sub.add_parser("rbh", help="orthologs between two proteomes, with statistics, figures and validation")
    r.add_argument("proteome_a")
    r.add_argument("proteome_b")
    r.add_argument("--name-a", help="label for proteome A (default: file name)")
    r.add_argument("--name-b", help="label for proteome B (default: file name)")
    r.add_argument("--hits-ab", help="skip the search: tabular hits of A (query) against B (outfmt 6, 12 or 14 cols)")
    r.add_argument("--hits-ba", help="skip the search: tabular hits of B (query) against A")
    r.add_argument("--hits-dir", help="reuse <A>__vs__<B>.tsv[.gz] files from this folder (as written in OUTDIR/search)")
    r.add_argument("--truth", default="auto",
                   help="validation reference: gene | product | none | FILE with two columns (id in A, id in B); "
                        "auto = gene names when both annotations have them, else product names [auto]")
    _common(r)

    g = sub.add_parser("groups", help="ortholog groups across 2+ proteomes from all pairwise RBH")
    g.add_argument("proteomes", nargs="+", help="protein FASTA / GenBank files (wildcards allowed)")
    g.add_argument("--hits-dir", help="reuse <A>__vs__<B>.tsv[.gz] files from this folder; missing pairs are searched")
    _common(g)

    sub.add_parser("check", help="show which search backends are available")
    return p


def expand(paths: list[str]) -> list[str]:
    out = []
    for p in paths:
        hits = sorted(glob.glob(p))
        out.extend(hits if hits else [p])
    return out


def main(argv: list[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    args = build_parser().parse_args(argv)
    if args.command == "check":
        for k, ok in status().items():
            print(f"{k:8s} {'available' if ok else 'not found'}")
        return 0

    from .pipeline import RunOptions, run_groups, run_rbh
    opts = RunOptions(
        backend=args.backend,
        search=SearchOptions(evalue=max(args.evalue, 1e-3),
                             threads=args.threads, max_targets=args.max_targets, sensitive=not args.fast,
                             docker_image=args.docker_image),
        filt=HitFilter(args.evalue, args.min_identity, args.min_coverage),
        tie_tolerance=args.tie_tolerance, plots=not args.no_plots,
        hits_dir=Path(args.hits_dir) if args.hits_dir else None,
        truth=getattr(args, "truth", "none"),
        command=shlex.join(["orthologfinder"] + list(sys.argv[1:] if argv is None else argv)))
    try:
        if args.command == "rbh":
            s = run_rbh(args.proteome_a, args.proteome_b, args.outdir, opts, args.name_a, args.name_b,
                        args.hits_ab, args.hits_ba)
            v = s["validation"]
            msg = f"{s['rbh_pairs']} RBH pairs"
            if v and v.get("precision") == v.get("precision"):
                msg += f" · precision {v['precision']:.1%} · recall {v['recall']:.1%} ({v['key']})"
            print(msg)
            print(f"report: {Path(args.outdir) / 'orthologfinder_report.html'}")
        else:
            s = run_groups(expand(args.proteomes), args.outdir, opts)
            gq = s["groups"]
            print(f"{gq['groups_with_2plus_members']} groups · {gq['core_single_copy']} single-copy core")
            print(f"report: {Path(args.outdir) / 'orthologfinder_groups.html'}")
    except (SearchError, ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 0
