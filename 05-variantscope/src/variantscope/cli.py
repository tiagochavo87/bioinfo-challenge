"""Command-line interface: `variantscope stats | filter | fetch`."""
from __future__ import annotations

import argparse
import shlex
import sys
from pathlib import Path

from . import __version__


def _filters(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("filters (applied in this order)")
    g.add_argument("-r", "--region", help="CHROM or CHROM:START-END, 1-based (uses the .tbi index when present; "
                                          "'chr22' and '22' are treated as the same contig)")
    g.add_argument("--pass-only", action="store_true", help="keep records whose FILTER is PASS or '.'")
    g.add_argument("--min-qual", type=float, help="minimum QUAL")
    g.add_argument("--biallelic-only", action="store_true", help="drop records with more than one ALT allele")
    g.add_argument("--types", help="keep only these ALT types: snv, mnp, indel (= ins, del, complex), sv")
    g.add_argument("--max-missing", type=float, help="maximum fraction of samples with a missing genotype")
    g.add_argument("--min-af", type=float, help="minimum ALT allele frequency in the selected samples")
    g.add_argument("--max-af", type=float, help="maximum ALT allele frequency in the selected samples")
    g.add_argument("--keep-monomorphic", action="store_true",
                   help="keep ALT alleles nobody in the selected samples carries (dropped by default)")
    s = p.add_argument_group("samples and populations")
    s.add_argument("--panel", help="sample → population table (1000 Genomes .panel, or 'sample<TAB>group')")
    s.add_argument("--group-by", default="superpopulation", choices=["superpopulation", "population"],
                   help="which panel column defines the groups [superpopulation]")
    s.add_argument("--groups", help="keep only samples of these groups, comma-separated (e.g. YRI,CEU,CHB or AFR,EUR)")
    s.add_argument("--samples", help="keep only these samples: comma-separated, or a file with one per line")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="variantscope",
        description="VCF statistics in pure Python: SNV/indel/MNP classes, Ts/Tv, substitution spectra, "
                    "allele-frequency spectra, per-sample genotype counts, QUAL/FILTER, density along the "
                    "chromosome and population comparison (Fst, π, Tajima's D, PCA).")
    p.add_argument("-V", "--version", action="version", version=f"variantscope {__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    st = sub.add_parser("stats", help="full report (HTML, Markdown, JSON, TSV tables and figures)")
    st.add_argument("vcf", help="VCF file (.vcf, .vcf.gz, .vcf.bgz) or an http(s) URL of a bgzipped+tabix VCF")
    _filters(st)
    st.add_argument("--reference", help="FASTA of the same build (plain or .gz) for the 96-channel "
                                        "trinucleotide spectrum")
    st.add_argument("--window", type=int, default=50000, help="window size for density, π and Tajima's D [50000]")
    st.add_argument("--highlight", action="append", default=[],
                    help="shade a region on the density plot: NAME:START-END (repeatable)")
    st.add_argument("--focus", help="variants to list with their per-group frequencies: rsIDs or CHROM:POS, "
                                    "comma-separated")
    st.add_argument("--name", help="label for the data set (default: file name)")
    st.add_argument("-o", "--outdir", default="variantscope_out", help="output directory [variantscope_out]")
    st.add_argument("--no-plots", action="store_true", help="skip figures")

    fl = sub.add_parser("filter", help="write the records that pass the filters to a new VCF (.vcf or bgzipped .vcf.gz)")
    fl.add_argument("vcf")
    fl.add_argument("-o", "--output", required=True, help="output VCF; a .gz name is written as BGZF")
    _filters(fl)

    fe = sub.add_parser("fetch", help="download one region of a remote bgzipped+tabix VCF (pure-Python tabix)")
    fe.add_argument("url", help="URL or path of a .vcf.gz with a .tbi index next to it")
    fe.add_argument("-r", "--region", required=True, help="CHROM:START-END")
    fe.add_argument("-o", "--output", required=True, help="output .vcf.gz (BGZF)")
    fe.add_argument("--panel", help="sample → population table, used with --groups")
    fe.add_argument("--groups", help="keep only samples of these populations / superpopulations")
    fe.add_argument("--samples", help="keep only these samples: comma-separated or a file")
    fe.add_argument("--drop-info", action="store_true", help="replace INFO by '.' (smaller file)")
    return p


def _make_filters(args):
    from .io import parse_region
    from .scan import Filters, parse_types
    return Filters(region=parse_region(args.region), pass_only=args.pass_only, min_qual=args.min_qual,
                   types=parse_types(args.types), biallelic_only=args.biallelic_only,
                   max_missing=args.max_missing, min_af=args.min_af, max_af=args.max_af,
                   keep_monomorphic=args.keep_monomorphic)


def _split(text):
    return [t.strip() for t in text.split(",") if t.strip()] if text else None


def main(argv: list[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    args = build_parser().parse_args(argv)
    from .pipeline import StatsOptions, read_sample_list, run_filter, run_stats
    cmd = shlex.join(["variantscope"] + list(sys.argv[1:] if argv is None else argv))
    log = lambda s: print(s, file=sys.stderr)  # noqa: E731
    try:
        if args.command == "fetch":
            from .io import read_panel
            from .remote import fetch_region
            samples = read_sample_list(args.samples)
            if args.groups:
                if not args.panel:
                    raise ValueError("--groups needs --panel")
                gs = set(_split(args.groups))
                panel = read_panel(args.panel)
                chosen = [s for s, d in panel.items() if d["population"] in gs or d["superpopulation"] in gs]
                samples = sorted(set(samples or []) | set(chosen)) if samples else chosen
            s = fetch_region(args.url, args.region, args.output, samples=samples, keep_info=not args.drop_info,
                             log=log)
            print(f"{s.records:,} records · {s.samples:,} samples · {s.bytes_fetched / 1e6:.1f} MB transferred → "
                  f"{args.output}")
            return 0
        o = StatsOptions(filters=_make_filters(args), panel=args.panel, group_by=args.group_by,
                         groups=_split(args.groups), samples=read_sample_list(args.samples), command=cmd, log=log)
        if (o.groups or args.group_by != "superpopulation") and not o.panel:
            raise ValueError("--groups / --group-by need --panel")
        if args.command == "filter":
            s = run_filter(args.vcf, args.output, o)
            f = s["funnel"]
            print(f"{f.get('kept', 0):,} of {f.get('records read', 0):,} records kept · {s['samples']:,} samples → "
                  f"{args.output}")
            return 0
        o.reference, o.window, o.plots, o.name = args.reference, args.window, not args.no_plots, args.name
        o.focus = _split(args.focus) or []
        from .io import parse_region
        for h in args.highlight:
            nm, _, rg = h.partition(":")
            c, a, b = parse_region("x:" + rg)
            o.highlight.append((nm, a, b))
        s = run_stats(args.vcf, args.outdir, o)
        sm = s["summary"]
        tstv = f"{sm['ts_tv']:.3f}" if sm.get("ts_tv") else "–"
        who = f"{s['samples']:,} samples" if s["samples"] else "sites only"
        print(f"{sm['records']:,} sites · {sm['snv_sites']:,} SNV · {sm['indel_sites']:,} indel · Ts/Tv {tstv} · {who}")
        print(f"report: {Path(args.outdir) / 'variantscope_report.html'}")
    except (ValueError, FileNotFoundError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 0
