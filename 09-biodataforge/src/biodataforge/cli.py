"""Command-line interface: `biodataforge inspect | contigs | annotation | variants | tidy | convert`."""
from __future__ import annotations

import argparse
import shlex
import sys
from pathlib import Path

from . import __version__


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="biodataforge",
        description="Integrate, check and standardise biological data files: FASTA, GenBank, GFF3, GTF, BED, "
                    "genePred/refFlat, VCF and delimited tables. Contigs are matched by sequence digest, "
                    "annotations are checked by translating every CDS, VCFs by checking every REF allele.")
    p.add_argument("-V", "--version", action="version", version=f"biodataforge {__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    i = sub.add_parser("inspect", help="sniff the format of any files and list what is wrong with them")
    i.add_argument("files", nargs="+")
    i.add_argument("--fasta", action="append", help="[LABEL=]FASTA: also check that the contig names of every file "
                                                     "exist in it (repeatable)")
    i.add_argument("-o", "--outdir", default="biodataforge_inspect")
    _common(i)

    c = sub.add_parser("contigs", help="match sequences across FASTA files by digest; alias table; name conflicts")
    c.add_argument("fasta", nargs="+", help="[LABEL=]FASTA (plain or .gz)")
    c.add_argument("--reference", help="label the others are compared with [first]")
    c.add_argument("--check", nargs="+", help="annotation or VCF files whose contig names to look up")
    c.add_argument("-o", "--outdir", default="biodataforge_contigs")
    _common(c, alias=False)

    a = sub.add_parser("annotation", help="translate every CDS on one or more assemblies and check it")
    a.add_argument("annotation", help="GFF3, GTF, BED12, genePred/refFlat or GenBank")
    a.add_argument("--fasta", action="append", help="[LABEL=]FASTA (repeatable; the first is the main one). "
                                                     "Not needed for GenBank")
    a.add_argument("--proteins", help="reference protein FASTA to compare translations with")
    a.add_argument("-o", "--outdir", default="biodataforge_annotation")
    _codes(a)
    _common(a)

    v = sub.add_parser("variants", help="REF concordance per reference (build detection), split, normalise, "
                                        "tidy table, genes")
    v.add_argument("vcf", nargs="+")
    v.add_argument("--fasta", action="append", required=True, help="[LABEL=]FASTA (repeatable); a region FASTA "
                                                                    "('>chr22:100-200') works for a window")
    v.add_argument("--genes", action="append", help="LABEL=ANNOTATION: genes on the assembly of --fasta LABEL")
    v.add_argument("--build", help="use this --fasta label for every VCF instead of the best-matching one")
    v.add_argument("--no-split", action="store_true", help="keep multi-allelic records")
    v.add_argument("--rename", action="store_true", help="write the normalised VCF with the FASTA's contig names")
    v.add_argument("-o", "--outdir", default="biodataforge_variants")
    _common(v)

    t = sub.add_parser("tidy", help="clean a delimited table and report what was wrong")
    t.add_argument("table")
    t.add_argument("-o", "--outdir", default="biodataforge_tidy")
    _common(t, alias=False, names=False)

    x = sub.add_parser("convert", help="GenBank/GFF3/GTF/BED/genePred -> gff3|gtf|bed|transcripts|proteins|cds|"
                                       "fasta; VCF -> tsv|vcf; table -> tsv")
    x.add_argument("input")
    x.add_argument("--to", required=True)
    x.add_argument("-o", "--output", required=True)
    x.add_argument("--fasta", help="genome for proteins/cds, and target contig names (with --alias)")
    _codes(x)
    _common(x, plots=False)
    return p


def _codes(p):
    g = p.add_argument_group("genetic codes")
    g.add_argument("--code", type=int, default=1, help="NCBI genetic code of nuclear CDS [1]; GenBank "
                                                       "/transl_table wins")
    g.add_argument("--mito-code", type=int, help="code for contigs named MT/chrM/Mito (2 vertebrate, 3 yeast, "
                                                 "4 mould/Mycoplasma, 5 invertebrate)")
    g.add_argument("--plastid-code", type=int, help="code for contigs named Pt/chloroplast (11)")


def _common(p, alias: bool = True, plots: bool = True, names: bool = True):
    g = p.add_argument_group("options")
    if alias:
        g.add_argument("--alias", action="append", help="alias table (alias.tsv from `contigs`, or an NCBI "
                                                        "assembly_report.txt); repeatable")
    if names:
        g.add_argument("--allow-name-match", action="store_true",
                       help="accept contig names that match only by guess (chr prefix, MT/chrM) without proof")
    g.add_argument("--name", help="title of the report")
    if plots:
        g.add_argument("--no-plots", action="store_true")


def main(argv: list[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    # under a non-UTF-8 locale, non-ASCII arguments arrive as surrogates: turn them back into text
    raw = [a.encode("utf-8", "surrogateescape").decode("utf-8", "replace")
           for a in (sys.argv[1:] if argv is None else argv)]
    args = build_parser().parse_args(raw)
    from . import pipeline as PL
    cmd = shlex.join(["biodataforge"] + list(raw))
    log = lambda s: print(s, file=sys.stderr)  # noqa: E731
    o = PL.Options(plots=not getattr(args, "no_plots", False), name=getattr(args, "name", None), command=cmd,
                   allow_name_match=getattr(args, "allow_name_match", False), log=log)
    try:
        if args.command == "inspect":
            r = PL.run_inspect(args.files, args.outdir, o, args.fasta, args.alias)
            print(f"{r['files']} file(s) · {r['errors']} errors · {r['warnings']} warnings")
            for f in r["fit"] or []:
                print(f"  {f['file']} on {f['fasta']}: {f['verdict']}")
            print(f"report: {Path(args.outdir) / 'biodataforge_inspect.html'}")
        elif args.command == "contigs":
            r = PL.run_contigs(args.fasta, args.outdir, o, args.reference, args.check)
            print(f"{r['sources']} sources · {r['sequences']} distinct sequences · {r['shared_by_all']} in all · "
                  f"{r['conflicts']} names pointing to different sequences")
            print(f"report: {Path(args.outdir) / 'biodataforge_contigs.html'}")
        elif args.command == "annotation":
            r = PL.run_annotation(args.annotation, args.fasta, args.outdir, o, args.alias, args.code,
                                  args.mito_code, args.plastid_code, args.proteins)
            for f in r["fit"].itertuples():
                print(f"{f.fasta}: {f.ok:,} of {f.coding_transcripts:,} CDS translate cleanly ({f.ok_percent:.1f} %)")
            print(f"report: {Path(args.outdir) / 'biodataforge_annotation.html'}")
        elif args.command == "variants":
            r = PL.run_variants(args.vcf, args.fasta, args.outdir, o, args.genes, args.alias, not args.no_split,
                                args.rename, args.build)
            for c in r["concordance"].itertuples():
                pct = "–" if c.match_percent is None or c.match_percent != c.match_percent else f"{c.match_percent:.1f} %"
                print(f"{c.vcf} vs {c.reference}: REF matches {pct} of {c.tested:,} ({c.verdict})")
            print(f"report: {Path(args.outdir) / 'biodataforge_variants.html'}")
        elif args.command == "tidy":
            r = PL.run_tidy(args.table, args.outdir, o)
            print(f"{r['rows']:,} rows · {r['columns_in']} -> {r['columns_out']} columns · {r['issues']} issues")
            print(f"tidy table: {r['output']}")
            print(f"report: {Path(args.outdir) / 'biodataforge_tidy.html'}")
        else:
            r = PL.run_convert(args.input, args.to, args.output, o, args.fasta, args.alias, args.code,
                               args.mito_code, args.plastid_code)
            print(f"{r['from']} -> {r['to']}: {r['records']:,} records written to {args.output}")
        return 0
    except (ValueError, FileNotFoundError, KeyError) as e:
        print(f"biodataforge: error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
