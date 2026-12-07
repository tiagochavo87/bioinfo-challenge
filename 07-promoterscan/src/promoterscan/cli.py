"""Command-line interface: `promoterscan extract | cpg | scan | analyze`."""
from __future__ import annotations

import argparse
import shlex
import sys
from pathlib import Path

from . import __version__


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="promoterscan",
        description="Promoter architecture: cut promoters around annotated TSSs, call CpG islands, scan "
                    "transcription factor motifs (JASPAR/MEME) with exact p-values, and test which motifs are "
                    "enriched and where they sit relative to the TSS.")
    p.add_argument("-V", "--version", action="version", version=f"promoterscan {__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    ex = sub.add_parser("extract", help="promoter sequences around annotated TSSs (FASTA + TSS table)")
    ex.add_argument("annotation", help="refGene/genePred/refFlat table, GTF/GFF3 or BED6 (plain or .gz)")
    ex.add_argument("genome", help="genome FASTA, or a folder of per-chromosome FASTA files (chr1.fa, ...)")
    ex.add_argument("-o", "--out", default="promoters.fa.gz", help="output FASTA [promoters.fa.gz]")
    ex.add_argument("--upstream", type=int, default=500, help="bases before the TSS [500]")
    ex.add_argument("--downstream", type=int, default=100, help="bases from the TSS onwards [100]")
    ex.add_argument("--all-transcripts", action="store_true", help="one promoter per distinct TSS, not per gene")
    ex.add_argument("--noncoding", action="store_true", help="keep non-coding transcripts too")
    ex.add_argument("--prefix", help="keep transcripts whose id starts with this (e.g. NM_ for curated RefSeq mRNAs)")
    ex.add_argument("--all-chroms", action="store_true", help="keep alt/random/unplaced contigs")
    ex.add_argument("--uppercase", action="store_true", help="drop soft-masking (by default repeats stay lower-case)")

    cp = sub.add_parser("cpg", help="CpG islands in any FASTA/GenBank, from a gene to a whole genome")
    cp.add_argument("sequences")
    cp.add_argument("-o", "--outdir", default="promoterscan_cpg")
    cp.add_argument("--criteria", choices=["ggf", "tj"], default="tj",
                    help="ggf = Gardiner-Garden & Frommer 1987, tj = Takai & Jones 2002 [tj]")
    cp.add_argument("--min-length", type=int, help="override the minimum island length")
    cp.add_argument("--min-gc", type=float, help="override the GC threshold (fraction, e.g. 0.5)")
    cp.add_argument("--min-oe", type=float, help="override the CpG o/e threshold")
    cp.add_argument("--gap", type=int, help="join islands closer than this many bp")
    cp.add_argument("--mask-lowercase", action="store_true",
                    help="ignore soft-masked (lower-case) bases, i.e. repeats in UCSC/Ensembl genomes")
    cp.add_argument("--tss", help="gene annotation: report how many gene starts lie at an island")
    cp.add_argument("--flank", type=int, default=500, help="TSS-to-island distance that still counts [500]")
    cp.add_argument("--name")
    cp.add_argument("--no-plots", action="store_true")

    sc = sub.add_parser("scan", help="find motif sites in sequences")
    sc.add_argument("sequences")
    sc.add_argument("motifs", help="JASPAR or MEME motif file")
    sc.add_argument("-o", "--outdir", default="promoterscan_scan")
    _motif_args(sc)
    sc.add_argument("--uniform", action="store_true", help="uniform background (default: the input's composition)")
    sc.add_argument("--mask-lowercase", action="store_true", help="do not call sites in soft-masked (lower-case) bases")
    sc.add_argument("--max-plot", type=int, default=30, help="sequences drawn in the site map [30]")
    sc.add_argument("--name")
    sc.add_argument("--no-plots", action="store_true")

    an = sub.add_parser("analyze", help="full promoter-architecture report for TSS-aligned promoters")
    an.add_argument("promoters", help="FASTA from `promoterscan extract` (or any equal-length set with --tss)")
    an.add_argument("motifs", help="JASPAR or MEME motif file")
    an.add_argument("-o", "--outdir", default="promoterscan_out")
    an.add_argument("--tss", type=int, help="0-based index of the TSS in every sequence (default: from the FASTA)")
    _motif_args(an)
    an.add_argument("--criteria", choices=["ggf", "tj"], default="tj", help="CpG island rules inside promoters [tj]")
    an.add_argument("--keep-repeats", action="store_true",
                    help="scan soft-masked repeats too (by default lower-case bases are left out of motif scanning)")
    an.add_argument("--highlight", default=None, help="TFs drawn by position and on the gene panels "
                                                      "[TBP,NFYA,SP1,YY1,NRF1,ELK1,CREB1,ZNF143]")
    an.add_argument("--genes", default=None, help="promoters drawn one by one [GAPDH,ACTB,TP53,MYC,INS,HBB]")
    an.add_argument("--all-sites", action="store_true", help="also write every site (large) to sites_all.tsv.gz")
    an.add_argument("--seed", type=int, default=1, help="seed of the shuffles [1]")
    an.add_argument("--name")
    an.add_argument("--no-plots", action="store_true")
    return p


def _motif_args(p):
    g = p.add_argument_group("motif scanning")
    g.add_argument("--tf", help="only these motifs: names or ids, comma-separated, * allowed (e.g. 'TBP,SP*,MA0060.4')")
    g.add_argument("-p", "--pvalue", type=float, default=1e-4, help="site p-value threshold [1e-4]")
    g.add_argument("--pseudocount", type=float, default=0.8, help="total pseudocount added to each column [0.8]")
    g.add_argument("-j", "--jobs", type=int, default=1, help="worker processes [1]")


def main(argv: list[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    args = build_parser().parse_args(argv)
    from . import pipeline as PL
    cmd = shlex.join(["promoterscan"] + list(sys.argv[1:] if argv is None else argv))
    log = lambda s: print(s, file=sys.stderr)  # noqa: E731
    try:
        if args.command == "extract":
            r = PL.run_extract(args.annotation, args.genome, args.out, args.upstream, args.downstream,
                               args.all_transcripts, args.noncoding, args.prefix, args.all_chroms,
                               uppercase=args.uppercase, log=log)
            print(f"{r['promoters']:,} promoters -> {r['fasta']}")
            return 0
        if args.command == "cpg":
            o = PL.CpgOptions(criteria=args.criteria, min_len=args.min_length, gc=args.min_gc, oe=args.min_oe,
                              gap=args.gap, mask_lower=args.mask_lowercase, tss=args.tss, flank=args.flank,
                              plots=not args.no_plots, name=args.name, command=cmd, log=log)
            r = PL.run_cpg(args.sequences, args.outdir, o)
            print(f"{r['islands']:,} CpG islands ({r['criteria']})")
            print(f"report: {Path(args.outdir) / 'promoterscan_cpg.html'}")
            return 0
        if args.command == "scan":
            o = PL.ScanOptions(tf=args.tf, pvalue=args.pvalue, pseudo=args.pseudocount, uniform=args.uniform,
                               mask_lower=args.mask_lowercase, jobs=args.jobs, max_seqs_plot=args.max_plot, plots=not args.no_plots,
                               name=args.name, command=cmd, log=log)
            r = PL.run_scan(args.sequences, args.motifs, args.outdir, o)
            print(f"{r['sites']:,} sites of {r['motifs']} motif(s) in {r['sequences']:,} sequence(s)")
            print(f"report: {Path(args.outdir) / 'promoterscan_scan.html'}")
            return 0
        o = PL.AnalyzeOptions(tss=args.tss, tf=args.tf, pvalue=args.pvalue, pseudo=args.pseudocount, jobs=args.jobs,
                              seed=args.seed, criteria=args.criteria, mask_repeats=not args.keep_repeats, highlight=args.highlight or PL.HIGHLIGHT,
                              genes=args.genes or PL.GENES, all_sites=args.all_sites, plots=not args.no_plots,
                              name=args.name, command=cmd, log=log)
        r = PL.run_analyze(args.promoters, args.motifs, args.outdir, o)
        print(f"{r['promoters']:,} promoters · {r['enriched']} motifs enriched · {r['positional']} position-specific")
        print(f"report: {Path(args.outdir) / 'promoterscan_report.html'}")
        return 0
    except (ValueError, FileNotFoundError, KeyError) as e:
        print(f"promoterscan: error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
