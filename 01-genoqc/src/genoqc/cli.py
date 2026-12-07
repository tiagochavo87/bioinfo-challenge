"""Command-line interface: `genoqc INPUT -o OUTDIR`."""
from __future__ import annotations

import argparse
import shlex
import sys
from pathlib import Path

from . import __version__
from .pipeline import run_qc
from .plots import make_all
from .qc import Thresholds
from .report import write_all

EXIT = {"PASS": 0, "WARN": 0, "FAIL": 2}


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="genoqc",
        description="Genome quality control: GC content, nucleotide composition, N/ambiguous bases, "
                    "assembly stats (N50/L50), sliding-window GC/GC skew and automated QC reports.")
    p.add_argument("input", help="FASTA or GenBank file (.fa/.fasta/.fna/.gb/.gbk, optionally .gz)")
    p.add_argument("-o", "--outdir", default="genoqc_out", help="output directory [genoqc_out]")
    p.add_argument("-w", "--window", type=int, default=1000, help="sliding window size in bp [1000]")
    p.add_argument("-s", "--step", type=int, default=500, help="sliding window step in bp [500]")
    p.add_argument("--format", choices=["fasta", "genbank"], help="force input format")
    topo = p.add_mutually_exclusive_group()
    topo.add_argument("--circular", action="store_true", default=None, help="treat all sequences as circular")
    topo.add_argument("--linear", action="store_true", default=None, help="treat all sequences as linear")
    p.add_argument("--report", default="html,md,json,tsv",
                   help="comma-separated outputs: html,md,json,tsv [all]")
    p.add_argument("--max-plots", type=int, default=10, help="window plots for the N longest sequences [10]")
    p.add_argument("--no-plots", action="store_true", help="skip figures")
    t = p.add_argument_group("QC thresholds")
    d = Thresholds()
    t.add_argument("--max-n-warn", type=float, default=d.max_n_percent_warn, help="N%% for WARN [%(default)s]")
    t.add_argument("--max-n-fail", type=float, default=d.max_n_percent_fail, help="N%% for FAIL [%(default)s]")
    t.add_argument("--min-length", type=int, default=d.min_length_warn, help="min length (WARN) [%(default)s]")
    t.add_argument("--gc-z", type=float, default=d.gc_outlier_z, help="robust z cutoff for GC windows [%(default)s]")
    t.add_argument("--max-homopolymer", type=int, default=d.max_homopolymer_warn, help="[%(default)s]")
    p.add_argument("--strict", action="store_true", help="exit with code 1 on WARN")
    p.add_argument("-V", "--version", action="version", version=f"genoqc {__version__}")
    return p


def main(argv: list[str] | None = None) -> int:
    a = build_parser().parse_args(argv)
    th = Thresholds(max_n_percent_warn=a.max_n_warn, max_n_percent_fail=a.max_n_fail,
                    min_length_warn=a.min_length, gc_outlier_z=a.gc_z,
                    max_homopolymer_warn=a.max_homopolymer)
    circular = True if a.circular else False if a.linear else None
    formats = {f.strip().lower() for f in a.report.split(",") if f.strip()}
    unknown = formats - {"html", "md", "json", "tsv"}
    if unknown:
        print(f"genoqc: unknown report format(s): {', '.join(sorted(unknown))}", file=sys.stderr)
        return 64
    try:
        result = run_qc(a.input, a.window, a.step, a.format, th, circular)
    except (OSError, ValueError) as exc:
        print(f"genoqc: error: {exc}", file=sys.stderr)
        return 1
    result.meta["command"] = shlex.join(["genoqc"] + list(sys.argv[1:] if argv is None else argv))
    outdir = Path(a.outdir)
    figs = {} if a.no_plots else make_all(result, outdir / "plots", a.max_plots)
    files = write_all(result, figs, outdir, formats)
    asm = result.assembly
    print(f"[genoqc] {result.status}  {asm['n_sequences']} seq · {asm['total_length']:,} bp · "
          f"GC {asm['gc_percent']:.2f}% · N50 {asm['N50']:,} · N {asm['n_percent']:.3f}%")
    for k, pth in files.items():
        print(f"  {k:8s} {pth}")
    code = EXIT[result.status]
    if a.strict and result.status == "WARN":
        code = 1
    return code


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
