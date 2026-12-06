"""Download the 1000 Genomes chr22 slices used by the examples (pure Python, works on Windows).

Only the bytes of the requested region are transferred (tabix index + HTTP range requests), from the
AWS Open Data mirror of the 1000 Genomes FTP, with the EBI FTP site as a fallback.

    python scripts/fetch_1000g.py            # examples (~30 MB transferred, ~17 MB written to data/large/)
    python scripts/fetch_1000g.py --small    # rebuilds the small slices committed in data/ (tests)
"""
from __future__ import annotations

import argparse
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "src"))

from variantscope.io import read_panel  # noqa: E402
from variantscope.remote import fetch_fasta_region, fetch_region  # noqa: E402

MIRRORS = ["https://1000genomes.s3.amazonaws.com", "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp"]
PHASE3 = "release/20130502/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
PANEL = "release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
NYGC = ("1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/"
        "20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.recalibrated_variants.annotated.vcf.gz")
GRCH38 = "technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
NYGC_INFO = ["AC", "AN", "AF", "VQSLOD", "culprit", "VariantType"] + \
    [f"{t}_{g}" for t in ("AC", "AN") for g in ("AFR", "AMR", "EAS", "EUR", "SAS")]

# GRCh37 for phase 3, GRCh38 for the 30x call set: both windows cover APOL1 and MYH9.
LARGE = {"phase3": "22:36000000-38000000", "nygc": "chr22:35600000-37600000"}
SMALL = {"phase3": "22:36640000-36680000", "nygc": "chr22:36240000-36280000"}


def first_working(path: str) -> str:
    for m in MIRRORS:
        url = f"{m}/{path}"
        try:
            req = urllib.request.Request(url, method="HEAD")
            with urllib.request.urlopen(req, timeout=30):
                return url
        except OSError as exc:
            print(f"  {m}: {exc}", file=sys.stderr)
    raise SystemExit(f"no mirror reachable for {path}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--small", action="store_true", help="write the small committed slices instead")
    ap.add_argument("--only", choices=["panel", "phase3", "nygc"], help="fetch one data set")
    args = ap.parse_args()
    data = HERE / "data"
    out = data if args.small else data / "large"
    out.mkdir(parents=True, exist_ok=True)
    regions = SMALL if args.small else LARGE
    panel_path = data / "1000g_phase3.panel"
    log = lambda s: print(s, file=sys.stderr)  # noqa: E731

    if args.only in (None, "panel") and not panel_path.exists():
        url = first_working(PANEL)
        with urllib.request.urlopen(url, timeout=60) as r:
            panel_path.write_bytes(r.read())
        print(f"panel: {len(read_panel(panel_path))} samples → {panel_path}")

    if args.only in (None, "phase3"):
        tag = "APOL1_40kb" if args.small else "36-38Mb"
        dst = out / f"phase3_chr22_{tag}.vcf.gz"
        print(f"phase 3 (GRCh37) {regions['phase3']} → {dst}")
        s = fetch_region(first_working(PHASE3), regions["phase3"], dst, log=log)
        print(f"  {s.records:,} records · {s.samples:,} samples · {s.bytes_fetched / 1e6:.1f} MB transferred")

    if args.only in (None, "nygc"):
        tag = "APOL1_40kb" if args.small else "35.6-37.6Mb"
        dst = out / f"nygc30x_chr22_{tag}.sites.vcf.gz"
        print(f"30x high coverage (GRCh38, sites only) {regions['nygc']} → {dst}")
        s = fetch_region(first_working(NYGC), regions["nygc"], dst, keep_info=NYGC_INFO, log=log)
        print(f"  {s.records:,} records · {s.bytes_fetched / 1e6:.1f} MB transferred")
        chrom, rng = regions["nygc"].split(":")
        a, b = (int(x) for x in rng.split("-"))
        ref = out / f"GRCh38_chr22_{tag}.fa"
        n = fetch_fasta_region(first_working(GRCH38), chrom, a - 1, b + 1, ref)
        print(f"  reference slice: {n:,} bp → {ref}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
