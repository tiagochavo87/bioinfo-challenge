"""Download the public files behind PromoterScan's examples into data/large/ (git-ignored).

Run from the 07-promoterscan folder:

    python scripts/fetch_data.py                 # RefSeq table + all 24 hg38 chromosomes (~3.1 GB)
    python scripts/fetch_data.py --chroms chr21  # only what the chr21 CpG-island example needs (~48 MB)
    python scripts/fetch_data.py --ucsc          # also UCSC's CpG island track, for scripts/validate.py
    python scripts/fetch_data.py --jaspar        # also JASPAR's own download, to check the committed matrices

Sources
  * hg38 sequence and RefSeq genes (refGene table): Illumina iGenomes, UCSC hg38 build, mirrored by
    AWS Open Data (s3://ngi-igenomes). The sequence is UCSC's soft-masked hg38 (repeats in lower case).
  * UCSC CpG island track: hgdownload.soe.ucsc.edu, hg38 cpgIslandExt.txt.gz
  * JASPAR 2024 CORE vertebrates non-redundant PFMs: jaspar.elixir.no

Then rebuild the committed promoter set with:

    promoterscan extract data/large/refGene.txt data/large/hg38 --prefix NM_ --upstream 1000 --downstream 500 \\
        -o data/hg38_refseq_promoters.fa.gz
"""
from __future__ import annotations

import argparse
import sys
import time
import urllib.request
from pathlib import Path

IGENOMES = "https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/hg38"
UCSC_CGI = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz"
JASPAR = ("https://jaspar.elixir.no/download/data/2024/CORE/"
          "JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt")
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
HERE = Path(__file__).resolve().parents[1] / "data" / "large"


def download(url: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        print(f"  have {dest.name}")
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    t0 = time.time()
    print(f"  {url}")
    try:
        with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as fh:
            while True:
                block = r.read(1 << 20)
                if not block:
                    break
                fh.write(block)
    except Exception as e:  # noqa: BLE001
        tmp.unlink(missing_ok=True)
        sys.exit(f"download failed ({e}). If a proxy or firewall blocks the host, download the URL above "
                 f"in a browser and save it as {dest}")
    tmp.rename(dest)
    print(f"    {dest.stat().st_size / 1e6:,.1f} MB in {time.time() - t0:.0f} s")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--chroms", default="all", help="'all' or comma-separated names, e.g. chr21,chr22")
    ap.add_argument("--ucsc", action="store_true", help="UCSC hg38 CpG island track")
    ap.add_argument("--jaspar", action="store_true", help="JASPAR 2024 vertebrate non-redundant file")
    a = ap.parse_args()
    chroms = CHROMS if a.chroms == "all" else [c.strip() for c in a.chroms.split(",") if c.strip()]
    print(f"writing to {HERE}")
    download(f"{IGENOMES}/Annotation/Genes/refGene.txt", HERE / "refGene.txt")
    for c in chroms:
        download(f"{IGENOMES}/Sequence/Chromosomes/{c}.fa", HERE / "hg38" / f"{c}.fa")
    if a.ucsc:
        download(UCSC_CGI, HERE / "hg38.cpgIslandExt.txt.gz")
    if a.jaspar:
        download(JASPAR, HERE / "JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt")
    print("done")


if __name__ == "__main__":
    main()
