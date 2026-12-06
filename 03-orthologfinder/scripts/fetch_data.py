"""Download the example proteomes into data/ (works the same on Windows, macOS and Linux).

    python scripts/fetch_data.py            # run from 03-orthologfinder/

* Chloroplast genomes (GenBank with CDS translations) from NCBI E-utilities:
  Arabidopsis thaliana NC_000932.1 and Nicotiana tabacum NC_001879.2. If NCBI cannot be reached, a pinned
  copy on GitHub is used instead.
* Four Mycoplasma proteomes from the OrthoFinder example data set (pinned commit).

A fresh NCBI download can differ from the copy in this repository only in header lines (dates, comments);
the protein sequences are what matter, and the script prints the protein count of each file.
"""
from __future__ import annotations

import gzip
import hashlib
import sys
import urllib.request
from pathlib import Path

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=gbwithparts&retmode=text&id="
GBDRAW = ("https://raw.githubusercontent.com/satoshikawato/gbdraw/033a3aa899a6966925df6f413bd29e4a2d342777/"
          "gbdraw/web/tutorial-data/tobacco-plastome-regions/NC_001879.gbk")
TOOLBOX = "https://raw.githubusercontent.com/tiagochavo87/bioinfo-challenge/main/01-genoqc/data/NC_000932.gb"
ORTHOFINDER = ("https://raw.githubusercontent.com/davidemms/OrthoFinder/"
               "43f9bc7273a33d2e7a4e8d1c55b5117ed7f08a42/ExampleData/")

CHLOROPLASTS = {  # local file -> (accession, fallback URL)
    "chloroplast/A_thaliana.gb": ("NC_000932.1", TOOLBOX),
    "chloroplast/N_tabacum.gb": ("NC_001879.2", GBDRAW),
}
MYCOPLASMA = {  # local file -> (source file, SHA-256 of the uncompressed source)
    "mycoplasma/M_agalactiae.faa.gz": ("Mycoplasma_agalactiae.faa",
                                       "9642095416a1b9d33ae9d772df11668fd56ab3f4257d5c9fe699a881f38fc6f5"),
    "mycoplasma/M_gallisepticum.faa.gz": ("Mycoplasma_gallisepticum.faa",
                                          "6c4dd6973d75859800457cad6a99ee439cf65b1ea1db7fd38ea32fb2a9c41464"),
    "mycoplasma/M_genitalium.faa.gz": ("Mycoplasma_genitalium.faa",
                                       "8baafc6098842ed635e0a849d5b62368448ff7329c743a4fddad650f378dbead"),
    "mycoplasma/M_hyopneumoniae.faa.gz": ("Mycoplasma_hyopneumoniae.faa",
                                          "ca85886d054d9ba71b88839033152c95baa0c904d69b7d880fa8992b679e2330"),
}


def get(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "orthologfinder-fetch/0.1"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read()


def main(outdir: Path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data")) -> int:
    for name, (acc, fallback) in CHLOROPLASTS.items():
        dest = outdir / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        try:
            raw = get(EFETCH + acc)
            src = f"NCBI {acc}"
            if not raw.startswith(b"LOCUS"):
                raise ValueError("unexpected answer from NCBI")
        except Exception as exc:  # noqa: BLE001 - any network problem: use the mirror
            print(f"  NCBI unavailable for {acc} ({exc}); using the GitHub mirror", file=sys.stderr)
            raw, src = get(fallback), "GitHub mirror"
        dest.write_bytes(raw)
        print(f"{dest}  ({src}, {raw.count(b'/translation=')} proteins)")
    for name, (src, sha) in MYCOPLASMA.items():
        dest = outdir / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        raw = get(ORTHOFINDER + src)
        digest = hashlib.sha256(raw).hexdigest()
        if sha and digest != sha:
            print(f"  warning: {src} changed upstream (sha256 {digest})", file=sys.stderr)
        with open(dest, "wb") as fh, gzip.GzipFile(fileobj=fh, mode="wb", mtime=0, filename="") as gz:
            gz.write(raw)
        print(f"{dest}  (OrthoFinder example data, {raw.count(b'>')} proteins)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
