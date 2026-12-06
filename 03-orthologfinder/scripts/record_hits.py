"""Re-run every search of the examples with a real search tool and store the hits in data/hits/.

    python scripts/record_hits.py                 # BLAST+ on the PATH
    python scripts/record_hits.py docker          # BLAST+ in the ncbi/blast Docker image
    python scripts/record_hits.py diamond

The recorded files let the tests and `make demo` run on machines without BLAST (e.g. GitHub Actions).
"""
from __future__ import annotations

import gzip
import shutil
import sys
import tempfile
from pathlib import Path

from orthologfinder.cli import main as cli

DATA = Path("data")


def main(backend: str = "blast") -> int:
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        runs = [["rbh", str(DATA / "chloroplast" / "A_thaliana.gb"), str(DATA / "chloroplast" / "N_tabacum.gb")],
                ["groups", *sorted(str(p) for p in (DATA / "mycoplasma").glob("*.faa.gz"))]]
        for k, args in enumerate(runs):
            out = tmp / str(k)
            code = cli([*args, "--backend", backend, "--threads", "4", "--no-plots", "-o", str(out)])
            if code:
                return code
            for f in sorted((out / "search").glob("*__vs__*.tsv")):
                dest = DATA / "hits" / (f.name + ".gz")
                dest.parent.mkdir(parents=True, exist_ok=True)
                with open(f, "rb") as src, open(dest, "wb") as fh, \
                        gzip.GzipFile(fileobj=fh, mode="wb", mtime=0, filename="") as gz:
                    shutil.copyfileobj(src, gz)
                print(dest)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(*sys.argv[1:2]))
