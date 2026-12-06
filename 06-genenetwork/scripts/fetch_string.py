"""Download the human STRING v12.0 network and write the slices GeneNetwork uses.

Run from the 06-genenetwork folder:

    python scripts/fetch_string.py            # ~114 MB from stringdb-downloads.org

Files land in data/large/ (git-ignored). The script then writes, next to them, the
compact slices that are committed in data/ (high-confidence links, physical links and
an id -> gene-name table), so anyone can regenerate the committed files and check them.

The SHA-256 of each official file is checked: if STRING ever replaces a file under the
same name, the script stops instead of silently producing a different network.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import sys
import time
import urllib.request
from pathlib import Path

BASE = "https://stringdb-downloads.org/download/"
FILES = {
    "links": ("protein.links.v12.0/9606.protein.links.v12.0.txt.gz",
              "3e22f32572211aa341d5b4bd08d30c32e693e294603202120936872f87719d4f", 83164437),
    "physical": ("protein.physical.links.v12.0/9606.protein.physical.links.v12.0.txt.gz",
                 "1ca87209a93cf7685e9c2997fbcfbfc69fedc6a803ccc1df917318a651df0823", 8954065),
    "info": ("protein.info.v12.0/9606.protein.info.v12.0.txt.gz",
             "144de4b0d98c6a7dfde6ddc2591cf88657f27b989eadff4f501450c3ed1f0f1c", 1970090),
    "aliases": ("protein.aliases.v12.0/9606.protein.aliases.v12.0.txt.gz",
                "b65f730b993ed0c1bd72edf4565d3d425db42861101b29699704810e8f125680", 19777800),
}
# alias sources kept in the committed slice: enough to map HGNC ids, Entrez ids, UniProt
# accessions and old or alternative gene symbols onto STRING proteins
ALIAS_SOURCES = {"Ensembl_HGNC_hgnc_id", "Ensembl_HGNC_entrez_id", "Ensembl_HGNC_uniprot_ids",
                 "Ensembl_HGNC_prev_symbol", "Ensembl_HGNC_alias_symbol", "Ensembl_HGNC_symbol"}
HERE = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def download(url: str, dest: Path, size: int) -> None:
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "genenetwork-fetch/0.1"})
    t0 = time.time()
    with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as out:
        done = 0
        while True:
            block = r.read(1 << 20)
            if not block:
                break
            out.write(block)
            done += len(block)
            print(f"\r  {dest.name}: {done / 1e6:6.1f} / {size / 1e6:.1f} MB", end="", file=sys.stderr)
    print(f"  ({time.time() - t0:.0f} s)", file=sys.stderr)
    tmp.replace(dest)


def slice_links(src: Path, dest: Path, min_score: int) -> int:
    """Keep each undirected pair once (protein1 < protein2) with combined_score >= min_score.

    STRING lists every pair twice (A B and B A) with the same score, so this halves the file
    without losing information. The header and the space-separated layout are kept, so the
    slice is read by the same parser as the official file.
    """
    n = 0
    with gzip.open(src, "rt", encoding="utf-8") as fh, gzip.open(dest, "wt", encoding="utf-8", newline="\n",
                                                                  compresslevel=9) as out:
        out.write(fh.readline())
        for line in fh:
            a, b, s = line.split()
            if a < b and int(s) >= min_score:
                out.write(line)
                n += 1
    return n


def slim_info(src: Path, dest: Path) -> int:
    n = 0
    with gzip.open(src, "rt", encoding="utf-8") as fh, gzip.open(dest, "wt", encoding="utf-8", newline="\n",
                                                                  compresslevel=9) as out:
        for line in fh:
            out.write("\t".join(line.rstrip("\r\n").split("\t")[:3]) + "\n")
            n += 1
    return n - 1


def slim_aliases(src: Path, dest: Path) -> int:
    n = 0
    with gzip.open(src, "rt", encoding="utf-8") as fh, gzip.open(dest, "wt", encoding="utf-8", newline="\n",
                                                                  compresslevel=9) as out:
        out.write(fh.readline())
        for line in fh:
            if line.rstrip("\r\n").rsplit("\t", 1)[-1] in ALIAS_SOURCES:
                out.write(line)
                n += 1
    return n


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--outdir", default=str(HERE / "data"), help="where the committed slices go [data/]")
    p.add_argument("--min-score", type=int, default=700, help="combined_score cut-off for the links slice [700]")
    p.add_argument("--physical-min-score", type=int, default=400, help="cut-off for the physical slice [400]")
    a = p.parse_args(argv)
    out = Path(a.outdir)
    large = out / "large"
    large.mkdir(parents=True, exist_ok=True)
    for key, (rel, digest, size) in FILES.items():
        dest = large / Path(rel).name
        if not dest.exists() or dest.stat().st_size != size:
            download(BASE + rel, dest, size)
        got = sha256(dest)
        if got != digest:
            print(f"error: {dest.name} has SHA-256 {got}, expected {digest}", file=sys.stderr)
            return 1
        print(f"ok  {dest.name}  sha256 {got[:16]}…", file=sys.stderr)
    n1 = slice_links(large / "9606.protein.links.v12.0.txt.gz",
                     out / f"9606.protein.links.v12.0.min{a.min_score}.txt.gz", a.min_score)
    n2 = slice_links(large / "9606.protein.physical.links.v12.0.txt.gz",
                     out / f"9606.protein.physical.links.v12.0.min{a.physical_min_score}.txt.gz",
                     a.physical_min_score)
    n3 = slim_info(large / "9606.protein.info.v12.0.txt.gz", out / "9606.protein.info.v12.0.names.txt.gz")
    n4 = slim_aliases(large / "9606.protein.aliases.v12.0.txt.gz", out / "9606.protein.aliases.v12.0.genes.txt.gz")
    print(f"{n4:,} gene-level aliases", file=sys.stderr)
    print(f"{n1:,} functional links (score >= {a.min_score}) · {n2:,} physical links "
          f"(score >= {a.physical_min_score}) · {n3:,} proteins → {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
