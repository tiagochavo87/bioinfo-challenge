"""Sequence input/output and the integer encoding used by every scanner.

Bases are encoded A=0, C=1, G=2, T=3; anything else (N, IUPAC codes, gaps) is 4 and is never
part of a motif hit, a CpG island or a composition count.
"""
from __future__ import annotations

import gzip
import hashlib
import io
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

_LUT = np.full(256, 4, dtype=np.int8)
for _i, _b in enumerate("ACGT"):
    _LUT[ord(_b)] = _i
    _LUT[ord(_b.lower())] = _i
COMPLEMENT = np.array([3, 2, 1, 0, 4], dtype=np.int8)


@dataclass
class Record:
    id: str
    seq: str
    description: str = ""


_LUT_MASK = _LUT.copy()
for _b in "acgt":
    _LUT_MASK[ord(_b)] = 4


def encode(seq: str, mask_lower: bool = False) -> np.ndarray:
    """String -> int8 array (A0 C1 G2 T3, other 4). With mask_lower, soft-masked (lower-case)
    bases, i.e. repeats in UCSC/Ensembl genomes, become 4 as well."""
    lut = _LUT_MASK if mask_lower else _LUT
    return lut[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


def revcomp_codes(codes: np.ndarray) -> np.ndarray:
    return COMPLEMENT[codes[::-1]]


def _open_text(path: str | Path):
    path = Path(path)
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def read_sequences(path: str | Path) -> list[Record]:
    """Read FASTA or GenBank (plain or gzip). The format is taken from the first non-blank character."""
    with _open_text(path) as fh:
        text = fh.read()
    first = text.lstrip()[:1]
    if first == ">":
        return list(_fasta(io.StringIO(text)))
    if first == "L":
        from Bio import SeqIO
        return [Record(r.id, str(r.seq).upper(), r.description) for r in SeqIO.parse(io.StringIO(text), "genbank")]
    raise ValueError(f"{path}: not a FASTA or GenBank file (first character {first!r})")


def iter_fasta(path: str | Path):
    """Stream a (possibly huge, possibly gzipped) FASTA one record at a time."""
    with _open_text(path) as fh:
        yield from _fasta(fh)


def iter_fasta_any(path: str | Path):
    """Like iter_fasta, but a folder is read file by file (chr1, chr2, ..., chr10, ..., chrX in natural order)."""
    import re
    p = Path(path)
    if not p.is_dir():
        yield from iter_fasta(p)
        return
    files = [f for f in p.iterdir() if re.search(r"\.(fa|fasta|fna)(\.gz)?$", f.name)]
    key = lambda f: [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", f.name)]  # noqa: E731
    for f in sorted(files, key=key):
        yield from iter_fasta(f)


def _fasta(fh):
    rid, desc, chunks = None, "", []
    for line in fh:
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            if rid is not None:
                yield Record(rid, "".join(chunks), desc)
            head = line[1:].strip()
            rid, _, desc = head.partition(" ")
            rid = rid or "unnamed"
            chunks = []
        elif line and not line.startswith(";"):
            chunks.append(line.strip())
    if rid is not None:
        yield Record(rid, "".join(chunks), desc)


def write_fasta(records, path: str | Path, width: int = 60) -> None:
    path = Path(path)
    opener = (lambda p: gzip.open(p, "wt", encoding="utf-8", newline="\n")) if path.suffix == ".gz" \
        else (lambda p: open(p, "w", encoding="utf-8", newline="\n"))
    with opener(path) as fh:
        for r in records:
            fh.write(f">{r.id}{' ' + r.description if r.description else ''}\n")
            for i in range(0, len(r.seq), width):
                fh.write(r.seq[i:i + width] + "\n")


_MASK = str.maketrans("acgtn", "NNNNN")


def mask_lowercase(seq: str) -> str:
    """Soft-masked (lower-case) bases -> N."""
    return seq.translate(_MASK)


def write_tsv(df: pd.DataFrame, path: str | Path, **kw) -> Path:
    """TSV with Unix line endings on every platform (gzip if the name ends in .gz)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        with gzip.open(path, "wt", encoding="utf-8", newline="\n") as fh:
            df.to_csv(fh, sep="\t", index=False, lineterminator="\n", **kw)
    else:
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            df.to_csv(fh, sep="\t", index=False, lineterminator="\n", **kw)
    return path


def sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def parse_tss_offset(desc: str) -> int | None:
    """Promoter FASTA written by `promoterscan extract` carry `tss=<offset>` in the description."""
    for tok in desc.split():
        if tok.startswith("tss="):
            try:
                return int(tok[4:])
            except ValueError:
                return None
    return None
