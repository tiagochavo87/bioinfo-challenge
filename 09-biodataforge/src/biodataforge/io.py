"""Opening files (plain, gzip, bgzip; any line ending), hashing them and guessing their format from content."""
from __future__ import annotations

import gzip
import hashlib
import io
import re
from pathlib import Path

FORMATS = ("fasta", "fastq", "genbank", "gff3", "gtf", "bed", "genepred", "vcf", "table", "empty", "unknown")


def is_gzip(path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def open_text(path):
    """Text handle on a plain or gzip/bgzip file, UTF-8, universal newlines (CRLF and CR become LF)."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"no such file: {path}")
    raw = gzip.open(path, "rb") if is_gzip(path) else open(path, "rb")
    return io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline=None)


def has_crlf(path, nbytes: int = 1 << 16) -> bool:
    opener = gzip.open if is_gzip(path) else open
    with opener(path, "rb") as fh:
        return b"\r\n" in fh.read(nbytes)


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def save_text(path, text: str) -> Path:
    """UTF-8 with Unix line endings on every platform; gzip (reproducible, mtime 0) if the name ends in .gz."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    data = text.encode("utf-8")
    if path.suffix == ".gz":
        with gzip.GzipFile(path, "wb", compresslevel=6, mtime=0) as fh:
            fh.write(data)
    else:
        path.write_bytes(data)
    return path


def write_tsv(df, path) -> Path:
    return save_text(path, df.to_csv(sep="\t", index=False, lineterminator="\n", float_format="%.6g"))


def stem(path) -> str:
    """File name without compression and format extensions: 'genes.gtf.gz' -> 'genes'."""
    name = Path(path).name
    for suf in (".gz", ".bgz", ".fasta", ".fa", ".fna", ".faa", ".ffn", ".fas", ".gbk", ".gb", ".genbank",
                ".gff3", ".gff", ".gtf", ".bed", ".vcf", ".tsv", ".txt", ".csv", ".panel"):
        if name.lower().endswith(suf):
            name = name[: -len(suf)]
    return name


_INT = re.compile(r"^-?\d+$")
_INTLIST = re.compile(r"^(\d+,)*\d*,?$")


def _head(path, n: int = 200) -> list[str]:
    out = []
    with open_text(path) as fh:
        for line in fh:
            if line.strip():
                out.append(line.rstrip("\n"))
            if len(out) >= n:
                break
    return out


def genepred_offset(cols: list[list[str]]) -> int | None:
    """0 for genePred / genePredExt, 1 for refFlat (gene name first) or a UCSC table dump (bin first)."""
    for off in (0, 1):
        ok = all(len(c) >= 10 + off and c[off + 2] in ("+", "-")
                 and all(_INT.match(c[off + k]) for k in (3, 4, 5, 6, 7))
                 and _INTLIST.match(c[off + 8]) and _INTLIST.match(c[off + 9]) for c in cols)
        if ok and cols:
            return off
    return None


def sniff(path) -> str:
    """Guess the format from the first lines (never from the extension)."""
    lines = _head(path)
    if not lines:
        return "empty"
    first = lines[0]
    if first.startswith("##fileformat=VCF"):
        return "vcf"
    if first.startswith("##gff-version 3") or first.startswith("##gff-version\t3"):
        return "gff3"
    if first.startswith("LOCUS "):
        return "genbank"
    if first.startswith(">"):
        return "fasta"
    if first.startswith("@") and len(lines) >= 4 and lines[2].startswith("+"):
        return "fastq"
    body = [ln for ln in lines if not ln.startswith("#") and not ln.startswith("track") and not ln.startswith("browser")]
    if not body:
        return "unknown"
    cols = [ln.split("\t") for ln in body[:50]]
    if all(len(c) == 9 and _INT.match(c[3]) and _INT.match(c[4]) for c in cols):
        attrs = " ".join(c[8] for c in cols)
        if re.search(r'\b(gene_id|transcript_id) "', attrs):
            return "gtf"
        return "gff3"
    if genepred_offset(cols) is not None:
        return "genepred"
    if all(len(c) >= 3 and _INT.match(c[1]) and _INT.match(c[2]) for c in cols):
        return "bed"
    if any(d in first for d in ("\t", ",", ";")):
        return "table"
    return "unknown"
