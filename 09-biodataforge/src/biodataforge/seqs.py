"""FASTA: streaming statistics and sequence digests (MD5 as in SAM @SQ M5, GA4GH refget sha512t24u),
samtools-compatible .fai index, and an in-memory genome that also accepts region FASTA ('chr22:100-200')."""
from __future__ import annotations

import base64
import gzip
import hashlib
import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from .io import is_gzip, open_text

IUPAC_DNA = set(b"ACGTUNRYSWKMBDHV")
_REGION = re.compile(r"^(?P<name>.+):(?P<start>\d+)-(?P<end>\d+)$")


def refget_digest(seq: str | bytes) -> str:
    """GA4GH refget / VRS 'sha512t24u': base64url of the first 24 bytes of SHA-512 of the upper-case sequence."""
    b = seq.encode("ascii") if isinstance(seq, str) else seq
    return base64.urlsafe_b64encode(hashlib.sha512(b.upper()).digest()[:24]).decode("ascii")


def md5_digest(seq: str | bytes) -> str:
    """MD5 of the upper-case sequence, the M5 tag of SAM/CRAM @SQ lines and of `samtools dict`."""
    b = seq.encode("ascii") if isinstance(seq, str) else seq
    return hashlib.md5(b.upper()).hexdigest()


@dataclass
class _Acc:
    name: str
    description: str
    offset: int
    md5: object = field(default_factory=hashlib.md5)
    sha: object = field(default_factory=hashlib.sha512)
    length: int = 0
    gc: int = 0
    n: int = 0
    lower: int = 0
    other: int = 0
    lines: int = 0
    first: tuple = (0, 0)
    last: tuple = (0, 0)
    irregular: bool = False

    def add(self, line: bytes, width: int):
        up = line.upper()
        self.md5.update(up)
        self.sha.update(up)
        self.length += len(line)
        self.gc += up.count(b"G") + up.count(b"C") + up.count(b"S")
        self.n += up.count(b"N")
        self.lower += sum(line.count(c) for c in b"acgtn")
        self.other += len(up.translate(None, b"ACGTUNRYSWKMBDHV"))
        if self.lines == 0:
            self.first = (len(line), width)
        elif self.last != self.first:      # a short line that was not the last one
            self.irregular = True
        self.last = (len(line), width)
        self.lines += 1

    def row(self) -> dict:
        regular = not self.irregular and self.last[0] <= self.first[0]
        acgt = max(self.length - self.n, 1)
        return {"name": self.name, "length": self.length,
                "md5": self.md5.hexdigest(),
                "sha512t24u": base64.urlsafe_b64encode(self.sha.digest()[:24]).decode("ascii"),
                "gc_percent": round(100 * self.gc / acgt, 3) if self.length else float("nan"),
                "n_count": self.n, "lowercase_percent": round(100 * self.lower / max(self.length, 1), 3),
                "non_iupac": self.other, "description": self.description,
                "fai_offset": self.offset, "fai_linebases": self.first[0], "fai_linewidth": self.first[1],
                "fai_regular": regular}


def scan_fasta(path) -> pd.DataFrame:
    """One row per sequence with length, digests, GC, N, soft-masking and the .fai fields; streams the file,
    so a 3 Gb genome needs no more memory than its longest line."""
    path = Path(path)
    gz = is_gzip(path)
    fh = gzip.open(path, "rb") if gz else open(path, "rb")
    rows, cur, pos = [], None, 0
    with fh:
        for raw in fh:
            width = len(raw)
            line = raw.rstrip(b"\r\n")
            if line.startswith(b">"):
                if cur:
                    rows.append(cur.row())
                head = line[1:].decode("utf-8", "replace").strip()
                name, _, desc = head.partition(" ")
                cur = _Acc(name=name.split("\t")[0], description=desc.strip(), offset=pos + width)
            elif cur is not None and line:
                cur.add(line.strip(b" \t"), width)
            pos += width
    if cur:
        rows.append(cur.row())
    df = pd.DataFrame(rows)
    if df.empty:
        return pd.DataFrame(columns=["name", "length", "md5", "sha512t24u"])
    df.attrs["indexable"] = (not gz) and bool(df["fai_regular"].all())
    return df


def fai_text(df: pd.DataFrame) -> str:
    """samtools faidx index (name, length, offset, line bases, line width) from scan_fasta()."""
    if not df.attrs.get("indexable", False):
        raise ValueError("FASTA cannot be indexed: compressed with plain gzip, or lines of unequal length")
    return "".join(f"{r.name}\t{r.length}\t{r.fai_offset}\t{r.fai_linebases}\t{r.fai_linewidth}\n"
                   for r in df.itertuples())


def read_fasta(path) -> dict[str, str]:
    """name -> sequence (first word of the header); keeps case."""
    seqs, name, buf = {}, None, []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].strip().split()[0] if line[1:].strip() else ""
                if name in seqs:
                    raise ValueError(f"duplicate sequence name in {Path(path).name}: {name}")
                buf = []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def parse_region(name: str) -> tuple[str, int, int] | None:
    m = _REGION.match(name)
    if not m:
        return None
    s, e = int(m["start"]), int(m["end"])
    return (m["name"], s, e) if e >= s else None


class Genome:
    """Sequences by name, upper-cased, with 1-based inclusive fetch. A FASTA whose headers are samtools regions
    ('chr22:36239999-36280001') holds windows: it answers for those coordinates only, and one contig may have
    several windows."""

    def __init__(self, seqs: dict[str, str], label: str = ""):
        self.label = label
        self.windows: dict[str, list[tuple[int, str]]] = {}
        for name, s in seqs.items():
            reg = parse_region(name)
            if reg and reg[2] - reg[1] + 1 == len(s):
                name, off = reg[0], reg[1] - 1
            else:
                off = 0
                if name in self.windows:
                    raise ValueError(f"sequence {name} appears twice in {label}")
            wins = self.windows.setdefault(name, [])
            if wins and (off == 0 or wins[0][0] == 0):
                raise ValueError(f"sequence {name} appears twice in {label}")
            wins.append((off, s.upper()))
            wins.sort()

    @classmethod
    def from_fasta(cls, path) -> "Genome":
        return cls(read_fasta(path), label=Path(path).name)

    @property
    def names(self) -> list[str]:
        return list(self.windows)

    def __contains__(self, name) -> bool:
        return name in self.windows

    def span(self, name: str) -> tuple[int, int]:
        """1-based first and last position held for this contig."""
        w = self.windows[name]
        return w[0][0] + 1, max(off + len(s) for off, s in w)

    def is_window(self, name: str) -> bool:
        return self.windows[name][0][0] > 0 or len(self.windows[name]) > 1

    def fetch(self, name: str, start: int, end: int) -> str | None:
        """Bases start..end (1-based, inclusive); None if any of them lies outside what the FASTA holds."""
        for off, seq in self.windows.get(name, ()):
            s, e = start - 1 - off, end - off
            if 0 <= s <= e <= len(seq):
                return seq[s:e]
        return None
