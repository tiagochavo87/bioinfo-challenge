"""Reading protein sequences: FASTA (plain or gzip), UniProt-style headers, tables with a sequence column."""
from __future__ import annotations

import gzip
import hashlib
import io
import re
from dataclasses import dataclass, field
from pathlib import Path

from .scales import ALPHABET

_UNIPROT = re.compile(r"^(?:sp|tr)\|([^|]+)\|(\S+)\s*(.*)$")
_TAG = re.compile(r"\s(OS|OX|GN|PE|SV)=")


@dataclass
class Records:
    ids: list[str] = field(default_factory=list)
    names: list[str] = field(default_factory=list)
    organisms: list[str] = field(default_factory=list)
    genes: list[str] = field(default_factory=list)
    seqs: list[str] = field(default_factory=list)
    replaced: int = 0          # characters outside the protein alphabet turned into X
    source: str = ""

    def __len__(self):
        return len(self.seqs)

    def add(self, header: str, seq: str):
        acc, name, org, gene = parse_header(header)
        self.ids.append(acc)
        self.names.append(name)
        self.organisms.append(org)
        self.genes.append(gene)
        self.seqs.append(seq)

    def subset(self, keep) -> "Records":
        r = Records(source=self.source, replaced=self.replaced)
        for i in keep:
            r.ids.append(self.ids[i]); r.names.append(self.names[i]); r.organisms.append(self.organisms[i])
            r.genes.append(self.genes[i]); r.seqs.append(self.seqs[i])
        return r


def parse_header(header: str) -> tuple[str, str, str, str]:
    """'sp|P00698|LYSC_CHICK Lysozyme C OS=Gallus gallus OX=9031 GN=LYZ' -> (P00698, Lysozyme C, Gallus gallus, LYZ)."""
    header = header.strip()
    m = _UNIPROT.match(header)
    if m:
        acc, rest = m.group(1), m.group(3)
    else:
        acc, _, rest = header.partition(" ")
    tags = {}
    parts = _TAG.split(" " + rest)
    name = parts[0].strip()
    for k, v in zip(parts[1::2], parts[2::2]):
        tags[k] = v.strip()
    return acc, name, tags.get("OS", ""), tags.get("GN", "")


def open_text(path: str | Path):
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"{path} not found")
    raw = path.read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return io.StringIO(raw.decode("utf-8", errors="replace"))


def sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


_KEEP = set(ALPHABET)


def clean(seq: str) -> tuple[str, int]:
    """Upper-case, drop gaps/spaces/digits and a trailing stop; other unknown letters become X."""
    s = re.sub(r"[\s\d\-\.]", "", seq.upper()).rstrip("*")
    bad = sum(1 for c in s if c not in _KEEP)
    if bad:
        s = "".join(c if c in _KEEP else "X" for c in s)
    return s, bad


def read_fasta(path: str | Path, min_length: int = 1) -> Records:
    rec = Records(source=str(path))
    header, buf = None, []

    def flush():
        if header is None:
            return
        s, bad = clean("".join(buf))
        rec.replaced += bad
        if len(s) >= min_length:
            rec.add(header, s)

    with open_text(path) as fh:
        first = True
        for line in fh:
            if first and line.strip() and not line.startswith(">"):
                raise ValueError(f"{path}: not a FASTA file (first line does not start with '>')")
            first = False
            if line.startswith(">"):
                flush()
                header, buf = line[1:].strip(), []
            elif header is not None:
                buf.append(line.strip())
        flush()
    if not rec.seqs:
        raise ValueError(f"{path}: no protein sequences found")
    return rec


def read_table(path: str | Path) -> list[dict]:
    """Tab-separated table with a header (plain or gzip)."""
    with open_text(path) as fh:
        lines = [ln.rstrip("\n").rstrip("\r") for ln in fh if ln.strip()]
    cols = lines[0].split("\t")
    return [dict(zip(cols, ln.split("\t"))) for ln in lines[1:]]


def records_from_table(rows: list[dict], id_col: str = "id", seq_col: str = "sequence") -> Records:
    rec = Records()
    for r in rows:
        s, bad = clean(r[seq_col])
        rec.replaced += bad
        rec.ids.append(r[id_col]); rec.names.append(r.get("name", "")); rec.organisms.append(r.get("organism", ""))
        rec.genes.append(r.get("gene", "")); rec.seqs.append(s)
    return rec


def read_any(path: str | Path, min_length: int = 1) -> Records:
    """FASTA, or a TSV with `id` and `sequence` columns."""
    with open_text(path) as fh:
        head = fh.readline()
    if head.startswith(">"):
        return read_fasta(path, min_length)
    if "sequence" in head.rstrip("\n").split("\t"):
        rec = records_from_table(read_table(path))
        rec.source = str(path)
        keep = [i for i, s in enumerate(rec.seqs) if len(s) >= min_length]
        return rec.subset(keep) if len(keep) < len(rec) else rec
    raise ValueError(f"{path}: expected FASTA or a TSV with an 'id' and a 'sequence' column")
