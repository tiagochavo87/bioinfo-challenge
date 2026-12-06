"""VCF reading and writing in pure Python: plain text, gzip and BGZF (bgzip), no htslib needed."""
from __future__ import annotations

import gzip
import io
import re
import struct
import zlib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterator, TextIO

# ----------------------------------------------------------------------------------------------- reading


def open_text(path: str | Path) -> TextIO:
    """Open a VCF/FASTA/TSV as text, whatever the compression (plain, gzip or bgzip)."""
    path = Path(path)
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", newline="")
    return open(path, "r", encoding="utf-8", newline="")


_META = re.compile(r'^##(\w+)=<(.*)>$')


def _parse_struct(body: str) -> dict[str, str]:
    """Parse `ID=DP,Number=1,Type=Integer,Description="a, b"` into a dict (commas inside quotes kept)."""
    out: dict[str, str] = {}
    key, val, in_q, cur, reading_key = "", "", False, [], True
    for ch in body + ",":
        if ch == '"':
            in_q = not in_q
            continue
        if ch == "=" and reading_key and not in_q:
            key, cur, reading_key = "".join(cur), [], False
            continue
        if ch == "," and not in_q:
            val = "".join(cur)
            if key:
                out[key] = val
            key, cur, reading_key = "", [], True
            continue
        cur.append(ch)
    return out


@dataclass
class VCFHeader:
    meta: list[str] = field(default_factory=list)        # every '##' line, without the newline
    samples: list[str] = field(default_factory=list)
    info: dict[str, dict] = field(default_factory=dict)
    format: dict[str, dict] = field(default_factory=dict)
    filters: dict[str, dict] = field(default_factory=dict)
    contigs: dict[str, dict] = field(default_factory=dict)
    fileformat: str = ""

    @property
    def column_line(self) -> str:
        cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
        if self.samples:
            cols += ["FORMAT"] + self.samples
        return "\t".join(cols)

    def text(self, samples: list[str] | None = None, extra: list[str] | None = None) -> str:
        cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
        s = self.samples if samples is None else samples
        if s:
            cols += ["FORMAT"] + list(s)
        return "\n".join(self.meta + (extra or []) + ["\t".join(cols)]) + "\n"

    def add_meta(self, line: str) -> None:
        self.meta.append(line)
        m = _META.match(line)
        if line.startswith("##fileformat="):
            self.fileformat = line.split("=", 1)[1]
        elif m:
            kind, d = m.group(1), _parse_struct(m.group(2))
            target = {"INFO": self.info, "FORMAT": self.format, "FILTER": self.filters,
                      "contig": self.contigs}.get(kind)
            if target is not None and "ID" in d:
                target[d["ID"]] = d


def read_header(fh: TextIO) -> VCFHeader:
    """Consume the header lines of an open VCF and return them parsed; `fh` is left at the first record."""
    h = VCFHeader()
    for line in fh:
        line = line.rstrip("\r\n")
        if line.startswith("##"):
            h.add_meta(line)
        elif line.startswith("#CHROM"):
            cols = line.split("\t")
            if len(cols) < 8:
                raise ValueError("malformed #CHROM line: expected at least 8 tab-separated columns")
            h.samples = cols[9:]
            return h
        elif line.strip():
            raise ValueError("VCF header has no #CHROM line before the first record")
    if not h.meta:
        raise ValueError("empty file or not a VCF")
    return h


def iter_records(fh: TextIO) -> Iterator[list[str]]:
    """Yield each data line split on tabs (no newline), skipping blank lines."""
    for line in fh:
        if line and line[0] != "#":
            line = line.rstrip("\r\n")
            if line:
                yield line.split("\t")


def parse_region(region: str | None) -> tuple[str, int, int] | None:
    """'22:16,050,000-16,100,000' -> ('22', 16050000, 16100000), 1-based inclusive; 'chr22' -> whole contig."""
    if not region:
        return None
    region = region.replace(",", "").strip()
    m = re.match(r"^([^:]+)(?::(\d+)?-?(\d+)?)?$", region)
    if not m:
        raise ValueError(f"bad region {region!r}; use CHROM or CHROM:START-END")
    chrom, a, b = m.group(1), m.group(2), m.group(3)
    start = int(a) if a else 1
    end = int(b) if b else 2**31 - 1
    if end < start:
        raise ValueError(f"bad region {region!r}: end before start")
    return chrom, start, end


def same_contig(a: str, b: str) -> bool:
    """'chr22' and '22' name the same chromosome."""
    strip = lambda s: s[3:] if s.lower().startswith("chr") else s  # noqa: E731
    return strip(a) == strip(b)


# ----------------------------------------------------------------------------------------------- populations


def read_panel(path: str | Path) -> dict[str, dict[str, str]]:
    """Sample -> {'population': .., 'superpopulation': ..} from a 1000 Genomes panel or any TSV/CSV.

    Accepts the 1000 Genomes `integrated_call_samples_v3.20130502.ALL.panel` (sample pop super_pop gender),
    the 30x `*.ped`-style tables, or a two-column `sample<TAB>group` file (with or without header).
    """
    rows: dict[str, dict[str, str]] = {}
    with open_text(path) as fh:
        lines = [ln.rstrip("\r\n") for ln in fh if ln.strip() and not ln.startswith("##")]
    if not lines:
        raise ValueError(f"{path}: empty population file")
    sep = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else None)
    split = (lambda s: s.split(sep)) if sep else (lambda s: s.split())  # noqa: E731
    first = [c.strip().lstrip("#").lower() for c in split(lines[0])]
    names = {"sample", "sampleid", "sample_id", "iid", "sample_name"}
    pops = {"pop", "population", "group", "population code", "population_code"}
    sups = {"super_pop", "superpopulation", "super_population", "superpopulation code", "super population"}
    if names & set(first):
        i_s = next(i for i, c in enumerate(first) if c in names)
        i_p = next((i for i, c in enumerate(first) if c in pops), None)
        i_sp = next((i for i, c in enumerate(first) if c in sups), None)
        if i_p is None and i_sp is None:
            i_p = 1 if i_s != 1 else 0
        body = lines[1:]
    else:
        i_s, i_p, i_sp, body = 0, 1, (2 if len(first) > 2 else None), lines
    for ln in body:
        c = [x.strip() for x in split(ln)]
        if len(c) <= i_s:
            continue
        pop = c[i_p] if i_p is not None and len(c) > i_p else ""
        sup = c[i_sp] if i_sp is not None and len(c) > i_sp else ""
        rows[c[i_s]] = {"population": pop or sup, "superpopulation": sup or pop}
    return rows


# ----------------------------------------------------------------------------------------------- reference


def read_fasta_region(path: str | Path, chrom: str, start: int, end: int) -> tuple[int, str]:
    """Return (position of the first base, sequence) for chrom:start-end (1-based), plain or gzipped FASTA.

    The whole contig is streamed once; for a multi-gigabyte genome give a FASTA of one chromosome
    (scripts/fetch_1000g.py writes one for the region it downloads).
    """
    keep, cur, seq, pos, first = False, None, [], 0, None
    lo, hi = max(1, start), end
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if keep:
                    break
                cur = line[1:].split()[0]
                # header may carry the window start, as written by fetch_1000g.py: '>chr22:35600000-37600000'
                m = re.match(r"^([^:]+):(\d+)-(\d+)$", cur)
                keep, pos = same_contig(m.group(1) if m else cur, chrom), 0
                if keep and m:
                    pos = int(m.group(2)) - 1
                continue
            if not keep:
                continue
            s = line.strip()
            a, b = pos + 1, pos + len(s)
            if b >= lo and a <= hi:
                if first is None:
                    first = max(lo, a)
                seq.append(s[max(0, lo - a): hi - a + 1])
            pos = b
            if pos >= hi:
                break
    if cur is None or not seq:
        raise ValueError(f"{path}: no sequence for {chrom}:{start}-{end}")
    return first, "".join(seq).upper()


# ----------------------------------------------------------------------------------------------- BGZF writing

_BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


class BgzfWriter:
    """Write BGZF (the blocked gzip that bgzip, tabix and bcftools read) using only zlib."""

    def __init__(self, path: str | Path):
        self.fh = open(path, "wb")
        self.buf = bytearray()

    def write(self, text: str) -> None:
        self.buf += text.encode("utf-8")
        while len(self.buf) >= 65280:
            self._flush_block(bytes(self.buf[:65280]))
            del self.buf[:65280]

    def _flush_block(self, data: bytes) -> None:
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        comp = c.compress(data) + c.flush()
        bsize = len(comp) + 25
        self.fh.write(b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
                      + struct.pack("<H", bsize) + comp
                      + struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data)))

    def close(self) -> None:
        if self.buf:
            self._flush_block(bytes(self.buf))
            self.buf.clear()
        self.fh.write(_BGZF_EOF)
        self.fh.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def open_writer(path: str | Path):
    """BGZF writer for *.gz paths, plain text otherwise."""
    if str(path).endswith((".gz", ".bgz")):
        return BgzfWriter(path)
    return open(path, "w", encoding="utf-8", newline="\n")
