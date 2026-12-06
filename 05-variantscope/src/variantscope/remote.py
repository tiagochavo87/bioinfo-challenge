"""Fetch one region of a bgzipped, tabix-indexed VCF over HTTP(S) or from disk, without htslib.

The `.tbi` index maps genomic bins to byte ranges of the compressed file, so a few megabases of a
200 MB chromosome VCF cost a few HTTP range requests instead of a full download. This is what
`tabix URL region` does; it is reimplemented here so it also works on Windows with only Python.
"""
from __future__ import annotations

import gzip
import struct
import time
import urllib.request
import zlib
from dataclasses import dataclass
from pathlib import Path

USER_AGENT = "variantscope/0.1 (+https://github.com/tiagochavo87/bioinfo-challenge)"


# ----------------------------------------------------------------------------------------------- byte sources


class _Source:
    def read(self, start: int, length: int) -> bytes:  # pragma: no cover - interface
        raise NotImplementedError


class FileSource(_Source):
    def __init__(self, path: str | Path):
        self.path = Path(path)

    def read(self, start: int, length: int) -> bytes:
        with open(self.path, "rb") as fh:
            fh.seek(start)
            return fh.read(length)


class HttpSource(_Source):
    def __init__(self, url: str, retries: int = 4):
        self.url, self.retries = url, retries
        self.bytes_fetched = 0

    def read(self, start: int, length: int) -> bytes:
        req = urllib.request.Request(self.url, headers={"Range": f"bytes={start}-{start + length - 1}",
                                                        "User-Agent": USER_AGENT})
        for attempt in range(self.retries + 1):
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    data = r.read()
                    if r.status == 200 and start > 0:      # server ignored Range: cut it ourselves
                        data = data[start:start + length]
                self.bytes_fetched += len(data)
                return data
            except OSError:
                if attempt == self.retries:
                    raise
                time.sleep(2 ** attempt)
        return b""  # pragma: no cover


def source_for(path_or_url: str) -> _Source:
    if path_or_url.startswith(("http://", "https://", "ftp://")):
        return HttpSource(path_or_url)
    return FileSource(path_or_url)


def read_all(path_or_url: str) -> bytes:
    if path_or_url.startswith(("http://", "https://", "ftp://")):
        req = urllib.request.Request(path_or_url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=120) as r:
            return r.read()
    return Path(path_or_url).read_bytes()


# ----------------------------------------------------------------------------------------------- tabix index


@dataclass
class TabixIndex:
    names: list[str]
    bins: list[dict[int, list[tuple[int, int]]]]
    linear: list[list[int]]
    meta_char: str

    @classmethod
    def parse(cls, raw: bytes) -> "TabixIndex":
        data = gzip.decompress(raw)
        if data[:4] != b"TBI\x01":
            raise ValueError("not a tabix (.tbi) index")
        n_ref, _fmt, _cs, _cb, _ce, meta, _skip, l_nm = struct.unpack_from("<8i", data, 4)
        p = 36
        names = [n.decode() for n in data[p:p + l_nm].split(b"\x00") if n]
        p += l_nm
        bins, linear = [], []
        for _ in range(n_ref):
            (n_bin,) = struct.unpack_from("<i", data, p)
            p += 4
            b: dict[int, list[tuple[int, int]]] = {}
            for _ in range(n_bin):
                bin_id, n_chunk = struct.unpack_from("<Ii", data, p)
                p += 8
                ch = struct.unpack_from(f"<{2 * n_chunk}Q", data, p)
                p += 16 * n_chunk
                b[bin_id] = list(zip(ch[0::2], ch[1::2]))
            (n_intv,) = struct.unpack_from("<i", data, p)
            p += 4
            linear.append(list(struct.unpack_from(f"<{n_intv}Q", data, p)))
            p += 8 * n_intv
            bins.append(b)
        return cls(names, bins, linear, chr(meta))

    def chunks(self, chrom: str, beg0: int, end0: int) -> list[tuple[int, int]]:
        """Merged virtual-offset chunks that may hold records overlapping [beg0, end0) (0-based)."""
        from .io import same_contig
        try:
            tid = next(i for i, n in enumerate(self.names) if n == chrom or same_contig(n, chrom))
        except StopIteration:
            raise ValueError(f"contig {chrom!r} not in index (has {', '.join(self.names[:5])}…)") from None
        lin = self.linear[tid]
        min_off = lin[min(beg0 >> 14, len(lin) - 1)] if lin else 0
        out = []
        for b in reg2bins(beg0, end0):
            for cb, ce in self.bins[tid].get(b, []):
                if ce > min_off:
                    out.append((cb, ce))
        out.sort()
        merged: list[tuple[int, int]] = []
        for cb, ce in out:
            if merged and cb >> 16 <= (merged[-1][1] >> 16) + 65536:
                merged[-1] = (merged[-1][0], max(merged[-1][1], ce))
            else:
                merged.append((cb, ce))
        return merged


def reg2bins(beg: int, end: int) -> list[int]:
    """UCSC/SAM binning scheme: every bin that can overlap [beg, end)."""
    end -= 1
    bins = [0]
    for shift, offset in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)):
        bins.extend(range(offset + (beg >> shift), offset + (end >> shift) + 1))
    return bins


# ----------------------------------------------------------------------------------------------- BGZF reading


def inflate_blocks(raw: bytes) -> list[tuple[int, bytes]]:
    """Split raw bytes that start at a BGZF block boundary into (relative compressed offset, data) blocks."""
    out, p = [], 0
    while p + 18 <= len(raw):
        if raw[p:p + 4] != b"\x1f\x8b\x08\x04":
            raise ValueError("not a BGZF file (was it compressed with plain gzip instead of bgzip?)")
        (xlen,) = struct.unpack_from("<H", raw, p + 10)
        bsize = None
        q = p + 12
        while q < p + 12 + xlen:
            si1, si2, slen = raw[q], raw[q + 1], struct.unpack_from("<H", raw, q + 2)[0]
            if si1 == 66 and si2 == 67:
                bsize = struct.unpack_from("<H", raw, q + 4)[0] + 1
            q += 4 + slen
        if bsize is None:
            raise ValueError("BGZF block without size field")
        if p + bsize > len(raw):
            break
        cdata = raw[p + 12 + xlen: p + bsize - 8]
        out.append((p, zlib.decompress(cdata, -15)))
        p += bsize
    return out


def _read_virtual(src: _Source, vbeg: int, vend: int) -> bytes:
    cbeg, ubeg = vbeg >> 16, vbeg & 0xFFFF
    cend, uend = vend >> 16, vend & 0xFFFF
    raw = src.read(cbeg, cend - cbeg + 65536 + 1024)
    parts = []
    for rel, data in inflate_blocks(raw):
        off = cbeg + rel
        if off > cend:
            break
        a = ubeg if off == cbeg else 0
        b = uend if off == cend else len(data)
        parts.append(data[a:b])
        if off == cend:
            break
    return b"".join(parts)


def read_remote_header(src: _Source) -> str:
    """Read header lines from the start of a BGZF VCF, growing the request until #CHROM is complete."""
    size = 1 << 16
    while True:
        raw = src.read(0, size)
        blocks = inflate_blocks(raw)
        text = b"".join(d for _, d in blocks).decode("utf-8")
        i = text.find("\n#CHROM")
        if i >= 0:
            j = text.find("\n", i + 1)
            if j >= 0:
                return text[:j + 1]
        if len(raw) < size:
            raise ValueError("could not find the #CHROM header line")
        size *= 4


@dataclass
class FetchStats:
    records: int
    samples: int
    bytes_fetched: int


def _info_filter(patterns: list[str]):
    import fnmatch

    def f(info: str) -> str:
        if info == ".":
            return info
        kept = [kv for kv in info.split(";") if any(fnmatch.fnmatchcase(kv.split("=", 1)[0], p) for p in patterns)]
        return ";".join(kept) or "."
    return f


def fetch_region(vcf: str, region: str, out: str | Path, samples: list[str] | None = None,
                 index: str | None = None, keep_info: bool | list[str] = True, log=print) -> FetchStats:
    """Copy the records of `region` from a bgzipped+tabix VCF (URL or path) into `out` (.vcf.gz -> BGZF).

    `samples` keeps only those genotype columns (in the file's order). `keep_info=False` replaces INFO by '.';
    a list of key patterns (e.g. ['AC', 'AN', 'AC_*', 'AN_*', 'VQSLOD']) keeps only the matching INFO keys
    and their header lines.
    """
    from .io import VCFHeader, open_writer, parse_region
    chrom, start, end = parse_region(region)
    src = source_for(vcf)
    idx = TabixIndex.parse(read_all(index or vcf + ".tbi"))
    header_text = read_remote_header(src)
    h = VCFHeader()
    lines = header_text.rstrip("\n").split("\n")
    trim_info = _info_filter(keep_info) if isinstance(keep_info, list) else None
    for ln in lines[:-1]:
        if trim_info and ln.startswith("##INFO=<ID="):
            key = ln[11:].split(",", 1)[0]
            if trim_info(key) == ".":
                continue
        h.add_meta(ln)
    all_samples = lines[-1].split("\t")[9:]
    if samples is not None:
        wanted = set(samples)
        cols = [i for i, s in enumerate(all_samples) if s in wanted]
        missing = wanted - set(all_samples)
        if missing:
            log(f"warning: {len(missing)} requested samples are not in the VCF (e.g. {sorted(missing)[:3]})")
        keep_samples = [all_samples[i] for i in cols]
    else:
        cols, keep_samples = None, all_samples
    n = 0
    extra = [f"##variantscope_fetch=<source=\"{vcf}\",region=\"{region}\",samples={len(keep_samples)}>"]
    with open_writer(out) as w:
        w.write(h.text(keep_samples, extra))
        seen_last = 0
        for vbeg, vend in idx.chunks(chrom, start - 1, end):
            blob = _read_virtual(src, vbeg, vend).decode("utf-8")
            for line in blob.split("\n"):
                if not line or line[0] == "#":
                    continue
                f = line.split("\t", 2)
                pos = int(f[1])
                if not (f[0] == chrom or _same(f[0], chrom)) or pos < start or pos > end or pos < seen_last:
                    continue
                seen_last = pos
                if cols is not None or keep_info is not True:
                    full = line.split("\t")
                    if keep_info is False:
                        full[7] = "."
                    elif trim_info:
                        full[7] = trim_info(full[7])
                    if cols is not None:
                        full = full[:9] + [full[9 + i] for i in cols]
                    line = "\t".join(full)
                w.write(line + "\n")
                n += 1
                if n % 20000 == 0:
                    log(f"  {n:,} records … ({getattr(src, 'bytes_fetched', 0) / 1e6:.1f} MB fetched)")
    return FetchStats(n, len(keep_samples), getattr(src, "bytes_fetched", 0))


def fetch_fasta_region(fasta: str, chrom: str, start: int, end: int, out: str | Path,
                       fai: str | None = None) -> int:
    """Write chrom:start-end of an uncompressed, .fai-indexed FASTA (URL or path) to `out`.

    The header is '>CHROM:START-END' so that read_fasta_region() knows the slice's coordinates.
    """
    idx = read_all(fai or fasta + ".fai").decode("utf-8")
    row = next((ln.split("\t") for ln in idx.splitlines()
                if ln.split("\t")[0] == chrom or _same(ln.split("\t")[0], chrom)), None)
    if row is None:
        raise ValueError(f"{chrom} not in {fai or fasta + '.fai'}")
    name, length, offset, lb, lw = row[0], int(row[1]), int(row[2]), int(row[3]), int(row[4])
    start, end = max(1, start), min(length, end)

    def byte(pos0: int) -> int:
        return offset + (pos0 // lb) * lw + pos0 % lb
    b0, b1 = byte(start - 1), byte(end - 1)
    raw = source_for(fasta).read(b0, b1 - b0 + 1).decode("ascii")
    seq = raw.replace("\n", "").replace("\r", "")
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f">{name}:{start}-{end}\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60] + "\n")
    return len(seq)


def _same(a: str, b: str) -> bool:
    from .io import same_contig
    return same_contig(a, b)
