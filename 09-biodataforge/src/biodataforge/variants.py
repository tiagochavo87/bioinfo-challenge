"""VCF: reading, checks, REF concordance against one or more references (which build is this?), splitting of
multi-allelic records, normalisation (parsimony + left alignment, Tan et al. 2015) and a tidy one-row-per-allele
table."""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from .contigs import Resolver
from .io import open_text
from .seqs import Genome

_BASES = re.compile(r"^[ACGTN]+$")
_INFO_HDR = re.compile(r"^##INFO=<ID=([^,>]+),Number=([^,>]+)")
_CONTIG_HDR = re.compile(r"^##contig=<ID=([^,>]+)(?:,length=(\d+))?")


@dataclass
class Record:
    chrom: str
    pos: int
    id: str
    ref: str
    alts: list
    qual: str
    filt: str
    info: str
    rest: str = ""          # FORMAT + samples, untouched unless split
    note: str = ""

    def line(self) -> str:
        cols = [self.chrom, str(self.pos), self.id, self.ref, ",".join(self.alts) or ".", self.qual, self.filt,
                self.info]
        return "\t".join(cols + ([self.rest] if self.rest else [])) + "\n"


@dataclass
class VCF:
    meta: list = field(default_factory=list)       # '##' lines
    header: str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    records: list = field(default_factory=list)
    info_number: dict = field(default_factory=dict)
    contig_header: dict = field(default_factory=dict)
    path: str = ""

    @property
    def samples(self) -> list[str]:
        h = self.header.split("\t")
        return h[9:] if len(h) > 9 else []

    def contig_usage(self) -> dict[str, int]:
        out: dict[str, int] = {}
        for r in self.records:
            out[r.chrom] = out.get(r.chrom, 0) + 1
        return out


def read_vcf(path) -> VCF:
    v = VCF(path=str(path))
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("##"):
                v.meta.append(line)
                m = _INFO_HDR.match(line)
                if m:
                    v.info_number[m.group(1)] = m.group(2)
                m = _CONTIG_HDR.match(line)
                if m:
                    v.contig_header[m.group(1)] = int(m.group(2)) if m.group(2) else None
            elif line.startswith("#CHROM"):
                v.header = line
            elif line.strip():
                c = line.split("\t", 9)
                if len(c) < 8:
                    raise ValueError(f"{Path(path).name}: VCF data line with fewer than 8 columns: {line[:80]}")
                alts = [] if c[4] == "." else c[4].split(",")
                v.records.append(Record(c[0], int(c[1]), c[2], c[3], alts, c[5], c[6], c[7],
                                        "\t".join(c[8:10]) if len(c) > 8 else ""))
    return v


# --------------------------------------------------------------------------------------------- allele kinds

def is_symbolic(a: str) -> bool:
    return a.startswith("<") or "[" in a or "]" in a or a in ("*", ".") or a.startswith(".") or a.endswith(".")


def allele_type(ref: str, alt: str) -> str:
    if is_symbolic(alt):
        return "symbolic" if alt != "*" else "overlapping deletion (*)"
    if len(ref) == len(alt):
        return "SNV" if len(ref) == 1 else "MNV"
    if ref[0] == alt[0] and (len(ref) == 1 or len(alt) == 1):
        return "insertion" if len(alt) > len(ref) else "deletion"
    return "complex"


# --------------------------------------------------------------------------------------------- checks

def check_records(v: VCF) -> list[tuple]:
    issues = []
    if not v.meta or not v.meta[0].startswith("##fileformat=VCF"):
        issues.append(("error", "fileformat", "first line is not ##fileformat=VCF...", 1, v.meta[0] if v.meta else ""))
    used = v.contig_usage()
    if v.contig_header:
        missing = [c for c in used if c not in v.contig_header]
        if missing:
            issues.append(("warning", "contig_header", "contigs used but not declared in ##contig lines",
                           len(missing), missing[0]))
        long = [f"{r.chrom}:{r.pos}" for r in v.records
                if v.contig_header.get(r.chrom) and r.pos > v.contig_header[r.chrom]]
        if long:
            issues.append(("error", "beyond_contig", "positions beyond the ##contig length", len(long), long[0]))
    else:
        issues.append(("info", "no_contig_header", "no ##contig lines: lengths and order of contigs unknown", 1, ""))
    seen, last, unsorted, dup, keys = set(), {}, [], [], set()
    prev_chrom = None
    for r in v.records:
        if r.chrom != prev_chrom:
            if r.chrom in seen:
                unsorted.append(f"{r.chrom}:{r.pos} (contig seen before)")
            seen.add(r.chrom)
            prev_chrom = r.chrom
        elif r.pos < last.get(r.chrom, 0):
            unsorted.append(f"{r.chrom}:{r.pos}")
        last[r.chrom] = r.pos
        for a in r.alts:
            k = (r.chrom, r.pos, r.ref, a)
            if k in keys:
                dup.append(f"{r.chrom}:{r.pos} {r.ref}>{a}")
            keys.add(k)
    if unsorted:
        issues.append(("error", "unsorted", "records out of order (tabix and bcftools need sorted input)",
                       len(unsorted), unsorted[0]))
    if dup:
        issues.append(("warning", "duplicate", "same CHROM/POS/REF/ALT more than once", len(dup), dup[0]))
    bad_ref = [f"{r.chrom}:{r.pos} {r.ref}" for r in v.records if not _BASES.match(r.ref.upper())]
    if bad_ref:
        issues.append(("error", "ref_letters", "REF with letters other than ACGTN", len(bad_ref), bad_ref[0]))
    same = [f"{r.chrom}:{r.pos}" for r in v.records if r.ref in r.alts]
    if same:
        issues.append(("error", "alt_equals_ref", "an ALT allele identical to REF", len(same), same[0]))
    multi = [f"{r.chrom}:{r.pos}" for r in v.records if len(r.alts) > 1]
    if multi:
        issues.append(("info", "multiallelic", "multi-allelic records (split with --split)", len(multi), multi[0]))
    sym = [f"{r.chrom}:{r.pos} {a}" for r in v.records for a in r.alts if is_symbolic(a)]
    if sym:
        issues.append(("info", "symbolic", "symbolic or breakend ALT alleles (not normalised)", len(sym), sym[0]))
    noalt = [f"{r.chrom}:{r.pos}" for r in v.records if not r.alts]
    if noalt:
        issues.append(("info", "no_alt", "records with ALT '.' (reference-only sites)", len(noalt), noalt[0]))
    return issues


# --------------------------------------------------------------------------------------------- REF vs FASTA

def ref_status(r: Record, genome: Genome, name: str | None) -> str:
    if name is None:
        return "contig missing"
    s = genome.fetch(name, r.pos, r.pos + len(r.ref) - 1)
    if s is None:
        return "outside reference"
    ref = r.ref.upper()
    if all(a == b or a == "N" or b == "N" for a, b in zip(ref, s)):
        return "match"
    return "mismatch"


def ref_concordance(v: VCF, refs: dict[str, tuple[Genome, Resolver]]) -> pd.DataFrame:
    """REF allele against each reference: the build that matches ~100 % is the build of the file."""
    rows = []
    usage = v.contig_usage()
    for label, (g, res) in refs.items():
        names = {c: res.resolve(c) for c in usage}
        counts: dict[str, int] = {}
        for r in v.records:
            st = ref_status(r, g, names[r.chrom][0])
            counts[st] = counts.get(st, 0) + 1
        tested = counts.get("match", 0) + counts.get("mismatch", 0)
        how = sorted({h for _, h in names.values()})
        rows.append({"reference": label, "records": len(v.records), "tested": tested,
                     "match": counts.get("match", 0), "mismatch": counts.get("mismatch", 0),
                     "outside_reference": counts.get("outside reference", 0),
                     "contig_missing": counts.get("contig missing", 0),
                     "match_percent": round(100 * counts.get("match", 0) / tested, 2) if tested else None,
                     "contig_names": "; ".join(f"{c}->{t or '?'} ({h})" for c, (t, h) in names.items()),
                     "found_by": ",".join(how)})
    df = pd.DataFrame(rows)
    df["verdict"] = [_verdict(r) for r in df.itertuples()]
    return df


def _verdict(r) -> str:
    if not r.tested:
        return "not testable (no overlap)"
    if r.match_percent >= 99:
        return "same build"
    if r.match_percent >= 90:
        return "mostly matches (check strand / build patches)"
    return "different build or coordinates"


# --------------------------------------------------------------------------------------------- split + normalise

def _split_info(info: str, k: int, n_alt: int, numbers: dict) -> str:
    if info in (".", ""):
        return info
    out = []
    for item in info.split(";"):
        key, eq, val = item.partition("=")
        num = numbers.get(key)
        if eq and num in ("A", "R"):
            vals = val.split(",")
            if num == "A" and len(vals) == n_alt:
                val = vals[k - 1]
            elif num == "R" and len(vals) == n_alt + 1:
                val = vals[0] + "," + vals[k]
        elif eq and num == "G":
            vals = val.split(",")
            if len(vals) == (n_alt + 1) * (n_alt + 2) // 2:   # diploid: keep 0/0, 0/k, k/k
                idx = lambda a, b: b * (b + 1) // 2 + a  # noqa: E731
                val = ",".join(vals[i] for i in (idx(0, 0), idx(0, k), idx(k, k)))
        out.append(key + (eq + val if eq else ""))
    return ";".join(out)


_GT = re.compile(r"(\d+|\.)")


def _split_samples(rest: str, k: int) -> str:
    if not rest:
        return rest
    parts = rest.split("\t")
    fmt = parts[0].split(":")
    if "GT" not in fmt:
        return rest
    gi = fmt.index("GT")
    out = [parts[0]]
    for s in parts[1:]:
        f = s.split(":")
        if gi < len(f):
            f[gi] = _GT.sub(lambda m: m.group(1) if m.group(1) in (".", "0") else
                            ("1" if int(m.group(1)) == k else "0"), f[gi])
        out.append(":".join(f))
    return "\t".join(out)


def split(v: VCF) -> tuple[list[Record], int]:
    out, n = [], 0
    for r in v.records:
        if len(r.alts) <= 1:
            out.append(r)
            continue
        n += 1
        for k, a in enumerate(r.alts, 1):
            out.append(Record(r.chrom, r.pos, r.id, r.ref, [a], r.qual, r.filt,
                              _split_info(r.info, k, len(r.alts), v.info_number), _split_samples(r.rest, k),
                              "split"))
    return out, n


def normalize_alleles(chrom: str, pos: int, alleles: list[str], genome: Genome) -> tuple[int, list[str]] | None:
    """Parsimonious and left-aligned (vt / bcftools norm). None if the reference runs out (window edge)."""
    al = [a.upper() for a in alleles]
    if len(set(al)) == 1:
        return pos, al
    changed = True
    while changed:
        changed = False
        if all(a for a in al) and len({a[-1] for a in al}) == 1 and max(len(a) for a in al) > 1:
            al = [a[:-1] for a in al]
            changed = True
        if any(not a for a in al):
            base = genome.fetch(chrom, pos - 1, pos - 1)
            if base is None:
                return None
            al = [base + a for a in al]
            pos -= 1
            changed = True
    while all(len(a) >= 2 for a in al) and len({a[0] for a in al}) == 1:
        al = [a[1:] for a in al]
        pos += 1
    return pos, al


def normalize(v: VCF, genome: Genome, resolver: Resolver, do_split: bool = True,
              rename: bool = False) -> tuple[list[Record], dict]:
    recs, n_split = split(v) if do_split else (list(v.records), 0)
    stats = {"records_in": len(v.records), "multiallelic_split": n_split, "records_after_split": len(recs),
             "left_shifted": 0, "trimmed": 0, "unchanged": 0, "skipped_symbolic": 0, "skipped_ref_mismatch": 0,
             "skipped_no_reference": 0}
    out = []
    for r in recs:
        name, _ = resolver.resolve(r.chrom)
        rr = Record(name if (rename and name) else r.chrom, r.pos, r.id, r.ref, list(r.alts), r.qual, r.filt,
                    r.info, r.rest, r.note)
        if not r.alts or any(is_symbolic(a) for a in r.alts):
            stats["skipped_symbolic"] += 1
            out.append(rr)
            continue
        st = ref_status(r, genome, name)
        if st != "match":
            stats["skipped_ref_mismatch" if st == "mismatch" else "skipped_no_reference"] += 1
            rr.note = (rr.note + ";" if rr.note else "") + st
            out.append(rr)
            continue
        res = normalize_alleles(name, r.pos, [r.ref] + r.alts, genome)
        if res is None:
            stats["skipped_no_reference"] += 1
            out.append(rr)
            continue
        pos, al = res
        if pos < r.pos:
            stats["left_shifted"] += 1
            rr.note = (rr.note + ";" if rr.note else "") + f"left-shifted {r.pos - pos} bp"
        elif al[0] != r.ref.upper() or al[1:] != [a.upper() for a in r.alts]:
            stats["trimmed"] += 1
            rr.note = (rr.note + ";" if rr.note else "") + "trimmed"
        else:
            stats["unchanged"] += 1
        rr.pos, rr.ref, rr.alts = pos, al[0], al[1:]
        out.append(rr)
    return out, stats


def sort_records(recs: list[Record], order: list[str]) -> list[Record]:
    rank = {c: i for i, c in enumerate(order)}
    return sorted(recs, key=lambda r: (rank.get(r.chrom, len(rank)), r.chrom, r.pos, r.ref, ",".join(r.alts)))


def write_vcf(v: VCF, recs: list[Record], path, contigs: dict[str, int] | None = None, command: str = "") -> Path:
    from .io import save_text
    meta = [m for m in v.meta if not (contigs and m.startswith("##contig="))]
    if contigs:
        meta += [f"##contig=<ID={c},length={n}>" for c, n in contigs.items()]
    if command:
        meta.append(f"##BioDataForgeCommand={command}")
    order = list(contigs) if contigs else list(dict.fromkeys([*v.contig_header, *[r.chrom for r in recs]]))
    body = "".join(r.line() for r in sort_records(recs, order))
    return save_text(path, "\n".join(meta + [v.header]) + "\n" + body)


# --------------------------------------------------------------------------------------------- tidy table

def tidy(v: VCF, recs: list[Record], info_keys: list[str] | None = None) -> pd.DataFrame:
    """One row per (record, ALT allele): CHROM, POS, ID, REF, ALT, type, length change, QUAL, FILTER and INFO
    fields of Number 1, A, R or 0 (per-allele values picked out)."""
    keys = info_keys if info_keys is not None else [k for k, n in v.info_number.items() if n in ("1", "A", "R", "0")]
    rows = []
    for r in recs:
        info = {}
        if r.info not in (".", ""):
            for item in r.info.split(";"):
                k, eq, val = item.partition("=")
                info[k] = val if eq else True
        for i, a in enumerate(r.alts or ["."]):
            row = {"chrom": r.chrom, "pos": r.pos, "id": r.id, "ref": r.ref, "alt": a,
                   "type": allele_type(r.ref, a) if a != "." else "reference-only",
                   "length_change": 0 if is_symbolic(a) or a == "." else len(a) - len(r.ref),
                   "qual": None if r.qual == "." else _num(r.qual), "filter": r.filt, "note": r.note}
            for k in keys:
                val = info.get(k)
                n = v.info_number.get(k)
                if isinstance(val, str) and n in ("A", "R"):
                    parts = val.split(",")
                    j = i if n == "A" else i + 1
                    val = parts[j] if j < len(parts) else None
                row[k] = _num(val) if isinstance(val, str) else val
            rows.append(row)
    return pd.DataFrame(rows)


def _num(x):
    try:
        f = float(x)
        return int(f) if f.is_integer() and "." not in x and "e" not in x.lower() else f
    except (TypeError, ValueError):
        return x
