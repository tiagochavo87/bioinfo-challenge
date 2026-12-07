"""Gene annotations in one model. Readers for GFF3, GTF, BED12, genePred/refFlat and GenBank; every reader
yields feature rows (1-based, inclusive) and the same Transcript objects, so any format can be written as any other.

Conventions this module takes care of:
* GFF3, GenBank, BED thickEnd and genePred cdsEnd include the stop codon in the CDS; GTF does not (it has a
  separate stop_codon feature). Transcript.cds always includes it when the source annotates it.
* BED and genePred starts are 0-based; everything here is 1-based inclusive.
* CDS segments are kept in transcription order; GenBank part order is kept, so trans-spliced genes whose
  pieces lie on both strands (chloroplast rps12) come out right.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import unquote, quote

import pandas as pd

from .io import genepred_offset, open_text, sniff

GENE_TYPES = {"gene", "pseudogene", "ncRNA_gene", "protein_coding_gene"}
COLUMNS = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]


@dataclass
class Segment:
    seqid: str
    start: int
    end: int
    strand: str
    phase: int | None = None
    stop_only: bool = False

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass
class Transcript:
    id: str
    seqid: str
    strand: str
    gene_id: str = ""
    gene_name: str = ""
    biotype: str = ""
    product: str = ""
    exons: list = field(default_factory=list)       # Segment, transcription order
    cds: list = field(default_factory=list)         # Segment, transcription order, stop codon included
    transl_table: int | None = None
    codon_start: int = 1                             # 1, 2 or 3 (GenBank /codon_start, or first CDS phase + 1)
    ref_translation: str = ""                        # GenBank /translation
    protein_id: str = ""
    partial5: bool = False
    partial3: bool = False
    pseudo: bool = False
    trans_spliced: bool = False
    exception: str = ""
    phase_conflicts: int = 0

    @property
    def start(self) -> int:
        segs = self.exons or self.cds
        return min(s.start for s in segs)

    @property
    def end(self) -> int:
        segs = self.exons or self.cds
        return max(s.end for s in segs)

    @property
    def coding(self) -> bool:
        return bool(self.cds)

    @property
    def cds_length(self) -> int:
        return sum(s.length for s in self.cds)


@dataclass
class Annotation:
    features: pd.DataFrame
    transcripts: list
    fmt: str
    path: str = ""
    seqs: dict = field(default_factory=dict)      # sequences carried by the file (GenBank ORIGIN, GFF3 ##FASTA)
    issues: list = field(default_factory=list)    # (severity, code, message, count, example)
    sequence_regions: dict = field(default_factory=dict)

    def contig_usage(self) -> dict[str, int]:
        return self.features["seqid"].value_counts(sort=False).to_dict() if len(self.features) else {}


# --------------------------------------------------------------------------------------------------- helpers

def _issue(issues: list, severity: str, code: str, message: str, examples: list):
    if examples:
        issues.append((severity, code, message, len(examples), str(examples[0])[:120]))


def _order(segs: list[Segment]) -> list[Segment]:
    strands = {s.strand for s in segs}
    if strands == {"-"}:
        return sorted(segs, key=lambda s: -s.end)
    return sorted(segs, key=lambda s: s.start)


def _merge_stop(segs: list[Segment]) -> list[Segment]:
    """Join GTF stop_codon pieces to the CDS segment they touch (same strand, adjacent)."""
    out: list[Segment] = []
    for s in sorted(segs, key=lambda x: (x.seqid, x.start)):
        if out and out[-1].seqid == s.seqid and out[-1].strand == s.strand and (out[-1].stop_only or s.stop_only) \
                and s.start <= out[-1].end + 1:
            p = out[-1]
            out[-1] = Segment(p.seqid, p.start, max(p.end, s.end), p.strand,
                              s.phase if p.stop_only else p.phase, p.stop_only and s.stop_only)
        else:
            out.append(Segment(s.seqid, s.start, s.end, s.strand, s.phase, s.stop_only))
    for s in out:   # a stop codon on its own (split by an intron) stays a CDS piece
        s.stop_only = False
    return out


def _out_of_order(segs: list[Segment]) -> bool:
    """Pieces on both strands or on several contigs, or not in transcription order: trans-splicing."""
    if len({s.strand for s in segs}) > 1 or len({s.seqid for s in segs}) > 1:
        return True
    return segs != _order(segs)


def _check_phases(tx: Transcript):
    if len(tx.cds) < 2 or any(s.phase is None for s in tx.cds):
        return
    expect, done = tx.cds[0].phase, 0
    for s in tx.cds:
        if s.phase != expect:
            tx.phase_conflicts += 1
        done += s.length
        expect = (3 - ((done - tx.cds[0].phase) % 3)) % 3


def segment_phases(cds: list[Segment], codon_start: int = 1) -> list[int]:
    """GFF3 phase of every CDS segment (transcription order) given the frame of the first one."""
    out, done, first = [], 0, codon_start - 1
    for i, s in enumerate(cds):
        out.append(first if i == 0 else (3 - ((done - first) % 3)) % 3)
        done += s.length
    return out


# ------------------------------------------------------------------------------------------------ GFF3 / GTF

def _parse_gff3_attrs(text: str) -> dict:
    out = {}
    for part in text.strip().strip(";").split(";"):
        if not part.strip():
            continue
        k, _, v = part.strip().partition("=")
        out[unquote(k.strip())] = unquote(v.strip())
    return out


_GTF_ATTR = re.compile(r'\s*([^\s;]+)\s+(?:"((?:[^"\\]|\\.)*)"|([^;\s]+))\s*;?')


def _parse_gtf_attrs(text: str) -> dict:
    out = {}
    for m in _GTF_ATTR.finditer(text):
        k, v = m.group(1), m.group(2) if m.group(2) is not None else m.group(3)
        if k in out:           # repeated keys (tag "basic"; tag "CCDS") are joined
            out[k] = out[k] + "," + v
        else:
            out[k] = v
    return out


def _read_9col(path, fmt: str):
    rows, issues, seqs, regions = [], [], {}, {}
    bad_cols, bad_coord, bad_strand, bad_phase, cds_nophase = [], [], [], [], []
    parse = _parse_gtf_attrs if fmt == "gtf" else _parse_gff3_attrs
    with open_text(path) as fh:
        in_fasta, name, buf = False, None, []
        for ln_no, line in enumerate(fh, 1):
            line = line.rstrip("\n")
            if in_fasta:
                if line.startswith(">"):
                    if name:
                        seqs[name] = "".join(buf)
                    name, buf = line[1:].split()[0], []
                else:
                    buf.append(line.strip())
                continue
            if line.startswith("##FASTA"):
                in_fasta = True
                continue
            if line.startswith("##sequence-region"):
                p = line.split()
                if len(p) >= 4:
                    regions[p[1]] = (int(p[2]), int(p[3]))
                continue
            if not line.strip() or line.startswith("#"):
                continue
            c = line.split("\t")
            if len(c) != 9:
                bad_cols.append(ln_no)
                continue
            try:
                start, end = int(c[3]), int(c[4])
            except ValueError:
                bad_coord.append(ln_no)
                continue
            if start < 1 or end < start:
                bad_coord.append(f"line {ln_no}: {c[0]}:{start}-{end}")
            strand = c[6]
            if strand not in ("+", "-", ".", "?"):
                bad_strand.append(ln_no)
            phase = None
            if c[7] in ("0", "1", "2"):
                phase = int(c[7])
            elif c[7] != ".":
                bad_phase.append(ln_no)
            if c[2] == "CDS" and phase is None:
                cds_nophase.append(ln_no)
            rows.append((c[0], c[1], c[2], start, end, c[5], strand, phase, parse(c[8])))
        if in_fasta and name:
            seqs[name] = "".join(buf)
    _issue(issues, "error", "columns", "lines without exactly 9 tab-separated columns", bad_cols)
    _issue(issues, "error", "coordinates", "start < 1 or end < start", bad_coord)
    _issue(issues, "error", "strand", "strand other than + - . ?", bad_strand)
    _issue(issues, "error", "phase", "phase other than 0 1 2 .", bad_phase)
    _issue(issues, "error", "cds_phase", "CDS without a phase", cds_nophase)
    df = pd.DataFrame(rows, columns=COLUMNS)
    return df, issues, seqs, regions


def read_gff3(path) -> Annotation:
    df, issues, seqs, regions = _read_9col(path, "gff3")
    ids = [a.get("ID") for a in df["attributes"]]
    df["ID"] = ids
    df["Parent"] = [a.get("Parent", "") for a in df["attributes"]]
    known = set(i for i in ids if i)
    dangling = [p for ps in df["Parent"] for p in ps.split(",") if p and p not in known]
    _issue(issues, "error", "parent", "Parent= points to an ID that does not exist", dangling)
    dup = df[df.ID.notna() & (df.type != "CDS")].ID
    dup = dup[dup.duplicated()].tolist()
    _issue(issues, "warning", "duplicate_id", "ID used by more than one non-CDS feature (allowed only for "
           "multi-line features)", dup)
    for sid, (a, b) in regions.items():
        sub = df[(df.seqid == sid) & ((df.start < a) | (df.end > b))]
        _issue(issues, "error", "out_of_region", f"features outside ##sequence-region of {sid}",
               [f"{r.type} {r.start}-{r.end}" for r in sub.itertuples()])
    txs = _gff3_transcripts(df)
    return Annotation(df.drop(columns=["ID", "Parent"]), txs, "gff3", str(path), seqs, issues, regions)


def _gff3_transcripts(df: pd.DataFrame) -> list[Transcript]:
    feat = {}
    for r in df.itertuples():
        if r.ID and r.type != "CDS":
            feat.setdefault(r.ID, r)
    children: dict[str, dict[str, list]] = {}
    for r in df.itertuples():
        if r.type not in ("exon", "CDS"):
            continue
        parents = [p for p in r.Parent.split(",") if p] or ([r.ID] if r.ID else [])
        for p in parents:
            children.setdefault(p, {"exon": [], "CDS": []})[r.type].append(r)
    txs = []
    for pid, kids in children.items():
        f = feat.get(pid)
        first = (kids["CDS"] or kids["exon"])[0]
        a = f.attributes if f is not None else first.attributes
        gene_id = ""
        if f is not None and f.type in GENE_TYPES:
            gene_id = pid
        elif f is not None and f.Parent:
            gene_id = f.Parent.split(",")[0]
        gene = feat.get(gene_id)
        ga = gene.attributes if gene is not None else {}
        cds_attrs = kids["CDS"][0].attributes if kids["CDS"] else {}
        tx = Transcript(
            id=pid, seqid=first.seqid, strand=first.strand, gene_id=gene_id or pid,
            gene_name=ga.get("Name") or ga.get("gene") or a.get("gene") or a.get("Name", ""),
            biotype=a.get("biotype") or a.get("transcript_biotype") or ga.get("gene_biotype")
            or (f.type if f is not None else ""),
            product=cds_attrs.get("product") or a.get("product", ""),
            protein_id=cds_attrs.get("protein_id", ""),
            pseudo=(gene is not None and gene.type == "pseudogene") or "pseudo" in ga,
            exception=cds_attrs.get("exception", ""))
        if cds_attrs.get("transl_table"):
            tx.transl_table = int(cds_attrs["transl_table"])
        parts = [Segment(r.seqid, r.start, r.end, r.strand, r.phase) for r in kids["CDS"]]
        if any("part" in r.attributes for r in kids["CDS"]):
            order = [int(r.attributes.get("part", "0").split("/")[0]) for r in kids["CDS"]]
            tx.cds = [s for _, s in sorted(zip(order, parts), key=lambda x: x[0])]
        else:
            tx.cds = _order(parts)
        tx.exons = _order([Segment(r.seqid, r.start, r.end, r.strand) for r in kids["exon"]])
        tx.trans_spliced = _out_of_order(tx.cds) or "trans-splicing" in tx.exception
        if tx.cds and tx.cds[0].phase:
            tx.codon_start = tx.cds[0].phase + 1
        tx.partial5 = cds_attrs.get("start_range", "").startswith(".") or a.get("partial") == "true"
        _check_phases(tx)
        txs.append(tx)
    return txs


def read_gtf(path) -> Annotation:
    df, issues, seqs, regions = _read_9col(path, "gtf")
    no_tx = [f"{r.type} {r.seqid}:{r.start}" for r in df.itertuples()
             if r.type in ("exon", "CDS", "stop_codon", "start_codon") and "transcript_id" not in r.attributes]
    _issue(issues, "error", "gtf_ids", "exon/CDS lines without transcript_id", no_tx)
    groups: dict[str, dict] = {}
    for r in df.itertuples():
        if r.type not in ("exon", "CDS", "stop_codon", "start_codon"):
            continue
        tid = r.attributes.get("transcript_id")
        if not tid:
            continue
        g = groups.setdefault(tid, {"exon": [], "CDS": [], "stop_codon": [], "start_codon": [], "attributes": r.attributes,
                                    "seqid": r.seqid, "strand": r.strand})
        g[r.type].append(r)
    txs, stop_added, no_stop = [], 0, 0
    for tid, g in groups.items():
        a = g["attributes"]
        tx = Transcript(id=tid, seqid=g["seqid"], strand=g["strand"], gene_id=a.get("gene_id", ""),
                        gene_name=a.get("gene_name", ""),
                        biotype=a.get("transcript_biotype") or a.get("gene_biotype") or a.get("transcript_type")
                        or a.get("gene_type", ""), protein_id=a.get("protein_id", ""))
        tx.exons = _order([Segment(r.seqid, r.start, r.end, r.strand) for r in g["exon"]])
        cds = [Segment(r.seqid, r.start, r.end, r.strand, r.phase) for r in g["CDS"]]
        stops = [Segment(r.seqid, r.start, r.end, r.strand, r.phase, stop_only=True) for r in g["stop_codon"]]
        if cds or stops:
            tx.cds = _order(_merge_stop(cds + stops))
            if stops:
                stop_added += 1
            elif cds:
                no_stop += 1
            first = _order(cds)[0] if cds else None
            if first is not None and first.phase:
                tx.codon_start = first.phase + 1
            tx.cds[0].phase = tx.codon_start - 1
            _check_phases_gtf(tx, cds)
        txs.append(tx)
    ann = Annotation(df, txs, "gtf", str(path), seqs, issues, regions)
    ann.issues.append(("info", "gtf_stop", "GTF CDS lines exclude the stop codon; stop_codon features were "
                       "joined to the CDS", stop_added, ""))
    if no_stop:
        ann.issues.append(("info", "gtf_no_stop_feature", "coding transcripts with no stop_codon feature "
                           "(incomplete 3' end, or the stop codon was left out)", no_stop, ""))
    return ann


def _check_phases_gtf(tx: Transcript, cds: list[Segment]):
    segs = _order(cds)
    if len(segs) < 2 or any(s.phase is None for s in segs):
        return
    expect, done = segs[0].phase, 0
    for s in segs:
        if s.phase != expect:
            tx.phase_conflicts += 1
        done += s.length
        expect = (3 - ((done - segs[0].phase) % 3)) % 3


# ------------------------------------------------------------------------------------------- BED / genePred

def _blocks_to_tx(tid, chrom, strand, tx_start0, tx_end, cds_start0, cds_end, exon_starts0, exon_ends,
                  name2="") -> Transcript:
    tx = Transcript(id=tid, seqid=chrom, strand=strand if strand in "+-" else "+", gene_id=name2 or tid,
                    gene_name=name2)
    ex = [Segment(chrom, s + 1, e, tx.strand) for s, e in zip(exon_starts0, exon_ends)]
    tx.exons = _order(ex)
    if cds_end > cds_start0:
        cds = []
        for s in ex:
            a, b = max(s.start, cds_start0 + 1), min(s.end, cds_end)
            if a <= b:
                cds.append(Segment(chrom, a, b, tx.strand))
        tx.cds = _order(cds)
        if tx.cds:
            tx.cds[0].phase = 0
    return tx


def _ints(text: str) -> list[int]:
    return [int(x) for x in text.strip(",").split(",") if x != ""]


def read_bed(path) -> Annotation:
    rows, txs, issues, bad = [], [], [], []
    with open_text(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c = line.rstrip("\n").split("\t")
            try:
                s0, e = int(c[1]), int(c[2])
            except (ValueError, IndexError):
                bad.append(n)
                continue
            if s0 < 0 or e < s0:
                bad.append(f"line {n}: {c[0]}:{s0}-{e}")
                continue
            name = c[3] if len(c) > 3 and c[3] else f"{c[0]}:{s0 + 1}-{e}"
            strand = c[5] if len(c) > 5 and c[5] in "+-" else "+"
            if len(c) >= 12:
                sizes, starts = _ints(c[10]), _ints(c[11])
                ex_s = [s0 + x for x in starts]
                ex_e = [a + b for a, b in zip(ex_s, sizes)]
                ts, te = int(c[6]), int(c[7])
            else:
                ex_s, ex_e, ts, te = [s0], [e], s0, s0
            tx = _blocks_to_tx(name, c[0], strand, s0, e, ts, te, ex_s, ex_e)
            txs.append(tx)
            rows.append((c[0], "bed", "region" if len(c) < 12 else "transcript", s0 + 1, e,
                         c[4] if len(c) > 4 else ".", strand if len(c) > 5 else ".", None, {"Name": name}))
    _issue(issues, "error", "bed_coordinates", "BED lines with unreadable or negative coordinates", bad)
    issues.append(("info", "bed_zero_based", "BED starts are 0-based; converted to 1-based", len(rows), ""))
    return Annotation(pd.DataFrame(rows, columns=COLUMNS), txs, "bed", str(path), {}, issues)


def read_genepred(path) -> Annotation:
    with open_text(path) as fh:
        lines = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip() and not ln.startswith("#")]
    off = genepred_offset(lines[:50])
    if off is None:
        raise ValueError(f"{Path(path).name}: not a genePred/refFlat table")
    # refFlat: geneName first; UCSC table dump: numeric bin first, name2 in column 12
    refflat = off == 1 and not lines[0][0].isdigit()
    txs, rows = [], []
    for c in lines:
        name, chrom, strand = c[off], c[off + 1], c[off + 2]
        ts, te, cs, ce = (int(c[off + k]) for k in (3, 4, 5, 6))
        starts, ends = _ints(c[off + 8]), _ints(c[off + 9])
        name2 = c[0] if refflat else (c[off + 11] if len(c) > off + 11 else "")
        tx = _blocks_to_tx(name, chrom, strand, ts, te, cs, ce, starts, ends, name2)
        txs.append(tx)
        rows.append((chrom, "genePred", "transcript", ts + 1, te, ".", strand, None,
                     {"transcript_id": name, "gene_name": name2}))
    issues = [("info", "genepred_zero_based", "genePred starts are 0-based; converted to 1-based", len(rows), "")]
    return Annotation(pd.DataFrame(rows, columns=COLUMNS), txs, "genepred", str(path), {}, issues)


# ----------------------------------------------------------------------------------------------- GenBank

def read_genbank(path) -> Annotation:
    from Bio import SeqIO
    from Bio.SeqFeature import BeforePosition, AfterPosition
    rows, txs, seqs, issues = [], [], {}, []
    no_trans, partial, pseudo = [], [], []
    with open_text(path) as fh:
        records = list(SeqIO.parse(fh, "genbank"))
    for rec in records:
        sid = rec.id if rec.id and rec.id != "<unknown id>" else rec.name
        seqs[sid] = str(rec.seq)
        genes_by_tag = {}
        for f in rec.features:
            q = {k: ",".join(v) for k, v in f.qualifiers.items()}
            parts = list(f.location.parts)
            for i, p in enumerate(parts):
                strand = "+" if p.strand in (1, None) else "-"
                a = dict(q)
                if len(parts) > 1:
                    a["part"] = f"{i + 1}/{len(parts)}"
                rows.append((sid, "GenBank", f.type, int(p.start) + 1, int(p.end), ".", strand, None, a))
            if f.type == "gene":
                key = q.get("locus_tag") or q.get("gene")
                if key:
                    genes_by_tag.setdefault(key, q)
        counters: dict[str, int] = {}
        for f in rec.features:
            if f.type not in ("CDS", "tRNA", "rRNA", "ncRNA", "tmRNA", "misc_RNA", "mRNA"):
                continue
            q = {k: ",".join(v) for k, v in f.qualifiers.items()}
            if f.type == "mRNA" and any(g.type == "CDS" for g in rec.features):
                continue
            base = q.get("protein_id") or q.get("locus_tag") or q.get("gene") or f"{f.type}_{len(txs) + 1}"
            counters[base] = counters.get(base, 0) + 1
            tid = base if counters[base] == 1 else f"{base}.{counters[base]}"
            segs = [Segment(sid, int(p.start) + 1, int(p.end), "+" if p.strand in (1, None) else "-")
                    for p in f.location.parts]
            tx = Transcript(id=tid, seqid=sid, strand=segs[0].strand,
                            gene_id=q.get("locus_tag") or q.get("gene") or tid, gene_name=q.get("gene", ""),
                            biotype="protein_coding" if f.type == "CDS" else f.type, product=q.get("product", ""),
                            protein_id=q.get("protein_id", ""), pseudo="pseudo" in q or "pseudogene" in q,
                            exception=q.get("exception", "") or q.get("ribosomal_slippage", ""))
            if f.type == "CDS":
                tx.cds = segs
                tx.exons = [Segment(s.seqid, s.start, s.end, s.strand) for s in segs]
                tx.codon_start = int(q.get("codon_start", "1"))
                tx.transl_table = int(q["transl_table"]) if "transl_table" in q else None
                tx.ref_translation = q.get("translation", "")
                tx.cds[0].phase = tx.codon_start - 1
                if not tx.ref_translation and not tx.pseudo:
                    no_trans.append(tid)
            else:
                tx.exons = segs
            first, last = f.location.parts[0], f.location.parts[-1]
            fs = first.end if first.strand == -1 else first.start
            le = last.start if last.strand == -1 else last.end
            tx.partial5 = isinstance(fs, (BeforePosition, AfterPosition))
            tx.partial3 = isinstance(le, (BeforePosition, AfterPosition))
            if tx.partial5 or tx.partial3:
                partial.append(tid)
            if tx.pseudo:
                pseudo.append(tid)
            tx.trans_spliced = _out_of_order(segs) or "trans-splicing" in tx.exception
            txs.append(tx)
    _issue(issues, "warning", "no_translation", "CDS without /translation", no_trans)
    _issue(issues, "info", "partial", "features with partial ends (< or >)", partial)
    _issue(issues, "info", "pseudo", "pseudogenes", pseudo)
    return Annotation(pd.DataFrame(rows, columns=COLUMNS), txs, "genbank", str(path), seqs, issues,
                      {k: (1, len(v)) for k, v in seqs.items()})


READERS = {"gff3": read_gff3, "gtf": read_gtf, "bed": read_bed, "genepred": read_genepred, "genbank": read_genbank}


def read_annotation(path, fmt: str | None = None) -> Annotation:
    fmt = fmt or sniff(path)
    if fmt not in READERS:
        raise ValueError(f"{Path(path).name}: format '{fmt}' is not an annotation (GFF3, GTF, BED, genePred, "
                         f"GenBank)")
    return READERS[fmt](path)


# ------------------------------------------------------------------------------------------------ renaming

def rename(ann: Annotation, mapping: dict[str, str]) -> Annotation:
    """Same annotation on other contig names; contigs without a mapping are dropped (and counted)."""
    keep = ann.features["seqid"].isin(mapping)
    df = ann.features[keep].copy()
    df["seqid"] = df["seqid"].map(mapping)
    txs = []
    for t in ann.transcripts:
        if t.seqid not in mapping or any(s.seqid not in mapping for s in t.cds + t.exons):
            continue
        t2 = Transcript(**{**t.__dict__, "seqid": mapping[t.seqid],
                           "exons": [Segment(mapping[s.seqid], s.start, s.end, s.strand, s.phase) for s in t.exons],
                           "cds": [Segment(mapping[s.seqid], s.start, s.end, s.strand, s.phase) for s in t.cds]})
        txs.append(t2)
    out = Annotation(df, txs, ann.fmt, ann.path, {mapping[k]: v for k, v in ann.seqs.items() if k in mapping},
                     list(ann.issues), {mapping[k]: v for k, v in ann.sequence_regions.items() if k in mapping})
    dropped = int((~keep).sum())
    if dropped:
        lost = sorted(set(ann.features.loc[~keep, "seqid"]))
        out.issues.append(("warning", "renamed_away", f"features on contigs with no match were dropped: "
                           f"{', '.join(lost[:5])}", dropped, lost[0]))
    return out


# ------------------------------------------------------------------------------------------------- writers

def _gff3_escape(v: str) -> str:
    return quote(str(v), safe=" /:().,|_-+'*!@#$^&[]{}<>?~`")


def _attr_text(a: dict) -> str:
    order = ["ID", "Name", "Parent"]
    keys = [k for k in order if k in a] + [k for k in a if k not in order]
    return ";".join(f"{_gff3_escape(k)}={_gff3_escape(a[k])}" for k in keys if a[k] not in (None, ""))


def to_gff3(ann: Annotation, lengths: dict[str, int] | None = None) -> str:
    """GFF3 built from the transcripts: gene > mRNA/transcript > exon + CDS (phases recomputed). A GFF3 input
    is written back line by line instead, so nothing it carries is lost."""
    lengths = lengths or {k: v[1] for k, v in ann.sequence_regions.items()} or {k: len(v) for k, v in ann.seqs.items()}
    out = ["##gff-version 3"]
    used = list(dict.fromkeys(ann.features["seqid"])) if len(ann.features) else []
    for sid in used:
        if sid in lengths:
            out.append(f"##sequence-region {sid} 1 {lengths[sid]}")
    if ann.fmt == "gff3":
        for r in ann.features.itertuples():
            out.append("\t".join([r.seqid, r.source, r.type, str(r.start), str(r.end), str(r.score), r.strand,
                                  "." if r.phase is None or pd.isna(r.phase) else str(int(r.phase)),
                                  _attr_text(r.attributes)]))
        return "\n".join(out) + "\n"
    src = {"gtf": "GTF", "bed": "BED", "genepred": "genePred", "genbank": "GenBank"}.get(ann.fmt, ann.fmt)
    genes: dict[str, list] = {}
    for t in ann.transcripts:
        genes.setdefault(t.gene_id or t.id, []).append(t)
    lines = []
    for gid, txs in genes.items():
        t0 = txs[0]
        if any(s.seqid != t0.seqid for t in txs for s in t.exons + t.cds):
            g_start, g_end = min(t.start for t in txs if t.seqid == t0.seqid), max(t.end for t in txs if t.seqid == t0.seqid)
        else:
            g_start, g_end = min(t.start for t in txs), max(t.end for t in txs)
        gtype = "pseudogene" if all(t.pseudo for t in txs) else "gene"
        ga = {"ID": f"gene:{gid}", "Name": t0.gene_name, "biotype": t0.biotype}
        lines.append((t0.seqid, g_start, 0, [t0.seqid, src, gtype, str(g_start), str(g_end), ".",
                                             t0.strand if len({t.strand for t in txs}) == 1 else ".", ".",
                                             _attr_text(ga)]))
        for t in txs:
            ttype = "mRNA" if t.coding else (t.biotype if t.biotype in ("tRNA", "rRNA", "ncRNA", "tmRNA") else "transcript")
            ta = {"ID": f"transcript:{t.id}", "Parent": f"gene:{gid}", "biotype": t.biotype, "product": t.product}
            if t.trans_spliced:
                ta["exception"] = "trans-splicing"
            lines.append((t.seqid, t.start, 1, [t.seqid, src, ttype, str(t.start), str(t.end), ".",
                                                t.strand if len({s.strand for s in t.exons + t.cds}) == 1 else ".",
                                                ".", _attr_text(ta)]))
            for i, e in enumerate(t.exons):
                lines.append((e.seqid, e.start, 2, [e.seqid, src, "exon", str(e.start), str(e.end), ".", e.strand,
                                                    ".", _attr_text({"Parent": f"transcript:{t.id}"})]))
            phases = segment_phases(t.cds, t.codon_start)
            for i, (c, ph) in enumerate(zip(t.cds, phases)):
                ca = {"ID": f"cds:{t.id}", "Parent": f"transcript:{t.id}", "protein_id": t.protein_id}
                if t.transl_table:
                    ca["transl_table"] = str(t.transl_table)
                if t.trans_spliced or len(t.cds) > 1 and t.cds != _order(t.cds):
                    ca["part"] = f"{i + 1}/{len(t.cds)}"
                lines.append((c.seqid, c.start, 3, [c.seqid, src, "CDS", str(c.start), str(c.end), ".", c.strand,
                                                    str(ph), _attr_text(ca)]))
    order = {s: i for i, s in enumerate(used)}
    lines.sort(key=lambda x: (order.get(x[0], 1e9), x[1], x[2]))
    return "\n".join(out + ["\t".join(x[3]) for x in lines]) + "\n"


def to_gtf(ann: Annotation) -> str:
    """GTF 2.2: exon, CDS without the stop codon, start_codon, stop_codon; gene_id and transcript_id on every line."""
    out = []
    for t in ann.transcripts:
        base = f'gene_id "{t.gene_id or t.id}"; transcript_id "{t.id}";'
        if t.gene_name:
            base += f' gene_name "{t.gene_name}";'
        if t.biotype:
            base += f' transcript_biotype "{t.biotype}";'
        for i, e in enumerate(t.exons, 1):
            out.append((e.seqid, e.start, [e.seqid, "BioDataForge", "exon", str(e.start), str(e.end), ".", e.strand,
                                           ".", base + f' exon_number "{i}";']))
        if not t.cds:
            continue
        cds = [Segment(s.seqid, s.start, s.end, s.strand) for s in t.cds]
        stop: list[Segment] = []
        if not t.partial3:
            need = 3
            while need and cds:            # peel the last three coding bases off as the stop codon
                last = cds[-1]
                take = min(need, last.length)
                if last.strand == "+":
                    stop.insert(0, Segment(last.seqid, last.end - take + 1, last.end, "+"))
                    last.end -= take
                else:
                    stop.insert(0, Segment(last.seqid, last.start, last.start + take - 1, "-"))
                    last.start += take
                need -= take
                if last.length <= 0:
                    cds.pop()
        phases = segment_phases(cds, t.codon_start)
        for c, ph in zip(cds, phases):
            out.append((c.seqid, c.start, [c.seqid, "BioDataForge", "CDS", str(c.start), str(c.end), ".", c.strand,
                                           str(ph), base]))
        if not t.partial5 and t.codon_start == 1 and t.cds:
            f = t.cds[0]
            s, e = (f.start, min(f.start + 2, f.end)) if f.strand == "+" else (max(f.end - 2, f.start), f.end)
            out.append((f.seqid, s, [f.seqid, "BioDataForge", "start_codon", str(s), str(e), ".", f.strand, "0", base]))
        for s in stop:
            out.append((s.seqid, s.start, [s.seqid, "BioDataForge", "stop_codon", str(s.start), str(s.end), ".",
                                           s.strand, "0", base]))
    return "".join("\t".join(x[2]) + "\n" for x in out)


def to_bed12(ann: Annotation) -> str:
    out = []
    for t in ann.transcripts:
        if len({s.seqid for s in t.exons}) > 1 or len({s.strand for s in t.exons}) > 1:
            continue                     # BED12 cannot hold trans-spliced transcripts
        ex = sorted(t.exons or t.cds, key=lambda s: s.start)
        s0, e = ex[0].start - 1, max(x.end for x in ex)
        if t.cds:
            ts, te = min(c.start for c in t.cds) - 1, max(c.end for c in t.cds)
        else:
            ts = te = s0
        sizes = ",".join(str(x.length) for x in ex) + ","
        starts = ",".join(str(x.start - 1 - s0) for x in ex) + ","
        out.append("\t".join([t.seqid, str(s0), str(e), t.id, "0", t.strand, str(ts), str(te), "0", str(len(ex)),
                              sizes, starts]) + "\n")
    return "".join(out)


def transcript_table(ann: Annotation) -> pd.DataFrame:
    rows = []
    for t in ann.transcripts:
        rows.append({"transcript_id": t.id, "gene_id": t.gene_id, "gene_name": t.gene_name, "seqid": t.seqid,
                     "start": t.start, "end": t.end, "strand": t.strand, "biotype": t.biotype,
                     "exons": len(t.exons), "cds_segments": len(t.cds), "cds_length": t.cds_length,
                     "product": t.product, "protein_id": t.protein_id, "transl_table": t.transl_table,
                     "trans_spliced": t.trans_spliced, "pseudo": t.pseudo})
    return pd.DataFrame(rows)
