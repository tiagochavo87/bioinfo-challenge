"""Gene annotations -> one transcription start site (TSS) per gene, and promoter extraction.

Accepted annotation formats (plain or gzip):
  * UCSC genePred / refGene / refFlat tables (with or without the leading `bin` column),
  * GTF / GFF3 (transcript or mRNA lines),
  * BED6 (name and strand; the TSS is chromStart on + and chromEnd-1 on -).
Coordinates in the returned table are 0-based; `tss` is the first transcribed base.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from .seqio import Record, _open_text, encode, iter_fasta

MAIN_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def _rows(path):
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            yield line.rstrip("\r\n").split("\t")


def read_tss(path: str | Path) -> pd.DataFrame:
    rows = list(_rows(path))
    if not rows:
        raise ValueError(f"{path}: no annotation lines")
    r0 = rows[0]
    if len(r0) >= 9 and r0[2] in {"gene", "transcript", "mRNA", "exon", "CDS"} or (len(r0) == 9 and r0[6] in "+-."):
        return _from_gtf(rows)
    if len(r0) >= 10 and r0[3] in "+-" and r0[4].isdigit():          # genePred with bin, or refFlat
        if r0[0].isdigit():
            return _from_genepred(rows, off=1, name2=12)
        return _from_genepred(rows, off=1, name2=None, refflat=True)
    if len(r0) >= 10 and r0[2] in "+-" and r0[3].isdigit():          # genePred without bin
        return _from_genepred(rows, off=0, name2=11 if len(r0) > 11 else None)
    if len(r0) >= 6 and r0[5] in "+-" and r0[1].isdigit():
        return _from_bed(rows)
    raise ValueError(f"{path}: unrecognised annotation format")


def _from_genepred(rows, off, name2, refflat=False):
    out = []
    for r in rows:
        if refflat:
            gene, tx, chrom, strand, s, e = r[0], r[1], r[2], r[3], int(r[4]), int(r[5])
            cds_s, cds_e = int(r[6]), int(r[7])
        else:
            tx, chrom, strand, s, e = r[off], r[off + 1], r[off + 2], int(r[off + 3]), int(r[off + 4])
            cds_s, cds_e = int(r[off + 5]), int(r[off + 6])
            gene = r[name2] if name2 is not None and len(r) > name2 else tx
        out.append((gene, tx, chrom, strand, s if strand == "+" else e - 1, s, e, cds_e > cds_s))
    return _frame(out)


_ATTR = re.compile(r'(\w+)[ =]"?([^";]+)"?')


def _from_gtf(rows):
    out = []
    for r in rows:
        if len(r) < 9 or r[2] not in {"transcript", "mRNA"}:
            continue
        a = dict(_ATTR.findall(r[8]))
        s, e = int(r[3]) - 1, int(r[4])
        gene = a.get("gene_name") or a.get("gene") or a.get("gene_id") or a.get("Name", "?")
        tx = a.get("transcript_id") or a.get("ID", gene)
        btype = a.get("transcript_type") or a.get("transcript_biotype") or a.get("gene_type") or ""
        coding = btype == "protein_coding" or tx.startswith(("NM_", "ENST")) and btype in ("", "protein_coding")
        out.append((gene, tx, r[0], r[6], s if r[6] == "+" else e - 1, s, e, coding))
    if not out:
        raise ValueError("GTF/GFF has no transcript or mRNA lines")
    return _frame(out)


def _from_bed(rows):
    out = []
    for r in rows:
        s, e = int(r[1]), int(r[2])
        out.append((r[3], r[3], r[0], r[5], s if r[5] == "+" else e - 1, s, e, True))
    return _frame(out)


def _frame(out):
    df = pd.DataFrame(out, columns=["gene", "transcript", "chrom", "strand", "tss", "tx_start", "tx_end", "coding"])
    return df[df.strand.isin(["+", "-"])].reset_index(drop=True)


def _acc_key(tx: str):
    m = re.match(r"([A-Z]+_?)(\d+)", tx)
    return (m.group(1), int(m.group(2))) if m else (tx, 0)


def one_tss_per_gene(df: pd.DataFrame, coding_only: bool = True, chroms: list[str] | None = None,
                     prefix: str | None = None) -> pd.DataFrame:
    """Keep one TSS per gene: the transcript with the lowest accession number (for RefSeq this is
    usually the first-described, reference isoform), on the main chromosomes."""
    d = df.copy()
    if chroms is not None:
        d = d[d.chrom.isin(chroms)]
    if coding_only:
        d = d[d.coding]
    if prefix:
        d = d[d.transcript.str.startswith(prefix)]
    d = d.assign(_k=[_acc_key(t) for t in d.transcript])
    d = d.sort_values(["gene", "_k", "chrom", "tss"]).drop_duplicates("gene").drop(columns="_k")
    d = d.drop_duplicates(["chrom", "strand", "tss"])        # bidirectional duplicates of the same TSS
    order = {c: i for i, c in enumerate(MAIN_CHROMS)}
    d = d.assign(_o=d.chrom.map(lambda c: order.get(c, 999))).sort_values(["_o", "tss"]).drop(columns="_o")
    return d.reset_index(drop=True)


def _genome_iter(genome: str | Path, wanted: set[str]):
    """Yield (chrom, sequence) from a FASTA file or a directory of per-chromosome FASTA files."""
    g = Path(genome)
    if g.is_dir():
        for c in sorted(wanted):
            for name in (f"{c}.fa", f"{c}.fa.gz", f"{c}.fasta", f"{c}.fasta.gz"):
                if (g / name).exists():
                    for rec in iter_fasta(g / name):
                        if rec.id == c:
                            yield c, rec.seq
                    break
    else:
        for rec in iter_fasta(g):
            if rec.id in wanted:
                yield rec.id, rec.seq


def revcomp(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))


def extract_promoters(tss: pd.DataFrame, genome: str | Path, upstream: int = 1000, downstream: int = 500,
                      log=print, keep_case: bool = True) -> list[Record]:
    """Cut [TSS-upstream, TSS+downstream) on the gene's strand. The TSS is at index `upstream`.
    Soft-masking (lower-case repeats) is kept unless keep_case is False."""
    recs = {}
    wanted = set(tss.chrom)
    for chrom, seq in _genome_iter(genome, wanted):
        sub = tss[tss.chrom == chrom]
        n = len(seq)
        for r in sub.itertuples():
            if r.strand == "+":
                a, b = r.tss - upstream, r.tss + downstream
            else:
                a, b = r.tss - downstream + 1, r.tss + upstream + 1
            if a < 0 or b > n:
                continue
            s = seq[a:b] if keep_case else seq[a:b].upper()
            if r.strand == "-":
                s = revcomp(s)
            recs[r.Index] = Record(r.gene, s, f"tss={upstream} {r.transcript} {chrom}:{a + 1}-{b}({r.strand})")
        log(f"  {chrom}: {len(sub):,} promoters")
    return [recs[i] for i in tss.index if i in recs]


def n_fraction(seq: str) -> float:
    c = encode(seq)
    return float(np.mean(c == 4)) if len(c) else 1.0
