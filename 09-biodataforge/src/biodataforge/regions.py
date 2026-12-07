"""Placing variants on genes: which gene, and whether the position is coding, UTR, intron, near the gene or
between genes. Intervals are 1-based inclusive throughout."""
from __future__ import annotations

import bisect

import pandas as pd

from .features import Transcript

RANK = {"CDS": 0, "UTR": 1, "exon (non-coding)": 2, "intron": 3, "upstream": 4, "downstream": 5, "intergenic": 6}


class GeneIndex:
    def __init__(self, transcripts: list[Transcript], flank: int = 2000):
        self.flank = flank
        self.by_contig: dict[str, list] = {}
        for t in transcripts:
            if not t.exons and not t.cds:
                continue
            if len({s.seqid for s in t.exons + t.cds}) > 1:
                continue
            self.by_contig.setdefault(t.seqid, []).append(t)
        self.starts, self.maxlen = {}, {}
        for c, txs in self.by_contig.items():
            txs.sort(key=lambda t: t.start)
            self.starts[c] = [t.start - flank for t in txs]
            self.maxlen[c] = max(t.end - t.start + 1 + 2 * flank for t in txs)

    def classify(self, chrom: str, pos: int, end: int | None = None) -> tuple[str, str, str]:
        """(region, gene_name, gene_id) of the most severe overlap for positions pos..end."""
        end = end or pos
        if chrom not in self.by_contig:
            return "intergenic", "", ""
        txs, starts = self.by_contig[chrom], self.starts[chrom]
        lo = bisect.bisect_left(starts, pos - self.maxlen[chrom])
        hi = bisect.bisect_right(starts, end)
        best = ("intergenic", "", "")
        for t in txs[lo:hi]:
            r = self._region(t, pos, end)
            if r and RANK[r] < RANK[best[0]]:
                best = (r, t.gene_name or t.gene_id, t.gene_id)
        return best

    def _region(self, t: Transcript, pos: int, end: int) -> str | None:
        if end < t.start - self.flank or pos > t.end + self.flank:
            return None
        if end < t.start or pos > t.end:
            before = end < t.start
            return "upstream" if (before and t.strand == "+") or (not before and t.strand == "-") else "downstream"
        if any(s.start <= end and pos <= s.end for s in t.cds):
            return "CDS"
        if any(s.start <= end and pos <= s.end for s in t.exons):
            return "UTR" if t.cds else "exon (non-coding)"
        return "intron"


def annotate(df: pd.DataFrame, index: GeneIndex) -> pd.DataFrame:
    """Adds region, gene and gene_id columns to a tidy variant table (chrom, pos, ref)."""
    out = [index.classify(c, p, p + max(len(r), 1) - 1) for c, p, r in zip(df["chrom"], df["pos"], df["ref"])]
    df = df.copy()
    df["region"] = [o[0] for o in out]
    df["gene"] = [o[1] for o in out]
    df["gene_id"] = [o[2] for o in out]
    return df
