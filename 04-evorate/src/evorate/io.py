"""Reading coding sequences and alignments, building codon alignments and codon-pair tables."""
from __future__ import annotations

import gzip
import hashlib
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

from .codon import GeneticCode

GAP, MISSING, STOP = -1, -2, -3


def open_text(path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------------ CDS from GenBank


@dataclass
class CDS:
    id: str              # protein_id when present, else locus_tag / gene
    gene: str
    product: str
    seq: str             # nucleotide sequence, terminal stop removed
    table: int
    note: str = ""


def read_cds(path, default_table: int = 11) -> list[CDS]:
    """Every CDS feature of a GenBank file, spliced (joins and trans-splicing handled by Biopython)."""
    out = []
    with open_text(path) as fh:
        for rec in SeqIO.parse(fh, "genbank"):
            for f in rec.features:
                if f.type != "CDS" or "pseudo" in f.qualifiers or "pseudogene" in f.qualifiers:
                    continue
                q = f.qualifiers
                pid = (q.get("protein_id") or q.get("locus_tag") or q.get("gene") or [f"cds_{len(out) + 1}"])[0]
                table = int(q.get("transl_table", [default_table])[0])
                seq = str(f.extract(rec.seq)).upper().replace("U", "T")
                note = ""
                if len(seq) % 3:
                    note = f"length {len(seq)} not a multiple of 3, trimmed"
                    seq = seq[: len(seq) - len(seq) % 3]
                out.append(CDS(pid, q.get("gene", [""])[0], q.get("product", [""])[0], seq, table, note))
    if not out:
        raise ValueError(f"{path}: no CDS features found (is it an annotated GenBank file?)")
    return out


def strip_stop(seq: str, gc: GeneticCode) -> str:
    return seq[:-3] if len(seq) >= 3 and seq[-3:] in gc.stops else seq


def translate(seq: str, gc: GeneticCode) -> str:
    return "".join(gc.translate(seq[i:i + 3]) for i in range(0, len(seq) - 2, 3))


# ------------------------------------------------------------------ codon alignment of two CDS


_ALIGNER = None


def _aligner() -> Align.PairwiseAligner:
    global _ALIGNER
    if _ALIGNER is None:
        a = Align.PairwiseAligner()
        a.mode = "global"
        a.substitution_matrix = substitution_matrices.load("BLOSUM62")
        a.open_gap_score, a.extend_gap_score = -10.0, -0.5
        for new, old, v in (("open_end_gap_score", "end_open_gap_score", -5.0),
                            ("extend_end_gap_score", "end_extend_gap_score", -0.5)):
            try:
                setattr(a, new, v)        # Biopython >= 1.85 names
            except AttributeError:
                setattr(a, old, v)
        _ALIGNER = a
    return _ALIGNER


def codon_align(nt1: str, nt2: str, gc: GeneticCode) -> tuple[str, str]:
    """Align the translations (BLOSUM62, global) and thread the codons back onto the protein alignment."""
    nt1, nt2 = strip_stop(nt1, gc), strip_stop(nt2, gc)
    p1 = translate(nt1, gc).replace("*", "X")
    p2 = translate(nt2, gc).replace("*", "X")
    aln = _aligner().align(p1, p2)[0]
    a1, a2 = [], []
    i = j = 0
    for c1, c2 in zip(aln[0], aln[1]):
        if c1 == "-":
            a1.append("---")
        else:
            a1.append(nt1[3 * i:3 * i + 3])
            i += 1
        if c2 == "-":
            a2.append("---")
        else:
            a2.append(nt2[3 * j:3 * j + 3])
            j += 1
    return "".join(a1), "".join(a2)


# ------------------------------------------------------------------ alignments


def read_alignment(path) -> tuple[list[str], list[str]]:
    """Read an aligned nucleotide file: FASTA, or PHYLIP / PAML (sequential, spaces inside sequences allowed)."""
    with open_text(path) as fh:
        text = fh.read()
    first = text.lstrip()[:1]
    if first == ">":
        names, seqs = [], []
        for rec in SeqIO.parse(_StringIO(text), "fasta"):
            names.append(rec.description.split()[0] if rec.description else rec.id)
            seqs.append(str(rec.seq).upper())
    else:
        names, seqs = _read_phylip(text, path)
    if len(seqs) < 2:
        raise ValueError(f"{path}: need at least two sequences, found {len(seqs)}")
    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        raise ValueError(f"{path}: sequences are not aligned (lengths {sorted(lengths)})")
    if len(seqs[0]) % 3:
        raise ValueError(f"{path}: alignment length {len(seqs[0])} is not a multiple of 3 (not a codon alignment)")
    return names, [s.replace("U", "T") for s in seqs]


def _StringIO(text):
    import io as _io
    return _io.StringIO(text)


def _read_phylip(text: str, path) -> tuple[list[str], list[str]]:
    lines = [ln for ln in text.splitlines() if ln.strip()]
    m = re.match(r"\s*(\d+)\s+(\d+)", lines[0])
    if not m:
        raise ValueError(f"{path}: not FASTA (no '>') and no PHYLIP header 'nseq length'")
    ns, ls = int(m.group(1)), int(m.group(2))
    names, seqs = [], []
    k = 1
    while len(names) < ns and k < len(lines):
        parts = lines[k].split()
        name, buf = parts[0], "".join(parts[1:])
        k += 1
        while len(buf) < ls and k < len(lines):
            buf += "".join(lines[k].split())
            k += 1
        names.append(name)
        seqs.append(buf.upper())
    # PAML dot notation: '.' means "same as the first sequence"
    ref = seqs[0]
    seqs = [s if i == 0 else "".join(r if c == "." else c for c, r in zip(s, ref)) for i, s in enumerate(seqs)]
    return names, seqs


def encode(seq: str, gc: GeneticCode) -> np.ndarray:
    """Codon indices; GAP for '---', MISSING for ambiguous or partial gaps, STOP for stop codons."""
    out = np.empty(len(seq) // 3, dtype=int)
    for k in range(len(out)):
        c = seq[3 * k:3 * k + 3]
        if c == "---":
            out[k] = GAP
        elif c in gc.index:
            out[k] = gc.index[c]
        elif c in gc.stops:
            out[k] = STOP
        else:
            out[k] = MISSING
    return out


def pair_table(x: np.ndarray, y: np.ndarray, n: int) -> np.ndarray:
    """F[i, j]: columns with sense codon i in x and j in y (pairwise deletion of everything else)."""
    ok = (x >= 0) & (y >= 0)
    F = np.zeros((n, n))
    np.add.at(F, (x[ok], y[ok]), 1)
    return F


def read_pairs(path) -> pd.DataFrame:
    """Ortholog pairs: OrthologFinder's orthologs.tsv (columns a, b, tie …) or any two-column TSV."""
    df = pd.read_csv(path, sep="\t", dtype=str, comment="#", encoding="utf-8")
    if not {"a", "b"} <= set(df.columns):
        df = df.rename(columns={df.columns[0]: "a", df.columns[1]: "b"})
    if "tie" not in df.columns:
        df["tie"] = "False"
    return df
