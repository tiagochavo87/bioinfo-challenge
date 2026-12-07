"""CDS extraction and translation with the right genetic code, and the checks that tell a broken annotation
(or an annotation on the wrong assembly) from a sound one."""
from __future__ import annotations

from functools import lru_cache

import pandas as pd

from .contigs import name_key
from .features import Transcript
from .seqs import Genome

_COMP = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


@lru_cache(maxsize=None)
def code(table_id: int) -> tuple[dict, frozenset, frozenset]:
    """(codon -> amino acid, stop codons, start codons) of an NCBI genetic code."""
    from Bio.Data.CodonTable import unambiguous_dna_by_id
    t = unambiguous_dna_by_id[table_id]
    fwd = dict(t.forward_table)
    for c in t.stop_codons:
        fwd[c] = "*"
    return fwd, frozenset(t.stop_codons), frozenset(t.start_codons)


def translate(nt: str, table_id: int = 1, first_is_start: bool = False) -> str:
    """Codon by codon; a codon with N or another ambiguity code gives X; a start codon first gives M
    (as NCBI does for GTG/TTG starts) when first_is_start."""
    fwd, _, starts = code(table_id)
    nt = nt.upper()
    aa = [fwd.get(nt[i:i + 3], "X") for i in range(0, len(nt) - len(nt) % 3, 3)]
    if first_is_start and aa and nt[:3] in starts:
        aa[0] = "M"
    return "".join(aa)


def cds_sequence(tx: Transcript, genome: Genome) -> str | None:
    """Coding sequence in transcription order, first codon_start-1 bases removed; None if a segment is missing."""
    parts = []
    for s in tx.cds:
        seq = genome.fetch(s.seqid, s.start, s.end)
        if seq is None:
            return None
        parts.append(seq if s.strand != "-" else revcomp(seq))
    return "".join(parts)[tx.codon_start - 1:]


def pick_code(tx: Transcript, default: int, mito: int | None, plastid: int | None = None,
              per_contig: dict | None = None) -> int:
    if tx.transl_table:
        return tx.transl_table
    if per_contig and tx.seqid in per_contig:
        return per_contig[tx.seqid]
    k = name_key(tx.seqid)
    if mito and k == "mt":
        return mito
    if plastid and k in ("pt", "chloroplast", "plastid", "chrc", "c"):
        return plastid
    return default


STATUS_ORDER = ["ok", "no start codon", "no stop codon", "internal stop", "length not a multiple of 3",
                "sequence missing"]


def check_cds(tx: Transcript, genome: Genome, table_id: int) -> dict:
    nt = cds_sequence(tx, genome)
    row = {"transcript_id": tx.id, "gene_id": tx.gene_id, "gene_name": tx.gene_name, "seqid": tx.seqid,
           "strand": tx.strand, "start": tx.start, "end": tx.end, "segments": len(tx.cds), "transl_table": table_id,
           "cds_nt": None, "start_codon": "", "stop_codon": "", "internal_stops": None, "first_internal_stop": None,
           "protein_length": None, "status": "sequence missing", "flags": _flags(tx), "protein": ""}
    if nt is None:
        return row
    _, stops, starts = code(table_id)
    usable = len(nt) - len(nt) % 3
    aa = translate(nt[:usable], table_id, first_is_start=not tx.partial5 and tx.codon_start == 1)
    has_stop = usable >= 3 and nt[usable - 3:usable] in stops and len(nt) % 3 == 0
    body = aa[:-1] if has_stop else aa
    internal = [i + 1 for i, a in enumerate(body) if a == "*"]
    row.update({"cds_nt": len(nt), "start_codon": nt[:3], "stop_codon": nt[usable - 3:usable] if usable >= 3 else "",
                "internal_stops": len(internal), "first_internal_stop": internal[0] if internal else None,
                "protein_length": len(body), "protein": body})
    if internal:
        status = "internal stop"
    elif len(nt) % 3 and not tx.partial3:
        status = "length not a multiple of 3"
    elif not has_stop and not tx.partial3:
        status = "no stop codon"
    elif nt[:3] not in starts and not tx.partial5 and tx.codon_start == 1:
        status = "no start codon"
    else:
        status = "ok"
    row["status"] = status
    return row


def _flags(tx: Transcript) -> str:
    f = []
    if tx.partial5:
        f.append("5'partial")
    if tx.partial3:
        f.append("3'partial")
    if tx.pseudo:
        f.append("pseudo")
    if tx.trans_spliced:
        f.append("trans-spliced")
    if tx.codon_start != 1:
        f.append(f"codon_start={tx.codon_start}")
    if tx.phase_conflicts:
        f.append(f"phase_conflicts={tx.phase_conflicts}")
    if tx.exception:
        f.append(f"exception={tx.exception}")
    return ";".join(f)


def compare_protein(ours: str, ref: str) -> dict:
    ours, ref = ours.rstrip("*"), ref.rstrip("*")
    if not ref:
        return {"reference": "none", "mismatches": None, "detail": ""}
    if ours == ref:
        return {"reference": "identical", "mismatches": 0, "detail": ""}
    diffs = [(i + 1, a, b) for i, (a, b) in enumerate(zip(ours, ref)) if a != b]
    detail = ", ".join(f"{b}{i}{a}" for i, a, b in diffs[:8])     # reference residue, position, ours
    if len(ours) != len(ref):
        detail = (detail + ", " if detail else "") + f"length {len(ours)} vs {len(ref)}"
    return {"reference": "differs", "mismatches": len(diffs) + abs(len(ours) - len(ref)), "detail": detail}


def check_all(txs, genome: Genome, default: int = 1, mito: int | None = None, plastid: int | None = None,
              per_contig: dict | None = None, reference: dict | None = None) -> pd.DataFrame:
    rows = []
    for t in txs:
        if not t.cds:
            continue
        r = check_cds(t, genome, pick_code(t, default, mito, plastid, per_contig))
        ref = t.ref_translation or (reference or {}).get(t.id) or (reference or {}).get(t.protein_id) \
            or (reference or {}).get(t.gene_id) or ""
        r.update(compare_protein(r["protein"], ref) if r["protein"] or ref else
                 {"reference": "none", "mismatches": None, "detail": ""})
        if ref and r["reference"] == "differs" and r["start_codon"] and r["protein"] and ref.rstrip("*")[1:] == \
                r["protein"][1:] and ref[0] == "M":
            r["detail"] = f"first residue only: {r['start_codon']} start read as M in the reference"
        rows.append(r)
    cols = ["transcript_id", "gene_id", "gene_name", "seqid", "strand", "start", "end", "segments", "transl_table",
            "cds_nt", "start_codon", "stop_codon", "internal_stops", "first_internal_stop", "protein_length",
            "status", "flags", "reference", "mismatches", "detail", "protein"]
    return pd.DataFrame(rows, columns=cols)
