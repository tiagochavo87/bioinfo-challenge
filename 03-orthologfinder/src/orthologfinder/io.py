"""Read proteomes (protein FASTA or annotated GenBank, optionally gzipped) into one table."""
from __future__ import annotations

import gzip
import hashlib
import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from Bio import SeqIO

GENBANK_EXT = {".gb", ".gbk", ".gbff", ".genbank"}
_ORG = re.compile(r"\s*\[[^\[\]]*\]\s*$")             # trailing "[Organism name]"
_TAG = re.compile(r"\[(\w+)=([^\]]*)\]")              # NCBI "[gene=psbA] [protein=...]" tags
_GN = re.compile(r"\bGN=(\S+)")                       # UniProt gene name


@dataclass
class Proteome:
    """One proteome: a name and a table with one row per protein (index = protein id)."""
    name: str
    path: Path
    table: pd.DataFrame    # columns: gene, product, length, order, start, seq
    sha256: str
    source_format: str

    def __len__(self) -> int:
        return len(self.table)

    @property
    def ids(self) -> list[str]:
        return list(self.table.index)


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def _base(path: Path) -> tuple[str, str]:
    """Return (stem without .gz and format suffix, format suffix)."""
    name = path.name[:-3] if path.name.endswith(".gz") else path.name
    stem, dot, ext = name.rpartition(".")
    return (stem, "." + ext.lower()) if dot else (name, "")


def default_name(path: str | Path) -> str:
    return _base(Path(path))[0]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def detect_format(path: Path) -> str:
    _, ext = _base(path)
    if ext in GENBANK_EXT:
        return "genbank"
    with _open_text(path) as fh:
        for line in fh:
            if line.strip():
                return "genbank" if line.startswith("LOCUS") else "fasta"
    return "fasta"


def parse_fasta_header(header: str) -> dict:
    """Split a FASTA header into id, gene and product.

    Handles plain ids, NCBI ``gi|123|gb|ACC.1|`` ids, UniProt ``sp|P12345|NAME_ORG`` ids,
    NCBI ``[gene=...] [protein=...]`` tags and UniProt ``GN=`` fields.
    """
    token, _, desc = header.strip().partition(" ")
    parts = [p for p in token.split("|") if p]
    if len(parts) >= 4 and parts[0] == "gi":
        pid = parts[3]
    elif len(parts) >= 2 and parts[0] in {"sp", "tr"}:
        pid = parts[1]
    elif len(parts) >= 2 and parts[0] in {"ref", "gb", "emb", "dbj", "lcl"}:
        pid = parts[1]
    else:
        pid = token.replace("|", "_")
    tags = dict(_TAG.findall(desc))
    gene = tags.get("gene", "")
    if not gene:
        m = _GN.search(desc)
        gene = m.group(1) if m else ""
    product = tags.get("protein", "")
    if not product:
        product = _TAG.sub("", desc)
        product = re.sub(r"\s(OS|OX|GN|PE|SV)=.*$", "", product)
        product = _ORG.sub("", product).strip()
    return {"id": pid, "gene": gene, "product": product}


def _rows_fasta(path: Path) -> list[dict]:
    rows = []
    with _open_text(path) as fh:
        for i, rec in enumerate(SeqIO.parse(fh, "fasta")):
            info = parse_fasta_header(rec.description)
            seq = str(rec.seq).rstrip("*").upper()
            rows.append({**info, "length": len(seq), "order": i, "start": float("nan"), "seq": seq})
    return rows


def _rows_genbank(path: Path) -> list[dict]:
    rows, i = [], 0
    with _open_text(path) as fh:
        for rec in SeqIO.parse(fh, "genbank"):
            for f in rec.features:
                if f.type != "CDS" or "translation" not in f.qualifiers or "pseudo" in f.qualifiers:
                    continue
                q = f.qualifiers
                pid = (q.get("protein_id") or q.get("locus_tag") or [f"{rec.id}_cds{i + 1}"])[0]
                seq = q["translation"][0].rstrip("*").upper()
                start = int(min(p.start for p in f.location.parts)) if f.location else float("nan")
                rows.append({"id": pid, "gene": q.get("gene", [""])[0], "product": q.get("product", [""])[0],
                             "length": len(seq), "order": i, "start": start, "seq": seq})
                i += 1
    return rows


def read_proteome(path: str | Path, name: str | None = None, fmt: str | None = None) -> Proteome:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    fmt = fmt or detect_format(path)
    rows = _rows_genbank(path) if fmt == "genbank" else _rows_fasta(path)
    rows = [r for r in rows if r["length"] > 0]
    if not rows:
        raise ValueError(f"{path}: no protein sequences found (GenBank files need CDS /translation)")
    df = pd.DataFrame(rows)
    # duplicated ids (e.g. two copies in an inverted repeat) get a suffix: id, id_2, id_3 ...
    dup = df.groupby("id").cumcount()
    df.loc[dup > 0, "id"] = df.loc[dup > 0, "id"] + "_" + (dup[dup > 0] + 1).astype(str)
    df = df.set_index("id")
    df["gene"] = df["gene"].fillna("")
    df["product"] = df["product"].fillna("")
    return Proteome(name or default_name(path), path, df, sha256(path), fmt)


def write_fasta(proteome: Proteome, path: Path, internal_ids: bool = True) -> dict[str, str]:
    """Write a clean FASTA for the search tool.

    With ``internal_ids`` the records are named ``p000001``… so that no search tool can mangle the
    identifiers; the returned dict maps internal id -> real id.
    """
    mapping = {}
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for k, (pid, seq) in enumerate(proteome.table["seq"].items(), start=1):
            sid = f"p{k:06d}" if internal_ids else pid
            mapping[sid] = pid
            fh.write(f">{sid}\n")
            for j in range(0, len(seq), 60):
                fh.write(seq[j:j + 60] + "\n")
    return mapping
