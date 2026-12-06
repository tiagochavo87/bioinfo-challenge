"""Leitura de sequências (FASTA/GenBank, opcionalmente .gz) via Biopython."""
from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

from Bio import SeqIO

_FORMAT_BY_SUFFIX = {
    ".fa": "fasta", ".fasta": "fasta", ".fna": "fasta", ".fas": "fasta",
    ".ffn": "fasta", ".frn": "fasta",
    ".gb": "genbank", ".gbk": "genbank", ".genbank": "genbank", ".gbff": "genbank",
}


@dataclass(frozen=True)
class SeqRecordLite:
    """Registro mínimo usado pelo GenoQC (id, descrição, sequência)."""
    id: str
    description: str
    seq: str
    topology: str = "linear"


def detect_format(path: str | Path) -> str:
    p = Path(path)
    suffixes = [s.lower() for s in p.suffixes]
    if suffixes and suffixes[-1] == ".gz":
        suffixes = suffixes[:-1]
    if not suffixes or suffixes[-1] not in _FORMAT_BY_SUFFIX:
        raise ValueError(
            f"Extensão não reconhecida em '{p.name}'. Use --format fasta|genbank."
        )
    return _FORMAT_BY_SUFFIX[suffixes[-1]]


def _open(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def read_sequences(path: str | Path, fmt: str | None = None) -> Iterator[SeqRecordLite]:
    """Itera sobre os registros do arquivo. Sequências são convertidas para str.

    Caixa (maiúscula/minúscula) é preservada para permitir medir soft-masking.
    """
    path = Path(path)
    fmt = fmt or detect_format(path)
    with _open(path) as handle:
        n = 0
        for rec in SeqIO.parse(handle, fmt):
            n += 1
            topology = rec.annotations.get("topology", "linear") if fmt == "genbank" else "linear"
            yield SeqRecordLite(
                id=rec.id,
                description=rec.description,
                seq=str(rec.seq),
                topology=topology,
            )
        if n == 0:
            raise ValueError(f"Nenhuma sequência encontrada em '{path}' (formato {fmt}).")
