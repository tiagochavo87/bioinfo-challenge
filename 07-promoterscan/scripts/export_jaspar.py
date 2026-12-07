"""Write the JASPAR 2024 CORE vertebrate non-redundant matrices used by PromoterScan.

The committed file data/JASPAR2024_CORE_vertebrates_nr.jaspar was produced with this script from
the JASPAR 2024 SQLite release bundled in pyJASPAR (https://github.com/asntech/pyjaspar):

    pip install pyjaspar
    python scripts/export_jaspar.py

It holds the latest version of every CORE profile in the vertebrates taxonomic group, which is
the same set JASPAR distributes as JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt.
A second file lists, for each matrix, the TF class and family from JASPAR's annotation table.
"""
from __future__ import annotations

import csv
from pathlib import Path

from pyjaspar import jaspardb

HERE = Path(__file__).resolve().parents[1] / "data"


def main() -> None:
    db = jaspardb(release="JASPAR2024")
    motifs = db.fetch_motifs(collection="CORE", tax_group=["vertebrates"], all_versions=False)
    motifs = sorted(motifs, key=lambda m: m.matrix_id)
    with open(HERE / "JASPAR2024_CORE_vertebrates_nr.jaspar", "w", encoding="utf-8", newline="\n") as fh:
        for m in motifs:
            fh.write(f">{m.matrix_id}\t{m.name}\n")
            for b in "ACGT":
                fh.write(f"{b}  [" + " ".join(f"{int(v):6d}" for v in m.counts[b]) + " ]\n")
    with open(HERE / "JASPAR2024_CORE_vertebrates_nr.annotation.tsv", "w", encoding="utf-8", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["motif", "tf", "class", "family", "species", "data_type", "uniprot"])
        for m in motifs:
            w.writerow([m.matrix_id, m.name, "; ".join(m.tf_class or []), "; ".join(m.tf_family or []),
                        "; ".join(str(s) for s in (m.species or [])), m.data_type or "",
                        "; ".join(m.acc or [])])
    print(f"{len(motifs)} matrices written to {HERE}")


if __name__ == "__main__":
    main()
