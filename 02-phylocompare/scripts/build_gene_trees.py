"""Build one neighbor-joining tree per mitochondrial gene from the Pythonidae alignment.

Rawlings et al. (2008) sequenced four mtDNA fragments; the alignment in data/pythonidae_mtdna.fasta
concatenates them in this order (positions from the DendroPy NEXUS header):
    CR (control region) 1-732 · CYTB 733-1846 · 12S 1847-2218 · 16S 2219-2716
Distances: Jukes–Cantor corrected p-distance with pairwise deletion of gaps and missing data.
Trees: Biopython's neighbor-joining (Bio.Phylo.TreeConstruction). Run from 02-phylocompare/:
    python scripts/build_gene_trees.py
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from Bio import Phylo, SeqIO
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

GENES = {"CR": (1, 732), "CYTB": (733, 1846), "12S": (1847, 2218), "16S": (2219, 2716), "concatenated": (1, 2716)}
CODE = {b: i for i, b in enumerate("ACGT")}


def jc_distances(seqs: np.ndarray) -> np.ndarray:
    """Pairwise JC69 distances; seqs is an (n, L) int array with -1 for gap/missing/ambiguous."""
    n = seqs.shape[0]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            ok = (seqs[i] >= 0) & (seqs[j] >= 0)
            sites = ok.sum()
            p = (seqs[i][ok] != seqs[j][ok]).sum() / sites if sites else 0.75
            p = min(p, 0.7499)
            D[i, j] = D[j, i] = -0.75 * math.log(1 - 4 * p / 3)
    return D


def main(alignment="data/pythonidae_mtdna.fasta", outdir="data/gene_trees") -> None:
    recs = list(SeqIO.parse(alignment, "fasta"))
    names = ["_".join(r.description.split()) for r in recs]
    full = np.array([[CODE.get(c, -1) for c in str(r.seq).upper()] for r in recs])
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    for gene, (start, end) in GENES.items():
        block = full[:, start - 1:end]
        D = jc_distances(block)
        dm = DistanceMatrix(names, [[float(x) for x in D[i, :i + 1]] for i in range(len(names))])
        tree = DistanceTreeConstructor().nj(dm)
        for c in tree.get_nonterminals():
            c.name = None  # drop Biopython's "Inner1" labels
        with open(out / f"{gene}_nj.nwk", "w", encoding="utf-8") as fh:
            Phylo.write(tree, fh, "newick")
        informative = int(((block >= 0).sum(axis=0) > 0).sum())
        print(f"{gene:13s} {end - start + 1:5d} sites ({informative} with data) -> {out / f'{gene}_nj.nwk'}")


if __name__ == "__main__":
    main(*sys.argv[1:])
