#!/usr/bin/env python3
"""Generate a SYNTHETIC 'draft assembly' from a real genome.

Splits the sequence into contigs of varying sizes and inserts N gaps,
IUPAC ambiguity codes, soft-masked stretches and a short contig, to demonstrate
GenoQC's WARN/FAIL states. This is not real biological data: it is a test case.

Usage: python scripts/make_demo_draft.py data/NC_000932.gb examples/demo_draft.fasta
"""
import random
import sys

from Bio import SeqIO

src, out = sys.argv[1], sys.argv[2]
fmt = "genbank" if src.endswith((".gb", ".gbk")) else "fasta"
seq = str(next(SeqIO.parse(src, fmt)).seq).upper()
rng = random.Random(42)
sizes = [52000, 31000, 24000, 18000, 12000, 9000, 5000, 2500, 400]
pos, contigs = 0, []
for i, size in enumerate(sizes, 1):
    s = list(seq[pos:pos + size])
    pos += size
    if i == 2:   # scaffold with N gaps (~0.7%)
        for start in (8000, 20000):
            s[start:start + 100] = "N" * 100
    if i == 4:   # contig with many Ns (~10%): FAIL
        s[5000:6800] = "N" * 1800
    if i == 5:   # ambiguous bases
        for k in rng.sample(range(len(s)), 6):
            s[k] = rng.choice("RYSWKM")
    if i == 6:   # soft-masking
        s[1000:3000] = [c.lower() for c in s[1000:3000]]
    contigs.append((f"contig_{i:02d}", "".join(s)))
with open(out, "w", encoding="utf-8", newline="\n") as fh:
    for cid, s in contigs:
        fh.write(f">{cid} synthetic draft derived from {src}\n")
        for j in range(0, len(s), 70):
            fh.write(s[j:j + 70] + "\n")
print(f"{len(contigs)} contigs -> {out}")
