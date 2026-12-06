#!/usr/bin/env python3
"""Gera um 'rascunho de montagem' SINTÉTICO a partir de um genoma real.

Fragmenta a sequência em contigs de tamanhos variados, insere gaps de N,
bases IUPAC ambíguas, trechos soft-masked e um contig curto, para demonstrar
os estados WARN/FAIL do GenoQC. Não é um dado biológico real: é um caso de teste.

Uso: python scripts/make_demo_draft.py data/NC_000932.gb examples/demo_draft.fasta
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
    if i == 2:   # scaffold com gaps de N (~0.7%)
        for start in (8000, 20000):
            s[start:start + 100] = "N" * 100
    if i == 4:   # contig com muitos N (~10%): FAIL
        s[5000:6800] = "N" * 1800
    if i == 5:   # bases ambíguas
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
