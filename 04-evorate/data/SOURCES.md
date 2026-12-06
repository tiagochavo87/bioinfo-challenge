# Data sources

## 🌿 Chloroplast genomes (`chloroplast/`)

| File | What it is | Origin |
|---|---|---|
| `A_thaliana.gb` | *Arabidopsis thaliana* plastid genome, NCBI RefSeq **NC_000932.1** (85 CDS) | copy of `03-orthologfinder/data/chloroplast/A_thaliana.gb` |
| `N_tabacum.gb` | *Nicotiana tabacum* plastid genome, NCBI RefSeq **NC_001879.2** (98 CDS) | copy of `03-orthologfinder/data/chloroplast/N_tabacum.gb` |
| `A_thaliana__N_tabacum.orthologs.tsv` | the 97 Reciprocal Best Hit pairs found by OrthologFinder (tool 03), 100 % precision against gene names | `03-orthologfinder/examples/chloroplast_rbh/orthologs.tsv` |

Download and provenance details of the two GenBank files: [`03-orthologfinder/data/SOURCES.md`](../../03-orthologfinder/data/SOURCES.md).
EvoRate reads the nucleotide CDS (joins and the trans-spliced *rps12* are handled by Biopython) with genetic
code 11, taken from `/transl_table`.

## 🐚 Abalone sperm lysin (`lysin/lysin.fasta`)

25 *Haliotis* species, 135 codons of mature lysin, the protein the sperm uses to dissolve the egg envelope.
Published by Lee, Ota & Vacquier (1995, *Mol. Biol. Evol.* 12:231–238) and analysed for positive selection by
Yang, Swanson & Vacquier (2000, *Mol. Biol. Evol.* 17:1446–1455). The alignment is the one distributed with
PAML (`examples/lysin/lysin.nuc` in [abacus-gene/paml](https://github.com/abacus-gene/paml), commit
`4c7902f`), converted to FASTA with `scripts/paml_to_fasta.py`. Sequence names keep PAML's numbering.

## 🧪 Validation set (`validation/`)

| File | What it is |
|---|---|
| `abglobin.fasta` | α- and β-globin coding sequences of five mammals (human, goat-cow, rabbit, rat, marsupial), 285 codons: PAML's `examples/abglobin.nuc` converted with `scripts/paml_to_fasta.py` |
| `abglobin_paml.tsv` | dN, dS, ω (NG86) and the ML estimates (t, κ, ω, dN, dS, lnL) that PAML itself printed for these 10 pairs in `examples/YN00abglobin.result.txt` |

These numbers are the answer key for `tests/test_er_methods.py` and `scripts/validate.py`.
PAML is distributed under the GPL-3.0; only the sequence data and the printed results are used here, no PAML code.
