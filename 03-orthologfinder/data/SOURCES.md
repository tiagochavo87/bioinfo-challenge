# Data sources

All files can be downloaded again with `python scripts/fetch_data.py` (run from `03-orthologfinder/`).

## Chloroplast genomes (GenBank, CDS translations used as the proteomes)

| File | Organism | Accession | Proteins | Where the copy here came from |
|---|---|---|---:|---|
| `chloroplast/A_thaliana.gb` | *Arabidopsis thaliana* (thale cress) | NCBI RefSeq **NC_000932.1** | 85 | same file as `01-genoqc/data/NC_000932.gb` (NCBI efetch) |
| `chloroplast/N_tabacum.gb` | *Nicotiana tabacum* (tobacco) | NCBI RefSeq **NC_001879.2** | 98 | NCBI record as distributed in the [gbdraw](https://github.com/satoshikawato/gbdraw) tutorial data (commit `033a3aa`) |

`fetch_data.py` asks NCBI E-utilities first (`efetch … rettype=gbwithparts`) and falls back to these copies.
Both genomes carry a large **inverted repeat**, so several genes (*ndhB*, *rpl2*, *rpl23*, *rps7*, *rps12*, *ycf2*)
appear twice with identical protein sequences.

**Reference for validation:** the GenBank `/gene` names. Chloroplast genes have a stable, universal
nomenclature (*psbA*, *rbcL*, *atpB* …), so two proteins with the same gene name are orthologs. Unnamed tobacco
ORFs ("hypothetical protein") are left out of the reference.

## Mycoplasma proteomes (protein FASTA)

| File | Organism | Proteins |
|---|---|---:|
| `mycoplasma/M_agalactiae.faa.gz` | *Mycoplasma agalactiae* PG2 | 820 |
| `mycoplasma/M_gallisepticum.faa.gz` | *Mycoplasma gallisepticum* R(low) | 763 |
| `mycoplasma/M_genitalium.faa.gz` | *Mycoplasma genitalium* G37 | 476 |
| `mycoplasma/M_hyopneumoniae.faa.gz` | *Mycoplasma hyopneumoniae* J | 674 |

The four complete proteomes (NCBI GenBank protein records) distributed as the example data of
[OrthoFinder](https://github.com/davidemms/OrthoFinder/tree/43f9bc7273a33d2e7a4e8d1c55b5117ed7f08a42/ExampleData)
(Emms & Kelly, *Genome Biology* 2019), pinned to commit `43f9bc7`. SHA-256 of the uncompressed files are checked
by `fetch_data.py`.

**Reference for validation:** these headers carry product names but no gene symbols, so agreement is checked on
product names (word overlap ≥ 0.5 after removing generic words). Different annotation teams name the same
protein differently ("chaperonin GroEL" / "60 kDa chaperonin Cpn60", "P32 adhesin" / "cytadhesin MgC2"),
so this reference *underestimates* precision; see the README.

## Recorded search results (`hits/`)

`hits/<A>__vs__<B>.tsv.gz` are the BLAST+ results used by the examples and the tests, so that both run without
BLAST installed (GitHub Actions, a fresh Windows PC). Format: BLAST tabular, 14 columns
`qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen`, with the real
protein ids.

Produced with `python scripts/record_hits.py` using BLAST+ 2.12.0 (`blastp -evalue 1e-3 -max_target_seqs 50
-seg yes -soft_masking true -use_sw_tback -num_threads 4 -mt_mode 1`). The integration test re-runs the
chloroplast search with the BLAST+ found on the machine and checks that it finds the same protein pairs.
