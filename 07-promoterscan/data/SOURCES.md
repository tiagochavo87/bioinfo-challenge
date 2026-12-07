# Data sources

| File | What | Source |
|---|---|---|
| `hg38_refseq_promoters.fa.gz` | 19,094 promoters, 1,000 bp upstream to 500 bp downstream of the TSS (TSS at index 1000), one per protein-coding gene; repeats soft-masked (lower case) as in UCSC hg38 | cut with `promoterscan extract` from the UCSC hg38 sequence and RefSeq `refGene` table distributed by Illumina iGenomes (AWS Open Data, `s3://ngi-igenomes/igenomes/Homo_sapiens/UCSC/hg38/`); curated mRNAs only (`NM_`), main chromosomes, the lowest accession per gene |
| `hg38_refseq_promoters.tss.tsv.gz` | the TSS used for each promoter (0-based, strand, transcript) | same |
| `JASPAR2024_CORE_vertebrates_nr.jaspar` | 879 position frequency matrices, latest version of each CORE vertebrate profile | JASPAR 2024 release (Rauluseviciute et al. 2024, NAR 52:D174), exported with `scripts/export_jaspar.py` from the SQLite file bundled in pyJASPAR 4.0 |
| `JASPAR2024_CORE_vertebrates_nr.annotation.tsv` | TF class, family, species, data type and UniProt id of each matrix | same |

`python scripts/fetch_data.py` downloads into `data/large/` (git-ignored) everything needed to rebuild the
promoter set and to run the genome-wide CpG island examples (~3.1 GB; `--chroms chr21` for a 48 MB subset),
plus, with `--ucsc`, UCSC's own CpG island track for `scripts/validate.py`.
