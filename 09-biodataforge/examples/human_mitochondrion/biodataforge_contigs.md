# The human mitochondrion in five references

BioDataForge contigs · sequences matched by GA4GH refget digest (sha512t24u) and MD5, never by name

| sources | distinct sequences | in every source | names that lie |
|---|---|---|---|
| **5** | **2** | **0** | **4** |

## Sources

| source | file | sequences | total_bp | N | lowercase_% | indexable | identical_to_UCSC_hg38 |
|---|---|---|---|---|---|---|---|
| UCSC_hg38 | UCSC_hg38_chrM.fa | 1 | 16569 | 1 | 2.52 | True | 1 |
| 1000G_GRCh38 | 1000G_GRCh38_chrM.fa | 1 | 16569 | 1 | 0 | True | 1 |
| iGenomes_NCBI_GRCh38 | iGenomes_NCBI_GRCh38_chrM.fa | 1 | 16569 | 1 | 0 | True | 1 |
| Broad_b37 | Broad_b37_MT.fa | 1 | 16569 | 1 | 0 | True | 1 |
| UCSC_hg19 | UCSC_hg19_chrM.fa | 1 | 16571 | 0 | 2.25 | True | 0 |

![contig_grid](plots/contig_grid.png)

![shared_sequences](plots/shared_sequences.png)

## Pairs

| source_a | source_b | sequences_a | sequences_b | shared_sequences | shared_bp | identical_names | renamed | same_name_different_sequence | name_key_different_sequence | only_in_a | only_in_b |
|---|---|---|---|---|---|---|---|---|---|---|---|
| UCSC_hg38 | 1000G_GRCh38 | 1 | 1 | 1 | 16569 | 1 | 0 | 0 | 0 | 0 | 0 |
| UCSC_hg38 | iGenomes_NCBI_GRCh38 | 1 | 1 | 1 | 16569 | 1 | 0 | 0 | 0 | 0 | 0 |
| UCSC_hg38 | Broad_b37 | 1 | 1 | 1 | 16569 | 0 | 1 | 0 | 0 | 0 | 0 |
| UCSC_hg38 | UCSC_hg19 | 1 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 1 | 1 |
| 1000G_GRCh38 | iGenomes_NCBI_GRCh38 | 1 | 1 | 1 | 16569 | 1 | 0 | 0 | 0 | 0 | 0 |
| 1000G_GRCh38 | Broad_b37 | 1 | 1 | 1 | 16569 | 0 | 1 | 0 | 0 | 0 | 0 |
| 1000G_GRCh38 | UCSC_hg19 | 1 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 1 | 1 |
| iGenomes_NCBI_GRCh38 | Broad_b37 | 1 | 1 | 1 | 16569 | 0 | 1 | 0 | 0 | 0 | 0 |
| iGenomes_NCBI_GRCh38 | UCSC_hg19 | 1 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 1 | 1 |
| Broad_b37 | UCSC_hg19 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 1 | 1 | 1 |

## Names that point to different sequences

The same name, or names that any converter would treat as equivalent (chr1 / 1, chrM / MT), for different sequences. Data placed on one of these contigs cannot be moved to the other by renaming.

| source | name | length | other_source | other_name | other_length | status |
|---|---|---|---|---|---|---|
| 1000G_GRCh38 | chrM | 16569 | UCSC_hg19 | chrM | 16571 | same name, different sequence |
| Broad_b37 | MT | 16569 | UCSC_hg19 | chrM | 16571 | name-key match, different sequence |
| UCSC_hg19 | chrM | 16571 | UCSC_hg38 | chrM | 16569 | same name, different sequence |
| UCSC_hg19 | chrM | 16571 | iGenomes_NCBI_GRCh38 | chrM | 16569 | same name, different sequence |

## Alias table

Names that denote the same sequence; pass alias.tsv to --alias of the other commands.

| length | UCSC_hg38 | 1000G_GRCh38 | iGenomes_NCBI_GRCh38 | Broad_b37 | UCSC_hg19 |
|---|---|---|---|---|---|
| 16569 | chrM | chrM | chrM | MT |  |

## Every sequence

| source | name | length | md5 | sha512t24u | gc_percent | n_count | lowercase_percent | non_iupac |
|---|---|---|---|---|---|---|---|---|
| UCSC_hg38 | chrM | 16569 | c68f52674c9fb33aef52dcf399755519 | k3grVkjY-hoWcCUojHw6VU6GE3MZ8Sct | 44.36 | 1 | 2.523 | 0 |
| 1000G_GRCh38 | chrM | 16569 | c68f52674c9fb33aef52dcf399755519 | k3grVkjY-hoWcCUojHw6VU6GE3MZ8Sct | 44.36 | 1 | 0 | 0 |
| iGenomes_NCBI_GRCh38 | chrM | 16569 | c68f52674c9fb33aef52dcf399755519 | k3grVkjY-hoWcCUojHw6VU6GE3MZ8Sct | 44.36 | 1 | 0 | 0 |
| Broad_b37 | MT | 16569 | c68f52674c9fb33aef52dcf399755519 | k3grVkjY-hoWcCUojHw6VU6GE3MZ8Sct | 44.36 | 1 | 0 | 0 |
| UCSC_hg19 | chrM | 16571 | d2ed829b8a1628d16cbeee88e88e39eb | 0OuoW5TtYDY1wRpMuLRWJbm53fqreyy5 | 44.49 | 0 | 2.251 | 0 |

## Reproducibility

```json
{
  "command": "biodataforge contigs UCSC_hg38=data/human_mt/UCSC_hg38_chrM.fa 1000G_GRCh38=data/human_mt/1000G_GRCh38_chrM.fa iGenomes_NCBI_GRCh38=data/human_mt/iGenomes_NCBI_GRCh38_chrM.fa Broad_b37=data/human_mt/Broad_b37_MT.fa UCSC_hg19=data/human_mt/UCSC_hg19_chrM.fa --name The human mitochondrion in five references -o examples/human_mitochondrion",
  "inputs": {
    "fasta[0]": {
      "path": "data/human_mt/UCSC_hg38_chrM.fa",
      "sha256": "3dad7de5894800cfbc8b9b2ffe2c7db3d1aadcf88b7734f8d9fe0823e8189e2e"
    },
    "fasta[1]": {
      "path": "data/human_mt/1000G_GRCh38_chrM.fa",
      "sha256": "b02d627055166c7e1ca5ea04f8842a99cfd24ae850f17cce5e59cd117bafdef9"
    },
    "fasta[2]": {
      "path": "data/human_mt/iGenomes_NCBI_GRCh38_chrM.fa",
      "sha256": "b02d627055166c7e1ca5ea04f8842a99cfd24ae850f17cce5e59cd117bafdef9"
    },
    "fasta[3]": {
      "path": "data/human_mt/Broad_b37_MT.fa",
      "sha256": "9bf22385f899c616ac47999314da63e7b5359673f1457e7970bb4c2d42f84fa0"
    },
    "fasta[4]": {
      "path": "data/human_mt/UCSC_hg19_chrM.fa",
      "sha256": "de4633f69780253ab22dbe6d3d759b1dbeafa9b6036d6e9a7883193baf847397"
    }
  },
  "parameters": {
    "reference": "UCSC_hg38"
  },
  "versions": {
    "biodataforge": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.5",
    "pandas": "3.1.2",
    "biopython": "1.88",
    "matplotlib": "3.11.2"
  },
  "date": "2026-12-07 12:00:40"
}
```
