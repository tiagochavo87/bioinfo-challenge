# Yeast R64 genes on three FASTA files

BioDataForge annotation · every CDS extracted, translated with its genetic code and checked for start, stop, frame and internal stops

| transcripts | coding | translate cleanly on Ensembl_R64 | best-fitting sequence |
|---|---|---|---|
| **7,126** | **6,692** | **100.0 %** | **Ensembl_R64** |

## Does the annotation fit the sequence?

A CDS 'translates cleanly' when it starts with a start codon of its genetic code, ends with a stop, has a length divisible by three and no stop codon inside. On the assembly an annotation was made for, nearly all do; on another assembly with the same contig names, everything past the first insertion or deletion breaks.

| fasta | contigs_used | contigs_found | found_by | coding_transcripts | ok | no start codon | no stop codon | internal stop | length not a multiple of 3 | sequence missing | ok_percent | reference_identical | reference_differs |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Ensembl_R64 | 17 | 17 | exact | 6692 | 6690 | 0 | 0 | 2 | 0 | 0 | 99.97 | 0 | 0 |
| UCSC_sacCer3 | 17 | 17 | alias | 6692 | 6690 | 0 | 0 | 2 | 0 | 0 | 99.97 | 0 | 0 |
| Ensembl_EF2 | 17 | 17 | exact | 6692 | 1032 | 0 | 621 | 5039 | 0 | 0 | 15.42 | 0 | 0 |

![assembly_fit](plots/assembly_fit.png)

![cds_map](plots/cds_map.png)

## Status by contig (Ensembl_R64)

| seqid | internal stop | ok |
|---|---|---|
| I | 0 | 119 |
| II | 0 | 462 |
| III | 0 | 185 |
| IV | 0 | 853 |
| IX | 0 | 242 |
| MT | 0 | 28 |
| V | 1 | 327 |
| VI | 0 | 143 |
| VII | 0 | 593 |
| VIII | 0 | 325 |
| X | 0 | 404 |
| XI | 0 | 348 |
| XII | 0 | 586 |
| XIII | 0 | 513 |
| XIV | 0 | 438 |
| XV | 1 | 605 |
| XVI | 0 | 519 |

## Genetic codes used

| transl_table | transcripts |
|---|---|
| 1 | 6664 |
| 3 | 28 |

## Coding transcripts that fail a check

| transcript_id | gene_id | gene_name | seqid | strand | start | end | segments | transl_table | cds_nt | start_codon | stop_codon | internal_stops | first_internal_stop | protein_length | status | flags | reference | mismatches | detail |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| YER109C | YER109C | FLO8 | V | - | 375215 | 377614 | 1 | 1 | 2400 | ATG | TGA | 1 | 142 | 799 | internal stop |  | none | – |  |
| YOR031W | YOR031W | CRS5 | XV | + | 389213 | 389422 | 1 | 1 | 210 | ATG | TAG | 1 | 9 | 69 | internal stop |  | none | – |  |

## Annotation file issues

| severity | code | message | count | example |
|---|---|---|---|---|
| warning | phase | coding transcripts whose CDS phase column disagrees with the segment lengths (translation here uses the first segment's phase only) | 183 | YAL003W |
| info | gtf_stop | GTF CDS lines exclude the stop codon; stop_codon features were joined to the CDS | 6516 |  |
| info | gtf_no_stop_feature | coding transcripts with no stop_codon feature (incomplete 3' end, or the stop codon was left out) | 176 |  |

## Reproducibility

```json
{
  "command": "biodataforge annotation data/yeast/Ensembl_R64-1-1.genes.gtf.gz --fasta Ensembl_R64=data/yeast/Ensembl_R64-1-1.fa.gz --fasta UCSC_sacCer3=data/large/UCSC_sacCer3.fa --fasta Ensembl_EF2=data/large/Ensembl_EF2.fa --alias examples/yeast_assemblies/alias.tsv --mito-code 3 --name Yeast R64 genes on three FASTA files -o examples/yeast_annotation",
  "inputs": {
    "annotation": {
      "path": "data/yeast/Ensembl_R64-1-1.genes.gtf.gz",
      "sha256": "3312f90aaf449a7be5ba16a1baa6f8c1f55471348c94d994c0d7a4b3fb407f99"
    },
    "fasta[0]": {
      "path": "data/yeast/Ensembl_R64-1-1.fa.gz",
      "sha256": "fabe84042cf8d8c06b9cb3aa5e6073a3b39883a6a56e987fc3d49818ea449589"
    },
    "fasta[1]": {
      "path": "data/large/UCSC_sacCer3.fa",
      "sha256": "e81d991d9a54de1570a868da6ff6496e070ddb3d68638f61f967068d2e49e27c"
    },
    "fasta[2]": {
      "path": "data/large/Ensembl_EF2.fa",
      "sha256": "6772fb62709abc7e4cff6b03f335c6225aba9b034c857a6177abc336a6a37051"
    },
    "alias[0]": {
      "path": "examples/yeast_assemblies/alias.tsv",
      "sha256": "63de67aa231a6036df010e8c3486632faef0221e573eb3a4abb8a77ec8ec11f9"
    }
  },
  "parameters": {
    "code": 1,
    "mito_code": 3,
    "plastid_code": null,
    "allow_name_match": false
  },
  "versions": {
    "biodataforge": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.5",
    "pandas": "3.1.2",
    "biopython": "1.88",
    "matplotlib": "3.11.2"
  },
  "date": "2026-12-07 12:00:39"
}
```
