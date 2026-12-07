# Arabidopsis thaliana chloroplast (NC_000932)

BioDataForge annotation · every CDS extracted, translated with its genetic code and checked for start, stop, frame and internal stops

| transcripts | coding | translate cleanly on NC_000932 | best-fitting sequence |
|---|---|---|---|
| **129** | **85** | **98.8 %** | **NC_000932** |

## Does the annotation fit the sequence?

A CDS 'translates cleanly' when it starts with a start codon of its genetic code, ends with a stop, has a length divisible by three and no stop codon inside. On the assembly an annotation was made for, nearly all do; on another assembly with the same contig names, everything past the first insertion or deletion breaks.

| fasta | contigs_used | contigs_found | found_by | coding_transcripts | ok | no start codon | no stop codon | internal stop | length not a multiple of 3 | sequence missing | ok_percent | reference_identical | reference_differs |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NC_000932 | 1 | 1 | exact | 85 | 84 | 1 | 0 | 0 | 0 | 0 | 98.82 | 84 | 1 |

![cds_map](plots/cds_map.png)

## Status by contig (NC_000932)

| seqid | no start codon | ok |
|---|---|---|
| NC_000932.1 | 1 | 84 |

## Genetic codes used

| transl_table | transcripts |
|---|---|
| 11 | 85 |

## Translations that differ from the reference protein

The reference is the protein in the file (GenBank /translation) or --proteins. A difference at the first residue only is a non-ATG start that the reference reads as Met; others can be RNA editing, selenocysteine, ribosomal slippage or an error.

| transcript_id | gene_id | gene_name | seqid | strand | start | end | segments | transl_table | cds_nt | start_codon | stop_codon | internal_stops | first_internal_stop | protein_length | status | flags | reference | mismatches | detail |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NP_051109.2 | ArthCp074 | ndhD | NC_000932.1 | - | 115665 | 117167 | 1 | 11 | 1503 | ACG | TAG | 0 | – | 500 | no start codon | exception=RNA editing | differs | 1 | first residue only: ACG start read as M in the reference |

## Coding transcripts that fail a check

| transcript_id | gene_id | gene_name | seqid | strand | start | end | segments | transl_table | cds_nt | start_codon | stop_codon | internal_stops | first_internal_stop | protein_length | status | flags | reference | mismatches | detail |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NP_051109.2 | ArthCp074 | ndhD | NC_000932.1 | - | 115665 | 117167 | 1 | 11 | 1503 | ACG | TAG | 0 | – | 500 | no start codon | exception=RNA editing | differs | 1 | first residue only: ACG start read as M in the reference |

## Annotation file issues

None.

## Reproducibility

```json
{
  "command": "biodataforge annotation data/genbank/NC_000932.gb --proteins data/genbank/NC_000932.faa --name Arabidopsis thaliana chloroplast (NC_000932) -o examples/chloroplast_genbank",
  "inputs": {
    "annotation": {
      "path": "data/genbank/NC_000932.gb",
      "sha256": "a8b5d8239001f56a5b8b3ff047b10338b839329cf594aad36bfa4755a0dfb480"
    },
    "proteins": {
      "path": "data/genbank/NC_000932.faa",
      "sha256": "c5ad2beced64c36fdfc78e2df230473d8cc9c0713a3632f61de7130754fdbc20"
    }
  },
  "parameters": {
    "code": 1,
    "mito_code": null,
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
  "date": "2026-12-07 12:00:40"
}
```
