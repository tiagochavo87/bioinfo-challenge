# Arabidopsis thaliana chloroplast (NC_000932)

BioDataForge annotation · every CDS extracted, translated with its genetic code and checked for start, stop, frame and internal stops

| transcripts | coding | translate cleanly on NC_000932 | best-fitting sequence | identical to the reference proteins |
|---|---|---|---|---|
| **129** | **85** | **98.8 %** | **NC_000932** | **84/85** |

A gene annotation is a list of coordinates; it only means something on the sequence it was made for. The functional test is to translate every coding sequence: on the right assembly almost all start with a start codon, end with a stop and have no stop in between; on a different assembly with the same contig names, every insertion or deletion breaks the reading frame of the genes downstream.

## Key findings

- ⚠️ On **NC_000932**, 98.8 % translate cleanly (1 no start codon).
- ℹ️ Failing on NC_000932: ndhD (no start codon). A handful of failures on the right assembly are usually real (strain-specific nonsense mutations, RNA editing of a start codon, pseudogenes annotated as coding, selenoproteins).
- ℹ️ **84/85** translations identical to the reference proteins; the 1 other: ndhD: first residue only: ACG start read as M in the reference
- ℹ️ 2 trans-spliced transcripts (rps12): pieces joined in the order the file gives, not by coordinate.

## The annotation

| file | format | transcripts | genes | coding | contigs | multi-exon | trans-spliced |
|---|---|---|---|---|---|---|---|
| NC_000932.gb | genbank | 129 | 129 | 85 | 1 | 23 | 2 |

![annotation_overview](plots/annotation_overview.png)

## Does the annotation fit the sequence?

A CDS 'translates cleanly' when it starts with a start codon of its genetic code, ends with a stop, has a length divisible by three and no stop codon inside.

| fasta | contigs_used | contigs_found | found_by | coding_transcripts | ok | no start codon | no stop codon | internal stop | length not a multiple of 3 | sequence missing | ok_percent | reference_identical | reference_differs |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NC_000932 | 1 | 1 | exact | 85 | 84 | 1 | 0 | 0 | 0 | 0 | 98.82 | 84 | 1 |

![cds_map](plots/cds_map.png)

*Every CDS at its position, coloured by the check. Clusters of red past a point on a chromosome mark an insertion or deletion between the assemblies.*

## Status by contig (NC_000932)

| seqid | no start codon | ok |
|---|---|---|
| NC_000932.1 | 1 | 84 |

## Genetic codes used

NCBI translation tables: 1 standard, 2 vertebrate mitochondrial, 3 yeast mitochondrial, 4 mould and Mycoplasma, 11 bacterial and plastid. GenBank `/transl_table` wins over the command-line codes.

| transl_table | transcripts |
|---|---|
| 11 | 85 |

## Translations that differ from the reference protein

The reference is the protein in the file (GenBank /translation) or --proteins. A difference at the first residue only is a non-ATG start that the reference reads as Met; others can be RNA editing, selenocysteine, ribosomal slippage or an error.

| transcript_id | gene_id | gene_name | seqid | strand | start | end | segments | transl_table | cds_nt | start_codon | stop_codon | internal_stops | first_internal_stop | protein_length | status | flags | reference | mismatches | detail |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NP_051109.2 | ArthCp074 | ndhD | NC_000932.1 | - | 115,665 | 117,167 | 1 | 11 | 1503 | ACG | TAG | 0 | – | 500 | no start codon | exception=RNA editing | differs | 1 | first residue only: ACG start read as M in the reference |

## Coding transcripts that fail a check

| transcript_id | gene_id | gene_name | seqid | strand | start | end | segments | transl_table | cds_nt | start_codon | stop_codon | internal_stops | first_internal_stop | protein_length | status | flags | reference | mismatches | detail |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NP_051109.2 | ArthCp074 | ndhD | NC_000932.1 | - | 115,665 | 117,167 | 1 | 11 | 1503 | ACG | TAG | 0 | – | 500 | no start codon | exception=RNA editing | differs | 1 | first residue only: ACG start read as M in the reference |

## Annotation file issues

None.

## How these numbers were validated

BioDataForge was run on public data next to the reference tools and every output compared, record by record (scripts/validate.py; it needs samtools 1.19.2 · bcftools 1.19 · gffread 0.12.7 · bedtools v2.31.1, so it runs on Linux or WSL). This is a check of the tool, not of the files in this report.

| area | reference tool | compared | result |
|---|---|---|---|
| CDS / proteins | gffread | yeast gtf: 6,692 | identical |
| CDS / proteins | gffread | yeast written as gff3: 6,692 | identical |
| CDS / proteins | gffread | yeast gff3 read back: 6,692 | identical |
| CDS / proteins | gffread | yeast written as gtf: 6,692 | identical |
| CDS / proteins | gffread | yeast gtf read back: 6,692 | identical |
| CDS / proteins | gffread | yeast written as bed: 6,692 | identical |
| CDS / proteins | gffread | yeast bed read back: 6,692 | identical |
| CDS / proteins | gffread | yeast nuclear proteins vs gffread y: 6,664 | identical |
| CDS / proteins | Biopython | yeast translation vs biopython: 6,692 | identical |
| CDS / proteins | gffread | hg38 refGene gtf: 73 | identical |
| CDS / proteins | gffread | ensembl refFlat via gff3: 213 | identical |
| CDS / proteins | gffread | genbank NC 000932.gb: 83 | identical |
| CDS / proteins | gffread | genbank NC 005816.gb: 10 | identical |
| GenBank translation | NCBI protein FASTA | NC_000932.gb: 85 CDS | 84/85 identical (ndhD: first residue only: ACG start read as M in the reference) |
| GenBank translation | NCBI protein FASTA | NC_005816.gb: 10 CDS | 10/10 identical |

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
  "date": "2026-12-07 13:03:25"
}
```
