# Yeast R64 genes on three FASTA files

BioDataForge annotation · every CDS extracted, translated with its genetic code and checked for start, stop, frame and internal stops

| transcripts | coding | translate cleanly on Ensembl_R64 | best-fitting sequence | on Ensembl_EF2 |
|---|---|---|---|---|
| **7,126** | **6,692** | **99.97 %** | **Ensembl_R64** | **15.4 %** |

A gene annotation is a list of coordinates; it only means something on the sequence it was made for. The functional test is to translate every coding sequence: on the right assembly almost all start with a start codon, end with a stop and have no stop in between; on a different assembly with the same contig names, every insertion or deletion breaks the reading frame of the genes downstream.

## Key findings

- ✅ On **Ensembl_R64**, **99.97 %** of 6,692 coding transcripts translate cleanly (2 internal stop).
- ✅ On **UCSC_sacCer3** (contigs found by alias), **99.97 %** of 6,692 coding transcripts translate cleanly (2 internal stop).
- ❌ On **Ensembl_EF2**, only **15.4 %** translate cleanly (5,039 internal stop; 621 no stop codon): the annotation was not made on this sequence, even where the contig names agree.
- ✅ **UCSC_sacCer3** gives exactly the same proteins as Ensembl_R64.
- ❌ **Ensembl_EF2** gives the same protein as Ensembl_R64 for 15.2 % of transcripts.
- ℹ️ Failing on Ensembl_R64: FLO8 (internal stop at codon 142); CRS5 (internal stop at codon 9). A handful of failures on the right assembly are usually real (strain-specific nonsense mutations, RNA editing of a start codon, pseudogenes annotated as coding, selenoproteins).
- ✅ 28 mitochondrial CDS translated with genetic code 3: 28 ok.
- ⚠️ 183 coding transcripts have a `phase` column that disagrees with the lengths of their CDS pieces. Splicing by coordinates (as here, and as gffread does) is unaffected; a tool that trusts the phase column would read them in the wrong frame.

## The annotation

| file | format | transcripts | genes | coding | contigs | multi-exon | trans-spliced |
|---|---|---|---|---|---|---|---|
| Ensembl_R64-1-1.genes.gtf.gz | gtf | 7126 | 7126 | 6692 | 17 | 396 | 0 |

![annotation_overview](plots/annotation_overview.png)

## Does the annotation fit the sequence?

A CDS 'translates cleanly' when it starts with a start codon of its genetic code, ends with a stop, has a length divisible by three and no stop codon inside.

| fasta | contigs_used | contigs_found | found_by | coding_transcripts | ok | no start codon | no stop codon | internal stop | length not a multiple of 3 | sequence missing | ok_percent | reference_identical | reference_differs | same_protein_as_Ensembl_R64_% |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Ensembl_R64 | 17 | 17 | exact | 6692 | 6690 | 0 | 0 | 2 | 0 | 0 | 99.97 | 0 | 0 | 100 |
| UCSC_sacCer3 | 17 | 17 | alias | 6692 | 6690 | 0 | 0 | 2 | 0 | 0 | 99.97 | 0 | 0 | 100 |
| Ensembl_EF2 | 17 | 17 | exact | 6692 | 1032 | 0 | 621 | 5039 | 0 | 0 | 15.42 | 0 | 0 | 15.24 |

![assembly_fit](plots/assembly_fit.png)

*Share of coding transcripts in each translation class, per FASTA.*

![protein_agreement](plots/protein_agreement.png)

*Proteins translated on each FASTA compared residue by residue with those from Ensembl_R64. A protein can be 'ok' on both and still differ by a substitution.*

![cds_map](plots/cds_map.png)

*Every CDS at its position, coloured by the check. Clusters of red past a point on a chromosome mark an insertion or deletion between the assemblies.*

![stop_positions](plots/stop_positions.png)

*Position of the first premature stop inside each failing CDS. When an insertion or deletion upstream has moved a gene's coordinates by a number of bases that is not a multiple of three, the whole gene is read off-frame and a stop appears within the first few codons; a genuine nonsense mutation can sit anywhere.*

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

NCBI translation tables: 1 standard, 2 vertebrate mitochondrial, 3 yeast mitochondrial, 4 mould and Mycoplasma, 11 bacterial and plastid. GenBank `/transl_table` wins over the command-line codes.

| transl_table | transcripts |
|---|---|
| 1 | 6664 |
| 3 | 28 |

## Coding transcripts that fail a check

| transcript_id | gene_id | gene_name | seqid | strand | start | end | segments | transl_table | cds_nt | start_codon | stop_codon | internal_stops | first_internal_stop | protein_length | status | flags | reference | mismatches | detail |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| YER109C | YER109C | FLO8 | V | - | 375,215 | 377,614 | 1 | 1 | 2400 | ATG | TGA | 1 | 142 | 799 | internal stop |  | none | – |  |
| YOR031W | YOR031W | CRS5 | XV | + | 389,213 | 389,422 | 1 | 1 | 210 | ATG | TAG | 1 | 9 | 69 | internal stop |  | none | – |  |

## Annotation file issues

| severity | code | message | count | example |
|---|---|---|---|---|
| warning | phase | coding transcripts whose CDS phase column disagrees with the segment lengths (translation here uses the first segment's phase only) | 183 | YAL003W |
| info | gtf_stop | GTF CDS lines exclude the stop codon; stop_codon features were joined to the CDS | 6516 |  |
| info | gtf_no_stop_feature | coding transcripts with no stop_codon feature (incomplete 3' end, or the stop codon was left out) | 176 |  |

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
  "date": "2026-12-07 13:03:23"
}
```
