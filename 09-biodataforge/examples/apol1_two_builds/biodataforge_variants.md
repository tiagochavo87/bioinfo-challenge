# APOL1 in two 1000 Genomes call sets, two builds

BioDataForge variants · REF checked against every reference, multi-allelic records split, alleles trimmed and left-aligned (bcftools norm -m -any rules), one row per allele

| VCF files | records | on the build used | multi-allelic split | alleles re-spelled (trim / left-align) |
|---|---|---|---|---|
| **2** | **3,472** | **2/2** | **8** | **3** |

Coordinates mean nothing without the reference they refer to. A VCF does not always say which build it was called on, contig names (`22` or `chr22`) do not tell builds apart, and a GRCh37 file read on GRCh38 raises no error: it just puts every variant in the wrong place. The REF column does tell: on the right reference every REF allele equals the reference bases.

## Key findings

- ✅ **phase3_chr22_APOL1_40kb** is on **GRCh37**: REF equals the reference for 100.0 % of 1,421 records (against GRCh38 22.1 %: chance level).
- ✅ **nygc30x_chr22_APOL1_40kb.sites** is on **GRCh38**: REF equals the reference for 100.0 % of 2,051 records (against GRCh37 21.26 %: chance level).
- ✅ On **GRCh37** genes, 918 of 1,431 alleles of phase3_chr22_APOL1_40kb fall in genes: APOL1 746 (67 CDS), MYH9 172 (7 CDS).
- ❌ On **GRCh38** genes, where REF matches only 22.1 %, the same positions of phase3_chr22_APOL1_40kb fall in: CACNG2 1,431. No error is raised; only the gene names are wrong.
- ✅ On **GRCh38** genes, 1,191 of 2,051 alleles of nygc30x_chr22_APOL1_40kb.sites fall in genes: APOL1 1,052 (64 CDS), APOL2 106, MYH9 33.
- ❌ On **GRCh37** genes, where REF matches only 21.26 %, the same positions of nygc30x_chr22_APOL1_40kb.sites fall in: RBFOX2 2,051. No error is raised; only the gene names are wrong.
- ℹ️ Normalisation: 8 multi-allelic records split, 3 alleles trimmed and 0 indels moved to their left-most position (identical to bcftools norm on the validation data).

## Which reference is each VCF on?

For SNVs a random base matches the REF allele about one time in four, so ~25 % means wrong build (or shifted coordinates) and ~100 % means the right one. Contig names are resolved first; a name that matches only by guess (chr22 vs 22) is reported as such.

| vcf | reference | records | tested | match | mismatch | outside_reference | contig_missing | match_percent | contig_names | found_by | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| phase3_chr22_APOL1_40kb | GRCh37 | 1421 | 1421 | 1421 | 0 | 0 | 0 | 100 | 22->22 (exact) | exact | same build |
| phase3_chr22_APOL1_40kb | GRCh38 | 1421 | 1421 | 314 | 1107 | 0 | 0 | 22.1 | 22->chr22 (name-key) | name-key | different build or coordinates |
| nygc30x_chr22_APOL1_40kb.sites | GRCh37 | 2051 | 2051 | 436 | 1615 | 0 | 0 | 21.26 | chr22->22 (name-key) | name-key | different build or coordinates |
| nygc30x_chr22_APOL1_40kb.sites | GRCh38 | 2051 | 2051 | 2051 | 0 | 0 | 0 | 100 | chr22->chr22 (exact) | exact | same build |

![ref_concordance](plots/ref_concordance.png)

![ref_matrix](plots/ref_matrix.png)

*Single-base REF alleles against the reference base at the same position. On the right build everything sits on the diagonal; on the wrong one the counts follow base composition, as for unrelated sequence.*

## Which genes? It depends on the build

The same positions looked up in the genes of every build given with `--genes`. Only the build whose REF alleles match gives meaningful gene names.

| vcf | gene_build | genes_from | ref_match_% | used | alleles | in_genes | coding | genes_hit |
|---|---|---|---|---|---|---|---|---|
| phase3_chr22_APOL1_40kb | GRCh37 | Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz | 100 | True | 1431 | 918 | 74 | APOL1 746 (67 CDS), MYH9 172 (7 CDS) |
| phase3_chr22_APOL1_40kb | GRCh38 | UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz | 22.1 | False | 1431 | 1431 | 0 | CACNG2 1,431 |
| nygc30x_chr22_APOL1_40kb.sites | GRCh37 | Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz | 21.26 | False | 2051 | 2051 | 0 | RBFOX2 2,051 |
| nygc30x_chr22_APOL1_40kb.sites | GRCh38 | UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz | 100 | True | 2051 | 1191 | 64 | APOL1 1,052 (64 CDS), APOL2 106, MYH9 33 |

![build_map](plots/build_map.png)

*Variant density over the gene models of each build. Green: the build the REF alleles match. Red: another build; the gene names there are an artefact of the coordinates.*

## The call sets

| vcf | records | samples | alleles | reference | ref_match_% | SNV | indels | other | genes_from | warning |
|---|---|---|---|---|---|---|---|---|---|---|
| phase3_chr22_APOL1_40kb | 1421 | 2504 | 1431 | GRCh37 | 100 | 1386 | 45 | 0 | Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz |  |
| nygc30x_chr22_APOL1_40kb.sites | 2051 | 0 | 2051 | GRCh38 | 100 | 1815 | 236 | 0 | UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz |  |

![callset_profile](plots/callset_profile.png)

## Normalisation

Multi-allelic records are split into one record per ALT (INFO Number=A/R/G fields and genotypes split with them), then each allele is trimmed to its shortest form and indels in repeats are moved to the left-most equivalent position (Tan et al. 2015). The result is what `bcftools norm -m -any -f` writes, so two call sets can be compared allele by allele.

| vcf | reference | records_in | multiallelic_split | records_after_split | left_shifted | trimmed | unchanged | skipped_symbolic | skipped_ref_mismatch | skipped_no_reference |
|---|---|---|---|---|---|---|---|---|---|---|
| phase3_chr22_APOL1_40kb | GRCh37 | 1421 | 8 | 1431 | 0 | 3 | 1428 | 0 | 0 | 0 |
| nygc30x_chr22_APOL1_40kb.sites | GRCh38 | 2051 | 0 | 2051 | 0 | 0 | 2051 | 0 | 0 | 0 |

![normalisation](plots/normalisation.png)

## Where the variants fall

| vcf | CDS | UTR | downstream | exon (non-coding) | intergenic | intron | upstream |
|---|---|---|---|---|---|---|---|
| nygc30x_chr22_APOL1_40kb.sites | 64 | 160 | 132 | 0 | 860 | 644 | 191 |
| phase3_chr22_APOL1_40kb | 74 | 172 | 135 | 7 | 513 | 473 | 57 |

![regions](plots/regions.png)

| vcf | gene | alleles | coding |
|---|---|---|---|
| nygc30x_chr22_APOL1_40kb.sites | APOL1 | 1052 | 64 |
| nygc30x_chr22_APOL1_40kb.sites | APOL2 | 106 | 0 |
| nygc30x_chr22_APOL1_40kb.sites | MYH9 | 33 | 0 |
| phase3_chr22_APOL1_40kb | APOL1 | 746 | 67 |
| phase3_chr22_APOL1_40kb | MYH9 | 172 | 7 |

## Issues

| severity | code | message | count | example | vcf |
|---|---|---|---|---|---|
| info | multiallelic | multi-allelic records (split with --split) | 8 | 22:36646195 | phase3_chr22_APOL1_40kb |

## How these numbers were validated

BioDataForge was run on public data next to the reference tools and every output compared, record by record (scripts/validate.py; it needs samtools 1.19.2 · bcftools 1.19 · gffread 0.12.7 · bedtools v2.31.1, so it runs on Linux or WSL). This is a check of the tool, not of the files in this report.

| area | reference tool | compared | result |
|---|---|---|---|
| VCF normalisation | bcftools norm -m -any -f | phase3 40kb window: 1,421 records | identical incl. INFO and GT (8 split, 0 left-shifted, 3 trimmed) |
| VCF normalisation | bcftools norm -m -any -f | nygc30x 40kb window: 2,051 records | identical incl. INFO and GT (0 split, 0 left-shifted, 0 trimmed) |
| VCF normalisation | bcftools norm -m -any -f | phase3 10Mb: 308,792 records | identical incl. INFO and GT (1,580 split, 28 left-shifted, 414 trimmed) |
| VCF normalisation | bcftools norm -m -any -f | nygc30x 10Mb: 473,183 records | identical incl. INFO and GT (0 split, 0 left-shifted, 0 trimmed) |
| VCF normalisation | bcftools norm -m -any -f | right shifted indels: 58,600 records | identical incl. INFO and GT (0 split, 58,600 left-shifted, 0 trimmed) |
| variant–gene overlap | bedtools intersect | 473,183 variants | 53,420 in transcripts, 1,998 in CDS: same sets |

## Reproducibility

```json
{
  "command": "biodataforge variants data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz --fasta GRCh37=data/human_chr22/GRCh37_22_two_windows.fa --fasta GRCh38=data/human_chr22/GRCh38_chr22_two_windows.fa --genes GRCh37=data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz --genes GRCh38=data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz --allow-name-match --name APOL1 in two 1000 Genomes call sets, two builds -o examples/apol1_two_builds",
  "inputs": {
    "vcf[0]": {
      "path": "data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz",
      "sha256": "633913bf270cb7d17119b7526cc69fcba47c7cafbf6df6bcaa701ae7f8072a7a"
    },
    "vcf[1]": {
      "path": "data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz",
      "sha256": "c7eb43d2fd45ea0385abf4f181810de8a03b2b369b69a9de810cb9cc00ee1980"
    },
    "fasta[0]": {
      "path": "data/human_chr22/GRCh37_22_two_windows.fa",
      "sha256": "d522f716bd4598e478d17d425e04a751af43b9e6971f8bb7076a00d413ef4adc"
    },
    "fasta[1]": {
      "path": "data/human_chr22/GRCh38_chr22_two_windows.fa",
      "sha256": "20c6bd8523500e8df6de27bf6c9d54b1e17a5346f9a77e1a41f1d6fc3db56259"
    },
    "genes[0]": {
      "path": "data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz",
      "sha256": "2cf5ad26e04f1ec06628a05410804032fe6cfb6c50c31e5c66a2a7945d53a29e"
    },
    "genes[1]": {
      "path": "data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz",
      "sha256": "67b29b099ce895440235b1f6d9a85b2ee82218eb4c17bf045de0292fb3b1cc91"
    }
  },
  "parameters": {
    "split": true,
    "rename": false,
    "build": null,
    "allow_name_match": true
  },
  "versions": {
    "biodataforge": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.5",
    "pandas": "3.1.2",
    "biopython": "1.88",
    "matplotlib": "3.11.2"
  },
  "date": "2026-12-07 13:03:28"
}
```
