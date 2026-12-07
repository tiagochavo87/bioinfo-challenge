# What happens when the build is assumed: GRCh37 variants on GRCh38 genes

BioDataForge variants · REF checked against every reference, multi-allelic records split, alleles trimmed and left-aligned (bcftools norm -m -any rules), one row per allele

| VCF files | records | indels left-aligned | multi-allelic split |
|---|---|---|---|
| **1** | **1,421** | **0** | **8** |

## Which reference is each VCF on?

For SNVs a random base matches the REF allele about one time in four, so ~25 % means wrong build (or shifted coordinates) and ~100 % means the right one. Contig names are resolved first; a name that matches only by guess (chr22 vs 22) is reported as such.

| vcf | reference | records | tested | match | mismatch | outside_reference | contig_missing | match_percent | contig_names | found_by | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| phase3_chr22_APOL1_40kb | GRCh37 | 1421 | 1421 | 1421 | 0 | 0 | 0 | 100 | 22->22 (exact) | exact | same build |
| phase3_chr22_APOL1_40kb | GRCh38 | 1421 | 1421 | 314 | 1107 | 0 | 0 | 22.1 | 22->chr22 (name-key) | name-key | different build or coordinates |

![ref_concordance](plots/ref_concordance.png)

## Summary

| vcf | records | samples | alleles | reference | ref_match_% | SNV | indels | other | genes_from | warning |
|---|---|---|---|---|---|---|---|---|---|---|
| phase3_chr22_APOL1_40kb | 1421 | 2504 | 1431 | GRCh38 | 22.1 | 1386 | 42 | 3 | UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz | REF agrees with GRCh38 for only 22.1% of records |

## Normalisation

| vcf | reference | records_in | multiallelic_split | records_after_split | left_shifted | trimmed | unchanged | skipped_symbolic | skipped_ref_mismatch | skipped_no_reference |
|---|---|---|---|---|---|---|---|---|---|---|
| phase3_chr22_APOL1_40kb | GRCh38 | 1421 | 8 | 1431 | 0 | 0 | 315 | 0 | 1116 | 0 |

## Where the variants fall

| vcf | intron |
|---|---|
| phase3_chr22_APOL1_40kb | 1431 |

![regions](plots/regions.png)

| vcf | gene | alleles | coding |
|---|---|---|---|
| phase3_chr22_APOL1_40kb | CACNG2 | 1431 | 0 |

## Issues

| severity | code | message | count | example | vcf |
|---|---|---|---|---|---|
| info | multiallelic | multi-allelic records (split with --split) | 8 | 22:36646195 | phase3_chr22_APOL1_40kb |
| error | build | REF agrees with GRCh38 for only 22.1% of records | 1 | GRCh38 | phase3_chr22_APOL1_40kb |

## Reproducibility

```json
{
  "command": "biodataforge variants data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz --fasta GRCh37=data/human_chr22/GRCh37_22_two_windows.fa --fasta GRCh38=data/human_chr22/GRCh38_chr22_two_windows.fa --genes GRCh38=data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz --build GRCh38 --allow-name-match --name What happens when the build is assumed: GRCh37 variants on GRCh38 genes -o examples/apol1_wrong_build",
  "inputs": {
    "vcf[0]": {
      "path": "data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz",
      "sha256": "633913bf270cb7d17119b7526cc69fcba47c7cafbf6df6bcaa701ae7f8072a7a"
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
      "path": "data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz",
      "sha256": "67b29b099ce895440235b1f6d9a85b2ee82218eb4c17bf045de0292fb3b1cc91"
    }
  },
  "parameters": {
    "split": true,
    "rename": false,
    "build": "GRCh38",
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
  "date": "2026-12-07 12:00:43"
}
```
