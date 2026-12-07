# APOL1 in two 1000 Genomes call sets, two builds

BioDataForge variants · REF checked against every reference, multi-allelic records split, alleles trimmed and left-aligned (bcftools norm -m -any rules), one row per allele

| VCF files | records | indels left-aligned | multi-allelic split |
|---|---|---|---|
| **2** | **3,472** | **0** | **8** |

## Which reference is each VCF on?

For SNVs a random base matches the REF allele about one time in four, so ~25 % means wrong build (or shifted coordinates) and ~100 % means the right one. Contig names are resolved first; a name that matches only by guess (chr22 vs 22) is reported as such.

| vcf | reference | records | tested | match | mismatch | outside_reference | contig_missing | match_percent | contig_names | found_by | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| phase3_chr22_APOL1_40kb | GRCh37 | 1421 | 1421 | 1421 | 0 | 0 | 0 | 100 | 22->22 (exact) | exact | same build |
| phase3_chr22_APOL1_40kb | GRCh38 | 1421 | 1421 | 314 | 1107 | 0 | 0 | 22.1 | 22->chr22 (name-key) | name-key | different build or coordinates |
| nygc30x_chr22_APOL1_40kb.sites | GRCh37 | 2051 | 2051 | 436 | 1615 | 0 | 0 | 21.26 | chr22->22 (name-key) | name-key | different build or coordinates |
| nygc30x_chr22_APOL1_40kb.sites | GRCh38 | 2051 | 2051 | 2051 | 0 | 0 | 0 | 100 | chr22->chr22 (exact) | exact | same build |

![ref_concordance](plots/ref_concordance.png)

## Summary

| vcf | records | samples | alleles | reference | ref_match_% | SNV | indels | other | genes_from | warning |
|---|---|---|---|---|---|---|---|---|---|---|
| phase3_chr22_APOL1_40kb | 1421 | 2504 | 1431 | GRCh37 | 100 | 1386 | 45 | 0 | Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz |  |
| nygc30x_chr22_APOL1_40kb.sites | 2051 | 0 | 2051 | GRCh38 | 100 | 1815 | 236 | 0 | UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz |  |

## Normalisation

| vcf | reference | records_in | multiallelic_split | records_after_split | left_shifted | trimmed | unchanged | skipped_symbolic | skipped_ref_mismatch | skipped_no_reference |
|---|---|---|---|---|---|---|---|---|---|---|
| phase3_chr22_APOL1_40kb | GRCh37 | 1421 | 8 | 1431 | 0 | 3 | 1428 | 0 | 0 | 0 |
| nygc30x_chr22_APOL1_40kb.sites | GRCh38 | 2051 | 0 | 2051 | 0 | 0 | 2051 | 0 | 0 | 0 |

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
  "date": "2026-12-07 12:00:42"
}
```
