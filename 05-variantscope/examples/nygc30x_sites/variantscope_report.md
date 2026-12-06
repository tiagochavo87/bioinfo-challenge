# VariantScope · 1000 Genomes 30x (NYGC), chr22 35.6-37.6 Mb, sites

chr22:35,600,007-37,599,991 · 0 samples · 5 group(s) by INFO AC_/AN_ tags

| variant sites | SNV sites | indel sites | Ts/Tv | multiallelic sites | singletons |
|---|---|---|---|---|---|
| **96,254** | **82,215** | **14,039** | **2.23** | **0** | **37%** |

## What was read

| step | records |
|---|---|
| records read | 96254 |
| kept | 96254 |

Each line is one reason a record was dropped, in the order the filters run; 'kept' records feed everything below. Counts are VCF records (sites), not ALT alleles.

## Variant types and substitutions

![overview](plots/overview.png)

| metric | value |
|---|---|
| records | 9.625e+04 |
| alleles | 9.625e+04 |
| snv_sites | 8.222e+04 |
| indel_sites | 1.404e+04 |
| mnp_alleles | 0 |
| snv_alleles | 8.222e+04 |
| insertions | 6363 |
| deletions | 7676 |
| complex | 0 |
| sv_alleles | 0 |
| star_alleles | 0 |
| multiallelic_sites | 0 |
| multiallelic_snv_sites | 0 |
| positions_with_several_records | 3961 |
| ts | 5.673e+04 |
| tv | 2.548e+04 |
| ts_tv | 2.226 |

Ts/Tv counts every SNV ALT allele, as bcftools stats does. Whole-genome human data sit near 2.0–2.1; much lower values point to false-positive calls (random errors give Ts/Tv ≈ 0.5), exomes run near 3.0 because coding CpG sites are transition-rich.

![contexts96](plots/contexts96.png)

18,028 of 82,215 SNVs (21.9%) are C>T at CpG sites (N[C>T]G), the 4 tallest red bars: methylated cytosines deaminate to thymine about ten times faster than other bases mutate, which is also why Ts/Tv is above 2.

Context taken from the reference FASTA; 0 SNVs whose REF base disagrees with the FASTA were left out (wrong genome build if this is large).

## Indels

![indel_lengths](plots/indel_lengths.png)

14,039 simple insertion/deletion alleles; 11,916 (85%) change the length by a number of bases that is not a multiple of 3 (frameshift if they fall in a coding exon).

## QUAL and FILTER

![qual_filter](plots/qual_filter.png)

| filter | alleles | snv | indel | ts | tv | ts_tv |
|---|---|---|---|---|---|---|
| PASS | 90499 | 79321 | 11178 | 55632 | 23689 | 2.348 |
| VQSRTrancheINDEL99.00to100.00 | 3052 | 191 | 2861 | 77 | 114 | 0.675 |
| VQSRTrancheSNP99.80to100.00 | 2703 | 2703 | 0 | 1023 | 1680 | 0.609 |

Ts/Tv split by FILTER value: calls removed by the filters usually have a lower Ts/Tv, the signature of sequencing errors, which are closer to random (Ts/Tv ≈ 0.5).

## Along the chromosome

![density](plots/density.png)

π: average pairwise differences per kb from biallelic SNVs (unbiased 2p(1−p)·n/(n−1)). Tajima's D < 0 means an excess of rare variants (growth or a recent sweep), > 0 an excess of intermediate ones (balancing selection or population structure). Single windows are noisy.

## Variants of interest

| chrom | pos | id | ref | alt | type | filter | AF | AF_AFR | AF_AMR | AF_EAS | AF_EUR | AF_SAS |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| chr22 | 36265860 | rs73885319 | A | G | SNV | PASS | 0.0792 | 0.2805 | 0.0061 | 0 | 0 | 0 |
| chr22 | 36265988 | rs60910145 | T | G | SNV | PASS | 0.079 | 0.2803 | 0.0061 | 0 | 0 | 0 |
| chr22 | 36265995 | rs143830837 | AATAATT | A | DEL | PASS | 0.0364 | 0.126 | 0.0082 | 0 | 0 | 0 |

## Allele frequencies

![af_spectrum](plots/af_spectrum.png)

| group | singleton | doubleton | rare (<1%) | 1–5% | 5–10% | 10–25% | 25–50% | segregating |
|---|---|---|---|---|---|---|---|---|
| ALL | 35216 | 16186 | 30719 | 6519 | 2002 | 2545 | 3023 | 96254 |
| AFR | 12176 | 6594 | 11560 | 7226 | 2768 | 3992 | 3118 | 47487 |
| AMR | 7613 | 5495 | 7262 | 4792 | 1545 | 2162 | 2740 | 31665 |
| EAS | 11307 | 3921 | 5452 | 2750 | 1536 | 2147 | 1976 | 29196 |
| EUR | 9588 | 4381 | 5802 | 3861 | 1646 | 2112 | 2909 | 30347 |
| SAS | 10922 | 4796 | 7257 | 3531 | 1334 | 2220 | 2731 | 32848 |

Sites-only VCF: allele counts read from the INFO tags AC/AN (and AC_<group>/AN_<group>), so there are no per-sample statistics or PCA.

## Groups compared

| group | samples | segregating_alleles | private_alleles | singletons | common_alleles_5pct | ts_tv | pi_per_kb | mean_het_per_sample | mean_nonref_sites | median_F |
|---|---|---|---|---|---|---|---|---|---|---|
| AFR | 0 | 47434 | 22085 | 12169 | 9878 | 2.159 | 1.263 | – | – | – |
| AMR | 0 | 31609 | 6707 | 7613 | 6452 | 2.06 | 0.9216 | – | – | – |
| EAS | 0 | 29089 | 13661 | 11268 | 5659 | 2.018 | 0.7449 | – | – | – |
| EUR | 0 | 30299 | 8831 | 9586 | 6667 | 2.061 | 0.9272 | – | – | – |
| SAS | 0 | 32791 | 13703 | 10919 | 6285 | 2.116 | 0.8946 | – | – | – |

![fst](plots/fst.png)

Hudson's F_ST, ratio of averages over biallelic SNVs (Bhatia et al. 2013).

| groups_carrying | alleles |
|---|---|
| 1 | 64987 |
| 2 | 11896 |
| 3 | 5355 |
| 4 | 3381 |
| 5 | 10635 |

Number of groups in which each ALT allele was seen: most alleles private to one group are rare.

![top_differentiated](plots/top_differentiated.png)

| chrom | pos | id | ref | alt | type | AF | AF_AFR | AF_AMR | AF_EAS | AF_EUR | AF_SAS | max_af_group | min_af_group | delta_af |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| chr22 | 36219137 | rs132753 | T | C | SNV | 0.3351 | 0.023 | 0.2857 | 0.8821 | 0.2212 | 0.4268 | EAS | AFR | 0.8591 |
| chr22 | 36237518 | rs916263 | T | C | SNV | 0.6696 | 0.9787 | 0.7071 | 0.1316 | 0.7749 | 0.5923 | AFR | EAS | 0.8471 |
| chr22 | 36237790 | rs916264 | A | C | SNV | 0.6697 | 0.9787 | 0.7082 | 0.1325 | 0.7757 | 0.5907 | AFR | EAS | 0.8462 |
| chr22 | 36946336 | rs131848 | A | C | SNV | 0.4493 | 0.9177 | 0.3061 | 0.0718 | 0.2457 | 0.4517 | AFR | EAS | 0.8459 |
| chr22 | 36238171 | rs762965 | T | C | SNV | 0.6688 | 0.9782 | 0.7102 | 0.1376 | 0.7757 | 0.5799 | AFR | EAS | 0.8406 |
| chr22 | 36197192 | rs132709 | A | T | SNV | 0.5144 | 0.0493 | 0.5918 | 0.8846 | 0.5482 | 0.7463 | EAS | AFR | 0.8353 |
| chr22 | 36146083 | rs132630 | C | A | SNV | 0.3854 | 0.0179 | 0.5429 | 0.835 | 0.2836 | 0.4725 | EAS | AFR | 0.8171 |
| chr22 | 36157133 | rs132649 | A | G | SNV | 0.4088 | 0.0207 | 0.5724 | 0.8325 | 0.3254 | 0.5275 | EAS | AFR | 0.8118 |
| chr22 | 36226662 | rs146028158 | T | TG | INS | 0.4303 | 0.0881 | 0.5306 | 0.8974 | 0.3152 | 0.5225 | EAS | AFR | 0.8093 |
| chr22 | 36209679 | rs132748 | A | G | SNV | 0.5445 | 0.1411 | 0.5602 | 0.947 | 0.5592 | 0.7238 | EAS | AFR | 0.8059 |
| chr22 | 36206968 | rs132741 | A | C | SNV | 0.5267 | 0.1103 | 0.5429 | 0.9145 | 0.5498 | 0.7304 | EAS | AFR | 0.8042 |
| chr22 | 36235645 | rs2157250 | G | A | SNV | 0.6535 | 0.9351 | 0.7102 | 0.1359 | 0.7733 | 0.5666 | AFR | EAS | 0.7992 |
| chr22 | 36608124 | rs5756259 | C | T | SNV | 0.611 | 0.1669 | 0.7367 | 0.9641 | 0.7046 | 0.7263 | EAS | AFR | 0.7972 |
| chr22 | 36221836 | rs71322994 | T | TA | INS | 0.4322 | 0.098 | 0.5347 | 0.8906 | 0.3246 | 0.5125 | EAS | AFR | 0.7926 |
| chr22 | 36166903 | rs132662 | G | A | SNV | 0.4138 | 0.0218 | 0.5857 | 0.812 | 0.3483 | 0.5374 | EAS | AFR | 0.7901 |
| chr22 | 36160916 | rs916334 | C | T | SNV | 0.4386 | 0.0498 | 0.6102 | 0.8393 | 0.3807 | 0.5474 | EAS | AFR | 0.7895 |
| chr22 | 36170963 | rs132669 | C | T | SNV | 0.4104 | 0.0213 | 0.5837 | 0.8103 | 0.3389 | 0.5333 | EAS | AFR | 0.789 |
| chr22 | 36391885 | rs11703137 | A | G | SNV | 0.3065 | 0.0134 | 0.1551 | 0.8009 | 0.1809 | 0.5166 | EAS | AFR | 0.7874 |
| chr22 | 36362552 | rs136212 | A | G | SNV | 0.6843 | 0.9854 | 0.7929 | 0.1991 | 0.782 | 0.5175 | AFR | EAS | 0.7863 |
| chr22 | 36825046 | rs111065150 | T | C | SNV | 0.4853 | 0.9384 | 0.4173 | 0.1521 | 0.3547 | 0.3295 | AFR | EAS | 0.7863 |
| chr22 | 36227315 | rs576522073 | CA | C | DEL | 0.3158 | 0.0566 | 0.2536 | 0.8425 | 0.191 | 0.3712 | EAS | AFR | 0.7859 |
| chr22 | 36147673 | rs132638 | G | C | SNV | 0.6151 | 0.1383 | 0.8061 | 0.9239 | 0.688 | 0.7903 | EAS | AFR | 0.7856 |
| chr22 | 36832863 | rs1961909 | C | T | SNV | 0.4895 | 0.9457 | 0.4194 | 0.165 | 0.3523 | 0.3295 | AFR | EAS | 0.7807 |
| chr22 | 36832234 | rs5756365 | A | G | SNV | 0.4897 | 0.9457 | 0.4194 | 0.165 | 0.3523 | 0.3303 | AFR | EAS | 0.7807 |
| chr22 | 36461594 | rs139986 | T | G | SNV | 0.6921 | 0.9826 | 0.8235 | 0.2026 | 0.812 | 0.5033 | AFR | EAS | 0.7801 |

## Reproducibility

```json
{
  "input": "data/large/nygc30x_chr22_35.6-37.6Mb.sites.vcf.gz",
  "sha256": "5fde57a23e663defa391c9169ebe32d82b2608cdc2d7ae7881a809a1441c73ea",
  "filters": {},
  "panel": null,
  "panel_sha256": null,
  "group_by": "INFO AC_/AN_ tags",
  "reference": "data/large/GRCh38_chr22_35.6-37.6Mb.fa",
  "window_bp": 50000,
  "command": "variantscope stats data/large/nygc30x_chr22_35.6-37.6Mb.sites.vcf.gz --reference data/large/GRCh38_chr22_35.6-37.6Mb.fa --highlight APOL1:36253071-36267531 --highlight MYH9:36281280-36388018 --focus rs73885319,rs60910145,rs143830837 --name 1000 Genomes 30x (NYGC), chr22 35.6-37.6 Mb, sites -o examples/nygc30x_sites",
  "versions": {
    "variantscope": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.5",
    "pandas": "3.1.2",
    "matplotlib": "3.11.2"
  },
  "argv": [
    "stats",
    "data/large/nygc30x_chr22_35.6-37.6Mb.sites.vcf.gz",
    "--reference",
    "data/large/GRCh38_chr22_35.6-37.6Mb.fa",
    "--highlight",
    "APOL1:36253071-36267531",
    "--highlight",
    "MYH9:36281280-36388018",
    "--focus",
    "rs73885319,rs60910145,rs143830837",
    "--name",
    "1000 Genomes 30x (NYGC), chr22 35.6-37.6 Mb, sites",
    "-o",
    "examples/nygc30x_sites"
  ]
}
```
