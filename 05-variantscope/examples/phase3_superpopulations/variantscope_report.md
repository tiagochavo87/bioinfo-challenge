# VariantScope · 1000 Genomes phase 3, chr22 36-38 Mb

22:36,000,047-37,999,998 · 2,504 samples · 5 group(s) by superpopulation

| variant sites | SNV sites | indel sites | Ts/Tv | multiallelic sites | samples | singletons |
|---|---|---|---|---|---|---|
| **64,116** | **61,783** | **2,324** | **2.47** | **318** | **2,504** | **41%** |

## What was read

| step | records |
|---|---|
| records read | 64287 |
| no ALT allele in the selected samples | 171 |
| kept | 64116 |

Each line is one reason a record was dropped, in the order the filters run; 'kept' records feed everything below. Counts are VCF records (sites), not ALT alleles.

## Variant types and substitutions

![overview](plots/overview.png)

| metric | value |
|---|---|
| records | 6.412e+04 |
| alleles | 6.446e+04 |
| snv_sites | 6.178e+04 |
| indel_sites | 2324 |
| mnp_alleles | 0 |
| snv_alleles | 6.199e+04 |
| insertions | 969 |
| deletions | 1458 |
| complex | 2 |
| sv_alleles | 42 |
| star_alleles | 0 |
| multiallelic_sites | 318 |
| multiallelic_snv_sites | 206 |
| positions_with_several_records | 73 |
| ts | 4.412e+04 |
| tv | 1.787e+04 |
| ts_tv | 2.469 |

Ts/Tv counts every SNV ALT allele, as bcftools stats does. Whole-genome human data sit near 2.0–2.1; much lower values point to false-positive calls (random errors give Ts/Tv ≈ 0.5), exomes run near 3.0 because coding CpG sites are transition-rich.

## Indels

![indel_lengths](plots/indel_lengths.png)

2,427 simple insertion/deletion alleles; 2,126 (88%) change the length by a number of bases that is not a multiple of 3 (frameshift if they fall in a coding exon).

## QUAL and FILTER

![qual_filter](plots/qual_filter.png)

## Along the chromosome

![density](plots/density.png)

π: average pairwise differences per kb from biallelic SNVs (unbiased 2p(1−p)·n/(n−1)). Tajima's D < 0 means an excess of rare variants (growth or a recent sweep), > 0 an excess of intermediate ones (balancing selection or population structure). Single windows are noisy.

## Variants of interest

| chrom | pos | id | ref | alt | type | filter | AF | AF_AFR | AF_AMR | AF_EAS | AF_EUR | AF_SAS |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 22 | 36661906 | rs73885319 | A | G | SNV | PASS | 0.0697 | 0.2595 | 0.0086 | 0 | 0 | 0 |
| 22 | 36662034 | rs60910145 | T | G | SNV | PASS | 0.0695 | 0.2587 | 0.0086 | 0 | 0 | 0 |
| 22 | 36662041 | rs143830837 | AATAATT | A | DEL | PASS | 0.0351 | 0.1286 | 0.0086 | 0 | 0 | 0 |

## Allele frequencies

![af_spectrum](plots/af_spectrum.png)

| group | singleton | doubleton | rare (<1%) | 1–5% | 5–10% | 10–25% | 25–50% | segregating |
|---|---|---|---|---|---|---|---|---|
| ALL | 26683 | 7387 | 19457 | 4551 | 1412 | 2102 | 2795 | 64462 |
| AFR | 9682 | 3006 | 6673 | 5161 | 2107 | 3302 | 2840 | 32863 |
| AMR | 7609 | 2309 | 3289 | 3396 | 1107 | 1888 | 2530 | 22218 |
| EAS | 8250 | 1753 | 2515 | 1416 | 1195 | 1859 | 1801 | 18939 |
| EUR | 7744 | 1611 | 2841 | 2359 | 1224 | 1760 | 2708 | 20333 |
| SAS | 8010 | 2167 | 3545 | 2247 | 990 | 1897 | 2532 | 21478 |

## Samples

![samples](plots/samples.png)

| group | nonref_sites | het | hom_alt | missing_rate | het_hom_ratio | ts_tv | singleton | F_inbreeding |
|---|---|---|---|---|---|---|---|---|
| AFR | 4274 | 2797 | 1510 | 0 | 1.877 | 2.303 | 9 | -0.0004 |
| AMR | 3155 | 2010 | 1169 | 0 | 1.725 | 2.401 | 9 | 0.0283 |
| EAS | 2960 | 1626 | 1356 | 0 | 1.204 | 2.404 | 11 | 0.0105 |
| EUR | 3202 | 2062 | 1142 | 0 | 1.802 | 2.382 | 8 | 0.0043 |
| SAS | 3167 | 1953 | 1218 | 0 | 1.599 | 2.412 | 11 | 0.0185 |

Medians per group; the full table is samples.tsv. F compares each sample's homozygosity with the expectation from its own group's allele frequencies (as PLINK --het does); it is only meaningful over many sites, so treat it as a sanity check for a region of a few Mb.

## Groups compared

| group | samples | segregating_alleles | private_alleles | singletons | common_alleles_5pct | ts_tv | pi_per_kb | mean_het_per_sample | mean_nonref_sites | median_F |
|---|---|---|---|---|---|---|---|---|---|---|
| AFR | 661 | 32771 | 14658 | 9674 | 8249 | 2.511 | 1.212 | 2762 | 4262 | -0.0004 |
| AMR | 347 | 22128 | 4008 | 7602 | 5525 | 2.474 | 0.8901 | 1998 | 3180 | 0.0283 |
| EAS | 504 | 18789 | 9001 | 8189 | 4855 | 2.495 | 0.7062 | 1631 | 2978 | 0.0105 |
| EUR | 503 | 20247 | 5465 | 7740 | 5692 | 2.499 | 0.8924 | 2048 | 3207 | 0.0043 |
| SAS | 489 | 21388 | 8621 | 8003 | 5419 | 2.567 | 0.8558 | 1940 | 3162 | 0.0185 |

![fst](plots/fst.png)

Hudson's F_ST, ratio of averages over biallelic SNVs (Bhatia et al. 2013).

| groups_carrying | alleles |
|---|---|
| 1 | 41753 |
| 2 | 9786 |
| 3 | 3991 |
| 4 | 2127 |
| 5 | 6805 |

Number of groups in which each ALT allele was seen: most alleles private to one group are rare.

![top_differentiated](plots/top_differentiated.png)

| chrom | pos | id | ref | alt | type | AF | AF_AFR | AF_AMR | AF_EAS | AF_EUR | AF_SAS | max_af_group | min_af_group | delta_af |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 22 | 36615183 | rs132753 | T | C | SNV | 0.3548 | 0.025 | 0.2896 | 0.8849 | 0.2247 | 0.4346 | EAS | AFR | 0.86 |
| 22 | 36633564 | rs916263 | T | C | SNV | 0.6506 | 0.9758 | 0.7046 | 0.131 | 0.7724 | 0.5828 | AFR | EAS | 0.8448 |
| 22 | 36633836 | rs916264 | A | C | SNV | 0.6512 | 0.9758 | 0.7075 | 0.1319 | 0.7724 | 0.5828 | AFR | EAS | 0.8438 |
| 22 | 36634217 | rs762965 | T | C | SNV | 0.6522 | 0.975 | 0.7089 | 0.1379 | 0.7734 | 0.5808 | AFR | EAS | 0.8371 |
| 22 | 37342378 | rs131848 | A | C | SNV | 0.4403 | 0.9085 | 0.3141 | 0.0734 | 0.2624 | 0.4581 | AFR | EAS | 0.8351 |
| 22 | 36593238 | rs132709 | A | T | SNV | 0.5325 | 0.0537 | 0.5994 | 0.881 | 0.5596 | 0.7454 | EAS | AFR | 0.8272 |
| 22 | 36542131 | rs132630 | C | A | SNV | 0.396 | 0.0212 | 0.5317 | 0.8304 | 0.2903 | 0.4673 | EAS | AFR | 0.8092 |
| 22 | 36603014 | rs132741 | A | C | SNV | 0.5453 | 0.1112 | 0.5375 | 0.9196 | 0.5557 | 0.7413 | EAS | AFR | 0.8084 |
| 22 | 36553181 | rs132649 | A | G | SNV | 0.4209 | 0.0242 | 0.5605 | 0.8274 | 0.336 | 0.5266 | EAS | AFR | 0.8032 |
| 22 | 36605725 | rs132748 | A | G | SNV | 0.5643 | 0.146 | 0.5576 | 0.9474 | 0.5646 | 0.7393 | EAS | AFR | 0.8014 |
| 22 | 36631691 | rs2157250 | G | A | SNV | 0.635 | 0.9319 | 0.7046 | 0.1359 | 0.7694 | 0.5603 | AFR | EAS | 0.796 |
| 22 | 36542057 | rs132629 | T | A | SNV | 0.4012 | 0.0363 | 0.536 | 0.8284 | 0.2913 | 0.4714 | EAS | AFR | 0.7921 |
| 22 | 36542051 | rs74737066 | A | T | SNV | 0.4012 | 0.0363 | 0.536 | 0.8284 | 0.2913 | 0.4714 | EAS | AFR | 0.7921 |
| 22 | 37004171 | rs5756259 | C | T | SNV | 0.6276 | 0.1747 | 0.7378 | 0.9653 | 0.7018 | 0.7372 | EAS | AFR | 0.7905 |
| 22 | 36567011 | rs132669 | C | T | SNV | 0.4231 | 0.0234 | 0.5706 | 0.8105 | 0.3499 | 0.5348 | EAS | AFR | 0.7871 |
| 22 | 36556964 | rs916334 | C | T | SNV | 0.4509 | 0.0545 | 0.5965 | 0.8403 | 0.3897 | 0.545 | EAS | AFR | 0.7858 |
| 22 | 36562951 | rs132662 | G | A | SNV | 0.4255 | 0.0242 | 0.572 | 0.8085 | 0.3579 | 0.5389 | EAS | AFR | 0.7843 |
| 22 | 36787930 | rs11703137 | A | G | SNV | 0.3207 | 0.0151 | 0.1527 | 0.7956 | 0.174 | 0.5143 | EAS | AFR | 0.7805 |
| 22 | 36758597 | rs136212 | A | G | SNV | 0.6709 | 0.9834 | 0.7954 | 0.2034 | 0.7893 | 0.5204 | AFR | EAS | 0.78 |
| 22 | 37221090 | rs111065150 | T | C | SNV | 0.4712 | 0.9319 | 0.4193 | 0.1548 | 0.3529 | 0.3333 | AFR | EAS | 0.7772 |
| 22 | 37228277 | rs5756365 | A | G | SNV | 0.4752 | 0.941 | 0.4179 | 0.1657 | 0.3499 | 0.3344 | AFR | EAS | 0.7753 |
| 22 | 37228906 | rs1961909 | C | T | SNV | 0.475 | 0.941 | 0.4179 | 0.1657 | 0.3499 | 0.3333 | AFR | EAS | 0.7753 |
| 22 | 36857641 | rs139986 | T | G | SNV | 0.6783 | 0.9811 | 0.8285 | 0.2073 | 0.8131 | 0.5092 | AFR | EAS | 0.7737 |
| 22 | 36543721 | rs132638 | G | C | SNV | 0.6274 | 0.1452 | 0.7968 | 0.9187 | 0.6968 | 0.7873 | EAS | AFR | 0.7734 |
| 22 | 36559437 | rs132659 | C | T | SNV | 0.4387 | 0.0272 | 0.5965 | 0.8006 | 0.3887 | 0.5613 | EAS | AFR | 0.7734 |

![pca](plots/pca.png)

## Self-check against INFO tags

| tag | alleles | max_abs_diff |
|---|---|---|
| AF | 64462 | 4.984e-07 |
| AFR_AF | 64462 | 4.992e-05 |
| AMR_AF | 64462 | 4.986e-05 |
| EAS_AF | 64462 | 4.921e-05 |
| EUR_AF | 64462 | 4.99e-05 |
| SAS_AF | 64462 | 4.99e-05 |

Frequencies recomputed from the genotypes, compared with the AF tags the file ships with (1000 Genomes rounds them to 4 significant digits, so differences up to 5e-5 are rounding).

## Reproducibility

```json
{
  "input": "data/large/phase3_chr22_36-38Mb.vcf.gz",
  "sha256": "684a0c6c7223e3b7c4c070973c83fbbf79ba2f6eb6e1cf4ea7933bad03a0eaa9",
  "filters": {},
  "panel": "data/1000g_phase3.panel",
  "panel_sha256": "b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858",
  "group_by": "superpopulation",
  "reference": null,
  "window_bp": 50000,
  "command": "variantscope stats data/large/phase3_chr22_36-38Mb.vcf.gz --panel data/1000g_phase3.panel --highlight APOL1:36649117-36663577 --highlight MYH9:36677327-36784063 --focus rs73885319,rs60910145,rs143830837 --name 1000 Genomes phase 3, chr22 36-38 Mb -o examples/phase3_superpopulations",
  "versions": {
    "variantscope": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.5",
    "pandas": "3.1.2",
    "matplotlib": "3.11.2"
  },
  "argv": [
    "stats",
    "data/large/phase3_chr22_36-38Mb.vcf.gz",
    "--panel",
    "data/1000g_phase3.panel",
    "--highlight",
    "APOL1:36649117-36663577",
    "--highlight",
    "MYH9:36677327-36784063",
    "--focus",
    "rs73885319,rs60910145,rs143830837",
    "--name",
    "1000 Genomes phase 3, chr22 36-38 Mb",
    "-o",
    "examples/phase3_superpopulations"
  ]
}
```
