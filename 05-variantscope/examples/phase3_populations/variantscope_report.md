# VariantScope · 1000 Genomes phase 3, chr22 36-38 Mb, 9 populations

22:36,000,047-37,999,990 · 913 samples · 9 group(s) by population

| variant sites | SNV sites | indel sites | Ts/Tv | multiallelic sites | samples | singletons |
|---|---|---|---|---|---|---|
| **40,675** | **38,493** | **2,175** | **2.51** | **313** | **913** | **37%** |

## What was read

| step | records |
|---|---|
| records read | 64287 |
| no ALT allele in the selected samples | 23612 |
| kept | 40675 |

Each line is one reason a record was dropped, in the order the filters run; 'kept' records feed everything below. Counts are VCF records (sites), not ALT alleles.

## Variant types and substitutions

![overview](plots/overview.png)

| metric | value |
|---|---|
| records | 4.068e+04 |
| alleles | 4.095e+04 |
| snv_sites | 3.849e+04 |
| indel_sites | 2175 |
| mnp_alleles | 0 |
| snv_alleles | 3.864e+04 |
| insertions | 931 |
| deletions | 1345 |
| complex | 2 |
| sv_alleles | 32 |
| star_alleles | 0 |
| multiallelic_sites | 313 |
| multiallelic_snv_sites | 204 |
| positions_with_several_records | 52 |
| ts | 2.762e+04 |
| tv | 1.102e+04 |
| ts_tv | 2.506 |

Ts/Tv counts every SNV ALT allele, as bcftools stats does. Whole-genome human data sit near 2.0–2.1; much lower values point to false-positive calls (random errors give Ts/Tv ≈ 0.5), exomes run near 3.0 because coding CpG sites are transition-rich.

## Indels

![indel_lengths](plots/indel_lengths.png)

2,276 simple insertion/deletion alleles; 1,996 (88%) change the length by a number of bases that is not a multiple of 3 (frameshift if they fall in a coding exon).

## QUAL and FILTER

![qual_filter](plots/qual_filter.png)

## Along the chromosome

![density](plots/density.png)

π: average pairwise differences per kb from biallelic SNVs (unbiased 2p(1−p)·n/(n−1)). Tajima's D < 0 means an excess of rare variants (growth or a recent sweep), > 0 an excess of intermediate ones (balancing selection or population structure). Single windows are noisy.

## Variants of interest

| chrom | pos | id | ref | alt | type | filter | AF | AF_CEU | AF_CHB | AF_FIN | AF_GIH | AF_GWD | AF_JPT | AF_LWK | AF_PEL | AF_YRI |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 22 | 36661906 | rs73885319 | A | G | SNV | PASS | 0.0805 | 0 | 0 | 0 | 0 | 0.2434 | 0 | 0.0556 | 0 | 0.375 |
| 22 | 36662034 | rs60910145 | T | G | SNV | PASS | 0.0805 | 0 | 0 | 0 | 0 | 0.2434 | 0 | 0.0556 | 0 | 0.375 |
| 22 | 36662041 | rs143830837 | AATAATT | A | DEL | PASS | 0.0433 | 0 | 0 | 0 | 0 | 0.1947 | 0 | 0.0909 | 0 | 0.0787 |

## Allele frequencies

![af_spectrum](plots/af_spectrum.png)

| group | singleton | doubleton | rare (<1%) | 1–5% | 5–10% | 10–25% | 25–50% | segregating |
|---|---|---|---|---|---|---|---|---|
| ALL | 14957 | 4058 | 10438 | 4543 | 1784 | 2221 | 2867 | 40951 |
| CEU | 2887 | 935 | 0 | 2116 | 1158 | 1851 | 2583 | 11625 |
| CHB | 2922 | 559 | 0 | 1401 | 952 | 1939 | 1901 | 9867 |
| FIN | 1555 | 537 | 0 | 1984 | 1207 | 1767 | 2750 | 9900 |
| GIH | 3194 | 839 | 0 | 2091 | 893 | 1953 | 2488 | 11564 |
| GWD | 4128 | 1602 | 0 | 4507 | 2199 | 3154 | 2824 | 18549 |
| JPT | 2408 | 625 | 0 | 1318 | 1036 | 1899 | 2026 | 9539 |
| LWK | 3698 | 1961 | 0 | 4456 | 2349 | 3335 | 2823 | 18760 |
| PEL | 3925 | 843 | 0 | 1578 | 690 | 1645 | 2113 | 10919 |
| YRI | 3347 | 1451 | 0 | 4417 | 2238 | 3212 | 2882 | 17733 |

## Samples

![samples](plots/samples.png)

| group | nonref_sites | het | hom_alt | missing_rate | het_hom_ratio | ts_tv | singleton | F_inbreeding |
|---|---|---|---|---|---|---|---|---|
| CEU | 3153 | 2025 | 1108 | 0 | 1.859 | 2.384 | 16 | 0.0117 |
| CHB | 2986 | 1645 | 1339 | 0 | 1.253 | 2.415 | 19 | -0.0037 |
| FIN | 3183 | 2095 | 1139 | 0 | 1.831 | 2.396 | 6 | -0.0158 |
| GIH | 3125 | 1949 | 1218 | 0 | 1.638 | 2.402 | 16 | 0.0111 |
| GWD | 4235 | 2740 | 1520 | 0 | 1.83 | 2.289 | 16 | 0.0071 |
| JPT | 2978 | 1666 | 1376 | 0 | 1.226 | 2.398 | 14 | 0.0081 |
| LWK | 4310 | 2859 | 1477 | 0 | 1.956 | 2.302 | 18 | -0.0147 |
| PEL | 2855 | 1605 | 1264 | 0 | 1.25 | 2.432 | 16 | 0.0481 |
| YRI | 4324 | 2823 | 1552 | 0 | 1.807 | 2.317 | 14 | -0.0187 |

Medians per group; the full table is samples.tsv. F compares each sample's homozygosity with the expectation from its own group's allele frequencies (as PLINK --het does); it is only meaningful over many sites, so treat it as a sanity check for a region of a few Mb.

## Groups compared

| group | samples | segregating_alleles | private_alleles | singletons | common_alleles_5pct | ts_tv | pi_per_kb | mean_het_per_sample | mean_nonref_sites | median_F |
|---|---|---|---|---|---|---|---|---|---|---|
| CEU | 99 | 11530 | 1907 | 2880 | 5592 | 2.469 | 0.8758 | 2019 | 3153 | 0.0117 |
| CHB | 103 | 9674 | 2420 | 2872 | 4792 | 2.521 | 0.7054 | 1672 | 3003 | -0.0037 |
| FIN | 99 | 9800 | 988 | 1550 | 5724 | 2.495 | 0.887 | 2059 | 3216 | -0.0158 |
| GIH | 103 | 11458 | 3035 | 3164 | 5334 | 2.434 | 0.8489 | 1942 | 3146 | 0.0111 |
| GWD | 113 | 18414 | 2952 | 4104 | 8177 | 2.456 | 1.189 | 2730 | 4264 | 0.0071 |
| JPT | 104 | 9312 | 2000 | 2401 | 4961 | 2.436 | 0.7216 | 1672 | 2999 | 0.0081 |
| LWK | 99 | 18622 | 3328 | 3672 | 8507 | 2.478 | 1.229 | 2858 | 4338 | -0.0147 |
| PEL | 85 | 10794 | 1577 | 3902 | 4448 | 2.445 | 0.7185 | 1653 | 2905 | 0.0481 |
| YRI | 108 | 17547 | 2062 | 3328 | 8332 | 2.407 | 1.196 | 2754 | 4322 | -0.0187 |

![fst](plots/fst.png)

Hudson's F_ST, ratio of averages over biallelic SNVs (Bhatia et al. 2013).

| groups_carrying | alleles |
|---|---|
| 1 | 20269 |
| 2 | 5239 |
| 3 | 5869 |
| 4 | 1900 |
| 5 | 811 |
| 6 | 426 |
| 7 | 844 |
| 8 | 354 |
| 9 | 5239 |

Number of groups in which each ALT allele was seen: most alleles private to one group are rare.

![top_differentiated](plots/top_differentiated.png)

| chrom | pos | id | ref | alt | type | AF | AF_CEU | AF_CHB | AF_FIN | AF_GIH | AF_GWD | AF_JPT | AF_LWK | AF_PEL | AF_YRI | max_af_group | min_af_group | delta_af |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 22 | 37004171 | rs5756259 | C | T | SNV | 0.58 | 0.7121 | 0.9806 | 0.7475 | 0.7087 | 0.1195 | 0.9567 | 0.0606 | 0.8824 | 0.1574 | CHB | LWK | 0.92 |
| 22 | 37342378 | rs131848 | A | C | SNV | 0.4715 | 0.2424 | 0.0583 | 0.2121 | 0.4175 | 0.9027 | 0.1394 | 0.9747 | 0.2471 | 0.9491 | LWK | CHB | 0.9165 |
| 22 | 36615183 | rs132753 | T | C | SNV | 0.3352 | 0.2172 | 0.8786 | 0.2525 | 0.466 | 0.0177 | 0.9038 | 0 | 0.2941 | 0 | JPT | LWK | 0.9038 |
| 22 | 36919447 | rs2076084 | C | T | SNV | 0.4545 | 0.2172 | 0.1214 | 0.2727 | 0.3204 | 0.9027 | 0.2067 | 0.8788 | 0.0706 | 0.9676 | YRI | PEL | 0.897 |
| 22 | 36556964 | rs916334 | C | T | SNV | 0.4151 | 0.3788 | 0.9029 | 0.3939 | 0.4078 | 0.0221 | 0.8462 | 0.0505 | 0.8294 | 0.0139 | CHB | YRI | 0.889 |
| 22 | 36542131 | rs132630 | C | A | SNV | 0.3691 | 0.2929 | 0.8835 | 0.3333 | 0.3107 | 0.0088 | 0.7837 | 0.0051 | 0.8118 | 0 | CHB | YRI | 0.8835 |
| 22 | 36553181 | rs132649 | A | G | SNV | 0.3877 | 0.3333 | 0.8786 | 0.3737 | 0.3883 | 0.0133 | 0.7885 | 0 | 0.8235 | 0 | CHB | LWK | 0.8786 |
| 22 | 37569796 | rs5756534 | G | T | SNV | 0.6747 | 0.9091 | 0.9951 | 0.8081 | 0.8883 | 0.1239 | 1 | 0.2071 | 0.9706 | 0.287 | JPT | GWD | 0.8761 |
| 22 | 36557500 | rs132654 | C | T | SNV | 0.4113 | 0.3737 | 0.8883 | 0.3889 | 0.4078 | 0.0221 | 0.8365 | 0.0505 | 0.8294 | 0.0139 | CHB | YRI | 0.8745 |
| 22 | 37171611 | rs2009667 | A | G | SNV | 0.4107 | 0.6061 | 0.8883 | 0.5455 | 0.4515 | 0.0442 | 0.7692 | 0.0152 | 0.4059 | 0.0185 | CHB | LWK | 0.8732 |
| 22 | 36633564 | rs916263 | T | C | SNV | 0.6747 | 0.7778 | 0.1311 | 0.7677 | 0.568 | 0.9867 | 0.1298 | 0.9949 | 0.7 | 1 | YRI | JPT | 0.8702 |
| 22 | 36633836 | rs916264 | A | C | SNV | 0.6747 | 0.7778 | 0.1311 | 0.7677 | 0.568 | 0.9867 | 0.1298 | 0.9949 | 0.7 | 1 | YRI | JPT | 0.8702 |
| 22 | 36542051 | rs74737066 | A | T | SNV | 0.3735 | 0.2929 | 0.8835 | 0.3333 | 0.3107 | 0.0265 | 0.7788 | 0.0152 | 0.8118 | 0.0139 | CHB | YRI | 0.8696 |
| 22 | 36542057 | rs132629 | T | A | SNV | 0.3735 | 0.2929 | 0.8835 | 0.3333 | 0.3107 | 0.0265 | 0.7788 | 0.0152 | 0.8118 | 0.0139 | CHB | YRI | 0.8696 |
| 22 | 36605725 | rs132748 | A | G | SNV | 0.5383 | 0.5758 | 0.9709 | 0.6465 | 0.8592 | 0.1239 | 0.9423 | 0.1717 | 0.4941 | 0.1019 | CHB | YRI | 0.869 |
| 22 | 36634217 | rs762965 | T | C | SNV | 0.6763 | 0.7778 | 0.1359 | 0.7677 | 0.568 | 0.9867 | 0.1394 | 0.9949 | 0.7 | 1 | YRI | CHB | 0.8641 |
| 22 | 36567011 | rs132669 | C | T | SNV | 0.3976 | 0.3333 | 0.8641 | 0.4293 | 0.4417 | 0.0133 | 0.7837 | 0 | 0.8235 | 0 | CHB | LWK | 0.8641 |
| 22 | 36551158 | rs132647 | T | C | SNV | 0.3795 | 0.2929 | 0.8786 | 0.3333 | 0.2767 | 0.0885 | 0.7885 | 0.0152 | 0.8176 | 0.0231 | CHB | LWK | 0.8635 |
| 22 | 37329111 | rs1534880 | G | C | SNV | 0.4348 | 0.4293 | 0.7913 | 0.5354 | 0.3301 | 0.0885 | 0.9183 | 0.0556 | 0.7529 | 0.1019 | JPT | LWK | 0.8627 |
| 22 | 36562951 | rs132662 | G | A | SNV | 0.3987 | 0.3384 | 0.8592 | 0.4394 | 0.4417 | 0.0133 | 0.7837 | 0 | 0.8235 | 0 | CHB | LWK | 0.8592 |
| 22 | 36559437 | rs132659 | C | T | SNV | 0.4069 | 0.3838 | 0.8544 | 0.4495 | 0.4466 | 0.0177 | 0.774 | 0.0051 | 0.8471 | 0 | CHB | YRI | 0.8544 |
| 22 | 36603014 | rs132741 | A | C | SNV | 0.5175 | 0.5657 | 0.9466 | 0.6212 | 0.8592 | 0.0973 | 0.9279 | 0.096 | 0.4882 | 0.0972 | CHB | LWK | 0.8506 |
| 22 | 36564715 | rs132666 | A | C | SNV | 0.4124 | 0.3384 | 0.8641 | 0.4394 | 0.4417 | 0.0841 | 0.7837 | 0.0152 | 0.8235 | 0.0231 | CHB | LWK | 0.8489 |
| 22 | 36564722 | rs58967433 | ACATCAGGAACCCTGCATAGTTAAAGAATGAGGCCAATTT | A | DEL | 0.4135 | 0.3384 | 0.8641 | 0.4394 | 0.4417 | 0.0885 | 0.7837 | 0.0152 | 0.8235 | 0.0278 | CHB | LWK | 0.8489 |
| 22 | 36422904 | rs916333 | T | C | SNV | 0.3604 | 0.0909 | 0.0777 | 0.1263 | 0.1165 | 0.8274 | 0.0673 | 0.8485 | 0.0588 | 0.9074 | YRI | PEL | 0.8486 |

![pca](plots/pca.png)

## Reproducibility

```json
{
  "input": "data/large/phase3_chr22_36-38Mb.vcf.gz",
  "sha256": "684a0c6c7223e3b7c4c070973c83fbbf79ba2f6eb6e1cf4ea7933bad03a0eaa9",
  "filters": {},
  "panel": "data/1000g_phase3.panel",
  "panel_sha256": "b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858",
  "group_by": "population",
  "reference": null,
  "window_bp": 50000,
  "command": "variantscope stats data/large/phase3_chr22_36-38Mb.vcf.gz --panel data/1000g_phase3.panel --group-by population --groups YRI,LWK,GWD,CEU,FIN,CHB,JPT,GIH,PEL --highlight APOL1:36649117-36663577 --focus rs73885319,rs60910145,rs143830837 --name 1000 Genomes phase 3, chr22 36-38 Mb, 9 populations -o examples/phase3_populations",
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
    "--group-by",
    "population",
    "--groups",
    "YRI,LWK,GWD,CEU,FIN,CHB,JPT,GIH,PEL",
    "--highlight",
    "APOL1:36649117-36663577",
    "--focus",
    "rs73885319,rs60910145,rs143830837",
    "--name",
    "1000 Genomes phase 3, chr22 36-38 Mb, 9 populations",
    "-o",
    "examples/phase3_populations"
  ]
}
```
