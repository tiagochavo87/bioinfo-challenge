# PromoterScan · promoter architecture · hg38 RefSeq protein-coding promoters, JASPAR 2024 vertebrates

19,094 promoters, -1000 to +500 bp around the TSS · 879 motifs from JASPAR2024_CORE_vertebrates_nr.jaspar

| promoters | HCP / ICP / LCP | TSS inside a CpG island | motifs scanned | enriched vs shuffled | with a preferred position | TATA at -30: LCP vs HCP |
|---|---|---|---|---|---|---|
| **19,094** | **64 / 15 / 22 %** | **67 %** | **879** | **523** | **402** | **4.8 vs 0.7 %** |

## 1. Two kinds of promoters

Each promoter is classed by its best 500-bp window (Weber et al. 2007): HCP when some window has CpG o/e > 0.75 and GC > 55 %, LCP when no window reaches o/e 0.48, ICP in between. CpG islands are called inside each promoter with the Takai & Jones 2002 (>=500 bp, GC >= 55 %, o/e >= 0.65) rules.

![cpg_classes](plots/cpg_classes.png)

![tss_profiles](plots/tss_profiles.png)

## 2. Motifs over-represented in promoters

Every motif is scanned on both strands of the promoters and of one dinucleotide-shuffled copy of each promoter, which keeps GC content and CpG depletion but destroys real binding sites. Overlapping sites of one motif count once. Fold change compares site counts; q-values are Benjamini–Hochberg over motifs. Repeats (soft-masked, lower-case bases) are left out of both, so a transposon family that carries a motif at a fixed distance from the TSS does not pass for a promoter element.

![enrichment_volcano](plots/enrichment_volcano.png)

| motif | tf | family | sites | seqs | sites_shuffled | seqs_shuffled | fold | log2_fold | pct_promoters | pct_shuffled | p_sites | p_promoters | q_sites | direction |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| MA0740.2 | KLF14 | Three-zinc finger Kruppel-related | 26225 | 11783 | 9825 | 6743 | 2.669 | 1.416 | 61.71 | 35.31 | 0 | 0 | 0 | enriched |
| MA0609.3 | CREM | CREB-related factors | 2500 | 2285 | 956 | 928 | 2.613 | 1.386 | 11.97 | 4.86 | 2.981e-157 | 6.845e-142 | 2.259e-156 | enriched |
| MA0526.5 | USF2 | bHLH-ZIP | 2109 | 1851 | 823 | 798 | 2.561 | 1.357 | 9.694 | 4.179 | 9.624e-129 | 3.488e-102 | 5.916e-128 | enriched |
| MA1511.2 | KLF10 | Three-zinc finger Kruppel-related | 26482 | 11786 | 10342 | 6904 | 2.56 | 1.356 | 61.73 | 36.16 | 0 | 0 | 0 | enriched |
| MA1959.2 | KLF7 | Three-zinc finger Kruppel-related | 17341 | 9145 | 6791 | 5000 | 2.553 | 1.352 | 47.89 | 26.19 | 0 | 0 | 0 | enriched |
| MA0493.3 | KLF1 | Three-zinc finger Kruppel-related | 22308 | 11040 | 8737 | 6209 | 2.553 | 1.352 | 57.82 | 32.52 | 0 | 0 | 0 | enriched |
| MA1513.2 | KLF15 | Three-zinc finger Kruppel-related | 19169 | 9684 | 7546 | 5422 | 2.54 | 1.345 | 50.72 | 28.4 | 0 | 0 | 0 | enriched |
| MA0742.2 | KLF12 | Three-zinc finger Kruppel-related | 26286 | 11500 | 10375 | 6828 | 2.533 | 1.341 | 60.23 | 35.76 | 0 | 0 | 0 | enriched |
| MA0746.3 | SP3 | Three-zinc finger Kruppel-related | 17215 | 9531 | 6967 | 5363 | 2.471 | 1.305 | 49.92 | 28.09 | 0 | 0 | 0 | enriched |
| MA1721.2 | ZNF93 | More than 3 adjacent zinc fingers | 14525 | 8649 | 5900 | 4630 | 2.462 | 1.3 | 45.3 | 24.25 | 0 | 0 | 0 | enriched |
| MA0516.3 | SP2 | Three-zinc finger Kruppel-related | 28230 | 11840 | 11535 | 7266 | 2.447 | 1.291 | 62.01 | 38.05 | 0 | 0 | 0 | enriched |
| MA0605.3 | ATF3 | Fos-related | 2374 | 2165 | 999 | 962 | 2.375 | 1.248 | 11.34 | 5.038 | 2.415e-127 | 4.361e-114 | 1.464e-126 | enriched |
| MA0079.5 | SP1 | Three-zinc finger Kruppel-related | 28167 | 12004 | 11881 | 7520 | 2.371 | 1.245 | 62.87 | 39.38 | 0 | 0 | 0 | enriched |
| MA0599.1 | KLF5 | Three-zinc finger Kruppel-related | 28775 | 12564 | 12246 | 7997 | 2.35 | 1.232 | 65.8 | 41.88 | 0 | 0 | 0 | enriched |
| MA1564.2 | SP9 | Three-zinc finger Kruppel-related | 16368 | 9352 | 7007 | 5338 | 2.336 | 1.224 | 48.98 | 27.96 | 0 | 0 | 0 | enriched |
| MA1475.2 | CREB3L4 | CREB-related factors | 2329 | 2122 | 1001 | 980 | 2.325 | 1.217 | 11.11 | 5.133 | 2.884e-120 | 1.595e-103 | 1.615e-119 | enriched |
| MA1139.2 | FOSL2::JUNB | Fos-related; Jun-related | 2372 | 2165 | 1027 | 981 | 2.308 | 1.207 | 11.34 | 5.138 | 8.451e-121 | 7.431e-110 | 4.762e-120 | enriched |
| MA0685.2 | SP4 | Three-zinc finger Kruppel-related | 29477 | 12557 | 13114 | 8336 | 2.248 | 1.168 | 65.76 | 43.66 | 0 | 0 | 0 | enriched |
| MA0664.2 | MLXIPL | bHLH-ZIP | 2652 | 2301 | 1183 | 1142 | 2.241 | 1.164 | 12.05 | 5.981 | 2.157e-127 | 9.08e-97 | 1.317e-126 | enriched |
| MA1129.1 | FOSL1::JUN | Fos-related; Jun-related | 2235 | 2059 | 1005 | 968 | 2.223 | 1.152 | 10.78 | 5.07 | 5.711e-106 | 1.181e-96 | 2.885e-105 | enriched |
| MA2328.1 | ZBED4 | BED zinc finger factors | 18915 | 9387 | 8529 | 5670 | 2.218 | 1.149 | 49.16 | 29.7 | 0 | 0 | 0 | enriched |
| MA0834.2 | ATF7 | Jun-related | 2456 | 2240 | 1125 | 1087 | 2.182 | 1.126 | 11.73 | 5.693 | 4.757e-112 | 7.508e-99 | 2.504e-111 | enriched |
| MA1961.2 | PATZ1 | Factors with multiple dispersed zinc fingers | 33636 | 12787 | 15533 | 8726 | 2.165 | 1.115 | 66.97 | 45.7 | 0 | 0 | 0 | enriched |
| MA0608.1 | Creb3l2 | CREB-related factors | 2655 | 2361 | 1230 | 1175 | 2.158 | 1.109 | 12.37 | 6.154 | 3.291e-118 | 7.14e-99 | 1.808e-117 | enriched |
| MA1512.2 | KLF11 | Three-zinc finger Kruppel-related | 12001 | 8011 | 5596 | 4585 | 2.144 | 1.101 | 41.96 | 24.01 | 0 | 5.006e-307 | 0 | enriched |
| MA0840.2 | Creb5 | CREB-related factors | 2701 | 2449 | 1265 | 1201 | 2.134 | 1.094 | 12.83 | 6.29 | 1.576e-117 | 2.428e-106 | 8.605e-117 | enriched |
| MA0656.2 | JDP2 | Fos-related | 2829 | 2567 | 1334 | 1275 | 2.12 | 1.084 | 13.44 | 6.677 | 2.973e-121 | 9.161e-109 | 1.719e-120 | enriched |
| MA0506.3 | Nrf1 |  | 8141 | 5793 | 3864 | 3242 | 2.107 | 1.075 | 30.34 | 16.98 | 0 | 3.113e-209 | 0 | enriched |
| MA1951.2 | FOS | Fos-related | 2832 | 2541 | 1347 | 1288 | 2.102 | 1.072 | 13.31 | 6.746 | 3.736e-119 | 1.295e-102 | 2.065e-118 | enriched |
| MA1136.1 | FOSB::JUNB | Fos-related; Jun-related | 2480 | 2265 | 1186 | 1138 | 2.09 | 1.064 | 11.86 | 5.96 | 2.402e-103 | 1.698e-92 | 1.193e-102 | enriched |

Sorted by fold change; motifs found in fewer than 1 % of promoters are listed too.

## 3. Motifs with a preferred position

Sites of a motif that matters for transcription initiation pile up at a fixed distance from the TSS. For each motif, windows of 20, 50 and 100 bp are slid along the promoter and the window with the most sites beyond a uniform spread is reported (binomial test, Bonferroni over windows).

![positional_heatmap](plots/positional_heatmap.png)

![key_motifs_by_position](plots/key_motifs_by_position.png)

![key_motif_logos](plots/key_motif_logos.png)

| motif | tf | family | sites | median_position | peak | window | sites_in_window | expected | enrichment | p_position | q_position |
|---|---|---|---|---|---|---|---|---|---|---|---|
| MA0076.3 | ELK4 | Ets-related | 7490 | -18.5 | -0.5 | 40 | 1259 | 559.3 | 2.251 | 7.469e-181 | 6.109e-178 |
| MA0516.3 | SP2 | Three-zinc finger Kruppel-related | 28230 | -54.5 | -30.5 | 40 | 2930 | 1753 | 1.671 | 5.691e-178 | 2.328e-175 |
| MA0750.3 | ZBTB7A | More than 3 adjacent zinc fingers | 7922 | -17.5 | -0.5 | 40 | 1270 | 579.3 | 2.192 | 2.097e-171 | 5.717e-169 |
| MA0685.2 | SP4 | Three-zinc finger Kruppel-related | 29477 | -66.5 | -30.5 | 40 | 2833 | 1699 | 1.667 | 2.028e-170 | 4.147e-168 |
| MA0742.2 | KLF12 | Three-zinc finger Kruppel-related | 26286 | -54.5 | -30.5 | 40 | 2690 | 1601 | 1.68 | 1.605e-166 | 2.625e-164 |
| MA0740.2 | KLF14 | Three-zinc finger Kruppel-related | 26225 | -64.5 | -30.5 | 40 | 2605 | 1544 | 1.687 | 1.675e-163 | 2.283e-161 |
| MA1511.2 | KLF10 | Three-zinc finger Kruppel-related | 26482 | -58.5 | -30.5 | 40 | 2669 | 1596 | 1.673 | 1.688e-162 | 1.972e-160 |
| MA0599.1 | KLF5 | Three-zinc finger Kruppel-related | 28775 | -76 | -30 | 40 | 2632 | 1576 | 1.67 | 2.239e-159 | 2.29e-157 |
| MA0746.3 | SP3 | Three-zinc finger Kruppel-related | 17215 | -69.5 | -29.5 | 40 | 2100 | 1178 | 1.782 | 2.716e-159 | 2.468e-157 |
| MA2329.1 | ZBTB11 | More than 3 adjacent zinc fingers | 7435 | -18.5 | -0.5 | 40 | 1162 | 532.3 | 2.183 | 3.683e-155 | 3.012e-153 |
| MA0759.3 | ELK3 | Ets-related | 5068 | -14 | -0.5 | 40 | 1007 | 437.2 | 2.303 | 2.394e-152 | 1.78e-150 |
| MA0098.4 | ETS1 | Ets-related | 5241 | -32.5 | -0.5 | 40 | 913 | 384 | 2.378 | 4.19e-148 | 2.856e-146 |
| MA2340.1 | Zbtb2 | Factors with multiple dispersed zinc fingers | 5529 | -16 | 0 | 40 | 1004 | 442.5 | 2.269 | 9.552e-147 | 6.01e-145 |
| MA0156.4 | FEV | Ets-related | 4744 | -19.5 | 4.5 | 40 | 928 | 395.5 | 2.346 | 3.014e-146 | 1.761e-144 |
| MA0028.3 | ELK1 | Ets-related | 4981 | -15.5 | -0.5 | 40 | 959 | 418.7 | 2.291 | 3.239e-143 | 1.766e-141 |
| MA0641.1 | ELF4 | Ets-related | 6228 | -25 | 1 | 40 | 982 | 433.8 | 2.264 | 9.907e-143 | 5.065e-141 |
| MA1961.2 | PATZ1 | Factors with multiple dispersed zinc fingers | 33636 | -53.5 | -34.5 | 40 | 2863 | 1805 | 1.586 | 1.211e-141 | 5.827e-140 |
| MA0764.4 | ETV4 | Ets-related | 4739 | -16.5 | -0.5 | 40 | 927 | 400.7 | 2.314 | 1.403e-141 | 6.374e-140 |
| MA1959.2 | KLF7 | Three-zinc finger Kruppel-related | 17341 | -56 | -31 | 40 | 1989 | 1138 | 1.748 | 1.814e-141 | 7.809e-140 |
| MA0765.4 | ETV5 | Ets-related | 4390 | -13.5 | -0.5 | 40 | 888 | 379.8 | 2.338 | 8.786e-139 | 3.594e-137 |
| MA1483.3 | ELF2 | Ets-related | 6402 | -33 | -5 | 40 | 946 | 417.8 | 2.264 | 1.539e-137 | 5.995e-136 |
| MA0763.2 | ETV3 | Ets-related | 4340 | -22.5 | 4.5 | 40 | 823 | 341.7 | 2.409 | 3.084e-137 | 1.147e-135 |
| MA0493.3 | KLF1 | Three-zinc finger Kruppel-related | 22308 | -66 | -31 | 40 | 2139 | 1269 | 1.686 | 6.021e-134 | 2.141e-132 |
| MA0741.1 | KLF16 | Three-zinc finger Kruppel-related | 19123 | -74.5 | -34.5 | 40 | 1915 | 1102 | 1.738 | 2.205e-133 | 7.515e-132 |
| MA1564.2 | SP9 | Three-zinc finger Kruppel-related | 16368 | -67 | -30 | 40 | 1840 | 1056 | 1.743 | 1.87e-129 | 6.118e-128 |
| MA1513.2 | KLF15 | Three-zinc finger Kruppel-related | 19169 | -53 | -31 | 40 | 2076 | 1234 | 1.683 | 5.243e-129 | 1.65e-127 |
| MA0645.2 | ETV6 | Ets-related | 6639 | -26.5 | -0.5 | 40 | 966 | 447.8 | 2.157 | 3.567e-125 | 1.081e-123 |
| MA1484.2 | ETS2 | Ets-related | 4624 | -20.5 | -0.5 | 40 | 809 | 357.3 | 2.264 | 1.722e-117 | 5.03e-116 |
| MA0108.3 | TBP | TBP-related factors | 8670 | -438.5 | -26.5 | 10 | 287 | 54.62 | 5.255 | 9.755e-117 | 2.752e-115 |
| MA1708.2 | ETV7 | Ets-related | 7712 | -55.5 | -5.5 | 40 | 953 | 453.2 | 2.103 | 6.869e-116 | 1.873e-114 |

## 4. HCP vs LCP promoters

TATA box (TBP motif centred 20–40 bp upstream of the TSS): HCP 0.7 %, ICP 2.0 %, LCP 4.8 % of promoters.

![hcp_vs_lcp_motifs](plots/hcp_vs_lcp_motifs.png)

| motif | tf | family | pct_HCP | pct_LCP | log2_LCP_vs_HCP | p | q |
|---|---|---|---|---|---|---|---|
| MA1564.2 | SP9 | Three-zinc finger Kruppel-related | 61.97 | 19.13 | -1.69 | 0 | 0 |
| MA1596.1 | ZNF460 | More than 3 adjacent zinc fingers | 66.09 | 31.05 | -1.088 | 0 | 0 |
| MA1712.2 | ZNF454 | More than 3 adjacent zinc fingers | 58.08 | 21.05 | -1.46 | 0 | 0 |
| MA1653.2 | ZNF148 | More than 3 adjacent zinc fingers | 76.04 | 37.91 | -1.002 | 0 | 0 |
| MA1650.2 | ZBTB14 | More than 3 adjacent zinc fingers | 34.74 | 0.885 | -5.145 | 0 | 0 |
| MA0162.5 | EGR1 | Three-zinc finger Kruppel-related | 46.18 | 10.02 | -2.193 | 0 | 0 |
| MA0516.3 | SP2 | Three-zinc finger Kruppel-related | 78.88 | 22.43 | -1.809 | 0 | 0 |
| MA0493.3 | KLF1 | Three-zinc finger Kruppel-related | 70.03 | 29.32 | -1.253 | 0 | 0 |
| MA0506.3 | Nrf1 |  | 43.1 | 3.54 | -3.569 | 0 | 0 |
| MA1713.2 | ZNF610 | More than 3 adjacent zinc fingers | 50.11 | 5.381 | -3.195 | 0 | 0 |
| MA1513.2 | KLF15 | Three-zinc finger Kruppel-related | 67.95 | 11.84 | -2.511 | 0 | 0 |
| MA1511.2 | KLF10 | Three-zinc finger Kruppel-related | 77.06 | 26.26 | -1.549 | 0 | 0 |
| MA1721.2 | ZNF93 | More than 3 adjacent zinc fingers | 59.09 | 16.29 | -1.853 | 0 | 0 |
| MA1961.2 | PATZ1 | Factors with multiple dispersed zinc fingers | 81.07 | 34.06 | -1.249 | 0 | 0 |
| MA1959.2 | KLF7 | Three-zinc finger Kruppel-related | 63.54 | 11.91 | -2.405 | 0 | 0 |
| MA0599.1 | KLF5 | Three-zinc finger Kruppel-related | 75.99 | 41.66 | -0.8655 | 0 | 0 |
| MA0740.2 | KLF14 | Three-zinc finger Kruppel-related | 75.71 | 28.2 | -1.422 | 0 | 0 |
| MA0742.2 | KLF12 | Three-zinc finger Kruppel-related | 76.5 | 22.29 | -1.774 | 0 | 0 |
| MA0746.3 | SP3 | Three-zinc finger Kruppel-related | 61.93 | 22.17 | -1.478 | 0 | 0 |
| MA0732.2 | EGR3 | Three-zinc finger Kruppel-related | 39.98 | 6.41 | -2.622 | 0 | 0 |
| MA0685.2 | SP4 | Three-zinc finger Kruppel-related | 78.16 | 36.24 | -1.107 | 0 | 0 |
| MA0079.5 | SP1 | Three-zinc finger Kruppel-related | 78.37 | 26.88 | -1.54 | 0 | 0 |
| MA2328.1 | ZBED4 | BED zinc finger factors | 68.46 | 7.343 | -3.204 | 0 | 0 |
| MA1122.2 | TFDP1 | E2F | 30.3 | 4.353 | -2.771 | 1.342e-320 | 4.915e-319 |
| MA0741.1 | KLF16 | Three-zinc finger Kruppel-related | 64.76 | 31.16 | -1.053 | 1.16e-313 | 4.078e-312 |
| MA1516.2 | KLF3 | Three-zinc finger Kruppel-related | 40.13 | 10.5 | -1.924 | 9.023e-313 | 3.05e-311 |
| MA0733.2 | EGR4 | Three-zinc finger Kruppel-related | 37.62 | 9.95 | -1.908 | 6.708e-284 | 2.184e-282 |
| MA1630.3 | ZNF281 | More than 3 adjacent zinc fingers | 73.96 | 43.22 | -0.7736 | 2.129e-276 | 6.683e-275 |
| MA0759.3 | ELK3 | Ets-related | 27.43 | 4.688 | -2.523 | 8.171e-260 | 2.477e-258 |
| MA0471.3 | E2F6 | E2F | 53.6 | 24.4 | -1.132 | 2.933e-244 | 8.593e-243 |

## 5. Individual promoters

CpG o/e along each promoter, CpG islands (dark bars) and sites of the highlighted motifs.

![gene_promoters](plots/gene_promoters.png)

Tables: promoters.tsv.gz, motif_enrichment.tsv, motif_positions.tsv, motifs_by_class.tsv, sites_highlighted.tsv.gz.

## Reproducibility

```json
{
  "command": "promoterscan analyze data/hg38_refseq_promoters.fa.gz data/JASPAR2024_CORE_vertebrates_nr.jaspar -j 4 --name hg38 RefSeq protein-coding promoters, JASPAR 2024 vertebrates -o examples/hg38_promoters",
  "inputs": {
    "promoters": {
      "path": "data/hg38_refseq_promoters.fa.gz",
      "sha256": "0b3aa7575fc2e998876a77c2b6e975b3a9ee9ea57deece3652fba58a502f8b0f"
    },
    "motifs": {
      "path": "data/JASPAR2024_CORE_vertebrates_nr.jaspar",
      "sha256": "70b5935666510e814ee49b19bf26beff365e1ec8f0a7e295e83c6e962cbff85f"
    }
  },
  "parameters": {
    "tss_index": 1000,
    "length": 1500,
    "pvalue": 0.0001,
    "pseudocount": 0.8,
    "seed": 1,
    "criteria": "tj",
    "tf": null,
    "mask_repeats": true,
    "background": [
      0.215,
      0.285,
      0.285,
      0.215
    ]
  },
  "versions": {
    "promoterscan": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.3",
    "scipy": "1.18.1",
    "pandas": "3.0.5",
    "matplotlib": "3.11.2",
    "biopython": "1.88"
  },
  "date": "2026-12-07 00:44:45"
}
```
