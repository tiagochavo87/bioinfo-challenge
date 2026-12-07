# PromoterScan · CpG islands · hg38, 24 chromosomes, Takai-Jones

criteria: Takai & Jones 2002 (>=500 bp, GC >= 55 %, o/e >= 0.65) · soft-masked repeats excluded

| sequences | scanned | CpG islands | median island length | of sequence in islands | of gene TSSs at an island |
|---|---|---|---|---|---|
| **24** | **3,088.27 Mb** | **25,076** | **780 bp** | **0.72 %** | **60.4 %** |

## Islands found

A CpG island is a stretch of DNA where the dinucleotide CpG, depleted almost everywhere else in vertebrate genomes because methylated cytosines mutate to thymine, occurs close to the frequency expected from its C and G content. Most islands are unmethylated and mark gene promoters.

![islands](plots/islands.png)

![track_chr1](plots/track_chr1.png)

## Islands and gene starts

A TSS counts as covered when an island lies within 500 bp of it. The random control draws the same number of positions uniformly from the scanned, non-N sequence.

![tss_overlap](plots/tss_overlap.png)

| label | n | covered | pct |
|---|---|---|---|
| protein-coding gene TSSs | 19094 | 11532 | 60.4 |
| random positions | 19094 | 341 | 1.786 |

## Per sequence

![density](plots/density.png)

| seq | length | unmasked_bp | gc | islands | island_bp | pct_in_islands | per_mb |
|---|---|---|---|---|---|---|---|
| chr1 | 248956422 | 111270651 | 0.4172 | 2290 | 1988394 | 0.7987 | 20.58 |
| chr2 | 242193529 | 122159669 | 0.4023 | 1648 | 1521143 | 0.6281 | 13.49 |
| chr3 | 198295559 | 96403135 | 0.3967 | 1078 | 970729 | 0.4895 | 11.18 |
| chr4 | 190214555 | 91597404 | 0.3824 | 1010 | 929082 | 0.4884 | 11.03 |
| chr5 | 181538259 | 87970114 | 0.3951 | 1152 | 1077484 | 0.5935 | 13.1 |
| chr6 | 170805979 | 84965766 | 0.3961 | 1211 | 1101716 | 0.645 | 14.25 |
| chr7 | 159345973 | 77337261 | 0.407 | 1392 | 1241845 | 0.7793 | 18 |
| chr8 | 145138636 | 70476819 | 0.4016 | 994 | 947518 | 0.6528 | 14.1 |
| chr9 | 138394717 | 58831513 | 0.4128 | 1129 | 960145 | 0.6938 | 19.19 |
| chr10 | 133797422 | 66735567 | 0.4154 | 1152 | 1058335 | 0.791 | 17.26 |
| chr11 | 135086622 | 63752166 | 0.4154 | 1221 | 1075383 | 0.7961 | 19.15 |
| chr12 | 133275309 | 62613750 | 0.4077 | 1086 | 936536 | 0.7027 | 17.34 |
| chr13 | 114364328 | 49780687 | 0.3855 | 574 | 520448 | 0.4551 | 11.53 |
| chr14 | 107043718 | 43752566 | 0.4089 | 743 | 681872 | 0.637 | 16.98 |
| chr15 | 101991189 | 41150392 | 0.4203 | 767 | 697734 | 0.6841 | 18.64 |
| chr16 | 90338345 | 39410890 | 0.4458 | 1209 | 1065925 | 1.18 | 30.68 |
| chr17 | 83257441 | 39787950 | 0.4532 | 1441 | 1264983 | 1.519 | 36.22 |
| chr18 | 80373285 | 39280128 | 0.3978 | 529 | 491905 | 0.612 | 13.47 |
| chr19 | 58617616 | 23542724 | 0.4836 | 1797 | 1518518 | 2.591 | 76.33 |
| chr20 | 64444167 | 29744505 | 0.438 | 711 | 627536 | 0.9738 | 23.9 |
| chr21 | 46709983 | 19369882 | 0.4107 | 360 | 315898 | 0.6763 | 18.59 |
| chr22 | 50818468 | 18209837 | 0.4748 | 611 | 536122 | 1.055 | 33.55 |
| chrX | 156040895 | 58556018 | 0.3953 | 903 | 788885 | 0.5056 | 15.42 |
| chrY | 57227415 | 8597510 | 0.3919 | 68 | 50458 | 0.08817 | 7.909 |

## Longest islands

| seq | start | end | length | gc | cpg_oe | n_cpg | name |
|---|---|---|---|---|---|---|---|
| chr4 | 186959387 | 186973486 | 14099 | 0.5937 | 0.6731 | 825 | CGI_chr4_968 |
| chr15 | 101752397 | 101764841 | 12444 | 0.5923 | 0.7437 | 802 | CGI_chr15_766 |
| chr22 | 20354118 | 20362265 | 8147 | 0.6713 | 1.328 | 1216 | CGI_chr22_109 |
| chr20 | 61942759 | 61948940 | 6181 | 0.6549 | 0.9026 | 583 | CGI_chr20_546 |
| chr15 | 100553924 | 100559378 | 5454 | 0.6115 | 0.9299 | 455 | CGI_chr15_744 |
| chr8 | 1397970 | 1403120 | 5150 | 0.5511 | 0.706 | 270 | CGI_chr8_61 |
| chrX | 2277389 | 2282339 | 4950 | 0.557 | 1.064 | 94 | CGI_chrX_68 |
| chr19 | 10289914 | 10294739 | 4825 | 0.6473 | 0.693 | 350 | CGI_chr19_535 |
| chr8 | 1403234 | 1407849 | 4615 | 0.5541 | 0.718 | 249 | CGI_chr8_62 |
| chr1 | 92481953 | 92486460 | 4507 | 0.6343 | 0.6948 | 315 | CGI_chr1_1157 |
| chr2 | 242006244 | 242010686 | 4442 | 0.604 | 0.7207 | 278 | CGI_chr2_1645 |
| chr5 | 561592 | 566004 | 4412 | 0.7405 | 0.7259 | 437 | CGI_chr5_39 |
| chrX | 341613 | 345971 | 4358 | 0.6778 | 0.7279 | 353 | CGI_chrX_20 |
| chr8 | 26043021 | 26047304 | 4283 | 0.5935 | 0.7621 | 287 | CGI_chr8_272 |
| chr19 | 1465099 | 1469352 | 4253 | 0.7291 | 0.7795 | 439 | CGI_chr19_154 |
| chr11 | 1095731 | 1099977 | 4246 | 0.6286 | 0.656 | 157 | CGI_chr11_81 |
| chr13 | 114083422 | 114087622 | 4200 | 0.605 | 0.8985 | 343 | CGI_chr13_560 |
| chr13 | 113107206 | 113111327 | 4121 | 0.7197 | 0.7405 | 376 | CGI_chr13_497 |
| chr7 | 155371542 | 155375547 | 4005 | 0.614 | 0.8088 | 305 | CGI_chr7_1240 |
| chr12 | 129855111 | 129859039 | 3928 | 0.6296 | 0.7603 | 257 | CGI_chr12_975 |
| chr1 | 145092768 | 145096689 | 3921 | 0.62 | 0.7452 | 277 | CGI_chr1_1397 |
| chr20 | 56628147 | 56632056 | 3909 | 0.65 | 0.7678 | 317 | CGI_chr20_487 |
| chr4 | 744154 | 748035 | 3881 | 0.6908 | 0.8239 | 345 | CGI_chr4_31 |
| chr17 | 81340792 | 81344671 | 3879 | 0.6092 | 0.8342 | 300 | CGI_chr17_1301 |
| chr8 | 1392979 | 1396715 | 3736 | 0.5525 | 0.7114 | 199 | CGI_chr8_59 |
| chr2 | 207766647 | 207770371 | 3724 | 0.6649 | 0.7994 | 329 | CGI_chr2_1319 |
| chr10 | 62814804 | 62818427 | 3623 | 0.6166 | 0.7909 | 270 | CGI_chr10_408 |
| chr4 | 185018147 | 185021767 | 3620 | 0.6127 | 0.7359 | 250 | CGI_chr4_944 |
| chr8 | 70069395 | 70072996 | 3601 | 0.6423 | 0.7788 | 289 | CGI_chr8_512 |
| chr1 | 152107340 | 152110927 | 3587 | 0.5866 | 0.7639 | 223 | CGI_chr1_1535 |

Full list: cpg_islands.tsv and cpg_islands.bed (0-based, half-open; loads in IGV or the UCSC browser).

## Reproducibility

```json
{
  "command": "promoterscan cpg data/large/hg38 --criteria tj --mask-lowercase --tss data/large/refGene.txt --name hg38, 24 chromosomes, Takai-Jones -o examples/hg38_cpg_islands_tj",
  "inputs": {
    "tss": {
      "path": "data/large/refGene.txt",
      "sha256": "744a69749c2928801a734b04097c5fff8ac41c1273ca9ffa9145bb586a043cd8"
    }
  },
  "parameters": {
    "criteria": "tj",
    "rules": {
      "min_len": 500,
      "gc": 0.55,
      "oe": 0.65,
      "strict": false,
      "gap": 100
    },
    "mask_lower": true,
    "flank": 500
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
  "date": "2026-12-07 00:54:05"
}
```
