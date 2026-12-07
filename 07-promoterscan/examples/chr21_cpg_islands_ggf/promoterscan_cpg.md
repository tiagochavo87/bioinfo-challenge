# PromoterScan · CpG islands · hg38 chr21, Gardiner-Garden & Frommer

criteria: Gardiner-Garden & Frommer 1987 (>=200 bp, GC > 50 %, o/e > 0.6) · soft-masked repeats excluded

| sequences | scanned | CpG islands | median island length | of sequence in islands | of gene TSSs at an island |
|---|---|---|---|---|---|
| **1** | **46.71 Mb** | **1,589** | **321 bp** | **1.45 %** | **59.1 %** |

## Islands found

A CpG island is a stretch of DNA where the dinucleotide CpG, depleted almost everywhere else in vertebrate genomes because methylated cytosines mutate to thymine, occurs close to the frequency expected from its C and G content. Most islands are unmethylated and mark gene promoters.

![islands](plots/islands.png)

![track_chr21](plots/track_chr21.png)

## Islands and gene starts

A TSS counts as covered when an island lies within 500 bp of it. The random control draws the same number of positions uniformly from the scanned, non-N sequence.

![tss_overlap](plots/tss_overlap.png)

| label | n | covered | pct |
|---|---|---|---|
| protein-coding gene TSSs | 215 | 127 | 59.07 |
| random positions | 215 | 6 | 2.791 |

| seq | length | unmasked_bp | gc | islands | island_bp | pct_in_islands | per_mb |
|---|---|---|---|---|---|---|---|
| chr21 | 46709983 | 19369882 | 0.4107 | 1589 | 677842 | 1.451 | 82.03 |

## Longest islands

| seq | start | end | length | gc | cpg_oe | n_cpg | name |
|---|---|---|---|---|---|---|---|
| chr21 | 42587165 | 42590422 | 3257 | 0.6116 | 1.098 | 282 | CGI_chr21_825 |
| chr21 | 34888884 | 34891589 | 2705 | 0.6839 | 0.8689 | 274 | CGI_chr21_508 |
| chr21 | 26965391 | 26968016 | 2625 | 0.6206 | 0.7957 | 201 | CGI_chr21_354 |
| chr21 | 8434142 | 8436685 | 2543 | 0.7936 | 1.07 | 428 | CGI_chr21_222 |
| chr21 | 8251118 | 8253651 | 2533 | 0.7864 | 1.069 | 418 | CGI_chr21_190 |
| chr21 | 8206909 | 8209432 | 2523 | 0.7927 | 1.064 | 421 | CGI_chr21_170 |
| chr21 | 34668948 | 34671007 | 2059 | 0.7207 | 0.8223 | 209 | CGI_chr21_500 |
| chr21 | 8389956 | 8391976 | 2020 | 0.7738 | 1.053 | 318 | CGI_chr21_201 |
| chr21 | 46382077 | 46384008 | 1931 | 0.5111 | 0.9861 | 119 | CGI_chr21_1541 |
| chr21 | 36155707 | 36157622 | 1915 | 0.7034 | 0.7562 | 178 | CGI_chr21_521 |
| chr21 | 25734395 | 25736063 | 1668 | 0.6271 | 0.7993 | 131 | CGI_chr21_340 |
| chr21 | 46458119 | 46459778 | 1659 | 0.7318 | 0.8229 | 178 | CGI_chr21_1570 |
| chr21 | 42848148 | 42849788 | 1640 | 0.6079 | 1.086 | 153 | CGI_chr21_854 |
| chr21 | 33022599 | 33024236 | 1637 | 0.6182 | 0.7417 | 116 | CGI_chr21_432 |
| chr21 | 45541645 | 45543237 | 1592 | 0.7601 | 0.7472 | 167 | CGI_chr21_1390 |
| chr21 | 32611565 | 32613140 | 1575 | 0.6197 | 0.7857 | 118 | CGI_chr21_423 |
| chr21 | 36700620 | 36702189 | 1569 | 0.6303 | 0.7278 | 113 | CGI_chr21_549 |
| chr21 | 33541939 | 33543489 | 1550 | 0.5916 | 0.84 | 113 | CGI_chr21_468 |
| chr21 | 17512363 | 17513903 | 1540 | 0.6662 | 0.8509 | 143 | CGI_chr21_321 |
| chr21 | 46002622 | 46004159 | 1537 | 0.6604 | 0.7291 | 122 | CGI_chr21_1467 |
| chr21 | 31558746 | 31560273 | 1527 | 0.6568 | 0.9473 | 155 | CGI_chr21_385 |
| chr21 | 33024326 | 33025845 | 1519 | 0.5727 | 0.6545 | 81 | CGI_chr21_433 |
| chr21 | 45633140 | 45634623 | 1483 | 0.6784 | 0.9645 | 164 | CGI_chr21_1411 |
| chr21 | 37915530 | 37917009 | 1479 | 0.6153 | 0.798 | 111 | CGI_chr21_609 |
| chr21 | 45405360 | 45406839 | 1479 | 0.689 | 0.906 | 159 | CGI_chr21_1333 |
| chr21 | 26844333 | 26845798 | 1465 | 0.673 | 0.8862 | 147 | CGI_chr21_349 |
| chr21 | 45923766 | 45925225 | 1459 | 0.5565 | 1.272 | 129 | CGI_chr21_1437 |
| chr21 | 42892456 | 42893904 | 1448 | 0.6381 | 0.756 | 111 | CGI_chr21_861 |
| chr21 | 36704304 | 36705743 | 1439 | 0.624 | 0.6451 | 90 | CGI_chr21_550 |
| chr21 | 29297866 | 29299267 | 1401 | 0.6888 | 0.8802 | 146 | CGI_chr21_365 |

Full list: cpg_islands.tsv and cpg_islands.bed (0-based, half-open; loads in IGV or the UCSC browser).

## Reproducibility

```json
{
  "command": "promoterscan cpg data/large/hg38/chr21.fa --criteria ggf --mask-lowercase --tss data/large/refGene.txt --name hg38 chr21, Gardiner-Garden & Frommer -o examples/chr21_cpg_islands_ggf",
  "inputs": {
    "sequences": {
      "path": "data/large/hg38/chr21.fa",
      "sha256": "a44cf4cd4f6cb2565f7fc4520f3f3d908ec3dfa05de1f50d4ed655b0f640a207"
    },
    "tss": {
      "path": "data/large/refGene.txt",
      "sha256": "744a69749c2928801a734b04097c5fff8ac41c1273ca9ffa9145bb586a043cd8"
    }
  },
  "parameters": {
    "criteria": "ggf",
    "rules": {
      "min_len": 200,
      "gc": 0.5,
      "oe": 0.6,
      "strict": true,
      "gap": 0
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
  "date": "2026-12-07 00:54:24"
}
```
