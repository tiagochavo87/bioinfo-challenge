# PromoterScan · motif scan · six human core promoters

14 motif(s) from JASPAR2024_CORE_vertebrates_nr.jaspar · p < 0.0001 per position and strand

| sequences | bases | motifs | sites | sequences with a site |
|---|---|---|---|---|
| **6** | **9,000** | **14** | **52** | **6** |

## Where the sites are

![site_map](plots/site_map.png)

![logos](plots/logos.png)

![sites_per_motif](plots/sites_per_motif.png)

## Motifs

`expected_by_chance` is p x positions x 2 strands: the number of sites a random sequence of the same length and composition would give. Many more sites than that means the motif is over-represented.

| motif | tf | consensus | length | threshold | sites | expected_by_chance | seqs |
|---|---|---|---|---|---|---|---|
| MA0108.3 | TBP | TATAAAA | 7 | 10.77 | 19 | 1.793 | 6 |
| MA0079.5 | SP1 | GGGGCGGGG | 9 | 10.7 | 13 | 1.79 | 4 |
| MA0088.2 | ZNF143 | TACCCACAATGCAttG | 16 | 0.63 | 5 | 1.782 | 4 |
| MA0095.4 | Yy1 | CAAAATGG | 8 | 10.11 | 4 | 1.792 | 2 |
| MA0060.4 | NFYA | CCAATCAG | 8 | 9.9 | 2 | 1.792 | 2 |
| MA0028.3 | ELK1 | ACCGGAAGT | 9 | 9.75 | 2 | 1.79 | 2 |
| MA1957.1 | HOXB2::ELK1 | aCCGGAAGTcATTA | 14 | 7.79 | 2 | 1.784 | 2 |
| MA0506.3 | Nrf1 | CTGCGCcTGCGC | 12 | 9.95 | 2 | 1.787 | 1 |
| MA0018.5 | CREB1 | TGATGTCA | 8 | 10.43 | 1 | 1.792 | 1 |
| MA1932.2 | ELK1::HOXB13 | ACCGGAAGTtGTAAA | 15 | 6.41 | 1 | 1.783 | 1 |
| MA1933.2 | ELK1::SREBF2 | CCGGAAGTgGCGTGA | 15 | 7.97 | 1 | 1.783 | 1 |
| MA1931.1 | ELK1::HOXA1 | ACCGGAAGTAATTA | 14 | 8.06 | 0 | 1.784 | 0 |
| MA1954.2 | FOXO1::ELK1 | atcAACAGGAAGT | 13 | 8.94 | 0 | 1.786 | 0 |
| MA1958.2 | HOXD12::ELK1 | CGGAAGTCGTAAA | 13 | 2.71 | 0 | 1.786 | 0 |

## Best sites

| seq | motif | tf | start | end | strand | score | pvalue | site |
|---|---|---|---|---|---|---|---|---|
| ACTB | MA0079.5 | SP1 | 101 | 109 | - | 14.12 | 0 | GGGGCGGGG |
| ACTB | MA0060.4 | NFYA | 910 | 917 | + | 14.71 | 0 | CCAATCAG |
| ACTB | MA0108.3 | TBP | 972 | 978 | + | 14.08 | 0 | TATAAAA |
| ACTB | MA0079.5 | SP1 | 1316 | 1324 | + | 14.12 | 0 | GGGGCGGGG |
| MYC | MA0108.3 | TBP | 1134 | 1140 | + | 14.08 | 0 | TATAAAA |
| ACTB | MA0506.3 | Nrf1 | 1426 | 1437 | + | 14.56 | 4.756e-06 | TTGCGCGTGCGC |
| ACTB | MA0506.3 | Nrf1 | 1486 | 1497 | + | 14.56 | 4.756e-06 | TTGCGCGTGCGC |
| TP53 | MA0088.2 | ZNF143 | 226 | 241 | + | 9.236 | 8.546e-06 | TTCCCATCAAGCCCTA |
| GAPDH | MA0108.3 | TBP | 1084 | 1090 | + | 13.21 | 1.304e-05 | TATAAAT |
| MYC | MA0108.3 | TBP | 670 | 676 | - | 13.21 | 1.304e-05 | TATAAAT |
| HBB | MA0018.5 | CREB1 | 879 | 886 | - | 12.53 | 2.171e-05 | TGATGACA |
| GAPDH | MA0079.5 | SP1 | 407 | 415 | - | 13.24 | 3.235e-05 | GGGGAGGGG |
| GAPDH | MA0079.5 | SP1 | 518 | 526 | + | 13.24 | 3.235e-05 | GGGGAGGGG |
| GAPDH | MA0079.5 | SP1 | 677 | 685 | + | 13.24 | 3.235e-05 | GGGGAGGGG |
| GAPDH | MA0079.5 | SP1 | 1336 | 1344 | + | 13.24 | 3.235e-05 | GGGGAGGGG |
| GAPDH | MA0079.5 | SP1 | 1341 | 1349 | + | 13.24 | 3.235e-05 | GGGGAGGGG |
| MYC | MA0095.4 | Yy1 | 762 | 769 | + | 12.28 | 3.337e-05 | GAAAATGG |
| INS | MA0088.2 | ZNF143 | 121 | 136 | - | 4.442 | 3.594e-05 | TTCCCACCCTGCCTTA |
| HBB | MA0108.3 | TBP | 425 | 431 | - | 12.06 | 3.911e-05 | tatatat |
| HBB | MA0108.3 | TBP | 426 | 432 | + | 12.06 | 3.911e-05 | tatatat |
| HBB | MA0108.3 | TBP | 448 | 454 | + | 12.06 | 3.911e-05 | tatatat |
| HBB | MA0108.3 | TBP | 449 | 455 | - | 12.06 | 3.911e-05 | tatatat |
| HBB | MA0108.3 | TBP | 461 | 467 | - | 12.06 | 3.911e-05 | tatatat |
| HBB | MA0108.3 | TBP | 462 | 468 | + | 12.06 | 3.911e-05 | tatatat |
| HBB | MA0108.3 | TBP | 463 | 469 | - | 12.06 | 3.911e-05 | tatatat |
| HBB | MA0108.3 | TBP | 464 | 470 | + | 12.06 | 3.911e-05 | tatatat |
| HBB | MA0108.3 | TBP | 465 | 471 | - | 12.06 | 3.911e-05 | tatatat |
| HBB | MA0108.3 | TBP | 466 | 472 | + | 12.06 | 3.911e-05 | tatatat |
| HBB | MA0108.3 | TBP | 467 | 473 | - | 12.06 | 3.911e-05 | tatatat |
| HBB | MA0108.3 | TBP | 468 | 474 | + | 12.06 | 3.911e-05 | tatatat |
| TP53 | MA0060.4 | NFYA | 137 | 144 | - | 11.07 | 4.343e-05 | CCAATCGG |
| MYC | MA0079.5 | SP1 | 850 | 858 | - | 12.44 | 4.533e-05 | ggggaggag |
| TP53 | MA0079.5 | SP1 | 897 | 905 | - | 12.44 | 4.533e-05 | GGGGAGGAG |
| TP53 | MA0095.4 | Yy1 | 788 | 795 | + | 11.4 | 4.791e-05 | CAAAATGA |
| INS | MA0108.3 | TBP | 971 | 977 | + | 11.18 | 5.214e-05 | TATAAAG |
| MYC | MA0108.3 | TBP | 971 | 977 | - | 11.18 | 5.214e-05 | TATAAAG |
| TP53 | MA0108.3 | TBP | 631 | 637 | + | 11.18 | 5.214e-05 | tataaag |
| TP53 | MA1957.1 | HOXB2::ELK1 | 790 | 803 | - | 8.996 | 6.082e-05 | GGTGGAAATCATTT |
| HBB | MA0088.2 | ZNF143 | 616 | 631 | - | 2.046 | 6.91e-05 | CTACCATAATTCAGCT |
| TP53 | MA0095.4 | Yy1 | 845 | 852 | + | 10.95 | 6.962e-05 | CAAAATGT |
| INS | MA0028.3 | ELK1 | 864 | 872 | + | 10.44 | 6.965e-05 | TCCGGAAAT |
| MYC | MA0088.2 | ZNF143 | 322 | 337 | + | 1.759 | 7.451e-05 | CATACATAATGCATAA |
| GAPDH | MA0079.5 | SP1 | 135 | 143 | + | 11.44 | 7.567e-05 | GGGGAGGGA |
| ACTB | MA1933.2 | ELK1::SREBF2 | 342 | 356 | + | 8.491 | 7.949e-05 | CCGCAAGCCACCTGA |
| HBB | MA1957.1 | HOXB2::ELK1 | 753 | 766 | + | 8.347 | 7.968e-05 | GGAGGATGTTTTTA |
| INS | MA1932.2 | ELK1::HOXB13 | 864 | 878 | + | 7.028 | 8e-05 | TCCGGAAATTGCAGC |
| TP53 | MA0088.2 | ZNF143 | 993 | 1008 | - | 1.343 | 8.297e-05 | ATCCCATCAACCCCTG |
| TP53 | MA0095.4 | Yy1 | 618 | 625 | + | 10.35 | 8.416e-05 | taagatgg |
| ACTB | MA0079.5 | SP1 | 721 | 729 | + | 10.7 | 8.436e-05 | GGGGCGCGG |
| ACTB | MA0079.5 | SP1 | 1211 | 1219 | + | 10.7 | 8.436e-05 | GGGGCGCGG |
| GAPDH | MA0079.5 | SP1 | 1068 | 1076 | - | 10.7 | 8.436e-05 | GGGGCGCGG |
| GAPDH | MA0028.3 | ELK1 | 1232 | 1240 | + | 9.986 | 9.621e-05 | GCCGGATGT |

## Reproducibility

```json
{
  "command": "promoterscan scan examples/core_promoters.fa data/JASPAR2024_CORE_vertebrates_nr.jaspar --tf TBP,NFYA,SP1,YY1,NRF1,ELK1,CREB1,ZNF143 --name six human core promoters -o examples/six_promoters_scan",
  "inputs": {
    "sequences": {
      "path": "examples/core_promoters.fa",
      "sha256": "27f07d39a889dec97bbc160a00db72578f41505d5a0403a0c9132709f9ac249f"
    },
    "motifs": {
      "path": "data/JASPAR2024_CORE_vertebrates_nr.jaspar",
      "sha256": "70b5935666510e814ee49b19bf26beff365e1ec8f0a7e295e83c6e962cbff85f"
    }
  },
  "parameters": {
    "tf": "TBP,NFYA,SP1,YY1,NRF1,ELK1,CREB1,ZNF143",
    "pvalue": 0.0001,
    "pseudocount": 0.8,
    "uniform": false,
    "mask_lowercase": false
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
  "date": "2026-12-07 00:44:47"
}
```
