# OrthologFinder: A thaliana vs N tabacum

Reciprocal Best Hits · E ≤ 1e-05 · identity ≥ 0% · coverage ≥ 50% of both proteins · precomputed tabular hits (A_thaliana__vs__N_tabacum.tsv.gz, N_tabacum__vs__A_thaliana.tsv.gz)

| proteins in A_thaliana | proteins in N_tabacum | RBH ortholog pairs | of A_thaliana with an ortholog | median RBH identity | precision vs gene reference |
|---|---|---|---|---|---|
| **85** | **98** | **97** | **100%** | **93.9%** | **100.0%** |

## What happened to each protein

RBH: the two proteins are each other's best hit. Best hit not reciprocal: the protein's best hit prefers another protein (often a paralog, a fusion/fission or a fast-evolving copy). No hit: nothing passed the filters.

![status](plots/status.png)

| proteome | RBH | best hit not reciprocal | no hit | total |
|---|---|---|---|---|
| A_thaliana | 85 | 0 | 0 | 85 |
| N_tabacum | 85 | 0 | 13 | 98 |

## Ortholog pairs

97 RBH pairs, 24 of them among tied best hits (identical or near-identical copies). Full table: orthologs.tsv.

| a | gene_a | b | gene_b | pident | evalue | bitscore | cov_a | cov_b | tie | product_a |
|---|---|---|---|---|---|---|---|---|---|---|
| NP_051101.1 | ycf2 | NP_054542.1 | ycf2 | 88.18 | 0 | 3967 | 1 | 1 | True | Ycf2 |
| NP_051101.1 | ycf2 | NP_054575.1 | ycf2 | 88.18 | 0 | 3967 | 1 | 1 | True | Ycf2 |
| NP_051121.1 | ycf2 | NP_054542.1 | ycf2 | 88.18 | 0 | 3967 | 1 | 1 | True | Ycf2 |
| NP_051121.1 | ycf2 | NP_054575.1 | ycf2 | 88.18 | 0 | 3967 | 1 | 1 | True | Ycf2 |
| NP_051049.1 | rpoC2 | NP_054486.2 | rpoC2 | 80.46 | 0 | 2248 | 0.9964 | 0.9892 | False | RNA polymerase beta'' subunit |
| NP_051051.1 | rpoB | NP_054488.1 | rpoB | 91.88 | 0 | 2036 | 1 | 1 | False | RNA polymerase beta subunit |
| NP_051117.1 | ycf1 | YP_002720024.1 | ycf1 | 55.2 | 0 | 1772 | 0.9994 | 0.9995 | False | hypothetical protein |
| NP_051059.1 | psaA | NP_054497.2 | psaA | 98.27 | 0 | 1504 | 1 | 1 | False | photosystem I P700 chlorophyll a apoprotein A1 |
| NP_051058.1 | psaB | NP_054496.1 | psaB | 97.68 | 0 | 1466 | 1 | 1 | False | photosystem I P700 chlorophyll a apoprotein A2 |
| NP_051050.1 | rpoC1 | NP_054487.1 | rpoC1 | 92.81 | 0 | 1312 | 1 | 0.9898 | False | RNA polymerase beta' subunit |
| NP_051106.1 | ndhF | NP_054554.1 | ndhF | 75.27 | 0 | 1088 | 0.9946 | 0.9959 | False | NADH dehydrogenase subunit 5 |
| NP_051084.1 | psbB | NP_054526.1 | psbB | 98.62 | 0 | 1023 | 0.998 | 0.998 | False | photosystem II 47 kDa protein |
| NP_051103.2 | ndhB | NP_054570.1 | ndhB | 97.06 | 0 | 1003 | 0.9961 | 1 | True | NADH dehydrogenase subunit 2 |
| NP_051103.2 | ndhB | NP_054547.1 | ndhB | 97.06 | 0 | 1003 | 0.9961 | 1 | True | NADH dehydrogenase subunit 2 |
| NP_051119.2 | ndhB | NP_054547.1 | ndhB | 97.06 | 0 | 1003 | 0.9961 | 1 | True | NADH dehydrogenase subunit 2 |
| NP_051119.2 | ndhB | NP_054570.1 | ndhB | 97.06 | 0 | 1003 | 0.9961 | 1 | True | NADH dehydrogenase subunit 2 |
| NP_051044.1 | atpA | NP_054481.2 | atpA | 94.47 | 0 | 966 | 0.998 | 0.998 | False | ATP synthase CF1 alpha subunit |
| NP_051067.1 | rbcL | NP_054507.1 | rbcL | 94.12 | 0 | 921 | 0.9937 | 0.9979 | False | ribulose-1,5-bisphosphate carboxylase/oxygenase large subunit |
| NP_051066.1 | atpB | NP_054506.2 | atpB | 93.17 | 0 | 918 | 1 | 1 | False | ATP synthase CF1 beta subunit |
| NP_051055.1 | psbC | NP_054492.2 | psbC | 98.27 | 0 | 915 | 0.9746 | 1 | False | photosystem II 44 kDa protein |
| NP_051109.2 | ndhD | NP_054557.2 | ndhD | 86.17 | 0 | 830 | 0.998 | 0.998 | False | NADH dehydrogenase subunit 4 |
| NP_051115.1 | ndhH | NP_054563.1 | ndhH | 91.6 | 0 | 750 | 1 | 1 | False | NADH dehydrogenase subunit 7 |
| NP_051039.1 | psbA | NP_054477.1 | psbA | 99.72 | 0 | 715 | 1 | 1 | False | photosystem II protein D1 |
| NP_051054.1 | psbD | NP_054491.1 | psbD | 98.87 | 0 | 711 | 1 | 1 | False | photosystem II protein D2 |
| NP_051068.1 | accD | NP_054508.1 | accD | 66.23 | 0 | 632 | 0.9959 | 0.9531 | False | acetyl-CoA carboxylase beta subunit |
| NP_051040.2 | matK | NP_054478.1 | matK | 63.48 | 0 | 618 | 1 | 1 | False | maturase K |
| NP_051072.1 | petA | NP_054512.1 | petA | 90.31 | 0 | 599 | 1 | 1 | False | cytochrome f |
| NP_051114.1 | ndhA | NP_054562.1 | ndhA | 87.12 | 0 | 584 | 1 | 1 | False | NADH dehydrogenase subunit 1 |
| NP_051090.1 | rpoA | NP_054532.1 | rpoA | 79.57 | 0 | 541 | 0.997 | 0.9674 | False | RNA polymerase alpha subunit |
| NP_051099.1 | rpl2 | NP_054540.1 | rpl2 | 96.35 | 0 | 531 | 1 | 1 | True | ribosomal protein L2 |
| NP_051099.1 | rpl2 | NP_054577.1 | rpl2 | 96.35 | 0 | 531 | 1 | 1 | True | ribosomal protein L2 |
| NP_051123.1 | rpl2 | NP_054540.1 | rpl2 | 96.35 | 0 | 531 | 1 | 1 | True | ribosomal protein L2 |
| NP_051123.1 | rpl2 | NP_054577.1 | rpl2 | 96.35 | 0 | 531 | 1 | 1 | True | ribosomal protein L2 |
| NP_051105.1 | ycf1 | NP_054553.1 |  | 76.86 | 0 | 526 | 0.9942 | 0.9857 | False | hypothetical protein |
| NP_051108.1 | ccsA | NP_054556.1 | ccsA | 70 | 3.12e-162 | 448 | 1 | 0.9936 | False | cytochrome c biogenesis protein |
| NP_051048.1 | rps2 | NP_054485.1 | rps2 | 89.79 | 4.9e-163 | 443 | 0.9958 | 0.9958 | False | ribosomal protein S2 |
| NP_051047.1 | atpI | NP_054484.1 | atpI | 93.98 | 1.22e-160 | 437 | 1 | 1 | False | ATP synthase CF0 A subunit |
| NP_051088.1 | petB | NP_054530.1 | petB | 98.61 | 3.86e-160 | 434 | 1 | 1 | False | cytochrome b6 |
| NP_051063.1 | ndhK | NP_054503.2 | ndhK | 89.78 | 8.77e-154 | 419 | 1 | 0.9109 | False | NADH dehydrogenase subunit K |
| NP_051096.1 | rps3 | NP_054537.1 | rps3 | 87.61 | 8e-148 | 403 | 1 | 1 | False | ribosomal protein S3 |
| NP_051083.1 | clpP | NP_054525.1 | clpP | 88.78 | 1.23e-135 | 370 | 1 | 1 | False | ATP-dependent Clp protease proteolytic subunit |
| NP_051061.1 | rps4 | NP_054500.1 | rps4 | 89.06 | 6.45e-130 | 356 | 1 | 1 | False | ribosomal protein S4 |
| NP_051071.1 | cemA | NP_054511.1 | cemA | 79.48 | 6.32e-129 | 356 | 1 | 1 | False | envelope membrane protein |
| NP_051060.2 | ycf3 | NP_054498.1 | ycf3 | 95.83 | 5.44e-124 | 338 | 1 | 1 | False | photosystem I assembly protein Ycf3 |
| NP_051045.1 | atpF | NP_054482.2 | atpF | 88.59 | 2.05e-122 | 336 | 1 | 1 | False | ATP synthase CF0 B subunit |
| NP_051113.1 | ndhI | NP_054561.1 | ndhI | 94.58 | 2.27e-120 | 329 | 0.9651 | 0.994 | False | NADH dehydrogenase subunit I |
| NP_051089.1 | petD | NP_054531.1 | petD | 99.38 | 2.92e-115 | 316 | 1 | 1 | False | cytochrome b6/f complex subunit IV |
| NP_051104.1 | rps7 | NP_054548.1 | rps7 | 97.42 | 6.95e-113 | 309 | 1 | 1 | True | ribosomal protein S7 |
| NP_051104.1 | rps7 | NP_054569.1 | rps7 | 97.42 | 6.95e-113 | 309 | 1 | 1 | True | ribosomal protein S7 |
| NP_051118.1 | rps7 | NP_054548.1 | rps7 | 97.42 | 6.95e-113 | 309 | 1 | 1 | True | ribosomal protein S7 |
| NP_051118.1 | rps7 | NP_054569.1 | rps7 | 97.42 | 6.95e-113 | 309 | 1 | 1 | True | ribosomal protein S7 |
| NP_051070.1 | ycf4 | NP_054510.1 | ycf4 | 88.04 | 1.7e-111 | 308 | 1 | 1 | False | photosystem I assembly protein Ycf4 |
| NP_051062.1 | ndhJ | NP_054502.1 | ndhJ | 89.87 | 4.54e-109 | 300 | 1 | 1 | False | NADH dehydrogenase subunit J |
| NP_051112.1 | ndhG | NP_054560.1 | ndhG | 82.39 | 1.07e-92 | 260 | 1 | 1 | False | NADH dehydrogenase subunit 6 |
| NP_051095.1 | rpl16 | NP_054536.1 | rpl16 | 90.3 | 6.32e-90 | 249 | 0.9926 | 1 | False | ribosomal protein L16 |
| NP_051037.1 | rps12 | NP_054549.2 | rps12 | 100 | 6.59e-89 | 246 | 1 | 1 | True | ribosomal protein S12 |
| NP_051037.1 | rps12 | NP_054568.2 | rps12 | 100 | 6.59e-89 | 246 | 1 | 1 | True | ribosomal protein S12 |
| NP_051038.1 | rps12 | NP_054549.2 | rps12 | 100 | 6.59e-89 | 246 | 1 | 1 | True | ribosomal protein S12 |
| NP_051038.1 | rps12 | NP_054568.2 | rps12 | 100 | 6.59e-89 | 246 | 1 | 1 | True | ribosomal protein S12 |
| NP_051065.1 | atpE | NP_054505.1 | atpE | 87.12 | 1.04e-84 | 236 | 1 | 0.9925 | False | ATP synthase CF1 epsilon subunit |
| NP_051094.1 | rpl14 | NP_054535.2 | rpl14 | 92.62 | 9.94e-84 | 233 | 1 | 1 | False | ribosomal protein L14 |
| NP_051093.1 | rps8 | NP_054534.1 | rps8 | 84.33 | 2.47e-81 | 228 | 1 | 1 | False | ribosomal protein S8 |
| NP_051091.1 | rps11 | NP_054533.1 | rps11 | 88.41 | 1.35e-79 | 224 | 1 | 1 | False | ribosomal protein S11 |
| NP_051097.1 | rpl22 | NP_054538.1 | rpl22 | 70.81 | 3.8e-77 | 219 | 1 | 1 | False | ribosomal protein L22 |
| NP_051064.1 | ndhC | NP_054504.1 | ndhC | 90 | 1.01e-76 | 215 | 1 | 1 | False | NADH dehydrogenase subunit 3 |
| NP_051057.1 | rps14 | NP_054495.1 | rps14 | 90 | 9.71e-66 | 186 | 1 | 1 | False | ribosomal protein S14 |
| NP_051100.1 | rpl23 | NP_054576.1 | rpl23 | 95.7 | 4.74e-66 | 186 | 1 | 1 | True | ribosomal protein L23 |
| NP_051100.1 | rpl23 | NP_054541.1 | rpl23 | 95.7 | 4.74e-66 | 186 | 1 | 1 | True | ribosomal protein L23 |
| NP_051122.1 | rpl23 | NP_054576.1 | rpl23 | 95.7 | 4.74e-66 | 186 | 1 | 1 | True | ribosomal protein L23 |
| NP_051122.1 | rpl23 | NP_054541.1 | rpl23 | 95.7 | 4.74e-66 | 186 | 1 | 1 | True | ribosomal protein L23 |
| NP_051098.1 | rps19 | NP_054539.1 | rps19 | 88.04 | 4.19e-61 | 173 | 1 | 1 | False | ribosomal protein S19 |
| NP_051081.1 | rps18 | NP_054523.1 | rps18 | 86.14 | 1.56e-59 | 170 | 1 | 1 | False | ribosomal protein S18 |
| NP_051082.1 | rpl20 | NP_054524.1 | rpl20 | 82.91 | 7.35e-59 | 170 | 1 | 0.9141 | False | ribosomal protein L20 |
| NP_051110.1 | psaC | NP_054558.1 | psaC | 100 | 7.77e-60 | 169 | 1 | 1 | False | photosystem I subunit VII |
| NP_051076.1 | psbE | NP_054517.1 | psbE | 100 | 4.04e-59 | 168 | 1 | 1 | False | photosystem II protein V |
| NP_051046.1 | atpH | NP_054483.1 | atpH | 98.77 | 1.32e-52 | 151 | 1 | 1 | False | ATP synthase CF0 C subunit |
| NP_051111.1 | ndhE | NP_054559.1 | ndhE | 91.54 | 4.34e-52 | 151 | 1 | 1 | False | NADH dehydrogenase subunit 4L |
| NP_051116.1 | rps15 | NP_054564.1 | rps15 | 86.36 | 2.67e-50 | 146 | 1 | 1 | False | ribosomal protein S15 |
| NP_051087.1 | psbH | NP_054529.1 | psbH | 93.15 | 1.21e-47 | 138 | 1 | 1 | False | photosystem II protein H |
| NP_051041.1 | rps16 | NP_054479.1 | rps16 | 78.48 | 4.36e-43 | 127 | 1 | 0.9294 | False | ribosomal protein S16 |
| NP_051080.1 | rpl33 | NP_054522.1 | rpl33 | 86.36 | 5.71e-42 | 123 | 1 | 1 | False | ribosomal protein L33 |
| NP_051056.1 | psbZ | NP_054494.1 | psbZ | 95.16 | 1.3e-36 | 109 | 1 | 1 | False | photosystem II protein Z |
| NP_051086.1 | psbN | NP_054528.1 | psbN | 100 | 3.48e-29 | 89.7 | 1 | 1 | False | photosystem II protein N |
| NP_051042.1 | psbK | NP_054480.1 | psbK | 81.97 | 2.55e-28 | 88.6 | 1 | 1 | False | photosystem II protein K |
| NP_051079.1 | psaJ | NP_054521.1 | psaJ | 95.45 | 1.21e-27 | 85.9 | 1 | 1 | False | photosystem I subunit IX |
| NP_051075.1 | psbF | NP_054516.1 | psbF | 97.44 | 5.82e-25 | 78.6 | 1 | 1 | False | photosystem II protein VI |
| NP_051073.1 | psbJ | NP_054514.1 | psbJ | 97.5 | 9.26e-24 | 75.9 | 1 | 1 | False | photosystem II protein J |
| NP_051074.1 | psbL | NP_054515.2 | psbL | 97.37 | 9.32e-24 | 75.5 | 1 | 1 | False | photosystem II protein L |
| NP_051043.1 | psbI | YP_002720022.1 | psbI | 100 | 1.11e-22 | 73.6 | 1 | 0.7059 | False | photosystem II protein I |
| NP_051092.1 | rpl36 | YP_002720023.1 | rpl36 | 100 | 2.64e-22 | 72 | 1 | 1 | False | ribosomal protein L36 |
| NP_051078.1 | petG | NP_054520.1 | petG | 100 | 3.22e-22 | 71.6 | 0.973 | 0.973 | False | cytochrome b6/f complex subunit V |
| NP_051053.1 | psbM | NP_054490.1 | psbM | 100 | 2.68e-20 | 66.6 | 1 | 1 | False | photosystem II protein M |
| NP_051085.1 | psbT | NP_054527.1 | psbT | 93.94 | 4.61e-19 | 63.5 | 1 | 0.9706 | False | photosystem II protein T |
| NP_051069.1 | psaI | NP_054509.1 | psaI | 96.77 | 2.6e-18 | 61.6 | 0.8378 | 0.8611 | False | photosystem I subunit VIII |
| NP_051107.1 | rpl32 | NP_054555.1 | rpl32 | 84.61 | 4.58e-17 | 59.7 | 1 | 0.9455 | False | ribosomal protein L32 |
| NP_051052.1 | petN | NP_054489.1 | petN | 100 | 3.23e-16 | 55.8 | 1 | 1 | False | cytochrome b6/f complex subunit VIII |
| NP_051077.1 | petL | NP_054519.1 | petL | 93.55 | 2.48e-15 | 53.9 | 1 | 1 | False | cytochrome b6/f complex subunit VI |

## Identity and coverage

![identity_coverage](plots/identity_coverage.png)

## Gene order

Each dot is an RBH pair placed by its position in both genomes. Diagonal runs are blocks of conserved gene order; breaks are rearrangements. Spearman ρ of positions: 0.96.

![gene_order](plots/gene_order.png)

## Protein lengths

![lengths](plots/lengths.png)

## Effect of the identity cut-off

RBH needs no identity cut-off by itself; raising it removes divergent but genuine orthologs.

![identity_sweep](plots/identity_sweep.png)

| min_identity | rbh_pairs | precision | recall |
|---|---|---|---|
| 0 | 97 | 1 | 1 |
| 5 | 97 | 1 | 1 |
| 10 | 97 | 1 | 1 |
| 15 | 97 | 1 | 1 |
| 20 | 97 | 1 | 1 |
| 25 | 97 | 1 | 1 |
| 30 | 97 | 1 | 1 |
| 35 | 97 | 1 | 1 |
| 40 | 97 | 1 | 1 |
| 45 | 97 | 1 | 1 |
| 50 | 97 | 1 | 1 |
| 55 | 97 | 1 | 1 |
| 60 | 96 | 1 | 0.9872 |
| 65 | 95 | 1 | 0.9744 |
| 70 | 94 | 1 | 0.9615 |
| 75 | 92 | 1 | 0.9359 |
| 80 | 87 | 1 | 0.8846 |
| 85 | 81 | 1 | 0.8077 |
| 90 | 61 | 1 | 0.5897 |

## Validation against annotation

Reference: proteins with the same gene name in both annotations are assumed orthologous. Precision 100.0% (96 of 96 labelled RBH pairs agree); recall 100.0% (78 of 78 shared names recovered).

## Reproducibility

```json
{
  "tool": "orthologfinder 0.1.0",
  "command": "orthologfinder rbh data/chloroplast/A_thaliana.gb data/chloroplast/N_tabacum.gb --hits-dir data/hits -o examples/chloroplast_rbh",
  "python": "3.13.18",
  "biopython": "1.88",
  "pandas": "3.1.2",
  "numpy": "2.5.5",
  "search": "precomputed tabular hits (A_thaliana__vs__N_tabacum.tsv.gz, N_tabacum__vs__A_thaliana.tsv.gz)",
  "parameters": {
    "evalue": 1e-05,
    "min_identity": 0.0,
    "min_coverage": 0.5,
    "tie_tolerance": 0.0,
    "search_evalue": 0.001,
    "max_targets": 50,
    "sensitive": true
  },
  "inputs": [
    {
      "name": "A_thaliana",
      "file": "A_thaliana.gb",
      "format": "genbank",
      "proteins": 85,
      "sha256": "a8b5d8239001f56a5b8b3ff047b10338b839329cf594aad36bfa4755a0dfb480"
    },
    {
      "name": "N_tabacum",
      "file": "N_tabacum.gb",
      "format": "genbank",
      "proteins": 98,
      "sha256": "25c5b39fd25d702c0a390fe5e7480eda0ccc1e4d6d7c388445b4686049412a24"
    }
  ]
}
```
