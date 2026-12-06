# EvoRate · A_thaliana vs N_tabacum

dN/dS of 79 orthologous genes · genetic code 11 · primary method: maximum likelihood, Goldman & Yang 1994 (F3x4)

| genes analysed | median ω (dN/dS) | ω of all genes concatenated | purifying selection (q < 0.05) | ω > 1 significant |
|---|---|---|---|---|
| **79** | **0.091** | **0.161** | **76** | **0** |

## What the numbers mean

dN = nonsynonymous substitutions per nonsynonymous site; dS = synonymous substitutions per synonymous site; ω = dN/dS. ω < 1: amino-acid changes were removed by purifying selection; ω ≈ 1: neutral; ω > 1: amino-acid changes were favoured (positive selection). A pairwise ω averages over all codons and the whole time since divergence, so a gene with a few positively selected sites usually still shows ω < 1.

Selection call: likelihood-ratio test of ω = 1 (ML), Benjamini-Hochberg q-values over all genes, q < 0.05. Genes with fewer than one synonymous difference or dS < 0.01 are labelled 'too few synonymous changes': their ω is a ratio over almost nothing.

Pairs: 79 from A_thaliana__N_tabacum.orthologs.tsv (97 input pairs, 18 duplicate copies skipped).

## ω gene by gene

![omega_by_gene](plots/omega_by_gene.png)

## dN against dS

![dn_vs_ds](plots/dn_vs_ds.png)

## ω by functional class

![omega_by_category](plots/omega_by_category.png)

| category | genes | median | q1 | q3 |
|---|---|---|---|---|
| Photosystem II | 15 | 0.02083 | 0.002641 | 0.05798 |
| Cytochrome b6f | 6 | 0.03222 | 0.006188 | 0.07634 |
| Photosystem I | 7 | 0.03571 | 0.02574 | 0.087 |
| ATP synthase | 6 | 0.07073 | 0.04243 | 0.09118 |
| Rubisco | 1 | 0.08988 | 0.08988 | 0.08988 |
| NADH dehydrogenase | 11 | 0.1047 | 0.06907 | 0.1317 |
| Ribosomal proteins | 21 | 0.1318 | 0.07617 | 0.1963 |
| RNA polymerase | 4 | 0.1331 | 0.07984 | 0.1994 |
| Other / unknown function | 8 | 0.3106 | 0.1939 | 0.3657 |

## All genes

omega/dN/dS: primary method. ng86_omega_lo/hi: 95 % codon-bootstrap interval of the NG86 ω. Full table with every method: genes.tsv; codon alignments: alignments/.

| gene | category | codons | aa_identity | selection | omega | dN | dS | q | ng86_omega | ng86_omega_lo | ng86_omega_hi | lwl85_omega | ml_kappa | flags |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| rpl23 | Ribosomal proteins | 93 | 95.7 | not significant | 0.6325 | 0.02322 | 0.03671 | 0.6026 | 0.7342 | 0.06821 | inf | 0.6417 | 2.583 |  |
| ycf2 | Other / unknown function | 2265 | 90.11 | purifying | 0.602 | 0.04625 | 0.07683 | 6.708e-05 | 0.5548 | 0.4456 | 0.7002 | 0.5117 | 2.425 |  |
| ycf1 (NP_051105.1) | Other / unknown function | 325 | 85.85 | purifying | 0.5049 | 0.08584 | 0.17 | 0.007668 | 0.538 | 0.3051 | 0.8337 | 0.5538 | 1.429 |  |
| rps18 | Ribosomal proteins | 101 | 86.14 | purifying | 0.3272 | 0.0704 | 0.2152 | 0.009731 | 0.3574 | 0.1632 | 0.8649 | 0.3492 | 4.29 |  |
| ycf1 (NP_051117.1) | Other / unknown function | 1750 | 61.66 | purifying | 0.3194 | 0.2546 | 0.7973 | 5.058e-40 | 0.4936 | 0.4227 | 0.5576 | 0.4955 | 1.976 |  |
| matK | Other / unknown function | 501 | 65.27 | purifying | 0.3188 | 0.2122 | 0.6656 | 4.329e-13 | 0.4644 | 0.3718 | 0.5868 | 0.4394 | 1.972 |  |
| accD | Other / unknown function | 480 | 68.54 | purifying | 0.3023 | 0.1915 | 0.6335 | 7.622e-14 | 0.4281 | 0.3198 | 0.5589 | 0.4177 | 2.341 |  |
| psaI | Photosystem I | 36 | 88.89 | not significant | 0.2553 | 0.05298 | 0.2075 | 0.1752 | 0.5033 | 0.1093 | 3.191 | 0.4466 | 0.5214 | short (<50 codons) |
| rps16 | Ribosomal proteins | 79 | 78.48 | purifying | 0.246 | 0.1002 | 0.4072 | 0.0009932 | 0.445 | 0.1885 | 0.8602 | 0.3963 | 1.974 |  |
| rpoA | RNA polymerase | 327 | 79.82 | purifying | 0.2417 | 0.1097 | 0.4538 | 6.853e-12 | 0.3033 | 0.2183 | 0.4554 | 0.3195 | 2.594 |  |
| ndhB | NADH dehydrogenase | 510 | 97.06 | purifying | 0.2242 | 0.01376 | 0.06137 | 1.135e-05 | 0.2009 | 0.1037 | 0.3623 | 0.1928 | 4.591 |  |
| rpl20 | Ribosomal proteins | 117 | 82.91 | purifying | 0.218 | 0.08751 | 0.4015 | 9.281e-06 | 0.2446 | 0.1242 | 0.477 | 0.2517 | 5.321 |  |
| rpl2 | Ribosomal proteins | 274 | 96.35 | purifying | 0.2063 | 0.01804 | 0.08745 | 9.249e-05 | 0.2186 | 0.08285 | 0.4972 | 0.2639 | 3.277 |  |
| cemA | Other / unknown function | 229 | 79.48 | purifying | 0.1984 | 0.1062 | 0.5354 | 4.138e-11 | 0.2281 | 0.1501 | 0.3486 | 0.2274 | 1.733 |  |
| rps14 | Ribosomal proteins | 100 | 90 | purifying | 0.1963 | 0.05163 | 0.263 | 9.367e-05 | 0.1683 | 0.05844 | 0.3736 | 0.1771 | 4.433 |  |
| psbL | Photosystem II | 38 | 94.74 | not significant | 0.1942 | 0.02706 | 0.1393 | 0.07052 | 0.1265 | 0 | 0.8426 | 0.1174 | 6.648 | short (<50 codons) |
| ndhG | NADH dehydrogenase | 176 | 82.39 | purifying | 0.1929 | 0.08382 | 0.4346 | 4.995e-09 | 0.2685 | 0.142 | 0.4626 | 0.2907 | 2.559 |  |
| rps4 | Ribosomal proteins | 201 | 89.05 | purifying | 0.1865 | 0.0599 | 0.3212 | 6.826e-09 | 0.2063 | 0.1094 | 0.3288 | 0.1796 | 3.698 |  |
| rpoC2 | RNA polymerase | 1367 | 81.42 | purifying | 0.1853 | 0.09927 | 0.5358 | 3.05e-72 | 0.226 | 0.1823 | 0.2677 | 0.23 | 2.491 |  |
| clpP | Other / unknown function | 196 | 88.78 | purifying | 0.1803 | 0.05458 | 0.3027 | 5.784e-09 | 0.1962 | 0.1045 | 0.3258 | 0.1992 | 2.706 |  |
| rpl22 | Ribosomal proteins | 154 | 74.03 | purifying | 0.178 | 0.147 | 0.8263 | 1.622e-10 | 0.2672 | 0.1497 | 0.4275 | 0.2363 | 2.376 |  |
| psbK | Photosystem II | 61 | 81.97 | purifying | 0.175 | 0.08499 | 0.4856 | 0.0002567 | 0.2006 | 0.07649 | 0.514 | 0.2029 | 1.328 |  |
| atpE | ATP synthase | 132 | 87.12 | purifying | 0.1563 | 0.06607 | 0.4226 | 8.989e-09 | 0.1796 | 0.0732 | 0.3602 | 0.1922 | 2.644 |  |
| rps7 | Ribosomal proteins | 155 | 97.42 | purifying | 0.1484 | 0.01117 | 0.07528 | 0.002488 | 0.185 | 0.03712 | 0.6648 | 0.1583 | 4.766 |  |
| rps15 | Ribosomal proteins | 87 | 87.36 | purifying | 0.1474 | 0.0905 | 0.6142 | 2.476e-06 | 0.2109 | 0.09422 | 0.5015 | 0.2422 | 3.46 |  |
| ndhF | NADH dehydrogenase | 738 | 76.02 | purifying | 0.1467 | 0.1351 | 0.9207 | 2.574e-51 | 0.2845 | 0.2284 | 0.3639 | 0.2905 | 1.653 |  |
| ccsA | Other / unknown function | 309 | 75.08 | purifying | 0.139 | 0.1512 | 1.088 | 5.977e-22 | 0.2726 | 0.1919 | 0.3728 | 0.2612 | 2.607 |  |
| rps2 | Ribosomal proteins | 236 | 89.41 | purifying | 0.1318 | 0.05311 | 0.4029 | 1.137e-14 | 0.1497 | 0.09041 | 0.2397 | 0.144 | 3.198 |  |
| rps8 | Ribosomal proteins | 134 | 84.33 | purifying | 0.1296 | 0.0839 | 0.6473 | 1.008e-11 | 0.1591 | 0.08085 | 0.2906 | 0.2151 | 4.307 |  |
| ycf4 | Photosystem I | 184 | 88.04 | purifying | 0.1276 | 0.05965 | 0.4674 | 7.162e-13 | 0.1539 | 0.09197 | 0.2787 | 0.1489 | 3.168 |  |
| psbZ | Photosystem II | 62 | 95.16 | purifying | 0.1201 | 0.03152 | 0.2625 | 0.0003469 | 0.1215 | 0 | 0.4015 | 0.1092 | 6.099 |  |
| ndhC | NADH dehydrogenase | 120 | 90 | purifying | 0.1166 | 0.04974 | 0.4266 | 5.784e-09 | 0.1396 | 0.05082 | 0.326 | 0.1412 | 2.114 |  |
| ndhA | NADH dehydrogenase | 360 | 87.78 | purifying | 0.1103 | 0.06181 | 0.5603 | 2.293e-28 | 0.1497 | 0.1045 | 0.2105 | 0.1535 | 4.188 |  |
| rps11 | Ribosomal proteins | 138 | 88.41 | purifying | 0.1072 | 0.0597 | 0.5569 | 2.971e-12 | 0.1789 | 0.08599 | 0.3192 | 0.1872 | 5.288 |  |
| rpl33 | Ribosomal proteins | 66 | 86.36 | purifying | 0.1055 | 0.0891 | 0.8445 | 1.647e-07 | 0.1169 | 0.03578 | 0.3072 | 0.1158 | 3.857 |  |
| ndhK | NADH dehydrogenase | 225 | 89.78 | purifying | 0.1047 | 0.05411 | 0.5167 | 1.541e-19 | 0.1365 | 0.0764 | 0.2371 | 0.1422 | 2.733 |  |
| petA | Cytochrome b6f | 320 | 90.31 | purifying | 0.1044 | 0.04722 | 0.4521 | 3.008e-24 | 0.1272 | 0.07579 | 0.1849 | 0.1255 | 3.267 |  |
| ndhD | NADH dehydrogenase | 500 | 86 | purifying | 0.09622 | 0.07707 | 0.8009 | 6.562e-49 | 0.1387 | 0.1018 | 0.1843 | 0.1477 | 3.089 |  |
| atpB | ATP synthase | 498 | 93.17 | purifying | 0.09128 | 0.03815 | 0.418 | 4.645e-40 | 0.09896 | 0.05935 | 0.1518 | 0.09546 | 3.163 |  |
| atpF | ATP synthase | 184 | 88.59 | purifying | 0.09086 | 0.05075 | 0.5585 | 2.934e-16 | 0.1314 | 0.07581 | 0.2145 | 0.1338 | 1.518 |  |
| rbcL | Rubisco | 477 | 93.92 | purifying | 0.08988 | 0.03659 | 0.4071 | 3.725e-36 | 0.112 | 0.06359 | 0.1633 | 0.1074 | 2.202 |  |
| petL | Cytochrome b6f | 31 | 93.55 | purifying | 0.08383 | 0.03044 | 0.3631 | 0.004389 | 0.1329 | 0 | 0.7048 | 0.1142 | 999 | short (<50 codons) |
| ndhJ | NADH dehydrogenase | 158 | 89.87 | purifying | 0.08109 | 0.05612 | 0.6921 | 6.319e-18 | 0.08996 | 0.03964 | 0.1583 | 0.072 | 3.411 |  |
| rpoC1 | RNA polymerase | 680 | 92.94 | purifying | 0.08101 | 0.03314 | 0.4092 | 4.286e-53 | 0.09409 | 0.06525 | 0.1329 | 0.08732 | 3.628 |  |
| rpl14 | Ribosomal proteins | 122 | 92.62 | purifying | 0.07761 | 0.03451 | 0.4446 | 3.566e-11 | 0.09897 | 0.04305 | 0.1823 | 0.1106 | 5.231 |  |
| rpoB | RNA polymerase | 1070 | 92.06 | purifying | 0.07636 | 0.03624 | 0.4746 | 2.076e-92 | 0.09776 | 0.07342 | 0.1273 | 0.1065 | 3.72 |  |
| rps19 | Ribosomal proteins | 92 | 88.04 | purifying | 0.07617 | 0.059 | 0.7745 | 1.346e-11 | 0.1087 | 0.04064 | 0.2254 | 0.1322 | 4.059 |  |
| rpl32 | Ribosomal proteins | 52 | 86.54 | purifying | 0.07339 | 0.05941 | 0.8095 | 9.714e-07 | 0.1412 | 0.04688 | 0.3469 | 0.1561 | 1.35 |  |
| rps3 | Ribosomal proteins | 218 | 87.61 | purifying | 0.06506 | 0.05961 | 0.9162 | 1.55e-27 | 0.1155 | 0.0646 | 0.1784 | 0.1317 | 2.8 |  |
| psbH | Photosystem II | 73 | 93.15 | purifying | 0.06383 | 0.03716 | 0.5822 | 9.961e-09 | 0.09755 | 0.01742 | 0.2095 | 0.1004 | 6.84 |  |
| ndhE | NADH dehydrogenase | 101 | 91.09 | purifying | 0.05705 | 0.04706 | 0.825 | 4.457e-13 | 0.09413 | 0.0388 | 0.1734 | 0.1183 | 3.687 |  |
| ndhH | NADH dehydrogenase | 393 | 91.6 | purifying | 0.0561 | 0.04174 | 0.744 | 2.8e-50 | 0.07911 | 0.04903 | 0.1192 | 0.08381 | 2.75 |  |
| petG | Cytochrome b6f | 37 | 97.3 | purifying | 0.05387 | 0.01239 | 0.23 | 0.002374 | 0.05807 | 0 | 0.335 | 0.05182 | 2.428 | short (<50 codons) |
| ndhI | NADH dehydrogenase | 167 | 94.01 | purifying | 0.05292 | 0.02648 | 0.5003 | 1.612e-17 | 0.06476 | 0.02653 | 0.1367 | 0.07032 | 6.041 |  |
| psbT | Photosystem II | 33 | 93.94 | purifying | 0.05213 | 0.02923 | 0.5606 | 0.0001027 | 0.06258 | 0 | 0.3029 | 0.05886 | 8.556 | short (<50 codons) |
| rpl16 | Ribosomal proteins | 134 | 90.3 | purifying | 0.0512 | 0.04533 | 0.8854 | 5.345e-18 | 0.1251 | 0.04319 | 0.2194 | 0.1655 | 3.962 |  |
| atpA | ATP synthase | 507 | 94.28 | purifying | 0.0506 | 0.02911 | 0.5754 | 1.639e-61 | 0.06468 | 0.04232 | 0.1026 | 0.07827 | 2.658 |  |
| ycf3 | Photosystem I | 168 | 95.83 | purifying | 0.04638 | 0.01789 | 0.3858 | 6.999e-16 | 0.05528 | 0.01321 | 0.1185 | 0.04768 | 1.805 |  |
| psbJ | Photosystem II | 40 | 97.5 | purifying | 0.04407 | 0.01091 | 0.2476 | 0.0008136 | 0.06902 | 0 | 0.5604 | 0.05875 | 4.959 | short (<50 codons) |
| atpI | ATP synthase | 247 | 94.74 | purifying | 0.03971 | 0.02623 | 0.6604 | 8.49e-35 | 0.05383 | 0.02518 | 0.09823 | 0.05704 | 2.497 |  |
| psbF | Photosystem II | 39 | 97.44 | purifying | 0.03664 | 0.01198 | 0.3271 | 5.716e-05 | 0.03604 | 0 | 0.1777 | 0.07425 | 3.647 | short (<50 codons) |
| psaJ | Photosystem I | 44 | 95.45 | purifying | 0.03571 | 0.02168 | 0.6069 | 2.609e-07 | 0.03448 | 0 | 0.1093 | 0.03162 | 2.309 | short (<50 codons) |
| psaB | Photosystem I | 734 | 97.68 | purifying | 0.02824 | 0.01035 | 0.3664 | 3.794e-73 | 0.0315 | 0.01762 | 0.04987 | 0.0347 | 3.348 |  |
| psaA | Photosystem I | 750 | 98.27 | purifying | 0.02324 | 0.007905 | 0.3401 | 1.036e-75 | 0.02263 | 0.01117 | 0.03676 | 0.02593 | 4.684 |  |
| psbC | Photosystem II | 461 | 98.48 | purifying | 0.02083 | 0.007085 | 0.3401 | 6.562e-49 | 0.01993 | 0.006249 | 0.0385 | 0.02115 | 4.154 |  |
| psbD | Photosystem II | 353 | 98.87 | purifying | 0.01936 | 0.005243 | 0.2708 | 6.535e-31 | 0.01808 | 0.00311 | 0.04001 | 0.02129 | 4.885 |  |
| psbB | Photosystem II | 508 | 98.43 | purifying | 0.01373 | 0.007109 | 0.5179 | 1.233e-73 | 0.01745 | 0.0075 | 0.0319 | 0.02444 | 5.152 |  |
| atpH | ATP synthase | 81 | 98.77 | purifying | 0.01079 | 0.005565 | 0.5155 | 8.896e-13 | 0.01666 | 0 | 0.06382 | 0.01561 | 6.308 |  |
| petB | Cytochrome b6f | 215 | 98.6 | purifying | 0.01056 | 0.006291 | 0.5957 | 2.017e-35 | 0.01751 | 0.003314 | 0.04159 | 0.02114 | 4.14 |  |
| petD | Cytochrome b6f | 160 | 99.38 | purifying | 0.00473 | 0.002816 | 0.5954 | 9.321e-29 | 0.005996 | 0 | 0.01987 | 0.01162 | 3.612 |  |
| psbA | Photosystem II | 353 | 99.72 | purifying | 0.004283 | 0.001224 | 0.2858 | 6.207e-36 | 0.004863 | 0 | 0.01581 | 0.009186 | 2.038 |  |
| rps12 | Ribosomal proteins | 123 | 100 | purifying | 0.001 | 0.0001853 | 0.1853 | 1.624e-10 | 0 | 0 | 0 | 0.05058 | 0.769 |  |
| psaC | Photosystem I | 81 | 100 | purifying | 0.001 | 0.000525 | 0.525 | 4.825e-15 | 0 | 0 | 0 | 0.02882 | 2.135 |  |
| psbE | Photosystem II | 83 | 100 | purifying | 0.001 | 0.0002041 | 0.2041 | 1.229e-07 | 0 | 0 | 0 | 0 | 0.7457 |  |
| psbN | Photosystem II | 43 | 100 | purifying | 0.001 | 0.0003145 | 0.3145 | 2.413e-06 | 0 | 0 | 0 | 0 | 12.26 | short (<50 codons) |
| psbI | Photosystem II | 36 | 100 | purifying | 0.001 | 0.000587 | 0.587 | 7.669e-08 | 0 | 0 | 0 | 0.03198 | 0.4964 | short (<50 codons) |
| rpl36 | Ribosomal proteins | 37 | 100 | purifying | 0.001 | 0.0002446 | 0.2446 | 6.708e-05 | 0 | 0 | 0 | 0.04752 | 9.366 | short (<50 codons) |
| psbM | Photosystem II | 34 | 100 | purifying | 0.001 | 0.001502 | 1.502 | 5.585e-10 | 0 | 0 | 0 | 0.0251 | 7.937 | short (<50 codons) |
| petN | Cytochrome b6f | 29 | 100 | purifying | 0.001 | 0.0003486 | 0.3486 | 4.63e-05 | 0 | 0 | 0 | 0 | 1.902 | short (<50 codons) |

## Do the methods agree?

ng86 vs lwl85: Spearman ρ = 0.981, median |Δω| = 0.0082; ng86 vs ml: Spearman ρ = 0.969, median |Δω| = 0.0230; lwl85 vs ml: Spearman ρ = 0.940, median |Δω| = 0.0279

![methods](plots/methods.png)

## Sliding windows: ycf1 (NP_051117.1)

![windows_ycf1_NP_051117.1](plots/windows_ycf1_NP_051117.1.png)

## Sliding windows: matK

![windows_matK](plots/windows_matK.png)

## Sliding windows: rbcL

![windows_rbcL](plots/windows_rbcL.png)

## Reproducibility

```json
{
  "tool": "evorate 0.1.0",
  "command": "evorate pairs data/chloroplast/A_thaliana.gb data/chloroplast/N_tabacum.gb --orthologs data/chloroplast/A_thaliana__N_tabacum.orthologs.tsv --name-a A_thaliana --name-b N_tabacum --windows ycf1,matK,rbcL --window 60 --step 10 --threads 4 -o examples/chloroplast",
  "python": "3.13.18",
  "biopython": "1.88",
  "numpy": "2.5.3",
  "scipy": "1.18.1",
  "pandas": "3.0.5",
  "parameters": {
    "methods": [
      "ng86",
      "lwl85",
      "ml"
    ],
    "genetic_code": 11,
    "bootstrap": 200,
    "seed": 1,
    "alpha": 0.05,
    "min_dS": 0.01,
    "saturation_dS": 3.0,
    "window": 60,
    "step": 10
  },
  "inputs": [
    {
      "file": "A_thaliana.gb",
      "sha256": "a8b5d8239001f56a5b8b3ff047b10338b839329cf594aad36bfa4755a0dfb480"
    },
    {
      "file": "N_tabacum.gb",
      "sha256": "25c5b39fd25d702c0a390fe5e7480eda0ccc1e4d6d7c388445b4686049412a24"
    },
    {
      "file": "A_thaliana__N_tabacum.orthologs.tsv",
      "sha256": "7b0baf96f6ce45389bbb124c57e3efd3a0551eeb8bf55df06bb388ecca3b1c59"
    }
  ]
}
```
