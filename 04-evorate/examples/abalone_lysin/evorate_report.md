# EvoRate · abalone_lysin

25 sequences × 135 codons · 300 pairs · genetic code 1 · primary method: maximum likelihood, Goldman & Yang 1994 (F3x4)

| pairs | median pairwise ω | pairs with ω > 1 | ω > 1 significant (q < 0.05) | windows (30 codons) with ω > 1 |
|---|---|---|---|---|
| **300** | **0.570** | **60** | **12** | **19** |

## Pairwise ω

Each cell is ω = dN/dS between two sequences. Pairs that are almost identical have too few synonymous differences for a ratio and are left blank.

![omega_heatmap](plots/omega_heatmap.png)

![dn_vs_ds](plots/dn_vs_ds.png)

## Does ω depend on how far apart the sequences are?

Each dot is a pair. When ω falls as dS grows, the amino-acid changes are concentrated in recent divergences (or synonymous sites are saturating in old ones), and the pooled ω of distant pairs underestimates selection between close relatives.

![omega_vs_ds](plots/omega_vs_ds.png)

## Along the gene

NG86 counts pooled over the 53 usable pairs with dS ≤ 0.2 in windows of 30 codons (step 5). The lower panel shows the cumulative synonymous and nonsynonymous differences: where the nonsynonymous curve climbs faster, amino-acid changes accumulate faster than silent ones. Pairs share branches of the tree, so pooled windows are descriptive, not a test.

![windows](plots/windows.png)

| start | end | Sd | Nd | pS | pN | omega |
|---|---|---|---|---|---|---|
| 1 | 30 | 86.83 | 634.2 | 0.08102 | 0.1727 | 2.29 |
| 6 | 35 | 97.83 | 588.2 | 0.08797 | 0.1613 | 1.941 |
| 11 | 40 | 62.5 | 519.5 | 0.05484 | 0.1431 | 2.788 |
| 16 | 45 | 90.17 | 610.8 | 0.07665 | 0.17 | 2.384 |
| 21 | 50 | 90.17 | 627.8 | 0.07801 | 0.1737 | 2.399 |
| 26 | 55 | 81.17 | 551.8 | 0.07284 | 0.151 | 2.2 |
| 31 | 60 | 65.17 | 489.8 | 0.05937 | 0.1334 | 2.374 |
| 36 | 65 | 67.17 | 468.8 | 0.06727 | 0.1243 | 1.928 |
| 41 | 70 | 93.33 | 490.7 | 0.09968 | 0.128 | 1.312 |
| 46 | 75 | 57.67 | 379.3 | 0.06532 | 0.09759 | 1.53 |
| 51 | 80 | 62.67 | 366.3 | 0.06534 | 0.09613 | 1.505 |
| 56 | 85 | 62.67 | 398.3 | 0.06281 | 0.1056 | 1.735 |
| 61 | 90 | 89.67 | 479.3 | 0.08155 | 0.1306 | 1.662 |
| 66 | 95 | 71.67 | 417.3 | 0.05942 | 0.1171 | 2.056 |
| 71 | 100 | 95 | 347 | 0.0788 | 0.09735 | 1.253 |
| 76 | 105 | 89 | 279 | 0.07434 | 0.07809 | 1.053 |
| 81 | 110 | 102.9 | 369.1 | 0.09684 | 0.09956 | 1.03 |
| 101 | 130 | 102.8 | 599.2 | 0.1056 | 0.1578 | 1.557 |
| 106 | 135 | 110.2 | 664.8 | 0.1177 | 0.1891 | 1.702 |

## All pairs

| seq_1 | seq_2 | codons | selection | omega | dN | dS | q | ng86_omega | ng86_omega_lo | ng86_omega_hi | lwl85_omega | ml_kappa | flags |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2_H._sorenseni | 1_H._rufescens | 134 | too few synonymous changes | 6.695 | 0.0658 | 0.009829 | 0.04546 | 3.419 | 1.113 | inf | 2.237 | 3.483 |  |
| 3_H._walallensis | 1_H._rufescens | 133 | too few synonymous changes | 10.36 | 0.1027 | 0.009907 | 0.01268 | 4.719 | 1.892 | inf | 4.987 | 2.039 |  |
| 3_H._walallensis | 2_H._sorenseni | 133 | not significant | 1.832 | 0.05994 | 0.03272 | 0.3873 | 1.521 | 0.619 | 25.96 | 1.233 | 2.182 |  |
| 4_H._kamtschatkana | 1_H._rufescens | 134 | positive | 5.273 | 0.1137 | 0.02157 | 0.02956 | 3.729 | 1.458 | inf | 2.667 | 1.47 |  |
| 4_H._kamtschatkana | 2_H._sorenseni | 134 | not significant | 2.351 | 0.08472 | 0.03603 | 0.2327 | 2.443 | 0.8563 | inf | 2.117 | 0.6758 |  |
| 4_H._kamtschatkana | 3_H._walallensis | 133 | not significant | 2.855 | 0.1333 | 0.0467 | 0.07399 | 2.616 | 1.117 | 10.27 | 2.128 | 1.141 |  |
| 5_H._sieboldii | 1_H._rufescens | 133 | not significant | 1.894 | 0.127 | 0.06706 | 0.2267 | 1.743 | 0.8766 | 5.897 | 1.391 | 1.285 |  |
| 5_H._sieboldii | 2_H._sorenseni | 133 | not significant | 1.879 | 0.1275 | 0.06787 | 0.2369 | 1.491 | 0.7614 | 4.039 | 1.062 | 1.593 |  |
| 5_H._sieboldii | 3_H._walallensis | 133 | not significant | 1.832 | 0.1401 | 0.07645 | 0.2369 | 1.494 | 0.7401 | 4.08 | 1.3 | 1.33 |  |
| 5_H._sieboldii | 4_H._kamtschatkana | 133 | not significant | 1.686 | 0.1547 | 0.09177 | 0.2875 | 1.548 | 0.8778 | 3.802 | 1.15 | 1.092 |  |
| 6_H._discus_hannai | 1_H._rufescens | 133 | not significant | 2.903 | 0.1863 | 0.06416 | 0.05179 | 2.45 | 1.318 | 6.298 | 2.075 | 1.022 |  |
| 6_H._discus_hannai | 2_H._sorenseni | 133 | not significant | 2.58 | 0.1726 | 0.06691 | 0.09267 | 1.98 | 1.104 | 4.013 | 1.509 | 0.984 |  |
| 6_H._discus_hannai | 3_H._walallensis | 134 | not significant | 1.619 | 0.1605 | 0.09915 | 0.392 | 1.414 | 0.731 | 2.672 | 1.505 | 0.7277 |  |
| 6_H._discus_hannai | 4_H._kamtschatkana | 133 | not significant | 2.757 | 0.2072 | 0.07517 | 0.05433 | 2.318 | 1.504 | 5.483 | 1.818 | 0.9257 |  |
| 6_H._discus_hannai | 5_H._sieboldii | 133 | not significant | 1.314 | 0.05865 | 0.04464 | 0.6951 | 1.184 | 0.5134 | 9.142 | 1.257 | 1.265 |  |
| 7_H._gigantea | 1_H._rufescens | 133 | positive | 3.002 | 0.1832 | 0.06104 | 0.04507 | 2.642 | 1.441 | 8.132 | 2.025 | 1.054 |  |
| 7_H._gigantea | 2_H._sorenseni | 133 | not significant | 2.68 | 0.1697 | 0.06334 | 0.07935 | 2.11 | 1.249 | 6.078 | 1.471 | 1.017 |  |
| 7_H._gigantea | 3_H._walallensis | 134 | not significant | 1.697 | 0.1582 | 0.09325 | 0.3481 | 1.48 | 0.8425 | 3.388 | 1.464 | 0.7539 |  |
| 7_H._gigantea | 4_H._kamtschatkana | 133 | positive | 2.936 | 0.2051 | 0.06985 | 0.04546 | 2.471 | 1.329 | 5.726 | 1.773 | 0.9459 |  |
| 7_H._gigantea | 5_H._sieboldii | 133 | not significant | 1.474 | 0.05692 | 0.03863 | 0.5864 | 1.315 | 0.4285 | 6.35 | 1.181 | 1.4 |  |
| 7_H._gigantea | 6_H._discus_hannai | 134 | too few synonymous changes | 99 | 0.006752 | 6.82e-05 | 0.3501 | – | inf | inf | 0.7618 | 2.533 |  |
| 8_H._corrugata | 1_H._rufescens | 133 | not significant | 1.445 | 0.1471 | 0.1018 | 0.4646 | 1.349 | 0.7218 | 3.481 | 1.097 | 1.012 |  |
| 8_H._corrugata | 2_H._sorenseni | 133 | not significant | 1.579 | 0.1391 | 0.08809 | 0.3971 | 1.352 | 0.7078 | 3.14 | 1.181 | 1.014 |  |
| 8_H._corrugata | 3_H._walallensis | 134 | not significant | 1.674 | 0.1711 | 0.1022 | 0.2893 | 1.301 | 0.6888 | 2.873 | 1.067 | 1.442 |  |
| 8_H._corrugata | 4_H._kamtschatkana | 133 | not significant | 1.842 | 0.1792 | 0.09728 | 0.2234 | 1.838 | 1.051 | 3.919 | 1.664 | 0.5776 |  |
| 8_H._corrugata | 5_H._sieboldii | 133 | not significant | 2.736 | 0.137 | 0.05007 | 0.07722 | 2.036 | 0.9475 | 6.747 | 1.43 | 1.582 |  |
| 8_H._corrugata | 6_H._discus_hannai | 134 | positive | 6.798 | 0.186 | 0.02735 | 0.004792 | 3.503 | 1.924 | 10.95 | 2.703 | 1.405 |  |
| 8_H._corrugata | 7_H._gigantea | 134 | positive | 7.118 | 0.1825 | 0.02564 | 0.00413 | 3.922 | 1.934 | 16.28 | 2.628 | 1.449 |  |
| 9_H._cracherodii | 1_H._rufescens | 134 | positive | 2.731 | 0.239 | 0.08751 | 0.04264 | 1.985 | 1.206 | 4.632 | 1.692 | 1.473 |  |
| 9_H._cracherodii | 2_H._sorenseni | 134 | not significant | 2.487 | 0.228 | 0.09169 | 0.06283 | 1.843 | 0.9836 | 4.017 | 1.414 | 1.519 |  |
| 9_H._cracherodii | 3_H._walallensis | 134 | not significant | 2.35 | 0.2514 | 0.107 | 0.06436 | 1.61 | 0.9133 | 3.229 | 1.438 | 1.656 |  |
| 9_H._cracherodii | 4_H._kamtschatkana | 134 | not significant | 2.487 | 0.2807 | 0.1129 | 0.05433 | 1.91 | 1.091 | 4.02 | 1.815 | 0.9841 |  |
| 9_H._cracherodii | 5_H._sieboldii | 133 | positive | 5.084 | 0.1672 | 0.03288 | 0.01023 | 2.814 | 1.201 | 13.13 | 2.54 | 2.329 |  |
| 9_H._cracherodii | 6_H._discus_hannai | 134 | positive | 3.098 | 0.187 | 0.06036 | 0.04206 | 2.059 | 1.113 | 5.949 | 2.028 | 1.766 |  |
| 9_H._cracherodii | 7_H._gigantea | 134 | positive | 3.375 | 0.1892 | 0.05606 | 0.02831 | 2.247 | 1.18 | 5.984 | 2.024 | 1.924 |  |
| 9_H._cracherodii | 8_H._corrugata | 134 | not significant | 1.822 | 0.1451 | 0.07965 | 0.2095 | 1.341 | 0.6602 | 3.761 | 1.156 | 2.535 |  |
| 10_H._fulgens | 1_H._rufescens | 133 | not significant | 1.197 | 0.2494 | 0.2084 | 0.6302 | 1.156 | 0.6955 | 2.292 | 1.216 | 1.196 |  |
| 10_H._fulgens | 2_H._sorenseni | 133 | not significant | 1.257 | 0.2555 | 0.2033 | 0.5421 | 1.191 | 0.741 | 2.378 | 1.133 | 1.262 |  |
| 10_H._fulgens | 3_H._walallensis | 134 | not significant | 1.021 | 0.2508 | 0.2455 | 0.952 | 0.9619 | 0.587 | 1.833 | 0.9898 | 1.459 |  |
| 10_H._fulgens | 4_H._kamtschatkana | 133 | not significant | 1.009 | 0.2411 | 0.239 | 0.9809 | 1.068 | 0.6036 | 1.936 | 1.032 | 1.099 |  |
| 10_H._fulgens | 5_H._sieboldii | 133 | not significant | 1.973 | 0.2656 | 0.1346 | 0.101 | 1.609 | 0.8934 | 3.18 | 1.489 | 1.571 |  |
| 10_H._fulgens | 6_H._discus_hannai | 134 | not significant | 1.605 | 0.2612 | 0.1628 | 0.2369 | 1.42 | 0.8455 | 2.718 | 1.271 | 1.369 |  |
| 10_H._fulgens | 7_H._gigantea | 134 | not significant | 1.52 | 0.2508 | 0.165 | 0.2968 | 1.367 | 0.787 | 2.382 | 1.285 | 1.324 |  |
| 10_H._fulgens | 8_H._corrugata | 134 | not significant | 1.821 | 0.2549 | 0.14 | 0.1278 | 1.555 | 0.8228 | 2.98 | 1.605 | 1.403 |  |
| 10_H._fulgens | 9_H._cracherodii | 134 | not significant | 1.873 | 0.2984 | 0.1593 | 0.09921 | 1.569 | 0.8528 | 3.448 | 1.87 | 1.603 |  |
| 11_H._roei | 1_H._rufescens | 131 | purifying | 0.4634 | 0.3665 | 0.7909 | 0.01528 | 0.4688 | 0.277 | 0.7286 | 0.4355 | 1.371 |  |
| 11_H._roei | 2_H._sorenseni | 131 | purifying | 0.4137 | 0.341 | 0.8243 | 0.004994 | 0.4467 | 0.2773 | 0.6831 | 0.3921 | 1.213 |  |
| 11_H._roei | 3_H._walallensis | 132 | purifying | 0.4107 | 0.3518 | 0.8564 | 0.004114 | 0.4192 | 0.2626 | 0.7164 | 0.3894 | 1.321 |  |
| 11_H._roei | 4_H._kamtschatkana | 131 | purifying | 0.4774 | 0.3892 | 0.8153 | 0.02384 | 0.541 | 0.3529 | 0.8395 | 0.4612 | 1.001 |  |
| 11_H._roei | 5_H._sieboldii | 131 | purifying | 0.4491 | 0.3201 | 0.7126 | 0.01271 | 0.4423 | 0.2694 | 0.7344 | 0.4008 | 1.511 |  |
| 11_H._roei | 6_H._discus_hannai | 132 | purifying | 0.4118 | 0.353 | 0.8571 | 0.004141 | 0.422 | 0.2566 | 0.7086 | 0.418 | 1.327 |  |
| 11_H._roei | 7_H._gigantea | 132 | purifying | 0.4273 | 0.3533 | 0.8268 | 0.005151 | 0.4383 | 0.2722 | 0.7221 | 0.421 | 1.354 |  |
| 11_H._roei | 8_H._corrugata | 132 | purifying | 0.4276 | 0.3262 | 0.7629 | 0.004556 | 0.3765 | 0.2162 | 0.5969 | 0.3652 | 1.942 |  |
| 11_H._roei | 9_H._cracherodii | 132 | purifying | 0.5076 | 0.3617 | 0.7125 | 0.02859 | 0.4657 | 0.27 | 0.7846 | 0.471 | 1.855 |  |
| 11_H._roei | 10_H._fulgens | 132 | purifying | 0.4512 | 0.3476 | 0.7705 | 0.007654 | 0.4433 | 0.2741 | 0.7102 | 0.4518 | 1.654 |  |
| 12_H._scalaris | 1_H._rufescens | 131 | purifying | 0.4734 | 0.4087 | 0.8633 | 0.01552 | 0.4611 | 0.2594 | 0.6663 | 0.4296 | 1.584 |  |
| 12_H._scalaris | 2_H._sorenseni | 131 | purifying | 0.4099 | 0.3641 | 0.8883 | 0.004114 | 0.4215 | 0.2754 | 0.687 | 0.372 | 1.43 |  |
| 12_H._scalaris | 3_H._walallensis | 132 | purifying | 0.4016 | 0.3657 | 0.9106 | 0.003128 | 0.3986 | 0.2417 | 0.6022 | 0.368 | 1.499 |  |
| 12_H._scalaris | 4_H._kamtschatkana | 131 | purifying | 0.5055 | 0.4323 | 0.8552 | 0.03148 | 0.5226 | 0.3405 | 0.8971 | 0.4559 | 1.513 |  |
| 12_H._scalaris | 5_H._sieboldii | 131 | purifying | 0.425 | 0.339 | 0.7977 | 0.006063 | 0.4108 | 0.2444 | 0.6323 | 0.3707 | 1.742 |  |
| 12_H._scalaris | 6_H._discus_hannai | 132 | purifying | 0.3823 | 0.3761 | 0.9836 | 0.002905 | 0.3996 | 0.2455 | 0.6255 | 0.3781 | 1.525 |  |
| 12_H._scalaris | 7_H._gigantea | 132 | purifying | 0.3984 | 0.3769 | 0.9462 | 0.003602 | 0.4151 | 0.2583 | 0.6564 | 0.3802 | 1.554 |  |
| 12_H._scalaris | 8_H._corrugata | 132 | purifying | 0.3688 | 0.3197 | 0.8669 | 0.001683 | 0.3343 | 0.1829 | 0.5716 | 0.3242 | 2.064 |  |
| 12_H._scalaris | 9_H._cracherodii | 132 | purifying | 0.3942 | 0.3563 | 0.9038 | 0.00383 | 0.3867 | 0.2466 | 0.6598 | 0.4046 | 1.782 |  |
| 12_H._scalaris | 10_H._fulgens | 132 | not significant | 0.564 | 0.442 | 0.7837 | 0.0503 | 0.5079 | 0.3156 | 0.7585 | 0.5058 | 2.179 |  |
| 12_H._scalaris | 11_H._roei | 132 | not significant | 2.274 | 0.1292 | 0.05681 | 0.1414 | 1.588 | 0.7867 | 4.742 | 1.259 | 1.759 |  |
| 13_H._laevigata | 1_H._rufescens | 131 | purifying | 0.4824 | 0.4084 | 0.8467 | 0.01837 | 0.4589 | 0.2566 | 0.724 | 0.453 | 1.636 |  |
| 13_H._laevigata | 2_H._sorenseni | 131 | purifying | 0.4211 | 0.3642 | 0.865 | 0.004556 | 0.4194 | 0.2396 | 0.6207 | 0.3845 | 1.483 |  |
| 13_H._laevigata | 3_H._walallensis | 132 | purifying | 0.3697 | 0.3498 | 0.946 | 0.001683 | 0.3716 | 0.2041 | 0.6616 | 0.3649 | 1.302 |  |
| 13_H._laevigata | 4_H._kamtschatkana | 131 | purifying | 0.5131 | 0.4352 | 0.8481 | 0.03444 | 0.5272 | 0.3277 | 0.7655 | 0.4753 | 1.367 |  |
| 13_H._laevigata | 5_H._sieboldii | 131 | purifying | 0.372 | 0.322 | 0.8656 | 0.002629 | 0.3487 | 0.1888 | 0.5597 | 0.3567 | 1.871 |  |
| 13_H._laevigata | 6_H._discus_hannai | 132 | purifying | 0.381 | 0.3696 | 0.9701 | 0.002535 | 0.366 | 0.2007 | 0.6125 | 0.4079 | 1.598 |  |
| 13_H._laevigata | 7_H._gigantea | 132 | purifying | 0.397 | 0.3707 | 0.9337 | 0.002905 | 0.3802 | 0.2039 | 0.6556 | 0.4098 | 1.63 |  |
| 13_H._laevigata | 8_H._corrugata | 132 | purifying | 0.4123 | 0.3465 | 0.8404 | 0.00326 | 0.3504 | 0.2111 | 0.586 | 0.36 | 1.949 |  |
| 13_H._laevigata | 9_H._cracherodii | 132 | purifying | 0.4792 | 0.3918 | 0.8176 | 0.01528 | 0.4341 | 0.267 | 0.7511 | 0.4616 | 1.961 |  |
| 13_H._laevigata | 10_H._fulgens | 132 | purifying | 0.5359 | 0.4101 | 0.7654 | 0.03148 | 0.4823 | 0.2855 | 0.8415 | 0.507 | 1.775 |  |
| 13_H._laevigata | 11_H._roei | 132 | not significant | 2.127 | 0.1197 | 0.05625 | 0.1508 | 1.56 | 0.7939 | 4.382 | 1.274 | 2.536 |  |
| 13_H._laevigata | 12_H._scalaris | 132 | not significant | 2.227 | 0.1033 | 0.04639 | 0.1589 | 1.52 | 0.7483 | 4.144 | 1.315 | 2.695 |  |
| 14_H._cyclobates | 1_H._rufescens | 132 | not significant | 0.6106 | 0.4766 | 0.7805 | 0.104 | 0.6729 | 0.3954 | 1.085 | 0.6331 | 1.452 |  |
| 14_H._cyclobates | 2_H._sorenseni | 132 | not significant | 0.6006 | 0.4449 | 0.7407 | 0.09267 | 0.6917 | 0.4519 | 1.118 | 0.6146 | 1.25 |  |
| 14_H._cyclobates | 3_H._walallensis | 132 | not significant | 0.5541 | 0.4602 | 0.8305 | 0.05148 | 0.5795 | 0.371 | 0.966 | 0.5238 | 1.519 |  |
| 14_H._cyclobates | 4_H._kamtschatkana | 132 | not significant | 0.6466 | 0.5192 | 0.8029 | 0.1727 | 0.7896 | 0.5169 | 1.166 | 0.7067 | 1.012 |  |
| 14_H._cyclobates | 5_H._sieboldii | 132 | not significant | 0.6346 | 0.4739 | 0.7468 | 0.1425 | 0.6439 | 0.3933 | 1.009 | 0.5946 | 1.71 |  |
| 14_H._cyclobates | 6_H._discus_hannai | 132 | not significant | 0.5972 | 0.5112 | 0.8561 | 0.09193 | 0.6261 | 0.3734 | 1.103 | 0.6227 | 1.486 |  |
| 14_H._cyclobates | 7_H._gigantea | 132 | not significant | 0.6187 | 0.5158 | 0.8336 | 0.1139 | 0.6591 | 0.3771 | 1.009 | 0.6368 | 1.432 |  |
| 14_H._cyclobates | 8_H._corrugata | 132 | not significant | 0.6084 | 0.4445 | 0.7306 | 0.09267 | 0.6007 | 0.3406 | 0.9169 | 0.5557 | 1.854 |  |
| 14_H._cyclobates | 9_H._cracherodii | 132 | not significant | 0.7681 | 0.5066 | 0.6596 | 0.392 | 0.757 | 0.4747 | 1.273 | 0.6593 | 1.904 |  |
| 14_H._cyclobates | 10_H._fulgens | 132 | not significant | 0.7059 | 0.4787 | 0.6782 | 0.2369 | 0.6911 | 0.4442 | 1.212 | 0.7272 | 1.679 |  |
| 14_H._cyclobates | 11_H._roei | 131 | positive | 3.414 | 0.2602 | 0.07623 | 0.01243 | 2.209 | 1.202 | 5.062 | 1.935 | 2.547 |  |
| 14_H._cyclobates | 12_H._scalaris | 131 | positive | 2.832 | 0.2794 | 0.09867 | 0.02562 | 2.085 | 1.175 | 4.177 | 1.541 | 1.708 |  |
| 14_H._cyclobates | 13_H._laevigata | 131 | not significant | 2.383 | 0.26 | 0.1091 | 0.05433 | 1.84 | 1.018 | 4.135 | 1.644 | 1.494 |  |
| 15_H._rubra | 1_H._rufescens | 131 | not significant | 0.5424 | 0.4093 | 0.7546 | 0.05025 | 0.5483 | 0.3504 | 0.9622 | 0.4967 | 1.65 |  |
| 15_H._rubra | 2_H._sorenseni | 131 | purifying | 0.4993 | 0.3731 | 0.7472 | 0.02699 | 0.5299 | 0.3214 | 0.8619 | 0.4435 | 1.529 |  |
| 15_H._rubra | 3_H._walallensis | 132 | purifying | 0.4119 | 0.3518 | 0.8541 | 0.00413 | 0.4426 | 0.2585 | 0.6911 | 0.3978 | 1.338 |  |
| 15_H._rubra | 4_H._kamtschatkana | 131 | not significant | 0.5699 | 0.4349 | 0.7631 | 0.07416 | 0.6308 | 0.4173 | 0.9556 | 0.5244 | 1.257 |  |
| 15_H._rubra | 5_H._sieboldii | 131 | purifying | 0.4969 | 0.3549 | 0.7143 | 0.03074 | 0.4783 | 0.2919 | 0.8108 | 0.4364 | 1.981 |  |
| 15_H._rubra | 6_H._discus_hannai | 132 | purifying | 0.402 | 0.3666 | 0.9119 | 0.004114 | 0.4206 | 0.2371 | 0.6831 | 0.43 | 1.484 |  |
| 15_H._rubra | 7_H._gigantea | 132 | purifying | 0.4163 | 0.3667 | 0.8807 | 0.004608 | 0.437 | 0.2634 | 0.7075 | 0.4338 | 1.511 |  |
| 15_H._rubra | 8_H._corrugata | 132 | purifying | 0.477 | 0.3479 | 0.7294 | 0.01271 | 0.4349 | 0.278 | 0.7481 | 0.4092 | 2.092 |  |
| 15_H._rubra | 9_H._cracherodii | 132 | not significant | 0.5952 | 0.4083 | 0.6861 | 0.08571 | 0.5606 | 0.3448 | 0.9121 | 0.5405 | 2.053 |  |
| 15_H._rubra | 10_H._fulgens | 132 | not significant | 0.5979 | 0.4224 | 0.7066 | 0.08308 | 0.6215 | 0.4018 | 1.054 | 0.6325 | 1.391 |  |
| 15_H._rubra | 11_H._roei | 132 | not significant | 1.933 | 0.1298 | 0.06712 | 0.2231 | 1.376 | 0.7434 | 2.931 | 1.376 | 2.033 |  |
| 15_H._rubra | 12_H._scalaris | 132 | not significant | 2.039 | 0.1752 | 0.08591 | 0.1167 | 1.493 | 0.8195 | 3.322 | 1.153 | 2.296 |  |
| 15_H._rubra | 13_H._laevigata | 132 | not significant | 1.215 | 0.141 | 0.1161 | 0.6548 | 1.026 | 0.5376 | 2.308 | 1.007 | 1.542 |  |
| 15_H._rubra | 14_H._cyclobates | 131 | positive | 2.938 | 0.2051 | 0.0698 | 0.04483 | 1.668 | 0.9551 | 3.54 | 1.633 | 2.447 |  |
| 16_H._conicopora | 1_H._rufescens | 131 | not significant | 0.5435 | 0.4094 | 0.7532 | 0.0503 | 0.5483 | 0.3415 | 0.9733 | 0.4967 | 1.649 |  |
| 16_H._conicopora | 2_H._sorenseni | 131 | purifying | 0.5004 | 0.3732 | 0.7458 | 0.02703 | 0.5299 | 0.3099 | 0.8122 | 0.4435 | 1.528 |  |
| 16_H._conicopora | 3_H._walallensis | 132 | purifying | 0.4128 | 0.3519 | 0.8525 | 0.004141 | 0.4426 | 0.2597 | 0.7217 | 0.3978 | 1.338 |  |
| 16_H._conicopora | 4_H._kamtschatkana | 131 | not significant | 0.5694 | 0.4347 | 0.7634 | 0.07399 | 0.6308 | 0.3852 | 0.9844 | 0.5244 | 1.251 |  |
| 16_H._conicopora | 5_H._sieboldii | 131 | purifying | 0.4979 | 0.355 | 0.713 | 0.03089 | 0.4783 | 0.2968 | 0.8675 | 0.4364 | 1.98 |  |
| 16_H._conicopora | 6_H._discus_hannai | 132 | purifying | 0.4213 | 0.3803 | 0.9026 | 0.005438 | 0.4331 | 0.2434 | 0.7012 | 0.4433 | 1.577 |  |
| 16_H._conicopora | 7_H._gigantea | 132 | purifying | 0.4359 | 0.3803 | 0.8723 | 0.007014 | 0.45 | 0.2751 | 0.7042 | 0.4472 | 1.604 |  |
| 16_H._conicopora | 8_H._corrugata | 132 | purifying | 0.4779 | 0.348 | 0.7282 | 0.01271 | 0.4349 | 0.2756 | 0.7698 | 0.4092 | 2.091 |  |
| 16_H._conicopora | 9_H._cracherodii | 132 | not significant | 0.5703 | 0.3942 | 0.6912 | 0.06527 | 0.5448 | 0.3425 | 0.8946 | 0.5241 | 1.943 |  |
| 16_H._conicopora | 10_H._fulgens | 132 | not significant | 0.5976 | 0.4229 | 0.7077 | 0.08308 | 0.6215 | 0.387 | 0.9644 | 0.6325 | 1.396 |  |
| 16_H._conicopora | 11_H._roei | 132 | not significant | 1.93 | 0.1298 | 0.06722 | 0.2234 | 1.376 | 0.6709 | 3.802 | 1.376 | 2.033 |  |
| 16_H._conicopora | 12_H._scalaris | 132 | not significant | 2.039 | 0.1753 | 0.08595 | 0.1167 | 1.493 | 0.8427 | 3.951 | 1.153 | 2.301 |  |
| 16_H._conicopora | 13_H._laevigata | 132 | not significant | 1.215 | 0.1411 | 0.1162 | 0.6548 | 1.026 | 0.5489 | 2.343 | 1.007 | 1.546 |  |
| 16_H._conicopora | 14_H._cyclobates | 131 | not significant | 2.685 | 0.1939 | 0.07221 | 0.06436 | 1.632 | 0.9153 | 3.482 | 1.696 | 2.216 |  |
| 16_H._conicopora | 15_H._rubra | 132 | too few synonymous changes | 99 | 0.008054 | 8.135e-05 | 0.2408 | – | inf | inf | – | 999 |  |

… 180 more rows in the TSV file.

## Do the methods agree?

![methods](plots/methods.png)

## Reproducibility

```json
{
  "tool": "evorate 0.1.0",
  "command": "evorate align data/lysin/lysin.fasta --name abalone_lysin --window-max-ds 0.2 --threads 4 -o examples/abalone_lysin",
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
    "genetic_code": 1,
    "bootstrap": 200,
    "seed": 1,
    "alpha": 0.05,
    "min_dS": 0.01,
    "saturation_dS": 3.0,
    "window": 30,
    "step": 5
  },
  "inputs": [
    {
      "file": "lysin.fasta",
      "sha256": "426458c53c3cac9012b46b8e2ebd539318761c7cfe750b1fc589188e0e209aa7"
    }
  ]
}
```
