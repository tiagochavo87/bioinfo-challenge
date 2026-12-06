# GenoQC report: `demo_draft.fasta`

**Overall status: FAIL**  
SHA-256: `931c8ce30a9658d632cd6bc9cc5734fb597a11f7ef3ceda2759ca215595f942e`  
Window/step: 1000/500 bp · GenoQC 0.1.0 · 2026-12-06T11:09:56+00:00

## Assembly summary

| metric | value |
|---|---|
| n_sequences | 9 |
| total_length | 153,900 |
| min_length | 400 |
| max_length | 52,000 |
| mean_length | 17,100 |
| N50 | 31,000 |
| L50 | 2 |
| N90 | 9,000 |
| L90 | 6 |
| gc_percent | 36.41 |
| n_count | 2,000 |
| n_percent | 1.3 |
| n_per_100kb | 1,300 |
| ambiguous_count | 6 |
| invalid_count | 0 |

## Per-sequence QC

| id        | status   |   length |   gc_percent |   n_percent |   ambiguous |   longest_homopolymer |   cpg_obs_exp |   gc_outlier_windows |
|:----------|:---------|---------:|-------------:|------------:|------------:|----------------------:|--------------:|---------------------:|
| contig_01 | PASS     |    52000 |      34.2519 |      0      |           0 |                    15 |        0.9052 |                    0 |
| contig_02 | PASS     |    31000 |      33.7273 |      0.6452 |           0 |                    16 |        0.9547 |                    0 |
| contig_03 | PASS     |    24000 |      41.7375 |      0      |           0 |                    17 |        0.8807 |                    1 |
| contig_04 | FAIL     |    18000 |      32.9938 |     10      |           0 |                    12 |        0.9055 |                    0 |
| contig_05 | WARN     |    12000 |      43.33   |      0      |           6 |                    13 |        0.8748 |                    0 |
| contig_06 | PASS     |     9000 |      40.0444 |      0      |           0 |                    17 |        0.9043 |                    0 |
| contig_07 | PASS     |     5000 |      36.64   |      0      |           0 |                     9 |        0.8881 |                    0 |
| contig_08 | PASS     |     2500 |      38.2    |      0      |           0 |                     7 |        0.8561 |                    0 |
| contig_09 | WARN     |      400 |      39.5    |      0      |           0 |                     5 |        0.9048 |                    0 |

### contig_01: PASS

| check | status | value | rule |
|---|---|---|---|
| N content | PASS | 0.000% (0 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | PASS | 0 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | PASS | 52,000 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 15 (A) | WARN > 20 |
| GC outlier windows | PASS | 0/103 (0.00%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

### contig_02: PASS

| check | status | value | rule |
|---|---|---|---|
| N content | PASS | 0.645% (2 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | PASS | 0 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | PASS | 31,000 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 16 (T) | WARN > 20 |
| GC outlier windows | PASS | 0/61 (0.00%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

### contig_03: PASS

| check | status | value | rule |
|---|---|---|---|
| N content | PASS | 0.000% (0 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | PASS | 0 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | PASS | 24,000 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 17 (A) | WARN > 20 |
| GC outlier windows | PASS | 1/47 (2.13%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

### contig_04: FAIL

| check | status | value | rule |
|---|---|---|---|
| N content | FAIL | 10.000% (1 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | PASS | 0 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | PASS | 18,000 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 12 (T) | WARN > 20 |
| GC outlier windows | PASS | 0/32 (0.00%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

### contig_05: WARN

| check | status | value | rule |
|---|---|---|---|
| N content | PASS | 0.000% (0 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | WARN | 6 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | PASS | 12,000 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 13 (T) | WARN > 20 |
| GC outlier windows | PASS | 0/23 (0.00%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

### contig_06: PASS

| check | status | value | rule |
|---|---|---|---|
| N content | PASS | 0.000% (0 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | PASS | 0 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | PASS | 9,000 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 17 (T) | WARN > 20 |
| GC outlier windows | PASS | 0/17 (0.00%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

### contig_07: PASS

| check | status | value | rule |
|---|---|---|---|
| N content | PASS | 0.000% (0 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | PASS | 0 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | PASS | 5,000 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 9 (T) | WARN > 20 |
| GC outlier windows | PASS | 0/9 (0.00%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

### contig_08: PASS

| check | status | value | rule |
|---|---|---|---|
| N content | PASS | 0.000% (0 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | PASS | 0 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | PASS | 2,500 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 7 (A) | WARN > 20 |
| GC outlier windows | PASS | 0/4 (0.00%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

### contig_09: WARN

| check | status | value | rule |
|---|---|---|---|
| N content | PASS | 0.000% (0 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | PASS | 0 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | WARN | 400 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 5 (C) | WARN > 20 |
| GC outlier windows | PASS | 0/1 (0.00%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

## Figures

![composition](plots/composition.png)
![gc_hist](plots/gc_hist.png)
![lengths](plots/lengths.png)
![dinucleotide_rho](plots/dinucleotide_rho.png)
![windows:contig_01](plots/windows_contig_01.png)
![windows:contig_02](plots/windows_contig_02.png)
![windows:contig_03](plots/windows_contig_03.png)
![windows:contig_04](plots/windows_contig_04.png)
![windows:contig_05](plots/windows_contig_05.png)
![windows:contig_06](plots/windows_contig_06.png)
![windows:contig_07](plots/windows_contig_07.png)
![windows:contig_08](plots/windows_contig_08.png)
