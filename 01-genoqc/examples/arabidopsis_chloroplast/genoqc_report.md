# GenoQC report: `NC_000932.gb`

**Overall status: PASS**  
SHA-256: `a8b5d8239001f56a5b8b3ff047b10338b839329cf594aad36bfa4755a0dfb480`  
Window/step: 1000/500 bp · GenoQC 0.1.0 · 2026-12-06T11:09:50+00:00

## Assembly summary

| metric | value |
|---|---|
| n_sequences | 1 |
| total_length | 154,478 |
| min_length | 154,478 |
| max_length | 154,478 |
| mean_length | 154,478 |
| N50 | 154,478 |
| L50 | 1 |
| N90 | 154,478 |
| L90 | 1 |
| gc_percent | 36.29 |
| n_count | 0 |
| n_percent | 0 |
| n_per_100kb | 0 |
| ambiguous_count | 0 |
| invalid_count | 0 |

## Per-sequence QC

| id          | status   |   length |   gc_percent |   n_percent |   ambiguous |   longest_homopolymer |   cpg_obs_exp |   gc_outlier_windows |
|:------------|:---------|---------:|-------------:|------------:|------------:|----------------------:|--------------:|---------------------:|
| NC_000932.1 | PASS     |   154478 |      36.2938 |           0 |           0 |                    17 |        0.9122 |                    3 |

### NC_000932.1: PASS

| check | status | value | rule |
|---|---|---|---|
| N content | PASS | 0.000% (0 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | PASS | 0 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | PASS | 154,478 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 17 (A) | WARN > 20 |
| GC outlier windows | PASS | 3/309 (0.97%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

## Figures

![composition](plots/composition.png)
![gc_hist](plots/gc_hist.png)
![lengths](plots/lengths.png)
![dinucleotide_rho](plots/dinucleotide_rho.png)
![windows:NC_000932.1](plots/windows_NC_000932.1.png)
