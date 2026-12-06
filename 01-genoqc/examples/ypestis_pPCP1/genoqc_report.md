# GenoQC report: `NC_005816.fna`

**Overall status: PASS**  
SHA-256: `ecf45b132b98f149284dd214eea45801d6bab2de084f8843f366351d80fd4a3f`  
Window/step: 500/250 bp · GenoQC 0.1.0 · 2026-12-06T11:09:52+00:00

## Assembly summary

| metric | value |
|---|---|
| n_sequences | 1 |
| total_length | 9,609 |
| min_length | 9,609 |
| max_length | 9,609 |
| mean_length | 9,609 |
| N50 | 9,609 |
| L50 | 1 |
| N90 | 9,609 |
| L90 | 1 |
| gc_percent | 45.26 |
| n_count | 0 |
| n_percent | 0 |
| n_per_100kb | 0 |
| ambiguous_count | 0 |
| invalid_count | 0 |

## Per-sequence QC

| id                           | status   |   length |   gc_percent |   n_percent |   ambiguous |   longest_homopolymer |   cpg_obs_exp |   gc_outlier_windows |
|:-----------------------------|:---------|---------:|-------------:|------------:|------------:|----------------------:|--------------:|---------------------:|
| gi|45478711|ref|NC_005816.1| | PASS     |     9609 |      45.2597 |           0 |           0 |                     8 |        0.9828 |                    0 |

### gi|45478711|ref|NC_005816.1|: PASS

| check | status | value | rule |
|---|---|---|---|
| N content | PASS | 0.000% (0 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | PASS | 0 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | PASS | 9,609 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 8 (T) | WARN > 20 |
| GC outlier windows | PASS | 0/37 (0.00%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

## Figures

![composition](plots/composition.png)
![gc_hist](plots/gc_hist.png)
![lengths](plots/lengths.png)
![dinucleotide_rho](plots/dinucleotide_rho.png)
![windows:gi|45478711|ref|NC_005816.1|](plots/windows_gi_45478711_ref_NC_005816.1_.png)
