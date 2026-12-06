# GenoQC report: `ecoli_k12_first10kb.fasta`

**Overall status: PASS**  
SHA-256: `b84a8b3c3e7130b7485ac63da29c9f5cecc234f5cd490e0c3e3a6f375c49e92b`  
Window/step: 500/100 bp · GenoQC 0.1.0 · 2026-12-06T11:09:54+00:00

## Assembly summary

| metric | value |
|---|---|
| n_sequences | 1 |
| total_length | 10,000 |
| min_length | 10,000 |
| max_length | 10,000 |
| mean_length | 10,000 |
| N50 | 10,000 |
| L50 | 1 |
| N90 | 10,000 |
| L90 | 1 |
| gc_percent | 52.07 |
| n_count | 0 |
| n_percent | 0 |
| n_per_100kb | 0 |
| ambiguous_count | 0 |
| invalid_count | 0 |

## Per-sequence QC

| id                           | status   |   length |   gc_percent |   n_percent |   ambiguous |   longest_homopolymer |   cpg_obs_exp |   gc_outlier_windows |
|:-----------------------------|:---------|---------:|-------------:|------------:|------------:|----------------------:|--------------:|---------------------:|
| gi|49175990|ref|NC_000913.2| | PASS     |    10000 |        52.07 |           0 |           0 |                     9 |        1.1405 |                    0 |

### gi|49175990|ref|NC_000913.2|: PASS

| check | status | value | rule |
|---|---|---|---|
| N content | PASS | 0.000% (0 gaps) | WARN > 1.0%, FAIL > 5.0% |
| IUPAC ambiguous bases | PASS | 0 | WARN > 0 |
| Invalid characters | PASS | 0 | FAIL > 0 |
| Sequence length | PASS | 10,000 bp | WARN < 500 bp |
| Longest homopolymer | PASS | 9 (T) | WARN > 20 |
| GC outlier windows | PASS | 0/96 (0.00%) | abs(robust z) > 3.5 vs. genome-wide windows; WARN if > 5.0% of windows |

## Figures

![composition](plots/composition.png)
![gc_hist](plots/gc_hist.png)
![lengths](plots/lengths.png)
![dinucleotide_rho](plots/dinucleotide_rho.png)
![windows:gi|49175990|ref|NC_000913.2|](plots/windows_gi_49175990_ref_NC_000913.2_.png)
