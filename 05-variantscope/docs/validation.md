# Validation

`python scripts/validate.py` (needs `pip install pysam scikit-allel`; VariantScope itself does not) compares
VariantScope with `bcftools stats` from htslib 1.21 (through pysam 0.24) and with scikit-allel 1.3.13.
Full table: [`validation.tsv`](validation.tsv). Run on 2026-12-06: **40 of 40 checks identical.**

## Counts vs `bcftools stats`

VariantScope is run with `--keep-monomorphic` here, because bcftools counts records whose ALT nobody carries
(phase 3 has 171 such records in the 2 Mb window; by default VariantScope drops them and says so in the funnel).

| File | Records | SNV sites | Multiallelic (SNV) | Ts | Tv | Ts/Tv |
|---|---:|---:|---:|---:|---:|---:|
| phase3 40 kb slice | 1,421 | 1,379 | 8 (7) | 966 | 420 | 2.30 |
| 30x sites 40 kb slice | 2,051 | 1,815 | 0 (0) | 1,213 | 602 | 2.01 |
| phase3 chr22:36–38 Mb | 64,287 | 61,954 | 318 (206) | 44,227 | 17,935 | 2.47 |
| 30x sites chr22:35.6–37.6 Mb | 96,254 | 82,215 | 0 (0) | 56,732 | 25,483 | 2.23 |
| **phase3, whole chr22** | 1,103,547 | 1,060,388 | 6,348 (4,063) | 750,034 | 314,468 | 2.39 |

Every number is identical in both tools. The whole-chromosome row was run once by hand (214 MB file,
about 10 minutes for VariantScope, which decodes the genotypes of 2,504 people, and 10 s for bcftools); there the
"indels + others" totals differ by 12 of 44,031 sites, because bcftools files some replacement alleles
(`T>GG`, `TT>A`) as indels and others as "other", while VariantScope calls all of them COMPLEX.
In the four region files the totals are identical.

The 30x call set is already split into biallelic records, so it has no multiallelic sites; VariantScope reports
the 3,961 positions with more than one record separately.

## Population genetics vs scikit-allel

| File | Hudson Fst AFR–EUR | EAS–EUR | AFR–EAS | π/kb AFR | π/kb EUR | Tajima's D EUR |
|---|---:|---:|---:|---:|---:|---:|
| phase3 40 kb | 0.150324 | 0.113882 | 0.216497 | 0.997148 | 1.138575 | −0.579452 |
| phase3 2 Mb | 0.143406 | 0.106536 | 0.198396 | 1.211637 | 0.892405 | −0.836182 |

Identical to 6 decimals (`allel.hudson_fst` summed as a ratio of averages, `allel.sequence_diversity`,
`allel.tajima_d`, biallelic SNVs).

## Other checks (in the test suite)

- Allele frequencies recomputed from genotypes vs the `AF`, `AFR_AF` … `SAS_AF` tags of phase 3: maximum
  difference 5×10⁻⁵ (the tags have 4 significant digits); every report repeats this self-check.
- The pure-Python tabix reader returns the same lines as `pysam.TabixFile.fetch` for 50 kb of the remote
  phase 3 file; files written by VariantScope's BGZF writer are accepted by `tabix -p vcf`.
- Hand-made VCF with multiallelic, haploid, missing, symbolic and low-QUAL records: every count and filter
  checked by hand (`tests/test_vs_scan.py`).
