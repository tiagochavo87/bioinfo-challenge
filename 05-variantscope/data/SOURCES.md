# Data sources

All files come from the 1000 Genomes Project, read from the AWS Open Data mirror
(`https://1000genomes.s3.amazonaws.com`, the same files as `ftp.1000genomes.ebi.ac.uk/vol1/ftp`) by
`scripts/fetch_1000g.py`. Only the requested region is transferred, through each file's tabix index.

| File | Source | Region | Build |
|---|---|---|---|
| `1000g_phase3.panel` | `release/20130502/integrated_call_samples_v3.20130502.ALL.panel` (2,504 samples, 26 populations, 5 superpopulations) | – | – |
| `phase3_chr22_APOL1_40kb.vcf.gz` (+ `.tbi`) | `release/20130502/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz` | 22:36,640,000–36,680,000 (APOL1 and the start of MYH9), all 2,504 samples | GRCh37 |
| `nygc30x_chr22_APOL1_40kb.sites.vcf.gz` (+ `.tbi`) | `1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.recalibrated_variants.annotated.vcf.gz` (sites only; INFO reduced to AC, AN, AF, VQSLOD, culprit, VariantType and AC/AN per superpopulation) | chr22:36,240,000–36,280,000 | GRCh38 |
| `GRCh38_chr22_APOL1_40kb.fa` | `technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa` | same window ± 1 bp | GRCh38 |

`python scripts/fetch_1000g.py` writes the 2 Mb windows used by the examples to `data/large/` (not committed,
about 17 MB): phase 3 22:36,000,000–38,000,000 (64,287 records × 2,504 genomes), the 30x sites
chr22:35,600,000–37,600,000 (96,254 records) and the matching GRCh38 sequence.
`python scripts/fetch_1000g.py --small` rebuilds the slices above; the `.tbi` files were made with `tabix -p vcf`.

Citations: 1000 Genomes Project Consortium, Nature 526:68 (2015); Byrska-Bishop et al., Cell 185:3426 (2022).
The data are public, with no restrictions on use (see the IGSR data reuse statement).
