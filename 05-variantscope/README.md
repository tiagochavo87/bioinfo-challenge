<div align="center">

# 🔎 VariantScope
### What does a VCF say about a stretch of genome and the people who carry it?

**Tool 05 of the [bioinfo-challenge](../README.md) genomics toolbox**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Data](https://img.shields.io/badge/data-1000%20Genomes%20chr22-1d5fb8)
![bcftools](https://img.shields.io/badge/matches%20bcftools%20stats-exactly-008a17)
![scikit-allel](https://img.shields.io/badge/Fst%20%C2%B7%20%CF%80%20%C2%B7%20Tajima%20D-match%20scikit--allel-008a17)
![No htslib](https://img.shields.io/badge/htslib%20%2F%20pysam-not%20needed-6b7280)
![Tests](https://img.shields.io/badge/tests-49-2a9d8f)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

<img src="docs/img/variantscope_card.png" alt="VariantScope summary for 2 Mb of chromosome 22 in 2,504 genomes" width="900">

</div>

---

## 🎯 The challenge

> **Biological question:** *in this region of the genome, what kinds of variants are there, how common are they, are the calls trustworthy, and how do human populations differ?*

A VCF file is the end point of almost every sequencing pipeline, from population studies to tumour–normal pairs. Before any interpretation it has to be **described**: how many SNVs and indels, whether the transition/transversion ratio looks like real biology or like sequencing noise, how frequencies are distributed, which samples look odd, and which alleles separate populations.

**VariantScope** reads a VCF in pure Python (plain, gzip or bgzip; local or over HTTP), classifies every ALT allele, applies QC filters, and writes one report with the answers. It can also pull **just one region** out of a remote 200 MB chromosome file through its tabix index, so the examples below cost about 30 MB of download.

---

## ⚡ What it does

| | Module | What it gives you |
|:-:|---|---|
| 📥 | **Input** | VCF / VCF.gz / BGZF, local or `https://` (with `.tbi`: only the region is read); multi-sample with genotypes, or sites-only with `AC`/`AN` tags (gnomAD style) |
| 🧬 | **Classification** | every ALT allele as SNV, MNP, insertion, deletion, complex, symbolic SV (`<CN0>`, `<INS:ME:ALU>`, breakends) or `*`; multiallelic sites kept and split per allele |
| 🔁 | **Substitutions** | Ts/Tv (counted as `bcftools stats` does), 12 changes, 6 pyrimidine classes and, with `--reference`, the **96-channel trinucleotide spectrum** used for mutational signatures |
| 📏 | **Indels** | length distribution and the share that would shift the reading frame |
| 📊 | **Frequencies** | singletons, doubletons, rare, low-frequency and common alleles, per group; folded site-frequency spectrum |
| 👤 | **Per sample** | hom-ref / het / hom-alt / missing, het/hom ratio, Ts/Tv, singletons, inbreeding F (as PLINK `--het`, within each group); VAF from `AD` for tumour–normal VCFs |
| 🚦 | **QUAL / FILTER** | QUAL histograms, FILTER counts, **Ts/Tv split by FILTER**, and a funnel that counts every record each filter removed |
| 🗺️ | **Along the chromosome** | variant density, π and Tajima's D per window, with genes shaded |
| 🌍 | **Populations** | private and shared alleles, Hudson F<sub>ST</sub> matrix, most differentiated alleles, genotype PCA, any variant list (`--focus`) |
| 🧾 | **Output** | HTML (self-contained), Markdown, JSON, TSV tables, PNG figures, and a filtered VCF (`variantscope filter`) |

---

## 🌍 Case study 1: 2 Mb around *APOL1* in 2,504 genomes

**Data:** 1000 Genomes phase 3 (GRCh37), chr22:36–38 Mb, 2,504 unrelated people from 26 populations grouped in five continental groups (AFR, AMR, EAS, EUR, SAS). The window holds *APOL1*, whose G1 and G2 alleles protect against African sleeping sickness and raise the risk of kidney disease, and its neighbour *MYH9*. Report: [`examples/phase3_superpopulations`](examples/phase3_superpopulations/variantscope_report.md).

### 1️⃣ What is in the file

<img src="docs/img/phase3_overview.png" width="850">

**64,116 sites** (171 more records in the file have no carrier at all and are dropped): 61,783 SNV sites, 2,324 indel sites, 42 structural variants, 318 multiallelic sites. **Ts/Tv = 2.47**, the same number `bcftools stats` prints. C>T (which includes G>A) dominates the substitutions.

> 💡 Ts/Tv near 2 is usually quoted for human genomes, but that number is for one person's variants over the whole genome. Counted over **sites** in thousands of people it is higher, because rare variants are enriched in fast-mutating CpG transitions; over the whole of chr22 it is 2.39 ([validation](docs/validation.md)). Random errors would give about 0.5.

### 2️⃣ Most variants are rare

<img src="docs/img/phase3_af_spectrum.png" width="850">

41% of the alleles are **singletons** (one copy in 5,008 chromosomes) and 83% are below 1%. Every group has its own rare variants: **14,658 alleles are seen only in Africa**, 9,001 only in East Asia, 5,465 only in Europe.

### 3️⃣ African genomes are the most diverse

<img src="docs/img/phase3_samples.png" width="850">

| Group | Samples | Median non-ref sites per person | Median het genotypes | π per kb |
|---|---:|---:|---:|---:|
| AFR | 661 | 4,274 | 2,797 | **1.21** |
| AMR | 347 | 3,155 | 2,010 | 0.89 |
| EUR | 503 | 3,202 | 2,062 | 0.89 |
| SAS | 489 | 3,167 | 1,953 | 0.86 |
| EAS | 504 | 2,960 | 1,627 | 0.71 |

This is the out-of-Africa bottleneck seen in 2 Mb: people outside Africa carry fewer heterozygous sites. The inbreeding coefficient F stays near 0 in every group (its expectation uses each person's own group), with a small excess in AMR, as expected from admixture.

### 4️⃣ Along the chromosome

<img src="docs/img/phase3_density.png" width="900">

π follows the same order everywhere (AFR highest, EAS lowest), and Tajima's D is negative throughout, the mark of human population growth. One block stands out: **36.15–36.45 Mb has 4–8× lower π and Tajima's D ≈ −2.3 in all five groups**, while the number of variant sites barely drops. Few common variants with many rare ones is what a selective sweep or strong background selection leaves; a 2 Mb scan cannot tell which, but it shows where to look.

### 5️⃣ Populations and *APOL1*

<img src="docs/img/populations_pca.png" width="900">

With nine populations (`--group-by population`), a PCA on 5,944 common SNVs from **only 2 Mb** already separates Africa, East Asia, Europe, South Asia and Peru. F<sub>ST</sub> is 0.006 between CEU and FIN and 0.01 between YRI and GWD, and reaches 0.235 between Peruvians and Yoruba.

| Variant | YRI | GWD | LWK | CEU, FIN, CHB, JPT, GIH, PEL |
|---|---:|---:|---:|---:|
| **G1** rs73885319 (S342G) | **37.5%** | 24.3% | 5.6% | 0 |
| G1 rs60910145 (I384M) | 37.5% | 24.3% | 5.6% | 0 |
| **G2** rs143830837 (6-bp deletion) | 7.9% | **19.5%** | 9.1% | 0 |

G1 and G2 are found only in African populations, at frequencies that differ several-fold even within West Africa, while the region as a whole is no more differentiated than the rest of chr22 (F<sub>ST</sub> AFR–EUR 0.14 here, 0.12 over the whole chromosome).

---

## 🚦 Case study 2: is the call set clean? (30x high-coverage, real QUAL and FILTER)

**Data:** the 1000 Genomes 30x call set (NYGC, GRCh38, 3,202 genomes), sites-only, chr22:35.6–37.6 Mb, plus the GRCh38 reference for the same window. Phase 3 has `QUAL = 100` and `PASS` everywhere, so QC is shown here. Report: [`examples/nygc30x_sites`](examples/nygc30x_sites/variantscope_report.md).

<img src="docs/img/nygc_qual_filter.png" width="900">

| FILTER | Alleles | SNVs | Indels | Ts/Tv |
|---|---:|---:|---:|---:|
| PASS | 90,499 | 79,321 | 11,178 | **2.35** |
| VQSR tranche SNP 99.8–100 | 2,703 | 2,703 | 0 | **0.61** |
| VQSR tranche INDEL 99–100 | 3,052 | 191 | 2,861 | 0.68 |

The calls the variant-quality model rejected have **Ts/Tv ≈ 0.6**, close to the 0.5 of random errors, while PASS calls keep a biological ratio. This is the quickest sanity check of any VCF, and why `--pass-only` matters.

<img src="docs/img/nygc_contexts96.png" width="900">

With `--reference`, each SNV gets its trinucleotide context. **22% of all SNVs are C>T at CpG** (the four tall red bars at ACG, CCG, GCG, TCG): methylated cytosines deaminate to thymine about ten times faster than other bases mutate. The same 96 channels are the input of mutational-signature tools (SBS1 is exactly this CpG pattern) when the VCF comes from a tumour.

<img src="docs/img/nygc_indel_lengths.png" width="700">

1-bp indels dominate (37% of 14,039), and 85% change the length by a number that is not a multiple of 3. Most fall outside exons, so this is not a count of frameshifts, but inside a gene panel the same column flags them.

The independent 30x call set gives the same picture as phase 3: F<sub>ST</sub> AFR–EUR 0.143 vs 0.143, G1 at 28% in AFR vs 26%.

---

## ✅ Validation

`python scripts/validate.py` ([`docs/validation.md`](docs/validation.md)) compares VariantScope with **htslib's `bcftools stats`** (through pysam) and with **scikit-allel**:

| Check | Data | Result |
|---|---|---|
| records, SNV sites, multiallelic sites, multiallelic SNV sites, transitions, transversions | 4 files: 2 committed slices, the 2 Mb phase 3 and 30x windows | **identical** (24/24) |
| indel + other sites | same 4 files | **identical** (4/4) |
| Hudson F<sub>ST</sub> (3 pairs), π per kb (2 groups), Tajima's D | committed slice and 2 Mb window | **identical** to 6 decimals (12/12) |
| allele frequency per group vs the file's own `AF`, `AFR_AF`…`SAS_AF` tags | every allele, 2,504 samples | ≤ 5×10⁻⁵ (the tags are rounded to 4 digits) |
| the remote tabix reader | 50 kb of the phase 3 file over HTTP | line-for-line identical to `pysam.TabixFile.fetch` |

On the **whole of chr22** (1,103,547 records × 2,504 genomes, about 10 minutes) records, SNVs, multiallelic sites and Ts/Tv (750,034 / 314,468) are also identical to `bcftools stats`; the indel and "other" totals differ by 12 sites (0.03%) because the two tools file replacement alleles such as `T>GG` differently.

---

## 🚀 How to run (Windows / PowerShell)

Open a terminal **in the repository folder** and activate the environment from the root README:

```powershell
cd X:\bioinfo-challenge-git
.\.venv\Scripts\Activate.ps1
pip install --no-deps -e 05-variantscope      # once, to add the variantscope command

pytest 05-variantscope\tests -q               # should end with "49 passed"

cd 05-variantscope
python scripts\fetch_1000g.py                 # ~30 MB from the 1000 Genomes mirror on AWS → data\large\

variantscope stats data\large\phase3_chr22_36-38Mb.vcf.gz --panel data\1000g_phase3.panel --highlight APOL1:36649117-36663577 --focus rs73885319,rs143830837 -o results\phase3
start results\phase3\variantscope_report.html

variantscope stats data\large\nygc30x_chr22_35.6-37.6Mb.sites.vcf.gz --reference data\large\GRCh38_chr22_35.6-37.6Mb.fa -o results\nygc
start results\nygc\variantscope_report.html
cd ..
```

Without the download, the committed 40 kb slices work at once: `variantscope stats data\phase3_chr22_APOL1_40kb.vcf.gz --panel data\1000g_phase3.panel -o results\small`.

Only NumPy, pandas and matplotlib are needed: no htslib, pysam or cyvcf2 (they are hard to install on Windows). pysam and scikit-allel are used **only** by `scripts\validate.py`. The 2 Mb × 2,504-genome report takes about 25 s.

🐧 Linux/macOS: same commands with `/`; `make data`, `make demo`, `make validate`, `make card`.

### 🌐 Straight from the server

```powershell
# one region of a remote VCF, without downloading the chromosome
variantscope fetch https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz -r 22:42500000-42600000 --panel data\1000g_phase3.panel --groups YRI,CEU,CHB -o results\cyp2d6.vcf.gz

# or analyse it directly (the .tbi index is read over HTTP too)
variantscope stats https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz -r 22:42500000-42600000 --panel data\1000g_phase3.panel -o results\cyp2d6
```

### ⚙️ Options

```
stats VCF       -o OUTDIR   --reference FASTA   --window 50000   --highlight NAME:START-END   --focus rs1,22:123
filter VCF      -o OUT.vcf.gz      (same filters; a .gz name is written as BGZF, readable by tabix/bcftools)
fetch URL       -r REGION   -o OUT.vcf.gz   --samples / --groups   --drop-info

filters         -r CHROM:START-END   --pass-only   --min-qual Q   --biallelic-only   --types snv,indel,mnp,sv
                --max-missing 0.1   --min-af 0.01   --max-af 0.5   --keep-monomorphic
populations     --panel FILE   --group-by superpopulation|population   --groups YRI,CEU   --samples LIST|FILE
```

Exit codes: `0` ok · `1` error (missing file, malformed VCF, nothing left after filtering…).

### 📂 Outputs

| File | Content |
|---|---|
| `alleles.tsv.gz` | one row per ALT allele: type, Ts/Tv, class, context, AC/AN/AF overall and per group, INFO AFs, VAF per sample |
| `samples.tsv` | per-sample genotype counts, het/hom, Ts/Tv, singletons, F |
| `groups.tsv`, `fst.tsv`, `fst_matrix.tsv`, `private_shared.tsv`, `top_differentiated.tsv`, `pca.tsv` | population comparison |
| `windows.tsv` | density, Ts/Tv, π and Tajima's D per window and group |
| `spectrum.tsv`, `substitutions.tsv`, `contexts96.tsv`, `indel_lengths.tsv`, `af_spectrum.tsv`, `sfs_folded.tsv`, `tstv_by_filter.tsv` | spectra |
| `variantscope_report.html/.md/.json`, `plots/` | report (with input SHA-256, parameters and versions) and figures |

### 🧪 Tumour–normal VCFs

When a VCF has `AD` and at most 20 samples (a Mutect2 or Strelka tumour–normal pair, for example), each allele gets a **variant allele fraction** per sample and the report adds a VAF histogram; `--pass-only`, `--types` and `--reference` (96-channel spectrum) apply as usual.

### 🐍 As a library

```python
from variantscope.io import read_panel
from variantscope.popgen import pairwise_fst, summary_counts
from variantscope.scan import Filters, scan

r = scan("data/phase3_chr22_APOL1_40kb.vcf.gz", Filters(pass_only=True), panel=read_panel("data/1000g_phase3.panel"))
print(summary_counts(r.alleles, r.sites)["ts_tv"])          # 2.3
print(pairwise_fst(r.alleles, r.groups)[0].round(3))        # 5 x 5 Hudson Fst matrix
```

---

## 📚 Data and references

- 1000 Genomes Project Consortium (2015) *A global reference for human genetic variation.* Nature 526:68. Phase 3 release `20130502`, chr22.
- Byrska-Bishop M. et al. (2022) *High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios.* Cell 185:3426. Call set `20201028_3202_raw_GT_with_annot`, chr22.
- Both read from the AWS Open Data mirror `s3://1000genomes` (EBI FTP as fallback) by `scripts/fetch_1000g.py`; slices committed in `data/` were made with `--small`. See [`data/SOURCES.md`](data/SOURCES.md).
- Bhatia G. et al. (2013) *Estimating and interpreting F<sub>ST</sub>: the impact of rare variants.* Genome Res 23:1514 (Hudson estimator, ratio of averages).
- Tajima F. (1989) Genetics 123:585 · Patterson N. et al. (2006) PLoS Genet 2:e190 (PCA scaling) · Genovese G. et al. (2010) Science 329:841 (*APOL1* G1/G2).
- Danecek P. et al. (2021) *Twelve years of SAMtools and BCFtools.* GigaScience 10:giab008 (reference for the counts).

<div align="center">

### 🔎 Tool 05 shipped · ⬅️ [back to the toolbox](../README.md)

</div>
