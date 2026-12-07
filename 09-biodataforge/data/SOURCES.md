# Data sources

Everything here is public and was fetched by `scripts/fetch_data.py --small`, which rebuilds these files
byte for byte (gzip members are written without a timestamp). FASTA excerpts are read with HTTP range
requests through each reference's `.fai`, so only the bases needed are transferred.

| File | What | Source |
|---|---|---|
| `yeast/Ensembl_R64-1-1.fa.gz` | *S. cerevisiae* S288C genome, Ensembl R64-1-1 (17 sequences, `I`…`XVI`, `Mito`) | Illumina iGenomes on AWS: `s3://ngi-igenomes/igenomes/Saccharomyces_cerevisiae/Ensembl/R64-1-1/Sequence/WholeGenomeFasta/genome.fa` |
| `yeast/Ensembl_R64-1-1.genes.gtf.gz` | Ensembl R64-1-1 gene annotation (GTF) as packaged by iGenomes | same build, `Annotation/Genes/genes.gtf` |
| `yeast/Ensembl_EF2.genes.gtf.gz` | Ensembl EF2 gene annotation (Ensembl release 60 assembly) | `…/Saccharomyces_cerevisiae/Ensembl/EF2/Annotation/Genes/genes.gtf` |
| `human_mt/Broad_b37_MT.fa` | `MT` of the GATK b37 bundle (rCRS) | `https://broad-references.s3.amazonaws.com/hg19/v0/Homo_sapiens_assembly19.fasta` |
| `human_mt/UCSC_hg19_chrM.fa` | `chrM` of UCSC hg19 (NC_001807, 16,571 bp) | iGenomes `Homo_sapiens/UCSC/hg19/Sequence/WholeGenomeFasta/genome.fa` |
| `human_mt/UCSC_hg38_chrM.fa` | `chrM` of UCSC hg38 (rCRS) | iGenomes `Homo_sapiens/UCSC/hg38/…/genome.fa` |
| `human_mt/1000G_GRCh38_chrM.fa` | `chrM` of the 1000 Genomes GRCh38 analysis set (rCRS) | `https://1000genomes.s3.amazonaws.com/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa` |
| `human_mt/iGenomes_NCBI_GRCh38_chrM.fa` | `chrM` of iGenomes NCBI GRCh38 (rCRS) | iGenomes `Homo_sapiens/NCBI/GRCh38/…/genome.fa` |
| `human_chr22/GRCh37_22_two_windows.fa` | two 40 kb windows of chromosome 22, GRCh37 (Broad b37): 22:36,640,000–36,680,000 (APOL1 in GRCh37 coordinates) and 22:36,239,999–36,280,001 (APOL1 in GRCh38 coordinates) | Broad b37 FASTA above |
| `human_chr22/GRCh38_chr22_two_windows.fa` | the same two coordinate windows on GRCh38 | 1000 Genomes GRCh38 analysis set above |
| `human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz` | UCSC hg38 RefSeq genes (GTF), chr22:35.5–37.7 Mb | iGenomes `Homo_sapiens/UCSC/hg38/Annotation/Genes/genes.gtf` |
| `human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz` | Ensembl 75 GRCh37 genes (refFlat / genePred), 22:35.9–38.1 Mb | iGenomes `Homo_sapiens/Ensembl/GRCh37/Annotation/Genes/refFlat.txt.gz` |
| `human_chr22/phase3_chr22_APOL1_40kb.vcf.gz` | 1000 Genomes phase 3, 22:36,640,000–36,680,000, 2,504 genomes (GRCh37) | copied from `05-variantscope/data` (see its SOURCES.md) |
| `human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz` | 1000 Genomes 30x high-coverage call set (NYGC), chr22:36,240,000–36,280,000, sites only (GRCh38) | copied from `05-variantscope/data` |
| `tables/1000g_phase3.panel` | 1000 Genomes phase 3 sample panel (2,504 samples), left exactly as distributed (header with two trailing empty cells) | copied from `05-variantscope/data` |
| `genbank/NC_000932.gb`, `.faa` | *Arabidopsis thaliana* chloroplast genome, NCBI RefSeq record and its protein FASTA | Biopython test files (`Tests/GenBank` on GitHub, biopython/biopython) |
| `genbank/NC_005816.gb`, `.faa` | *Yersinia pestis* plasmid pPCP1, NCBI RefSeq record and its protein FASTA | Biopython test files |

## Not committed (`data/large/`, created by `scripts/fetch_data.py`)

* `python scripts/fetch_data.py` (about 37 MB): the whole-genome FASTA of UCSC sacCer3, iGenomes NCBI build 3.1
  and Ensembl EF2, used by the yeast case study.
* `python scripts/fetch_data.py --validation` (about 110 MB, plus bcftools for the VCF slices): full chr22 of
  GRCh37 and GRCh38, and sites-only slices of chr22:30–40 Mb from both 1000 Genomes call sets
  (`ALL.chr22.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz` and
  `20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.recalibrated_variants.annotated.vcf.gz`, INFO reduced to
  AC, AF, AN and VariantType), read through their tabix indexes.

## Use and citation

iGenomes repackage Ensembl, UCSC and NCBI releases, which are free to use. The 1000 Genomes data have no
restrictions on use (IGSR data reuse statement); cite The 1000 Genomes Project Consortium, *Nature* 526:68 (2015)
and Byrska-Bishop et al., *Cell* 185:3426 (2022). The GenBank records are NCBI RefSeq entries, redistributed in
Biopython's test suite under its BSD-style licence. S288C reference: Engel et al., *G3* 4:389 (2014). rCRS:
Andrews et al., *Nat Genet* 23:147 (1999).
