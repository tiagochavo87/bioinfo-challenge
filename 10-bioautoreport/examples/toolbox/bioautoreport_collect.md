# bioinfo-challenge: 38 analyses of 9 tools, checked and repeated

Results, data lineage, input integrity and provenance of every report found under bioinfo-challenge/

| runs (reports) | tools | distinct input files | inputs verified by SHA-256 | runs with complete provenance | inputs shared across tools |
|---|---|---|---|---|---|
| **38** | **9** | **72** | **107/118** | **22/38** | **3** |

## Key findings

- ⚠️ **28 of 31** repeated runs reproduce their committed JSON (26 bit-for-bit, 2 within a relative tolerance of 1e-06); 8,233 values compared.
- ⚠️ abalone_lysin, chloroplast, physical_essential: only floating-point numbers move (largest relative difference 7.2e-05); no category, count or label changes. Typical of numerical optimisation run with other library versions.
- ℹ️ 7 runs skipped: input not on disk.
- ✅ **107 of 118** input files named in the reports are on disk and every one still matches its recorded SHA-256.
- ⚠️ **11** inputs are not on disk (data/large/Ensembl_EF2.fa, data/large/UCSC_sacCer3.fa, data/large/hg38/chr21.fa and 4 more): 7 runs cannot be repeated until the tool's fetch script downloads them (they are large files kept out of git).
- ℹ️ **A_thaliana.gb** (`a8b5d8239001…`) is the most shared input: the same bytes are stored 4 times under 2 names (A_thaliana.gb, NC_000932.gb) and read by 5 runs of 4 tools (BioDataForge, EvoRate, GenoQC, OrthologFinder). 2 other file(s) also cross tools.
- ⚠️ The reports were made with different library versions: numpy 2.5.5 (18 runs) / 2.5.3 (16 runs); pandas 3.1.2 (18 runs) / 3.0.5 (16 runs). This environment has python 3.13.18, biopython 1.88, matplotlib 3.11.2, networkx 3.7, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1.
- ⚠️ Provenance gaps: no command line (GenoQC); no library versions (GenoQC); no timestamp (EvoRate, GeneNetwork, OrthologFinder, VariantScope); no `parameters` block (VariantScope).
- ⚠️ GeneNetwork, VariantScope read 9606.protein.aliases.v12.0.genes.txt.gz, 9606.protein.info.v12.0.names.txt.gz, GRCh38_chr22_35.6-37.6Mb.fa without recording a SHA-256 (5 runs): a changed copy would go unnoticed.
- ⚠️ **23 of 34** recorded commands cannot be pasted back into a shell as written (a `--name` with spaces or parentheses was stored without quotes). The replay scripts below quote them correctly for bash and PowerShell.
- ℹ️ 4 commands rebuilt from the recorded input and parameters (GenoQC does not store its command line).

## Results at a glance

One card per report: the numbers that matter and what they mean, taken from the report's JSON. The link opens the original HTML report.

### 01 · GenoQC

**arabidopsis chloroplast** (qc) · 4/6 provenance items · 1 input · 2026-12-06

- status: **PASS**
- sequences: **1**
- total bp: **154,478**
- N50: **154,478**
- GC %: **36.29**
- 1 sequence(s), 154,478 bp, GC 36.29 %: QC **PASS**
- [report](../../../01-genoqc/examples/arabidopsis_chloroplast/genoqc_report.html)

**demo draft** (qc) · 4/6 provenance items · 1 input · 2026-12-06

- status: **FAIL**
- sequences: **9**
- total bp: **153,900**
- N50: **31,000**
- GC %: **36.41**
- 9 sequence(s), 153,900 bp, GC 36.41 %: QC **FAIL**; 3 sequence(s) flagged (FAIL, WARN)
- [report](../../../01-genoqc/examples/demo_draft/genoqc_report.html)

**ecoli k12 10kb** (qc) · 4/6 provenance items · 1 input · 2026-12-06

- status: **PASS**
- sequences: **1**
- total bp: **10,000**
- N50: **10,000**
- GC %: **52.07**
- 1 sequence(s), 10,000 bp, GC 52.07 %: QC **PASS**
- [report](../../../01-genoqc/examples/ecoli_k12_10kb/genoqc_report.html)

**ypestis pPCP1** (qc) · 4/6 provenance items · 1 input · 2026-12-06

- status: **PASS**
- sequences: **1**
- total bp: **9609**
- N50: **9609**
- GC %: **45.26**
- 1 sequence(s), 9,609 bp, GC 45.26 %: QC **PASS**
- [report](../../../01-genoqc/examples/ypestis_pPCP1/genoqc_report.html)

### 02 · PhyloCompare

**bootstrap support** (consensus) · 6/6 provenance items · 2 inputs · 2026-12-06

- trees: **1001**
- consensus splits: **27**
- mean RF to consensus: **8.508**
- reference mean support: **0.8415**
- 1,001 trees, majority-rule consensus with 27 splits; pythonidae_ml splits have mean support 0.84 (3 below 0.5)
- [report](../../../02-phylocompare/examples/bootstrap_support/phylocompare_report.html)

**methods and genes** (matrix) · 6/6 provenance items · 8 inputs · 2026-12-06

- trees: **8**
- mean RF: **31.61**
- mean nRF: **0.5284**
- medoid: **pythonidae_ml**
- 8 trees, mean RF 31.6 (range 0–54), medoid **pythonidae_ml**
- [report](../../../02-phylocompare/examples/methods_and_genes/phylocompare_report.html)

**ml vs nj** (compare) · 6/6 provenance items · 2 inputs · 2026-12-06

- taxa: **33**
- RF: **10**
- normalised RF: **0.1667**
- conflicting splits: **10**
- **pythonidae_ml** vs **concatenated_nj**: RF 10 of 60 (nRF 0.17); 10 splits conflict, 0 are only unresolved
- [report](../../../02-phylocompare/examples/ml_vs_nj/phylocompare_report.html)

**mrbayes consensus** (consensus) · 6/6 provenance items · 5 inputs · 2026-12-06

- trees: **304**
- consensus splits: **29**
- mean RF to consensus: **5.329**
- reference mean support: **0.8742**
- 304 trees, majority-rule consensus with 29 splits; pythonidae_ml splits have mean support 0.87 (3 below 0.5)
- [report](../../../02-phylocompare/examples/mrbayes_consensus/phylocompare_report.html)

**mrbayes convergence** (matrix) · 6/6 provenance items · 4 inputs · 2026-12-06

- trees: **152**
- mean RF: **7.733**
- mean nRF: **0.1289**
- medoid: **run1#36**
- 152 trees, mean RF 7.7 (range 0–16), medoid **run1#36**; RF within runs 7.72 vs between runs 7.74
- [report](../../../02-phylocompare/examples/mrbayes_convergence/phylocompare_report.html)

### 03 · OrthologFinder

**chloroplast rbh** (rbh) · 5/6 provenance items · 2 inputs · no date

- RBH pairs: **97**
- median identity %: **93.94**
- gene-order ρ: **0.9631**
- precision: **1**
- recall: **1**
- A_thaliana × N_tabacum: **97** reciprocal best hits, median identity 93.9 %; against gene names precision 1.00, recall 1.00
- [report](../../../03-orthologfinder/examples/chloroplast_rbh/orthologfinder_report.html)

**mycoplasma groups** (groups) · 5/6 provenance items · 4 inputs · no date

- proteomes: **4**
- groups (2+): **519**
- core: **261**
- core single-copy: **254**
- 4 proteomes: 261 ortholog groups in all, 254 single-copy, 1065 singletons
- [report](../../../03-orthologfinder/examples/mycoplasma_groups/orthologfinder_groups.html)

**mycoplasma rbh** (rbh) · 5/6 provenance items · 2 inputs · no date

- RBH pairs: **372**
- median identity %: **44.9**
- gene-order ρ: **-0.2612**
- precision: **0.8847**
- recall: **0.9775**
- M_genitalium × M_gallisepticum: **372** reciprocal best hits, median identity 44.9 %; against gene names precision 0.88, recall 0.98
- [report](../../../03-orthologfinder/examples/mycoplasma_rbh/orthologfinder_report.html)

### 04 · EvoRate

**abalone lysin** (align) · 5/6 provenance items · 1 input · no date

- sequences: **25**
- pairs: **300**
- median ω: **0.5701**
- pairs ω > 1: **60**
- positive (LRT): **12**
- 25 sequences, 300 pairs: median ω 0.57, 12 pairs with significant positive selection; peak window codons 11–40 (ω 2.79)
- [report](../../../04-evorate/examples/abalone_lysin/evorate_report.html)

**chloroplast** (pairs) · 5/6 provenance items · 3 inputs · no date

- genes: **79**
- median ω: **0.09086**
- purifying: **76**
- positive: **0**
- concatenated ω (ML): **0.1614**
- A_thaliana vs N_tabacum: median ω = 0.091 over 79 genes; 76 under purifying selection, 0 positive; highest ω rpl23 (0.63)
- [report](../../../04-evorate/examples/chloroplast/evorate_report.html)

### 05 · VariantScope

**nygc30x sites** (stats) · 3/6 provenance items · 1 input · no date

- records: **96,254**
- SNV sites: **82,215**
- indel sites: **14,039**
- Ts/Tv: **2.226**
- samples: **0**
- 96,254 records in chr22:35,600,007-37,599,991: Ts/Tv 2.23; highest FST AFR–EAS = 0.193
- [report](../../../05-variantscope/examples/nygc30x_sites/variantscope_report.html)

**phase3 populations** (stats) · 4/6 provenance items · 2 inputs · no date

- records: **40,675**
- SNV sites: **38,493**
- indel sites: **2175**
- Ts/Tv: **2.506**
- samples: **913**
- 40,675 records in 22:36,000,047-37,999,990: Ts/Tv 2.51; highest FST PEL–YRI = 0.235
- [report](../../../05-variantscope/examples/phase3_populations/variantscope_report.html)

**phase3 superpopulations** (stats) · 4/6 provenance items · 2 inputs · no date

- records: **64,116**
- SNV sites: **61,783**
- indel sites: **2324**
- Ts/Tv: **2.469**
- samples: **2504**
- 64,116 records in 22:36,000,047-37,999,998: Ts/Tv 2.47; highest FST AFR–EAS = 0.198
- [report](../../../05-variantscope/examples/phase3_superpopulations/variantscope_report.html)

### 06 · GeneNetwork

**functional vs physical** (compare) · 4/6 provenance items · 2 inputs · no date

- shared genes: **10,746**
- edge Jaccard: **0.4202**
- degree ρ: **0.7485**
- shared hubs: **318**
- functional (score >= 700) vs physical (score >= 700): edge Jaccard 0.42, degree ρ 0.75, 318 shared hubs (27 expected)
- [report](../../../06-genenetwork/examples/functional_vs_physical/genenetwork_compare.html)

**physical essential** (analyze) · 4/6 provenance items · 3 inputs · no date

- genes: **10,746**
- edges: **86,519**
- modules: **155**
- top hub: **RPS27A**
- AUC essential (degree): **0.8355**
- 10,746 genes, 86,519 edges, 155 modules; top hub **RPS27A** (degree 434); essential genes have higher degree, AUC 0.84
- [report](../../../06-genenetwork/examples/physical_essential/genenetwork_report.html)

**string essential** (analyze) · 4/6 provenance items · 3 inputs · no date

- genes: **16,201**
- edges: **236,930**
- modules: **65**
- top hub: **RPS27A**
- AUC essential (degree): **0.8642**
- 16,201 genes, 236,930 edges, 65 modules; top hub **RPS27A** (degree 589); essential genes have higher degree, AUC 0.86
- [report](../../../06-genenetwork/examples/string_essential/genenetwork_report.html)

**tp53 neighbourhood** (analyze) · 4/6 provenance items · 1 input · no date

- genes: **250**
- edges: **5868**
- modules: **4**
- top hub: **TP53**
- 250 genes, 5,868 edges, 4 modules; top hub **TP53** (degree 249)
- [report](../../../06-genenetwork/examples/tp53_neighbourhood/genenetwork_report.html)

### 07 · PromoterScan

**chr21 cpg islands ggf** (cpg) · 6/6 provenance items · 2 inputs · 2026-12-07

- islands: **1589**
- bp scanned: **46,709,983**
- median length: **321**
- TSS in island %: **59.07**
- 1,589 CpG islands (Gardiner-Garden & Frommer 1987); 59.1 % of TSSs fall in one vs 2.8 % of random positions
- [report](../../../07-promoterscan/examples/chr21_cpg_islands_ggf/promoterscan_cpg.html)

**hg38 cpg islands tj** (cpg) · 6/6 provenance items · 1 input · 2026-12-07

- islands: **25,076**
- bp scanned: **3,088,269,832**
- median length: **780**
- TSS in island %: **60.4**
- 25,076 CpG islands (Takai & Jones 2002); 60.4 % of TSSs fall in one vs 1.8 % of random positions
- [report](../../../07-promoterscan/examples/hg38_cpg_islands_tj/promoterscan_cpg.html)

**hg38 promoters** (analyze) · 6/6 provenance items · 2 inputs · 2026-12-07

- promoters: **19,094**
- HCP: **12,138**
- motifs enriched: **523**
- positional motifs: **402**
- 19,094 promoters, 67.6 % with a CpG island; 523 of 879 motifs enriched over shuffles (top KLF14, 2.67×); 402 positionally constrained
- [report](../../../07-promoterscan/examples/hg38_promoters/promoterscan_report.html)

**six promoters scan** (scan) · 6/6 provenance items · 2 inputs · 2026-12-07

- sequences: **6**
- motifs: **14**
- sites: **52**
- 52 sites of 14 motifs in 6 promoters; most frequent TBP (19 sites, 1.8 expected)
- [report](../../../07-promoterscan/examples/six_promoters_scan/promoterscan_scan.html)

### 08 · ProteinStability

**bacteriorhodopsin** (protein) · 6/6 provenance items · 1 input · 2026-12-07

- proteins: **1**
- length: **262**
- Theoretical pI: **4.62**
- GRAVY: **0.723**
- Instability index: **27.03**
- ProtParam set for P02945 pI 4.62, GRAVY 0.723, II 27.03
- [report](../../../08-proteinstability/examples/bacteriorhodopsin/proteinstability_protein.html)

**four human proteins** (protein) · 6/6 provenance items · 1 input · 2026-12-07

- proteins: **4**
- ProtParam set for P02768 pI 5.92, GRAVY -0.354, II 39.06; P04637 pI 6.33, GRAVY -0.756, II 73.59; P06454 pI 3.69, GRAVY -1.971, II 72.90; P68871 pI 6.74, GRAVY 0.014, II 6.16
- [report](../../../08-proteinstability/examples/four_human_proteins/proteinstability_protein.html)

**growth temperature** (compare) · 6/6 provenance items · 17 inputs · 2026-12-07

- proteomes: **16**
- families: **230**
- IVYWREL fraction rising: **228**
- 16 proteomes: IVYWREL fraction rises with growth temperature in 228 of 230 protein families; instability index ρ = -0.59 (p = 0.017)
- [report](../../../08-proteinstability/examples/growth_temperature/proteinstability_compare.html)

**human proteome** (profile) · 6/6 provenance items · 1 input · 2026-12-07

- proteins: **20,611**
- median pI: **7.074**
- median GRAVY: **-0.3624**
- unstable (II ≥ 40) %: **77.7**
- 20,611 proteins: median pI 7.07, 77.7 % called unstable by the instability index
- [report](../../../08-proteinstability/examples/human_proteome/proteinstability_report.html)

**meltome tm** (tm) · 6/6 provenance items · 1 input · 2026-12-07

- organisms: **4**
- best CV R²: **0.2393**
- best predictor: **composition**
- instability index vs melting temperature, Spearman ρ: bsub 0.06, ecoli -0.12, human -0.30, yeast 0.06; best model composition (human, CV R² 0.24)
- [report](../../../08-proteinstability/examples/meltome_tm/proteinstability_tm.html)

### 09 · BioDataForge

**1000g panel** (tidy) · 6/6 provenance items · 1 input · 2026-12-07

- columns: **4**
- issues: **2**
- findings: **3**
- rows with fewer cells than the widest row (padded): 2,504.
- [report](../../../09-biodataforge/examples/1000g_panel/biodataforge_tidy.html)

**apol1 two builds** (variants) · 6/6 provenance items · 6 inputs · 2026-12-07

- VCF × reference: **4**
- findings: **7**
- On GRCh38 genes, where REF matches only 22.1 %, the same positions of phase3_chr22_APOL1_40kb fall in: CACNG2 1,431. No error is raised; only the gene names are wrong.
- [report](../../../09-biodataforge/examples/apol1_two_builds/biodataforge_variants.html)

**apol1 wrong build** (variants) · 6/6 provenance items · 5 inputs · 2026-12-07

- VCF × reference: **2**
- findings: **5**
- phase3_chr22_APOL1_40kb was processed on GRCh38 because --build said so, but its REF alleles match GRCh38 for only 22.1 %. Every position, gene and region below is placed on the wrong sequence.
- [report](../../../09-biodataforge/examples/apol1_wrong_build/biodataforge_variants.html)

**chloroplast genbank** (annotation) · 6/6 provenance items · 2 inputs · 2026-12-07

- FASTA tested: **1**
- findings: **4**
- On NC_000932, 98.8 % translate cleanly (1 no start codon).
- [report](../../../09-biodataforge/examples/chloroplast_genbank/biodataforge_annotation.html)

**human mitochondrion** (contigs) · 6/6 provenance items · 5 inputs · 2026-12-07

- sources: **5**
- findings: **2**
- UCSC_hg38, 1000G_GRCh38, iGenomes_NCBI_GRCh38, Broad_b37 hold exactly the same sequence (identical digests), under 2 naming systems (e.g. chrM / MT): alias.tsv maps one to the other.
- [report](../../../09-biodataforge/examples/human_mitochondrion/biodataforge_contigs.html)

**inspect all** (inspect) · 6/6 provenance items · 9 inputs · 2026-12-07

- files: **9**
- errors: **0**
- warnings: **3**
- file × FASTA fits: **4/14**
- 9 files inspected: 0 errors, 3 warnings; 4 of 14 file × FASTA pairs work as is
- [report](../../../09-biodataforge/examples/inspect_all/biodataforge_inspect.html)

**yeast annotation** (annotation) · 6/6 provenance items · 5 inputs · 2026-12-07

- FASTA tested: **3**
- findings: **8**
- On Ensembl_R64, 99.97 % of 6,692 coding transcripts translate cleanly (2 internal stop).
- [report](../../../09-biodataforge/examples/yeast_annotation/biodataforge_annotation.html)

**yeast assemblies** (contigs) · 6/6 provenance items · 6 inputs · 2026-12-07

- sources: **4**
- findings: **4**
- Ensembl_R64, UCSC_sacCer3, NCBI_build3.1 hold exactly the same 17 sequences (identical digests), under 2 naming systems (e.g. I / chrI): alias.tsv maps one to the other.
- [report](../../../09-biodataforge/examples/yeast_assemblies/biodataforge_contigs.html)

## All runs

| tool | command | example | headline | inputs | inputs match | inputs changed | inputs missing | provenance | command recorded | date | id |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 01 GenoQC | qc | arabidopsis_chloroplast | 1 sequence(s), 154,478 bp, GC 36.29 %: QC **PASS** | 1 | 1 | 0 | 0 | 4/6 | reconstructed | 2026-12-06 11:09 | 01-genoqc/examples/arabidopsis_chloroplast |
| 01 GenoQC | qc | demo_draft | 9 sequence(s), 153,900 bp, GC 36.41 %: QC **FAIL**; 3 sequence(s) flagged (FAIL, WARN) | 1 | 1 | 0 | 0 | 4/6 | reconstructed | 2026-12-06 11:09 | 01-genoqc/examples/demo_draft |
| 01 GenoQC | qc | ecoli_k12_10kb | 1 sequence(s), 10,000 bp, GC 52.07 %: QC **PASS** | 1 | 1 | 0 | 0 | 4/6 | reconstructed | 2026-12-06 11:09 | 01-genoqc/examples/ecoli_k12_10kb |
| 01 GenoQC | qc | ypestis_pPCP1 | 1 sequence(s), 9,609 bp, GC 45.26 %: QC **PASS** | 1 | 1 | 0 | 0 | 4/6 | reconstructed | 2026-12-06 11:09 | 01-genoqc/examples/ypestis_pPCP1 |
| 02 PhyloCompare | consensus | bootstrap_support | 1,001 trees, majority-rule consensus with 27 splits; pythonidae_ml splits have mean support 0.84 (3 below 0.5) | 2 | 2 | 0 | 0 | 6/6 | recorded | 2026-12-06 13:26 | 02-phylocompare/examples/bootstrap_support |
| 02 PhyloCompare | matrix | methods_and_genes | 8 trees, mean RF 31.6 (range 0–54), medoid **pythonidae_ml** | 8 | 8 | 0 | 0 | 6/6 | recorded | 2026-12-06 13:26 | 02-phylocompare/examples/methods_and_genes |
| 02 PhyloCompare | compare | ml_vs_nj | **pythonidae_ml** vs **concatenated_nj**: RF 10 of 60 (nRF 0.17); 10 splits conflict, 0 are only unresolved | 2 | 2 | 0 | 0 | 6/6 | recorded | 2026-12-06 13:26 | 02-phylocompare/examples/ml_vs_nj |
| 02 PhyloCompare | consensus | mrbayes_consensus | 304 trees, majority-rule consensus with 29 splits; pythonidae_ml splits have mean support 0.87 (3 below 0.5) | 5 | 5 | 0 | 0 | 6/6 | recorded | 2026-12-06 13:26 | 02-phylocompare/examples/mrbayes_consensus |
| 02 PhyloCompare | matrix | mrbayes_convergence | 152 trees, mean RF 7.7 (range 0–16), medoid **run1#36**; RF within runs 7.72 vs between runs 7.74 | 4 | 4 | 0 | 0 | 6/6 | recorded | 2026-12-06 13:26 | 02-phylocompare/examples/mrbayes_convergence |
| 03 OrthologFinder | rbh | chloroplast_rbh | A_thaliana × N_tabacum: **97** reciprocal best hits, median identity 93.9 %; against gene names precision 1.00, recall 1.00 | 2 | 2 | 0 | 0 | 5/6 | recorded |  | 03-orthologfinder/examples/chloroplast_rbh |
| 03 OrthologFinder | groups | mycoplasma_groups | 4 proteomes: 261 ortholog groups in all, 254 single-copy, 1065 singletons | 4 | 4 | 0 | 0 | 5/6 | recorded |  | 03-orthologfinder/examples/mycoplasma_groups |
| 03 OrthologFinder | rbh | mycoplasma_rbh | M_genitalium × M_gallisepticum: **372** reciprocal best hits, median identity 44.9 %; against gene names precision 0.88, recall 0.98 | 2 | 2 | 0 | 0 | 5/6 | recorded |  | 03-orthologfinder/examples/mycoplasma_rbh |
| 04 EvoRate | align | abalone_lysin | 25 sequences, 300 pairs: median ω 0.57, 12 pairs with significant positive selection; peak window codons 11–40 (ω 2.79) | 1 | 1 | 0 | 0 | 5/6 | recorded |  | 04-evorate/examples/abalone_lysin |
| 04 EvoRate | pairs | chloroplast | A_thaliana vs N_tabacum: median ω = 0.091 over 79 genes; 76 under purifying selection, 0 positive; highest ω rpl23 (0.63) | 3 | 3 | 0 | 0 | 5/6 | recorded |  | 04-evorate/examples/chloroplast |
| 05 VariantScope | stats | nygc30x_sites | 96,254 records in chr22:35,600,007-37,599,991: Ts/Tv 2.23; highest FST AFR–EAS = 0.193 | 1 | 0 | 0 | 1 | 3/6 | recorded |  | 05-variantscope/examples/nygc30x_sites |
| 05 VariantScope | stats | phase3_populations | 40,675 records in 22:36,000,047-37,999,990: Ts/Tv 2.51; highest FST PEL–YRI = 0.235 | 2 | 1 | 0 | 1 | 4/6 | recorded |  | 05-variantscope/examples/phase3_populations |
| 05 VariantScope | stats | phase3_superpopulations | 64,116 records in 22:36,000,047-37,999,998: Ts/Tv 2.47; highest FST AFR–EAS = 0.198 | 2 | 1 | 0 | 1 | 4/6 | recorded |  | 05-variantscope/examples/phase3_superpopulations |
| 06 GeneNetwork | compare | functional_vs_physical | functional (score >= 700) vs physical (score >= 700): edge Jaccard 0.42, degree ρ 0.75, 318 shared hubs (27 expected) | 2 | 2 | 0 | 0 | 4/6 | recorded |  | 06-genenetwork/examples/functional_vs_physical |
| 06 GeneNetwork | analyze | physical_essential | 10,746 genes, 86,519 edges, 155 modules; top hub **RPS27A** (degree 434); essential genes have higher degree, AUC 0.84 | 3 | 3 | 0 | 0 | 4/6 | recorded |  | 06-genenetwork/examples/physical_essential |
| 06 GeneNetwork | analyze | string_essential | 16,201 genes, 236,930 edges, 65 modules; top hub **RPS27A** (degree 589); essential genes have higher degree, AUC 0.86 | 3 | 3 | 0 | 0 | 4/6 | recorded |  | 06-genenetwork/examples/string_essential |
| 06 GeneNetwork | analyze | tp53_neighbourhood | 250 genes, 5,868 edges, 4 modules; top hub **TP53** (degree 249) | 1 | 1 | 0 | 0 | 4/6 | recorded |  | 06-genenetwork/examples/tp53_neighbourhood |
| 07 PromoterScan | cpg | chr21_cpg_islands_ggf | 1,589 CpG islands (Gardiner-Garden & Frommer 1987); 59.1 % of TSSs fall in one vs 2.8 % of random positions | 2 | 0 | 0 | 2 | 6/6 | recorded | 2026-12-07 00:54 | 07-promoterscan/examples/chr21_cpg_islands_ggf |
| 07 PromoterScan | cpg | hg38_cpg_islands_tj | 25,076 CpG islands (Takai & Jones 2002); 60.4 % of TSSs fall in one vs 1.8 % of random positions | 1 | 0 | 0 | 1 | 6/6 | recorded | 2026-12-07 00:54 | 07-promoterscan/examples/hg38_cpg_islands_tj |
| 07 PromoterScan | analyze | hg38_promoters | 19,094 promoters, 67.6 % with a CpG island; 523 of 879 motifs enriched over shuffles (top KLF14, 2.67×); 402 positionally constrained | 2 | 2 | 0 | 0 | 6/6 | recorded | 2026-12-07 00:44 | 07-promoterscan/examples/hg38_promoters |
| 07 PromoterScan | scan | six_promoters_scan | 52 sites of 14 motifs in 6 promoters; most frequent TBP (19 sites, 1.8 expected) | 2 | 2 | 0 | 0 | 6/6 | recorded | 2026-12-07 00:44 | 07-promoterscan/examples/six_promoters_scan |
| 08 ProteinStability | protein | bacteriorhodopsin | ProtParam set for P02945 pI 4.62, GRAVY 0.723, II 27.03 | 1 | 1 | 0 | 0 | 6/6 | recorded | 2026-12-07 02:16 | 08-proteinstability/examples/bacteriorhodopsin |
| 08 ProteinStability | protein | four_human_proteins | ProtParam set for P02768 pI 5.92, GRAVY -0.354, II 39.06; P04637 pI 6.33, GRAVY -0.756, II 73.59; P06454 pI 3.69, GRAVY -1.971, II 72.90; P68871 pI 6.74, GRAVY 0.014, II 6.16 | 1 | 1 | 0 | 0 | 6/6 | recorded | 2026-12-07 02:16 | 08-proteinstability/examples/four_human_proteins |
| 08 ProteinStability | compare | growth_temperature | 16 proteomes: IVYWREL fraction rises with growth temperature in 228 of 230 protein families; instability index ρ = -0.59 (p = 0.017) | 17 | 17 | 0 | 0 | 6/6 | recorded | 2026-12-07 02:16 | 08-proteinstability/examples/growth_temperature |
| 08 ProteinStability | profile | human_proteome | 20,611 proteins: median pI 7.07, 77.7 % called unstable by the instability index | 1 | 1 | 0 | 0 | 6/6 | recorded | 2026-12-07 02:15 | 08-proteinstability/examples/human_proteome |
| 08 ProteinStability | tm | meltome_tm | instability index vs melting temperature, Spearman ρ: bsub 0.06, ecoli -0.12, human -0.30, yeast 0.06; best model composition (human, CV R² 0.24) | 1 | 1 | 0 | 0 | 6/6 | recorded | 2026-12-07 02:16 | 08-proteinstability/examples/meltome_tm |
| 09 BioDataForge | tidy | 1000g_panel | rows with fewer cells than the widest row (padded): 2,504. | 1 | 1 | 0 | 0 | 6/6 | recorded | 2026-12-07 13:03 | 09-biodataforge/examples/1000g_panel |
| 09 BioDataForge | variants | apol1_two_builds | On GRCh38 genes, where REF matches only 22.1 %, the same positions of phase3_chr22_APOL1_40kb fall in: CACNG2 1,431. No error is raised; only the gene names are wrong. | 6 | 6 | 0 | 0 | 6/6 | recorded | 2026-12-07 13:03 | 09-biodataforge/examples/apol1_two_builds |
| 09 BioDataForge | variants | apol1_wrong_build | phase3_chr22_APOL1_40kb was processed on GRCh38 because --build said so, but its REF alleles match GRCh38 for only 22.1 %. Every position, gene and region below is placed on the wrong sequence. | 5 | 5 | 0 | 0 | 6/6 | recorded | 2026-12-07 13:03 | 09-biodataforge/examples/apol1_wrong_build |
| 09 BioDataForge | annotation | chloroplast_genbank | On NC_000932, 98.8 % translate cleanly (1 no start codon). | 2 | 2 | 0 | 0 | 6/6 | recorded | 2026-12-07 13:03 | 09-biodataforge/examples/chloroplast_genbank |
| 09 BioDataForge | contigs | human_mitochondrion | UCSC_hg38, 1000G_GRCh38, iGenomes_NCBI_GRCh38, Broad_b37 hold exactly the same sequence (identical digests), under 2 naming systems (e.g. chrM / MT): alias.tsv maps one to the other. | 5 | 5 | 0 | 0 | 6/6 | recorded | 2026-12-07 13:03 | 09-biodataforge/examples/human_mitochondrion |
| 09 BioDataForge | inspect | inspect_all | 9 files inspected: 0 errors, 3 warnings; 4 of 14 file × FASTA pairs work as is | 9 | 9 | 0 | 0 | 6/6 | recorded | 2026-12-07 13:03 | 09-biodataforge/examples/inspect_all |
| 09 BioDataForge | annotation | yeast_annotation | On Ensembl_R64, 99.97 % of 6,692 coding transcripts translate cleanly (2 internal stop). | 5 | 3 | 0 | 2 | 6/6 | recorded | 2026-12-07 13:03 | 09-biodataforge/examples/yeast_annotation |
| 09 BioDataForge | contigs | yeast_assemblies | Ensembl_R64, UCSC_sacCer3, NCBI_build3.1 hold exactly the same 17 sequences (identical digests), under 2 naming systems (e.g. I / chrI): alias.tsv maps one to the other. | 6 | 3 | 0 | 3 | 6/6 | recorded | 2026-12-07 13:03 | 09-biodataforge/examples/yeast_assemblies |

## Do the runs reproduce?

Each recorded command is run again on the same inputs into a temporary folder, and the new JSON is compared value by value with the committed one (relative tolerance 1e-06; dates and the provenance block are ignored). Tables (TSV, Newick, FASTA…) are compared byte for byte.

![rerun](plots/rerun.png)

| run | tool | status | verdict | values compared | identical | within tolerance | different | text or structure different | max relative difference | tables identical | seconds | note |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 01-genoqc/examples/arabidopsis_chloroplast | GenoQC | rerun | identical | 116 | 116 | 0 | 0 | 0 | 0 | 2/2 | 2.3 |  |
| 01-genoqc/examples/demo_draft | GenoQC | rerun | identical | 634 | 634 | 0 | 0 | 0 | 0 | 2/2 | 4.1 | exit code 2 (the tool's verdict) |
| 01-genoqc/examples/ecoli_k12_10kb | GenoQC | rerun | identical | 101 | 101 | 0 | 0 | 0 | 0 | 2/2 | 2.2 |  |
| 01-genoqc/examples/ypestis_pPCP1 | GenoQC | rerun | identical | 101 | 101 | 0 | 0 | 0 | 0 | 2/2 | 2.1 |  |
| 02-phylocompare/examples/bootstrap_support | PhyloCompare | rerun | identical | 955 | 955 | 0 | 0 | 0 | 0 | 5/5 | 3.4 |  |
| 02-phylocompare/examples/methods_and_genes | PhyloCompare | rerun | identical | 73 | 73 | 0 | 0 | 0 | 0 | 5/5 | 1.3 |  |
| 02-phylocompare/examples/ml_vs_nj | PhyloCompare | rerun | identical | 258 | 258 | 0 | 0 | 0 | 0 | 1/1 | 1.3 |  |
| 02-phylocompare/examples/mrbayes_consensus | PhyloCompare | rerun | identical | 440 | 440 | 0 | 0 | 0 | 0 | 5/5 | 2.8 |  |
| 02-phylocompare/examples/mrbayes_convergence | PhyloCompare | rerun | identical | 431 | 431 | 0 | 0 | 0 | 0 | 6/6 | 2 |  |
| 03-orthologfinder/examples/chloroplast_rbh | OrthologFinder | rerun | identical | 27 | 27 | 0 | 0 | 0 | 0 | 5/5 | 2.9 |  |
| 03-orthologfinder/examples/mycoplasma_groups | OrthologFinder | rerun | identical | 37 | 37 | 0 | 0 | 0 | 0 | 5/5 | 3.2 |  |
| 03-orthologfinder/examples/mycoplasma_rbh | OrthologFinder | rerun | identical | 29 | 29 | 0 | 0 | 0 | 0 | 5/5 | 3.1 |  |
| 04-evorate/examples/abalone_lysin | EvoRate | rerun | numbers drift | 49 | 46 | 0 | 3 | 0 | 7.193e-05 | 2/6 | 11.9 |  |
| 04-evorate/examples/chloroplast | EvoRate | rerun | numbers drift | 49 | 43 | 1 | 5 | 0 | 1.241e-05 | 3/5 | 6.5 |  |
| 05-variantscope/examples/nygc30x_sites | VariantScope | skipped | input not on disk: data/large/nygc30x_chr22_35.6-37.6Mb.sites.vcf.gz | 0 | 0 | 0 | 0 | 0 | – |  | 0 |  |
| 05-variantscope/examples/phase3_populations | VariantScope | skipped | input not on disk: data/large/phase3_chr22_36-38Mb.vcf.gz | 0 | 0 | 0 | 0 | 0 | – |  | 0 |  |
| 05-variantscope/examples/phase3_superpopulations | VariantScope | skipped | input not on disk: data/large/phase3_chr22_36-38Mb.vcf.gz | 0 | 0 | 0 | 0 | 0 | – |  | 0 |  |
| 06-genenetwork/examples/functional_vs_physical | GeneNetwork | rerun | identical | 20 | 20 | 0 | 0 | 0 | 0 | 1/1 | 19.1 |  |
| 06-genenetwork/examples/physical_essential | GeneNetwork | rerun | numbers drift | 779 | 722 | 56 | 1 | 0 | 1.478e-06 | 8/10 | 89.2 |  |
| 06-genenetwork/examples/string_essential | GeneNetwork | rerun | reproduced (within tolerance) | 778 | 723 | 55 | 0 | 0 | 8.677e-08 | 8/10 | 289.2 |  |
| 06-genenetwork/examples/tp53_neighbourhood | GeneNetwork | rerun | reproduced (within tolerance) | 598 | 551 | 47 | 0 | 0 | 0 | 5/7 | 17.3 |  |
| 07-promoterscan/examples/chr21_cpg_islands_ggf | PromoterScan | skipped | input not on disk: data/large/hg38/chr21.fa, data/large/refGene.txt | 0 | 0 | 0 | 0 | 0 | – |  | 0 |  |
| 07-promoterscan/examples/hg38_cpg_islands_tj | PromoterScan | skipped | input not on disk: data/large/refGene.txt | 0 | 0 | 0 | 0 | 0 | – |  | 0 |  |
| 07-promoterscan/examples/hg38_promoters | PromoterScan | rerun | identical | 718 | 718 | 0 | 0 | 0 | 0 | 5/5 | 511.5 |  |
| 07-promoterscan/examples/six_promoters_scan | PromoterScan | rerun | identical | 117 | 117 | 0 | 0 | 0 | 0 | 3/3 | 2.3 |  |
| 08-proteinstability/examples/bacteriorhodopsin | ProteinStability | rerun | identical | 33 | 33 | 0 | 0 | 0 | 0 | 1/1 | 1.9 |  |
| 08-proteinstability/examples/four_human_proteins | ProteinStability | rerun | identical | 83 | 83 | 0 | 0 | 0 | 0 | 1/1 | 3.7 |  |
| 08-proteinstability/examples/growth_temperature | ProteinStability | rerun | identical | 436 | 436 | 0 | 0 | 0 | 0 | 5/5 | 15.2 |  |
| 08-proteinstability/examples/human_proteome | ProteinStability | rerun | identical | 132 | 132 | 0 | 0 | 0 | 0 | 3/3 | 8.7 |  |
| 08-proteinstability/examples/meltome_tm | ProteinStability | rerun | identical | 404 | 404 | 0 | 0 | 0 | 0 | 5/5 | 7.8 |  |
| 09-biodataforge/examples/1000g_panel | BioDataForge | rerun | identical | 41 | 41 | 0 | 0 | 0 | 0 | 3/3 | 1.2 |  |
| 09-biodataforge/examples/apol1_two_builds | BioDataForge | rerun | identical | 157 | 157 | 0 | 0 | 0 | 0 | 7/9 | 3.3 |  |
| 09-biodataforge/examples/apol1_wrong_build | BioDataForge | rerun | identical | 83 | 83 | 0 | 0 | 0 | 0 | 6/7 | 2.3 |  |
| 09-biodataforge/examples/chloroplast_genbank | BioDataForge | rerun | identical | 60 | 60 | 0 | 0 | 0 | 0 | 6/6 | 1.4 |  |
| 09-biodataforge/examples/human_mitochondrion | BioDataForge | rerun | identical | 205 | 205 | 0 | 0 | 0 | 0 | 6/6 | 1.6 |  |
| 09-biodataforge/examples/inspect_all | BioDataForge | rerun | identical | 289 | 289 | 0 | 0 | 0 | 0 | 3/3 | 2 |  |
| 09-biodataforge/examples/yeast_annotation | BioDataForge | skipped | input not on disk: data/large/UCSC_sacCer3.fa, data/large/Ensembl_EF2.fa | 0 | 0 | 0 | 0 | 0 | – |  | 0 |  |
| 09-biodataforge/examples/yeast_assemblies | BioDataForge | skipped | input not on disk: data/large/UCSC_sacCer3.fa, data/large/iGenomes_NCBI_build3.1.fa … | 0 | 0 | 0 | 0 | 0 | – |  | 0 |  |

Values that differ (first 25 per run)

| run | value | committed | rerun | relative difference |
|---|---|---|---|---|
| abalone_lysin | /summary/method_agreement/ng86 vs ml/spearman | 0.9739026494134656 | 0.9739157997202249 | 1.35e-05 |
| abalone_lysin | /summary/method_agreement/ng86 vs ml/median_abs_diff | 0.04174683460080461 | 0.04174983762376652 | 7.193e-05 |
| abalone_lysin | /summary/method_agreement/lwl85 vs ml/spearman | 0.9612791559513411 | 0.9612836451944412 | 4.67e-06 |
| chloroplast | /summary/concatenated/ml_dN | 0.0669230362283294 | 0.06692296529943212 | 1.06e-06 |
| chloroplast | /summary/concatenated/ml_omega | 0.16135782466091586 | 0.16135751283862365 | 1.932e-06 |
| chloroplast | /summary/concatenated/ml_kappa | 2.360823839487486 | 2.3608499774203264 | 1.107e-05 |
| chloroplast | /summary/method_agreement/ng86 vs ml/median_abs_diff | 0.023007904386398617 | 0.023008165358941325 | 1.134e-05 |
| chloroplast | /summary/method_agreement/lwl85 vs ml/median_abs_diff | 0.027877620734689135 | 0.0278772748616323 | 1.241e-05 |
| physical_essential | /geneset_tests[4]/auc | 0.833662882947919 | 0.8336641148611234 | 1.478e-06 |

Output tables that are not byte-identical

| run | file | result |
|---|---|---|
| abalone_lysin | dN_matrix.tsv | different (16 of 26 lines identical) |
| abalone_lysin | dS_matrix.tsv | different (5 of 26 lines identical) |
| abalone_lysin | omega_matrix.tsv | different (5 of 26 lines identical) |
| abalone_lysin | pairs.tsv | different (259 of 301 lines identical) |
| chloroplast | categories.tsv | different (8 of 10 lines identical) |
| chloroplast | genes.tsv | different (54 of 80 lines identical) |
| physical_essential | geneset_tests.tsv | different (15 of 17 lines identical) |
| physical_essential | nodes.tsv | different (10,574 of 10,747 lines identical) |
| string_essential | geneset_tests.tsv | different (16 of 17 lines identical) |
| string_essential | nodes.tsv | different (16,165 of 16,202 lines identical) |
| tp53_neighbourhood | centrality_correlation.tsv | different (2 of 9 lines identical) |
| tp53_neighbourhood | network.graphml | different (20,879 of 21,122 lines identical) |
| apol1_two_builds | nygc30x_chr22_APOL1_40kb.sites.norm.vcf.gz | different (5,451 of 5,452 lines identical) |
| apol1_two_builds | phase3_chr22_APOL1_40kb.norm.vcf.gz | different (1,685 of 1,686 lines identical) |
| apol1_wrong_build | phase3_chr22_APOL1_40kb.norm.vcf.gz | different (1,685 of 1,686 lines identical) |

Commands executed

| run | command run | stderr (last lines) |
|---|---|---|
| 01-genoqc/examples/arabidopsis_chloroplast | genoqc data/NC_000932.gb -w 1000 -s 500 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20 -o /tmp/bioautoreport_kclixbq3/01-genoqc__examples__arabidopsis_chloroplast |  |
| 01-genoqc/examples/demo_draft | genoqc examples/demo_draft.fasta -w 1000 -s 500 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20 -o /tmp/bioautoreport_d1liz2cp/01-genoqc__examples__demo_draft |  |
| 01-genoqc/examples/ecoli_k12_10kb | genoqc data/ecoli_k12_first10kb.fasta -w 500 -s 100 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20 -o /tmp/bioautoreport_oia__mtq/01-genoqc__examples__ecoli_k12_10kb |  |
| 01-genoqc/examples/ypestis_pPCP1 | genoqc data/NC_005816.fna -w 500 -s 250 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20 -o /tmp/bioautoreport_kmsu0g4w/01-genoqc__examples__ypestis_pPCP1 |  |
| 02-phylocompare/examples/bootstrap_support | phylocompare consensus data/pythonidae_ml_bootstraps.nwk.gz --reference data/pythonidae_ml.nex --outgroup Candoia_aspera -o /tmp/bioautoreport_03kvkb75/02-phylocompare__examples__bootstrap_support |  |
| 02-phylocompare/examples/methods_and_genes | phylocompare matrix --first data/pythonidae_ml.nex data/pythonidae_mrbayes_con.nex data/pythonidae_beast_mcc.nex data/gene_trees/12S_nj.nwk data/gene_trees/16S_nj.nwk data/gene_trees/CR_nj.nwk data/gene_trees/CYTB_nj.nwk data/gene_trees/concatenated_nj.nwk -o /tmp/bioautoreport_4xiw6kf3/02-phylocompare__examples__methods_and_genes |  |
| 02-phylocompare/examples/ml_vs_nj | phylocompare compare data/pythonidae_ml.nex data/gene_trees/concatenated_nj.nwk -o /tmp/bioautoreport_qwpgh136/02-phylocompare__examples__ml_vs_nj --outgroup Candoia_aspera |  |
| 02-phylocompare/examples/mrbayes_consensus | phylocompare consensus data/mrbayes/run1.t.gz data/mrbayes/run2.t.gz data/mrbayes/run3.t.gz data/mrbayes/run4.t.gz --burnin 0.25 --reference data/pythonidae_ml.nex --outgroup Candoia_aspera -o /tmp/bioautoreport_velbn7or/02-phylocompare__examples__mrbayes_consensus |  |
| 02-phylocompare/examples/mrbayes_convergence | phylocompare matrix data/mrbayes/run1.t.gz data/mrbayes/run2.t.gz data/mrbayes/run3.t.gz data/mrbayes/run4.t.gz --burnin 0.25 --thin 2 -o /tmp/bioautoreport_0a1n6nra/02-phylocompare__examples__mrbayes_convergence |  |
| 03-orthologfinder/examples/chloroplast_rbh | orthologfinder rbh data/chloroplast/A_thaliana.gb data/chloroplast/N_tabacum.gb --hits-dir data/hits -o /tmp/bioautoreport_ob9jt6_l/03-orthologfinder__examples__chloroplast_rbh | A_thaliana: 85 proteins · N_tabacum: 98 proteins |
| 03-orthologfinder/examples/mycoplasma_groups | orthologfinder groups data/mycoplasma/M_agalactiae.faa.gz data/mycoplasma/M_gallisepticum.faa.gz data/mycoplasma/M_genitalium.faa.gz data/mycoplasma/M_hyopneumoniae.faa.gz --hits-dir data/hits -o /tmp/bioautoreport_knco4mjn/03-orthologfinder__examples__mycoplasma_groups | M_agalactiae vs M_gallisepticum
M_agalactiae vs M_genitalium
M_agalactiae vs M_hyopneumoniae
M_gallisepticum vs M_genitalium
M_gallisepticum vs M_hyopneumoniae
M_genitalium vs M_hyopneumoniae |
| 03-orthologfinder/examples/mycoplasma_rbh | orthologfinder rbh data/mycoplasma/M_genitalium.faa.gz data/mycoplasma/M_gallisepticum.faa.gz --hits-dir data/hits -o /tmp/bioautoreport_xwoxhut7/03-orthologfinder__examples__mycoplasma_rbh | M_genitalium: 476 proteins · M_gallisepticum: 763 proteins |
| 04-evorate/examples/abalone_lysin | evorate align data/lysin/lysin.fasta --name abalone_lysin --window-max-ds 0.2 --threads 4 -o /tmp/bioautoreport_5tv_w69t/04-evorate__examples__abalone_lysin |  |
| 04-evorate/examples/chloroplast | evorate pairs data/chloroplast/A_thaliana.gb data/chloroplast/N_tabacum.gb --orthologs data/chloroplast/A_thaliana__N_tabacum.orthologs.tsv --name-a A_thaliana --name-b N_tabacum --windows ycf1,matK,rbcL --window 60 --step 10 --threads 4 -o /tmp/bioautoreport_5an0bb__/04-evorate__examples__chloroplast |  |
| 06-genenetwork/examples/functional_vs_physical | genenetwork compare data/9606.protein.links.v12.0.min700.txt.gz data/9606.protein.physical.links.v12.0.min400.txt.gz --min-score 700 --min-score2 700 --info data/9606.protein.info.v12.0.names.txt.gz --aliases data/9606.protein.aliases.v12.0.genes.txt.gz --labels 'functional (score >= 700),physical (score >= 700)' -o /tmp/bioautoreport_ix0bg5n6/06-genenetwork__examples__functional_vs_physical | loaded 16,201 genes and 236,930 links (string) in 12 s
loaded 10,746 genes and 86,519 links (string) in 5 s |
| 06-genenetwork/examples/physical_essential | genenetwork analyze data/9606.protein.physical.links.v12.0.min400.txt.gz --min-score 700 --info data/9606.protein.info.v12.0.names.txt.gz --aliases data/9606.protein.aliases.v12.0.genes.txt.gz --gene-set essential=data/CEGv2.txt --control non_essential=data/NEGv1.txt --name 'STRING v12 human physical links, score >= 700' -o /tmp/bioautoreport_czz8129u/06-genenetwork__examples__physical_essential |   closeness …
  eigenvector, PageRank, clustering, k-core …
modules (Louvain) …
robustness …
figures …
done in 88 s |
| 06-genenetwork/examples/string_essential | genenetwork analyze data/9606.protein.links.v12.0.min700.txt.gz --info data/9606.protein.info.v12.0.names.txt.gz --aliases data/9606.protein.aliases.v12.0.genes.txt.gz --gene-set essential=data/CEGv2.txt --control non_essential=data/NEGv1.txt --name 'STRING v12 human, score >= 700' -o /tmp/bioautoreport_aoq_biga/06-genenetwork__examples__string_essential |   closeness …
  eigenvector, PageRank, clustering, k-core …
modules (Louvain) …
robustness …
figures …
done in 287 s |
| 06-genenetwork/examples/tp53_neighbourhood | genenetwork analyze data/9606.protein.links.v12.0.min700.txt.gz --info data/9606.protein.info.v12.0.names.txt.gz --aliases data/9606.protein.aliases.v12.0.genes.txt.gz --seeds TP53 --hops 1 --max-nodes 250 --graphml --name 'TP53 and its 249 closest partners (STRING v12, score >= 700)' -o /tmp/bioautoreport_ra1mijdo/06-genenetwork__examples__tp53_neighbourhood |   closeness …
  eigenvector, PageRank, clustering, k-core …
modules (Louvain) …
robustness …
figures …
done in 16 s |
| 07-promoterscan/examples/hg38_promoters | promoterscan analyze data/hg38_refseq_promoters.fa.gz data/JASPAR2024_CORE_vertebrates_nr.jaspar -j 4 --name 'hg38 RefSeq protein-coding promoters, JASPAR 2024 vertebrates' -o /tmp/bioautoreport_94a6w3c_/07-promoterscan__examples__hg38_promoters | classes: HCP 12,138, LCP 4,181, ICP 2,775
scanning 879 motifs on both strands (p < 0.0001) in promoters and shuffled copies
  soft-masked repeats (20.3 % of bases) are excluded from motif scanning
  promoters: 5,976,620 sites (227 s)
  shuffled:  4,620,154 sites (224 s)
  after merging overlapping sites: 5,247,377 in promoters, 4,115,714 in shuffles |
| 07-promoterscan/examples/six_promoters_scan | promoterscan scan examples/core_promoters.fa data/JASPAR2024_CORE_vertebrates_nr.jaspar --tf TBP,NFYA,SP1,YY1,NRF1,ELK1,CREB1,ZNF143 --name 'six human core promoters' -o /tmp/bioautoreport_g5pqkwmc/07-promoterscan__examples__six_promoters_scan | 6 sequences, 14 motifs
52 sites in 0 s |
| 08-proteinstability/examples/bacteriorhodopsin | proteinstability protein data/proteomes/hsal.fasta.gz --id P02945 --name Bacteriorhodopsin -o /tmp/bioautoreport_nd5k6uaw/08-proteinstability__examples__bacteriorhodopsin |  |
| 08-proteinstability/examples/four_human_proteins | proteinstability protein data/proteomes/human.fasta.gz --id P04637 --id P02768 --id P68871 --id P06454 --name 'Four human proteins' -o /tmp/bioautoreport_3tprk1qm/08-proteinstability__examples__four_human_proteins |  |
| 08-proteinstability/examples/growth_temperature | proteinstability compare data/proteomes/aaeo.fasta.gz data/proteomes/aful.fasta.gz data/proteomes/bsub.fasta.gz data/proteomes/cpsy.fasta.gz data/proteomes/dpsy.fasta.gz data/proteomes/ecoli.fasta.gz data/proteomes/hsal.fasta.gz data/proteomes/human.fasta.gz data/proteomes/mjan.fasta.gz data/proteomes/mtub.fasta.gz data/proteomes/pfal.fasta.gz data/proteomes/pfur.fasta.gz data/proteomes/ssol.fasta.gz data/proteomes/tmar.fasta.gz data/proteomes/tthe.fasta.gz data/proteomes/yeast.fasta.gz --meta data/organisms.tsv --trait ogt_c --name 'From 8 to 100 C: 16 reviewed proteomes' -o /tmp/bioautoreport_e01ihl18/08-proteinstability__examples__growth_temperature | pfal: 322 proteins
pfur: 512 proteins
ssol: 505 proteins
tmar: 567 proteins
tthe: 444 proteins
yeast: 6,733 proteins |
| 08-proteinstability/examples/human_proteome | proteinstability profile data/proteomes/human.fasta.gz --name 'Human proteome (Swiss-Prot, 20,611 proteins)' -o /tmp/bioautoreport_67ogok57/08-proteinstability__examples__human_proteome | 20,611 proteins read from data/proteomes/human.fasta.gz
indices computed in 3.9 s |
| 08-proteinstability/examples/meltome_tm | proteinstability tm data/meltome_tm.tsv.gz --name 'Sequence indices vs Meltome melting temperatures' -o /tmp/bioautoreport_kczvpjhy/08-proteinstability__examples__meltome_tm | 15,761 proteins with a melting temperature |
| 09-biodataforge/examples/1000g_panel | biodataforge tidy data/tables/1000g_phase3.panel --name '1000 Genomes phase 3 sample panel' -o /tmp/bioautoreport_n2brg6be/09-biodataforge__examples__1000g_panel |  |
| 09-biodataforge/examples/apol1_two_builds | biodataforge variants data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz --fasta GRCh37=data/human_chr22/GRCh37_22_two_windows.fa --fasta GRCh38=data/human_chr22/GRCh38_chr22_two_windows.fa --genes GRCh37=data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz --genes GRCh38=data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz --allow-name-match --name 'APOL1 in two 1000 Genomes call sets, two builds' -o /tmp/bioautoreport_f1o__acj/09-biodataforge__examples__apol1_two_builds | reading data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz
reading data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz |
| 09-biodataforge/examples/apol1_wrong_build | biodataforge variants data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz --fasta GRCh37=data/human_chr22/GRCh37_22_two_windows.fa --fasta GRCh38=data/human_chr22/GRCh38_chr22_two_windows.fa --genes GRCh37=data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz --genes GRCh38=data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz --build GRCh38 --allow-name-match --name 'What happens when the build is assumed: GRCh37 variants on GRCh38 genes' -o /tmp/bioautoreport_4poao9a_/09-biodataforge__examples__apol1_wrong_build | reading data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz |
| 09-biodataforge/examples/chloroplast_genbank | biodataforge annotation data/genbank/NC_000932.gb --proteins data/genbank/NC_000932.faa --name 'Arabidopsis thaliana chloroplast (NC_000932)' -o /tmp/bioautoreport_xdc9vvez/09-biodataforge__examples__chloroplast_genbank | data/genbank/NC_000932.gb: 129 transcripts (genbank) |
| 09-biodataforge/examples/human_mitochondrion | biodataforge contigs UCSC_hg38=data/human_mt/UCSC_hg38_chrM.fa 1000G_GRCh38=data/human_mt/1000G_GRCh38_chrM.fa iGenomes_NCBI_GRCh38=data/human_mt/iGenomes_NCBI_GRCh38_chrM.fa Broad_b37=data/human_mt/Broad_b37_MT.fa UCSC_hg19=data/human_mt/UCSC_hg19_chrM.fa --name 'The human mitochondrion in five references' -o /tmp/bioautoreport_mz2l9ioi/09-biodataforge__examples__human_mitochondrion | digesting data/human_mt/1000G_GRCh38_chrM.fa
digesting data/human_mt/iGenomes_NCBI_GRCh38_chrM.fa
digesting data/human_mt/Broad_b37_MT.fa
digesting data/human_mt/UCSC_hg19_chrM.fa
comparing sequences of UCSC_hg19
comparing sequences of UCSC_hg38 |
| 09-biodataforge/examples/inspect_all | biodataforge inspect data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz data/human_chr22/GRCh37_22_two_windows.fa data/human_chr22/GRCh38_chr22_two_windows.fa data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz data/yeast/Ensembl_R64-1-1.genes.gtf.gz data/genbank/NC_000932.gb data/tables/1000g_phase3.panel --fasta GRCh37=data/human_chr22/GRCh37_22_two_windows.fa --fasta GRCh38=data/human_chr22/GRCh38_chr22_two_windows.fa --name 'Every committed file, checked' -o /tmp/bioautoreport_wg4r_t43/09-biodataforge__examples__inspect_all | inspecting data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz
inspecting data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz
inspecting data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz
inspecting data/yeast/Ensembl_R64-1-1.genes.gtf.gz
inspecting data/genbank/NC_000932.gb
inspecting data/tables/1000g_phase3.panel |

## Data lineage

Every input file is identified by its SHA-256, not its name: two copies of the same bytes are one dataset, and one name with two contents would be two.

![lineage](plots/lineage.png)

*Line width grows with the number of runs of a tool that read the file.*

Inputs read by more than one run

| file | sha256 | bytes | runs | tools | used by | copies | stored as |
|---|---|---|---|---|---|---|---|
| A_thaliana.gb = NC_000932.gb | a8b5d8239001 | 3.056e+05 | 5 | 4 | BioDataForge, EvoRate, GenoQC, OrthologFinder | 4 | 01-genoqc/data/NC_000932.gb · 03-orthologfinder/data/chloroplast/A_thaliana.gb · 04-evorate/data/chloroplast/A_thaliana.gb · 09-biodataforge/data/genbank/NC_000932.gb |
| 1000g_phase3.panel | b4023dc6ee2d | 5.516e+04 | 4 | 2 | BioDataForge, VariantScope | 2 | 05-variantscope/data/1000g_phase3.panel · 09-biodataforge/data/tables/1000g_phase3.panel |
| N_tabacum.gb | 25c5b39fd25d | 3.319e+05 | 2 | 2 | EvoRate, OrthologFinder | 2 | 03-orthologfinder/data/chloroplast/N_tabacum.gb · 04-evorate/data/chloroplast/N_tabacum.gb |
| pythonidae_ml.nex | b23041a17f92 | 2278 | 4 | 1 | PhyloCompare | 1 | 02-phylocompare/data/pythonidae_ml.nex |
| 9606.protein.links.v12.0.min700.txt.gz | 6323c0f380cb | 1.577e+06 | 3 | 1 | GeneNetwork | 1 | 06-genenetwork/data/9606.protein.links.v12.0.min700.txt.gz |
| human.fasta.gz | 838c63c9ff22 | 7.337e+06 | 3 | 1 | ProteinStability | 1 | 08-proteinstability/data/proteomes/human.fasta.gz |
| phase3_chr22_APOL1_40kb.vcf.gz | 633913bf270c | 2.744e+05 | 3 | 1 | BioDataForge | 1 | 09-biodataforge/data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz |
| GRCh37_22_two_windows.fa | d522f716bd45 | 8.138e+04 | 3 | 1 | BioDataForge | 1 | 09-biodataforge/data/human_chr22/GRCh37_22_two_windows.fa |
| GRCh38_chr22_two_windows.fa | 20c6bd852350 | 8.139e+04 | 3 | 1 | BioDataForge | 1 | 09-biodataforge/data/human_chr22/GRCh38_chr22_two_windows.fa |
| Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz | 2cf5ad26e04f | 1.247e+04 | 3 | 1 | BioDataForge | 1 | 09-biodataforge/data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz |
| UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz | 67b29b099ce8 | 1.014e+04 | 3 | 1 | BioDataForge | 1 | 09-biodataforge/data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz |
| Ensembl_R64-1-1.genes.gtf.gz | 3312f90aaf44 | 5.91e+05 | 3 | 1 | BioDataForge | 1 | 09-biodataforge/data/yeast/Ensembl_R64-1-1.genes.gtf.gz |
| concatenated_nj.nwk | ddd43ea88790 | 1405 | 2 | 1 | PhyloCompare | 1 | 02-phylocompare/data/gene_trees/concatenated_nj.nwk |
| run1.t.gz | 8a819f311abe | 3.612e+04 | 2 | 1 | PhyloCompare | 1 | 02-phylocompare/data/mrbayes/run1.t.gz |
| run2.t.gz | 3f9ffc1af744 | 3.597e+04 | 2 | 1 | PhyloCompare | 1 | 02-phylocompare/data/mrbayes/run2.t.gz |
| run3.t.gz | 5cdf0792d3d6 | 3.608e+04 | 2 | 1 | PhyloCompare | 1 | 02-phylocompare/data/mrbayes/run3.t.gz |
| run4.t.gz | 730aaef2b723 | 3.592e+04 | 2 | 1 | PhyloCompare | 1 | 02-phylocompare/data/mrbayes/run4.t.gz |
| M_gallisepticum.faa.gz | 887c06ff4ac8 | 1.899e+05 | 2 | 1 | OrthologFinder | 1 | 03-orthologfinder/data/mycoplasma/M_gallisepticum.faa.gz |
| M_genitalium.faa.gz | 5c974cd96e43 | 1.16e+05 | 2 | 1 | OrthologFinder | 1 | 03-orthologfinder/data/mycoplasma/M_genitalium.faa.gz |
| phase3_chr22_36-38Mb.vcf.gz | 684a0c6c7223 | – | 2 | 1 | VariantScope | 1 | 05-variantscope/data/large/phase3_chr22_36-38Mb.vcf.gz |
| 9606.protein.physical.links.v12.0.min400.txt.gz | 736da130e36a | 1.332e+06 | 2 | 1 | GeneNetwork | 1 | 06-genenetwork/data/9606.protein.physical.links.v12.0.min400.txt.gz |
| CEGv2.txt | 1b1df46f829e | 1.509e+04 | 2 | 1 | GeneNetwork | 1 | 06-genenetwork/data/CEGv2.txt |
| NEGv1.txt | 18a6b37a8f18 | 2.171e+04 | 2 | 1 | GeneNetwork | 1 | 06-genenetwork/data/NEGv1.txt |
| refGene.txt | 744a69749c29 | – | 2 | 1 | PromoterScan | 1 | 07-promoterscan/data/large/refGene.txt |
| JASPAR2024_CORE_vertebrates_nr.jaspar | 70b593566651 | 2.838e+05 | 2 | 1 | PromoterScan | 1 | 07-promoterscan/data/JASPAR2024_CORE_vertebrates_nr.jaspar |
| hsal.fasta.gz | e309e49a7025 | 1.031e+05 | 2 | 1 | ProteinStability | 1 | 08-proteinstability/data/proteomes/hsal.fasta.gz |
| nygc30x_chr22_APOL1_40kb.sites.vcf.gz | c7eb43d2fd45 | 7.518e+04 | 2 | 1 | BioDataForge | 1 | 09-biodataforge/data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz |
| Ensembl_R64-1-1.fa.gz | fabe84042cf8 | 3.646e+06 | 2 | 1 | BioDataForge | 1 | 09-biodataforge/data/yeast/Ensembl_R64-1-1.fa.gz |
| UCSC_sacCer3.fa | e81d991d9a54 | – | 2 | 1 | BioDataForge | 1 | 09-biodataforge/data/large/UCSC_sacCer3.fa |
| Ensembl_EF2.fa | 6772fb62709a | – | 2 | 1 | BioDataForge | 1 | 09-biodataforge/data/large/Ensembl_EF2.fa |

No file name points to two different contents.

## Input integrity

Each input named in a report is found on disk (by its recorded path, through the command line or under `data/`) and hashed again.

![inputs](plots/inputs.png)

| run | tool | role | file | sha256 | bytes | on disk |
|---|---|---|---|---|---|---|
| 01-genoqc/examples/arabidopsis_chloroplast | GenoQC | input | data/NC_000932.gb | a8b5d8239001f56a… | 3.056e+05 | match |
| 01-genoqc/examples/demo_draft | GenoQC | input | examples/demo_draft.fasta | 931c8ce30a9658d6… | 1.566e+05 | match |
| 01-genoqc/examples/ecoli_k12_10kb | GenoQC | input | data/ecoli_k12_first10kb.fasta | b84a8b3c3e7130b7… | 1.027e+04 | match |
| 01-genoqc/examples/ypestis_pPCP1 | GenoQC | input | data/NC_005816.fna | ecf45b132b98f149… | 9853 | match |
| 02-phylocompare/examples/bootstrap_support | PhyloCompare | inputs[0] | data/pythonidae_ml_bootstraps.nwk.gz | 1003d72e1c0eb286… | 2.466e+04 | match |
| 02-phylocompare/examples/bootstrap_support | PhyloCompare | inputs[1] | data/pythonidae_ml.nex | b23041a17f926b46… | 2278 | match |
| 02-phylocompare/examples/methods_and_genes | PhyloCompare | inputs[0] | data/pythonidae_ml.nex | b23041a17f926b46… | 2278 | match |
| 02-phylocompare/examples/methods_and_genes | PhyloCompare | inputs[1] | data/pythonidae_mrbayes_con.nex | e99990961de5c84d… | 3411 | match |
| 02-phylocompare/examples/methods_and_genes | PhyloCompare | inputs[2] | data/pythonidae_beast_mcc.nex | b2473d718228c2a4… | 2.197e+04 | match |
| 02-phylocompare/examples/methods_and_genes | PhyloCompare | inputs[3] | data/gene_trees/12S_nj.nwk | 7bbf9c74e6474c07… | 1386 | match |
| 02-phylocompare/examples/methods_and_genes | PhyloCompare | inputs[4] | data/gene_trees/16S_nj.nwk | 179d71ddce6a92ee… | 1358 | match |
| 02-phylocompare/examples/methods_and_genes | PhyloCompare | inputs[5] | data/gene_trees/CR_nj.nwk | 40b5db87cd4b69b4… | 1382 | match |
| 02-phylocompare/examples/methods_and_genes | PhyloCompare | inputs[6] | data/gene_trees/CYTB_nj.nwk | 7783eda3c7a5d220… | 1413 | match |
| 02-phylocompare/examples/methods_and_genes | PhyloCompare | inputs[7] | data/gene_trees/concatenated_nj.nwk | ddd43ea88790a8db… | 1405 | match |
| 02-phylocompare/examples/ml_vs_nj | PhyloCompare | inputs[0] | data/pythonidae_ml.nex | b23041a17f926b46… | 2278 | match |
| 02-phylocompare/examples/ml_vs_nj | PhyloCompare | inputs[1] | data/gene_trees/concatenated_nj.nwk | ddd43ea88790a8db… | 1405 | match |
| 02-phylocompare/examples/mrbayes_consensus | PhyloCompare | inputs[0] | data/mrbayes/run1.t.gz | 8a819f311abec1f8… | 3.612e+04 | match |
| 02-phylocompare/examples/mrbayes_consensus | PhyloCompare | inputs[1] | data/mrbayes/run2.t.gz | 3f9ffc1af744dd24… | 3.597e+04 | match |
| 02-phylocompare/examples/mrbayes_consensus | PhyloCompare | inputs[2] | data/mrbayes/run3.t.gz | 5cdf0792d3d6512e… | 3.608e+04 | match |
| 02-phylocompare/examples/mrbayes_consensus | PhyloCompare | inputs[3] | data/mrbayes/run4.t.gz | 730aaef2b723721b… | 3.592e+04 | match |
| 02-phylocompare/examples/mrbayes_consensus | PhyloCompare | inputs[4] | data/pythonidae_ml.nex | b23041a17f926b46… | 2278 | match |
| 02-phylocompare/examples/mrbayes_convergence | PhyloCompare | inputs[0] | data/mrbayes/run1.t.gz | 8a819f311abec1f8… | 3.612e+04 | match |
| 02-phylocompare/examples/mrbayes_convergence | PhyloCompare | inputs[1] | data/mrbayes/run2.t.gz | 3f9ffc1af744dd24… | 3.597e+04 | match |
| 02-phylocompare/examples/mrbayes_convergence | PhyloCompare | inputs[2] | data/mrbayes/run3.t.gz | 5cdf0792d3d6512e… | 3.608e+04 | match |
| 02-phylocompare/examples/mrbayes_convergence | PhyloCompare | inputs[3] | data/mrbayes/run4.t.gz | 730aaef2b723721b… | 3.592e+04 | match |
| 03-orthologfinder/examples/chloroplast_rbh | OrthologFinder | A_thaliana | data/chloroplast/A_thaliana.gb | a8b5d8239001f56a… | 3.056e+05 | match |
| 03-orthologfinder/examples/chloroplast_rbh | OrthologFinder | N_tabacum | data/chloroplast/N_tabacum.gb | 25c5b39fd25d702c… | 3.319e+05 | match |
| 03-orthologfinder/examples/mycoplasma_groups | OrthologFinder | M_agalactiae | data/mycoplasma/M_agalactiae.faa.gz | 71bcbb1957c1423a… | 1.906e+05 | match |
| 03-orthologfinder/examples/mycoplasma_groups | OrthologFinder | M_gallisepticum | data/mycoplasma/M_gallisepticum.faa.gz | 887c06ff4ac82da8… | 1.899e+05 | match |
| 03-orthologfinder/examples/mycoplasma_groups | OrthologFinder | M_genitalium | data/mycoplasma/M_genitalium.faa.gz | 5c974cd96e4394fb… | 1.16e+05 | match |
| 03-orthologfinder/examples/mycoplasma_groups | OrthologFinder | M_hyopneumoniae | data/mycoplasma/M_hyopneumoniae.faa.gz | 9d8092ed56b2a9a0… | 1.66e+05 | match |
| 03-orthologfinder/examples/mycoplasma_rbh | OrthologFinder | M_genitalium | data/mycoplasma/M_genitalium.faa.gz | 5c974cd96e4394fb… | 1.16e+05 | match |
| 03-orthologfinder/examples/mycoplasma_rbh | OrthologFinder | M_gallisepticum | data/mycoplasma/M_gallisepticum.faa.gz | 887c06ff4ac82da8… | 1.899e+05 | match |
| 04-evorate/examples/abalone_lysin | EvoRate | inputs[0] | data/lysin/lysin.fasta | 426458c53c3cac90… | 1.071e+04 | match |
| 04-evorate/examples/chloroplast | EvoRate | inputs[0] | data/chloroplast/A_thaliana.gb | a8b5d8239001f56a… | 3.056e+05 | match |
| 04-evorate/examples/chloroplast | EvoRate | inputs[1] | data/chloroplast/N_tabacum.gb | 25c5b39fd25d702c… | 3.319e+05 | match |
| 04-evorate/examples/chloroplast | EvoRate | inputs[2] | data/chloroplast/A_thaliana__N_tabacum.orthologs.tsv | 7b0baf96f6ce4538… | 1.189e+04 | match |
| 05-variantscope/examples/nygc30x_sites | VariantScope | input | data/large/nygc30x_chr22_35.6-37.6Mb.sites.vcf.gz | 5fde57a23e663def… | – | missing |
| 05-variantscope/examples/phase3_populations | VariantScope | input | data/large/phase3_chr22_36-38Mb.vcf.gz | 684a0c6c7223e3b7… | – | missing |
| 05-variantscope/examples/phase3_populations | VariantScope | panel | data/1000g_phase3.panel | b4023dc6ee2d62ee… | 5.516e+04 | match |
| 05-variantscope/examples/phase3_superpopulations | VariantScope | input | data/large/phase3_chr22_36-38Mb.vcf.gz | 684a0c6c7223e3b7… | – | missing |
| 05-variantscope/examples/phase3_superpopulations | VariantScope | panel | data/1000g_phase3.panel | b4023dc6ee2d62ee… | 5.516e+04 | match |
| 06-genenetwork/examples/functional_vs_physical | GeneNetwork | input[0] | data/9606.protein.links.v12.0.min700.txt.gz | 6323c0f380cbb1fa… | 1.577e+06 | match |
| 06-genenetwork/examples/functional_vs_physical | GeneNetwork | input[1] | data/9606.protein.physical.links.v12.0.min400.txt.gz | 736da130e36a3aca… | 1.332e+06 | match |
| 06-genenetwork/examples/physical_essential | GeneNetwork | input | data/9606.protein.physical.links.v12.0.min400.txt.gz | 736da130e36a3aca… | 1.332e+06 | match |
| 06-genenetwork/examples/physical_essential | GeneNetwork | essential | data/CEGv2.txt | 1b1df46f829e2c47… | 1.509e+04 | match |
| 06-genenetwork/examples/physical_essential | GeneNetwork | non_essential | data/NEGv1.txt | 18a6b37a8f182a1b… | 2.171e+04 | match |
| 06-genenetwork/examples/string_essential | GeneNetwork | input | data/9606.protein.links.v12.0.min700.txt.gz | 6323c0f380cbb1fa… | 1.577e+06 | match |
| 06-genenetwork/examples/string_essential | GeneNetwork | essential | data/CEGv2.txt | 1b1df46f829e2c47… | 1.509e+04 | match |
| 06-genenetwork/examples/string_essential | GeneNetwork | non_essential | data/NEGv1.txt | 18a6b37a8f182a1b… | 2.171e+04 | match |
| 06-genenetwork/examples/tp53_neighbourhood | GeneNetwork | input | data/9606.protein.links.v12.0.min700.txt.gz | 6323c0f380cbb1fa… | 1.577e+06 | match |
| 07-promoterscan/examples/chr21_cpg_islands_ggf | PromoterScan | sequences | data/large/hg38/chr21.fa | a44cf4cd4f6cb256… | – | missing |
| 07-promoterscan/examples/chr21_cpg_islands_ggf | PromoterScan | tss | data/large/refGene.txt | 744a69749c292880… | – | missing |
| 07-promoterscan/examples/hg38_cpg_islands_tj | PromoterScan | tss | data/large/refGene.txt | 744a69749c292880… | – | missing |
| 07-promoterscan/examples/hg38_promoters | PromoterScan | promoters | data/hg38_refseq_promoters.fa.gz | 0b3aa7575fc2e998… | 9.593e+06 | match |
| 07-promoterscan/examples/hg38_promoters | PromoterScan | motifs | data/JASPAR2024_CORE_vertebrates_nr.jaspar | 70b5935666510e81… | 2.838e+05 | match |
| 07-promoterscan/examples/six_promoters_scan | PromoterScan | sequences | examples/core_promoters.fa | 27f07d39a889dec9… | 9450 | match |
| 07-promoterscan/examples/six_promoters_scan | PromoterScan | motifs | data/JASPAR2024_CORE_vertebrates_nr.jaspar | 70b5935666510e81… | 2.838e+05 | match |
| 08-proteinstability/examples/bacteriorhodopsin | ProteinStability | sequences | data/proteomes/hsal.fasta.gz | e309e49a70255d70… | 1.031e+05 | match |
| 08-proteinstability/examples/four_human_proteins | ProteinStability | sequences | data/proteomes/human.fasta.gz | 838c63c9ff2201f8… | 7.337e+06 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[0] | data/proteomes/aaeo.fasta.gz | eebfc183a58d10e9… | 1.608e+05 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[1] | data/proteomes/aful.fasta.gz | ddcc7adcb2a0939a… | 1.722e+05 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[2] | data/proteomes/bsub.fasta.gz | 04a94e6188c1d473… | 8.414e+05 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[3] | data/proteomes/cpsy.fasta.gz | 8b9c32ee7d7413f4… | 9.805e+04 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[4] | data/proteomes/dpsy.fasta.gz | 571a727784a3b30e… | 7.138e+04 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[5] | data/proteomes/ecoli.fasta.gz | 09ecdb331f7d4263… | 9.417e+05 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[6] | data/proteomes/hsal.fasta.gz | e309e49a70255d70… | 1.031e+05 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[7] | data/proteomes/human.fasta.gz | 838c63c9ff2201f8… | 7.337e+06 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[8] | data/proteomes/mjan.fasta.gz | 5c5aedbb9497ca5e… | 3.398e+05 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[9] | data/proteomes/mtub.fasta.gz | f020c97d202e5cbc… | 5.274e+05 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[10] | data/proteomes/pfal.fasta.gz | 3d2d6e7400d2dd17… | 1.692e+05 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[11] | data/proteomes/pfur.fasta.gz | 1031ddd62bdde0e1… | 1.054e+05 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[12] | data/proteomes/ssol.fasta.gz | 5ae10311183484a0… | 1.039e+05 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[13] | data/proteomes/tmar.fasta.gz | 0d28aedbfeaaa8fa… | 1.261e+05 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[14] | data/proteomes/tthe.fasta.gz | eca179fc10f21982… | 9.458e+04 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | proteomes[15] | data/proteomes/yeast.fasta.gz | a79040e8361638ba… | 1.957e+06 | match |
| 08-proteinstability/examples/growth_temperature | ProteinStability | meta | data/organisms.tsv | 599f4ae413dd6cd7… | 1112 | match |
| 08-proteinstability/examples/human_proteome | ProteinStability | proteins | data/proteomes/human.fasta.gz | 838c63c9ff2201f8… | 7.337e+06 | match |
| 08-proteinstability/examples/meltome_tm | ProteinStability | table | data/meltome_tm.tsv.gz | 91b47c544d510c09… | 4.842e+06 | match |
| 09-biodataforge/examples/1000g_panel | BioDataForge | table | data/tables/1000g_phase3.panel | b4023dc6ee2d62ee… | 5.516e+04 | match |
| 09-biodataforge/examples/apol1_two_builds | BioDataForge | vcf[0] | data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz | 633913bf270cb7d1… | 2.744e+05 | match |
| 09-biodataforge/examples/apol1_two_builds | BioDataForge | vcf[1] | data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz | c7eb43d2fd45ea03… | 7.518e+04 | match |
| 09-biodataforge/examples/apol1_two_builds | BioDataForge | fasta[0] | data/human_chr22/GRCh37_22_two_windows.fa | d522f716bd4598e4… | 8.138e+04 | match |
| 09-biodataforge/examples/apol1_two_builds | BioDataForge | fasta[1] | data/human_chr22/GRCh38_chr22_two_windows.fa | 20c6bd8523500e8d… | 8.139e+04 | match |
| 09-biodataforge/examples/apol1_two_builds | BioDataForge | genes[0] | data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz | 2cf5ad26e04f1ec0… | 1.247e+04 | match |
| 09-biodataforge/examples/apol1_two_builds | BioDataForge | genes[1] | data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz | 67b29b099ce89544… | 1.014e+04 | match |
| 09-biodataforge/examples/apol1_wrong_build | BioDataForge | vcf[0] | data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz | 633913bf270cb7d1… | 2.744e+05 | match |
| 09-biodataforge/examples/apol1_wrong_build | BioDataForge | fasta[0] | data/human_chr22/GRCh37_22_two_windows.fa | d522f716bd4598e4… | 8.138e+04 | match |
| 09-biodataforge/examples/apol1_wrong_build | BioDataForge | fasta[1] | data/human_chr22/GRCh38_chr22_two_windows.fa | 20c6bd8523500e8d… | 8.139e+04 | match |
| 09-biodataforge/examples/apol1_wrong_build | BioDataForge | genes[0] | data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz | 2cf5ad26e04f1ec0… | 1.247e+04 | match |
| 09-biodataforge/examples/apol1_wrong_build | BioDataForge | genes[1] | data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz | 67b29b099ce89544… | 1.014e+04 | match |
| 09-biodataforge/examples/chloroplast_genbank | BioDataForge | annotation | data/genbank/NC_000932.gb | a8b5d8239001f56a… | 3.056e+05 | match |
| 09-biodataforge/examples/chloroplast_genbank | BioDataForge | proteins | data/genbank/NC_000932.faa | c5ad2beced64c36f… | 3.36e+04 | match |
| 09-biodataforge/examples/human_mitochondrion | BioDataForge | fasta[0] | data/human_mt/UCSC_hg38_chrM.fa | 3dad7de5894800cf… | 1.685e+04 | match |
| 09-biodataforge/examples/human_mitochondrion | BioDataForge | fasta[1] | data/human_mt/1000G_GRCh38_chrM.fa | b02d627055166c7e… | 1.685e+04 | match |
| 09-biodataforge/examples/human_mitochondrion | BioDataForge | fasta[2] | data/human_mt/iGenomes_NCBI_GRCh38_chrM.fa | b02d627055166c7e… | 1.685e+04 | match |
| 09-biodataforge/examples/human_mitochondrion | BioDataForge | fasta[3] | data/human_mt/Broad_b37_MT.fa | 9bf22385f899c616… | 1.685e+04 | match |
| 09-biodataforge/examples/human_mitochondrion | BioDataForge | fasta[4] | data/human_mt/UCSC_hg19_chrM.fa | de4633f69780253a… | 1.685e+04 | match |
| 09-biodataforge/examples/inspect_all | BioDataForge | files[0] | data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz | 2cf5ad26e04f1ec0… | 1.247e+04 | match |
| 09-biodataforge/examples/inspect_all | BioDataForge | files[1] | data/human_chr22/GRCh37_22_two_windows.fa | d522f716bd4598e4… | 8.138e+04 | match |
| 09-biodataforge/examples/inspect_all | BioDataForge | files[2] | data/human_chr22/GRCh38_chr22_two_windows.fa | 20c6bd8523500e8d… | 8.139e+04 | match |
| 09-biodataforge/examples/inspect_all | BioDataForge | files[3] | data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz | 67b29b099ce89544… | 1.014e+04 | match |
| 09-biodataforge/examples/inspect_all | BioDataForge | files[4] | data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz | c7eb43d2fd45ea03… | 7.518e+04 | match |
| 09-biodataforge/examples/inspect_all | BioDataForge | files[5] | data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz | 633913bf270cb7d1… | 2.744e+05 | match |
| 09-biodataforge/examples/inspect_all | BioDataForge | files[6] | data/yeast/Ensembl_R64-1-1.genes.gtf.gz | 3312f90aaf449a7b… | 5.91e+05 | match |
| 09-biodataforge/examples/inspect_all | BioDataForge | files[7] | data/genbank/NC_000932.gb | a8b5d8239001f56a… | 3.056e+05 | match |
| 09-biodataforge/examples/inspect_all | BioDataForge | files[8] | data/tables/1000g_phase3.panel | b4023dc6ee2d62ee… | 5.516e+04 | match |
| 09-biodataforge/examples/yeast_annotation | BioDataForge | annotation | data/yeast/Ensembl_R64-1-1.genes.gtf.gz | 3312f90aaf449a7b… | 5.91e+05 | match |
| 09-biodataforge/examples/yeast_annotation | BioDataForge | fasta[0] | data/yeast/Ensembl_R64-1-1.fa.gz | fabe84042cf8d8c0… | 3.646e+06 | match |
| 09-biodataforge/examples/yeast_annotation | BioDataForge | fasta[1] | data/large/UCSC_sacCer3.fa | e81d991d9a54de15… | – | missing |
| 09-biodataforge/examples/yeast_annotation | BioDataForge | fasta[2] | data/large/Ensembl_EF2.fa | 6772fb62709abc7e… | – | missing |
| 09-biodataforge/examples/yeast_annotation | BioDataForge | alias[0] | examples/yeast_assemblies/alias.tsv | 63de67aa231a6036… | 992 | match |
| 09-biodataforge/examples/yeast_assemblies | BioDataForge | fasta[0] | data/yeast/Ensembl_R64-1-1.fa.gz | fabe84042cf8d8c0… | 3.646e+06 | match |
| 09-biodataforge/examples/yeast_assemblies | BioDataForge | fasta[1] | data/large/UCSC_sacCer3.fa | e81d991d9a54de15… | – | missing |
| 09-biodataforge/examples/yeast_assemblies | BioDataForge | fasta[2] | data/large/iGenomes_NCBI_build3.1.fa | 127896b113ba69d1… | – | missing |
| 09-biodataforge/examples/yeast_assemblies | BioDataForge | fasta[3] | data/large/Ensembl_EF2.fa | 6772fb62709abc7e… | – | missing |
| 09-biodataforge/examples/yeast_assemblies | BioDataForge | check[0] | data/yeast/Ensembl_R64-1-1.genes.gtf.gz | 3312f90aaf449a7b… | 5.91e+05 | match |
| 09-biodataforge/examples/yeast_assemblies | BioDataForge | check[1] | data/yeast/Ensembl_EF2.genes.gtf.gz | 5d6e18d8c1c0b233… | 4.769e+05 | match |

## Provenance completeness

What a report must record to be repeated: the command, a hash of every input, the parameters, the tool and library versions, and when it was made.

![provenance](plots/provenance.png)

Files read (they are on the command line) but not hashed in the report

| run | tool | file without SHA-256 |
|---|---|---|
| 05-variantscope/examples/nygc30x_sites | VariantScope | data/large/GRCh38_chr22_35.6-37.6Mb.fa |
| 06-genenetwork/examples/functional_vs_physical | GeneNetwork | data/9606.protein.info.v12.0.names.txt.gz |
| 06-genenetwork/examples/functional_vs_physical | GeneNetwork | data/9606.protein.aliases.v12.0.genes.txt.gz |
| 06-genenetwork/examples/physical_essential | GeneNetwork | data/9606.protein.info.v12.0.names.txt.gz |
| 06-genenetwork/examples/physical_essential | GeneNetwork | data/9606.protein.aliases.v12.0.genes.txt.gz |
| 06-genenetwork/examples/string_essential | GeneNetwork | data/9606.protein.info.v12.0.names.txt.gz |
| 06-genenetwork/examples/string_essential | GeneNetwork | data/9606.protein.aliases.v12.0.genes.txt.gz |
| 06-genenetwork/examples/tp53_neighbourhood | GeneNetwork | data/9606.protein.info.v12.0.names.txt.gz |
| 06-genenetwork/examples/tp53_neighbourhood | GeneNetwork | data/9606.protein.aliases.v12.0.genes.txt.gz |

## Software versions

![versions](plots/versions.png)

| run | tool | tool version | python | biopython | matplotlib | networkx | numpy | pandas | scipy |
|---|---|---|---|---|---|---|---|---|---|
| 01-genoqc/examples/arabidopsis_chloroplast | GenoQC | 0.1.0 | 3.13.18 | – | – | – | – | – | – |
| 01-genoqc/examples/demo_draft | GenoQC | 0.1.0 | 3.13.18 | – | – | – | – | – | – |
| 01-genoqc/examples/ecoli_k12_10kb | GenoQC | 0.1.0 | 3.13.18 | – | – | – | – | – | – |
| 01-genoqc/examples/ypestis_pPCP1 | GenoQC | 0.1.0 | 3.13.18 | – | – | – | – | – | – |
| 02-phylocompare/examples/bootstrap_support | PhyloCompare | 0.1.0 | 3.13.18 | 1.88 | – | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 02-phylocompare/examples/methods_and_genes | PhyloCompare | 0.1.0 | 3.13.18 | 1.88 | – | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 02-phylocompare/examples/ml_vs_nj | PhyloCompare | 0.1.0 | 3.13.18 | 1.88 | – | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 02-phylocompare/examples/mrbayes_consensus | PhyloCompare | 0.1.0 | 3.13.18 | 1.88 | – | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 02-phylocompare/examples/mrbayes_convergence | PhyloCompare | 0.1.0 | 3.13.18 | 1.88 | – | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 03-orthologfinder/examples/chloroplast_rbh | OrthologFinder | 0.1.0 | 3.13.18 | 1.88 | – | – | 2.5.5 | 3.1.2 | – |
| 03-orthologfinder/examples/mycoplasma_groups | OrthologFinder | 0.1.0 | 3.13.18 | 1.88 | – | – | 2.5.5 | 3.1.2 | – |
| 03-orthologfinder/examples/mycoplasma_rbh | OrthologFinder | 0.1.0 | 3.13.18 | 1.88 | – | – | 2.5.5 | 3.1.2 | – |
| 04-evorate/examples/abalone_lysin | EvoRate | 0.1.0 | 3.13.18 | 1.88 | – | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 04-evorate/examples/chloroplast | EvoRate | 0.1.0 | 3.13.18 | 1.88 | – | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 05-variantscope/examples/nygc30x_sites | VariantScope | 0.1.0 | 3.13.18 | – | 3.11.2 | – | 2.5.5 | 3.1.2 | – |
| 05-variantscope/examples/phase3_populations | VariantScope | 0.1.0 | 3.13.18 | – | 3.11.2 | – | 2.5.5 | 3.1.2 | – |
| 05-variantscope/examples/phase3_superpopulations | VariantScope | 0.1.0 | 3.13.18 | – | 3.11.2 | – | 2.5.5 | 3.1.2 | – |
| 06-genenetwork/examples/functional_vs_physical | GeneNetwork | 0.1.0 | 3.13.18 | – | 3.11.2 | 3.7 | 2.5.5 | 3.1.2 | 1.18.1 |
| 06-genenetwork/examples/physical_essential | GeneNetwork | 0.1.0 | 3.13.18 | – | 3.11.2 | 3.7 | 2.5.5 | 3.1.2 | 1.18.1 |
| 06-genenetwork/examples/string_essential | GeneNetwork | 0.1.0 | 3.13.18 | – | 3.11.2 | 3.7 | 2.5.5 | 3.1.2 | 1.18.1 |
| 06-genenetwork/examples/tp53_neighbourhood | GeneNetwork | 0.1.0 | 3.13.18 | – | 3.11.2 | 3.7 | 2.5.5 | 3.1.2 | 1.18.1 |
| 07-promoterscan/examples/chr21_cpg_islands_ggf | PromoterScan | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 07-promoterscan/examples/hg38_cpg_islands_tj | PromoterScan | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 07-promoterscan/examples/hg38_promoters | PromoterScan | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 07-promoterscan/examples/six_promoters_scan | PromoterScan | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 08-proteinstability/examples/bacteriorhodopsin | ProteinStability | 0.1.0 | 3.13.18 | – | 3.11.2 | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 08-proteinstability/examples/four_human_proteins | ProteinStability | 0.1.0 | 3.13.18 | – | 3.11.2 | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 08-proteinstability/examples/growth_temperature | ProteinStability | 0.1.0 | 3.13.18 | – | 3.11.2 | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 08-proteinstability/examples/human_proteome | ProteinStability | 0.1.0 | 3.13.18 | – | 3.11.2 | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 08-proteinstability/examples/meltome_tm | ProteinStability | 0.1.0 | 3.13.18 | – | 3.11.2 | – | 2.5.3 | 3.0.5 | 1.18.1 |
| 09-biodataforge/examples/1000g_panel | BioDataForge | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.5 | 3.1.2 | – |
| 09-biodataforge/examples/apol1_two_builds | BioDataForge | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.5 | 3.1.2 | – |
| 09-biodataforge/examples/apol1_wrong_build | BioDataForge | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.5 | 3.1.2 | – |
| 09-biodataforge/examples/chloroplast_genbank | BioDataForge | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.5 | 3.1.2 | – |
| 09-biodataforge/examples/human_mitochondrion | BioDataForge | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.5 | 3.1.2 | – |
| 09-biodataforge/examples/inspect_all | BioDataForge | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.5 | 3.1.2 | – |
| 09-biodataforge/examples/yeast_annotation | BioDataForge | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.5 | 3.1.2 | – |
| 09-biodataforge/examples/yeast_assemblies | BioDataForge | 0.1.0 | 3.13.18 | 1.88 | 3.11.2 | – | 2.5.5 | 3.1.2 | – |

## Replay

`replay.sh` and `replay.ps1` (next to this report) re-create every report from ../../... The same commands, quoted:

PowerShell

```
# 01-genoqc/examples/arabidopsis_chloroplast
Push-Location (Join-Path $Root '../../../01-genoqc'); genoqc data/NC_000932.gb -w 1000 -s 500 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20; Pop-Location  # rebuilt from the recorded input and parameters
# 01-genoqc/examples/demo_draft
Push-Location (Join-Path $Root '../../../01-genoqc'); genoqc examples/demo_draft.fasta -w 1000 -s 500 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20; Pop-Location  # rebuilt from the recorded input and parameters
# 01-genoqc/examples/ecoli_k12_10kb
Push-Location (Join-Path $Root '../../../01-genoqc'); genoqc data/ecoli_k12_first10kb.fasta -w 500 -s 100 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20; Pop-Location  # rebuilt from the recorded input and parameters
# 01-genoqc/examples/ypestis_pPCP1
Push-Location (Join-Path $Root '../../../01-genoqc'); genoqc data/NC_005816.fna -w 500 -s 250 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20; Pop-Location  # rebuilt from the recorded input and parameters
# 02-phylocompare/examples/bootstrap_support
Push-Location (Join-Path $Root '../../../02-phylocompare'); phylocompare consensus data/pythonidae_ml_bootstraps.nwk.gz --reference data/pythonidae_ml.nex --outgroup Candoia_aspera -o examples/bootstrap_support; Pop-Location
# 02-phylocompare/examples/methods_and_genes
Push-Location (Join-Path $Root '../../../02-phylocompare'); phylocompare matrix --first data/pythonidae_ml.nex data/pythonidae_mrbayes_con.nex data/pythonidae_beast_mcc.nex data/gene_trees/12S_nj.nwk data/gene_trees/16S_nj.nwk data/gene_trees/CR_nj.nwk data/gene_trees/CYTB_nj.nwk data/gene_trees/concatenated_nj.nwk -o examples/methods_and_genes; Pop-Location
# 02-phylocompare/examples/ml_vs_nj
Push-Location (Join-Path $Root '../../../02-phylocompare'); phylocompare compare data/pythonidae_ml.nex data/gene_trees/concatenated_nj.nwk -o examples/ml_vs_nj --outgroup Candoia_aspera; Pop-Location
# 02-phylocompare/examples/mrbayes_consensus
Push-Location (Join-Path $Root '../../../02-phylocompare'); phylocompare consensus data/mrbayes/run1.t.gz data/mrbayes/run2.t.gz data/mrbayes/run3.t.gz data/mrbayes/run4.t.gz --burnin 0.25 --reference data/pythonidae_ml.nex --outgroup Candoia_aspera -o examples/mrbayes_consensus; Pop-Location
# 02-phylocompare/examples/mrbayes_convergence
Push-Location (Join-Path $Root '../../../02-phylocompare'); phylocompare matrix data/mrbayes/run1.t.gz data/mrbayes/run2.t.gz data/mrbayes/run3.t.gz data/mrbayes/run4.t.gz --burnin 0.25 --thin 2 -o examples/mrbayes_convergence; Pop-Location
# 03-orthologfinder/examples/chloroplast_rbh
Push-Location (Join-Path $Root '../../../03-orthologfinder'); orthologfinder rbh data/chloroplast/A_thaliana.gb data/chloroplast/N_tabacum.gb --hits-dir data/hits -o examples/chloroplast_rbh; Pop-Location
# 03-orthologfinder/examples/mycoplasma_groups
Push-Location (Join-Path $Root '../../../03-orthologfinder'); orthologfinder groups data/mycoplasma/M_agalactiae.faa.gz data/mycoplasma/M_gallisepticum.faa.gz data/mycoplasma/M_genitalium.faa.gz data/mycoplasma/M_hyopneumoniae.faa.gz --hits-dir data/hits -o examples/mycoplasma_groups; Pop-Location
# 03-orthologfinder/examples/mycoplasma_rbh
Push-Location (Join-Path $Root '../../../03-orthologfinder'); orthologfinder rbh data/mycoplasma/M_genitalium.faa.gz data/mycoplasma/M_gallisepticum.faa.gz --hits-dir data/hits -o examples/mycoplasma_rbh; Pop-Location
# 04-evorate/examples/abalone_lysin
Push-Location (Join-Path $Root '../../../04-evorate'); evorate align data/lysin/lysin.fasta --name abalone_lysin --window-max-ds 0.2 --threads 4 -o examples/abalone_lysin; Pop-Location
# 04-evorate/examples/chloroplast
Push-Location (Join-Path $Root '../../../04-evorate'); evorate pairs data/chloroplast/A_thaliana.gb data/chloroplast/N_tabacum.gb --orthologs data/chloroplast/A_thaliana__N_tabacum.orthologs.tsv --name-a A_thaliana --name-b N_tabacum --windows 'ycf1,matK,rbcL' --window 60 --step 10 --threads 4 -o examples/chloroplast; Pop-Location
# 05-variantscope/examples/nygc30x_sites  # needs data/large/nygc30x_chr22_35.6-37.6Mb.sites.vcf.gz (not on disk; see the tool's fetch script)
Push-Location (Join-Path $Root '../../../05-variantscope'); variantscope stats data/large/nygc30x_chr22_35.6-37.6Mb.sites.vcf.gz --reference data/large/GRCh38_chr22_35.6-37.6Mb.fa --highlight APOL1:36253071-36267531 --highlight MYH9:36281280-36388018 --focus 'rs73885319,rs60910145,rs143830837' --name '1000 Genomes 30x (NYGC), chr22 35.6-37.6 Mb, sites' -o examples/nygc30x_sites; Pop-Location
# 05-variantscope/examples/phase3_populations  # needs data/large/phase3_chr22_36-38Mb.vcf.gz (not on disk; see the tool's fetch script)
Push-Location (Join-Path $Root '../../../05-variantscope'); variantscope stats data/large/phase3_chr22_36-38Mb.vcf.gz --panel data/1000g_phase3.panel --group-by population --groups 'YRI,LWK,GWD,CEU,FIN,CHB,JPT,GIH,PEL' --highlight APOL1:36649117-36663577 --focus 'rs73885319,rs60910145,rs143830837' --name '1000 Genomes phase 3, chr22 36-38 Mb, 9 populations' -o examples/phase3_populations; Pop-Location
# 05-variantscope/examples/phase3_superpopulations  # needs data/large/phase3_chr22_36-38Mb.vcf.gz (not on disk; see the tool's fetch script)
Push-Location (Join-Path $Root '../../../05-variantscope'); variantscope stats data/large/phase3_chr22_36-38Mb.vcf.gz --panel data/1000g_phase3.panel --highlight APOL1:36649117-36663577 --highlight MYH9:36677327-36784063 --focus 'rs73885319,rs60910145,rs143830837' --name '1000 Genomes phase 3, chr22 36-38 Mb' -o examples/phase3_superpopulations; Pop-Location
# 06-genenetwork/examples/functional_vs_physical
Push-Location (Join-Path $Root '../../../06-genenetwork'); genenetwork compare data/9606.protein.links.v12.0.min700.txt.gz data/9606.protein.physical.links.v12.0.min400.txt.gz --min-score 700 --min-score2 700 --info data/9606.protein.info.v12.0.names.txt.gz --aliases data/9606.protein.aliases.v12.0.genes.txt.gz --labels 'functional (score >= 700),physical (score >= 700)' -o examples/functional_vs_physical; Pop-Location
# 06-genenetwork/examples/physical_essential
Push-Location (Join-Path $Root '../../../06-genenetwork'); genenetwork analyze data/9606.protein.physical.links.v12.0.min400.txt.gz --min-score 700 --info data/9606.protein.info.v12.0.names.txt.gz --aliases data/9606.protein.aliases.v12.0.genes.txt.gz --gene-set essential=data/CEGv2.txt --control non_essential=data/NEGv1.txt --name 'STRING v12 human physical links, score >= 700' -o examples/physical_essential; Pop-Location
# 06-genenetwork/examples/string_essential
Push-Location (Join-Path $Root '../../../06-genenetwork'); genenetwork analyze data/9606.protein.links.v12.0.min700.txt.gz --info data/9606.protein.info.v12.0.names.txt.gz --aliases data/9606.protein.aliases.v12.0.genes.txt.gz --gene-set essential=data/CEGv2.txt --control non_essential=data/NEGv1.txt --name 'STRING v12 human, score >= 700' -o examples/string_essential; Pop-Location
# 06-genenetwork/examples/tp53_neighbourhood
Push-Location (Join-Path $Root '../../../06-genenetwork'); genenetwork analyze data/9606.protein.links.v12.0.min700.txt.gz --info data/9606.protein.info.v12.0.names.txt.gz --aliases data/9606.protein.aliases.v12.0.genes.txt.gz --seeds TP53 --hops 1 --max-nodes 250 --graphml --name 'TP53 and its 249 closest partners (STRING v12, score >= 700)' -o examples/tp53_neighbourhood; Pop-Location
# 07-promoterscan/examples/chr21_cpg_islands_ggf  # needs data/large/hg38/chr21.fa, data/large/refGene.txt (not on disk; see the tool's fetch script)
Push-Location (Join-Path $Root '../../../07-promoterscan'); promoterscan cpg data/large/hg38/chr21.fa --criteria ggf --mask-lowercase --tss data/large/refGene.txt --name 'hg38 chr21, Gardiner-Garden & Frommer' -o examples/chr21_cpg_islands_ggf; Pop-Location
# 07-promoterscan/examples/hg38_cpg_islands_tj  # needs data/large/refGene.txt (not on disk; see the tool's fetch script)
Push-Location (Join-Path $Root '../../../07-promoterscan'); promoterscan cpg data/large/hg38 --criteria tj --mask-lowercase --tss data/large/refGene.txt --name 'hg38, 24 chromosomes, Takai-Jones' -o examples/hg38_cpg_islands_tj; Pop-Location
# 07-promoterscan/examples/hg38_promoters
Push-Location (Join-Path $Root '../../../07-promoterscan'); promoterscan analyze data/hg38_refseq_promoters.fa.gz data/JASPAR2024_CORE_vertebrates_nr.jaspar -j 4 --name 'hg38 RefSeq protein-coding promoters, JASPAR 2024 vertebrates' -o examples/hg38_promoters; Pop-Location
# 07-promoterscan/examples/six_promoters_scan
Push-Location (Join-Path $Root '../../../07-promoterscan'); promoterscan scan examples/core_promoters.fa data/JASPAR2024_CORE_vertebrates_nr.jaspar --tf 'TBP,NFYA,SP1,YY1,NRF1,ELK1,CREB1,ZNF143' --name 'six human core promoters' -o examples/six_promoters_scan; Pop-Location
# 08-proteinstability/examples/bacteriorhodopsin
Push-Location (Join-Path $Root '../../../08-proteinstability'); proteinstability protein data/proteomes/hsal.fasta.gz --id P02945 --name Bacteriorhodopsin -o examples/bacteriorhodopsin; Pop-Location
# 08-proteinstability/examples/four_human_proteins
Push-Location (Join-Path $Root '../../../08-proteinstability'); proteinstability protein data/proteomes/human.fasta.gz --id P04637 --id P02768 --id P68871 --id P06454 --name 'Four human proteins' -o examples/four_human_proteins; Pop-Location
# 08-proteinstability/examples/growth_temperature
Push-Location (Join-Path $Root '../../../08-proteinstability'); proteinstability compare data/proteomes/aaeo.fasta.gz data/proteomes/aful.fasta.gz data/proteomes/bsub.fasta.gz data/proteomes/cpsy.fasta.gz data/proteomes/dpsy.fasta.gz data/proteomes/ecoli.fasta.gz data/proteomes/hsal.fasta.gz data/proteomes/human.fasta.gz data/proteomes/mjan.fasta.gz data/proteomes/mtub.fasta.gz data/proteomes/pfal.fasta.gz data/proteomes/pfur.fasta.gz data/proteomes/ssol.fasta.gz data/proteomes/tmar.fasta.gz data/proteomes/tthe.fasta.gz data/proteomes/yeast.fasta.gz --meta data/organisms.tsv --trait ogt_c --name 'From 8 to 100 C: 16 reviewed proteomes' -o examples/growth_temperature; Pop-Location
# 08-proteinstability/examples/human_proteome
Push-Location (Join-Path $Root '../../../08-proteinstability'); proteinstability profile data/proteomes/human.fasta.gz --name 'Human proteome (Swiss-Prot, 20,611 proteins)' -o examples/human_proteome; Pop-Location
# 08-proteinstability/examples/meltome_tm
Push-Location (Join-Path $Root '../../../08-proteinstability'); proteinstability tm data/meltome_tm.tsv.gz --name 'Sequence indices vs Meltome melting temperatures' -o examples/meltome_tm; Pop-Location
# 09-biodataforge/examples/1000g_panel
Push-Location (Join-Path $Root '../../../09-biodataforge'); biodataforge tidy data/tables/1000g_phase3.panel --name '1000 Genomes phase 3 sample panel' -o examples/1000g_panel; Pop-Location
# 09-biodataforge/examples/apol1_two_builds
Push-Location (Join-Path $Root '../../../09-biodataforge'); biodataforge variants data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz --fasta GRCh37=data/human_chr22/GRCh37_22_two_windows.fa --fasta GRCh38=data/human_chr22/GRCh38_chr22_two_windows.fa --genes GRCh37=data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz --genes GRCh38=data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz --allow-name-match --name 'APOL1 in two 1000 Genomes call sets, two builds' -o examples/apol1_two_builds; Pop-Location
# 09-biodataforge/examples/apol1_wrong_build
Push-Location (Join-Path $Root '../../../09-biodataforge'); biodataforge variants data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz --fasta GRCh37=data/human_chr22/GRCh37_22_two_windows.fa --fasta GRCh38=data/human_chr22/GRCh38_chr22_two_windows.fa --genes GRCh37=data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz --genes GRCh38=data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz --build GRCh38 --allow-name-match --name 'What happens when the build is assumed: GRCh37 variants on GRCh38 genes' -o examples/apol1_wrong_build; Pop-Location
# 09-biodataforge/examples/chloroplast_genbank
Push-Location (Join-Path $Root '../../../09-biodataforge'); biodataforge annotation data/genbank/NC_000932.gb --proteins data/genbank/NC_000932.faa --name 'Arabidopsis thaliana chloroplast (NC_000932)' -o examples/chloroplast_genbank; Pop-Location
# 09-biodataforge/examples/human_mitochondrion
Push-Location (Join-Path $Root '../../../09-biodataforge'); biodataforge contigs UCSC_hg38=data/human_mt/UCSC_hg38_chrM.fa 1000G_GRCh38=data/human_mt/1000G_GRCh38_chrM.fa iGenomes_NCBI_GRCh38=data/human_mt/iGenomes_NCBI_GRCh38_chrM.fa Broad_b37=data/human_mt/Broad_b37_MT.fa UCSC_hg19=data/human_mt/UCSC_hg19_chrM.fa --name 'The human mitochondrion in five references' -o examples/human_mitochondrion; Pop-Location
# 09-biodataforge/examples/inspect_all
Push-Location (Join-Path $Root '../../../09-biodataforge'); biodataforge inspect data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz data/human_chr22/GRCh37_22_two_windows.fa data/human_chr22/GRCh38_chr22_two_windows.fa data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz data/yeast/Ensembl_R64-1-1.genes.gtf.gz data/genbank/NC_000932.gb data/tables/1000g_phase3.panel --fasta GRCh37=data/human_chr22/GRCh37_22_two_windows.fa --fasta GRCh38=data/human_chr22/GRCh38_chr22_two_windows.fa --name 'Every committed file, checked' -o examples/inspect_all; Pop-Location
# 09-biodataforge/examples/yeast_annotation  # needs data/large/UCSC_sacCer3.fa, data/large/Ensembl_EF2.fa (not on disk; see the tool's fetch script)
Push-Location (Join-Path $Root '../../../09-biodataforge'); biodataforge annotation data/yeast/Ensembl_R64-1-1.genes.gtf.gz --fasta Ensembl_R64=data/yeast/Ensembl_R64-1-1.fa.gz --fasta UCSC_sacCer3=data/large/UCSC_sacCer3.fa --fasta Ensembl_EF2=data/large/Ensembl_EF2.fa --alias examples/yeast_assemblies/alias.tsv --mito-code 3 --name 'Yeast R64 genes on three FASTA files' -o examples/yeast_annotation; Pop-Location
# 09-biodataforge/examples/yeast_assemblies  # needs data/large/UCSC_sacCer3.fa, data/large/iGenomes_NCBI_build3.1.fa, data/large/Ensembl_EF2.fa (not on disk; see the tool's fetch script)
Push-Location (Join-Path $Root '../../../09-biodataforge'); biodataforge contigs Ensembl_R64=data/yeast/Ensembl_R64-1-1.fa.gz UCSC_sacCer3=data/large/UCSC_sacCer3.fa NCBI_build3.1=data/large/iGenomes_NCBI_build3.1.fa Ensembl_EF2=data/large/Ensembl_EF2.fa --check data/yeast/Ensembl_R64-1-1.genes.gtf.gz data/yeast/Ensembl_EF2.genes.gtf.gz --name 'One yeast genome, four downloads' -o examples/yeast_assemblies; Pop-Location
```

## Methods

A methods paragraph for each run, written from its provenance (also in `methods.md`).

**GenoQC 0.1.0** (`qc`) was run on NC_000932.gb (SHA-256 `a8b5d8239001…`) with window = 1000, step = 500, under Python 3.13.18 (2026-12-06). Result: 1 sequence(s), 154,478 bp, GC 36.29 %: QC PASS.

**GenoQC 0.1.0** (`qc`) was run on demo_draft.fasta (SHA-256 `931c8ce30a96…`) with window = 1000, step = 500, under Python 3.13.18 (2026-12-06). Result: 9 sequence(s), 153,900 bp, GC 36.41 %: QC FAIL; 3 sequence(s) flagged (FAIL, WARN).

**GenoQC 0.1.0** (`qc`) was run on ecoli_k12_first10kb.fasta (SHA-256 `b84a8b3c3e71…`) with window = 500, step = 100, under Python 3.13.18 (2026-12-06). Result: 1 sequence(s), 10,000 bp, GC 52.07 %: QC PASS.

**GenoQC 0.1.0** (`qc`) was run on NC_005816.fna (SHA-256 `ecf45b132b98…`) with window = 500, step = 250, under Python 3.13.18 (2026-12-06). Result: 1 sequence(s), 9,609 bp, GC 45.26 %: QC PASS.

**PhyloCompare 0.1.0** (`consensus`) was run on pythonidae_ml_bootstraps.nwk.gz (SHA-256 `1003d72e1c0e…`), pythonidae_ml.nex (SHA-256 `b23041a17f92…`) with burnin = 0, thin = 1, first_only = False, min_freq = 0.5, greedy = False, reference = pythonidae_ml.nex, under Python 3.13.18, biopython 1.88, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1 (2026-12-06). Result: 1,001 trees, majority-rule consensus with 27 splits; pythonidae_ml splits have mean support 0.84 (3 below 0.5).

**PhyloCompare 0.1.0** (`matrix`) was run on pythonidae_ml.nex (SHA-256 `b23041a17f92…`), pythonidae_mrbayes_con.nex (SHA-256 `e99990961de5…`), pythonidae_beast_mcc.nex (SHA-256 `b2473d718228…`), 12S_nj.nwk (SHA-256 `7bbf9c74e647…`), 16S_nj.nwk (SHA-256 `179d71ddce6a…`) and 3 more with rooted = False, burnin = 0, thin = 1, first_only = True, under Python 3.13.18, biopython 1.88, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1 (2026-12-06). Result: 8 trees, mean RF 31.6 (range 0–54), medoid pythonidae_ml.

**PhyloCompare 0.1.0** (`compare`) was run on pythonidae_ml.nex (SHA-256 `b23041a17f92…`), concatenated_nj.nwk (SHA-256 `ddd43ea88790…`) with rooted = False, outgroup_for_drawing = Candoia_aspera, index_a = 1, index_b = 1, under Python 3.13.18, biopython 1.88, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1 (2026-12-06). Result: pythonidae_ml vs concatenated_nj: RF 10 of 60 (nRF 0.17); 10 splits conflict, 0 are only unresolved.

**PhyloCompare 0.1.0** (`consensus`) was run on run1.t.gz (SHA-256 `8a819f311abe…`), run2.t.gz (SHA-256 `3f9ffc1af744…`), run3.t.gz (SHA-256 `5cdf0792d3d6…`), run4.t.gz (SHA-256 `730aaef2b723…`), pythonidae_ml.nex (SHA-256 `b23041a17f92…`) with burnin = 0.25, thin = 1, first_only = False, min_freq = 0.5, greedy = False, reference = pythonidae_ml.nex, under Python 3.13.18, biopython 1.88, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1 (2026-12-06). Result: 304 trees, majority-rule consensus with 29 splits; pythonidae_ml splits have mean support 0.87 (3 below 0.5).

**PhyloCompare 0.1.0** (`matrix`) was run on run1.t.gz (SHA-256 `8a819f311abe…`), run2.t.gz (SHA-256 `3f9ffc1af744…`), run3.t.gz (SHA-256 `5cdf0792d3d6…`), run4.t.gz (SHA-256 `730aaef2b723…`) with rooted = False, burnin = 0.25, thin = 2, first_only = False, under Python 3.13.18, biopython 1.88, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1 (2026-12-06). Result: 152 trees, mean RF 7.7 (range 0–16), medoid run1#36; RF within runs 7.72 vs between runs 7.74.

**OrthologFinder 0.1.0** (`rbh`) was run on A_thaliana.gb (SHA-256 `a8b5d8239001…`), N_tabacum.gb (SHA-256 `25c5b39fd25d…`) with evalue = 1e-05, min_identity = 0.0, min_coverage = 0.5, tie_tolerance = 0.0, search_evalue = 0.001, max_targets = 50, sensitive = True, under Python 3.13.18, biopython 1.88, pandas 3.1.2, numpy 2.5.5. Result: A_thaliana × N_tabacum: 97 reciprocal best hits, median identity 93.9 %; against gene names precision 1.00, recall 1.00.

**OrthologFinder 0.1.0** (`groups`) was run on M_agalactiae.faa.gz (SHA-256 `71bcbb1957c1…`), M_gallisepticum.faa.gz (SHA-256 `887c06ff4ac8…`), M_genitalium.faa.gz (SHA-256 `5c974cd96e43…`), M_hyopneumoniae.faa.gz (SHA-256 `9d8092ed56b2…`) with evalue = 1e-05, min_identity = 0.0, min_coverage = 0.5, tie_tolerance = 0.0, search_evalue = 0.001, max_targets = 50, sensitive = True, under Python 3.13.18, biopython 1.88, pandas 3.1.2, numpy 2.5.5. Result: 4 proteomes: 261 ortholog groups in all, 254 single-copy, 1065 singletons.

**OrthologFinder 0.1.0** (`rbh`) was run on M_genitalium.faa.gz (SHA-256 `5c974cd96e43…`), M_gallisepticum.faa.gz (SHA-256 `887c06ff4ac8…`) with evalue = 1e-05, min_identity = 0.0, min_coverage = 0.5, tie_tolerance = 0.0, search_evalue = 0.001, max_targets = 50, sensitive = True, under Python 3.13.18, biopython 1.88, pandas 3.1.2, numpy 2.5.5. Result: M_genitalium × M_gallisepticum: 372 reciprocal best hits, median identity 44.9 %; against gene names precision 0.88, recall 0.98.

**EvoRate 0.1.0** (`align`) was run on lysin.fasta (SHA-256 `426458c53c3c…`) with methods = ng86, lwl85, ml, genetic_code = 1, bootstrap = 200, seed = 1, alpha = 0.05, min_dS = 0.01, saturation_dS = 3.0, window = 30 and 1 more, under Python 3.13.18, biopython 1.88, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5. Result: 25 sequences, 300 pairs: median ω 0.57, 12 pairs with significant positive selection; peak window codons 11–40 (ω 2.79).

**EvoRate 0.1.0** (`pairs`) was run on A_thaliana.gb (SHA-256 `a8b5d8239001…`), N_tabacum.gb (SHA-256 `25c5b39fd25d…`), A_thaliana__N_tabacum.orthologs.tsv (SHA-256 `7b0baf96f6ce…`) with methods = ng86, lwl85, ml, genetic_code = 11, bootstrap = 200, seed = 1, alpha = 0.05, min_dS = 0.01, saturation_dS = 3.0, window = 60 and 1 more, under Python 3.13.18, biopython 1.88, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5. Result: A_thaliana vs N_tabacum: median ω = 0.091 over 79 genes; 76 under purifying selection, 0 positive; highest ω rpl23 (0.63).

**VariantScope 0.1.0** (`stats`) was run on nygc30x_chr22_35.6-37.6Mb.sites.vcf.gz (SHA-256 `5fde57a23e66…`), under Python 3.13.18, numpy 2.5.5, pandas 3.1.2, matplotlib 3.11.2. Result: 96,254 records in chr22:35,600,007-37,599,991: Ts/Tv 2.23; highest FST AFR–EAS = 0.193.

**VariantScope 0.1.0** (`stats`) was run on phase3_chr22_36-38Mb.vcf.gz (SHA-256 `684a0c6c7223…`), 1000g_phase3.panel (SHA-256 `b4023dc6ee2d…`), under Python 3.13.18, numpy 2.5.5, pandas 3.1.2, matplotlib 3.11.2. Result: 40,675 records in 22:36,000,047-37,999,990: Ts/Tv 2.51; highest FST PEL–YRI = 0.235.

**VariantScope 0.1.0** (`stats`) was run on phase3_chr22_36-38Mb.vcf.gz (SHA-256 `684a0c6c7223…`), 1000g_phase3.panel (SHA-256 `b4023dc6ee2d…`), under Python 3.13.18, numpy 2.5.5, pandas 3.1.2, matplotlib 3.11.2. Result: 64,116 records in 22:36,000,047-37,999,998: Ts/Tv 2.47; highest FST AFR–EAS = 0.198.

**GeneNetwork 0.1.0** (`compare`) was run on 9606.protein.links.v12.0.min700.txt.gz (SHA-256 `6323c0f380cb…`), 9606.protein.physical.links.v12.0.min400.txt.gz (SHA-256 `736da130e36a…`) with min_score = 700, 700, top_fraction = 0.05, under Python 3.13.18, networkx 3.7, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, matplotlib 3.11.2. Result: functional (score >= 700) vs physical (score >= 700): edge Jaccard 0.42, degree ρ 0.75, 318 shared hubs (27 expected).

**GeneNetwork 0.1.0** (`analyze`) was run on 9606.protein.physical.links.v12.0.min400.txt.gz (SHA-256 `736da130e36a…`), CEGv2.txt (SHA-256 `1b1df46f829e…`), NEGv1.txt (SHA-256 `18a6b37a8f18…`) with min_score = 700, hub_fraction = 0.05, betweenness = exact (Brandes), resolution = 1.0, seed = 1, hops = 1, lcc_only = False, under Python 3.13.18, networkx 3.7, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, matplotlib 3.11.2. Result: 10,746 genes, 86,519 edges, 155 modules; top hub RPS27A (degree 434); essential genes have higher degree, AUC 0.84.

**GeneNetwork 0.1.0** (`analyze`) was run on 9606.protein.links.v12.0.min700.txt.gz (SHA-256 `6323c0f380cb…`), CEGv2.txt (SHA-256 `1b1df46f829e…`), NEGv1.txt (SHA-256 `18a6b37a8f18…`) with min_score = 0, hub_fraction = 0.05, betweenness = exact (Brandes), resolution = 1.0, seed = 1, hops = 1, lcc_only = False, under Python 3.13.18, networkx 3.7, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, matplotlib 3.11.2. Result: 16,201 genes, 236,930 edges, 65 modules; top hub RPS27A (degree 589); essential genes have higher degree, AUC 0.86.

**GeneNetwork 0.1.0** (`analyze`) was run on 9606.protein.links.v12.0.min700.txt.gz (SHA-256 `6323c0f380cb…`) with min_score = 0, hub_fraction = 0.05, betweenness = exact (Brandes), resolution = 1.0, seed = 1, seeds = TP53, hops = 1, lcc_only = False, under Python 3.13.18, networkx 3.7, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, matplotlib 3.11.2. Result: 250 genes, 5,868 edges, 4 modules; top hub TP53 (degree 249).

**PromoterScan 0.1.0** (`cpg`) was run on chr21.fa (SHA-256 `a44cf4cd4f6c…`), refGene.txt (SHA-256 `744a69749c29…`) with criteria = ggf, mask_lower = True, flank = 500, under Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2, biopython 1.88 (2026-12-07). Result: 1,589 CpG islands (Gardiner-Garden & Frommer 1987); 59.1 % of TSSs fall in one vs 2.8 % of random positions.

**PromoterScan 0.1.0** (`cpg`) was run on refGene.txt (SHA-256 `744a69749c29…`) with criteria = tj, mask_lower = True, flank = 500, under Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2, biopython 1.88 (2026-12-07). Result: 25,076 CpG islands (Takai & Jones 2002); 60.4 % of TSSs fall in one vs 1.8 % of random positions.

**PromoterScan 0.1.0** (`analyze`) was run on hg38_refseq_promoters.fa.gz (SHA-256 `0b3aa7575fc2…`), JASPAR2024_CORE_vertebrates_nr.jaspar (SHA-256 `70b593566651…`) with tss_index = 1000, length = 1500, pvalue = 0.0001, pseudocount = 0.8, seed = 1, criteria = tj, mask_repeats = True, background = 0.215, 0.285, 0.285, 0.215, under Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2, biopython 1.88 (2026-12-07). Result: 19,094 promoters, 67.6 % with a CpG island; 523 of 879 motifs enriched over shuffles (top KLF14, 2.67×); 402 positionally constrained.

**PromoterScan 0.1.0** (`scan`) was run on core_promoters.fa (SHA-256 `27f07d39a889…`), JASPAR2024_CORE_vertebrates_nr.jaspar (SHA-256 `70b593566651…`) with tf = TBP,NFYA,SP1,YY1,NRF1,ELK1,CREB1,ZNF143, pvalue = 0.0001, pseudocount = 0.8, uniform = False, mask_lowercase = False, under Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2, biopython 1.88 (2026-12-07). Result: 52 sites of 14 motifs in 6 promoters; most frequent TBP (19 sites, 1.8 expected).

**ProteinStability 0.1.0** (`protein`) was run on hsal.fasta.gz (SHA-256 `e309e49a7025…`) with ph = 7.0, pka_set = bjellqvist, hydropathy_scale = kd, min_length = 1, instability_cutoff = 40, membrane_window = 19, membrane_threshold = 1.6, ii_window = 30, under Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2 (2026-12-07). Result: ProtParam set for P02945 pI 4.62, GRAVY 0.723, II 27.03.

**ProteinStability 0.1.0** (`protein`) was run on human.fasta.gz (SHA-256 `838c63c9ff22…`) with ph = 7.0, pka_set = bjellqvist, hydropathy_scale = kd, min_length = 1, instability_cutoff = 40, membrane_window = 19, membrane_threshold = 1.6, ii_window = 30, under Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2 (2026-12-07). Result: ProtParam set for P02768 pI 5.92, GRAVY -0.354, II 39.06; P04637 pI 6.33, GRAVY -0.756, II 73.59; P06454 pI 3.69, GRAVY -1.971, II 72.90; P68871 pI 6.74, GRAVY 0.014, II 6.16.

**ProteinStability 0.1.0** (`compare`) was run on aaeo.fasta.gz (SHA-256 `eebfc183a58d…`), aful.fasta.gz (SHA-256 `ddcc7adcb2a0…`), bsub.fasta.gz (SHA-256 `04a94e6188c1…`), cpsy.fasta.gz (SHA-256 `8b9c32ee7d74…`), dpsy.fasta.gz (SHA-256 `571a727784a3…`) and 12 more with ph = 7.0, pka_set = bjellqvist, hydropathy_scale = kd, min_length = 1, instability_cutoff = 40, membrane_window = 19, membrane_threshold = 1.6, trait = ogt_c and 1 more, under Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2 (2026-12-07). Result: 16 proteomes: IVYWREL fraction rises with growth temperature in 228 of 230 protein families; instability index ρ = -0.59 (p = 0.017).

**ProteinStability 0.1.0** (`profile`) was run on human.fasta.gz (SHA-256 `838c63c9ff22…`) with ph = 7.0, pka_set = bjellqvist, hydropathy_scale = kd, min_length = 1, instability_cutoff = 40, membrane_window = 19, membrane_threshold = 1.6, under Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2 (2026-12-07). Result: 20,611 proteins: median pI 7.07, 77.7 % called unstable by the instability index.

**ProteinStability 0.1.0** (`tm`) was run on meltome_tm.tsv.gz (SHA-256 `91b47c544d51…`) with ph = 7.0, pka_set = bjellqvist, hydropathy_scale = kd, min_length = 1, instability_cutoff = 40, membrane_window = 19, membrane_threshold = 1.6, tm_column = tm and 2 more, under Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2 (2026-12-07). Result: instability index vs melting temperature, Spearman ρ: bsub 0.06, ecoli -0.12, human -0.30, yeast 0.06; best model composition (human, CV R² 0.24).

**BioDataForge 0.1.0** (`tidy`) was run on 1000g_phase3.panel (SHA-256 `b4023dc6ee2d…`), under Python 3.13.18, numpy 2.5.5, pandas 3.1.2, biopython 1.88, matplotlib 3.11.2 (2026-12-07). Result: rows with fewer cells than the widest row (padded): 2,504..

**BioDataForge 0.1.0** (`variants`) was run on phase3_chr22_APOL1_40kb.vcf.gz (SHA-256 `633913bf270c…`), nygc30x_chr22_APOL1_40kb.sites.vcf.gz (SHA-256 `c7eb43d2fd45…`), GRCh37_22_two_windows.fa (SHA-256 `d522f716bd45…`), GRCh38_chr22_two_windows.fa (SHA-256 `20c6bd852350…`), Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz (SHA-256 `2cf5ad26e04f…`) and 1 more with split = True, rename = False, allow_name_match = True, under Python 3.13.18, numpy 2.5.5, pandas 3.1.2, biopython 1.88, matplotlib 3.11.2 (2026-12-07). Result: On GRCh38 genes, where REF matches only 22.1 %, the same positions of phase3_chr22_APOL1_40kb fall in: CACNG2 1,431. No error is raised; only the gene names are wrong..

**BioDataForge 0.1.0** (`variants`) was run on phase3_chr22_APOL1_40kb.vcf.gz (SHA-256 `633913bf270c…`), GRCh37_22_two_windows.fa (SHA-256 `d522f716bd45…`), GRCh38_chr22_two_windows.fa (SHA-256 `20c6bd852350…`), Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz (SHA-256 `2cf5ad26e04f…`), UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz (SHA-256 `67b29b099ce8…`) with split = True, rename = False, build = GRCh38, allow_name_match = True, under Python 3.13.18, numpy 2.5.5, pandas 3.1.2, biopython 1.88, matplotlib 3.11.2 (2026-12-07). Result: phase3_chr22_APOL1_40kb was processed on GRCh38 because --build said so, but its REF alleles match GRCh38 for only 22.1 %. Every position, gene and region below is placed on the wrong sequence..

**BioDataForge 0.1.0** (`annotation`) was run on NC_000932.gb (SHA-256 `a8b5d8239001…`), NC_000932.faa (SHA-256 `c5ad2beced64…`) with code = 1, allow_name_match = False, under Python 3.13.18, numpy 2.5.5, pandas 3.1.2, biopython 1.88, matplotlib 3.11.2 (2026-12-07). Result: On NC_000932, 98.8 % translate cleanly (1 no start codon)..

**BioDataForge 0.1.0** (`contigs`) was run on UCSC_hg38_chrM.fa (SHA-256 `3dad7de58948…`), 1000G_GRCh38_chrM.fa (SHA-256 `b02d62705516…`), iGenomes_NCBI_GRCh38_chrM.fa (SHA-256 `b02d62705516…`), Broad_b37_MT.fa (SHA-256 `9bf22385f899…`), UCSC_hg19_chrM.fa (SHA-256 `de4633f69780…`) with reference = UCSC_hg38, under Python 3.13.18, numpy 2.5.5, pandas 3.1.2, biopython 1.88, matplotlib 3.11.2 (2026-12-07). Result: UCSC_hg38, 1000G_GRCh38, iGenomes_NCBI_GRCh38, Broad_b37 hold exactly the same sequence (identical digests), under 2 naming systems (e.g. chrM / MT): alias.tsv maps one to the other..

**BioDataForge 0.1.0** (`inspect`) was run on Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz (SHA-256 `2cf5ad26e04f…`), GRCh37_22_two_windows.fa (SHA-256 `d522f716bd45…`), GRCh38_chr22_two_windows.fa (SHA-256 `20c6bd852350…`), UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz (SHA-256 `67b29b099ce8…`), nygc30x_chr22_APOL1_40kb.sites.vcf.gz (SHA-256 `c7eb43d2fd45…`) and 4 more, under Python 3.13.18, numpy 2.5.5, pandas 3.1.2, biopython 1.88, matplotlib 3.11.2 (2026-12-07). Result: 9 files inspected: 0 errors, 3 warnings; 4 of 14 file × FASTA pairs work as is.

**BioDataForge 0.1.0** (`annotation`) was run on Ensembl_R64-1-1.genes.gtf.gz (SHA-256 `3312f90aaf44…`), Ensembl_R64-1-1.fa.gz (SHA-256 `fabe84042cf8…`), UCSC_sacCer3.fa (SHA-256 `e81d991d9a54…`), Ensembl_EF2.fa (SHA-256 `6772fb62709a…`), alias.tsv (SHA-256 `63de67aa231a…`) with code = 1, mito_code = 3, allow_name_match = False, under Python 3.13.18, numpy 2.5.5, pandas 3.1.2, biopython 1.88, matplotlib 3.11.2 (2026-12-07). Result: On Ensembl_R64, 99.97 % of 6,692 coding transcripts translate cleanly (2 internal stop)..

**BioDataForge 0.1.0** (`contigs`) was run on Ensembl_R64-1-1.fa.gz (SHA-256 `fabe84042cf8…`), UCSC_sacCer3.fa (SHA-256 `e81d991d9a54…`), iGenomes_NCBI_build3.1.fa (SHA-256 `127896b113ba…`), Ensembl_EF2.fa (SHA-256 `6772fb62709a…`), Ensembl_R64-1-1.genes.gtf.gz (SHA-256 `3312f90aaf44…`) and 1 more with reference = Ensembl_R64, under Python 3.13.18, numpy 2.5.5, pandas 3.1.2, biopython 1.88, matplotlib 3.11.2 (2026-12-07). Result: Ensembl_R64, UCSC_sacCer3, NCBI_build3.1 hold exactly the same 17 sequences (identical digests), under 2 naming systems (e.g. I / chrI): alias.tsv maps one to the other..

## Reproducibility

```json
{
  "command": "bioautoreport collect .. --exclude 10-bioautoreport --rerun --timeout 1800 --name 'bioinfo-challenge: 38 analyses of 9 tools, checked and repeated' -o examples/toolbox",
  "inputs": {
    "roots": [
      ".."
    ]
  },
  "parameters": {
    "exclude": [
      "10-bioautoreport"
    ],
    "rerun": true,
    "only": [],
    "rtol": 1e-06
  },
  "versions": {
    "bioautoreport": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.5",
    "pandas": "3.1.2",
    "scipy": "1.18.1",
    "biopython": "1.88",
    "matplotlib": "3.11.2",
    "networkx": "3.7"
  },
  "platform": "Linux-6.18.44-fc-v1300-x86_64-with-glibc2.39",
  "date": "2026-12-07 14:02:02"
}
```
