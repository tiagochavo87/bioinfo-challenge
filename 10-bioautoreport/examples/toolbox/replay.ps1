# Re-create every report collected by BioAutoReport (written by bioautoreport collect).
# Run from this folder with the .venv active: .\replay.ps1
$ErrorActionPreference = 'Stop'
$Root = $PSScriptRoot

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

