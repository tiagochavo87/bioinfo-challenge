.PHONY: install test data demo validate card clean
Y = data/yeast
L = data/large
H = data/human_chr22
install:
	pip install -e ".[dev]"
test:
	pytest -q
data:
	python scripts/fetch_data.py
demo:
	biodataforge contigs Ensembl_R64=$(Y)/Ensembl_R64-1-1.fa.gz UCSC_sacCer3=$(L)/UCSC_sacCer3.fa NCBI_build3.1=$(L)/iGenomes_NCBI_build3.1.fa Ensembl_EF2=$(L)/Ensembl_EF2.fa --check $(Y)/Ensembl_R64-1-1.genes.gtf.gz $(Y)/Ensembl_EF2.genes.gtf.gz --name "One yeast genome, four downloads" -o examples/yeast_assemblies
	biodataforge annotation $(Y)/Ensembl_R64-1-1.genes.gtf.gz --fasta Ensembl_R64=$(Y)/Ensembl_R64-1-1.fa.gz --fasta UCSC_sacCer3=$(L)/UCSC_sacCer3.fa --fasta Ensembl_EF2=$(L)/Ensembl_EF2.fa --alias examples/yeast_assemblies/alias.tsv --mito-code 3 --name "Yeast R64 genes on three FASTA files" -o examples/yeast_annotation
	biodataforge contigs UCSC_hg38=data/human_mt/UCSC_hg38_chrM.fa 1000G_GRCh38=data/human_mt/1000G_GRCh38_chrM.fa iGenomes_NCBI_GRCh38=data/human_mt/iGenomes_NCBI_GRCh38_chrM.fa Broad_b37=data/human_mt/Broad_b37_MT.fa UCSC_hg19=data/human_mt/UCSC_hg19_chrM.fa --name "The human mitochondrion in five references" -o examples/human_mitochondrion
	biodataforge annotation data/genbank/NC_000932.gb --proteins data/genbank/NC_000932.faa --name "Arabidopsis thaliana chloroplast (NC_000932)" -o examples/chloroplast_genbank
	biodataforge variants $(H)/phase3_chr22_APOL1_40kb.vcf.gz $(H)/nygc30x_chr22_APOL1_40kb.sites.vcf.gz --fasta GRCh37=$(H)/GRCh37_22_two_windows.fa --fasta GRCh38=$(H)/GRCh38_chr22_two_windows.fa --genes GRCh37=$(H)/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz --genes GRCh38=$(H)/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz --allow-name-match --name "APOL1 in two 1000 Genomes call sets, two builds" -o examples/apol1_two_builds
	biodataforge variants $(H)/phase3_chr22_APOL1_40kb.vcf.gz --fasta GRCh37=$(H)/GRCh37_22_two_windows.fa --fasta GRCh38=$(H)/GRCh38_chr22_two_windows.fa --genes GRCh37=$(H)/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz --genes GRCh38=$(H)/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz --build GRCh38 --allow-name-match --name "What happens when the build is assumed: GRCh37 variants on GRCh38 genes" -o examples/apol1_wrong_build
	biodataforge tidy data/tables/1000g_phase3.panel --name "1000 Genomes phase 3 sample panel" -o examples/1000g_panel
	biodataforge inspect $(H)/* $(Y)/Ensembl_R64-1-1.genes.gtf.gz data/genbank/NC_000932.gb data/tables/1000g_phase3.panel --fasta GRCh37=$(H)/GRCh37_22_two_windows.fa --fasta GRCh38=$(H)/GRCh38_chr22_two_windows.fa --name "Every committed file, checked" -o examples/inspect_all
	biodataforge convert data/genbank/NC_000932.gb --to gff3 -o examples/conversions/NC_000932.gff3
	biodataforge convert data/genbank/NC_000932.gb --to gtf -o examples/conversions/NC_000932.gtf
	biodataforge convert data/genbank/NC_000932.gb --to bed -o examples/conversions/NC_000932.bed
	biodataforge convert data/genbank/NC_000932.gb --to fasta -o examples/conversions/NC_000932.fa
	biodataforge convert data/genbank/NC_000932.gb --to proteins -o examples/conversions/NC_000932.faa
	biodataforge convert data/genbank/NC_000932.gb --to transcripts -o examples/conversions/NC_000932.transcripts.tsv
	biodataforge convert $(H)/nygc30x_chr22_APOL1_40kb.sites.vcf.gz --to tsv -o examples/conversions/nygc30x_APOL1.tsv
validate:
	python scripts/fetch_data.py --validation
	python scripts/validate.py
card:
	python scripts/make_card.py
clean:
	rm -rf results .pytest_cache
