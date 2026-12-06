.PHONY: install test data data-small demo validate card clean
install:
	pip install -e '.[dev]'
test:
	pytest -q
data:
	python scripts/fetch_1000g.py
data-small:
	python scripts/fetch_1000g.py --small
demo:
	variantscope stats data/large/phase3_chr22_36-38Mb.vcf.gz --panel data/1000g_phase3.panel \
		--highlight APOL1:36649117-36663577 --highlight MYH9:36677327-36784063 \
		--focus rs73885319,rs60910145,rs143830837 --name "1000 Genomes phase 3, chr22 36-38 Mb" \
		-o examples/phase3_superpopulations
	variantscope stats data/large/phase3_chr22_36-38Mb.vcf.gz --panel data/1000g_phase3.panel \
		--group-by population --groups YRI,LWK,GWD,CEU,FIN,CHB,JPT,GIH,PEL \
		--highlight APOL1:36649117-36663577 --focus rs73885319,rs60910145,rs143830837 \
		--name "1000 Genomes phase 3, chr22 36-38 Mb, 9 populations" -o examples/phase3_populations
	variantscope stats data/large/nygc30x_chr22_35.6-37.6Mb.sites.vcf.gz \
		--reference data/large/GRCh38_chr22_35.6-37.6Mb.fa \
		--highlight APOL1:36253071-36267531 --highlight MYH9:36281280-36388018 \
		--focus rs73885319,rs60910145,rs143830837 --name "1000 Genomes 30x (NYGC), chr22 35.6-37.6 Mb, sites" \
		-o examples/nygc30x_sites
validate:
	python scripts/validate.py
card:
	python scripts/make_card.py
clean:
	rm -rf examples/*/ .pytest_cache
