.PHONY: install test data demo validate card clean
PROM = data/hg38_refseq_promoters.fa.gz
JASPAR = data/JASPAR2024_CORE_vertebrates_nr.jaspar
JOBS ?= 4
install:
	pip install -e '.[dev]'
test:
	pytest -q
data:
	python scripts/fetch_data.py --ucsc
demo:
	promoterscan analyze $(PROM) $(JASPAR) -j $(JOBS) \
		--name "hg38 RefSeq protein-coding promoters, JASPAR 2024 vertebrates" -o examples/hg38_promoters
	promoterscan scan examples/core_promoters.fa $(JASPAR) --tf "TBP,NFYA,SP1,YY1,NRF1,ELK1,CREB1,ZNF143" \
		--name "six human core promoters" -o examples/six_promoters_scan
	promoterscan cpg data/large/hg38 --criteria tj --mask-lowercase --tss data/large/refGene.txt \
		--name "hg38, 24 chromosomes, Takai-Jones" -o examples/hg38_cpg_islands_tj
	gzip -9 -n -f examples/hg38_cpg_islands_tj/cpg_islands.tsv examples/hg38_cpg_islands_tj/cpg_islands.bed
	promoterscan cpg data/large/hg38/chr21.fa --criteria ggf --mask-lowercase --tss data/large/refGene.txt \
		--name "hg38 chr21, Gardiner-Garden & Frommer" -o examples/chr21_cpg_islands_ggf
validate:
	python scripts/validate.py
card:
	python scripts/make_card.py
clean:
	rm -rf results .pytest_cache
