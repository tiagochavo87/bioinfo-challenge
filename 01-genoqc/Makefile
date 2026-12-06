.PHONY: install test data demo all clean
install:
	pip install -e '.[dev]'
test:
	pytest -q
data:
	bash scripts/fetch_data.sh
examples/demo_draft.fasta: data/NC_000932.gb
	python scripts/make_demo_draft.py $< $@
demo: examples/demo_draft.fasta
	genoqc data/NC_000932.gb -o examples/arabidopsis_chloroplast
	genoqc data/NC_005816.fna -o examples/ypestis_pPCP1 -w 500 -s 250
	genoqc data/ecoli_k12_first10kb.fasta -o examples/ecoli_k12_10kb -w 500 -s 100
	-genoqc examples/demo_draft.fasta -o examples/demo_draft
clean:
	rm -rf examples/*/ .pytest_cache
