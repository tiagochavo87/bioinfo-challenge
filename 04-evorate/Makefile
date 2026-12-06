.PHONY: install test demo validate card clean
install:
	pip install -e '.[dev]'
test:
	pytest -q
demo:
	evorate pairs data/chloroplast/A_thaliana.gb data/chloroplast/N_tabacum.gb \
		--orthologs data/chloroplast/A_thaliana__N_tabacum.orthologs.tsv --name-a A_thaliana --name-b N_tabacum \
		--windows ycf1,matK,rbcL --window 60 --step 10 --threads 4 -o examples/chloroplast
	evorate align data/lysin/lysin.fasta --name abalone_lysin --window-max-ds 0.2 --threads 4 -o examples/abalone_lysin
validate:
	python scripts/validate.py
card:
	python scripts/make_card.py
clean:
	rm -rf examples/*/ .pytest_cache
