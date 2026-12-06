.PHONY: install test data hits demo card clean
H = --hits-dir data/hits
install:
	pip install -e '.[dev]'
test:
	pytest -q
data:
	python scripts/fetch_data.py
hits:   # needs BLAST+ (or: python scripts/record_hits.py docker)
	python scripts/record_hits.py
demo:
	orthologfinder rbh data/chloroplast/A_thaliana.gb data/chloroplast/N_tabacum.gb $(H) -o examples/chloroplast_rbh
	orthologfinder rbh data/mycoplasma/M_genitalium.faa.gz data/mycoplasma/M_gallisepticum.faa.gz $(H) -o examples/mycoplasma_rbh
	orthologfinder groups data/mycoplasma/*.faa.gz $(H) -o examples/mycoplasma_groups
card:
	python scripts/make_card.py
clean:
	rm -rf examples/*/ .pytest_cache
