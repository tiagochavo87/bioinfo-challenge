.PHONY: install test data demo validate card clean
P = data/proteomes
install:
	pip install -e ".[dev]"
test:
	pytest -q
data:
	python scripts/fetch_data.py --swissprot --meltome
demo:
	proteinstability profile $(P)/human.fasta.gz --name "Human proteome (Swiss-Prot, 20,611 proteins)" -o examples/human_proteome
	proteinstability compare $(P)/*.fasta.gz --meta data/organisms.tsv --trait ogt_c --name "From 8 to 100 C: 16 reviewed proteomes" -o examples/growth_temperature
	proteinstability tm data/meltome_tm.tsv.gz --name "Sequence indices vs Meltome melting temperatures" -o examples/meltome_tm
	proteinstability protein $(P)/human.fasta.gz --id P04637 --id P02768 --id P68871 --id P06454 --name "Four human proteins" -o examples/four_human_proteins
	proteinstability protein $(P)/hsal.fasta.gz --id P02945 --name "Bacteriorhodopsin" -o examples/bacteriorhodopsin
validate:
	python scripts/validate.py
card:
	python scripts/make_card.py
clean:
	rm -rf results .pytest_cache
