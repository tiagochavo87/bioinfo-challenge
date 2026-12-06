.PHONY: install test data demo validate card clean
STRING = data/9606.protein.links.v12.0.min700.txt.gz
PHYS = data/9606.protein.physical.links.v12.0.min400.txt.gz
NAMES = --info data/9606.protein.info.v12.0.names.txt.gz --aliases data/9606.protein.aliases.v12.0.genes.txt.gz
ESSENTIAL = --gene-set essential=data/CEGv2.txt --control non_essential=data/NEGv1.txt
install:
	pip install -e '.[dev]'
test:
	pytest -q
data:
	python scripts/fetch_string.py
demo:
	genenetwork analyze $(STRING) $(NAMES) $(ESSENTIAL) --name "STRING v12 human, score >= 700" \
		-o examples/string_essential
	genenetwork analyze $(PHYS) --min-score 700 $(NAMES) $(ESSENTIAL) \
		--name "STRING v12 human physical links, score >= 700" -o examples/physical_essential
	genenetwork compare $(STRING) $(PHYS) --min-score 700 --min-score2 700 $(NAMES) \
		--labels "functional (score >= 700),physical (score >= 700)" -o examples/functional_vs_physical
	genenetwork analyze $(STRING) $(NAMES) --seeds TP53 --hops 1 --max-nodes 250 --graphml \
		--name "TP53 and its 249 closest partners (STRING v12, score >= 700)" -o examples/tp53_neighbourhood
	rm -f examples/*/edges.tsv.gz
validate:
	python scripts/validate.py
card:
	python scripts/make_card.py
clean:
	rm -rf results .pytest_cache
