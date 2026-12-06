.PHONY: install test data demo clean
R = data/mrbayes/run1.t.gz data/mrbayes/run2.t.gz data/mrbayes/run3.t.gz data/mrbayes/run4.t.gz
install:
	pip install -e '.[dev]'
test:
	pytest -q
data:
	python scripts/fetch_data.py
	python scripts/build_gene_trees.py
demo:
	phylocompare compare data/pythonidae_ml.nex data/gene_trees/concatenated_nj.nwk -o examples/ml_vs_nj --outgroup Candoia_aspera
	phylocompare matrix --first data/pythonidae_ml.nex data/pythonidae_mrbayes_con.nex data/pythonidae_beast_mcc.nex data/gene_trees/*.nwk -o examples/methods_and_genes
	phylocompare matrix $(R) --burnin 0.25 --thin 2 -o examples/mrbayes_convergence
	phylocompare consensus $(R) --burnin 0.25 --reference data/pythonidae_ml.nex --outgroup Candoia_aspera -o examples/mrbayes_consensus
	phylocompare consensus data/pythonidae_ml_bootstraps.nwk.gz --reference data/pythonidae_ml.nex --outgroup Candoia_aspera -o examples/bootstrap_support
clean:
	rm -rf examples/*/ .pytest_cache
