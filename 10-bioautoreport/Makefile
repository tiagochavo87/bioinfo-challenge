.PHONY: install test demo collect rerun tables card clean
install:
	pip install -e ".[dev]"
test:
	pytest -q
# every example of tools 01-09, each command run again and compared (about 20 minutes on 4 cores)
demo: collect rerun tables card
collect:
	bioautoreport collect .. --exclude 10-bioautoreport --rerun --timeout 1800 --name "bioinfo-challenge: 38 analyses of 9 tools, checked and repeated" -o examples/toolbox
rerun:
	bioautoreport rerun .. --exclude 10-bioautoreport --only 01-genoqc --only 02-phylocompare --only 04-evorate --name "Quick check: GenoQC, PhyloCompare and EvoRate run again" -o examples/rerun_quick
tables:
	bioautoreport table ../05-variantscope/examples/phase3_superpopulations/samples.tsv --group group --exclude called,missing,missing_rate --name "2,504 genomes of 1000 Genomes phase 3: per-sample variant counts by continental group" -o examples/1000g_samples
	bioautoreport table ../04-evorate/examples/chloroplast/genes.tsv --group category --target omega --columns omega,dN,dS,aa_identity,codons,ml_kappa --name "dN/dS of 79 chloroplast genes (Arabidopsis vs tobacco) by functional class" -o examples/chloroplast_omega
card:
	python scripts/make_card.py
clean:
	rm -rf results .pytest_cache
