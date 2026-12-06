# Data sources

All trees and the alignment describe the same 33 snakes: 30 species/populations of pythons (Pythonidae) and three
outgroups (*Candoia aspera*, *Loxocemus bicolor*, *Xenopeltis unicolor*).

**Original study:** Rawlings L.H., Rabosky D.L., Donnellan S.C. & Hutchinson M.N. (2008). Python phylogenetics:
inference from morphology and mitochondrial DNA. *Biological Journal of the Linnean Society* 93(3): 603–619.

**Distribution used here:** the files ship with the DendroPy test suite
(<https://github.com/jeetsukumaran/DendroPy>, BSD-3-Clause license), commit `f0ba7d91fc082728157437841e00dd994b8f723f`,
folder `tests/unittests/data/`. `scripts/fetch_data.py` downloads them again from that exact commit.

| File here | DendroPy file | Content |
|---|---|---|
| `pythonidae_ml.nex` | `trees/pythonidae.mle.nex` | maximum-likelihood tree |
| `pythonidae_mrbayes_con.nex` | `trees/pythonidae.mb.con` | MrBayes 50 % majority-rule consensus (two copies: with and without probabilities) |
| `pythonidae_beast_mcc.nex` | `trees/pythonidae.beast.summary.tre` | BEAST summary tree (branch lengths in time units) |
| `pythonidae_ml_bootstraps.nwk.gz` | `trees/pythonidae.mlboots.newick.tre` | 1,001 ML bootstrap trees, gzipped |
| `mrbayes/run1–4.t.gz` | `trees/pythonidae.mb.run1–4.t` | 4 MrBayes runs, 101 sampled trees each, gzipped |
| `pythonidae_mtdna.fasta` | `chars/pythonidae.chars.fasta` | aligned mtDNA: CR 1–732, CYTB 733–1846, 12S 1847–2218, 16S 2219–2716 |
| `gene_trees/*_nj.nwk` | built by `scripts/build_gene_trees.py` | neighbor-joining trees (JC69, pairwise deletion) per fragment and concatenated |

**One change:** the bootstrap file truncates `Antaresia_melanocephalus` to `Antaresia_melanocepha` (a 21-character
label limit). `fetch_data.py` restores the full name so the taxa match the other trees. Without the fix,
PhyloCompare would prune that taxon and print a warning.

Taxon names are kept as in the source files, even where the genus has since changed.
