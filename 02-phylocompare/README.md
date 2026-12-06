<div align="center">

# 🌳 PhyloCompare
### Phylogenetic tree comparison: when do two trees tell the same story?

**Tool 02 of the [bioinfo-challenge](../README.md) genomics toolbox**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Biopython](https://img.shields.io/badge/Bio.Phylo-Newick%20%7C%20Nexus-5b3fa8)
![NumPy](https://img.shields.io/badge/NumPy-bitmask%20splits-013243?logo=numpy&logoColor=white)
![SciPy](https://img.shields.io/badge/SciPy-clustering%20%26%20PCoA-8CAAE6?logo=scipy&logoColor=white)
![Validated](https://img.shields.io/badge/validated%20against-DendroPy-2a9d8f)
![Tests](https://img.shields.io/badge/tests-44%20passing-2a9d8f)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

<img src="docs/img/phylocompare_card.png" alt="PhyloCompare summary for the Pythonidae trees" width="900">

</div>

---

## 🎯 The challenge

> **Biological question:** *do different genes, methods and runs give the same tree, and where exactly do they disagree?*

A phylogeny is an estimate. Change the gene, the model or the random seed and some branches move. **PhyloCompare** reads trees from any common program (RAxML, IQ-TREE, MrBayes, BEAST, Biopython…), measures how far apart they are with the **Robinson–Foulds** family of distances, and shows *which* clades are shared, which are contradicted and which are merely unresolved.

---

## ⚡ What it does

| | Module | What it gives you |
|:-:|---|---|
| ✂️ | **Splits** | every tree encoded as bipartitions (unrooted) or clusters (`--rooted`), stored as integer bitmasks |
| 📏 | **Distances** | **RF**, **normalized RF** (RF / max), **weighted RF** and **Kuhner–Felsenstein branch score** |
| ⚔️ | **Split classes** | each differing split is a **conflict** (the other tree contradicts it) or **unresolved** (the other tree has a polytomy there) |
| 🪢 | **Tanglegram** | two trees face to face, rotated to reduce crossings, contested edges highlighted |
| 🧮 | **RF matrix** | all-against-all distances for hundreds of trees in one matrix product, clustered heatmap |
| 🗺️ | **Tree space** | PCoA of the RF matrix, within- vs between-file distances (MCMC convergence) |
| 🤝 | **Consensus** | majority-rule, strict or extended (greedy) consensus with split frequencies |
| 🏷️ | **Support mapping** | fraction of bootstrap / posterior trees containing each clade of a reference tree |
| 🧬 | **Genus check** | how often each genus (label prefix) comes out as a clade |
| 📄 | **Reports** | self-contained HTML, Markdown, JSON (input SHA-256, parameters, versions), TSV and Newick |

Input: Newick or Nexus (including MrBayes `translate` blocks and BEAST annotations), optionally `.gz`. Trees with different taxa are pruned to the shared set, with a warning.

---

## 🐍 Case study: the python family (Pythonidae)

**Data:** 33 taxa (30 pythons + 3 outgroups), four mitochondrial fragments (control region, cytochrome *b*, 12S, 16S; 2,716 aligned sites) from Rawlings, Rabosky, Donnellan & Hutchinson (2008), *Biological Journal of the Linnean Society* 93: 603–619, as distributed with the DendroPy test suite. Details in [`data/SOURCES.md`](data/SOURCES.md). To rebuild the folder from scratch: `python scripts/fetch_data.py` then `python scripts/build_gene_trees.py`.

| Tree set | Source | Trees |
|---|---|---:|
| 🎯 Maximum likelihood | published with the data | 1 |
| 🎲 MrBayes 50 % consensus | published with the data | 1 |
| ⏳ BEAST summary tree | published with the data | 1 |
| 🔁 ML bootstrap trees | published with the data | 1,001 |
| 🔗 MrBayes posterior | 4 independent runs × 101 samples | 404 |
| 🧬 Neighbor-joining gene trees | **built here** from the alignment (JC69 + NJ in Biopython) | 5 |

### 1️⃣ Do methods and genes agree?

<img src="docs/img/methods_genes_heatmap.png" alt="RF heatmap between methods and gene trees" width="620">

| Comparison | RF | Normalized RF | Reading |
|---|---:|---:|---|
| ML vs BEAST | **0** | 0.00 | identical topology |
| ML vs MrBayes consensus | 5 | 0.08 | 3 weak ML clades replaced by 2 alternatives |
| ML vs NJ (all 4 genes) | 10 | 0.17 | a fast distance method gets most of the tree |
| ML vs NJ cytochrome *b* | 22 | 0.37 | best single gene |
| ML vs NJ control region | 30 | 0.50 | |
| ML vs NJ 12S | 40 | 0.67 | |
| ML vs NJ 16S | 50 | 0.83 | shortest, most conserved fragments carry the least signal |
| NJ 12S vs NJ 16S | 54 | 0.90 | two genes, almost no clade in common |

Single short genes give very different trees; joined together, they converge on the tree that ML and BEAST agree on. This is the usual argument for concatenating (or jointly modelling) several loci. Since all four fragments sit on the same mitochondrial genome and share one history, the disagreement here reflects **sampling error**, not real gene-tree conflict.

### 2️⃣ Where exactly do ML and NJ disagree?

<img src="docs/img/ml_vs_nj_tanglegram.png" alt="Tanglegram of the ML and NJ trees" width="900">

All 10 differing splits are **conflicts** (none is a simple polytomy). They involve two regions: the placement of ***Morelia boeleni*** (next to the *Liasis*/*Antaresia melanocephalus* group in ML, next to the other *Morelia* in NJ) and the arrangement of the *M. amethistina* complex.

### 3️⃣ Did the MCMC converge?

<img src="docs/img/mrbayes_trace.png" alt="RF of each MCMC sample to the consensus" width="760">

| | Mean RF between trees |
|---|---:|
| Within each run | 7.72 |
| Between runs | 7.74 |

The first sample of each run is the random starting tree (RF ≈ 60); from the second sample onwards the runs stay at RF 1–11 from the consensus. Trees from different runs are as close to each other as trees from the same run, so the four runs sample the same posterior. The 25 % burn-in is more than enough.

<details>
<summary>🗺️ Tree space (PCoA of the 152 thinned posterior trees)</summary>

<img src="docs/img/mrbayes_pcoa.png" alt="PCoA of MCMC trees" width="560">

The four colors mix: no run sits in its own region of tree space.

</details>

### 4️⃣ Which clades of the ML tree should we trust?

<img src="docs/img/ml_posterior_support.png" alt="ML tree with posterior support" width="620">

| Clade in the ML tree | Posterior (MrBayes) | Bootstrap (ML) |
|---|---:|---:|
| *M. boeleni* + *Liasis*/*Apodora*/*Bothrochilus*/*A. melanocephalus* group | **0.14** | **0.24** |
| *Antaresia* + most *Morelia* | 0.16 | 0.60 |
| *Apodora papuana* + *Liasis olivaceus* | 0.35 | 0.64 |
| Splits with full support | 20 of 30 | 8 of 30 |

The same weak nodes come up again: *M. boeleni* is the least stable taxon in every analysis. The ML tree is 5 splits from the posterior consensus and 3 from the bootstrap consensus.

### 5️⃣ Do the genus names match the tree?

No. In all 8 summary/gene trees, all 404 posterior samples and all 1,001 bootstrap trees, **none of the four multi-species genus labels** in the data set (*Morelia*, *Antaresia*, *Liasis*, *Python*) forms a clade (*Python* does in 9 bootstrap trees, 0.9 %). The labels follow the taxonomy used in the source files, and the trees do not support it. Several of these species have since been moved to other genera (for example *P. reticulatus* and *P. timoriensis* to *Malayopython*); the labels are kept exactly as in the data.

---

## 🚀 How to run (Windows / PowerShell)

From the `bioinfo-challenge` folder, with the environment active (see the root README):

```powershell
.\.venv\Scripts\Activate.ps1
cd 02-phylocompare

# 1) two trees: distances, split table and tanglegram
phylocompare compare data\pythonidae_ml.nex data\gene_trees\concatenated_nj.nwk -o results\ml_vs_nj --outgroup Candoia_aspera

# 2) many trees: RF matrix, heatmap, tree space
phylocompare matrix --first data\pythonidae_ml.nex data\pythonidae_mrbayes_con.nex data\pythonidae_beast_mcc.nex data\gene_trees\*.nwk -o results\methods

# 3) MCMC runs: consensus, burn-in trace and support on the ML tree
phylocompare consensus data\mrbayes\run*.t.gz --burnin 0.25 --reference data\pythonidae_ml.nex --outgroup Candoia_aspera -o results\posterior

start results\ml_vs_nj\phylocompare_report.html
```

🐧 Linux/macOS: same commands with `/` and `xdg-open`/`open`; `make demo` rebuilds every example.
🐳 Docker: `docker run --rm -v "${PWD}:/workspace" -w /workspace/02-phylocompare bioinfo-challenge phylocompare compare data/pythonidae_ml.nex data/pythonidae_beast_mcc.nex -o results/ml_vs_beast`

### ⚙️ Options

```
compare A B          --rooted  --outgroup TAXON[,TAXON]  --index-a N  --index-b N
matrix FILES…        --rooted  --burnin 0.25|250  --thin N  --first
consensus FILES…     --min-freq 0.5 (majority) | 1 (strict)  --greedy  --reference TREE  --outgroup TAXON
all                  -o OUTDIR  --format newick|nexus  --no-plots
```

Wildcards such as `run*.t.gz` work in PowerShell too. `--burnin` applies to each file (a fraction below 1, or a number of trees). `--first` keeps one tree per file (MrBayes `.con` files contain two copies). Exit codes: `0` ok · `1` error.

### 🐍 As a library

```python
from phylocompare.io import read_trees
from phylocompare.splits import common_taxa, tree_splits
from phylocompare.distances import pair_distance

a = read_trees("data/pythonidae_ml.nex").trees[0]
b = read_trees("data/gene_trees/CYTB_nj.nwk").trees[0]
taxa, _ = common_taxa([a, b])
d = pair_distance(tree_splits(a.tree, taxa), tree_splits(b.tree, taxa))
print(d.rf, d.max_rf, round(d.rf_normalized, 3))   # 22 60 0.367
```

---

## 🧮 The math

A tree with *n* leaves is reduced to its set of **splits**: each internal edge cuts the leaves into two groups. Each split is stored as an integer with one bit per taxon, always as the side *without* the first taxon, so the same split gets the same number whatever the rooting.

| Distance | Formula | Notes |
|---|---|---|
| Robinson–Foulds | RF = \|S<sub>A</sub> △ S<sub>B</sub>\| | splits found in only one tree |
| Normalized RF | RF / (\|S<sub>A</sub>\| + \|S<sub>B</sub>\|) | 0 to 1; for binary unrooted trees the denominator is 2(*n* − 3) |
| Weighted RF | Σ \|ℓ<sub>A</sub>(s) − ℓ<sub>B</sub>(s)\| | over all edges, terminal included; missing edge = 0 |
| Branch score | √Σ (ℓ<sub>A</sub>(s) − ℓ<sub>B</sub>(s))² | Kuhner & Felsenstein 1994 |

Two splits are **compatible** when one of the four intersections of their sides is empty. A split present in A and absent from B is a *conflict* if it is incompatible with at least one split of B, otherwise B is just less resolved there. The all-pairs RF matrix uses a 0/1 trees × splits matrix *M*: shared = *MMᵀ*, RF = \|S<sub>i</sub>\| + \|S<sub>j</sub>\| − 2·shared.

### ✅ Validation

The test suite compares PhyloCompare with [DendroPy](https://github.com/jeetsukumaran/DendroPy) (`treecompare.symmetric_difference`, `weighted_robinson_foulds_distance`, `euclidean_distance` and `TreeList.consensus`) on the real data: 20 trees (8 summary/gene trees + 12 posterior samples), 190 pairs, plus the majority-rule consensus of 304 posterior trees. RF and consensus match exactly; weighted RF and branch score match to 1e-9.

---

## 🗂️ Layout

```
02-phylocompare/
├── src/phylocompare/
│   ├── io.py          📥 Newick/Nexus reading (+ .gz), burn-in, thinning
│   ├── splits.py      ✂️ bitmask splits, compatibility, genus monophyly
│   ├── distances.py   📏 RF, normalized/weighted RF, branch score, RF matrix
│   ├── consensus.py   🤝 split frequencies, consensus trees, support mapping
│   ├── treespace.py   🗺️ PCoA, clustering order, within/between groups
│   ├── plots.py       📈 tanglegram, trees, heatmap, PCoA, trace
│   ├── report.py      📄 HTML / Markdown / JSON
│   ├── pipeline.py    🔗 compare / matrix / consensus workflows
│   └── cli.py         💻 command line
├── tests/             🧪 45 tests, incl. DendroPy cross-validation
├── data/              🐍 Pythonidae trees and alignment (see data/SOURCES.md)
├── examples/          📊 generated reports
├── docs/img/          🖼️ figures for this README
└── scripts/           🛠️ data download, NJ gene trees, summary card
```

```powershell
pytest 02-phylocompare/tests -q     # 45 passed
```

---

## ⚠️ Limitations

- 📏 RF only counts splits: moving one taxon across the tree can cost as much as reshuffling a whole clade. Use the split table and tanglegram to see what actually changed.
- ⚖️ Weighted RF and branch score depend on branch-length units: substitutions per site (ML, MrBayes) and time (BEAST) cannot be mixed.
- 🌱 Unrooted by default. Use `--rooted` only when all trees share a meaningful root.
- 🧬 The NJ gene trees are a quick illustration (JC69 distances), not a replacement for model-based inference.
- 🏷️ Taxon labels must match exactly (after spaces → underscores); unmatched taxa are pruned with a warning.

---

## 🔭 Roadmap

- [x] **01 · GenoQC**: genome QC, GC and composition
- [x] **02 · PhyloCompare**: Robinson–Foulds distance and topology comparison
- [ ] **03 · OrthologFinder**: orthologs via BLAST and Reciprocal Best Hit
- [x] **04 · EvoRate**: dN/dS and selection patterns
- [ ] **05 · VariantScope**: VCF, SNPs and indels
- [ ] **06 · GeneNetwork**: gene networks and hub genes
- [ ] **07 · PromoterScan**: CpG islands and TF motifs
- [ ] **08 · ProteinStability**: GRAVY, pI and instability index
- [ ] **09 · BioDataForge**: data integration and standardization
- [ ] **10 · BioAutoReport**: automated scientific reports

<div align="center">

### 🌳 Tool 02 shipped · ⬅️ [back to the toolbox](../README.md)

</div>
