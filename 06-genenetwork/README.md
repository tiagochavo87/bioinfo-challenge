<div align="center">

# 🕸️ GeneNetwork
### Which genes hold an interaction network together, and does that matter for the cell?

**Tool 06 of the [bioinfo-challenge](../README.md) genomics toolbox**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Data](https://img.shields.io/badge/data-STRING%20v12%20human-1d5fb8)
![igraph](https://img.shields.io/badge/centralities-identical%20to%20igraph-008a17)
![NetworkX](https://img.shields.io/badge/graphs-NetworkX-6b7280)
![Tests](https://img.shields.io/badge/tests-44-2a9d8f)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

<img src="docs/img/genenetwork_card.png" alt="GeneNetwork summary for the human STRING v12 interactome" width="900">

</div>

---

## 🎯 The challenge

> **Biological question:** *in the human interaction network, which genes are the hubs and the bottlenecks, how is the network organised into modules, and are the genes a cell cannot live without the central ones?*

Interaction databases such as STRING and BioGRID turn decades of experiments into a graph: genes are nodes, evidence of interaction is an edge. The shape of that graph carries biology. In yeast, Jeong et al. (2001) found that the most connected proteins are more often lethal when deleted, the **centrality–lethality rule**. Whether it holds in human cells, and whether it is real biology or an artefact of some genes being studied more, is a question one can answer with public data and a few hundred lines of Python.

**GeneNetwork** reads STRING, BioGRID or any edge list, computes the usual centralities for every gene, calls hubs and bottlenecks, finds modules and the role of each gene inside its module, measures how the network breaks when genes are removed, and tests whether a gene list sits in central positions. Everything ends in one report.

---

## ⚡ What it does

| | Module | What it gives you |
|:-:|---|---|
| 📥 | **Input** | STRING `protein.links` / `protein.physical.links` (score cut-off, gene names from `protein.info`), BioGRID TAB3 (physical only, one organism, publications as weight), or TSV/CSV/SIF edge lists; plain or gzip |
| 🔤 | **Gene names** | gene lists are matched by symbol, then through HGNC ids, Entrez ids, UniProt and previous symbols from STRING's alias table, so a 2014 list with `AARS` finds today's `AARS1` |
| 📐 | **Network summary** | size, density, components, clustering, assortativity, shortest paths, degree distribution and a power-law tail fit with its goodness of fit; clustering against degree-preserving random graphs (small networks) |
| 🎯 | **Centralities** | degree, weighted degree, **exact betweenness** (Brandes, as sparse-matrix BFS: 16,201 genes in ~3 min), closeness, eigenvector, PageRank, clustering, k-core, and one consensus rank |
| ⭐ | **Hubs & bottlenecks** | top 5% by degree and by betweenness, crossed into hub-bottlenecks, pure hubs and pure bottlenecks (Yu et al. 2007) |
| 🧩 | **Modules** | Louvain communities with modularity, size, density and conductance per module, and the seven Guimerà–Amaral roles (provincial, connector and kinless hubs…) |
| 💥 | **Robustness** | size of the largest component as genes are removed by degree, by betweenness or at random |
| 🧪 | **Gene sets** | AUC and Mann–Whitney test per centrality against all other genes or a control list, hub enrichment (Fisher), membership by degree decile; genes left without links are kept as degree 0, not dropped |
| ⚖️ | **Compare** | two networks over the same genes: shared links (Jaccard), degree correlation, shared hubs with a hypergeometric test |
| 🗺️ | **Network drawings** | the most central genes and their links, a map of the modules and the links between them, and the network of each gene set, coloured by module and sized by degree |
| 🧾 | **Output** | HTML (self-contained), Markdown, JSON, TSV tables, PNG figures, optional GraphML for Cytoscape or Gephi |

---

## 🧬 Case study: the human interactome and essential genes

**Data:** STRING v12.0, *Homo sapiens*, links with combined score ≥ 700 (high confidence): **16,201 genes and 236,930 links**. Gene sets: 684 core essential genes (CEGv2) and 927 non-essential genes (NEGv1) defined from genome-wide CRISPR screens by Hart et al. Report: [`examples/string_essential`](examples/string_essential/genenetwork_report.md).

### 1️⃣ A few genes have hundreds of partners

<img src="docs/img/string_degree.png" width="850">

The median gene has **13** high-confidence partners; the mean is 29 and the maximum **766 (TP53)**. 98% of the genes sit in one connected component, any two of them on average **3.9 steps** apart. The tail of the distribution follows a power law with α ≈ 2.4 from k = 32 up to a few hundred partners and then bends down: heavy-tailed, as every interactome is, but not strictly "scale-free", which is why the report shows the fit and its KS distance instead of assuming it.

### 2️⃣ Hubs, bottlenecks and the genes that are both

<img src="docs/img/string_hubs.png" width="760">

| Gene | Partners | Class | Module role |
|---|---:|---|---|
| RPS27A | 589 | hub-bottleneck | connector |
| UBA52 | 521 | hub-bottleneck | connector |
| FAU | 423 | hub-bottleneck | connector hub |
| MED1 | 395 | hub-bottleneck | peripheral |
| RPS3 | 387 | hub-bottleneck | provincial hub |
| TP53 | 766 | hub-bottleneck | kinless hub |

The consensus ranking is led by **RPS27A, UBA52 and FAU**, three genes that each encode a ribosomal protein fused to ubiquitin (or the ubiquitin-like FUBI). They inherit links from both the ribosome and the ubiquitin system, which is what makes them bridges. TP53 has the most partners of all, and its links reach so many modules that it is classified as a *kinless hub*. Of 813 hubs, 383 are also bottlenecks.

<img src="docs/img/string_hub_network.png" width="800">

### 3️⃣ Modules are biological machines

<img src="docs/img/string_module_map.png" width="760">

<img src="docs/img/string_modules.png" width="850">

Louvain finds **65 modules (modularity Q = 0.69)**, and their best-connected genes name them almost by themselves: the ribosome (RPS/RPL), the spliceosome (EFTUD2, SNRP…), DNA repair and the cell cycle (BRCA1, CDK1, PLK1, RAD51, ATM), oxidative phosphorylation (ATP5F1A, NDUF…), vesicle traffic (CLTC, VAMP2, SNAP25), cilia (CEP290, IFT88), keratin-associated proteins, defensins and tRNA synthetases. The ribosome module is the densest (density 0.10, conductance 0.09).

<img src="docs/img/string_roles.png" width="700">

### 4️⃣ Essential genes are central

<img src="docs/img/essential_auc.png" width="850">

| Centrality | AUC, essential vs non-essential | AUC, essential vs all other genes |
|---|---:|---:|
| degree | **0.93** | 0.86 |
| eigenvector | **0.95** | 0.89 |
| k-core | 0.93 | 0.87 |
| closeness | 0.90 | 0.81 |
| betweenness | 0.83 | 0.78 |
| clustering | 0.68 | 0.67 |

A random essential gene has more partners than a random non-essential gene **93% of the time** (median 69 vs 4 partners, p < 10⁻¹⁸⁰). **33% of essential genes are hubs, against 3% of all other genes and 0.7% of non-essential genes** (odds ratio 15 against all genes). Among the 1% most connected genes, 53 are essential and one is non-essential.

<img src="docs/img/essential_degree_bins.png" width="850">

<img src="docs/img/essential_network.png" width="850">

Drawn as a network, the best-connected essential genes fall into the cell's core machines: the ribosome (RPS/RPL, FAU, UBA52), the spliceosome (SNRPF, SNRPD2, EFTUD2, EIF4A3), oxidative phosphorylation (ATP5F1A, UQCRFS1, CYCS), RNA polymerase II (POLR2A/B/C), the cell cycle (CDK1, PLK1, CCNA2, CDC20) and protein turnover (VCP, RBX1, SKP1). At most 25 genes are taken per module so that the ribosome does not fill the picture.

Is it just the ribosome? Removing the 53 ribosomal proteins from the essential list leaves the degree AUC at **0.92**; removing every gene of the ribosome module (177 essential genes) leaves **0.91**. Is it text mining? On STRING's **physical** network alone (10,746 genes, 86,519 links with score ≥ 700, [`examples/physical_essential`](examples/physical_essential/genenetwork_report.md)) the AUC is **0.91**.

> ⚠️ What this does not show: degree also measures **how much a gene has been studied**. Essential genes are old, conserved and highly expressed, so they have been in more experiments. The control list helps (non-essential genes are mostly not expressed in the screened cells), but a centrality–lethality claim free of study bias needs an unbiased map such as a systematic yeast-two-hybrid screen. The tool gives the numbers; the interpretation still needs biology.

### 5️⃣ How the network breaks

<img src="docs/img/string_robustness.png" width="700">

Removing genes at random shrinks the largest component roughly in proportion: half of it is gone only after **46%** of the genes. Removing hubs first halves it at **35%** (by degree) and **31%** (by betweenness). The high-confidence human network is far denser than the early yeast maps (mean degree 29), so it is tougher than the classic "Achilles' heel" picture, but targeted removal still breaks it sooner, and betweenness is the better target.

### 6️⃣ Functional vs physical links

<img src="docs/img/functional_vs_physical.png" width="600">

Every physical link with score ≥ 700 is also a functional link with score ≥ 700, but among the 10,746 genes the two networks share, **58% of the functional links are not physical**: they come from pathways, co-expression, text mining and orthology. Degrees still correlate (Spearman ρ = 0.75), and 318 of the 537 top hubs are hubs in both (27 expected by chance). Report: [`examples/functional_vs_physical`](examples/functional_vs_physical/genenetwork_compare.md).

### 🔬 Zooming in on one gene

`--seeds TP53 --hops 1 --max-nodes 250` keeps TP53 and the 249 neighbours most linked to it, and `--graphml` writes a file that opens in Cytoscape with every centrality as a node attribute. Report: [`examples/tp53_neighbourhood`](examples/tp53_neighbourhood/genenetwork_report.md).

<img src="docs/img/tp53_network.png" width="700">

---

## ✅ Validation

`python scripts/validate.py` ([`docs/validation.md`](docs/validation.md)) recomputes everything on the 16,201-gene network with **igraph**, a C library with an independent implementation:

| Check | Result |
|---|---|
| degree, k-core, connected components | identical |
| closeness (Wasserman–Faust), local clustering, transitivity | identical (≤ 1×10⁻¹⁶) |
| eigenvector (largest component), weighted PageRank | ≤ 2×10⁻¹⁰ |
| modularity of the Louvain partition | ≤ 1×10⁻¹⁴ |
| **exact betweenness, whole network** | **≤ 2×10⁻¹⁶** (igraph 61 s, GeneNetwork 168 s) |
| exact betweenness vs NetworkX's own algorithm (1,436-gene subnetwork) | ≤ 2×10⁻¹⁶ |
| betweenness estimated from 500 / 2,000 random sources | ρ = 0.978 / 0.985 with exact; 74% / 85% of the top-5% calls shared |

The last line is why betweenness is exact by default up to 25,000 genes: sampling ranks genes well overall but moves many genes across the bottleneck cut-off. NetworkX's own exact algorithm, a Python loop, would need about half an hour here.

The 44 tests use graphs with known answers (Zachary's karate club, stars, paths, barbells, two cliques), brute-force AUCs, SciPy's Benjamini–Hochberg, hand-made STRING, BioGRID, TSV, CSV and SIF files, a run with a non-UTF-8 locale, two runs under different Python hash seeds that must agree, Unix line endings on every platform, and the committed STRING slices themselves (sizes, TP53 degree, old gene symbols reaching current names).

---

## 🚀 How to run (Windows / PowerShell)

Open a terminal **in the repository folder** and activate the environment from the root README:

```powershell
cd X:\bioinfo-challenge-git
.\.venv\Scripts\Activate.ps1
pip install --no-deps -e 06-genenetwork      # once, to add the genenetwork command

pytest 06-genenetwork\tests -q               # should end with "44 passed"

cd 06-genenetwork
genenetwork analyze data\9606.protein.links.v12.0.min700.txt.gz --info data\9606.protein.info.v12.0.names.txt.gz --aliases data\9606.protein.aliases.v12.0.genes.txt.gz --gene-set essential=data\CEGv2.txt --control non_essential=data\NEGv1.txt -o results\essential
start results\essential\genenetwork_report.html

genenetwork analyze data\9606.protein.links.v12.0.min700.txt.gz --info data\9606.protein.info.v12.0.names.txt.gz --seeds TP53,MDM2 --hops 1 --max-nodes 300 --graphml -o results\tp53
cd ..
```

The committed files are enough for everything above (about 4 MB). `python scripts\fetch_string.py` downloads the full official STRING files (~114 MB) into `data\large\`, checks their SHA-256 and rebuilds the committed slices; it is only needed to change the score cut-off of the slices. The whole-interactome report takes 4–5 minutes, most of it exact betweenness; `--betweenness-k 2000` estimates it in about 20 s instead (see Validation for the cost in accuracy).

🐧 Linux/macOS: same commands with `/`; `make data`, `make demo`, `make validate`, `make card`.

### ⚙️ Options

```
analyze NETWORK   -o OUTDIR   --name LABEL   --graphml   --no-plots
input             --format auto|string|biogrid|edgelist   --min-score 700   --info FILE   --aliases FILE
                  --organism 9606 (BioGRID)   --all-biogrid   --weight-column NAME (edge list)
subnetwork        --seeds GENES|FILE   --hops 1   --max-nodes N   --lcc
analysis          --hub-fraction 0.05   --betweenness-k K   --exact-limit 25000   --resolution 1.0   --seed 1
gene sets         --gene-set NAME=FILE (repeatable)   --control NAME=FILE
compare NET1 NET2 -o OUTDIR   --labels A,B   --min-score / --min-score2   --info / --info2   --hub-fraction 0.05
```

Exit codes: `0` ok · `1` error (missing file, unknown format, no links left after the cut-off…).

### 📂 Outputs

| File | Content |
|---|---|
| `nodes.tsv` | one row per gene: every centrality and its rank, hub / bottleneck class, module, within-module z, participation, role, gene-set membership |
| `hubs.tsv`, `modules.tsv` | hubs and bottlenecks; one row per module with its top genes |
| `degree_distribution.tsv`, `centrality_correlation.tsv`, `robustness.tsv` | network-level tables |
| `geneset_tests.tsv`, `geneset_hub_enrichment.tsv`, `geneset_degree_bins.tsv`, `geneset_mapping.tsv` | gene-set results and how every input gene was matched |
| `edges.tsv.gz`, `network.graphml` | the analysed network (GraphML with all node attributes) |
| `genenetwork_report.html/.md/.json`, `plots/` | report (with input SHA-256, parameters and versions) and figures |

### 🐍 As a library

```python
from genenetwork.io import load_network
from genenetwork.metrics import node_table
from genenetwork.hubs import call_hubs, detect_modules

ld = load_network("data/9606.protein.links.v12.0.min700.txt.gz", info="data/9606.protein.info.v12.0.names.txt.gz")
sub = ld.graph.subgraph(ld.graph.neighbors("BRCA1")).copy()
nodes, _ = node_table(sub)
print(call_hubs(nodes).head())              # BRCA1's partners ranked by centrality inside its neighbourhood
member, info = detect_modules(sub)
print(info["modules"], round(info["modularity"], 2))
```

---

## 📚 Data and references

- Szklarczyk D. et al. (2023) *The STRING database in 2023.* Nucleic Acids Res 51:D638. STRING v12.0, human; files, sizes and SHA-256 in [`data/SOURCES.md`](data/SOURCES.md).
- Hart T. et al. (2017) G3 7:2719 (CEGv2) · Hart T. et al. (2014) Mol Syst Biol 10:733 (NEGv1), from the authors' [BAGEL repository](https://github.com/hart-lab/bagel).
- Jeong H. et al. (2001) *Lethality and centrality in protein networks.* Nature 411:41 · Albert R., Jeong H. & Barabási A.-L. (2000) *Error and attack tolerance of complex networks.* Nature 406:378.
- Yu H. et al. (2007) *The importance of bottlenecks in protein networks.* PLoS Comput Biol 3:e59 · Guimerà R. & Amaral L.A.N. (2005) *Functional cartography of complex metabolic networks.* Nature 433:895.
- Brandes U. (2001) J Math Sociol 25:163 (betweenness) · Blondel V.D. et al. (2008) J Stat Mech P10008 (Louvain) · Clauset A., Shalizi C.R. & Newman M.E.J. (2009) SIAM Rev 51:661 (power-law fits).
- Hagberg A., Schult D. & Swart P. (2008) NetworkX, SciPy 2008 · Csárdi G. & Nepusz T. (2006) igraph, InterJournal Complex Systems 1695 (validation only).

<div align="center">

### 🕸️ Tool 06 shipped · ⬅️ [back to the toolbox](../README.md)

</div>
