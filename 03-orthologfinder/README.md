<div align="center">

# 🔗 OrthologFinder
### Which gene in species B is "the same gene" as this one in species A?

**Tool 03 of the [bioinfo-challenge](../README.md) genomics toolbox**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![BLAST+](https://img.shields.io/badge/BLAST%2B-native%20%7C%20Docker-1757ac)
![DIAMOND](https://img.shields.io/badge/DIAMOND-optional-338ced)
![pandas](https://img.shields.io/badge/pandas-hit%20tables-150458?logo=pandas&logoColor=white)
![NetworkX](https://img.shields.io/badge/NetworkX-ortholog%20groups-2a9d8f)
![Validated](https://img.shields.io/badge/chloroplast%20check-100%25%20precision-008a17)
![Tests](https://img.shields.io/badge/tests-28-2a9d8f)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

<img src="docs/img/orthologfinder_card.png" alt="OrthologFinder summary for the chloroplast and Mycoplasma examples" width="900">

</div>

---

## 🎯 The challenge

> **Biological question:** *for each protein of one species, which protein of another species descends from the same ancestral gene (its ortholog)?*

Orthologs are the starting point of almost every comparative analysis: transferring a function from a model organism, building a species tree, measuring dN/dS (tool 04 of this toolbox). The simplest reliable way to find them is the **Reciprocal Best Hit** (RBH): protein *a* in A and protein *b* in B are called orthologs when *b* is the best match of *a* in B **and** *a* is the best match of *b* in A. **OrthologFinder** runs the two searches, applies sensible filters, finds the RBH pairs, explains what happened to every other protein, checks the result against the annotation and draws the figures.

---

## ⚡ What it does

| | Module | What it gives you |
|:-:|---|---|
| 📥 | **Input** | protein FASTA (NCBI, UniProt, any) or annotated **GenBank** (CDS translations), optionally `.gz` |
| 🔍 | **Search** | **BLAST+** on the PATH, BLAST+ inside the official **`ncbi/blast` Docker image**, or **DIAMOND**; or bring your own BLAST tabular output |
| 🧹 | **Filters** | E-value, identity and **coverage of both proteins** (HSPs merged per pair) |
| 🔁 | **RBH** | best hits by bit score, ties kept and flagged (identical gene copies), RBH pairs |
| 🚦 | **Protein status** | every protein is *RBH*, *best hit not reciprocal* (usually a paralog) or *no hit* |
| 🧭 | **Gene order** | dot plot of ortholog positions: conserved blocks and rearrangements |
| 🎚️ | **Cut-off sweep** | how many pairs survive, and how precise they are, as the identity threshold rises |
| ✅ | **Validation** | precision and recall against shared gene names, product names or your own list of pairs |
| 🕸️ | **Groups** | for 3+ proteomes: ortholog groups from the RBH graph, presence/absence table, single-copy core |
| 📄 | **Reports** | self-contained HTML, Markdown, JSON (input SHA-256, parameters, tool versions) and TSV tables |

---

## 🧬 Case study 1: chloroplasts of *Arabidopsis* and tobacco

**Data:** the complete plastid genomes of *Arabidopsis thaliana* (NC_000932.1, 85 proteins) and *Nicotiana tabacum* (NC_001879.2, 98 proteins), read straight from GenBank. Both are eudicots, separated by roughly 120 million years. Chloroplast genes have a universal nomenclature (*psbA*, *rbcL* …), which gives an independent answer key. Details in [`data/SOURCES.md`](data/SOURCES.md).

```powershell
orthologfinder rbh data\chloroplast\A_thaliana.gb data\chloroplast\N_tabacum.gb -o results\chloroplast
```

<img src="docs/img/chloroplast_status.png" alt="Status of every chloroplast protein" width="720">

| Result | Value |
|---|---:|
| RBH pairs | **97** (73 one-to-one + 24 among tied copies) |
| *A. thaliana* proteins with an ortholog | **85 / 85** |
| median identity of orthologs | 93.9 % |
| **precision** vs gene names | **100 %** (96 of 96 named pairs agree) |
| **recall** vs gene names | **100 %** (78 of 78 shared gene names found) |
| tobacco proteins without a hit | 13, all unnamed short ORFs annotated "hypothetical protein" |

<img src="docs/img/chloroplast_gene_order.png" alt="Gene order dot plot of chloroplast orthologs" width="520">

The diagonal shows that gene order is almost perfectly conserved (Spearman ρ = 0.96). The orange diamonds are the genes of the **inverted repeat** (*ndhB*, *rpl2*, *rpl23*, *rps7*, *rps12*, *ycf2*): each exists twice with an identical sequence in both genomes, so BLAST cannot tell the copies apart and every copy is the best hit of both copies on the other side (2 × 2 = 4 tied pairs per gene). OrthologFinder keeps them and flags them as `tie` instead of picking one at random.

## 🦠 Case study 2: four *Mycoplasma* genomes

**Data:** the complete proteomes of *M. genitalium*, *M. gallisepticum*, *M. hyopneumoniae* and *M. agalactiae* (476 to 820 proteins), the example set of OrthoFinder. Mycoplasmas are fast-evolving bacteria with tiny genomes, a much harder test than chloroplasts.

```powershell
orthologfinder rbh data\mycoplasma\M_genitalium.faa.gz data\mycoplasma\M_gallisepticum.faa.gz -o results\mycoplasma
orthologfinder groups data\mycoplasma\*.faa.gz -o results\mycoplasma_groups --threads 4
```

### 1️⃣ How similar are orthologs here?

<img src="docs/img/mycoplasma_identity_coverage.png" alt="Identity and coverage of best hits" width="860">

372 RBH pairs between *M. genitalium* and *M. gallisepticum*, with a **median identity of only 44.9 %**, while almost all of them align over more than 80 % of both proteins. Low identity with full-length alignments is what ancient, fast-evolving orthologs look like.

### 2️⃣ Should we add an identity cut-off?

<img src="docs/img/mycoplasma_identity_sweep.png" alt="RBH pairs, precision and recall as the identity threshold rises" width="860">

| min. identity | RBH pairs | precision* | recall* |
|---:|---:|---:|---:|
| 0 % (default) | 372 | 88.5 % | 97.8 % |
| 30 % | 342 | 89.3 % | 96.6 % |
| 40 % | 240 | 92.1 % | 73.0 % |
| 50 % | 133 | 92.1 % | 28.1 % |

\* against product names, see below. A 40 % cut-off, common in tutorials, throws away a third of the pairs and loses a quarter of the reference genes while precision barely moves. RBH is already a strong filter by itself, so OrthologFinder applies **no identity cut-off by default** and filters on E-value and coverage instead.

### 3️⃣ Is 88.5 % precision real?

Mostly not: it is the reference that is imperfect. These proteomes have product names but no gene symbols, and the two genomes were annotated by different teams. Reading the 37 "disagreements" one by one, almost all are the same protein under two names: *chaperonin GroEL* / *60 kDa chaperonin Cpn60*, *GTPase1 Obg* / *GTPase ObgE*, *UvrD/REP helicase* / *DNA helicase II*, *P32 adhesin* / *cytadhesin MgC2*, *TrmH family RNA methyltransferase* / *SpoU rRNA methylase*. Only a handful (for example *LuxR regulatory protein* / *sigma factor-like protein*) are vague enough to be doubtful. The real precision is therefore well above 95 %, but this data set cannot prove it; the chloroplast case is the hard number.

### 4️⃣ Who has no reciprocal partner?

57 proteins (18 in *M. genitalium*, 39 in *M. gallisepticum*) have a best hit that prefers somebody else. Most belong to large families: **ABC transporters, lipoproteins and permeases**. Each genome carries several members of these families, and several copies on one side compete for a single best match on the other. RBH reports one pair per family member at most, so these **paralogs** fall out; `nonreciprocal.tsv` lists each one with the protein that "won".

### 5️⃣ Gene order and the core genome

<img src="docs/img/mycoplasma_gene_order.png" alt="Gene order of Mycoplasma orthologs" width="460"> <img src="docs/img/mycoplasma_occupancy.png" alt="Ortholog groups by occupancy" width="430">

Unlike the chloroplasts, gene order between the two Mycoplasmas is broken into short collinear runs (operons kept together, genome shuffled around them; ρ = −0.26). Across the four genomes, the RBH graph gives **519 ortholog groups**, **261 present in all four** and **254 single-copy core groups**, the natural input for a species tree or a dN/dS analysis.

---

## 🚀 How to run (Windows / PowerShell)

From the `bioinfo-challenge` folder, with the environment active (see the root README):

```powershell
.\.venv\Scripts\Activate.ps1
cd 03-orthologfinder

orthologfinder check                     # which search tools are available? (blast / diamond / docker)

# 1) no BLAST needed: reuse the recorded searches shipped in data\hits
orthologfinder rbh data\chloroplast\A_thaliana.gb data\chloroplast\N_tabacum.gb --hits-dir data\hits -o results\chloroplast
start results\chloroplast\orthologfinder_report.html

# 2) real search with BLAST+ in Docker (Docker Desktop must be running; the first run downloads ncbi/blast)
docker pull ncbi/blast
orthologfinder rbh data\chloroplast\A_thaliana.gb data\chloroplast\N_tabacum.gb --backend docker -o results\chloroplast_docker

# 3) four proteomes: pairwise RBH + ortholog groups
orthologfinder groups data\mycoplasma\*.faa.gz --backend docker --threads 4 -o results\mycoplasma_groups
```

🐧 Linux/macOS: same commands with `/`; `make demo` rebuilds every example from the recorded hits and `make hits` re-runs the searches.
🐳 Inside the toolbox Docker image BLAST+ is already installed, so `--backend auto` uses it directly.

### 🔍 Choosing a search backend

| `--backend` | What runs | When to use it |
|---|---|---|
| `auto` *(default)* | BLAST+ if on the PATH, else DIAMOND, else Docker | most of the time |
| `docker` | `docker run ncbi/blast makeblastdb …` / `blastp …` with the work folder mounted | Windows/macOS without installing BLAST |
| `blast` | `makeblastdb` + `blastp` on the PATH ([installers](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/), `apt install ncbi-blast+`, `conda install -c bioconda blast`) | fastest setup on Linux/WSL |
| `diamond` | `diamond makedb` + `diamond blastp --more-sensitive` | whole bacterial or larger proteomes (much faster, slightly less sensitive) |
| `--hits-ab F --hits-ba F` | nothing: reads your BLAST/DIAMOND tabular output (12 or 14 columns) | searches already done on a cluster |

BLAST runs with SEG soft-masking and Smith–Waterman final alignments (`-seg yes -soft_masking true -use_sw_tback`), the settings that recovered the most RBH orthologs in Moreno-Hagelsieb & Latimer (2008). `--fast` turns them off. With `--threads > 1` OrthologFinder also passes `-mt_mode 1`: with the default threading mode, BLAST+ 2.12 returned slightly different alignments from run to run when Smith–Waterman was on, which changed the RBH set (362 vs 372 pairs in the Mycoplasma example).

### ⚙️ Options

```
rbh A B        --hits-ab F --hits-ba F | --hits-dir DIR   --name-a X --name-b Y
               --truth auto|gene|product|none|PAIRS.tsv
groups FILES…  --hits-dir DIR (missing pairs are searched)
search         --backend auto|blast|docker|diamond  --threads N  --max-targets 50  --fast  --docker-image ncbi/blast
filters        --evalue 1e-5  --min-identity 0  --min-coverage 0.5 (of BOTH proteins)  --tie-tolerance 0 (bits)
all            -o OUTDIR  --no-plots
```

Exit codes: `0` ok · `1` error (missing tool, unreadable file, hit file in the wrong direction…).

### 📂 Outputs of `rbh`

| File | Content |
|---|---|
| `orthologs.tsv` | RBH pairs: ids, gene names, identity, E-value, bit score, coverage of each protein, `tie`, products |
| `protein_status.tsv` | every protein of both proteomes with its status and best hit |
| `nonreciprocal.tsv` | best hits that are not reciprocal, with the protein the partner prefers |
| `identity_sweep.tsv` | RBH count (and precision/recall) for identity cut-offs 0–90 % |
| `validation.tsv` | each pair as *match*, *mismatch* or *unlabelled* against the reference |
| `search/<A>__vs__<B>.tsv` | raw hits with real ids (reuse them with `--hits-dir`) |
| `orthologfinder_report.html/.md/.json`, `plots/` | report and figures |

`groups` writes `ortholog_groups.tsv`, `group_members.tsv`, `presence_absence.tsv`, `core_single_copy.tsv`, `pairwise_rbh.tsv` and its own report.

### 🐍 As a library

```python
from orthologfinder.io import read_proteome
from orthologfinder.hits import HitFilter
from orthologfinder.pipeline import compute_pair, load_hits

a = read_proteome("data/chloroplast/A_thaliana.gb")
b = read_proteome("data/chloroplast/N_tabacum.gb")
res = compute_pair(a, b, load_hits("data/hits/A_thaliana__vs__N_tabacum.tsv.gz", a, b),
                   load_hits("data/hits/N_tabacum__vs__A_thaliana.tsv.gz", b, a), HitFilter())
print(len(res.rbh), res.rbh["tie"].sum())          # 97 24
```

---

## 🧮 The method

1. **Search** each proteome against the other (A→B and B→A), keeping up to 50 hits per query at E ≤ 10⁻³.
2. **Merge HSPs** per protein pair: scores come from the best HSP; coverage is the union of all HSPs on each protein, divided by its length.
3. **Filter** pairs: E ≤ `--evalue`, identity ≥ `--min-identity`, coverage ≥ `--min-coverage` on **both** proteins (the coverage filter removes hits that share only one domain).
4. **Best hits**: for each query, the subject(s) with the highest bit score (within `--tie-tolerance` bits).
5. **RBH**: keep (*a*, *b*) when *b* ∈ best(*a*) and *a* ∈ best(*b*). Bit score is used rather than E-value because it does not depend on database size, so both directions are comparable.
6. **Groups** (3+ proteomes): every RBH pair is an edge between two proteins; ortholog groups are the connected components. `density` = edges present / edges possible, 1 meaning every member is the RBH of every other member.

### ✅ Validation

* **Chloroplasts:** 100 % precision and 100 % recall against GenBank gene names (independent of sequence similarity).
* **Mycoplasma:** 88.5 % precision / 97.8 % recall against product names, a lower bound explained above.
* **Search:** an integration test re-runs BLAST+ on the chloroplasts and checks that it finds the same protein pairs as the recorded hits. It runs in CI (BLAST+ installed from Ubuntu) and locally when BLAST+ is on the PATH; `ORTHOLOGFINDER_DOCKER_TEST=1` runs the same check through Docker.
* The other 26 tests use the recorded hits and small hand-made cases (HSP merging, ties, non-reciprocal hits, groups), so they need no search tool.

---

## 🗂️ Layout

```
03-orthologfinder/
├── src/orthologfinder/
│   ├── io.py          📥 FASTA / GenBank proteomes (+ .gz), header parsing
│   ├── search.py      🔍 BLAST+ native, BLAST+ in Docker, DIAMOND
│   ├── hits.py        🧹 tabular parsing, HSP merging, filters
│   ├── rbh.py         🔁 best hits, ties, RBH, protein status
│   ├── validate.py    ✅ gene / product / pair-list references
│   ├── groups.py      🕸️ RBH graph, ortholog groups, presence/absence
│   ├── plots.py       📈 figures
│   ├── report.py      📄 HTML / Markdown / JSON
│   ├── pipeline.py    🔗 rbh and groups workflows
│   └── cli.py         💻 command line
├── tests/             🧪 28 tests (1 needs BLAST+, 1 needs Docker)
├── data/              🌿 chloroplasts, 🦠 Mycoplasma, recorded hits (see data/SOURCES.md)
├── examples/          📊 generated reports
├── docs/img/          🖼️ figures for this README
└── scripts/           🛠️ download, re-record hits, summary card
```

```powershell
pytest 03-orthologfinder/tests -q     # 27 passed, 1 skipped (26 passed, 2 skipped if BLAST+ is not installed)
```

---

## ⚠️ Limitations

- 🧬 RBH finds **one-to-one** orthologs. When a gene was duplicated after the species split (in-paralogs), only one copy gets a partner; the others appear as *best hit not reciprocal*. Tools that model gene families (OrthoFinder, OMA, eggNOG) handle this better.
- 🔀 Gene fusions and fissions, and proteins sharing only one domain, are filtered out by the coverage rule.
- 🔍 BLAST similarity is not phylogeny: a fast-evolving ortholog can lose its best hit to a slower paralog. Check doubtful pairs with a tree (tool 02).
- 🕸️ Groups are connected components: one wrong RBH edge can join two families. Look at `density` before trusting a large group.
- 📛 Product-name validation underestimates precision when the two annotations come from different pipelines.

---

## 🔭 Roadmap

- [x] **01 · GenoQC**: genome QC, GC and composition
- [x] **02 · PhyloCompare**: Robinson–Foulds distance and topology comparison
- [x] **03 · OrthologFinder**: orthologs via BLAST and Reciprocal Best Hit
- [x] **04 · EvoRate**: dN/dS and selection patterns
- [ ] **05 · VariantScope**: VCF, SNPs and indels
- [ ] **06 · GeneNetwork**: gene networks and hub genes
- [ ] **07 · PromoterScan**: CpG islands and TF motifs
- [ ] **08 · ProteinStability**: GRAVY, pI and instability index
- [ ] **09 · BioDataForge**: data integration and standardization
- [ ] **10 · BioAutoReport**: automated scientific reports

<div align="center">

### 🔗 Tool 03 shipped · ⬅️ [back to the toolbox](../README.md)

</div>
