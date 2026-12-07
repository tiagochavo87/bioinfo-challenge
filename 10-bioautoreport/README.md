<div align="center">

# 📝 BioAutoReport
### Nine tools, 38 analyses: which results still hold, and can they be repeated?

**Tool 10 of the [bioinfo-challenge](../README.md) genomics toolbox**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Inputs](https://img.shields.io/badge/reads-JSON%20reports%20of%20tools%2001--09%20%C2%B7%20any%20TSV%2FCSV-5b3fa8)
![Reruns](https://img.shields.io/badge/reruns-compared%20value%20by%20value-2a9d8f)
![Tests](https://img.shields.io/badge/tests-32-2a9d8f)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

<img src="docs/img/bioautoreport_card.png" alt="BioAutoReport summary" width="900">

</div>

---

## 🎯 The challenge

> **Question:** *nine tools have written 38 reports on public data. Which results are still about the files on disk? Which inputs feed which analyses? What does each report record about how it was made, and what is missing? If every command is run again today, does the same answer come out?*

A finished analysis is a pile of outputs: HTML for people, JSON and TSV for machines, figures, and somewhere a command line. A methods section is usually written from memory, weeks later. **BioAutoReport** writes it from the outputs themselves. It reads the provenance block that every tool of the toolbox stores (command, input SHA-256, parameters, versions, date), hashes the inputs again, joins analyses that share data by content rather than by file name, lists what each report fails to record, writes replay scripts and a methods text, and with `--rerun` runs every command again and compares the new JSON with the committed one, value by value. A third command turns any table into a statistics report.

---

## ⚡ What it does

| | Command | What it gives you |
|:-:|---|---|
| 🗂️ | **`collect`** | finds every report JSON of tools 01-09 under one or more folders; one card per analysis with its key numbers and a one-line reading; data lineage by SHA-256 (copies of the same bytes under other names are one dataset); every input hashed again (*match*, *changed*, *missing*); a provenance checklist per run (command, hashed inputs, parameters, tool and library versions, date, shell-safe command, unhashed inputs); a version matrix against the current environment; `replay.sh` and `replay.ps1`; `methods.md`. `--rerun` adds the rerun section below |
| 🔁 | **`rerun`** | runs each recorded command again on the same inputs in a temporary folder and compares the JSON leaf by leaf (identical, within `--rtol`, numbers drift, text or structure different) and the output tables byte by byte; skips runs whose inputs are not on disk and says why |
| 📊 | **`table`** | for any TSV/CSV: column profile (kind, missing, robust outliers), distributions, Spearman matrix with Benjamini-Hochberg q-values and near-duplicate columns, `--group` comparisons (Kruskal-Wallis or Mann-Whitney with ε² or AUC) and `--target` correlations, each with figures |
| 🧾 | **Output** | self-contained HTML (key findings first, contents bar, sortable and filterable tables, embedded figures, links to the original reports), Markdown, JSON and TSV; the report's own command, input SHA-256 and versions |

How the provenance blocks are read: the nine tools spell the same things differently (`meta.software`, `meta.versions`, `meta.tool = "orthologfinder 0.1.0"`, `genoqc_version`; inputs as `{path, sha256}`, `{name, file, sha256}`, `panel` + `panel_sha256`, or parallel lists). BioAutoReport normalises all of them; a file named only by its base name is found through the command line or under `data/`. Tools 0.1.0 recorded their command as `" ".join(argv)`, which loses the quotes, so for those reports `--name`/`--labels` values are glued back together before anything is re-run or re-quoted. From 0.1.1 every tool records `shlex.join(argv)` (GenoQC now records its command and library versions too, GeneNetwork hashes `--info`/`--aliases`, VariantScope hashes `--reference`), and BioAutoReport splits those commands exactly with `shlex.split`.

---

## 🧬 Case studies

### 1️⃣ The whole toolbox in one page

**Data:** the 38 committed example reports of tools 01-09 and their inputs. Report: [`examples/toolbox`](examples/toolbox/bioautoreport_collect.md) (open the `.html` locally).

```bash
bioautoreport collect .. --exclude 10-bioautoreport --rerun -o examples/toolbox
```

**Data lineage.** 72 distinct input files are named in the reports. Three cross tools: the *Arabidopsis thaliana* chloroplast GenBank record (NC_000932, `a8b5d823…`) is stored **four times under two names** (`NC_000932.gb` in GenoQC and BioDataForge, `A_thaliana.gb` in OrthologFinder and EvoRate) and read by five analyses of four tools; the 1000 Genomes sample panel feeds VariantScope and BioDataForge; the tobacco chloroplast feeds OrthologFinder and EvoRate. Identity is by SHA-256, so the four copies are recognised as one dataset and no name points to two contents.

<img src="docs/img/lineage.png" width="820">

**Input integrity.** Every input on disk (107 of 118) still matches the SHA-256 recorded in its report. The other 11 are large downloads kept out of git (hg38 chromosomes, 1000 Genomes VCFs, three yeast assemblies); 7 analyses cannot be repeated until the tool's fetch script brings them back.

<img src="docs/img/inputs.png" width="700">

**What the reports record.** 22 of 38 runs record everything a rerun needs. The gaps are systematic, one per tool:

<img src="docs/img/provenance.png" width="820">

| gap | tools | consequence |
|---|---|---|
| no command line, no library versions | GenoQC (4 runs) | the command is rebuilt from the recorded input and parameters (it reproduces bit for bit) |
| no date | OrthologFinder, EvoRate, VariantScope, GeneNetwork | which run is newer is unknown |
| inputs read without a hash | GeneNetwork (`--info`, `--aliases` of STRING), VariantScope (`--reference` FASTA) | a changed copy would go unnoticed |
| no `parameters` block | VariantScope | options live only in the command line |
| commands that a shell would split | 23 of 34 recorded commands | `--name six human core promoters` or `--labels functional (score >= 700),…` were stored without quotes; in bash the parentheses are a syntax error. `replay.sh` and `replay.ps1` quote them. These example reports were written by the 0.1.0 tools; from 0.1.1 the tools record quoted commands |

**Software.** The reports were made in two environments: numpy 2.5.3 with pandas 3.0.5 (PhyloCompare, EvoRate, PromoterScan, ProteinStability) and numpy 2.5.5 with pandas 3.1.2 (the others).

<img src="docs/img/versions.png" width="760">

### 2️⃣ Do the analyses reproduce?

`--rerun` ran every command whose inputs are on disk again, in this environment, and compared the outputs with the committed ones.

<img src="docs/img/rerun.png" width="900">

| result | runs | which |
|---|---:|---|
| bit-for-bit identical JSON | **26** | every GenoQC, PhyloCompare, OrthologFinder, ProteinStability and BioDataForge example, both PromoterScan motif scans (19,094 promoters × 879 motifs in 8.5 min) and GeneNetwork's functional-vs-physical comparison |
| within relative tolerance 1e-6 | 2 | GeneNetwork on all STRING links and the TP53 neighbourhood: p-values like 1e-216 and centralities that differ in the last bits |
| numbers drift (> 1e-6, no label changes) | 3 | EvoRate abalone lysin and chloroplast (maximum-likelihood ω, κ, dN: up to 7e-5 relative), GeneNetwork physical network (one AUC, 1.5e-6) |
| skipped: input not on disk | 7 | VariantScope (3), PromoterScan CpG islands (2), BioDataForge yeast assemblies (2) |

**28 of 31** repeatable analyses give the committed result; 8,233 JSON values were compared. Where numbers drift, every category stays the same: all 79 chloroplast genes keep their selection call (76 purifying, 3 not significant) and the abalone pairs keep 12 with positive selection. EvoRate's ML estimates are deterministic in this environment (two reruns, with 1 and 4 threads, give identical files), so the drift most likely comes from the environment change between the committed run (numpy 2.5.3, pandas 3.0.5) and this one (numpy 2.5.5, pandas 3.1.2), not from randomness in the code; the report records both so the question can be asked at all.

### 3️⃣ Statistics for any table

**2,504 genomes, five continental groups.** [`examples/1000g_samples`](examples/1000g_samples/bioautoreport_table.md) reads VariantScope's per-sample table (chr22, 36-38 Mb, 1000 Genomes phase 3) with `--group group`. 10 of 11 per-sample counts differ between groups (Kruskal-Wallis, q < 0.05); heterozygous sites per genome have a median of **2,797 in African genomes and 1,626 in East Asian genomes** (ε² = 0.60), the pattern expected from the larger effective population size of African populations and the bottleneck of the out-of-Africa migration. The report flags 10 near-duplicate column pairs (`hom_ref` and `nonref_sites` measure the same thing) and that `F_inbreeding` does not differ (q = 0.07).

<img src="docs/img/1000g_groups.png" width="900">

**dN/dS of 79 chloroplast genes by function.** [`examples/chloroplast_omega`](examples/chloroplast_omega/bioautoreport_table.md) reads EvoRate's per-gene table (*A. thaliana* vs tobacco) with `--group category --target omega`. ω differs between functional classes (ε² = 0.41, q = 8.5e-05): photosystem II genes are the most constrained (median ω 0.021), genes of unknown function such as *ycf1* and *ycf2* the least (0.31). **dN differs between classes (q = 5.1e-05), dS does not (q = 0.53)**: the classes share a mutation rate and differ in how many amino-acid changes selection lets through. ω falls with protein identity (ρ = −0.77) and is not explained by gene length (q = 0.051). The table also shows one gene whose transition/transversion ratio κ hit the optimiser's upper bound (1,000).

<img src="docs/img/chloroplast_omega_groups.png" width="900">

---

## 🚀 Usage

```bash
pip install -e .                       # from this folder (or the toolbox setup, which installs every tool)

# one report over every example of tools 01-09 (seconds)
bioautoreport collect .. --exclude 10-bioautoreport -o results/toolbox
# ... and run every analysis again (about 20 minutes on 4 cores; GeneNetwork and PromoterScan take most)
bioautoreport collect .. --exclude 10-bioautoreport --rerun -o results/toolbox
# only some runs
bioautoreport rerun .. --only 01-genoqc --only 04-evorate -o results/rerun
# any table
bioautoreport table ../05-variantscope/examples/phase3_superpopulations/samples.tsv --group group -o results/samples
bioautoreport table my_results.csv --target tm --exclude id,name -o results/tm
```

| option | |
|---|---|
| `collect ROOTS…` | folders searched recursively (or single JSON files); `--exclude TEXT` skips paths; `--rerun`, `--only TEXT`, `--timeout S`, `--rtol X` |
| `rerun ROOTS…` | `--only TEXT` (repeatable), `--keep DIR` keeps the new outputs, `--timeout` per run [900 s], `--rtol` [1e-6] |
| `table FILE` | `--group COL`, `--target COL`, `--columns a,b`, `--exclude a,b`, `--sep`, `--alpha` [0.05] |
| all | `--name TITLE`, `--no-plots`, `-o DIR` |

A rerun calls `python -m <tool>` with the recorded arguments in the tool's folder, so the tools must be installed in the same environment (the toolbox setup does that). The tables in the output folder (`runs.tsv`, `inputs.tsv`, `lineage.tsv`, `provenance.tsv`, `versions.tsv`, `rerun.tsv`; `profile.tsv`, `correlations.tsv`, `group_tests.tsv`, `target_correlations.tsv`) hold everything the HTML shows.

## 🧪 Tests

```bash
pytest -q        # 32 tests
```

Command-line parsing and quoting for bash and PowerShell; every provenance layout of tools 01-09; hash checks (match, changed, missing) and lineage on a miniature toolbox; the JSON comparison (identical, tolerance, drift, labels, structure, NaN); Benjamini-Hochberg against SciPy, Mann-Whitney and Kruskal-Wallis effect sizes against SciPy; a real GenoQC example re-run bit for bit; the committed reports of tools 01-09 (every tool found, no input changed, the shared chloroplast); a non-UTF-8 locale.

## ⚠️ Limits

- `collect` knows the nine tools of this toolbox; other JSON is ignored. `table` works on any table.
- A rerun proves that the same code and data give the same numbers here; it does not check that the analysis is right. Floating-point drift below `--rtol` counts as reproduced; above it the values are listed so you can judge.
- Rank-based tests on a table are associations between columns, not causes, and rows are assumed independent (true for genomes or genes, not for repeated measures).

## 📚 Data

Nothing new is downloaded: the inputs are the outputs of tools 01-09 and their public data, cited in each tool's README and `data/SOURCES.md` (NCBI RefSeq, 1000 Genomes, STRING v12, JASPAR 2024, UniProt/Swiss-Prot, Meltome, published phylogenies).
