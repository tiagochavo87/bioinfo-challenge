<div align="center">

# 🔬 bioinfo-challenge

**A genomics toolbox in Python, from raw sequence to finished report.**

[![tests](https://github.com/tiagochavo87/bioinfo-challenge/actions/workflows/tests.yml/badge.svg)](https://github.com/tiagochavo87/bioinfo-challenge/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-lightgrey)](LICENSE)
![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Tools shipped](https://img.shields.io/badge/tools%20shipped-10%20of%2010-2a9d8f)

</div>

> 💡 Each folder here starts from a concrete question a biologist would ask about their data,
> and ends with a command-line tool, a test suite and a worked example on public sequences.
> The whole set was written in a two-week sprint, and the last tool checks the other nine.

## 🧭 Toolbox map

The ten tools follow the path of a typical analysis, from checking a sequence to explaining it.

#### 🧱 Sequence & assembly
- 🧪 **[GenoQC](01-genoqc/)** · `01` · ✅ *v0.1.1*: base composition, GC skew, N50, contamination hints and an HTML QC report.

#### 🌿 Evolution & comparison
- 🌳 **[PhyloCompare](02-phylocompare/)** · `02` · ✅ *v0.1.1*: Robinson–Foulds distances, conflicting vs unresolved splits, tanglegrams, tree space and consensus.
- 🔗 **[OrthologFinder](03-orthologfinder/)** · `03` · ✅ *v0.1.1*: Reciprocal Best Hits with BLAST+ (native or Docker) or DIAMOND, filters, gene-order plots, validation and ortholog groups.
- ⚖️ **[EvoRate](04-evorate/)** · `04` · ✅ *v0.1.1*: dN/dS by Nei–Gojobori, Li–Wu–Luo and codon-model ML (matches PAML), likelihood-ratio tests, bootstrap and sliding windows.

#### 🧬 Variation & regulation
- 🔎 **[VariantScope](05-variantscope/)** · `05` · ✅ *v0.1.1*: VCF statistics in pure Python (matches bcftools stats), Ts/Tv by FILTER, 96-channel spectra, per-sample QC, F<sub>ST</sub>, π, Tajima's D and PCA; region fetch over HTTP via tabix.
- 🕸️ **[GeneNetwork](06-genenetwork/)** · `06` · ✅ *v0.1.1*: STRING, BioGRID or edge lists; exact betweenness and every other centrality (match igraph), hubs and bottlenecks, Louvain modules and module roles, robustness to hub removal, and gene-set tests (essential genes are central: AUC 0.93).
- 🎛️ **[PromoterScan](07-promoterscan/)** · `07` · ✅ *v0.1.1*: promoters cut around annotated TSSs, CpG islands (Gardiner-Garden & Frommer, Takai & Jones) from a gene to a whole genome, CpG promoter classes, JASPAR motif scanning with exact p-values (matches Biopython), enrichment over shuffles and preferred positions (TATA box at −26 bp in 19,094 human promoters).

#### 🧫 Proteins
- 💧 **[ProteinStability](08-proteinstability/)** · `08` · ✅ *v0.1.1*: the ExPASy ProtParam set for one protein or a whole proteome (identical MW, GRAVY, aliphatic index, extinction and formula), nine pKa sets, thermal-adaptation signatures across 16 proteomes from 8 to 100 °C (IVYWREL rises with growth temperature in 228 of 230 shared protein families; the instability index does not), and every index tested against 15,761 Meltome melting temperatures.

#### 🗃️ Data & reporting
- 🧹 **[BioDataForge](09-biodataforge/)** · `09` · ✅ *v0.1.1*: FASTA, GFF3, GTF, BED, genePred, GenBank, VCF and messy tables read into one model; contigs matched by sequence digest (MD5, GA4GH refget) rather than by name, every CDS translated on every candidate assembly, the build of a VCF detected from its REF alleles, normalisation identical to `bcftools norm` (310,472 records) and spreadsheet-mangled gene names caught. Finds that Ensembl EF2 shares chromosome names but not sequence with yeast R64 (15 % of genes translate), that hg19's chrM is not the rCRS, and that a GRCh37 VCF read as GRCh38 puts every APOL1 variant in CACNG2.
- 📝 **[BioAutoReport](10-bioautoreport/)** · `10` · ✅ *v0.1.0*: one report over every analysis of the toolbox (key numbers per run, data lineage by SHA-256, inputs hashed again, provenance gaps, version matrix, replay scripts for bash and PowerShell, methods text), every analysis run again and compared value by value, and rank-based statistics with FDR for any table. Finds that the 107 inputs on disk all still match their reports, that 28 of 31 repeatable analyses reproduce and the other 3 (EvoRate ML, one GeneNetwork AUC) move only after the 5th digit, that one chloroplast GenBank is stored four times under two names, and that 23 of 34 recorded commands would break in a shell.

## 📐 House rules

| | Rule | In practice |
|:-:|---|---|
| 🧾 | Public data only | Every example cites its public source (NCBI accession, 1000 Genomes release, STRING version, Swiss-Prot release, published study) and how to download it |
| ✅ | Tested before shipped | `pytest` runs on Python 3.10 and 3.12 for every push |
| 📦 | One environment | A single `requirements.txt`, `.venv` and Docker image serve all ten folders |
| 🔁 | Re-runnable | Reports record the input SHA-256, parameters and software versions; BioAutoReport checks them and runs every example again |

<details>
<summary>🧰 Libraries used across the toolbox</summary>

Biopython · pandas · NumPy · SciPy · matplotlib · seaborn · NetworkX · scikit-learn · pytest · DendroPy (test cross-validation only) · pysam and scikit-allel (VariantScope validation only) · python-igraph (GeneNetwork validation only) · pyJASPAR (exporting the JASPAR 2024 matrices only) · peptides (ProteinStability validation only) · samtools, bcftools, gffread and bedtools (BioDataForge validation only)

External tools: NCBI BLAST+ (native, in the toolbox Docker image or via `ncbi/blast`) · DIAMOND (optional)

</details>

---

## ⚙️ Setup

### 💻 Option A: VS Code with a local environment (.venv)

Requires Python 3.10+.

1. `File > Open Folder…` and open **this folder** (`bioinfo-challenge`), not the subfolder.
2. Accept the recommended extensions (Python, Pylance, Jupyter, Dev Containers).
3. `Terminal > Run Task… > 1. Create environment (.venv + dependencies)`.
4. `Ctrl+Shift+P > Python: Select Interpreter` and pick `.venv`.
5. Done:
   - **Tests**: *Testing* tab (flask icon) or `Terminal > Run Task… > GenoQC: tests`.
   - **Run/debug**: *Run and Debug* tab, configuration `GenoQC: A. thaliana chloroplast`
     (breakpoints work in `01-genoqc/src/genoqc/*.py`).
   - **Run on any FASTA**: open the file in the editor and use the
     `GenoQC: file open in editor` configuration. The report is written to `01-genoqc/results/<name>/`.

#### 🪟 From the terminal on Windows (PowerShell)

Open `Terminal > New Terminal` in VS Code (it starts in the `bioinfo-challenge` folder) and run:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1          # the prompt now shows (.venv)
pip install -r requirements.txt
pip install --no-deps -e 01-genoqc -e 02-phylocompare -e 03-orthologfinder -e 04-evorate -e 05-variantscope -e 06-genenetwork -e 07-promoterscan -e 08-proteinstability -e 09-biodataforge -e 10-bioautoreport

pytest 01-genoqc/tests -q             # should end with "34 passed"
pytest 02-phylocompare/tests -q       # should end with "45 passed"
pytest 03-orthologfinder/tests -q     # "26 passed, 2 skipped" (27 passed if BLAST+ is installed)
pytest 04-evorate/tests -q            # should end with "29 passed"
pytest 05-variantscope/tests -q       # should end with "49 passed"
pytest 06-genenetwork/tests -q        # should end with "44 passed"
pytest 07-promoterscan/tests -q       # should end with "59 passed"
pytest 08-proteinstability/tests -q   # should end with "46 passed"
pytest 09-biodataforge/tests -q       # should end with "60 passed"
pytest 10-bioautoreport/tests -q      # should end with "32 passed"
cd 01-genoqc
genoqc data\NC_000932.gb -o examples\arabidopsis_chloroplast
start examples\arabidopsis_chloroplast\genoqc_report.html   # opens the report in the browser
cd ..

cd 02-phylocompare
phylocompare compare data\pythonidae_ml.nex data\gene_trees\concatenated_nj.nwk -o results\ml_vs_nj --outgroup Candoia_aspera
start results\ml_vs_nj\phylocompare_report.html
cd ..

cd 03-orthologfinder
docker pull ncbi/blast                 # BLAST+ for the real search (Docker Desktop must be running)
orthologfinder rbh data\chloroplast\A_thaliana.gb data\chloroplast\N_tabacum.gb --backend docker -o results\chloroplast
start results\chloroplast\orthologfinder_report.html
cd ..

cd 04-evorate
evorate pairs data\chloroplast\A_thaliana.gb data\chloroplast\N_tabacum.gb --orthologs data\chloroplast\A_thaliana__N_tabacum.orthologs.tsv --threads 4 -o results\chloroplast
start results\chloroplast\evorate_report.html
cd ..

cd 05-variantscope
python scripts\fetch_1000g.py         # ~30 MB of chr22 from the 1000 Genomes mirror
variantscope stats data\large\phase3_chr22_36-38Mb.vcf.gz --panel data\1000g_phase3.panel -o results\phase3
start results\phase3\variantscope_report.html
cd ..

cd 06-genenetwork
genenetwork analyze data\9606.protein.links.v12.0.min700.txt.gz --info data\9606.protein.info.v12.0.names.txt.gz --aliases data\9606.protein.aliases.v12.0.genes.txt.gz --gene-set essential=data\CEGv2.txt --control non_essential=data\NEGv1.txt -o results\essential
start results\essential\genenetwork_report.html
cd ..

cd 07-promoterscan
promoterscan analyze data\hg38_refseq_promoters.fa.gz data\JASPAR2024_CORE_vertebrates_nr.jaspar --tf "TBP,NFYA,SP1,YY1,NRF1,ELK1,CREB1,ZNF143" -j 4 -o results\key_motifs
start results\key_motifs\promoterscan_report.html
cd ..

cd 08-proteinstability
proteinstability profile data\proteomes\human.fasta.gz -o results\human
start results\human\proteinstability_report.html
proteinstability tm data\meltome_tm.tsv.gz -o results\meltome
cd ..

cd 09-biodataforge
biodataforge variants data\human_chr22\phase3_chr22_APOL1_40kb.vcf.gz data\human_chr22\nygc30x_chr22_APOL1_40kb.sites.vcf.gz --fasta GRCh37=data\human_chr22\GRCh37_22_two_windows.fa --fasta GRCh38=data\human_chr22\GRCh38_chr22_two_windows.fa --genes GRCh37=data\human_chr22\Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz --genes GRCh38=data\human_chr22\UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz --allow-name-match -o results\apol1
start results\apol1\biodataforge_variants.html
biodataforge contigs (Get-ChildItem data\human_mt\*.fa).FullName -o results\chrM
cd ..

cd 10-bioautoreport
bioautoreport collect .. --exclude 10-bioautoreport -o results\toolbox
start results\toolbox\bioautoreport_collect.html
bioautoreport rerun .. --only 01-genoqc --only 04-evorate -o results\rerun   # runs analyses again (~1 min)
cd ..
```

If `Activate.ps1` is blocked ("execution of scripts is disabled"), run
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` once and try again.
Once `.venv` exists, you only need to activate it (`.\.venv\Scripts\Activate.ps1`) in each new terminal.

On Linux/macOS/WSL the equivalent is `make setup && make test`.

### 🐳 Option B: Docker

Useful if you don't want to install anything on your system, or on Windows without Python.

```bash
docker build -t bioinfo-challenge .
docker run --rm -v "$PWD":/workspace bioinfo-challenge pytest 01-genoqc/tests -q
docker run --rm -v "$PWD":/workspace -w /workspace/03-orthologfinder bioinfo-challenge \
    orthologfinder rbh data/chloroplast/A_thaliana.gb data/chloroplast/N_tabacum.gb -o results/chloroplast
docker run --rm -v "$PWD":/workspace -w /workspace/01-genoqc bioinfo-challenge \
    genoqc data/NC_000932.gb -o examples/arabidopsis_chloroplast
docker run --rm -it -v "$PWD":/workspace bioinfo-challenge     # interactive shell
```

In PowerShell replace `"$PWD"` with `"${PWD}"`. The same actions exist as `Docker: …` tasks
in VS Code. Because the folder is mounted with `-v`, the reports show up on your disk.

### 📦 Option C: VS Code inside the container (Dev Container)

With Docker and the *Dev Containers* extension installed: `Ctrl+Shift+P > Dev Containers: Reopen in Container`.
VS Code then runs inside the image above, with Python and dependencies ready. Tests and debugging
work the same way (interpreter `/usr/local/bin/python`; in the terminal, call `genoqc` and `pytest` directly).

## 🗂️ Repository layout

```
bioinfo-challenge/
├── requirements.txt     shared dependencies (Biopython, pandas, NumPy, SciPy, matplotlib, seaborn, NetworkX, scikit-learn, DendroPy, pytest)
├── Dockerfile           single image for every project (includes BLAST+)
├── Makefile             shortcuts: setup, test, genoqc-demo, phylocompare-demo, orthologfinder-demo, evorate-demo, variantscope-demo, genenetwork-demo, promoterscan-demo, proteinstability-demo, biodataforge-demo, bioautoreport-demo, docker-*
├── .github/workflows/   CI: runs the tests on every push
├── .vscode/             tasks, debugging, tests and recommended extensions
├── .devcontainer/       Dev Container configuration
├── 01-genoqc/           project 01 (own README, code, tests, data, examples)
├── 02-phylocompare/     project 02
├── 03-orthologfinder/   project 03
├── 04-evorate/          project 04
├── 05-variantscope/     project 05
├── 06-genenetwork/      project 06
├── 07-promoterscan/     project 07
├── 08-proteinstability/ project 08
├── 09-biodataforge/     project 09
└── 10-bioautoreport/    project 10
```

To add a new project: create `NN-name/` with `pyproject.toml` and `src/`, then add
`pip install --no-deps -e NN-name` to the setup task, the `Makefile`, the `Dockerfile` and the CI workflow.

---

<p align="center">📈 Progress: 🟪🟪🟪🟪🟪🟪🟪🟪🟪🟪 <b>10 / 10</b> · challenge complete</p>
