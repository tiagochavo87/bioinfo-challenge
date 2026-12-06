<div align="center">

# 🧬 Bioinformatics Challenge: 10 Tools · 14 Days

### 🐍 Turning biological questions into reproducible Python tools

📅 **14-day sprint, started December 2026** · 🏁 one tool at a time

[![tests](https://github.com/tiagochavo87/bioinfo-challenge/actions/workflows/tests.yml/badge.svg)](https://github.com/tiagochavo87/bioinfo-challenge/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-lightgrey)](LICENSE)
![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Progress](https://img.shields.io/badge/progress-1%20%2F%2010-5b3fa8)
![Docker](https://img.shields.io/badge/Docker-ready-2496ED?logo=docker&logoColor=white)

<img src=".github/social-preview.png" alt="bioinfo-challenge: 10 Python bioinformatics tools in 14 days" width="800">

</div>

---

## 🗺️ The roadmap

| # | | Tool | What it answers | Status |
|:-:|:-:|---|---|:-:|
| 01 | 🧪 | [**GenoQC**](01-genoqc/) | Is this genome assembly trustworthy? GC content, base composition, N50, GC skew and automated QC reports | ✅ v0.1.0 |
| 02 | 🌳 | **PhyloCompare** | How different are two trees? Robinson–Foulds distance and topology comparison | ⏳ |
| 03 | 🔗 | **OrthologFinder** | Which genes are shared across species? BLAST-based Reciprocal Best Hits | ⏳ |
| 04 | ⚖️ | **EvoRate** | Is a gene under selection? dN/dS estimation and selection signatures | ⏳ |
| 05 | 🔬 | **VariantScope** | What is in this VCF? SNP/indel classification and variant summaries | ⏳ |
| 06 | 🕸️ | **GeneNetwork** | Which genes hold the network together? Centrality and hub detection | ⏳ |
| 07 | 🎯 | **PromoterScan** | What regulates this gene? CpG islands and transcription factor motifs | ⏳ |
| 08 | 🧱 | **ProteinStability** | Will this protein behave? GRAVY, pI, instability and other physicochemical indices | ⏳ |
| 09 | 🛠️ | **BioDataForge** | Can these datasets talk to each other? Cleaning and harmonizing biological formats | ⏳ |
| 10 | 📊 | **BioAutoReport** | Can the analysis write itself up? Automated, reproducible scientific reports | ⏳ |

## 🎯 Goals

- 🐍 **10 working tools**, each installable, tested and usable from the command line
- 🧬 **Real data**: public genomes and datasets from NCBI and other open sources
- 🔁 **Reproducibility**: one shared environment, Docker image and CI on every push
- 📚 **Documentation**: every project has its own README with a biological case study
- 🧠 **Learning in public**: sharpening computational biology skills one question at a time

## 🧰 Tech stack

![Biopython](https://img.shields.io/badge/Biopython-5b3fa8)
![pandas](https://img.shields.io/badge/pandas-150458?logo=pandas&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-013243?logo=numpy&logoColor=white)
![SciPy](https://img.shields.io/badge/SciPy-8CAAE6?logo=scipy&logoColor=white)
![NetworkX](https://img.shields.io/badge/NetworkX-2a9d8f)
![scikit-learn](https://img.shields.io/badge/scikit--learn-F7931E?logo=scikitlearn&logoColor=white)
![matplotlib](https://img.shields.io/badge/matplotlib-11557c)
![pytest](https://img.shields.io/badge/pytest-0A9EDC?logo=pytest&logoColor=white)
![GitHub Actions](https://img.shields.io/badge/GitHub%20Actions-2088FF?logo=githubactions&logoColor=white)

---

# 🚀 Getting started

One folder, one environment, ten tools. Each project lives in its own numbered subfolder,
and they all share the same `requirements.txt`, the same `.venv` and the same Docker image.

## 💻 Option A: VS Code with a local environment (.venv)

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

### 🪟 From the terminal on Windows (PowerShell)

Open `Terminal > New Terminal` in VS Code (it starts in the `bioinfo-challenge` folder) and run:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1          # the prompt now shows (.venv)
pip install -r requirements.txt
pip install --no-deps -e 01-genoqc

pytest 01-genoqc/tests -q             # should end with "34 passed"
cd 01-genoqc
genoqc data\NC_000932.gb -o examples\arabidopsis_chloroplast
start examples\arabidopsis_chloroplast\genoqc_report.html   # opens the report in the browser
cd ..
```

If `Activate.ps1` is blocked ("execution of scripts is disabled"), run
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` once and try again.
Once `.venv` exists, you only need to activate it (`.\.venv\Scripts\Activate.ps1`) in each new terminal.

On Linux/macOS/WSL the equivalent is `make setup && make test`.

## 🐳 Option B: Docker

Useful if you don't want to install anything on your system, or on Windows without Python.

```bash
docker build -t bioinfo-challenge .
docker run --rm -v "$PWD":/workspace bioinfo-challenge pytest 01-genoqc/tests -q
docker run --rm -v "$PWD":/workspace -w /workspace/01-genoqc bioinfo-challenge \
    genoqc data/NC_000932.gb -o examples/arabidopsis_chloroplast
docker run --rm -it -v "$PWD":/workspace bioinfo-challenge     # interactive shell
```

In PowerShell replace `"$PWD"` with `"${PWD}"`. The same actions exist as `Docker: …` tasks
in VS Code. Because the folder is mounted with `-v`, the reports show up on your disk.

## 📦 Option C: VS Code inside the container (Dev Container)

With Docker and the *Dev Containers* extension installed: `Ctrl+Shift+P > Dev Containers: Reopen in Container`.
VS Code then runs inside the image above, with Python and dependencies ready. Tests and debugging
work the same way (interpreter `/usr/local/bin/python`; in the terminal, call `genoqc` and `pytest` directly).

## 🗂️ Layout

```
bioinfo-challenge/
├── requirements.txt     shared dependencies (Biopython, pandas, NumPy, SciPy, matplotlib, seaborn, NetworkX, scikit-learn, pytest)
├── Dockerfile           single image for every project
├── Makefile             shortcuts: setup, test, genoqc-demo, docker-*
├── .github/workflows/   CI: runs the tests on every push
├── .vscode/             tasks, debugging, tests and recommended extensions
├── .devcontainer/       Dev Container configuration
└── 01-genoqc/           project 01 (own README, code, tests, data, examples)
```

To add a new project: create `NN-name/` with `pyproject.toml` and `src/`, then add
`pip install --no-deps -e NN-name` to the setup task, the `Makefile`, the `Dockerfile` and the CI workflow.

---

<div align="center">

### 🧬 10 tools. 14 days. 1 done. Let's build something meaningful! 🚀

</div>
