# Challenge: 10 bioinformatics projects in 14 days

[![tests](https://github.com/tiagochavo87/bioinfo-challenge/actions/workflows/tests.yml/badge.svg)](https://github.com/tiagochavo87/bioinfo-challenge/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-lightgrey)](LICENSE)
![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)

One folder, one environment, ten tools. Each project lives in its own numbered subfolder,
and they all share the same `requirements.txt`, the same `.venv` and the same Docker image.

| # | Project | Folder | Status |
|---|---|---|---|
| 01 | GenoQC: genome QC, GC content, composition | [`01-genoqc/`](01-genoqc/) | v0.1.0 ✔ |
| 02–10 | PhyloCompare, OrthologFinder, EvoRate, VariantScope, GeneNetwork, PromoterScan, ProteinStability, BioDataForge, BioAutoReport | `02-…` to `10-…` | to do |

## Option A: VS Code with a local environment (.venv)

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

### From the terminal on Windows (PowerShell)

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

## Option B: Docker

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

## Option C: VS Code inside the container (Dev Container)

With Docker and the *Dev Containers* extension installed: `Ctrl+Shift+P > Dev Containers: Reopen in Container`.
VS Code then runs inside the image above, with Python and dependencies ready. Tests and debugging
work the same way (interpreter `/usr/local/bin/python`; in the terminal, call `genoqc` and `pytest` directly).

## Layout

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
