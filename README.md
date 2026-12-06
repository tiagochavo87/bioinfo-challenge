# Desafio: 10 projetos de bioinformática em 14 dias

Uma pasta, um ambiente, dez ferramentas. Cada projeto fica numa subpasta numerada,
e todos compartilham o mesmo `requirements.txt`, o mesmo `.venv` e a mesma imagem Docker.

| # | Projeto | Pasta | Status |
|---|---|---|---|
| 01 | GenoQC: QC de genoma, GC, composição | `01-genoqc/` | v0.1.0 ✔ |
| 02–10 | PhyloCompare, OrthologFinder, EvoRate, VariantScope, GeneNetwork, PromoterScan, ProteinStability, BioDataForge, BioAutoReport | `02-…` a `10-…` | a fazer |

## Opção A: VS Code com ambiente local (.venv)

Requer Python 3.10+ instalado.

1. `File > Open Folder…` e abra **esta pasta** (`bioinfo-challenge`), não a subpasta.
2. Aceite as extensões recomendadas (Python, Pylance, Jupyter, Dev Containers).
3. `Terminal > Run Task… > 1. Criar ambiente (.venv + dependências)`.
4. `Ctrl+Shift+P > Python: Select Interpreter` e escolha `.venv`.
5. Pronto:
   - **Testes**: aba *Testing* (ícone de frasco) ou `Terminal > Run Task… > GenoQC: testes`.
   - **Rodar/depurar**: aba *Run and Debug*, configuração `GenoQC: cloroplasto de A. thaliana`
     (aceita breakpoints em `01-genoqc/src/genoqc/*.py`).
   - **Rodar num FASTA qualquer**: abra o arquivo no editor e use a configuração
     `GenoQC: arquivo aberto no editor`. O relatório sai em `01-genoqc/results/<nome>/`.

### Pelo terminal no Windows (PowerShell)

Abra `Terminal > New Terminal` no VS Code (já abre na pasta `bioinfo-challenge`) e rode:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1          # o prompt passa a mostrar (.venv)
pip install -r requirements.txt
pip install --no-deps -e 01-genoqc

pytest 01-genoqc/tests -q             # deve terminar com "34 passed"
cd 01-genoqc
genoqc data\NC_000932.gb -o examples\arabidopsis_chloroplast
start examples\arabidopsis_chloroplast\genoqc_report.html   # abre o relatório no navegador
cd ..
```

Se o `Activate.ps1` for bloqueado ("execution of scripts is disabled"), rode uma vez
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` e tente de novo.
Quando já existir o `.venv`, basta ativá-lo (`.\.venv\Scripts\Activate.ps1`) ao abrir um terminal novo.

No Linux/macOS/WSL o equivalente é `make setup && make test`.

## Opção B: Docker

Útil para não instalar nada no sistema, ou no Windows sem Python.

```bash
docker build -t bioinfo-challenge .
docker run --rm -v "$PWD":/workspace bioinfo-challenge pytest 01-genoqc/tests -q
docker run --rm -v "$PWD":/workspace -w /workspace/01-genoqc bioinfo-challenge \
    genoqc data/NC_000932.gb -o examples/arabidopsis_chloroplast
docker run --rm -it -v "$PWD":/workspace bioinfo-challenge     # shell interativo
```

No PowerShell troque `"$PWD"` por `"${PWD}"`. As mesmas ações existem como tasks
`Docker: …` no VS Code. Como a pasta é montada com `-v`, os relatórios aparecem no seu disco.

## Opção C: VS Code dentro do contêiner (Dev Container)

Com Docker e a extensão *Dev Containers* instalados: `Ctrl+Shift+P > Dev Containers: Reopen in Container`.
O VS Code passa a rodar dentro da imagem acima, com Python e dependências prontos. Testes e debug
funcionam igual (interpretador `/usr/local/bin/python`; no terminal, chame `genoqc` e `pytest` direto).

## Estrutura

```
bioinfo-challenge/
├── requirements.txt     dependências comuns (Biopython, pandas, NumPy, SciPy, matplotlib, seaborn, NetworkX, scikit-learn, pytest)
├── Dockerfile           imagem única para todos os projetos
├── Makefile             atalhos: setup, test, genoqc-demo, docker-*
├── .vscode/             tasks, debug, testes e extensões recomendadas
├── .devcontainer/       configuração do Dev Container
└── 01-genoqc/           projeto 01 (README próprio, código, testes, dados, exemplos)
```

Para adicionar um projeto novo: crie `NN-nome/` com `pyproject.toml` e `src/`, e acrescente
`pip install --no-deps -e NN-nome` à task de setup, ao `Makefile` e ao `Dockerfile`.
