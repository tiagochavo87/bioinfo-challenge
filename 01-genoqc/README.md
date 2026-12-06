<div align="center">

# 🧬 GenoQC
### Genome Quality Control: o primeiro passo de qualquer análise genômica

**Projeto 01 / 10 · Desafio "10 projetos de bioinformática em 14 dias"**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Biopython](https://img.shields.io/badge/Biopython-1.8x-5b3fa8)
![NumPy](https://img.shields.io/badge/NumPy-vetorizado-013243?logo=numpy&logoColor=white)
![pandas](https://img.shields.io/badge/pandas-2.x-150458?logo=pandas&logoColor=white)
![SciPy](https://img.shields.io/badge/SciPy-MAD%20robusto-8CAAE6?logo=scipy&logoColor=white)
![Tests](https://img.shields.io/badge/testes-34%20passando-2a9d8f)
![Docker](https://img.shields.io/badge/Docker-pronto-2496ED?logo=docker&logoColor=white)
![License](https://img.shields.io/badge/licença-MIT-lightgrey)

<img src="docs/img/genoqc_card.png" alt="Resumo do GenoQC no genoma de E. coli K-12" width="900">

</div>

---

## 🎯 O desafio

> **Pergunta biológica:** *este genoma está íntegro, e o que a composição dele revela sobre sua biologia?*

Antes de anotar genes, comparar espécies ou procurar variantes, é preciso saber se a sequência é confiável. O **GenoQC** recebe um genoma em FASTA ou GenBank e devolve, num único comando, um **relatório automático de qualidade e composição** em HTML, Markdown, JSON e TSV.

---

## ⚡ O que ele faz

| | Módulo | O que mede |
|:-:|---|---|
| 🧪 | **Composição** | A/C/G/T/N, GC%, AT%, GC skew e AT skew |
| 🔍 | **Qualidade** | % de N, gaps, bases IUPAC ambíguas, caracteres inválidos, soft-masking, homopolímeros |
| 🧩 | **Montagem** | nº de sequências, tamanhos, **N50/L50**, **N90/L90** |
| 📈 | **Janelas deslizantes** | GC% e GC skew ao longo do genoma, **skew cumulativo** |
| 🎯 | **Origem e término** | estimativa de *oriC* e *ter* pelo mínimo/máximo do skew cumulativo |
| 🚨 | **Regiões atípicas** | janelas com GC fora do padrão (z robusto, mediana/MAD) → ilhas genômicas, profagos, contaminação |
| 🔡 | **Dinucleotídeos** | abundância relativa ρ dos 16 pares, CpG obs/esp |
| ✅ | **Veredito** | regras **PASS / WARN / FAIL** configuráveis |
| 📄 | **Relatórios** | HTML autocontido, Markdown, JSON (com SHA-256 e parâmetros), TSV |

---

## 🦠 Estudo de caso: *Escherichia coli* K-12 MG1655

Genoma completo de referência, **NC_000913.3** (NCBI RefSeq), analisado com os parâmetros padrão (janela de 1 kb, passo de 500 bp).

### 📊 Números principais

| Métrica | Resultado | Leitura |
|---|---:|---|
| 📏 Tamanho | **4.641.652 bp** | cromossomo único, N50 = tamanho total |
| 🧬 GC | **50,79 %** | valor de referência da *E. coli* K-12 |
| ❓ N / ambíguos / inválidos | **0 / 0 / 0** | montagem completa, sem gaps |
| 🔁 Maior homopolímero | **10 (G)** | nada suspeito |
| 🔡 CpG obs/esp | **1,16** | sem depleção de CpG, como esperado em bactérias |
| 🎯 *oriC* estimado | **3.925.500** | oriC real ≈ 3,926 Mb |
| 🏁 *ter* estimado | **1.552.000** | dentro da região de término (sítio *dif* ≈ 1,59 Mb) |
| 🚨 Janelas de GC atípico | **227 / 9.282 (2,45 %)** | quase todas de **GC baixo** |
| ✅ **Veredito** | **PASS** | |

### 📈 GC skew: a "assinatura" da replicação

<img src="docs/img/ecoli_windows.png" alt="GC%, GC skew e skew cumulativo ao longo do genoma de E. coli" width="900">

O GC skew muda de sinal exatamente onde a replicação começa e termina. Na fita líder há excesso de G sobre C, então o skew cumulativo forma um **"V" invertido perfeito**:

- o **mínimo** marca a **origem de replicação (*oriC*)**, estimada em 3.925.500, a poucas centenas de bp da posição real;
- o **máximo** marca o **término (*ter*)**, em 1.552.000.

Resultado: **localizamos a origem de replicação de uma bactéria apenas pela composição de bases**, sem nenhuma anotação. 🎉

### 🚨 Regiões atípicas = DNA "estrangeiro"

As janelas com GC muito abaixo da média se concentram em blocos. Cruzando com as coordenadas dos profagos crípticos do MG1655 ([Wang et al., 2010, *Nat Commun*](https://pmc.ncbi.nlm.nih.gov/articles/PMC3105296)):

| Bloco detectado pelo GenoQC | Região conhecida | Coordenadas publicadas |
|---|---|---|
| 568–584 kb | 🦠 profago **DLP12** | 564.025–585.326 |
| 1.196–1.220 kb | 🦠 profago **e14** | 1.195.443–1.210.635 |
| 1.632–1.640 kb | 🦠 profago **Qin** | 1.630.310–1.650.767 |
| 2.455–2.483 kb | 🦠 profago **CPS-53** | 2.464.407–2.474.621 |
| 2.757–2.788 kb | 🦠 profago **CP4-57** | 2.753.979–2.776.008 |
| 2.103–2.109 kb | 🍬 cluster do antígeno O (*rfb/wb\**) | ≈ 2,1 Mb* |
| 3.792–3.804 kb | 🧱 cluster do LPS (*waa/rfa*) | ≈ 3,8 Mb* |

\* Coordenadas aproximadas, não conferidas em base curada; confira no [EcoCyc](https://ecocyc.org) antes de citar.

DNA adquirido por **transferência horizontal** (fagos, clusters de polissacarídeos de superfície) costuma ter GC mais baixo que o genoma hospedeiro. O GenoQC encontrou essas ilhas **sem saber nada sobre genes**. 🔬

<details>
<summary>📦 Mais figuras (composição, distribuição de GC, dinucleotídeos)</summary>

<img src="docs/img/ecoli_composition.png" width="420"> <img src="docs/img/ecoli_gc_hist.png" width="420">
<img src="docs/img/ecoli_dinucleotide_rho.png" width="360">

</details>

---

## 🧪 Outros genomas testados

| Genoma | Tamanho | GC | Status | Destaque |
|---|---:|---:|:-:|---|
| 🌱 Cloroplasto de *Arabidopsis thaliana* (NC_000932) | 154 kb | 36,29 % | ✅ PASS | picos de GC nas repetições invertidas (operons de rRNA) |
| 🦠 Plasmídeo pPCP1 de *Yersinia pestis* (NC_005816) | 9,6 kb | 45,26 % | ✅ PASS | |
| 🧫 *E. coli* K-12, primeiros 10 kb | 10 kb | 52,07 % | ✅ PASS | |
| 🧪 Rascunho de montagem **sintético** (9 contigs) | 154 kb | 36,41 % | ❌ FAIL | contig com 10 % de N (FAIL), bases IUPAC e contig curto (WARN) |

O rascunho sintético (`examples/demo_draft.fasta`) é um caso de teste gerado a partir do cloroplasto, não um dado biológico.

---

## 🚀 Como rodar (Windows / PowerShell)

Na pasta `bioinfo-challenge`, com o ambiente já criado (veja o README da raiz):

```powershell
.\.venv\Scripts\Activate.ps1

# 1) baixar o genoma completo de E. coli K-12 (4,6 Mb)
curl.exe -L "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000913.3&rettype=fasta&retmode=text" -o 01-genoqc\data\ecoli_k12.fasta

# 2) rodar o GenoQC (--circular: o cromossomo bacteriano é circular)
genoqc 01-genoqc\data\ecoli_k12.fasta -o resultados\ecoli_k12 --circular

# 3) abrir o relatório
start resultados\ecoli_k12\genoqc_report.html
```

🐧 Linux/macOS: os mesmos comandos, com `source .venv/bin/activate`, `curl` e `xdg-open`/`open`.
🐳 Docker: `docker run --rm -v "${PWD}:/workspace" -w /workspace/01-genoqc bioinfo-challenge genoqc data/NC_000932.gb -o examples/arabidopsis_chloroplast`

### ⚙️ Opções úteis

```
-w/--window 1000        tamanho da janela (bp)
-s/--step 500           passo da janela (bp)
--circular | --linear   topologia (padrão: GenBank declara; FASTA = linear)
--report html,md,json,tsv
--max-n-warn 1 --max-n-fail 5 --min-length 500 --gc-z 3.5 --max-homopolymer 20
--strict                sai com código 1 em WARN (para pipelines)
```

Códigos de saída: `0` PASS/WARN · `1` erro · `2` FAIL.

### 🐍 Como biblioteca

```python
from genoqc.pipeline import run_qc
res = run_qc("genoma.fasta", window=1000, step=500, circular=True)
print(res.status, res.assembly["gc_percent"], res.sequences[0].ori_ter)
```

---

## 🧮 Regras de QC

| Check | ⚠️ WARN | ❌ FAIL |
|---|---|---|
| Conteúdo de N | > 1 % | > 5 % |
| Bases IUPAC ambíguas | > 0 | |
| Caracteres inválidos | | > 0 |
| Comprimento | < 500 bp | |
| Maior homopolímero | > 20 | |
| Janelas de GC atípico | > 5 % das janelas | |

**GC atípico:** z robusto = 0,6745 · (x − mediana) / MAD, calculado sobre todas as janelas do arquivo. Um contig com GC diferente do resto (possível contaminação) se destaca. GC atípico nem sempre é defeito: profagos, ilhas genômicas e operons de rRNA também aparecem. O relatório mostra onde olhar, e a interpretação é biológica.

---

## 🗂️ Estrutura

```
01-genoqc/
├── src/genoqc/
│   ├── io.py         📥 leitura FASTA/GenBank (+ .gz)
│   ├── metrics.py    🧮 composição, skews, N50, janelas (O(n), NumPy)
│   ├── qc.py         ✅ regras PASS/WARN/FAIL, z robusto
│   ├── pipeline.py   🔗 orquestração, SHA-256, metadados
│   ├── plots.py      📈 figuras (matplotlib)
│   ├── report.py     📄 HTML / Markdown / JSON / TSV
│   └── cli.py        💻 linha de comando
├── tests/            🧪 34 testes (pytest)
├── data/             🧬 genomas de referência (NCBI RefSeq)
├── examples/         📊 relatórios gerados
├── docs/img/         🖼️ figuras deste README
└── scripts/          🛠️ download de dados e gerador do rascunho sintético
```

```powershell
pytest 01-genoqc/tests -q     # 34 passed
```

---

## ⚠️ Limitações

- 🧩 Não mede completude gênica (para isso: BUSCO/CheckM) nem qualidade de reads (FastQC). O foco é a sequência montada.
- 🎯 A estimativa de *oriC*/*ter* vale para cromossomos bacterianos circulares. Em plasmídeos, organelas e eucariotos é só descritiva.
- 💾 O genoma inteiro é carregado na memória: ótimo para procariotos e organelas; genomas de Gb exigem RAM proporcional.
- 🔁 Arquivos FASTA não informam topologia: use `--circular` em cromossomos bacterianos.

---

## 🔭 Próximos passos

- [x] **01 · GenoQC**: QC de genoma, GC e composição
- [ ] **02 · PhyloCompare**: distância de Robinson–Foulds e comparação de topologias
- [ ] **03 · OrthologFinder**: ortólogos por BLAST e Best Hit Recíproco
- [ ] **04 · EvoRate**: dN/dS e padrões de seleção
- [ ] **05 · VariantScope**: VCF, SNPs e indels
- [ ] **06 · GeneNetwork**: redes gênicas e genes centrais
- [ ] **07 · PromoterScan**: ilhas CpG e motivos de TF
- [ ] **08 · ProteinStability**: GRAVY, pI e índice de instabilidade
- [ ] **09 · BioDataForge**: integração e padronização de dados
- [ ] **10 · BioAutoReport**: relatórios científicos automatizados

<div align="center">

### 🧬 10 projetos. 14 dias. 1 concluído. Vamos construir algo significativo! 🚀

</div>
