<div align="center">

# 🧬 GenoQC
### Genome Quality Control: the first step of any genomic analysis

**Project 01 / 10 · "10 bioinformatics projects in 14 days" challenge**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Biopython](https://img.shields.io/badge/Biopython-1.8x-5b3fa8)
![NumPy](https://img.shields.io/badge/NumPy-vectorized-013243?logo=numpy&logoColor=white)
![pandas](https://img.shields.io/badge/pandas-2.x-150458?logo=pandas&logoColor=white)
![SciPy](https://img.shields.io/badge/SciPy-robust%20MAD-8CAAE6?logo=scipy&logoColor=white)
![Tests](https://img.shields.io/badge/tests-34%20passing-2a9d8f)
![Docker](https://img.shields.io/badge/Docker-ready-2496ED?logo=docker&logoColor=white)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

<img src="docs/img/genoqc_card.png" alt="GenoQC summary for the E. coli K-12 genome" width="900">

</div>

---

## 🎯 The challenge

> **Biological question:** *is this genome intact, and what does its composition reveal about its biology?*

Before annotating genes, comparing species or calling variants, you need to know whether the sequence can be trusted. **GenoQC** takes a genome in FASTA or GenBank format and, with a single command, returns an **automated quality and composition report** in HTML, Markdown, JSON and TSV.

---

## ⚡ What it does

| | Module | What it measures |
|:-:|---|---|
| 🧪 | **Composition** | A/C/G/T/N, GC%, AT%, GC skew and AT skew |
| 🔍 | **Quality** | % N, gaps, IUPAC ambiguous bases, invalid characters, soft-masking, homopolymers |
| 🧩 | **Assembly** | number of sequences, lengths, **N50/L50**, **N90/L90** |
| 📈 | **Sliding windows** | GC% and GC skew along the genome, **cumulative skew** |
| 🎯 | **Origin and terminus** | *oriC* and *ter* estimated from the min/max of the cumulative skew |
| 🚨 | **Atypical regions** | windows with unusual GC (robust z, median/MAD) → genomic islands, prophages, contamination |
| 🔡 | **Dinucleotides** | relative abundance ρ of all 16 pairs, CpG obs/exp |
| ✅ | **Verdict** | configurable **PASS / WARN / FAIL** rules |
| 📄 | **Reports** | self-contained HTML, Markdown, JSON (with SHA-256 and parameters), TSV |

---

## 🦠 Case study: *Escherichia coli* K-12 MG1655

Complete reference genome, **NC_000913.3** (NCBI RefSeq), analyzed with default parameters (1 kb window, 500 bp step).

### 📊 Key numbers

| Metric | Result | Interpretation |
|---|---:|---|
| 📏 Size | **4,641,652 bp** | single chromosome, N50 = total length |
| 🧬 GC | **50.79 %** | reference value for *E. coli* K-12 |
| ❓ N / ambiguous / invalid | **0 / 0 / 0** | complete assembly, no gaps |
| 🔁 Longest homopolymer | **10 (G)** | nothing suspicious |
| 🔡 CpG obs/exp | **1.16** | no CpG depletion, as expected in bacteria |
| 🎯 Estimated *oriC* | **3,925,500** | actual oriC ≈ 3.926 Mb |
| 🏁 Estimated *ter* | **1,552,000** | inside the terminus region (*dif* site ≈ 1.59 Mb) |
| 🚨 GC-outlier windows | **227 / 9,282 (2.45 %)** | almost all **low GC** |
| ✅ **Verdict** | **PASS** | |

### 📈 GC skew: the replication "signature"

<img src="docs/img/ecoli_windows.png" alt="GC%, GC skew and cumulative skew along the E. coli genome" width="900">

GC skew changes sign exactly where replication starts and ends. The leading strand carries an excess of G over C, so the cumulative skew forms a **perfect inverted "V"**:

- the **minimum** marks the **origin of replication (*oriC*)**, estimated at 3,925,500, a few hundred bp from the actual position;
- the **maximum** marks the **terminus (*ter*)**, at 1,552,000.

Result: **we located a bacterium's origin of replication from base composition alone**, without any annotation. 🎉

### 🚨 Atypical regions = "foreign" DNA

Windows with GC well below average cluster into blocks. Cross-referencing them with the coordinates of MG1655's cryptic prophages ([Wang et al., 2010, *Nat Commun*](https://pmc.ncbi.nlm.nih.gov/articles/PMC3105296)):

| Block detected by GenoQC | Known region | Published coordinates |
|---|---|---|
| 568–584 kb | 🦠 prophage **DLP12** | 564,025–585,326 |
| 1,196–1,220 kb | 🦠 prophage **e14** | 1,195,443–1,210,635 |
| 1,632–1,640 kb | 🦠 prophage **Qin** | 1,630,310–1,650,767 |
| 2,455–2,483 kb | 🦠 prophage **CPS-53** | 2,464,407–2,474,621 |
| 2,757–2,788 kb | 🦠 prophage **CP4-57** | 2,753,979–2,776,008 |
| 2,103–2,109 kb | 🍬 O-antigen cluster (*rfb/wb\**) | ≈ 2.1 Mb* |
| 3,792–3,804 kb | 🧱 LPS core cluster (*waa/rfa*) | ≈ 3.8 Mb* |

\* Approximate coordinates, not checked against a curated database; verify in [EcoCyc](https://ecocyc.org) before citing.

DNA acquired by **horizontal gene transfer** (phages, surface polysaccharide clusters) tends to have lower GC than the host genome. GenoQC found these islands **without knowing anything about genes**. 🔬

<details>
<summary>📦 More figures (composition, GC distribution, dinucleotides)</summary>

<img src="docs/img/ecoli_composition.png" width="420"> <img src="docs/img/ecoli_gc_hist.png" width="420">
<img src="docs/img/ecoli_dinucleotide_rho.png" width="360">

</details>

---

## 🧪 Other genomes tested

| Genome | Size | GC | Status | Highlight |
|---|---:|---:|:-:|---|
| 🌱 *Arabidopsis thaliana* chloroplast (NC_000932) | 154 kb | 36.29 % | ✅ PASS | GC peaks in the inverted repeats (rRNA operons) |
| 🦠 *Yersinia pestis* plasmid pPCP1 (NC_005816) | 9.6 kb | 45.26 % | ✅ PASS | |
| 🧫 *E. coli* K-12, first 10 kb | 10 kb | 52.07 % | ✅ PASS | |
| 🧪 **Synthetic** draft assembly (9 contigs) | 154 kb | 36.41 % | ❌ FAIL | contig with 10 % N (FAIL), IUPAC bases and a short contig (WARN) |

The synthetic draft (`examples/demo_draft.fasta`) is a test case derived from the chloroplast, not biological data.

---

## 🚀 How to run (Windows / PowerShell)

From the `bioinfo-challenge` folder, with the environment already created (see the root README):

```powershell
.\.venv\Scripts\Activate.ps1

# 1) download the complete E. coli K-12 genome (4.6 Mb)
curl.exe -L "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000913.3&rettype=fasta&retmode=text" -o 01-genoqc\data\ecoli_k12.fasta

# 2) run GenoQC (--circular: the bacterial chromosome is circular)
genoqc 01-genoqc\data\ecoli_k12.fasta -o results\ecoli_k12 --circular

# 3) open the report
start results\ecoli_k12\genoqc_report.html
```

🐧 Linux/macOS: same commands, with `source .venv/bin/activate`, `curl` and `xdg-open`/`open`.
🐳 Docker: `docker run --rm -v "${PWD}:/workspace" -w /workspace/01-genoqc bioinfo-challenge genoqc data/NC_000932.gb -o examples/arabidopsis_chloroplast`

### ⚙️ Useful options

```
-w/--window 1000        window size (bp)
-s/--step 500           window step (bp)
--circular | --linear   topology (default: as declared in GenBank; FASTA = linear)
--report html,md,json,tsv
--max-n-warn 1 --max-n-fail 5 --min-length 500 --gc-z 3.5 --max-homopolymer 20
--strict                exit with code 1 on WARN (for pipelines)
```

Exit codes: `0` PASS/WARN · `1` error · `2` FAIL.

### 🐍 As a library

```python
from genoqc.pipeline import run_qc
res = run_qc("genome.fasta", window=1000, step=500, circular=True)
print(res.status, res.assembly["gc_percent"], res.sequences[0].ori_ter)
```

---

## 🧮 QC rules

| Check | ⚠️ WARN | ❌ FAIL |
|---|---|---|
| N content | > 1 % | > 5 % |
| IUPAC ambiguous bases | > 0 | |
| Invalid characters | | > 0 |
| Sequence length | < 500 bp | |
| Longest homopolymer | > 20 | |
| GC-outlier windows | > 5 % of windows | |

**Atypical GC:** robust z = 0.6745 · (x − median) / MAD, computed over all windows in the file, so a contig whose GC differs from the rest (possible contamination) stands out. Atypical GC is not always a defect: prophages, genomic islands and rRNA operons show up too. The report tells you where to look; the interpretation is biological.

---

## 🗂️ Layout

```
01-genoqc/
├── src/genoqc/
│   ├── io.py         📥 FASTA/GenBank reading (+ .gz)
│   ├── metrics.py    🧮 composition, skews, N50, windows (O(n), NumPy)
│   ├── qc.py         ✅ PASS/WARN/FAIL rules, robust z
│   ├── pipeline.py   🔗 orchestration, SHA-256, metadata
│   ├── plots.py      📈 figures (matplotlib)
│   ├── report.py     📄 HTML / Markdown / JSON / TSV
│   └── cli.py        💻 command line
├── tests/            🧪 34 tests (pytest)
├── data/             🧬 reference genomes (NCBI RefSeq)
├── examples/         📊 generated reports
├── docs/img/         🖼️ figures for this README
└── scripts/          🛠️ data download and synthetic draft generator
```

```powershell
pytest 01-genoqc/tests -q     # 34 passed
```

---

## ⚠️ Limitations

- 🧩 Does not measure gene completeness (use BUSCO/CheckM) or read quality (FastQC). The focus is the assembled sequence.
- 🎯 The *oriC*/*ter* estimate applies to circular bacterial chromosomes. For plasmids, organelles and eukaryotes it is descriptive only.
- 💾 The whole genome is loaded into memory: fine for prokaryotes and organelles; Gb-scale genomes need proportional RAM.
- 🔁 FASTA files carry no topology: use `--circular` for bacterial chromosomes.

---

## 🔭 Roadmap

- [x] **01 · GenoQC**: genome QC, GC and composition
- [ ] **02 · PhyloCompare**: Robinson–Foulds distance and topology comparison
- [ ] **03 · OrthologFinder**: orthologs via BLAST and Reciprocal Best Hit
- [ ] **04 · EvoRate**: dN/dS and selection patterns
- [ ] **05 · VariantScope**: VCF, SNPs and indels
- [ ] **06 · GeneNetwork**: gene networks and hub genes
- [ ] **07 · PromoterScan**: CpG islands and TF motifs
- [ ] **08 · ProteinStability**: GRAVY, pI and instability index
- [ ] **09 · BioDataForge**: data integration and standardization
- [ ] **10 · BioAutoReport**: automated scientific reports

<div align="center">

### 🧬 10 projects. 14 days. 1 done. Let's build something meaningful! 🚀

</div>
