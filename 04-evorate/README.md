<div align="center">

# ⚖️ EvoRate
### Has this gene been kept the same, left alone, or pushed to change?

**Tool 04 of the [bioinfo-challenge](../README.md) genomics toolbox**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Methods](https://img.shields.io/badge/methods-NG86%20%C2%B7%20LWL85%20%C2%B7%20ML%20(GY94)-0f766e)
![PAML](https://img.shields.io/badge/matches%20PAML-%E2%89%A4%200.0001-008a17)
![SciPy](https://img.shields.io/badge/SciPy-likelihood%20%2B%20LRT-8caae6?logo=scipy&logoColor=white)
![No external tools](https://img.shields.io/badge/external%20tools-none-6b7280)
![Tests](https://img.shields.io/badge/tests-29-2a9d8f)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

<img src="docs/img/evorate_card.png" alt="EvoRate summary for the chloroplast and abalone lysin examples" width="900">

</div>

---

## 🎯 The challenge

> **Biological question:** *has natural selection removed, tolerated or favoured the amino-acid changes in this gene?*

A protein-coding gene can change in two ways. A **synonymous** change alters the DNA but not the protein, so it is close to invisible to selection and accumulates at about the mutation rate. A **nonsynonymous** change alters the protein. Comparing the two rates, each per site that could host it, gives **ω = dN/dS**:

| ω | What it means | Typical example |
|:-:|---|---|
| ≪ 1 | 🛡️ **purifying selection**: most amino-acid changes were harmful and removed | photosynthesis core proteins |
| ≈ 1 | 🌫️ **neutral**: the protein sequence hardly matters | pseudogenes |
| > 1 | 🚀 **positive selection**: amino-acid changes were favoured | arms races (immunity, fertilization proteins) |

**EvoRate** estimates dN, dS and ω for pairs of coding sequences with three classical methods, tests ω = 1 with a likelihood-ratio test, adds codon-bootstrap intervals and false-discovery-rate control, and maps ω along the gene with sliding windows. It plugs directly into the ortholog pairs of tool 03.

---

## ⚡ What it does

| | Module | What it gives you |
|:-:|---|---|
| 📥 | **Input** | two annotated **GenBank** genomes (+ an ortholog table from OrthologFinder, or matching by gene name), or one **codon alignment** (FASTA, PHYLIP, PAML) |
| 🧬 | **Codon alignment** | translation with the right genetic code, protein alignment (BLOSUM62), codons threaded back; gaps, ambiguous codons and stop codons left out pair by pair |
| 🔢 | **NG86** | Nei & Gojobori (1986): counting sites and differences, pathways through stop codons excluded, Jukes–Cantor correction, analytic SE and Z-test |
| 🔀 | **LWL85** | Li, Wu & Luo (1985): 0-, 2- and 4-fold degenerate sites, transitions and transversions corrected separately |
| 📈 | **ML (GY94)** | maximum likelihood under the Goldman & Yang (1994) codon model (κ, ω, t; F3x4 frequencies), the same model as PAML `codeml` pairwise |
| 🧪 | **Selection test** | LRT of ω = 1 (χ², 1 d.f.), Benjamini–Hochberg q-values, calls: *purifying / not significant / positive / too few synonymous changes* |
| 🎲 | **Bootstrap** | 95 % codon-bootstrap interval for ω (NG86) |
| 🪟 | **Sliding windows** | dN, dS and ω along the gene, plus cumulative synonymous vs nonsynonymous differences |
| 🗂️ | **Functional classes** | chloroplast genes grouped (photosystems, ATP synthase, ribosome, RNA polymerase…) and compared |
| 📄 | **Reports** | self-contained HTML, Markdown, JSON (input SHA-256, parameters, versions), TSV tables, codon alignments |

---

## 🌿 Case study 1: 79 chloroplast genes, *Arabidopsis* vs tobacco

**Data:** the plastid genomes of *A. thaliana* and *N. tabacum* and the 97 RBH ortholog pairs found by [OrthologFinder](../03-orthologfinder/) (tool 03). Identical copies of the inverted repeat count once, leaving **79 genes** and 22 792 aligned codons. Sources: [`data/SOURCES.md`](data/SOURCES.md).

```powershell
evorate pairs data\chloroplast\A_thaliana.gb data\chloroplast\N_tabacum.gb --orthologs data\chloroplast\A_thaliana__N_tabacum.orthologs.tsv --windows ycf1,matK,rbcL --window 60 --step 10 --threads 4 -o results\chloroplast
```

### 1️⃣ Almost every gene is under purifying selection

<img src="docs/img/chloroplast_omega_by_gene.png" alt="omega for each chloroplast gene with bootstrap intervals" width="640">

| Result | Value |
|---|---:|
| genes under significant purifying selection (q < 0.05) | **76 / 79** |
| genes with ω significantly > 1 | **0** |
| median ω per gene (ML) | **0.091** |
| all genes concatenated | ω = 0.16 (ML), 0.20 (NG86); dS = 0.41 |

The three "not significant" genes are tiny (*psaI*, *psbL*: 36–38 codons) or barely diverged (*rpl23*, 2 synonymous differences): too little data for a test, not evidence of neutrality.

### 2️⃣ Constraint tracks function

<img src="docs/img/chloroplast_omega_by_category.png" alt="omega by functional class" width="720">

| Class | Genes | Median ω |
|---|---:|---:|
| Photosystem II | 15 | 0.021 |
| Cytochrome b6f | 6 | 0.032 |
| Photosystem I | 7 | 0.036 |
| ATP synthase | 6 | 0.071 |
| NADH dehydrogenase | 11 | 0.105 |
| Ribosomal proteins | 21 | 0.132 |
| RNA polymerase | 4 | 0.133 |
| Other (*matK*, *accD*, *ycf1*, *ycf2*, *clpP*, *ccsA*, *cemA*) | 8 | 0.311 |

The core of photosynthesis is almost frozen: **psbA** (the D1 protein of photosystem II) has ω = 0.004, 1 amino-acid difference in 353 codons against dS = 0.29. **rbcL** (Rubisco) sits at 0.090. At the other end are the genes of unclear or accessory function: **ycf2** (0.60), **ycf1** (0.32–0.50), **matK** (0.32, the maturase that splices group II introns) and **accD** (0.30), the same genes that other plastid studies single out as the most variable.

### 3️⃣ A trap: genes of the inverted repeat

<img src="docs/img/chloroplast_dn_vs_ds.png" alt="dN against dS" width="560">

The six genes inside the inverted repeat (*ycf2*, *rpl23*, *rpl2*, *rps7*, *ndhB* and the IR part of *ycf1*) have a median **dS of 0.076 against 0.49** for single-copy genes (Mann–Whitney p = 1.4 × 10⁻⁸). Genes in the IR are known to accumulate substitutions several times more slowly than single-copy genes (Perry & Wolfe 2002), probably because copy correction between the two repeats removes new mutations. A small dS inflates ω, which is partly why *ycf2* and *rpl23* top the ranking. **Compare ω between genes that share a mutation rate**, or check dS before reading a high ω as relaxed constraint.

### 4️⃣ Do the methods agree?

<img src="docs/img/chloroplast_methods.png" alt="ML vs NG86 and LWL85" width="760">

The three estimators rank the genes almost identically (Spearman ρ: NG86–LWL85 0.98, NG86–ML 0.97, LWL85–ML 0.94). The counting methods give slightly higher ω because they ignore the transition bias (κ ≈ 2.4 here), which makes synonymous changes look rarer than they are. One systematic disagreement: for five proteins that are **100 % identical** (*psaC*, *rps12*, *psbI*, *psbM*, *rpl36*) LWL85 still reports dN ≈ 0.01 and ω ≈ 0.03–0.05, because it counts every transversion at a twofold site as nonsynonymous, and some are not (for example in isoleucine and arginine codons).

### 5️⃣ Along a gene

<img src="docs/img/chloroplast_windows_matK.png" alt="sliding windows along matK" width="760">

Windows of 60 codons along *matK*: ω stays below 1 everywhere, and nonsynonymous differences pile up at a steady rate. With only two species, a window holds a handful of synonymous changes, so treat windows as a map of where to look, not as a test.

---

## 🐚 Case study 2: abalone sperm lysin, a textbook case of positive selection

**Data:** lysin from 25 *Haliotis* species (135 codons), the sperm protein that dissolves the egg envelope by binding a species-specific egg receptor. Lee, Ota & Vacquier (1995) found dN > dS between many pairs; this is the alignment distributed with PAML.

```powershell
evorate align data\lysin\lysin.fasta --window-max-ds 0.2 --threads 4 -o results\abalone_lysin
```

### 1️⃣ Two worlds in one heat map

<img src="docs/img/lysin_omega_heatmap.png" alt="pairwise omega heat map" width="620">

| Result | Value |
|---|---:|
| pairs | 300 |
| pairs with ω > 1 | **60** |
| pairs with ω **significantly** > 1 (q < 0.05) | **12** |
| pairs with significant purifying selection | 119 |
| pairs with < 1 synonymous difference (ω not computed) | 4 |

The red blocks are pairs of **closely related species** from the North Pacific (*H. rufescens*, *H. kamtschatkana*, *H. gigantea*, *H. corrugata*, *H. discus hannai*…) and a southern group (*H. roei*, *H. scalaris*, *H. cyclobates*, *H. rubra*). Between them ω reaches **5 to 7** (e.g. *H. corrugata* vs *H. gigantea*: ω = 7.1, q = 0.004).

### 2️⃣ ω depends on how far apart the species are

<img src="docs/img/lysin_omega_vs_ds.png" alt="omega against dS" width="620">

**All 45 pairs with dS < 0.1 have ω > 1** (median 2.35), while pairs with dS > 0.5 have a median ω of 0.50. Lysin is under strong positive selection at some sites, but over long periods the conserved core of the protein dominates the average and ω drops below 1. This is the main limitation of pairwise ω: **a single number per pair hides site-to-site and lineage-to-lineage variation**; the 12 significant pairs are the tip of the signal. Codon models with ω varying among sites (PAML M7/M8, Yang, Swanson & Vacquier 2000) are the next step.

### 3️⃣ Where in the protein?

<img src="docs/img/lysin_windows.png" alt="sliding windows along lysin" width="760">

Pooling the 53 pairs with dS ≤ 0.2, ω stays above 1 in 19 of 22 windows of 30 codons, peaking at **2.8** around codons 11–40, and dips below 1 only in the stretch from codon 86 to 125. The lower panel tells the same story without windows: per site, nonsynonymous differences accumulate faster than synonymous ones along almost the whole gene and flatten in that middle region.

---

## ✅ Validation

EvoRate was checked against the numbers **PAML itself printed** for its α/β-globin example (5 species, 10 pairs; [`docs/validation.md`](docs/validation.md), `python scripts/validate.py`):

| Quantity | EvoRate vs PAML | Bio.codonalign vs PAML |
|---|---:|---:|
| NG86 dN / dS, max abs. difference | **0.00004 / 0.00005** | 0.0017 / 0.0596 |
| ML (GY94) dN / dS, max abs. difference | **0.00004 / 0.00008** | 0.0014 / 0.4150 |
| ML κ and ω | identical to 4 decimals | – |

PAML prints 4 decimals, so EvoRate reproduces it to rounding. The ML log-likelihood is lower than PAML's by at most 0.1 unit while all estimates agree; the cause of that offset has not been found. Biopython's `Bio.codonalign` (an experimental module) is further away: its NG86 counts sites differently around stop codons, and its LWL85 formula uses L4 where L2 belongs.

The tests also simulate sequences under the codon model with a known ω (0.2, 1 and 2.5) and check that the ML estimate and the LRT recover it.

---

## 🚀 How to run (Windows / PowerShell)

Open a terminal **in the repository folder** (not inside `04-evorate`) and activate the environment from the root README:

```powershell
cd X:\bioinfo-challenge-git
.\.venv\Scripts\Activate.ps1
pip install --no-deps -e 04-evorate        # once, to add the evorate command

pytest 04-evorate\tests -q                 # should end with "29 passed"

cd 04-evorate
evorate pairs data\chloroplast\A_thaliana.gb data\chloroplast\N_tabacum.gb --orthologs data\chloroplast\A_thaliana__N_tabacum.orthologs.tsv --windows ycf1,matK,rbcL --window 60 --step 10 --threads 4 -o results\chloroplast
start results\chloroplast\evorate_report.html

evorate align data\lysin\lysin.fasta --window-max-ds 0.2 --threads 4 -o results\abalone_lysin
start results\abalone_lysin\evorate_report.html
cd ..
```

No BLAST, Docker or PAML is needed: everything runs in Python. Each command takes roughly 10–60 s with `--threads 4`.

🐧 Linux/macOS: same commands with `/`; `make demo` rebuilds both examples, `make validate` re-runs the PAML comparison.
🔗 **From tool 03:** `--orthologs` accepts `orthologs.tsv` written by `orthologfinder rbh` on any two GenBank files. Without it, genes are paired by their `/gene` name.

### ⚙️ Options

```
pairs A.gb B.gb   --orthologs TSV   --name-a X --name-b Y   --windows GENE1,GENE2
align ALN         --name X   --window-max-ds 0.2 (pool only close pairs in the windows)
methods           --methods ng86,lwl85,ml   --code N (default: /transl_table, or 1 for align)
statistics        --bootstrap 200   --seed 1   --alpha 0.05 (FDR)
windows           --window 30   --step 5 (codons)
all               --threads N   -o OUTDIR   --no-plots
```

Exit codes: `0` ok · `1` error (unreadable file, alignment not in frame, unknown method…).

### 📂 Outputs

| File | Content |
|---|---|
| `genes.tsv` (`pairs`) / `pairs.tsv` (`align`) | one row per pair: codons, identity, every method's dN, dS, ω, bootstrap interval, κ, lnL, LRT, q-value, selection call, flags |
| `categories.tsv` | ω by functional class (`pairs`) |
| `omega_matrix.tsv`, `dN_matrix.tsv`, `dS_matrix.tsv` | pairwise matrices (`align`) |
| `windows*.tsv`, `sites.tsv` | sliding windows and per-codon differences |
| `alignments/*.fasta` | codon alignment of each gene pair, ready for PAML or HyPhy |
| `evorate_report.html/.md/.json`, `plots/` | report and figures |

### 🐍 As a library

```python
from evorate.codon import genetic_code
from evorate.io import encode, pair_table, read_alignment
from evorate.methods import ml_with_lrt, ng86

gc = genetic_code(1)
names, seqs = read_alignment("data/validation/abglobin.fasta")
F = pair_table(encode(seqs[0], gc), encode(seqs[1], gc), gc.n)   # codon-pair counts
print(ng86(F, gc)["omega"])                                      # 0.2507
r = ml_with_lrt(F, gc)
print(round(r["omega"], 4), r["p_lrt"] < 1e-10)                  # 0.1948 True
```

---

## 🧮 The methods

All three work from **F**, the table of aligned codon pairs (61 × 61 for the standard code). That makes the codon bootstrap a multinomial resample of F and a window a sub-table.

1. **NG86.** For each codon, synonymous sites = (number of single-base changes that keep the amino acid) / 3; changes to a stop codon are not sites, and S + N is rescaled to 3 × codons as in PAML. Differences between two codons are averaged over all mutational orders that avoid stop codons. pS = Sd/S, pN = Nd/N, then d = −¾ ln(1 − 4p/3).
2. **LWL85.** Each codon position is 0-, 2- or 4-fold degenerate (averaged between the two codons). Transitions (P) and transversions (Q) per class are corrected with Kimura's two-parameter model; dS = 3(L₂A₂ + L₄K₄)/(L₂ + 3L₄), dN = 3(L₂B₂ + L₀K₀)/(2L₂ + 3L₀).
3. **ML (GY94).** Rate from codon *i* to *j* (one base apart) = π_j × κ (if transition) × ω (if nonsynonymous), with π from the F3x4 nucleotide frequencies of the pair. t, κ and ω maximise the likelihood (L-BFGS-B, two starting points); dS = tρ_S/(3ρ¹_S) and dN = tρ_N/(3ρ¹_N), where ρ¹ are the synonymous/nonsynonymous fractions when ω = 1, exactly as in codeml.
4. **Selection test.** Refit with ω fixed at 1; 2ΔlnL ~ χ²₁. q-values by Benjamini–Hochberg over all pairs. Pairs with < 1 synonymous difference or dS < 0.01 are not called; dS > 3 is flagged as saturated.

---

## 🗂️ Layout

```
04-evorate/
├── src/evorate/
│   ├── codon.py       🧬 genetic codes: sites, pathways, degeneracy, model neighbours
│   ├── io.py          📥 GenBank CDS, FASTA/PHYLIP/PAML alignments, codon alignment, codon-pair tables
│   ├── methods.py     🔢 NG86, LWL85, GY94 maximum likelihood + LRT
│   ├── selection.py   🧪 bootstrap, FDR, selection calls, sliding windows, functional classes
│   ├── plots.py       📈 figures
│   ├── report.py      📄 HTML / Markdown / JSON
│   ├── pipeline.py    🔗 `pairs` and `align` workflows
│   └── cli.py         💻 command line
├── tests/             🧪 29 tests (PAML answer key, simulations, end-to-end runs)
├── data/              🌿 chloroplasts + ortholog pairs, 🐚 lysin, 🧪 PAML validation set (see data/SOURCES.md)
├── examples/          📊 generated reports
├── docs/              🖼️ figures, validation.md
└── scripts/           🛠️ PAML → FASTA, validation, summary card
```

---

## ⚠️ Limitations

- 📏 **One ω per pair** averages over all codons and all time. Positive selection on a few sites, or in one lineage, is usually invisible (see lysin). Site and branch-site models (PAML `codeml` M7/M8, HyPhy FUBAR/aBSREL) are the right tools for that; EvoRate writes the codon alignments they need.
- 🧊 **Saturation**: when dS approaches 1–3, synonymous differences are no longer counted reliably and ω is biased downwards. Such pairs are flagged.
- 🐢 **Rate differences between regions** (like the chloroplast inverted repeat) change dS and therefore ω.
- 🧬 **RNA editing** (common in plant organelles) is ignored: the genomic sequence is used.
- 🔗 Pairs from one alignment share branches of the tree, so pooled windows and counts of significant pairs are descriptive, not independent tests.
- 🧮 Only YN00 among the classic methods is missing; ML is the stronger alternative to it.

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

### ⚖️ Tool 04 shipped · ⬅️ [back to the toolbox](../README.md)

</div>
