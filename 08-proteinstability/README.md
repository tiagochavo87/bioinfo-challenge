<div align="center">

# 💧 ProteinStability
### What can a sequence alone say about how sturdy a protein is?

**Tool 08 of the [bioinfo-challenge](../README.md) genomics toolbox**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Data](https://img.shields.io/badge/data-Swiss--Prot%20%C2%B7%20Meltome%20Atlas-5b3fa8)
![ExPASy](https://img.shields.io/badge/MW%20%C2%B7%20GRAVY%20%C2%B7%20formula-identical%20to%20ExPASy-008a17)
![Tests](https://img.shields.io/badge/tests-46-2a9d8f)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

<img src="docs/img/proteinstability_card.png" alt="ProteinStability summary" width="900">

</div>

---

## 🎯 The challenge

> **Biological question:** *the classic sequence-based indices (isoelectric point, hydropathy, the instability index, the aliphatic index) are printed for almost every protein that gets cloned. Do they describe anything measurable? Do proteomes from hot springs and from Arctic mud differ in them, and do they predict how a protein actually behaves when heated?*

ExPASy's ProtParam turns a sequence into a dozen numbers, and two of them carry the word "stability". The instability index (Guruprasad et al. 1990) weighs each of the 400 dipeptides by how often it appeared in 12 short-lived versus 32 long-lived proteins and calls anything at 40 or above unstable. The aliphatic index (Ikai 1980) measures the volume of Ala, Val, Ile and Leu side chains and was proposed as a mark of thermostable proteins. Thirty-odd years later there are two things to test them against: proteomes of organisms that grow from 8 °C to 100 °C, and melting temperatures measured for thousands of proteins by thermal proteome profiling.

**ProteinStability** computes the ProtParam set for one protein or a whole proteome (reproducing ExPASy's numbers), adds the composition signatures of thermal adaptation from the literature, and runs three analyses: a proteome profile, a comparison of proteomes against a trait such as growth temperature, and a test of every index against measured melting temperatures.

---

## ⚡ What it does

| | Command / module | What it gives you |
|:-:|---|---|
| 🧾 | **`protein`** | a ProtParam-style card for one or a few proteins: MW (average and monoisotopic), formula, pI, charge, extinction coefficients, N-end rule half-life, instability and aliphatic index, GRAVY; plus a hydropathy profile with hydrophobic segments, a local instability profile and the titration curve |
| 🧫 | **`profile`** | every index for every protein of a proteome (20,000 human proteins in about 1.5 s), theoretical 2-D gel, distributions, which residues drive the instability index, membrane-like vs soluble proteins, extremes |
| 🌡️ | **`compare`** | several proteomes side by side and, with `--meta`/`--trait`, Spearman correlation of every index with a trait, plus a within-family test: proteins with the same Swiss-Prot name in many organisms, so a ribosomal protein is compared with its own orthologues |
| 🔥 | **`tm`** | sequence indices against measured melting temperatures: stable vs unstable proteins, correlations (raw and length-adjusted), cross-validated prediction of Tm from composition, residue-level correlations |
| ⚗️ | **pKa sets** | Bjellqvist with terminal-residue pKs (ExPASy, default), EMBOSS, Lehninger, Solomon, Sillero, Rodwell, Stryer, Dawson, Murray (`--pka`) |
| 💦 | **Hydropathy** | Kyte-Doolittle (default), Hopp-Woods, Eisenberg consensus (`--hydropathy`) |
| 🔥 | **Thermal signatures** | IVYWREL fraction (Zeldovich et al. 2007), CvP bias (Suhre & Claverie 2003), charged fraction (DEKR), aliphatic index |
| 🧾 | **Output** | HTML (self-contained), Markdown, JSON, TSV tables, PNG figures; input SHA-256, parameters and versions in every report |

All sequences are concatenated into one integer array, so composition is one `bincount`, the 400 dipeptide weights are one table lookup and the isoelectric point is a bisection run on every protein at once. Non-standard letters follow ExPASy (see [validation](docs/validation.md#4-non-standard-letters)).

---

## 🧬 Case studies

### 1️⃣ The human proteome on paper

**Data:** the 20,611 reviewed human proteins (Swiss-Prot). Report: [`examples/human_proteome`](examples/human_proteome/proteinstability_report.md).

<img src="docs/img/human_gel.png" width="820">

The theoretical 2-D gel has a hole down the middle. Isoelectric points fall in two groups, peaking near **5.9** and **8.9**, with few proteins close to the pH of the cytosol (7.2–7.4), where a protein with no net charge tends to aggregate. Every one of the 16 proteomes in this toolbox shows the same dip (case study 2).

<img src="docs/img/human_distributions.png" width="850">

By Guruprasad's rule **78 % of human proteins are unstable** (median instability index 48.2). In *M. jannaschii* the share is 22 %, in yeast 58 %. A rule that condemns three quarters of a proteome is measuring something other than what the label says, and the residue correlations show what:

<img src="docs/img/instability_drivers.png" width="820">

The index rises with Pro, Arg, Ser, Gln and Glu and falls with Ile, Val, Phe and Tyr. That is the composition of flexible, disordered, low-complexity stretches against that of buried hydrophobic cores, and human proteins are rich in the former. Cards for single proteins show where the weight comes from; in p53 it sits in the disordered N-terminal transactivation region and the proline-rich linker, while the tetramerisation domain (residues ~325–356) scores as stable:

<img src="docs/img/protein_p53.png" width="850">

### 2️⃣ From 8 °C to 100 °C: sixteen proteomes

**Data:** Swiss-Prot proteins of 16 organisms, from two Arctic psychrophiles through mesophiles (including the extreme halophile *Halobacterium salinarum*) to five hyperthermophiles growing at 80–100 °C, 45,640 proteins in total. Report: [`examples/growth_temperature`](examples/growth_temperature/proteinstability_compare.md).

<img src="docs/img/temperature_trends.png" width="900">

| Index (proteome median) | Spearman ρ with growth temperature | p |
|---|---:|---:|
| charged fraction (D+E+K+R) | **+0.85** | 3×10⁻⁵ |
| CvP bias, (D+E+K+R) − (N+Q+S+T) | +0.80 | 2×10⁻⁴ |
| IVYWREL fraction | +0.77 | 5×10⁻⁴ |
| aliphatic index | +0.70 | 0.003 |
| instability index | −0.59 | 0.017 |
| GRAVY | −0.03 | 0.91 |

Hot proteomes trade the polar uncharged residues (N, Q, S, T) for charged ones and pack more Ile, Val and Leu. The extremophile sets are small and biased towards well-studied proteins, so proteome medians could reflect *which* proteins were reviewed. The within-family test removes that: **230 protein families** carry the same Swiss-Prot name in at least 8 of the organisms (ribosomal proteins, aminoacyl-tRNA synthetases, translation factors, core enzymes), and for each family the index is correlated with the host's growth temperature.

<img src="docs/img/shared_families.png" width="900">

The IVYWREL fraction rises with temperature in **228 of 230 families**, CvP bias in 226 and the charged fraction in 221. The aliphatic index rises in 177. The instability index, the one with "stability" in its name, goes either way: it falls in 131 families and rises in 99, median ρ −0.06. The same protein from a hyperthermophile is not more "stable" by Guruprasad's measure than its *E. coli* copy.

<img src="docs/img/pi_landscape.png" width="760">

*Halobacterium salinarum*, which keeps about 4 M KCl in its cytoplasm, stands apart: median pI **4.43**, and 93 % of its proteins are acidic. Its proteins are coated in Asp and Glu that hold a hydration shell in brine. Its 42 °C growth temperature fits the mesophiles, and its CvP bias (driven by acidic residues) sits halfway to the thermophiles: a reminder that these indices count residues, not causes.

<img src="docs/img/composition_heatmap.png" width="900">

### 3️⃣ Against measured melting temperatures

**Data:** 15,761 proteins whose melting temperature was measured by thermal proteome profiling in the Meltome Atlas (Jarzab et al. 2020): 10,093 human, 2,890 *E. coli*, 1,595 yeast and 1,183 *B. subtilis*. Report: [`examples/meltome_tm`](examples/meltome_tm/proteinstability_tm.md).

<img src="docs/img/tm_by_instability.png" width="900">

| Organism | proteins | median Tm, II < 40 | median Tm, II ≥ 40 | difference | ρ(II, Tm) |
|---|---:|---:|---:|---:|---:|
| human | 10,093 | 54.4 °C | 50.8 °C | **+3.7 °C** | −0.30 |
| *E. coli* | 2,890 | 52.1 °C | 51.0 °C | +1.1 °C | −0.12 |
| yeast | 1,595 | 49.3 °C | 49.7 °C | −0.4 °C | +0.06 |
| *B. subtilis* | 1,183 | 44.1 °C | 44.2 °C | −0.1 °C | +0.06 |

The instability index separates human proteins by a few degrees and is useless in yeast and *B. subtilis*. The human signal is consistent with what the index tracks: disorder-promoting composition also correlates with lower Tm in human (ρ −0.24) and human proteins carry far more disordered regions than bacterial ones. That reading is an inference from these correlations, not something the data prove.

<img src="docs/img/tm_prediction.png" width="900">

Even the full composition (20 residue percentages and length, ridge regression, 5-fold cross-validation) explains **24 %** of the variance in human Tm, 23 % in yeast, 12 % in *E. coli* and 8 % in *B. subtilis*. The thermal-adaptation signatures that separate hot from cold proteomes so cleanly in case study 2 have no predictive power **within** a proteome: IVYWREL, CvP bias and the charged fraction are slightly negatively correlated with Tm in *E. coli* (ρ −0.14 to −0.16). What tunes proteins across species over evolutionary time is not what sets one protein apart from its neighbours in the same cell, where length, domain architecture, binding partners and the cellular context of the measurement dominate.

---

## ✅ Validation

`python scripts/validate.py` ([`docs/validation.md`](docs/validation.md)):

| Check | Result |
|---|---|
| **ExPASy ProtParam** web server, 47 proteins from 11 organisms (titin, selenoprotein, pI 13, B/Z/X) | molecular weight, aliphatic index, GRAVY, both extinction coefficients: **47/47 identical** as printed; molecular formula 45/45; pI 44/47 (the 3 others differ by 0.03–0.04, all acidic proteins ending in Asp/Glu, where Biopython gives the same value as ProteinStability); instability index identical for every protein made of the 20 standard residues |
| **Biopython** `ProtParam`, all 45,582 standard proteins of the 16 proteomes | GRAVY, instability index, aromaticity, extinction coefficients, charge, secondary-structure fractions: differences < 10⁻¹² ; pI < 4×10⁻⁵ except 308 proteins where Biopython stops its search at 4.05 or 12; MW within 1.5×10⁻⁵ (Biopython uses a different mass table; ProteinStability uses ExPASy's) |
| **peptides** package, 6,793 proteins | aliphatic index and charge with 8 pKa sets: < 10⁻¹³; instability index ≤ 0.024 (peptides differs in two of the 400 weights) |

The 46 tests cover the ExPASy values above, textbook examples, the published dipeptide weights, vectorised vs one-at-a-time results, charge monotonic in pH and zero at the pI, terminal-residue pKs, hydrophobic segments that never span two proteins, ExPASy's handling of B, Z and X, FASTA/TSV/gzip/Windows line endings, every command end to end, a run with a non-UTF-8 locale, Unix line endings in every table, and the committed data and headline results.

---

## 🚀 How to run (Windows / PowerShell)

Open a terminal **in the repository folder** and activate the environment from the root README:

```powershell
cd X:\bioinfo-challenge-git
.\.venv\Scripts\Activate.ps1
pip install --no-deps -e 08-proteinstability   # once, to add the proteinstability command

pytest 08-proteinstability\tests -q             # should end with "46 passed"

cd 08-proteinstability
# one protein, ExPASy-style (accession or raw sequence)
proteinstability protein data\proteomes\human.fasta.gz --id P04637 -o results\p53
proteinstability protein --sequence "MKTAYIAKQRQISFVKSHFSRQ" -o results\peptide

# a whole proteome (~5 s for human)
proteinstability profile data\proteomes\human.fasta.gz -o results\human
start results\human\proteinstability_report.html

# 16 proteomes against growth temperature (~10 s)
proteinstability compare (Get-ChildItem data\proteomes\*.fasta.gz).FullName --meta data\organisms.tsv --trait ogt_c -o results\temperature
start results\temperature\proteinstability_compare.html

# indices against Meltome melting temperatures
proteinstability tm data\meltome_tm.tsv.gz -o results\meltome
start results\meltome\proteinstability_tm.html

# your own proteome from UniProt (needs internet)
python scripts\fetch_data.py --uniprot UP000000625
proteinstability profile data\large\UP000000625.fasta.gz -o results\ecoli_full

# rebuild the data, the examples, the validation and the card
python scripts\fetch_data.py --swissprot --meltome
python scripts\validate.py                       # needs: pip install peptides tabulate
python scripts\make_card.py
```

Useful options: `--pka emboss` (other pKa set), `--ph 7.4` (net charge column), `--hydropathy hw`, `--min-length 50`, `--no-plots`, `--name "…"`. On Linux/macOS: `make demo`, `make validate`, `make card`.

### Input formats

* **FASTA** (plain or `.gz`); UniProt headers (`sp|P04637|P53_HUMAN Cellular tumor antigen p53 OS=Homo sapiens OX=9606 GN=TP53`) are split into accession, name, organism and gene, and `--id` matches accessions and gene names
* **TSV** with `id` and `sequence` columns (for `tm`, also a melting temperature column and optionally `organism`)
* `compare --meta`: a TSV whose `key` column matches the file names (`ecoli` for `ecoli.fasta.gz`), plus any numeric trait

---

## 📁 Layout

```
08-proteinstability/
├── src/proteinstability/
│   ├── scales.py      published constants: masses, hydropathy, 400 dipeptide weights, 9 pKa sets, N-end rule
│   ├── core.py        vectorised engine (every index for every protein), profiles, formula
│   ├── seqio.py       FASTA / UniProt headers / TSV
│   ├── analysis.py    summaries, proteome comparison, shared families, Tm statistics and models
│   ├── plots.py · report.py · pipeline.py · cli.py
├── data/              16 Swiss-Prot proteomes, organisms.tsv, meltome_tm.tsv.gz, SOURCES.md
├── examples/          the four reports above (HTML, Markdown, JSON, TSV, PNG)
├── scripts/           fetch_data.py · validate.py · make_card.py
├── docs/              validation.md, figures
└── tests/             46 tests
```

---

## ⚠️ Limits

* All indices are computed from sequence alone: no post-translational modifications, no cofactors, no oligomers, no mature-chain trimming (signal peptides and propeptides stay in, as in ExPASy by default).
* Swiss-Prot covers human, yeast, *E. coli* and *B. subtilis* almost completely but the extremophiles only partially (322–1,786 proteins); the within-family test exists for that reason. Use `fetch_data.py --uniprot` for complete proteomes.
* The hydrophobic-segment count (19-residue Kyte-Doolittle window above 1.6) also catches signal peptides and buried helices, so 39 % of human proteins have one; it is a hydropathy flag, not a transmembrane prediction.
* Growth temperatures in `organisms.tsv` are rounded literature optima.
* Meltome melting temperatures depend on cell lysate vs intact cells, on binding partners and on the aggregation-based readout; proteins that never aggregate are missing. Instability index ≠ melting temperature ≠ in-vivo half-life: the README tests the first against the second; nothing here measures the third.
* The N-end rule half-lives are the ExPASy table and apply only to the N-terminal residue of the mature protein.

## 📚 References

Guruprasad, Reddy & Pandit 1990, *Protein Eng* 4:155 · Ikai 1980, *J Biochem* 88:1895 · Kyte & Doolittle 1982, *J Mol Biol* 157:105 · Bjellqvist et al. 1993, *Electrophoresis* 14:1023 · Pace et al. 1995, *Protein Sci* 4:2411 · Gasteiger et al. 2005, *The Proteomics Protocols Handbook* (ExPASy tools) · Zeldovich, Berezovsky & Shakhnovich 2007, *PLoS Comput Biol* 3:e5 · Suhre & Claverie 2003, *J Biol Chem* 278:17198 · Jarzab et al. 2020, *Nat Methods* 17:495 (Meltome Atlas) · Dallago et al. 2021, *NeurIPS Datasets* (FLIP) · Kozlowski 2016, *Biol Direct* 11:55 (pKa sets) · The UniProt Consortium 2025, *Nucleic Acids Res*

## 📄 License

MIT · Chaves
