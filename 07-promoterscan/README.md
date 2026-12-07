<div align="center">

# 🎛️ PromoterScan
### What sits in front of a gene, and where exactly?

**Tool 07 of the [bioinfo-challenge](../README.md) genomics toolbox**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Data](https://img.shields.io/badge/data-hg38%20RefSeq%20%C2%B7%20JASPAR%202024-1f7a70)
![Biopython](https://img.shields.io/badge/scores-identical%20to%20Biopython-008a17)
![Tests](https://img.shields.io/badge/tests-59-2a9d8f)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

<img src="docs/img/promoterscan_card.png" alt="PromoterScan summary for 19,094 human promoters" width="900">

</div>

---

## 🎯 The challenge

> **Biological question:** *how are human promoters built? How many sit on a CpG island, which transcription factor motifs occur in them more often than their base composition explains, and at what distance from the transcription start site?*

A promoter is read by the cell as a layout, not as a bag of words. The TATA box works about 30 bp upstream of the start site and hardly anywhere else; the CCAAT box that NF-Y binds sits further up; ETS and NRF1 sites cluster on the start site itself. Vertebrate promoters also come in two kinds: most sit in a CpG island, a stretch where the CpG dinucleotide escaped the depletion that methylation causes everywhere else, and the rest are CpG-poor and often tissue-specific.

**PromoterScan** cuts promoters around annotated start sites, calls CpG islands with the two classic rule sets, sorts promoters into CpG classes, scans them with every JASPAR matrix on both strands with exact p-values, and asks two separate questions of each motif: is it more frequent than in shuffled copies of the same promoters, and do its sites pile up at a fixed distance from the start site?

---

## ⚡ What it does

| | Command / module | What it gives you |
|:-:|---|---|
| ✂️ | **`extract`** | promoters around annotated TSSs from refGene/genePred/refFlat, GTF/GFF3 or BED and a genome FASTA (or a folder of chromosomes); one TSS per gene or per transcript, strand-aware, soft-masking kept |
| 🏝️ | **`cpg`** | CpG islands in anything from a gene to a whole genome: Gardiner-Garden & Frommer (≥200 bp, GC > 50 %, o/e > 0.6) or Takai & Jones (≥500 bp, GC ≥ 55 %, o/e ≥ 0.65), optional repeat masking, overlap with gene starts against random positions, BED output |
| 🔍 | **`scan`** | motif sites in any sequences, JASPAR or MEME motif files, `--tf` filters (names, ids, wildcards, heterodimers), exact p-values, site map figure and logos |
| 🧬 | **`analyze`** | the full promoter-architecture report below |
| 📐 | **Composition** | GC and CpG o/e per promoter and along the promoter, Weber et al. (2007) HCP / ICP / LCP classes, CpG islands at the TSS |
| 🎲 | **Background** | one dinucleotide-shuffled copy of each promoter (Altschul–Erickson, Eulerian walk): same GC, same CpG depletion, no real sites |
| 📈 | **Enrichment** | sites in promoters vs shuffles (binomial), promoters with a site (Fisher), Benjamini–Hochberg over motifs |
| 📍 | **Position** | for every motif, the window (10, 20 or 40 bp) where sites pile up most against their own ±100-bp neighbourhood, Bonferroni over windows |
| ⚖️ | **Classes** | which motifs separate CpG-island (HCP) from CpG-poor (LCP) promoters |
| 🧾 | **Output** | HTML (self-contained), Markdown, JSON, TSV tables, PNG figures; input SHA-256, parameters and versions in every report |

Under the hood, sequences are concatenated into one integer array and every PWM is split into 4-base lookup tables, so one motif is scored at all 57 million positions of the human promoter set (both strands) in under a second; all 879 JASPAR matrices, on the promoters and on their shuffles, take about 7 minutes on 4 cores (`-j 4`). CpG islands for the whole genome take about 3.5 minutes and 3.3 GB of memory.

---

## 🧬 Case study: 19,094 human promoters

**Data:** hg38, one RefSeq TSS per protein-coding gene (curated `NM_` mRNAs), 1,000 bp upstream to 500 bp downstream; the 879 non-redundant vertebrate matrices of JASPAR 2024. Repeats (20 % of the bases) are excluded from motif scanning. Report: [`examples/hg38_promoters`](examples/hg38_promoters/promoterscan_report.md).

### 1️⃣ Two kinds of promoters

<img src="docs/img/cpg_classes.png" width="850">

CpG o/e over the whole promoter is bimodal, exactly the split Saxonov et al. described in 2006: **12,138 high-CpG promoters (64 %)**, 4,181 low-CpG (22 %) and 2,775 in between. Median CpG o/e is 0.75 for HCPs and 0.20 for LCPs, which is what the rest of the genome looks like. In **67 %** of the promoters a Takai–Jones CpG island covers the TSS itself.

<img src="docs/img/tss_profiles.png" width="850">

In HCPs both GC content and CpG o/e climb steeply towards the TSS and peak on it; in LCPs CpG stays depleted along the whole kilobase.

### 2️⃣ The layout of a promoter, motif by motif

<img src="docs/img/key_motifs_by_position.png" width="900">

| Motif (TF) | Preferred position | Sites in peak vs neighbourhood | Promoters with a site, HCP vs LCP |
|---|---:|---:|---:|
| TBP (TATA box) | **−26 bp** (10-bp window) | 5.3× | 22 % vs **46 %** |
| NFYA / NFYB (CCAAT box) | −56 / −60 bp | 1.9× | 22 % vs 18 % |
| SP1 / SP2 (GC box) | −30 bp | 1.6–1.7× | **78 %** vs 27 % |
| CREB1 (CRE) | −21 bp | 1.8× | 21 % vs 37 % |
| ELK1, ETS1 (ETS) | 0 bp | 2.3–2.4× | **26 %** vs 7 % |
| NRF1 | −4 bp | 1.7× | **43 %** vs 4 % |
| YY1 | **+19 bp** | 1.8× | 31 % vs 41 % |

Every classic core-promoter element turns up at its textbook position without being told where to look. The TATA box is the sharpest signal in the whole data set: within its 10-bp window there are 5.3 times more TBP sites than in the surrounding 200 bp. YY1 is the only common factor whose peak lies **downstream** of the start site. The panels also show the two architectures: in CpG-poor promoters (red) the TATA box stands out at −30, in CpG-island promoters (blue) GC boxes, NRF1 and ETS sites crowd the start site.

<img src="docs/img/key_motif_logos.png" width="850">

<img src="docs/img/positional_heatmap.png" width="850">

The heatmap shows the best motif of each TF family with a significant positional peak (402 motifs in total), sorted by peak position. Most peaks fall in the 100 bp upstream of the TSS. The three sharp stripes at +354 to +378 bp are a lesson about annotations, not a regulatory element: they come from 372 olfactory receptor genes, whose RefSeq models start at the start codon, so +350 lands in the same conserved stretch of the receptor (the "MAYDRYVAIC" region) in every one of them.

### 3️⃣ Which motifs are there more often than chance

<img src="docs/img/enrichment.png" width="850">

**523 of 879 motifs** have more sites in promoters than in dinucleotide-shuffled promoters (q < 0.05) and 181 have fewer. GC-box binders (SP and KLF), CREB/ATF, USF, NRF1 and TBP lead. Because shuffles keep GC content and CpG depletion, this is enrichment beyond composition, not just "promoters are GC-rich". The depleted motifs are instructive too: E2F sites contain a CpG and are rarer than shuffles predict.

### 4️⃣ CpG-island vs CpG-poor promoters

<img src="docs/img/hcp_vs_lcp.png" width="700">

TATA (TBP: 46 % of LCPs vs 22 % of HCPs with a site anywhere; 4.8 % vs 0.7 % with one at −20 to −40), CREB and the AT-rich homeodomain and bHLH motifs mark CpG-poor promoters; NRF1 (12× more frequent in HCPs), ETS, ZBTB and SP/KLF mark CpG-island promoters.

### 5️⃣ Single promoters

<img src="docs/img/gene_promoters.png" width="900">

CpG o/e, CpG islands, repeats and sites of the highlighted motifs along six well-known promoters. *GAPDH*, *ACTB*, *TP53* and *MYC* are HCPs with an island over the TSS; *INS* and *HBB* are LCPs with CpG o/e below 0.2. The `scan` command on the same six sequences ([`examples/six_promoters_scan`](examples/six_promoters_scan/promoterscan_scan.md)) finds the TATA boxes of *ACTB* (TATAAAA starting 29 bp upstream) and *INS* (TATAAAG, 30 bp upstream); the TATA box of *HBB* (CATAAAA, 32 bp upstream) scores p = 8×10⁻⁴ and misses the p < 10⁻⁴ cut-off:

<img src="docs/img/site_map.png" width="850">

### 6️⃣ CpG islands across the genome

<img src="docs/img/hg38_islands.png" width="850">

Takai–Jones rules on all 24 chromosomes with repeats masked find **25,076 islands** (median 780 bp, 0.7 % of the genome). **60 % of protein-coding gene starts lie within 500 bp of an island, against 1.8 % of random positions.** Chromosome 19, the most gene-dense, has the most islands per Mb. On chr21 the Gardiner–Garden & Frommer rules find 1,589 islands with repeats masked and 3,839 without: most of the difference is repeats such as Alu elements, which are GC- and CpG-rich, the reason Takai and Jones tightened the definition. Reports: [`hg38_cpg_islands_tj`](examples/hg38_cpg_islands_tj/promoterscan_cpg.md), [`chr21_cpg_islands_ggf`](examples/chr21_cpg_islands_ggf/promoterscan_cpg.md).

<img src="docs/img/chr21_track.png" width="850">

---

## ✅ Validation

`python scripts/validate.py` ([`docs/validation.md`](docs/validation.md)):

| Check | Result |
|---|---|
| all 879 JASPAR matrices × both strands of 60 real promoters (158 million scores) vs **Biopython** `Bio.motifs` | largest difference **3×10⁻⁵ bits** (float32 rounding) |
| sites at p < 10⁻⁴, PromoterScan vs Biopython scores | 25,465 vs 25,463, all 25,463 shared |
| exact p-value thresholds vs Biopython `threshold_fpr`, 25 matrices | within 0.05 bits |
| false-positive rate at the p = 10⁻⁴ threshold, 4 million random sites per matrix | 0.74–1.06 × 10⁻⁴ |
| p-values vs full enumeration of all 4⁶ sequences (test) | exact to 2×10⁻³ |
| CpG islands vs UCSC `cpgIslandExt` on chr21 and chr22 | runs after `python scripts/fetch_data.py --ucsc --chroms chr21,chr22` (UCSC's server is not reachable from where these examples were built) |

The 59 tests cover planted CpG islands with known borders, islands split by N runs and by masked repeats, every reported island meeting its own rules, dinucleotide counts kept by the shuffle, a planted TATA box found at −30 and not found where none was planted, sites never spanning two sequences or an N, serial and parallel scans agreeing, strand-aware promoter extraction on both strands, refGene/GTF/BED parsing, a run with a non-UTF-8 locale, Unix line endings on every platform, and the committed data themselves (879 matrices, 19,094 promoters, TATA at −26 recovered from a quarter of them).

---

## 🚀 How to run (Windows / PowerShell)

Open a terminal **in the repository folder** and activate the environment from the root README:

```powershell
cd X:\bioinfo-challenge-git
.\.venv\Scripts\Activate.ps1
pip install --no-deps -e 07-promoterscan      # once, to add the promoterscan command

pytest 07-promoterscan\tests -q               # should end with "59 passed"

cd 07-promoterscan
# eight key motifs in all 19,094 promoters: about a minute
promoterscan analyze data\hg38_refseq_promoters.fa.gz data\JASPAR2024_CORE_vertebrates_nr.jaspar --tf "TBP,NFYA,SP1,YY1,NRF1,ELK1,CREB1,ZNF143" -j 4 -o results\key_motifs
start results\key_motifs\promoterscan_report.html

# all 879 JASPAR motifs: about 7 minutes on 4 cores
promoterscan analyze data\hg38_refseq_promoters.fa.gz data\JASPAR2024_CORE_vertebrates_nr.jaspar -j 4 -o results\all_motifs

# your own sequences
promoterscan scan examples\core_promoters.fa data\JASPAR2024_CORE_vertebrates_nr.jaspar --tf "TBP,SP1,NFYA" -o results\scan
promoterscan cpg examples\core_promoters.fa --criteria ggf -o results\cpg
cd ..
```

The committed files (about 10 MB) are enough for everything above. The genome-wide CpG examples and rebuilding the promoter set need the hg38 chromosomes: `python scripts\fetch_data.py` (3.1 GB, or `--chroms chr21` for 48 MB) puts them in `data\large\`, then for example `promoterscan cpg data\large\hg38 --criteria tj --mask-lowercase --tss data\large\refGene.txt -o results\hg38_cpg`.

🐧 Linux/macOS: same commands with `/`; `make data`, `make demo`, `make validate`, `make card`.

### ⚙️ Options

```
extract ANNOTATION GENOME  -o promoters.fa.gz  --upstream 500  --downstream 100  --prefix NM_  --all-transcripts
                           --noncoding  --all-chroms  --uppercase
cpg SEQUENCES              -o OUTDIR  --criteria tj|ggf  --min-length  --min-gc  --min-oe  --gap  --mask-lowercase
                           --tss ANNOTATION  --flank 500
scan SEQUENCES MOTIFS      -o OUTDIR  --tf NAMES  -p 1e-4  --pseudocount 0.8  --uniform  --mask-lowercase  -j N
analyze PROMOTERS MOTIFS   -o OUTDIR  --tss INDEX  --tf NAMES  -p 1e-4  -j N  --criteria tj|ggf  --keep-repeats
                           --highlight TFS  --genes GENES  --all-sites  --seed 1
```

`SEQUENCES` may be FASTA or GenBank, plain or gzip, or (for `cpg`) a folder of chromosome files. Exit codes: `0` ok · `2` error (missing file, no motif matches `--tf`, unknown TSS position…).

### 📂 Outputs

| File | Content |
|---|---|
| `promoters.tsv.gz` | per promoter: GC, CpG o/e, CpG per 100 bp, class, best 500-bp window, CpG island, island over the TSS |
| `motif_enrichment.tsv` | per motif: sites and promoters with sites in real and shuffled promoters, fold, p and q |
| `motif_positions.tsv` | per motif: median position, peak position and window, enrichment over the neighbourhood, p and q |
| `motifs_by_class.tsv` | per motif: % of HCP and LCP promoters with a site, log2 ratio, Fisher p and q |
| `sites_highlighted.tsv.gz` (`sites_all.tsv.gz` with `--all-sites`) | every site: promoter, motif, position relative to the TSS, strand, score, p-value |
| `sites.tsv`, `motifs.tsv`, `sequences.tsv` (`scan`) | sites with 1-based coordinates and the matched sequence; per motif and per sequence counts |
| `cpg_islands.tsv`, `cpg_islands.bed` (`cpg`) | islands with GC, o/e and CpG count; BED for IGV or the UCSC browser |
| `promoterscan_*.html/.md/.json`, `plots/` | report (input SHA-256, parameters, versions) and figures |

### 🐍 As a library

```python
from promoterscan.seqio import read_sequences
from promoterscan.motifs import read_motifs, select
from promoterscan.scanner import Bank, scan
from promoterscan.cpg import Rules, find_islands

recs = read_sequences("examples/core_promoters.fa")
tata = select(read_motifs("data/JASPAR2024_CORE_vertebrates_nr.jaspar"), "TBP")
hits, motifs = scan(Bank.build([r.seq for r in recs], [r.id for r in recs]), tata, pvalue=1e-4)
print(hits.assign(gene=[recs[i].id for i in hits.seq_idx], pos=hits.start - 1000))
print(find_islands(recs[0].seq, Rules.named("tj")))          # GAPDH: one island over the TSS
```

---

## 📚 Data and references

- Data: UCSC hg38 sequence and RefSeq annotation via Illumina iGenomes (AWS Open Data); JASPAR 2024 (Rauluseviciute I. et al. 2024, *Nucleic Acids Res* 52:D174) via pyJASPAR (Khan A., Zenodo 10.5281/zenodo.4509415). Details in [`data/SOURCES.md`](data/SOURCES.md).
- Gardiner-Garden M. & Frommer M. (1987) *CpG islands in vertebrate genomes.* J Mol Biol 196:261 · Takai D. & Jones P.A. (2002) *Comprehensive analysis of CpG islands in human chromosomes 21 and 22.* PNAS 99:3740.
- Saxonov S., Berg P. & Brutlag D.L. (2006) *A genome-wide analysis of CpG dinucleotides in the human genome distinguishes two distinct classes of promoters.* PNAS 103:1412 · Weber M. et al. (2007) *Distribution, silencing potential and evolutionary impact of promoter DNA methylation in the human genome.* Nat Genet 39:457.
- Grant C.E., Bailey T.L. & Noble W.S. (2011) *FIMO: scanning for occurrences of a given motif.* Bioinformatics 27:1017 · Bailey T.L. & Machanick P. (2012) *Inferring direct DNA binding from ChIP-seq.* Nucleic Acids Res 40:e128 (CentriMo).
- Altschul S.F. & Erickson B.W. (1985) Mol Biol Evol 2:526 · Jiang M. et al. (2008) *uShuffle.* BMC Bioinformatics 9:192 (dinucleotide shuffling).
- Cock P.J.A. et al. (2009) *Biopython.* Bioinformatics 25:1422 (validation reference).

<div align="center">

### 🎛️ Tool 07 shipped · ⬅️ [back to the toolbox](../README.md)

</div>
