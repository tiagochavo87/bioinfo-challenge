<div align="center">

# 🧰 BioDataForge
### Do these files actually describe the same genome?

**Tool 09 of the [bioinfo-challenge](../README.md) genomics toolbox**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Formats](https://img.shields.io/badge/formats-FASTA%20%C2%B7%20GFF3%20%C2%B7%20GTF%20%C2%B7%20BED%20%C2%B7%20genePred%20%C2%B7%20GenBank%20%C2%B7%20VCF%20%C2%B7%20TSV-5b3fa8)
![Validated](https://img.shields.io/badge/samtools%20%C2%B7%20gffread%20%C2%B7%20bcftools%20norm%20%C2%B7%20bedtools-identical-008a17)
![Tests](https://img.shields.io/badge/tests-60-2a9d8f)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

<img src="docs/img/biodataforge_card.png" alt="BioDataForge summary" width="900">

</div>

---

## 🎯 The challenge

> **Biological question:** *a genome FASTA from one site, a gene annotation from another, a VCF from a consortium and a sample sheet that went through Excel. Before any analysis: are the sequences the same, do the contig names line up, do the genes translate on this assembly, which build were the variants called on, and is the table what it claims to be?*

Most pipeline failures in genomics are not algorithmic. They are a `chr1` against a `1`, a hg19 mitochondrion that is two bases longer than every other human reference, a GTF that leaves the stop codon out of the CDS while a GFF3 keeps it in, a 0-based BED read as 1-based, a multi-allelic VCF record that two tools spell differently, or `SEPT2` turned into `2-Sep`. Matching contigs **by name** is the root of many of these: two files can call a chromosome `chrIV` and disagree on every base.

**BioDataForge** reads the common formats into one model, identifies every sequence by its content (MD5 and the GA4GH refget digest), maps names between naming systems only when the sequences agree, checks annotations by translating every CDS on every candidate FASTA, decides which reference a VCF was called on from its REF alleles, normalises variants exactly like `bcftools norm`, and tidies messy tables. It reports what it found and what it changed, in HTML, Markdown, JSON and TSV.

---

## ⚡ What it does

| | Command | What it gives you |
|:-:|---|---|
| 🔎 | **`inspect`** | detects the format of any file from its content (not its extension), checks it (line endings, gzip, IUPAC, sort order, 0/1-based starts, phases, missing stop codons, ragged rows) and, with `--fasta`, tells whether its contigs exist in the reference |
| 🧬 | **`contigs`** | MD5 + refget digest, length, GC, N, soft-masking of every sequence in several FASTA files; which sequences are shared, renamed, or carry the same name with a different sequence; a pairwise matrix; an `alias.tsv` for renaming; `--check` of annotation/VCF contig names against each FASTA |
| 📜 | **`annotation`** | GFF3, GTF, BED12, genePred/refFlat and GenBank into one transcript model; translates every CDS (NCBI genetic codes, `--mito-code`, GenBank `transl_table`) on one or more FASTA files and scores how well the annotation fits each; compares with reference proteins; flags phase errors, missing stops, trans-splicing |
| 🧪 | **`variants`** | REF concordance against each candidate reference (which build?), multi-allelic splitting with INFO Number=A/R/G and genotype recoding, left-alignment and trimming (Tan et al. 2015, identical to `bcftools norm -m -any -f`), a tidy one-row-per-allele table, and the gene and region (CDS, UTR, intron, flank) of every variant |
| 🧹 | **`tidy`** | delimiter sniffing, ragged rows, empty and duplicate columns, `snake_case` names, NA spellings (`NA`, `n/a`, `-`, `#N/A`, `null`…), decimal commas, censored values (`<0.01`), case variants of one label, and gene symbols mangled by spreadsheets (`1-Mar`, `2-Sep`, `MARCH1` → `MARCHF1`) |
| 🔁 | **`convert`** | GenBank/GFF3/GTF/BED/genePred → GFF3, GTF (stop codon peeled off), BED12, transcript TSV, spliced CDS FASTA or proteins; VCF → tidy TSV; renaming contigs on the way (`--rename alias.tsv`) |
| 🧾 | **Output** | self-contained HTML, Markdown, JSON, TSV, PNG; input SHA-256, parameters and versions in every report; reproducible gzip; LF line endings on every platform |

Contig names are mapped in this order: identical name and sequence, an alias table (yours, an NCBI `assembly_report.txt`, or the one `contigs` writes), and only with `--allow-name-match` a name heuristic (`chr1`↔`1`, `chrM`↔`MT`). Every mapping is reported with the rule that produced it.

---

## 🧬 Case studies

### 1️⃣ One yeast genome, four downloads

**Data:** *S. cerevisiae* genome FASTA from four iGenomes builds (Ensembl R64-1-1, UCSC sacCer3, NCBI build 3.1, Ensembl EF2) and the Ensembl R64 and EF2 gene annotations. Reports: [`examples/yeast_assemblies`](examples/yeast_assemblies/biodataforge_contigs.md), [`examples/yeast_annotation`](examples/yeast_annotation/biodataforge_annotation.md).

<img src="docs/img/yeast_contig_grid.png" width="900">

| pair | shared sequences | identical names | renamed | same name, different sequence |
|---|---:|---:|---:|---:|
| Ensembl R64 · UCSC sacCer3 | **17/17** | 0 | 17 | 0 |
| Ensembl R64 · NCBI build 3.1 | 17/17 | 17 | 0 | 0 |
| Ensembl R64 · Ensembl EF2 | **1/17** (MT) | 1 | 0 | **16** |

R64, sacCer3 and NCBI build 3.1 are the same 12,157,105 bases under two naming systems (`I` against `chrI`): the digests prove it, and `contigs` writes the alias table that connects them. Ensembl EF2 uses exactly the same chromosome names as R64, yet 16 of its 17 chromosomes have a different sequence (it is the assembly of Ensembl release 60, before the 2011 R64 update) and it carries the 2-micron plasmid. A name check (`--check`) calls the R64 annotation an exact fit to EF2; only the sequence says otherwise.

<img src="docs/img/yeast_drift.png" width="900">

How different are they? `contigs` anchors every same-name pair on the 31-mers that occur once in both and compares the bases between anchors. Across the 16 chromosomes EF2 differs from R64 by **611 substitutions and 261 insertions/deletions**; each indel moves every coordinate downstream, by up to 362 bp (chromosome XI). The differences are small as sequence, and fatal for coordinates.

<img src="docs/img/yeast_assembly_fit.png" width="820">

The functional test is to translate every CDS of the R64 annotation on each FASTA:

| FASTA | coding transcripts | translate cleanly | internal stop | no stop codon |
|---|---:|---:|---:|---:|
| Ensembl R64 | 6,692 | **6,690 (99.97 %)** | 2 | 0 |
| UCSC sacCer3 (through the alias table) | 6,692 | 6,690 (99.97 %) | 2 | 0 |
| Ensembl EF2 | 6,692 | **1,032 (15.4 %)** | 5,039 | 621 |

<img src="docs/img/yeast_cds_map.png" width="900">

On R64 the two failures are *FLO8* (stop at codon 142, the known nonsense mutation of the S288C laboratory strain) and *CRS5* (stop at codon 9; cause not checked). On EF2 the genes fall off their exons chromosome by chromosome, except on the identical mitochondrion. Most premature stops on EF2 fall in the first 5 % of the CDS: an indel upstream has moved the gene's coordinates off-frame, so translation breaks within a few codons.

<img src="docs/img/yeast_stop_positions.png" width="700"> The mitochondrial genes need genetic code 3: with the standard code, 20 of them show internal stops (`--mito-code 3` fixes that). The same report also flags **183 multi-exon transcripts** in the iGenomes copy of the Ensembl GTF whose `phase` column holds the number of bases already used modulo 3 rather than the GTF value; 176 of them have no `stop_codon` feature and keep the stop inside the CDS. Translation is unaffected because BioDataForge splices by coordinates, but a tool that trusts the phase column would shift frame.

### 2️⃣ The human mitochondrion in five references

**Data:** chrM/MT from UCSC hg19, UCSC hg38, the Broad b37 bundle, the 1000 Genomes GRCh38 analysis set and iGenomes NCBI GRCh38. Report: [`examples/human_mitochondrion`](examples/human_mitochondrion/biodataforge_contigs.md).

<img src="docs/img/human_mt_grid.png" width="760">

Four of the five are the revised Cambridge Reference Sequence (rCRS, NC_012920; 16,569 bp, MD5 `c68f52674c9fb33aef52dcf399755519`), whether named `chrM` or `MT`. **UCSC hg19's chrM is a different sequence** (16,571 bp, NC_001807, MD5 `d2ed829b…`): aligned to rCRS it differs at 39 positions plus 4 gap positions, and because the gaps shift the coordinates only 4,938 of 16,569 positions carry the same base at the same position number. hg19 nuclear chromosomes match GRCh37, so a pipeline that maps `chrM`→`MT` by name joins two different molecules; BioDataForge reports the pair as *same name key, different sequence* and refuses to map it unless asked. The k-mer comparison places the differences: 35 substitutions and 3 indels, the coordinates shift by +2 bp from about position 310, fall back to +1 at 3,107 (where rCRS keeps an `N` to preserve the original Cambridge numbering) and return to +2 near 16,190.

<img src="docs/img/human_mt_drift.png" width="620">

### 3️⃣ Which build is this VCF on?

**Data:** 40 kb around *APOL1* (chr22) from two 1000 Genomes call sets, phase 3 (GRCh37, `22`) and the NYGC 30x high-coverage set (GRCh38, `chr22`); two-window excerpts of GRCh37 and GRCh38 chr22; Ensembl 75 GRCh37 genes (refFlat) and UCSC hg38 RefSeq genes (GTF). Reports: [`examples/apol1_two_builds`](examples/apol1_two_builds/biodataforge_variants.md), [`examples/apol1_wrong_build`](examples/apol1_wrong_build/biodataforge_variants.md).

<img src="docs/img/apol1_concordance.png" width="820">

| VCF | REF = GRCh37 | REF = GRCh38 | verdict |
|---|---:|---:|---|
| phase 3 (1,421 records) | **100 %** | 22.1 % | GRCh37 |
| NYGC 30x (2,051 records) | 21.3 % | **100 %** | GRCh38 |

A REF allele matches a random base about a quarter of the time, so 21–22 % is the level of chance and 100 % identifies the build. BioDataForge then uses the matching reference's genes: in phase 3 it finds 746 alleles in *APOL1* (67 coding) and 172 in *MYH9*; in NYGC 1,052 in *APOL1*, 106 in *APOL2* and 33 in *MYH9*. Normalisation splits 8 multi-allelic phase 3 records and trims 3.

<img src="docs/img/apol1_ref_matrix.png" width="900">

On the right build every single-base REF sits on the diagonal; on the wrong one the counts follow base composition, as for unrelated sequence.

What happens when the build is assumed instead of checked (`--build GRCh38` on the GRCh37 file): the coordinates are about 400 kb off on chr22 and **all 1,431 alleles land in *CACNG2***, a calcium-channel gene with no relation to the kidney-disease risk variants in *APOL1*. The reverse error puts all 2,051 NYGC alleles in *RBFOX2*. Nothing crashes; every row just names the wrong gene. With `--genes` for both builds the report shows both readings side by side:

<img src="docs/img/apol1_build_map.png" width="900">

### 4️⃣ A chloroplast from GenBank, and a sample sheet

**Data:** *Arabidopsis thaliana* chloroplast genome (NC_000932) as GenBank, with NCBI's protein FASTA; the 1000 Genomes phase 3 sample panel. Reports: [`examples/chloroplast_genbank`](examples/chloroplast_genbank/biodataforge_annotation.md), [`examples/1000g_panel`](examples/1000g_panel/biodataforge_tidy.md), [`examples/inspect_all`](examples/inspect_all/biodataforge_inspect.md), [`examples/conversions`](examples/conversions).

<img src="docs/img/chloroplast_cds.png" width="820">

84 of 85 CDS translate to exactly NCBI's protein. The exception is *ndhD*, whose ACG start codon is converted to AUG by RNA editing; NCBI writes Met at position 1 and BioDataForge reports the difference as *first residue only*. *rps12* is assembled by trans-splicing: its first exon sits on the minus strand at 69.6 kb and the other two in the inverted repeats (98.8 kb and, for the second copy, 140.6 kb). BioDataForge keeps the GenBank part order, flags both records as trans-spliced and still produces NCBI's protein for each. The record converts to GFF3, GTF, BED12, spliced CDS and proteins ([`examples/conversions`](examples/conversions)).

The 1000 Genomes panel looks like a clean four-column file but its header has six cells: two trailing empty columns, which `pandas.read_csv` turns into `Unnamed: 4` and `Unnamed: 5`. `tidy` drops them and reports it. `inspect` over every committed input finds no errors and three warnings (the 183 phase disagreements and the two panel issues).

---

## 🧾 The reports

Every command writes one self-contained HTML file (figures and data embedded; it opens offline and can be mailed), the same content as Markdown, a JSON with every number, and the TSV tables. Each HTML report opens with **key findings** written from the data (green: fine, red: problem, amber: check), then the figures and tables behind them, sortable by any column and filterable when long, and ends with **how the tool was validated** against samtools, gffread, bcftools and bedtools (that check needs Linux tools, so its result travels inside the package) and the exact command, input SHA-256 and versions. Open any of [`examples/`](examples) in a browser to see them.

| command | figures |
|---|---|
| `contigs` | contig grid across sources, shared-sequence matrix, length × GC, **coordinate drift** of every same-name pair (substitutions and indels) |
| `annotation` | annotation at a glance (biotypes, exons, CDS length), translation status per FASTA, proteins identical across FASTA files, every CDS on its chromosome, position of the first premature stop |
| `variants` | REF concordance per build, **REF × reference base matrix**, **gene models of each build under the variants**, call-set profile (allele types, indel lengths, frequency spectrum), normalisation actions, region classes |
| `tidy` / `inspect` | completeness of every original column, category counts; issues per file by severity |

---

## ✅ Validation

`python scripts/validate.py` ([`docs/validation.md`](docs/validation.md)), on the committed data plus full GRCh37/GRCh38 chr22 and 10 Mb of both chr22 call sets (`fetch_data.py --validation`):

| Check | Result |
|---|---|
| **samtools faidx / dict**, 11 FASTA files (yeast ×4, chr22 ×2, chrM ×5) | `.fai` identical for all; MD5 17/17, 18/18, 1/1… = `samtools dict` M5 |
| **GA4GH refget** published digests | yeast chrI `lZyxiD_ByprhOUzrR1o1bq0ezO_1gkrn` and `ACGT` identical |
| **gffread -x / -y** | spliced CDS identical for the yeast GTF (6,692), for BioDataForge's own GFF3, GTF and BED12 output and their read-back (6,692 each), hg38 refGene (73), Ensembl refFlat via GFF3 (213), GenBank chloroplast (83) and pPCP1 (10); proteins identical for 6,664 nuclear yeast genes; Biopython translation 6,692/6,692 |
| **NCBI proteins** | NC_000932 84/85 (*ndhD* RNA editing, above), NC_005816 10/10 |
| **`bcftools norm -m -any -f`** | phase 3, 10 Mb: 308,792 → 310,472 records (1,580 split, 28 left-shifted, 414 trimmed); NYGC 30x 10 Mb: 473,183; both 40 kb windows; **identical, including INFO and genotypes**. 58,600 indels re-spelled at their right-most equivalent position all returned to the original spelling |
| **bedtools intersect** | 473,183 variants against hg38 RefSeq: 53,420 inside a transcript and 1,998 inside a CDS, same sets |

The 60 tests (no external tools needed) cover digests and the `.fai` on Windows line endings and gzip, every annotation reader and writer on a toy genome with known answers (both strands, phases, stop codons peeled and joined, 0- and 1-based starts), translation statuses and genetic codes, multi-allelic splitting with Number=A/R/G fields, left-alignment cases from Tan et al., build detection, substitution and indel counts between contig versions (synthetic and hg19 chrM), the report blocks, region classes, table tidying and spreadsheet gene names, every command end to end, a non-UTF-8 locale, LF output, and the headline numbers of the committed examples.

---

## 🚀 How to run (Windows / PowerShell)

Open a terminal **in the repository folder** and activate the environment from the root README:

```powershell
cd X:\bioinfo-challenge-git
.\.venv\Scripts\Activate.ps1
pip install --no-deps -e 09-biodataforge   # once, to add the biodataforge command

pytest 09-biodataforge\tests -q             # should end with "60 passed"

cd 09-biodataforge
# which build is each VCF on, and which genes do the variants hit?
biodataforge variants data\human_chr22\phase3_chr22_APOL1_40kb.vcf.gz data\human_chr22\nygc30x_chr22_APOL1_40kb.sites.vcf.gz `
  --fasta GRCh37=data\human_chr22\GRCh37_22_two_windows.fa --fasta GRCh38=data\human_chr22\GRCh38_chr22_two_windows.fa `
  --genes GRCh37=data\human_chr22\Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz --genes GRCh38=data\human_chr22\UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz `
  --allow-name-match -o results\apol1
start results\apol1\biodataforge_variants.html

# five mitochondrial references
biodataforge contigs (Get-ChildItem data\human_mt\*.fa).FullName -o results\chrM
start results\chrM\biodataforge_contigs.html

# a GenBank record: translate, compare with NCBI proteins, convert
biodataforge annotation data\genbank\NC_000932.gb --proteins data\genbank\NC_000932.faa -o results\chloroplast
biodataforge convert data\genbank\NC_000932.gb --to gff3 -o results\NC_000932.gff3

# tidy a table, inspect anything
biodataforge tidy data\tables\1000g_phase3.panel -o results\panel
biodataforge inspect data\human_chr22\* --fasta GRCh38=data\human_chr22\GRCh38_chr22_two_windows.fa -o results\inspect

# the yeast case study needs three more FASTA files (~37 MB from iGenomes on AWS)
python scripts\fetch_data.py
biodataforge contigs Ensembl_R64=data\yeast\Ensembl_R64-1-1.fa.gz UCSC_sacCer3=data\large\UCSC_sacCer3.fa NCBI_build3.1=data\large\iGenomes_NCBI_build3.1.fa Ensembl_EF2=data\large\Ensembl_EF2.fa -o results\yeast
biodataforge annotation data\yeast\Ensembl_R64-1-1.genes.gtf.gz --fasta Ensembl_R64=data\yeast\Ensembl_R64-1-1.fa.gz --fasta Ensembl_EF2=data\large\Ensembl_EF2.fa --mito-code 3 -o results\yeast_genes
```

Labels are optional (`LABEL=PATH`; the file name is used otherwise). Useful options: `--alias alias.tsv` or an NCBI `*_assembly_report.txt`, `--allow-name-match`, `--build GRCh38`, `--no-split`, `--code 11`, `--mito-code 3`, `--plastid-code 11`, `--rename alias.tsv` (convert), `--no-plots`, `--name "…"`. On Linux/macOS: `make demo`, `make validate` (needs samtools, bcftools, gffread, bedtools; use WSL on Windows), `make card`.

### Input formats

* **FASTA** (plain or `.gz`, any line width; `name:start-end` headers are treated as windows of a larger contig)
* **GFF3**, **GTF** (stop codon outside the CDS), **BED** 3–12 columns, **genePred / refFlat** (UCSC), **GenBank** (`.gb`, `.gbk`; joins, complements, `transl_table`, trans-splicing)
* **VCF** 4.x (plain or bgzip; symbolic and `*` alleles are kept but not normalised)
* **tables**: TSV, CSV, semicolon or whitespace-separated, detected from the content

---

## 📁 Layout

```
09-biodataforge/
├── src/biodataforge/
│   ├── io.py          format sniffing, gzip, line endings, reproducible output
│   ├── seqs.py        streaming FASTA scan: MD5, refget, .fai; region windows
│   ├── contigs.py     sequence-based matching, aliases, name heuristics
│   ├── features.py    GFF3 / GTF / BED / genePred / GenBank → one transcript model, and back
│   ├── translate.py   CDS extraction, genetic codes, translation checks
│   ├── variants.py    VCF reading, REF concordance, split, normalise, tidy
│   ├── regions.py     variant → gene and region class
│   ├── tables.py      table cleaning, spreadsheet gene names
│   ├── plots.py · report.py · pipeline.py · cli.py
├── data/              yeast, human chrM, chr22 windows and VCFs, GenBank, a panel, SOURCES.md
├── examples/          the reports above (HTML, Markdown, JSON, TSV, PNG) and conversions
├── scripts/           fetch_data.py · validate.py · make_card.py
├── docs/              validation.md, figures
└── tests/             60 tests
```

---

## ⚠️ Limits

* Variant annotation stops at the region class (CDS, UTR, exon, intron, upstream/downstream 2 kb, intergenic); there is no amino-acid consequence. Use VEP or SnpEff for that, on a VCF whose build has been checked here.
* Normalisation needs the reference sequence around each variant; with the two-window FASTA excerpts, variants outside the windows are left as they are and reported.
* Symbolic alleles (`<DEL>`, `<CNV>`), breakends and gVCF blocks are passed through, not normalised.
* Build detection needs at least a few dozen SNVs; it tells which of the FASTA files you supplied fits, not which build exists in the world.
* GFF3 features other than gene/transcript/exon/CDS/UTR are kept in GFF3 passthrough but not modelled; GenBank features other than gene/mRNA/CDS/RNA are ignored.
* The spreadsheet-gene table covers the 1-Mar…/2-Sep… families renamed by HGNC in 2019–2020 (Zeeberg et al. 2004, Ziemann et al. 2016, Bruford et al. 2020); it flags candidates, it does not rewrite a column on its own.
* Liftover between builds is out of scope: BioDataForge tells you that the builds differ, not how to convert.

## 📚 References

Tan, Abecasis & Kang 2015, *Bioinformatics* 31:2202 (variant normalisation) · Danecek et al. 2021, *GigaScience* 10:giab008 (samtools, bcftools) · Pertea & Pertea 2020, *F1000Research* 9:304 (gffread) · Quinlan & Hall 2010, *Bioinformatics* 26:841 (bedtools) · Yates et al. 2021, *Bioinformatics* 37:3401 (GA4GH refget) · Wagner et al. 2021, *Cell Genomics* 1:100027 (GA4GH VRS) · Danecek et al. 2011, *Bioinformatics* 27:2156 (VCF) · Engel et al. 2014, *G3* 4:389 (S288C R64) · Andrews et al. 1999, *Nat Genet* 23:147 (rCRS) · The 1000 Genomes Project Consortium 2015, *Nature* 526:68 · Byrska-Bishop et al. 2022, *Cell* 185:3426 (1000G 30x) · Genovese et al. 2010, *Science* 329:841 (APOL1) · Sato et al. 1999, *DNA Res* 6:283 (*A. thaliana* chloroplast) · Zeeberg et al. 2004, *BMC Bioinformatics* 5:80 · Ziemann, Eren & El-Osta 2016, *Genome Biol* 17:177 · Bruford et al. 2020, *Nat Genet* 52:754 · Cock et al. 2009, *Bioinformatics* 25:1422 (Biopython) · Illumina iGenomes

## 📄 License

MIT · Chaves
