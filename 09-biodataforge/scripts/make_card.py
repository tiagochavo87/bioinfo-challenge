# Generates docs/img/biodataforge_card.png and copies the README figures.
# Run from 09-biodataforge/ after `make demo` and `make validate`.
import csv
import json
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402


def load(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


fit = {r["fasta"]: r for r in tsv("examples/yeast_annotation/assembly_fit.tsv")}
conc = tsv("examples/apol1_two_builds/ref_concordance.tsv")
wrong = tsv("examples/apol1_wrong_build/genes.tsv")
chloro = load("examples/chloroplast_genbank/biodataforge_annotation.json")
val = load("docs/validation.json") if Path("docs/validation.json").exists() else None

Path("docs/img").mkdir(parents=True, exist_ok=True)
for src, dst in [("yeast_assemblies/plots/contig_grid.png", "yeast_contig_grid.png"),
                 ("yeast_annotation/plots/cds_map.png", "yeast_cds_map.png"),
                 ("yeast_annotation/plots/assembly_fit.png", "yeast_assembly_fit.png"),
                 ("human_mitochondrion/plots/contig_grid.png", "human_mt_grid.png"),
                 ("apol1_two_builds/plots/ref_concordance.png", "apol1_concordance.png"),
                 ("apol1_two_builds/plots/regions.png", "apol1_regions.png"),
                 ("chloroplast_genbank/plots/cds_map.png", "chloroplast_cds.png"),
                 ("yeast_assemblies/plots/drift.png", "yeast_drift.png"),
                 ("human_mitochondrion/plots/drift.png", "human_mt_drift.png"),
                 ("yeast_annotation/plots/stop_positions.png", "yeast_stop_positions.png"),
                 ("apol1_two_builds/plots/build_map.png", "apol1_build_map.png"),
                 ("apol1_two_builds/plots/ref_matrix.png", "apol1_ref_matrix.png")]:
    if Path(f"examples/{src}").exists():
        shutil.copy(f"examples/{src}", f"docs/img/{dst}")

plt.rcParams["font.family"] = "DejaVu Sans"
BG, P, INK, MUT, RED, BLUE, ORANGE, GREEN = "#f3f0fa", "#5b3fa8", "#1c1530", "#5d5670", "#e4572e", "#257de0", "#f2a600", "#2a9d8f"
fig = plt.figure(figsize=(12, 6.75), dpi=150)
fig.patch.set_facecolor(BG)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 120)
ax.set_ylim(0, 67.5)
ax.axis("off")


def box(x, y, w, h, fc="white", ec="#d9d0ef", r=1.6, lw=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))


box(4, 58, 22, 5.5, fc="#d9d0ef", ec="none", r=2.7)
ax.text(15, 60.75, "PROJECT 09 / 10", ha="center", va="center", fontsize=12, color=P, fontweight="bold")
ax.text(4, 51.5, "BioDataForge", fontsize=36, fontweight="bold", color=INK, va="center")
ax.text(116, 51.2, "same name, same sequence? check, don't assume", fontsize=14, color=P, va="center",
        style="italic", ha="right")
ax.text(4, 45.5, "FASTA · GenBank · GFF3 · GTF · BED · genePred · VCF · tables  ·  contigs matched by sequence "
                 "digest, annotations by translation, VCFs by REF allele", fontsize=11, color=MUT, va="center")
ef2 = fit["Ensembl_EF2"]
p3 = next(r for r in conc if r["vcf"].startswith("phase3") and r["reference"] == "GRCh38")
diff = chloro["reference_differs"][0] if chloro["reference_differs"] else None
tiles = [(f"{float(ef2['ok_percent']):.0f} %", "of yeast CDS intact on the older\nassembly with the same names", RED),
         ("16,571 bp", "hg19 'chrM' is not the rCRS\nthat b37 calls 'MT' (16,569 bp)", ORANGE),
         (f"{float(p3['match_percent']):.0f} %", "REF match of GRCh37 variants\nread on GRCh38 (chance ~25 %)", BLUE),
         ("183", "yeast genes whose GTF phase\ncolumn disagrees with the CDS", GREEN)]
for i, (v, lab, c) in enumerate(tiles):
    x = 4 + i * 28.5
    box(x, 28, 26, 13)
    ax.add_patch(FancyBboxPatch((x, 39.6), 26, 1.4, boxstyle="round,pad=0,rounding_size=0.7", fc=c, ec="none"))
    ax.text(x + 13, 35.6, v, ha="center", va="center", fontsize=23, fontweight="bold", color=c)
    ax.text(x + 13, 30.9, lab, ha="center", va="center", fontsize=8.4, color=MUT, linespacing=1.3)

box(4, 3, 40, 22.5)
iax = fig.add_axes([0.045, 0.06, 0.32, 0.3])
iax.imshow(mpimg.imread("examples/yeast_annotation/plots/cds_map.png"), aspect="auto")
iax.axis("off")
box(46.5, 3, 69.5, 22.5, fc="#e6e0f5")
ax.text(49, 22.4, "Biological highlights", fontsize=13.5, fontweight="bold", color=INK)
items = ["Ensembl, UCSC and NCBI yeast FASTA: one sequence set, two naming systems",
         f"R64 genes on Ensembl 60's assembly (EF2): {int(ef2['ok']):,} of {int(ef2['coding_transcripts']):,} CDS survive; "
         "only MT is unchanged",
         "yeast mito genes need code 3 (TGA = Trp); FLO8 keeps the S288C nonsense codon",
         (f"chloroplast ndhD starts with {diff['start_codon']}: RNA editing makes the AUG NCBI shows"
          if diff else "chloroplast proteins identical to NCBI's"),
         f"APOL1 variants assumed to be GRCh38 land in {wrong[0]['gene'] if wrong else '?'} instead",
         "identical to samtools, gffread, bcftools norm and bedtools" if val else "validated against reference tools"]
for j, t in enumerate(items):
    ax.text(49, 18.6 - j * 2.75, "• " + t, fontsize=9.0, color=INK)
ax.text(116, 0.8, "Python · Biopython · pandas · NumPy · matplotlib", ha="right", fontsize=9, color=MUT)
fig.savefig("docs/img/biodataforge_card.png", facecolor=BG)
print("docs/img/biodataforge_card.png")
