# Generates docs/img/promoterscan_card.png and copies README figures.
# Run from 07-promoterscan/ after `make demo` and `make validate`.
import json
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402


def load(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


an = load("examples/hg38_promoters/promoterscan_report.json")
cg = load("examples/hg38_cpg_islands_tj/promoterscan_cpg.json") if Path("examples/hg38_cpg_islands_tj").exists() else None
val = load("docs/validation.json") if Path("docs/validation.json").exists() else None

Path("docs/img").mkdir(parents=True, exist_ok=True)
for src, dst in [("hg38_promoters/plots/cpg_classes.png", "cpg_classes.png"),
                 ("hg38_promoters/plots/tss_profiles.png", "tss_profiles.png"),
                 ("hg38_promoters/plots/enrichment_volcano.png", "enrichment.png"),
                 ("hg38_promoters/plots/positional_heatmap.png", "positional_heatmap.png"),
                 ("hg38_promoters/plots/key_motifs_by_position.png", "key_motifs_by_position.png"),
                 ("hg38_promoters/plots/key_motif_logos.png", "key_motif_logos.png"),
                 ("hg38_promoters/plots/hcp_vs_lcp_motifs.png", "hcp_vs_lcp.png"),
                 ("hg38_promoters/plots/gene_promoters.png", "gene_promoters.png"),
                 ("six_promoters_scan/plots/site_map.png", "site_map.png"),
                 ("chr21_cpg_islands_ggf/plots/track_chr21.png", "chr21_track.png"),
                 ("hg38_cpg_islands_tj/plots/islands.png", "hg38_islands.png"),
                 ("hg38_cpg_islands_tj/plots/density.png", "hg38_density.png"),
                 ("hg38_cpg_islands_tj/plots/tss_overlap.png", "hg38_tss_overlap.png")]:
    if Path(f"examples/{src}").exists():
        shutil.copy(f"examples/{src}", f"docs/img/{dst}")

plt.rcParams["font.family"] = "DejaVu Sans"
BG, P, INK, MUT, RED, BLUE, ORANGE = "#e9f6f4", "#1f7a70", "#0b2b28", "#4b6360", "#e4572e", "#257de0", "#f2a600"
fig = plt.figure(figsize=(12, 6.75), dpi=150)
fig.patch.set_facecolor(BG)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 120)
ax.set_ylim(0, 67.5)
ax.axis("off")


def box(x, y, w, h, fc="white", ec="#bfe3de", r=1.6, lw=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))


box(4, 58, 22, 5.5, fc="#bfe3de", ec="none", r=2.7)
ax.text(15, 60.75, "PROJECT 07 / 10", ha="center", va="center", fontsize=12, color=P, fontweight="bold")
ax.text(4, 51.5, "PromoterScan", fontsize=38, fontweight="bold", color=INK, va="center")
ax.text(62, 51.2, "what sits in front of a gene?", fontsize=17, color=P, va="center", style="italic")
ax.text(4, 45.5, f"{an['promoters']:,} human promoters (hg38, RefSeq) · {an['motifs']} JASPAR 2024 motifs · "
                 "CpG islands genome-wide · NumPy + SciPy", fontsize=12, color=MUT, va="center")

# decoration: a TATA logo-like stack
rng = np.random.default_rng(3)
for i, (b, c) in enumerate(zip("TATAAA", [RED, "#00b894", RED, "#00b894", "#00b894", "#00b894"])):
    ax.text(101 + 2.6 * i, 55, b, fontsize=24 + 6 * (i in (1, 3)), fontweight="bold", color=c, ha="center",
            va="bottom")
ax.annotate("", xy=(117, 53.5), xytext=(100, 53.5), arrowprops={"arrowstyle": "-|>", "color": INK, "lw": 1.6})
ax.text(108.5, 51.6, "-30 bp", ha="center", fontsize=9, color=MUT)

cls = an["classes"]
n = an["promoters"]
tata = an.get("tata_window_pct") or {}
import csv  # noqa: E402

with open("examples/hg38_promoters/motif_positions.tsv", encoding="utf-8") as fh:
    tbp = next((r for r in csv.DictReader(fh, delimiter="\t") if r["tf"] == "TBP"), None)
if tbp:
    tbp = {"peak": float(tbp["peak"]), "enrichment": float(tbp["enrichment"])}
tiles = [(f"{100 * cls.get('HCP', 0) / n:.0f} %", "of promoters are CpG-rich (HCP)", P),
         (f"{tata.get('LCP', 0):.1f} | {tata.get('HCP', 0):.1f} %", "TATA box at -30: LCP | HCP promoters", RED),
         (f"{an['enriched']}", f"of {an['motifs']} motifs enriched over shuffles", BLUE),
         ((f"{val['scores']['max_abs_diff']:.0e}" if val else "–"), "max score difference vs Biopython", ORANGE)]
for i, (v, lab, c) in enumerate(tiles):
    x = 4 + i * 28.5
    box(x, 28, 26, 13)
    ax.add_patch(FancyBboxPatch((x, 39.6), 26, 1.4, boxstyle="round,pad=0,rounding_size=0.7", fc=c, ec="none"))
    ax.text(x + 13, 35.2, v, ha="center", va="center", fontsize=23, fontweight="bold", color=c)
    ax.text(x + 13, 30.6, lab, ha="center", va="center", fontsize=8.6, color=MUT)

box(4, 3, 40, 22.5)
img = mpimg.imread("examples/hg38_promoters/plots/tss_profiles.png")
iax = fig.add_axes([0.045, 0.06, 0.32, 0.3])
iax.imshow(img, aspect="auto")
iax.axis("off")

box(46.5, 3, 69.5, 22.5, fc="#d5efeb")
ax.text(49, 22.4, "Biological highlights", fontsize=13.5, fontweight="bold", color=INK)
pos = {r["tf"]: r for r in an["top_positional"]}
items = [f"CpG o/e splits promoters in two: {cls.get('HCP', 0):,} high-CpG vs {cls.get('LCP', 0):,} low-CpG",
         (f"TBP sites pile up at {tbp['peak']:+.0f} bp, {tbp['enrichment']:.1f}x their neighbourhood" if tbp else
          "TBP sites pile up about 30 bp upstream of the TSS"),
         "NF-Y (CCAAT) peaks at -60, GC boxes at -30, ETS and NRF1 on the TSS, YY1 at +19",
         "low-CpG promoters carry the TATA box; CpG-island promoters rely on GC boxes, ETS and NRF1",
         (f"{cg['tss_overlap'][0]['pct']:.0f} % of gene starts sit at a CpG island vs "
          f"{cg['tss_overlap'][1]['pct']:.0f} % of random positions ({cg['islands']:,} islands, hg38)") if cg and
         cg.get("tss_overlap") else "CpG islands mark most gene starts",
         "repeats are masked, so transposons do not pass for promoter elements"]
for j, t in enumerate(items):
    ax.text(49, 18.6 - j * 2.75, "• " + t, fontsize=9.2, color=INK)
ax.text(116, 0.8, "Python · NumPy · SciPy · Biopython · pandas · matplotlib", ha="right", fontsize=9, color=MUT)
fig.savefig("docs/img/promoterscan_card.png", facecolor=BG)
print("docs/img/promoterscan_card.png")
