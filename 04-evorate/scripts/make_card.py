# Generates docs/img/evorate_card.png and copies README figures. Run from 04-evorate/ after `make demo`.
import json
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402


def load(name):
    with open(f"examples/{name}/evorate_report.json", encoding="utf-8") as fh:
        return json.load(fh)["summary"]


cp, ly = load("chloroplast"), load("abalone_lysin")
genes = pd.read_csv("examples/chloroplast/genes.tsv", sep="\t").set_index("gene")

for src, dst in [("chloroplast/plots/omega_by_gene.png", "chloroplast_omega_by_gene.png"),
                 ("chloroplast/plots/omega_by_category.png", "chloroplast_omega_by_category.png"),
                 ("chloroplast/plots/dn_vs_ds.png", "chloroplast_dn_vs_ds.png"),
                 ("chloroplast/plots/methods.png", "chloroplast_methods.png"),
                 ("chloroplast/plots/windows_matK.png", "chloroplast_windows_matK.png"),
                 ("abalone_lysin/plots/omega_heatmap.png", "lysin_omega_heatmap.png"),
                 ("abalone_lysin/plots/omega_vs_ds.png", "lysin_omega_vs_ds.png"),
                 ("abalone_lysin/plots/windows.png", "lysin_windows.png")]:
    shutil.copy(f"examples/{src}", f"docs/img/{dst}")

plt.rcParams["font.family"] = "DejaVu Sans"
BG, P, P2, INK, MUT, RED = "#eefaf7", "#0f766e", "#14b8a6", "#0b2e2a", "#4b6b66", "#e4572e"
fig = plt.figure(figsize=(12, 6.75), dpi=150)
fig.patch.set_facecolor(BG)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 120)
ax.set_ylim(0, 67.5)
ax.axis("off")


def box(x, y, w, h, fc="white", ec="#c3ebe3", r=1.6, lw=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))


box(4, 58, 22, 5.5, fc="#c3ebe3", ec="none", r=2.7)
ax.text(15, 60.75, "PROJECT 04 / 10", ha="center", va="center", fontsize=12, color=P, fontweight="bold")
ax.text(4, 51.5, "EvoRate", fontsize=38, fontweight="bold", color=INK, va="center")
ax.text(40, 51.2, "dN/dS and the signature of selection", fontsize=17, color=P, va="center", style="italic")
ax.text(4, 45.5, "Nei-Gojobori · Li-Wu-Luo · codon-model ML + LRT  ·  79 chloroplast genes  ·  25 abalone lysins",
        fontsize=12, color=MUT, va="center")

# decoration: a balance, purifying (blue) vs positive (red)
ax.plot([100, 112], [60.5, 60.5], color=INK, lw=2)
ax.plot([106, 106], [55, 60.5], color=INK, lw=2)
ax.add_patch(FancyBboxPatch((97.5, 56.5), 5, 2.4, boxstyle="round,pad=0,rounding_size=0.6", fc="#257de0", ec="none"))
ax.add_patch(FancyBboxPatch((109.5, 57.6), 5, 2.4, boxstyle="round,pad=0,rounding_size=0.6", fc=RED, ec="none"))
ax.text(100, 54.6, "dN < dS", ha="center", fontsize=8, color=MUT)
ax.text(112, 55.7, "dN > dS", ha="center", fontsize=8, color=MUT)

tiles = [(f"{cp['median_omega']:.3f}", "median ω, Arabidopsis vs tobacco", P),
         (f"{cp['selection_counts'].get('purifying', 0)} / {cp['genes_analysed']}", "chloroplast genes, purifying selection",
          "#257de0"),
         (f"{ly['pairs_omega_gt_1']} / {ly['pairs']}", "abalone lysin pairs with ω > 1", RED),
         ("≤ 0.0001", "difference from PAML (NG86 and ML)", "#008a17")]
for i, (val, lab, c) in enumerate(tiles):
    x = 4 + i * 28.5
    box(x, 28, 26, 13)
    ax.add_patch(FancyBboxPatch((x, 39.6), 26, 1.4, boxstyle="round,pad=0,rounding_size=0.7", fc=c, ec="none"))
    ax.text(x + 13, 35.2, val, ha="center", va="center", fontsize=24, fontweight="bold", color=c)
    ax.text(x + 13, 30.6, lab, ha="center", va="center", fontsize=9.4, color=MUT)

box(4, 3, 40, 22.5)
img = mpimg.imread("examples/chloroplast/plots/omega_by_category.png")
iax = fig.add_axes([0.045, 0.06, 0.32, 0.3])
iax.imshow(img, aspect="auto")
iax.axis("off")

box(46.5, 3, 69.5, 22.5, fc="#d9f3ee")
ax.text(49, 22.4, "Biological highlights", fontsize=13.5, fontweight="bold", color=INK)
w = genes["omega"]
items = [f"photosystem II is the most constrained class; psbA: ω = {w['psbA']:.3f}, rbcL: {w['rbcL']:.3f}",
         f"the least constrained: ycf2 ({w['ycf2']:.2f}), ycf1, matK ({w['matK']:.2f}), accD ({w['accD']:.2f})",
         f"all genes concatenated: ω = {cp['concatenated']['ml_omega']:.2f}, no chloroplast gene with ω > 1",
         f"abalone sperm lysin: {ly['selection_counts'].get('positive', 0)} pairs with ω significantly > 1, "
         "all between close species",
         f"ω falls as divergence grows (median {ly['median_omega']:.2f} over all {ly['pairs']} pairs)",
         "ω > 1 along most of lysin among close relatives, except a conserved middle stretch"]
for j, s in enumerate(items):
    ax.text(49, 18.6 - j * 2.75, "• " + s, fontsize=9.4, color=INK)
ax.text(116, 0.8, "Python · Biopython · NumPy · SciPy · pandas · matplotlib", ha="right", fontsize=9, color=MUT)
fig.savefig("docs/img/evorate_card.png", facecolor=BG)
