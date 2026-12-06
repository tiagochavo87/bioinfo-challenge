# Generates docs/img/phylocompare_card.png from the example reports. Run from 02-phylocompare/ after `make demo`.
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402


def load(name):
    with open(f"examples/{name}/phylocompare_report.json", encoding="utf-8") as fh:
        return json.load(fh)


mat = pd.read_csv("examples/methods_and_genes/rf_matrix.tsv", sep="\t", index_col=0)
nrf = pd.read_csv("examples/methods_and_genes/rf_normalized_matrix.tsv", sep="\t", index_col=0)
conv = pd.DataFrame(load("mrbayes_convergence")["by_file"]).groupby("kind")["mean"].mean()
ref = load("mrbayes_consensus")["reference"]
cmp_ = load("ml_vs_nj")

plt.rcParams["font.family"] = "DejaVu Sans"
BG, P, P2, INK, MUT, GREEN = "#f5f0ff", "#5b3fa8", "#8b6fd6", "#1f1440", "#6b5b95", "#2a9d8f"
fig = plt.figure(figsize=(12, 6.75), dpi=150)
fig.patch.set_facecolor(BG)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 120)
ax.set_ylim(0, 67.5)
ax.axis("off")


def box(x, y, w, h, fc="white", ec="#d9ccf5", r=1.6, lw=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))


box(4, 58, 22, 5.5, fc="#e6dcff", ec="none", r=2.7)
ax.text(15, 60.75, "PROJECT 02 / 10", ha="center", va="center", fontsize=12, color=P, fontweight="bold")
ax.text(4, 51.5, "PhyloCompare", fontsize=38, fontweight="bold", color=INK, va="center")
ax.text(60, 51.2, "Phylogenetic tree comparison", fontsize=17, color=P, va="center", style="italic")
ax.text(4, 45.5, "Pythonidae  ·  33 taxa  ·  mtDNA, Rawlings et al. 2008  ·  ML, MrBayes, BEAST, NJ gene trees",
        fontsize=12, color=MUT, va="center")

# small cladogram decoration
def Y(y):
    return 46 + (y - 42) * 0.68


def seg(x0, y0, x1, y1, c=P2):
    ax.plot([x0, x1], [Y(y0), Y(y1)], color=c, lw=3, solid_capstyle="round")
for (x, y0, y1) in [(100, 47, 61), (104, 44, 50), (104, 58, 64), (108, 42, 46), (108, 48, 52)]:
    seg(x, y0, x, y1)
for (x0, x1, y) in [(100, 104, 47), (100, 104, 61), (104, 108, 44), (104, 108, 50), (104, 113, 58), (104, 113, 64),
                    (108, 113, 42), (108, 113, 46), (108, 113, 48), (108, 113, 52)]:
    seg(x0, y, x1, y, "#b9a3ee" if x1 == 113 else P2)
for y in (42, 46, 48, 52, 58, 64):
    ax.add_patch(plt.Circle((113.8, Y(y)), 0.75, color=P))

tiles = [(f"{int(mat.loc['pythonidae_ml', 'pythonidae_beast_mcc'])}", "RF: ML vs BEAST tree", P),
         (f"{nrf.loc['pythonidae_ml', 'concatenated_nj']:.2f}", "normalized RF: ML vs NJ", P),
         (f"{conv['within']:.1f} ≈ {conv['between']:.1f}", "RF within vs between MCMC runs", GREEN),
         (f"{ref['splits_below_0.5']} / {ref['n_splits']}", "ML splits with posterior < 0.5", "#e4572e")]
for i, (v, lab, c) in enumerate(tiles):
    x = 4 + i * 28.5
    box(x, 28, 26, 13)
    ax.add_patch(FancyBboxPatch((x, 39.6), 26, 1.4, boxstyle="round,pad=0,rounding_size=0.7", fc=c, ec="none"))
    ax.text(x + 13, 35.2, v, ha="center", va="center", fontsize=24, fontweight="bold", color=c)
    ax.text(x + 13, 30.6, lab, ha="center", va="center", fontsize=10.5, color=MUT)

box(4, 3, 62, 22.5)
img = mpimg.imread("examples/ml_vs_nj/plots/tanglegram.png")
h, w = img.shape[:2]
crop = img[int(h * 0.035):int(h * 0.925), :]
iax = fig.add_axes([0.045, 0.055, 0.5, 0.31])
iax.imshow(crop, aspect="auto")
iax.axis("off")

box(68.5, 3, 47.5, 22.5, fc="#efe8ff")
ax.text(71, 22.4, "Biological highlights", fontsize=13.5, fontweight="bold", color=INK)
gene = nrf.loc["pythonidae_ml", ["CYTB_nj", "CR_nj", "12S_nj", "16S_nj"]]
items = ["ML and BEAST agree on every split",
         f"single genes: nRF {gene.min():.2f} (cytb) to {gene.max():.2f} (16S)",
         f"ML vs NJ: {cmp_['n_conflicting']} conflicting splits, around",
         "   Morelia boeleni and the Liasis group",
         "4 MrBayes runs sample the same tree space",
         "no genus label (Morelia, Liasis…) forms a clade"]
for j, s in enumerate(items):
    ax.text(71, 18.6 - j * 2.75, ("• " if not s.startswith("   ") else "") + s, fontsize=10.3, color=INK)
ax.text(116, 0.8, "Python · Biopython · NumPy · pandas · SciPy · matplotlib", ha="right", fontsize=9, color=MUT)
fig.savefig("docs/img/phylocompare_card.png", facecolor=BG)
