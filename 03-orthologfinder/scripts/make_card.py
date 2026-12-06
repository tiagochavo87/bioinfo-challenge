# Generates docs/img/orthologfinder_card.png and copies README figures. Run from 03-orthologfinder/ after `make demo`.
import json
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402


def load(name, stem="orthologfinder_report"):
    with open(f"examples/{name}/{stem}.json", encoding="utf-8") as fh:
        return json.load(fh)["summary"]


cp, my, gr = load("chloroplast_rbh"), load("mycoplasma_rbh"), load("mycoplasma_groups", "orthologfinder_groups")

for src, dst in [("chloroplast_rbh/plots/gene_order.png", "chloroplast_gene_order.png"),
                 ("chloroplast_rbh/plots/status.png", "chloroplast_status.png"),
                 ("mycoplasma_rbh/plots/identity_coverage.png", "mycoplasma_identity_coverage.png"),
                 ("mycoplasma_rbh/plots/identity_sweep.png", "mycoplasma_identity_sweep.png"),
                 ("mycoplasma_rbh/plots/gene_order.png", "mycoplasma_gene_order.png"),
                 ("mycoplasma_groups/plots/occupancy.png", "mycoplasma_occupancy.png"),
                 ("mycoplasma_groups/plots/pairwise_identity.png", "mycoplasma_pairwise_identity.png")]:
    shutil.copy(f"examples/{src}", f"docs/img/{dst}")

plt.rcParams["font.family"] = "DejaVu Sans"
BG, P, P2, INK, MUT, ORANGE = "#eef6ff", "#1757ac", "#338ced", "#0e2340", "#4b6584", "#f47230"
fig = plt.figure(figsize=(12, 6.75), dpi=150)
fig.patch.set_facecolor(BG)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 120)
ax.set_ylim(0, 67.5)
ax.axis("off")


def box(x, y, w, h, fc="white", ec="#cce3fd", r=1.6, lw=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))


box(4, 58, 22, 5.5, fc="#cce3fd", ec="none", r=2.7)
ax.text(15, 60.75, "PROJECT 03 / 10", ha="center", va="center", fontsize=12, color=P, fontweight="bold")
ax.text(4, 51.5, "OrthologFinder", fontsize=38, fontweight="bold", color=INK, va="center")
ax.text(66, 51.2, "Reciprocal Best Hits", fontsize=17, color=P, va="center", style="italic")
ax.text(4, 45.5, "BLAST+ (native or Docker) · DIAMOND  ·  chloroplasts of Arabidopsis & tobacco  ·  4 Mycoplasma",
        fontsize=12, color=MUT, va="center")

# decoration: two "genomes" joined by reciprocal arrows
for k, y in enumerate((61, 55)):
    for i in range(6):
        ax.add_patch(FancyBboxPatch((96 + i * 3.4, y), 2.6, 2.2, boxstyle="round,pad=0,rounding_size=0.5",
                                    fc=P2 if k == 0 else ORANGE, ec="none", alpha=0.35 + 0.1 * i))
for i in (0, 2, 5):
    ax.annotate("", xy=(97.3 + i * 3.4, 57.4), xytext=(97.3 + i * 3.4, 60.8),
                arrowprops=dict(arrowstyle="<|-|>", color=INK, lw=1.4))

v = cp["validation"]
tiles = [(f"{cp['rbh_pairs']}", "RBH pairs, A. thaliana vs tobacco", P),
         (f"{v['precision']:.0%} / {v['recall']:.0%}", "precision / recall vs gene names", "#008a17"),
         (f"{my['rbh_pairs']}", "RBH pairs, two Mycoplasma species", P),
         (f"{gr['groups']['core_single_copy']}", "single-copy core, 4 Mycoplasma", ORANGE)]
for i, (val, lab, c) in enumerate(tiles):
    x = 4 + i * 28.5
    box(x, 28, 26, 13)
    ax.add_patch(FancyBboxPatch((x, 39.6), 26, 1.4, boxstyle="round,pad=0,rounding_size=0.7", fc=c, ec="none"))
    ax.text(x + 13, 35.2, val, ha="center", va="center", fontsize=24, fontweight="bold", color=c)
    ax.text(x + 13, 30.6, lab, ha="center", va="center", fontsize=9.6, color=MUT)

box(4, 3, 40, 22.5)
img = mpimg.imread("examples/chloroplast_rbh/plots/gene_order.png")
h, w = img.shape[:2]
iax = fig.add_axes([0.045, 0.055, 0.32, 0.31])
iax.imshow(img[int(h * 0.06):int(h * 0.93), :], aspect="auto")
iax.axis("off")

box(46.5, 3, 69.5, 22.5, fc="#ddeeff")
ax.text(49, 22.4, "Biological highlights", fontsize=13.5, fontweight="bold", color=INK)
items = [f"every A. thaliana chloroplast protein has an RBH partner in tobacco (median identity "
         f"{cp['rbh_identity']['median']:.0f}%)",
         f"{cp['rbh_tied']} pairs are tied hits: identical gene copies of the inverted repeat",
         f"chloroplast gene order is conserved (Spearman ρ = {cp['gene_order_spearman']:.2f})",
         f"Mycoplasma orthologs share only {my['rbh_identity']['median']:.0f}% identity (median) and gene",
         "   order is broken into short blocks: fast-evolving, rearranged genomes",
         "a 40% identity cut-off would drop about a third of the Mycoplasma RBH pairs"]
for j, s in enumerate(items):
    ax.text(49, 18.6 - j * 2.75, ("• " if not s.startswith("   ") else "") + s, fontsize=9.6, color=INK)
ax.text(116, 0.8, "Python · Biopython · pandas · NumPy · NetworkX · matplotlib · BLAST+", ha="right", fontsize=9,
        color=MUT)
fig.savefig("docs/img/orthologfinder_card.png", facecolor=BG)
