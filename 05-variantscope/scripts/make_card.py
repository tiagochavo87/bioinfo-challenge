# Generates docs/img/variantscope_card.png and copies README figures. Run from 05-variantscope/ after `make demo`.
import json
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402


def load(name):
    with open(f"examples/{name}/variantscope_report.json", encoding="utf-8") as fh:
        return json.load(fh)


sp, pops, ny = load("phase3_superpopulations"), load("phase3_populations"), load("nygc30x_sites")

for src, dst in [("phase3_superpopulations/plots/overview.png", "phase3_overview.png"),
                 ("phase3_superpopulations/plots/density.png", "phase3_density.png"),
                 ("phase3_superpopulations/plots/af_spectrum.png", "phase3_af_spectrum.png"),
                 ("phase3_superpopulations/plots/samples.png", "phase3_samples.png"),
                 ("phase3_superpopulations/plots/fst.png", "phase3_fst.png"),
                 ("phase3_populations/plots/pca.png", "populations_pca.png"),
                 ("phase3_populations/plots/top_differentiated.png", "populations_top_differentiated.png"),
                 ("nygc30x_sites/plots/qual_filter.png", "nygc_qual_filter.png"),
                 ("nygc30x_sites/plots/contexts96.png", "nygc_contexts96.png"),
                 ("nygc30x_sites/plots/indel_lengths.png", "nygc_indel_lengths.png")]:
    shutil.copy(f"examples/{src}", f"docs/img/{dst}")

plt.rcParams["font.family"] = "DejaVu Sans"
BG, P, INK, MUT, RED, GREEN = "#eef4fd", "#1d5fb8", "#0b1f3a", "#4b5d78", "#e4572e", "#008a17"
fig = plt.figure(figsize=(12, 6.75), dpi=150)
fig.patch.set_facecolor(BG)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 120)
ax.set_ylim(0, 67.5)
ax.axis("off")


def box(x, y, w, h, fc="white", ec="#cfe0f7", r=1.6, lw=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))


box(4, 58, 22, 5.5, fc="#cfe0f7", ec="none", r=2.7)
ax.text(15, 60.75, "PROJECT 05 / 10", ha="center", va="center", fontsize=12, color=P, fontweight="bold")
ax.text(4, 51.5, "VariantScope", fontsize=38, fontweight="bold", color=INK, va="center")
ax.text(57, 51.2, "what a VCF says about a region", fontsize=17, color=P, va="center", style="italic")
ax.text(4, 45.5, "1000 Genomes chr22 · 2 Mb around APOL1 · 2,504 genomes · 26 populations · pure Python, no htslib",
        fontsize=12, color=MUT, va="center")

# decoration: a stretch of genotypes, ref (light) and alt (dark) alleles
rng = np.random.default_rng(5)
for i in range(6):
    for j in range(14):
        c = P if rng.random() < 0.22 else "#cfe0f7"
        ax.add_patch(FancyBboxPatch((92 + j * 1.75, 53 + i * 1.6), 1.3, 1.1,
                                    boxstyle="round,pad=0,rounding_size=0.3", fc=c, ec="none"))

s3, sn = sp["summary"], ny["summary"]
fst = {(f["group_1"], f["group_2"]): f["fst_hudson"] for f in sp["fst"]}
g1 = next(f for f in pops["focus"] if f["id"] == "rs73885319")
tf = {t["filter"]: t["ts_tv"] for t in ny["tstv_by_filter"]}
low = min(v for k, v in tf.items() if k != "PASS")
tiles = [(f"{s3['records']:,}", "variant sites, 2,504 genomes", P),
         (f"{s3['ts_tv']:.2f}", "Ts/Tv, identical to bcftools", GREEN),
         (f"{fst[('AFR', 'EAS')]:.2f}", "Hudson Fst, AFR vs EAS", "#f47230"),
         (f"{tf['PASS']:.2f} | {low:.2f}", "Ts/Tv of PASS | VQSR-failed calls", RED)]
for i, (val, lab, c) in enumerate(tiles):
    x = 4 + i * 28.5
    box(x, 28, 26, 13)
    ax.add_patch(FancyBboxPatch((x, 39.6), 26, 1.4, boxstyle="round,pad=0,rounding_size=0.7", fc=c, ec="none"))
    ax.text(x + 13, 35.2, val, ha="center", va="center", fontsize=23, fontweight="bold", color=c)
    ax.text(x + 13, 30.6, lab, ha="center", va="center", fontsize=9.4, color=MUT)

box(4, 3, 40, 22.5)
img = mpimg.imread("examples/phase3_populations/plots/pca.png")
img = img[int(img.shape[0] * 0.09):, : img.shape[1] // 2]
iax = fig.add_axes([0.045, 0.06, 0.32, 0.3])
iax.imshow(img, aspect="auto")
iax.axis("off")

box(46.5, 3, 69.5, 22.5, fc="#dde9fa")
ax.text(49, 22.4, "Biological highlights", fontsize=13.5, fontweight="bold", color=INK)
grp = {g["group"]: g for g in sp["groups"]}
items = [f"APOL1 G1 (rs73885319): {g1['AF_YRI'] * 100:.0f}% of Yoruba chromosomes, 0% in Europe and East Asia",
         f"African genomes are the most diverse: π = {grp['AFR']['pi_per_kb']:.2f} per kb vs "
         f"{grp['EUR']['pi_per_kb']:.2f} (EUR) and {grp['EAS']['pi_per_kb']:.2f} (EAS)",
         f"{grp['AFR']['private_alleles']:,} alleles seen only in Africa, "
         f"{grp['EUR']['private_alleles']:,} only in Europe",
         f"{(sn['cpg_transition_fraction'] or 0) * 100:.0f}% of SNVs are C>T at CpG (30x call set, GRCh38 context)",
         "a 300 kb block (36.15–36.45 Mb) with 4–8× lower π and Tajima D ≈ −2.3 in every group",
         "40/40 checks identical to bcftools stats and scikit-allel"]
for j, s in enumerate(items):
    ax.text(49, 18.6 - j * 2.75, "• " + s, fontsize=9.4, color=INK)
ax.text(116, 0.8, "Python · NumPy · pandas · matplotlib · tabix over HTTP", ha="right", fontsize=9, color=MUT)
fig.savefig("docs/img/variantscope_card.png", facecolor=BG)
