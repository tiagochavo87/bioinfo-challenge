# Generates docs/img/proteinstability_card.png and copies the README figures.
# Run from 08-proteinstability/ after `make demo` and `make validate`.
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


hum = load("examples/human_proteome/proteinstability_report.json")["summary"]
fam = {r["column"]: r for r in tsv("examples/growth_temperature/family_summary.tsv")}
cor = {r["column"]: r for r in tsv("examples/growth_temperature/trait_correlations.tsv")}
sv = {r["organism"]: r for r in tsv("examples/meltome_tm/stable_vs_unstable.tsv")}
per = {r["proteome"]: r for r in tsv("examples/growth_temperature/proteomes.tsv")}

Path("docs/img").mkdir(parents=True, exist_ok=True)
for src, dst in [("human_proteome/plots/virtual_gel.png", "human_gel.png"),
                 ("human_proteome/plots/distributions.png", "human_distributions.png"),
                 ("human_proteome/plots/instability_drivers.png", "instability_drivers.png"),
                 ("growth_temperature/plots/trait_trends.png", "temperature_trends.png"),
                 ("growth_temperature/plots/shared_families.png", "shared_families.png"),
                 ("growth_temperature/plots/indices_by_proteome.png", "indices_by_proteome.png"),
                 ("growth_temperature/plots/pi_landscape.png", "pi_landscape.png"),
                 ("growth_temperature/plots/composition_heatmap.png", "composition_heatmap.png"),
                 ("meltome_tm/plots/tm_by_instability.png", "tm_by_instability.png"),
                 ("meltome_tm/plots/tm_correlations.png", "tm_correlations.png"),
                 ("meltome_tm/plots/tm_prediction.png", "tm_prediction.png"),
                 ("meltome_tm/plots/residue_tm.png", "residue_tm.png"),
                 ("four_human_proteins/plots/protein_P04637.png", "protein_p53.png"),
                 ("bacteriorhodopsin/plots/protein_P02945.png", "protein_bacteriorhodopsin.png")]:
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
ax.text(15, 60.75, "PROJECT 08 / 10", ha="center", va="center", fontsize=12, color=P, fontweight="bold")
ax.text(4, 51.5, "ProteinStability", fontsize=36, fontweight="bold", color=INK, va="center")
ax.text(66, 51.2, "what a sequence says about a protein's resilience", fontsize=14, color=P, va="center", style="italic")
n_prot = sum(int(r["proteins"]) for r in per.values())
ax.text(4, 45.5, f"{n_prot:,} Swiss-Prot proteins from 16 organisms (8 to 100 °C) · 15,761 measured melting "
                 "temperatures · ExPASy-exact", fontsize=11.5, color=MUT, va="center")
iv = fam["ivywrel"]
tiles = [(f"{100 * hum['unstable_fraction']:.0f} %", "of human proteins have II ≥ 40", RED),
         (f"{int(iv['families_rising'])}/{int(iv['families'])}", "families: IVYWREL rises with heat", ORANGE),
         (f"{float(per['hsal']['pi']):.2f}", "median pI of the salt-loving archaeon", BLUE),
         (f"{float(sv['human']['difference (C)']):+.1f} °C", "human Tm, II < 40 vs ≥ 40", GREEN)]
for i, (v, lab, c) in enumerate(tiles):
    x = 4 + i * 28.5
    box(x, 28, 26, 13)
    ax.add_patch(FancyBboxPatch((x, 39.6), 26, 1.4, boxstyle="round,pad=0,rounding_size=0.7", fc=c, ec="none"))
    ax.text(x + 13, 35.2, v, ha="center", va="center", fontsize=23, fontweight="bold", color=c)
    ax.text(x + 13, 30.6, lab, ha="center", va="center", fontsize=8.6, color=MUT)

box(4, 3, 40, 22.5)
iax = fig.add_axes([0.045, 0.06, 0.32, 0.3])
iax.imshow(mpimg.imread("examples/human_proteome/plots/virtual_gel.png"), aspect="auto")
iax.axis("off")
box(46.5, 3, 69.5, 22.5, fc="#e6e0f5")
ax.text(49, 22.4, "Biological highlights", fontsize=13.5, fontweight="bold", color=INK)
items = [f"human pI is bimodal (peaks near {hum['acidic_mode']:.1f} and {hum['basic_mode']:.1f}), almost empty at pH 7.4",
         f"charged residues track growth temperature across proteomes (ρ = {float(cor['charged']['spearman_rho']):.2f})",
         f"within 230 shared families, CvP bias rises in {int(fam['cvp_bias']['families_rising'])} and the "
         f"instability index in only {int(fam['instability']['families_rising'])}",
         f"human proteins with II < 40 melt {float(sv['human']['difference (C)']):.1f} °C higher; "
         f"in B. subtilis and yeast there is no difference",
         "composition predicts at most a quarter of measured Tm (cross-validated)",
         "MW, GRAVY, aliphatic index and formula identical to ExPASy for 47 test proteins"]
for j, t in enumerate(items):
    ax.text(49, 18.6 - j * 2.75, "• " + t, fontsize=9.0, color=INK)
ax.text(116, 0.8, "Python · NumPy · SciPy · pandas · scikit-learn · matplotlib", ha="right", fontsize=9, color=MUT)
fig.savefig("docs/img/proteinstability_card.png", facecolor=BG)
print("docs/img/proteinstability_card.png")
