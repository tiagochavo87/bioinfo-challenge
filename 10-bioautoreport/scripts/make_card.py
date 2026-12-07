# Generates docs/img/bioautoreport_card.png and copies the README figures.
# Run from 10-bioautoreport/ after `make demo`.
import json
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

from bioautoreport.provenance import shell_safe  # noqa: E402


def load(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


col = load("examples/toolbox/bioautoreport_collect.json")
grp = load("examples/1000g_samples/bioautoreport_table.json")

Path("docs/img").mkdir(parents=True, exist_ok=True)
for src, dst in [("toolbox/plots/lineage.png", "lineage.png"), ("toolbox/plots/provenance.png", "provenance.png"),
                 ("toolbox/plots/versions.png", "versions.png"), ("toolbox/plots/inputs.png", "inputs.png"),
                 ("toolbox/plots/rerun.png", "rerun.png"), ("1000g_samples/plots/groups.png", "1000g_groups.png"),
                 ("1000g_samples/plots/correlations.png", "1000g_correlations.png"),
                 ("chloroplast_omega/plots/groups.png", "chloroplast_omega_groups.png"),
                 ("chloroplast_omega/plots/target.png", "chloroplast_omega_target.png")]:
    if Path(f"examples/{src}").exists():
        shutil.copy(f"examples/{src}", f"docs/img/{dst}")

s = col["summary"]
runs = col["runs"]
rr = col.get("rerun", [])
done = [r for r in rr if r["status"] == "rerun"]
same = [r for r in done if r["verdict"] in ("identical", "reproduced (within tolerance)")]
recorded = [r for r in runs if r["command_source"] == "recorded"]
unsafe = sum(1 for r in recorded if not shell_safe(r["command"]))
het = next(r for r in grp["group_tests"] if r["column"] == "het")

plt.rcParams["font.family"] = "DejaVu Sans"
BG, P, INK, MUT, RED, BLUE, ORANGE, GREEN = "#f3f0fa", "#5b3fa8", "#1c1530", "#5d5670", "#e4572e", "#257de0", \
    "#f2a600", "#2a9d8f"
fig = plt.figure(figsize=(12, 6.75), dpi=150)
fig.patch.set_facecolor(BG)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 120)
ax.set_ylim(0, 67.5)
ax.axis("off")


def box(x, y, w, h, fc="white", ec="#d9d0ef", r=1.6, lw=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))


box(4, 58, 22, 5.5, fc="#d9d0ef", ec="none", r=2.7)
ax.text(15, 60.75, "PROJECT 10 / 10", ha="center", va="center", fontsize=12, color=P, fontweight="bold")
ax.text(4, 51.5, "BioAutoReport", fontsize=36, fontweight="bold", color=INK, va="center")
ax.text(116, 51.2, "a result you can't repeat is an anecdote", fontsize=14, color=P, va="center",
        style="italic", ha="right")
ax.text(4, 45.5, "one report over every analysis: results, data lineage by SHA-256, provenance gaps, replay scripts, "
                 "methods text, reruns compared value by value", fontsize=11, color=MUT, va="center")
tiles = [(f"{len(same)}/{len(done)}", "analyses re-run today give\nthe committed result", GREEN),
         (f"{s['inputs_match']}/{s['inputs']}", "input files still match their\nrecorded SHA-256 (rest not on disk)",
          BLUE),
         ("4 tools", "read the same chloroplast\nGenBank, stored 4 times", P),
         (f"{unsafe}/{len(recorded)}",
          "recorded commands a shell\nwould split or misread", RED)]
for i, (v, lab, c) in enumerate(tiles):
    x = 4 + i * 28.5
    box(x, 28, 26, 13)
    ax.add_patch(FancyBboxPatch((x, 39.6), 26, 1.4, boxstyle="round,pad=0,rounding_size=0.7", fc=c, ec="none"))
    ax.text(x + 13, 35.6, v, ha="center", va="center", fontsize=23, fontweight="bold", color=c)
    ax.text(x + 13, 31.0, lab, ha="center", va="center", fontsize=10, color=MUT, linespacing=1.4)

box(4, 3.5, 40, 22.5)
if Path("docs/img/lineage.png").exists():
    img = mpimg.imread("docs/img/lineage.png")
    h, w = img.shape[:2]
    iax = fig.add_axes([0.045, 0.065, 0.315, 0.31])
    iax.imshow(img, aspect="auto" if h / w > 1.4 else "equal")
    iax.axis("off")
box(47, 3.5, 69, 22.5, fc="#e6e0f5", ec="#d9d0ef")
ax.text(49.5, 22.5, "Highlights", fontsize=15, fontweight="bold", color=INK, va="center")
drift = [r for r in done if r["verdict"] == "numbers drift"]
bullets = [f"{s['runs']} reports of 9 tools read from their JSON into one page",
           f"{len(same)} of {len(done)} reruns match; {len(drift)} differ only after the 5th digit, no label changes",
           "GenoQC stores no command: rebuilt from its input and parameters",
           "GeneNetwork reads STRING names and aliases without a hash",
           f"1000 Genomes: African genomes carry the most heterozygous sites "
           f"(ε² {het['effect']:.2f})",
           "self-contained HTML · Markdown · JSON · TSV · replay.sh/.ps1 · methods.md"]
for i, b in enumerate(bullets):
    ax.text(49.5, 18.5 - i * 2.6, "• " + b, fontsize=10.5, color=INK, va="center")
ax.text(116, 1.6, "Python · pandas · NumPy · SciPy · matplotlib", fontsize=10, color=MUT, ha="right", va="center")
fig.savefig("docs/img/bioautoreport_card.png", facecolor=BG)
print("docs/img/bioautoreport_card.png")
