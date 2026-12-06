# Generates docs/img/genenetwork_card.png and copies README figures. Run from 06-genenetwork/ after `make demo`.
import json
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import networkx as nx  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402


def load(name, stem="genenetwork_report"):
    with open(f"examples/{name}/{stem}.json", encoding="utf-8") as fh:
        return json.load(fh)


fn, ph, cmp_ = load("string_essential"), load("physical_essential"), load("functional_vs_physical", "genenetwork_compare")

for src, dst in [("string_essential/plots/degree.png", "string_degree.png"),
                 ("string_essential/plots/hubs.png", "string_hubs.png"),
                 ("string_essential/plots/hub_network.png", "string_hub_network.png"),
                 ("string_essential/plots/centrality_correlation.png", "string_centrality_correlation.png"),
                 ("string_essential/plots/modules.png", "string_modules.png"),
                 ("string_essential/plots/roles.png", "string_roles.png"),
                 ("string_essential/plots/module_map.png", "string_module_map.png"),
                 ("string_essential/plots/network_essential.png", "essential_network.png"),
                 ("string_essential/plots/robustness.png", "string_robustness.png"),
                 ("string_essential/plots/geneset_auc.png", "essential_auc.png"),
                 ("string_essential/plots/geneset_degree_bins.png", "essential_degree_bins.png"),
                 ("functional_vs_physical/plots/degree_scatter.png", "functional_vs_physical.png"),
                 ("tp53_neighbourhood/plots/hub_network.png", "tp53_network.png")]:
    shutil.copy(f"examples/{src}", f"docs/img/{dst}")

plt.rcParams["font.family"] = "DejaVu Sans"
BG, P, INK, MUT, RED, GREEN, ORANGE = "#eef4fd", "#1d5fb8", "#0b1f3a", "#4b5d78", "#e4572e", "#008a17", "#f47230"
fig = plt.figure(figsize=(12, 6.75), dpi=150)
fig.patch.set_facecolor(BG)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 120)
ax.set_ylim(0, 67.5)
ax.axis("off")


def box(x, y, w, h, fc="white", ec="#cfe0f7", r=1.6, lw=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))


box(4, 58, 22, 5.5, fc="#cfe0f7", ec="none", r=2.7)
ax.text(15, 60.75, "PROJECT 06 / 10", ha="center", va="center", fontsize=12, color=P, fontweight="bold")
ax.text(4, 51.5, "GeneNetwork", fontsize=38, fontweight="bold", color=INK, va="center")
ax.text(60, 51.2, "which genes hold the network together?", fontsize=17, color=P, va="center", style="italic")
s = fn["summary"]
ax.text(4, 45.5, f"STRING v12 human interactome · {s['nodes']:,} genes · {s['edges']:,} high-confidence links · "
                 "NetworkX + SciPy", fontsize=12, color=MUT, va="center")

# decoration: a small scale-free graph
g = nx.barabasi_albert_graph(28, 1, seed=4)
pos = nx.spring_layout(g, seed=2)
for a, b in g.edges:
    ax.plot([104 + 9 * pos[a][0], 104 + 9 * pos[b][0]], [57 + 6 * pos[a][1], 57 + 6 * pos[b][1]], color="#9db9e3",
            lw=0.8, zorder=1)
for v in g:
    d = g.degree(v)
    ax.scatter(104 + 9 * pos[v][0], 57 + 6 * pos[v][1], s=12 + 14 * d, color=P if d >= 4 else "#cfe0f7",
               edgecolors="white", linewidths=0.6, zorder=2)

ess = {(t["background"], t["metric"]): t for t in fn["geneset_tests"]}
auc = ess[("non_essential", "degree")]["auc"]
enr = next(e for e in fn["geneset_hub_enrichment"] if e["background"] == "all other genes")
half = fn["half_life"]
tiles = [(f"{auc:.2f}", "degree AUC, essential vs non-essential", P),
         (f"{enr['fraction_of_set_that_are_hubs'] * 100:.0f}% | {enr['fraction_of_other_that_are_hubs'] * 100:.0f}%",
          "of essential | other genes are hubs", ORANGE),
         (f"{fn['modules_info']['modularity']:.2f}", f"modularity, {fn['modules_info']['modules']} Louvain modules", GREEN),
         ("13 / 13", "checks identical to igraph", RED)]
for i, (val, lab, c) in enumerate(tiles):
    x = 4 + i * 28.5
    box(x, 28, 26, 13)
    ax.add_patch(FancyBboxPatch((x, 39.6), 26, 1.4, boxstyle="round,pad=0,rounding_size=0.7", fc=c, ec="none"))
    ax.text(x + 13, 35.2, val, ha="center", va="center", fontsize=23, fontweight="bold", color=c)
    ax.text(x + 13, 30.6, lab, ha="center", va="center", fontsize=8.6, color=MUT)

box(4, 3, 40, 22.5)
img = mpimg.imread("examples/string_essential/plots/geneset_auc.png")
iax = fig.add_axes([0.045, 0.06, 0.32, 0.3])
iax.imshow(img, aspect="auto")
iax.axis("off")

box(46.5, 3, 69.5, 22.5, fc="#dde9fa")
ax.text(49, 22.4, "Biological highlights", fontsize=13.5, fontweight="bold", color=INK)
top = [t["gene"] for t in fn["top_genes"][:6]]
items = [f"essential genes have a median of {ess[('non_essential', 'degree')]['median_in_set']:.0f} partners; "
         f"non-essential genes {ess[('non_essential', 'degree')]['median_background']:.0f}",
         f"the signal survives without ribosomal proteins and in physical links only "
         f"(AUC {next(t['auc'] for t in ph['geneset_tests'] if t['background'] == 'non_essential' and t['metric'] == 'degree'):.2f})",
         "most central genes: " + ", ".join(top),
         f"hub-targeted removal halves the giant component at {half['degree'] * 100:.0f}% of genes; random loss at "
         f"{half['random'] * 100:.0f}%",
         f"every physical link is also a functional one; they share {cmp_['comparison']['edge_jaccard'] * 100:.0f}% "
         f"of links among {cmp_['comparison']['shared_nodes']:,} genes",
         "exact betweenness for 16,201 genes in ~3 min (sparse-matrix Brandes)"]
for j, t in enumerate(items):
    ax.text(49, 18.6 - j * 2.75, "• " + t, fontsize=9.2, color=INK)
ax.text(116, 0.8, "Python · NetworkX · SciPy · pandas · matplotlib", ha="right", fontsize=9, color=MUT)
fig.savefig("docs/img/genenetwork_card.png", facecolor=BG)
print("docs/img/genenetwork_card.png")
