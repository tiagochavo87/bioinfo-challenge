"""Hub and bottleneck calling, modules and the role of each gene inside its module.

* Hubs: the top ``hub_fraction`` of nodes by degree (ties included). A fixed fraction is used
  rather than a fixed degree because degree scales with the score cut-off and the database.
* Bottlenecks: the same top fraction by betweenness (Yu et al. 2007, PLoS Comput Biol 3:e59).
  Crossing the two gives four classes: hub-bottleneck, hub only, bottleneck only, neither.
* Modules: Louvain communities (NetworkX, fixed seed) on the weighted graph.
* Roles: within-module degree z-score and participation coefficient P (Guimerà & Amaral 2005,
  Nature 433:895). Module hubs have z >= 2.5; among them P <= 0.3 marks provincial hubs (most
  links inside their module), 0.3 < P <= 0.75 connector hubs and P > 0.75 kinless hubs.
"""
from __future__ import annotations

from collections import Counter, defaultdict

import networkx as nx
import numpy as np
import pandas as pd

from . import metrics as M

HUB_CLASSES = ["hub-bottleneck", "hub (not bottleneck)", "bottleneck (not hub)", "other"]


def top_fraction(values: pd.Series, fraction: float) -> pd.Series:
    """Boolean mask of the top ``fraction`` of values; every node tied with the cut-off is included."""
    n = max(1, int(round(len(values) * fraction)))
    cut = values.sort_values(ascending=False).iloc[n - 1]
    return values >= cut


def call_hubs(nodes: pd.DataFrame, fraction: float = 0.05) -> pd.DataFrame:
    df = nodes.copy()
    df["hub"] = top_fraction(df["degree"], fraction)
    df["bottleneck"] = top_fraction(df["betweenness"], fraction)
    df["hub_class"] = np.select([df.hub & df.bottleneck, df.hub, df.bottleneck], HUB_CLASSES[:3], HUB_CLASSES[3])
    return df


def detect_modules(g: nx.Graph, resolution: float = 1.0, seed: int = 1, min_size: int = 3):
    """Louvain communities; modules smaller than ``min_size`` are pooled as module 0 ("small")."""
    # NetworkX's Louvain iterates over Python sets; with string node names their order depends on
    # the per-process hash seed, so the same seed could give different modules from run to run.
    # Integer labels hash to themselves, which makes the result reproducible.
    names = list(g.nodes)
    h = nx.convert_node_labels_to_integers(g, ordering="default")
    comms = [{names[i] for i in c} for c in
             nx.community.louvain_communities(h, weight="weight", resolution=resolution, seed=seed)]
    comms = sorted(comms, key=lambda c: (-len(c), min(map(str, c))))
    q = nx.community.modularity(g, comms, weight="weight")
    q_unweighted = nx.community.modularity(g, comms, weight=None)
    member = {}
    k = 0
    for c in comms:
        if len(c) >= min_size:
            k += 1
            lab = k
        else:
            lab = 0
        for v in c:
            member[v] = lab
    return member, {"modules": k, "modularity": q, "modularity_unweighted": q_unweighted,
                    "resolution": resolution, "nodes_in_small_modules": sum(1 for v in member.values() if v == 0)}


def module_roles(g: nx.Graph, member: dict) -> pd.DataFrame:
    """Within-module degree z-score and participation coefficient for every node."""
    k_in = {}
    part = {}
    for v in g.nodes:
        mv = member[v]
        counts = Counter(member[u] for u in g.neighbors(v))
        deg = g.degree(v)
        k_in[v] = counts.get(mv, 0)
        part[v] = 1.0 - sum((c / deg) ** 2 for c in counts.values()) if deg else 0.0
    kin = pd.Series(k_in)
    mod = pd.Series(member)
    stats = kin.groupby(mod).agg(["mean", "std"])
    mu = mod.map(stats["mean"])
    sd = mod.map(stats["std"]).replace(0, np.nan)
    z = ((kin - mu) / sd).fillna(0.0)
    out = pd.DataFrame({"module": mod, "k_within": kin, "within_z": z, "participation": pd.Series(part)})
    out.loc[out.module == 0, "within_z"] = np.nan
    out["role"] = [_role(z, p) for z, p in zip(out.within_z, out.participation)]
    return out


def _role(z: float, p: float) -> str:
    """The seven roles R1-R7 of Guimerà & Amaral (2005)."""
    if z != z:  # NaN: node outside the retained modules
        return "unassigned"
    if z >= 2.5:
        return "provincial hub" if p <= 0.30 else ("connector hub" if p <= 0.75 else "kinless hub")
    if p <= 0.05:
        return "ultra-peripheral"
    return "peripheral" if p <= 0.62 else ("connector" if p <= 0.80 else "kinless")


ROLES = ["provincial hub", "connector hub", "kinless hub", "ultra-peripheral", "peripheral", "connector", "kinless",
         "unassigned"]


def module_table(g: nx.Graph, nodes: pd.DataFrame, member: dict, top: int = 5) -> pd.DataFrame:
    groups = defaultdict(list)
    for v, m in member.items():
        groups[m].append(v)
    rows = []
    for m, vs in sorted(groups.items()):
        if m == 0:
            continue
        sub = M.induced(g, vs)
        cut = sum(1 for v in vs for u in g.neighbors(v) if member[u] != m)
        best = nodes.loc[vs].sort_values(["degree", "betweenness"], ascending=False).index[:top]
        rows.append({"module": m, "genes": len(vs), "internal_edges": sub.number_of_edges(),
                     "boundary_edges": cut, "density": nx.density(sub),
                     "conductance": cut / (cut + 2 * sub.number_of_edges()) if cut + sub.number_of_edges() else 0.0,
                     "top_genes": ", ".join(map(str, best))})
    return pd.DataFrame(rows)


def neighborhood(g: nx.Graph, seeds, hops: int = 1, max_nodes: int | None = None) -> nx.Graph:
    """Subgraph induced by the seeds and every node within ``hops`` steps of one of them.

    With ``max_nodes`` the first shell beyond the seeds is trimmed to the neighbours with the
    most links back to the seed set (ties by degree), so the subgraph stays readable.
    """
    keep = set(s for s in seeds if s in g)
    frontier = set(keep)
    for _ in range(hops):
        nxt = set()
        for v in frontier:
            nxt.update(g.neighbors(v))
        nxt -= keep
        if max_nodes is not None and len(keep) + len(nxt) > max_nodes:
            score = {u: (sum(1 for w in g.neighbors(u) if w in keep), g.degree(u)) for u in nxt}
            nxt = set(sorted(nxt, key=lambda u: (score[u], str(u)), reverse=True)[: max(0, max_nodes - len(keep))])
        keep |= nxt
        frontier = nxt
    return M.induced(g, keep)
