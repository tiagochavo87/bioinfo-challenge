"""Ortholog groups across several proteomes: connected components of the pairwise RBH graph."""
from __future__ import annotations

import networkx as nx
import pandas as pd


def rbh_graph(rbh_tables: dict[tuple[str, str], pd.DataFrame]) -> nx.Graph:
    """Nodes are ``(proteome, protein_id)``; an edge joins every RBH pair, weighted by bit score."""
    g = nx.Graph()
    for (na, nb), df in rbh_tables.items():
        for a, b, s in zip(df["a"], df["b"], df["bitscore"]):
            g.add_edge((na, a), (nb, b), bitscore=float(s))
    return g


def ortholog_groups(rbh_tables: dict[tuple[str, str], pd.DataFrame], proteomes: dict[str, list[str]]
                    ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (groups, members).

    groups: one row per group with its size, how many proteomes it spans, whether it is single-copy
    (exactly one protein per proteome present) and how many of its possible RBH edges exist (``density``:
    1.0 means every member is the RBH of every other member, a clique).
    members: one row per protein, with its group (proteins without any RBH form singleton groups).
    """
    g = rbh_graph(rbh_tables)
    for name, ids in proteomes.items():
        g.add_nodes_from((name, i) for i in ids)
    comps = sorted(nx.connected_components(g), key=lambda c: (-len(c), sorted(c)[0]))
    names = list(proteomes)
    groups, members = [], []
    for k, comp in enumerate(comps, start=1):
        gid = f"OG{k:05d}"
        per = {n: sorted(i for p, i in comp if p == n) for n in names}
        n_prot = sum(1 for v in per.values() if v)
        single = all(len(v) <= 1 for v in per.values())
        sub = g.subgraph(comp)
        possible = len(comp) * (len(comp) - 1) / 2
        groups.append({"group": gid, "size": len(comp), "n_proteomes": n_prot, "single_copy": single,
                       "density": sub.number_of_edges() / possible if possible else 1.0,
                       **{n: ",".join(v) for n, v in per.items()}})
        members += [{"proteome": p, "id": i, "group": gid} for p, i in comp]
    return pd.DataFrame(groups), pd.DataFrame(members).sort_values(["proteome", "id"]).reset_index(drop=True)


def presence_matrix(groups: pd.DataFrame, names: list[str]) -> pd.DataFrame:
    """Copies per proteome for every group (rows) — the classic presence/absence (pan-genome) table."""
    m = groups.set_index("group")[names].apply(lambda col: col.map(lambda s: len(s.split(",")) if s else 0))
    return m


def occupancy_summary(groups: pd.DataFrame, n: int) -> dict:
    multi = groups[groups["size"] > 1]
    return {
        "groups_with_2plus_members": int(len(multi)),
        "core_all_proteomes": int((groups["n_proteomes"] == n).sum()),
        "core_single_copy": int(((groups["n_proteomes"] == n) & groups["single_copy"]).sum()),
        "core_single_copy_cliques": int(((groups["n_proteomes"] == n) & groups["single_copy"]
                                         & (groups["density"] >= 1.0)).sum()),
        "singletons": int((groups["size"] == 1).sum()),
        "by_occupancy": {int(k): int(v) for k, v in groups["n_proteomes"].value_counts().sort_index().items()},
    }
