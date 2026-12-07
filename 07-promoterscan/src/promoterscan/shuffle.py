"""Dinucleotide-preserving shuffles (Altschul & Erickson 1985; random Eulerian walk as in uShuffle).

A shuffled promoter keeps its exact mono- and dinucleotide counts, so CpG depletion and GC content
are unchanged; only the order is lost. Motif hits in shuffles therefore estimate how many hits the
base composition alone would produce. N runs stay where they are.
"""
from __future__ import annotations

import re

import numpy as np


def _shuffle_segment(s: str, rng: np.random.Generator) -> str:
    n = len(s)
    if n < 3:
        return s
    letters = sorted(set(s))
    succ = {a: [] for a in letters}
    for a, b in zip(s, s[1:]):
        succ[a].append(b)
    last = s[-1]
    # choose, for every vertex but the last one, the edge it leaves through for the final time;
    # those edges must form a tree pointing at `last` (otherwise the walk could get stuck)
    for _ in range(1000):
        exit_edge = {}
        for v in letters:
            if v != last and succ[v]:
                exit_edge[v] = int(rng.integers(len(succ[v])))
        ok = True
        for v in exit_edge:
            seen, u = set(), v
            while u != last:
                if u in seen or u not in exit_edge:
                    ok = False
                    break
                seen.add(u)
                u = succ[u][exit_edge[u]]
            if not ok:
                break
        if ok:
            break
    else:
        return s
    order = {}
    for v in letters:
        edges = list(succ[v])
        if v in exit_edge:
            final = edges.pop(exit_edge[v])
            rng.shuffle(edges)
            edges.append(final)
        else:
            rng.shuffle(edges)
        order[v] = edges[::-1]          # pop from the end
    out = [s[0]]
    u = s[0]
    for _ in range(n - 1):
        u = order[u].pop()
        out.append(u)
    return "".join(out)


def dinuc_shuffle(seq: str, rng: np.random.Generator | int = 0) -> str:
    rng = np.random.default_rng(rng) if not isinstance(rng, np.random.Generator) else rng
    parts = re.split(r"([^ACGT]+)", seq.upper())
    return "".join(p if (not p or p[0] not in "ACGT") else _shuffle_segment(p, rng) for p in parts)
