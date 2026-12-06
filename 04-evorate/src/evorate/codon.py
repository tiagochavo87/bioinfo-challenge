"""Genetic-code tables shared by every estimator.

All methods work on the 61 (or fewer) sense codons of a genetic code. Everything that only depends on the
code is pre-computed once per code and cached:

* per codon: synonymous / stop neighbours (Nei & Gojobori 1986 sites) and the degeneracy class of each
  codon position (0-, 2- or 4-fold, Li, Wu & Luo 1985);
* per pair of codons: synonymous and nonsynonymous differences averaged over the mutational pathways that
  avoid stop codons (NG86), and transitions / transversions by degeneracy class (LWL85);
* single-nucleotide neighbours, split into transitions / transversions and synonymous / nonsynonymous,
  for the codon substitution model (Goldman & Yang 1994).
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np
from Bio.Data import CodonTable

BASES = "TCAG"
PURINES = {"A", "G"}


def is_transition(a: str, b: str) -> bool:
    return a != b and ((a in PURINES) == (b in PURINES))


@dataclass
class GeneticCode:
    table_id: int
    codons: list[str]                       # sense codons, TCAG order
    aa: list[str]
    index: dict[str, int]
    stops: set[str]
    ng_syn: np.ndarray = field(repr=False)        # synonymous neighbours of each codon (0..9)
    ng_stop: np.ndarray = field(repr=False)       # neighbours that are stop codons
    ng_sd: np.ndarray = field(repr=False)         # (n, n) synonymous differences, pathway-averaged
    ng_nd: np.ndarray = field(repr=False)         # (n, n) nonsynonymous differences
    fold: np.ndarray = field(repr=False)          # (n, 3) degeneracy class 0 / 1 (=2-fold) / 2 (=4-fold)
    lwl_ts: np.ndarray = field(repr=False)        # (n, n, 3) transitions by degeneracy class
    lwl_tv: np.ndarray = field(repr=False)        # (n, n, 3) transversions by degeneracy class
    one_diff: np.ndarray = field(repr=False)      # (n, n) bool, codons differ at exactly one position
    ts: np.ndarray = field(repr=False)            # (n, n) bool, that difference is a transition
    syn: np.ndarray = field(repr=False)           # (n, n) bool, same amino acid
    pos: np.ndarray = field(repr=False)           # (n, n) codon position of the single difference (or -1)

    @property
    def n(self) -> int:
        return len(self.codons)

    def translate(self, codon: str) -> str:
        i = self.index.get(codon)
        return self.aa[i] if i is not None else ("*" if codon in self.stops else "X")


@lru_cache(maxsize=8)
def genetic_code(table_id: int = 1) -> GeneticCode:
    table = CodonTable.unambiguous_dna_by_id[table_id]
    fwd = table.forward_table
    all64 = ["".join(c) for c in itertools.product(BASES, repeat=3)]
    codons = [c for c in all64 if c in fwd]
    aa = [fwd[c] for c in codons]
    index = {c: i for i, c in enumerate(codons)}
    stops = set(table.stop_codons)
    n = len(codons)

    def aa_of(c: str):
        return fwd.get(c)  # None for stop

    ng_syn = np.zeros(n)
    ng_stop = np.zeros(n)
    fold = np.zeros((n, 3), dtype=int)
    for i, c in enumerate(codons):
        for p in range(3):
            same = 0
            for b in BASES:
                if b == c[p]:
                    continue
                m = c[:p] + b + c[p + 1:]
                if m in stops:
                    ng_stop[i] += 1
                elif aa_of(m) == aa[i]:
                    ng_syn[i] += 1
                    same += 1
            fold[i, p] = 0 if same == 0 else (1 if same in (1, 2) else 2)

    ng_sd = np.zeros((n, n))
    ng_nd = np.zeros((n, n))
    lwl_ts = np.zeros((n, n, 3))
    lwl_tv = np.zeros((n, n, 3))
    one_diff = np.zeros((n, n), dtype=bool)
    ts = np.zeros((n, n), dtype=bool)
    syn = np.zeros((n, n), dtype=bool)
    pos = -np.ones((n, n), dtype=int)
    for i, c1 in enumerate(codons):
        for j, c2 in enumerate(codons):
            syn[i, j] = aa[i] == aa[j]
            diff = [p for p in range(3) if c1[p] != c2[p]]
            if not diff:
                continue
            if len(diff) == 1:
                one_diff[i, j] = True
                pos[i, j] = diff[0]
                ts[i, j] = is_transition(c1[diff[0]], c2[diff[0]])
            # NG86: average over the orders in which the differences could have happened,
            # leaving out pathways that pass through a stop codon
            sd = nd = 0.0
            ok = 0
            for order in itertools.permutations(diff):
                cur = c1
                s_path = n_path = 0
                dead = False
                for p in order:
                    nxt = cur[:p] + c2[p] + cur[p + 1:]
                    if nxt in stops:
                        dead = True
                        break
                    if aa_of(nxt) == aa_of(cur):
                        s_path += 1
                    else:
                        n_path += 1
                    cur = nxt
                if dead:
                    continue
                ok += 1
                sd += s_path
                nd += n_path
            if ok:
                ng_sd[i, j], ng_nd[i, j] = sd / ok, nd / ok
            else:  # every pathway goes through a stop codon (convention of Nei & Gojobori / PAML)
                ng_sd[i, j], ng_nd[i, j] = (0.0, 2.0) if len(diff) == 2 else (1.0, 2.0)
            # LWL85: each differing position counts half for the class it has in each codon
            for p in diff:
                tgt = lwl_ts if is_transition(c1[p], c2[p]) else lwl_tv
                tgt[i, j, fold[i, p]] += 0.5
                tgt[i, j, fold[j, p]] += 0.5

    return GeneticCode(table_id, codons, aa, index, stops, ng_syn, ng_stop, ng_sd, ng_nd, fold, lwl_ts,
                       lwl_tv, one_diff, ts, syn, pos)
