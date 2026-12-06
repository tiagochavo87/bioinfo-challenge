"""Split frequencies, majority-rule / strict consensus and support mapping."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass

from Bio.Phylo.BaseTree import Clade, Tree

from .splits import SplitSet, TaxonSet, compatible, split_label, split_size


@dataclass
class SplitFrequency:
    mask: int
    count: int
    frequency: float
    mean_length: float | None


def split_frequencies(splitsets: list[SplitSet]) -> list[SplitFrequency]:
    """How often each internal split appears across a collection of trees (most frequent first)."""
    n = len(splitsets)
    counts: Counter[int] = Counter()
    lengths: dict[int, list[float]] = defaultdict(list)
    for s in splitsets:
        for k, v in s.internal.items():
            counts[k] += 1
            if v is not None:
                lengths[k].append(v)
    out = [SplitFrequency(k, c, c / n, (sum(lengths[k]) / len(lengths[k])) if lengths[k] else None)
           for k, c in counts.items()]
    return sorted(out, key=lambda f: (-f.count, f.mask))


def select_splits(freqs: list[SplitFrequency], taxa: TaxonSet, min_freq: float = 0.5,
                  greedy: bool = False, rooted: bool = False) -> list[SplitFrequency]:
    """Splits for a consensus tree.

    min_freq = 0.5 -> majority rule (kept if found in MORE than half of the trees).
    min_freq = 1.0 -> strict consensus (found in every tree).
    Any value in between keeps splits with frequency > min_freq (or == 1 for strict).
    greedy=True   -> then add the remaining splits, most frequent first, if compatible with
                     everything already accepted ("extended majority rule", as in MrBayes allcompat).
    """
    if not 0.5 <= min_freq <= 1.0:
        raise ValueError("min_freq must be between 0.5 and 1.0 (lower values can give incompatible splits)")
    eps = 1e-12
    if min_freq >= 1.0:
        chosen = [f for f in freqs if f.frequency >= 1.0 - eps]
    else:
        chosen = [f for f in freqs if f.frequency > min_freq + eps]
    if greedy:
        accepted = [f.mask for f in chosen]
        for f in freqs:
            if f in chosen:
                continue
            if all(compatible(f.mask, a, taxa.full, rooted) for a in accepted):
                chosen.append(f)
                accepted.append(f.mask)
    return chosen


def build_tree(splits: list[SplitFrequency], taxa: TaxonSet, rooted: bool = False,
               name: str = "consensus") -> Tree:
    """Assemble a tree from mutually compatible splits; split frequency goes in `confidence`.

    Unrooted splits are stored as the side without taxon 0, so they behave as nested clusters
    of a tree drawn with taxon 0 at the root; the result is written as an unrooted tree.
    """
    by_size = sorted(splits, key=lambda f: -f.mask.bit_count())
    nodes: list[tuple[int, Clade]] = []  # (mask, clade) of inserted clusters
    root = Clade()
    leaves = {}
    for i, nm in enumerate(taxa.names):
        leaves[1 << i] = Clade(name=nm)

    def parent_of(mask: int) -> Clade:
        best, best_size = root, None
        for m, c in nodes:
            if m & mask == mask and m != mask and (best_size is None or m.bit_count() < best_size):
                best, best_size = c, m.bit_count()
        return best

    for f in by_size:
        c = Clade(branch_length=f.mean_length, confidence=round(f.frequency, 4))
        parent_of(f.mask).clades.append(c)
        nodes.append((f.mask, c))
    for bit, leaf in leaves.items():
        parent_of(bit).clades.append(leaf)
    _sort_clades(root)
    return Tree(root=root, rooted=rooted, name=name)


def _sort_clades(clade: Clade) -> None:
    """Deterministic child order: larger clades first, then alphabetical."""
    for ch in clade.clades:
        _sort_clades(ch)
    clade.clades.sort(key=lambda c: (-c.count_terminals(), min(t.name for t in c.get_terminals())))


def consensus(splitsets: list[SplitSet], min_freq: float = 0.5, greedy: bool = False):
    """Returns (consensus tree, accepted splits, all split frequencies)."""
    if not splitsets:
        raise ValueError("no trees")
    taxa, rooted = splitsets[0].taxa, splitsets[0].rooted
    freqs = split_frequencies(splitsets)
    chosen = select_splits(freqs, taxa, min_freq, greedy, rooted)
    label = "strict" if min_freq >= 1 else ("extended majority" if greedy else f"majority > {min_freq:g}")
    return build_tree(chosen, taxa, rooted, name=f"{label} consensus of {len(splitsets)} trees"), chosen, freqs


def support_on_reference(reference: SplitSet, splitsets: list[SplitSet]) -> dict[int, float]:
    """Fraction of trees in a collection that contain each internal split of the reference tree."""
    n = len(splitsets)
    return {k: sum(k in s.internal for s in splitsets) / n for k in reference.internal}


def annotate_tree(tree: Tree, taxa: TaxonSet, support: dict[int, float]) -> Tree:
    """Write split support (0-1) into `confidence` of the matching internal clades of `tree` (in place)."""
    idx, full = taxa.index, taxa.full
    for c in tree.get_nonterminals():
        m = 0
        for t in c.get_terminals():
            if t.name in idx:
                m |= 1 << idx[t.name]
        if m & 1:
            m = full ^ m
        if m in support:
            c.confidence = round(support[m], 4)
        elif c is not tree.root:
            c.confidence = None
    return tree


def frequency_table(freqs: list[SplitFrequency], taxa: TaxonSet, rooted: bool = False, top: int | None = None):
    rows = []
    for f in freqs[:top] if top else freqs:
        rows.append({"split": split_label(f.mask, taxa, rooted), "size": split_size(f.mask, taxa, rooted),
                     "count": f.count, "frequency": round(f.frequency, 4),
                     "mean_length": None if f.mean_length is None else round(f.mean_length, 6)})
    return rows
