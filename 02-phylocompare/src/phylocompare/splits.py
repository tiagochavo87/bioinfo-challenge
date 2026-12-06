"""Bipartitions (splits) and clusters encoded as integer bitmasks.

Each taxon gets one bit. For unrooted comparison, an internal edge of a tree splits
the taxa into two sides; we store the side that does NOT contain taxon 0, so the same
bipartition always has the same integer whatever the rooting. Restricting the masks
to a subset of taxa is equivalent to pruning the tree to that subset.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from Bio.Phylo.BaseTree import Tree


@dataclass(frozen=True)
class TaxonSet:
    names: tuple[str, ...]

    @classmethod
    def from_names(cls, names) -> "TaxonSet":
        return cls(tuple(sorted(set(names))))

    def __len__(self) -> int:
        return len(self.names)

    @property
    def index(self) -> dict[str, int]:
        return {n: i for i, n in enumerate(self.names)}

    @property
    def full(self) -> int:
        return (1 << len(self.names)) - 1

    def members(self, mask: int) -> list[str]:
        return [n for i, n in enumerate(self.names) if mask >> i & 1]


@dataclass
class SplitSet:
    """Splits of one tree on a given taxon set.

    internal: non-trivial splits (both sides >= 2 taxa) -> branch length (None if absent)
    terminal: pendant edges (one taxon on one side) -> branch length
    """
    taxa: TaxonSet
    rooted: bool
    internal: dict[int, float | None] = field(default_factory=dict)
    terminal: dict[int, float | None] = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.internal)

    @property
    def keys(self) -> set[int]:
        return set(self.internal)

    def all_lengths(self) -> dict[int, float]:
        """Every edge (terminal + internal) with missing lengths treated as 0."""
        d = {k: (v or 0.0) for k, v in self.terminal.items()}
        d.update({k: (v or 0.0) for k, v in self.internal.items()})
        return d


def leaf_names(tree: Tree) -> list[str]:
    names = [c.name for c in tree.get_terminals()]
    if any(n is None for n in names):
        raise ValueError("tree has unlabeled leaves")
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        raise ValueError(f"duplicated taxon labels in tree: {', '.join(dup[:5])}")
    return names


def common_taxa(trees) -> tuple[TaxonSet, dict[str, list[str]]]:
    """Taxa present in every tree, plus, for each tree label, the taxa that were dropped."""
    sets = [(t.label, set(leaf_names(t.tree))) for t in trees]
    common = set.intersection(*(s for _, s in sets)) if sets else set()
    dropped = {lab: sorted(s - common) for lab, s in sets if s - common}
    return TaxonSet.from_names(common), dropped


def _add(d: dict, key: int, length):
    if key in d:  # the two edges below a bifurcating root are one unrooted edge
        if d[key] is None:
            d[key] = length
        elif length is not None:
            d[key] += length
    else:
        d[key] = length


def tree_splits(tree: Tree, taxa: TaxonSet, rooted: bool = False) -> SplitSet:
    """Encode a Bio.Phylo tree as splits on `taxa` (leaves outside `taxa` are ignored)."""
    idx = taxa.index
    full = taxa.full
    n = len(taxa)
    out = SplitSet(taxa=taxa, rooted=rooted)
    if n < 2:
        return out

    # iterative post-order to stay safe on large trees (no recursion limit issues)
    masks: dict[int, int] = {}
    stack = [(tree.root, False)]
    while stack:
        c, done = stack.pop()
        if c.is_terminal():
            i = idx.get(c.name)
            masks[id(c)] = 0 if i is None else 1 << i
        elif done:
            m = 0
            for ch in c.clades:
                m |= masks[id(ch)]
            masks[id(c)] = m
        else:
            stack.append((c, True))
            stack.extend((ch, False) for ch in c.clades)

    for c in tree.find_clades():
        if c is tree.root:
            continue
        m = masks[id(c)]
        if m == 0:
            continue
        bl = c.branch_length
        if rooted:
            size = m.bit_count()
            if size == n:
                continue
            target = out.terminal if size == 1 else out.internal
            _add(target, m, bl)
        else:
            if m & 1:
                m = full ^ m
            if m == 0:
                continue  # edge separates nothing on this taxon subset
            size = m.bit_count()
            small = min(size, n - size)
            target = out.terminal if small == 1 else out.internal
            _add(target, m, bl)
    return out


def compatible(a: int, b: int, full: int, rooted: bool = False) -> bool:
    """Two splits (or clusters) can coexist in one tree."""
    if rooted:
        return a & b == 0 or a & b == a or a & b == b
    na, nb = full ^ a, full ^ b
    return a & b == 0 or a & nb == 0 or na & b == 0 or na & nb == 0


def split_label(mask: int, taxa: TaxonSet, rooted: bool = False) -> str:
    """Human-readable split: the smaller side (unrooted) or the cluster (rooted)."""
    side = mask
    if not rooted:
        other = taxa.full ^ mask
        if other.bit_count() < mask.bit_count():
            side = other
    return "{" + ", ".join(taxa.members(side)) + "}"


def split_size(mask: int, taxa: TaxonSet, rooted: bool = False) -> int:
    s = mask.bit_count()
    return s if rooted else min(s, len(taxa) - s)


def group_key(names, taxa: TaxonSet, rooted: bool = False) -> int:
    """Mask of a group of taxa in the same canonical form as tree_splits keys."""
    idx = taxa.index
    m = 0
    for n in names:
        m |= 1 << idx[n]
    return taxa.full ^ m if (not rooted and m & 1) else m


def genera(taxa: TaxonSet, min_size: int = 2) -> dict[str, list[str]]:
    """Group labels by the text before the first underscore ('Python_regius' -> 'Python')."""
    out: dict[str, list[str]] = {}
    for n in taxa.names:
        if "_" in n:
            out.setdefault(n.split("_", 1)[0], []).append(n)
    return {g: v for g, v in out.items() if min_size <= len(v) < len(taxa) - 1}


def monophyly_table(splitsets: list[SplitSet], taxa: TaxonSet) -> list[dict]:
    """For each genus (label prefix), the fraction of trees in which its species form a clade.

    Unrooted trees: 'forms a clade' means the genus is one side of a split, i.e. it is monophyletic
    whenever the tree is rooted outside the genus.
    """
    rows = []
    for g, members in sorted(genera(taxa).items()):
        k = group_key(members, taxa, splitsets[0].rooted if splitsets else False)
        hits = sum(k in s.internal for s in splitsets)
        rows.append({"genus": g, "n_taxa": len(members), "trees_monophyletic": hits,
                     "fraction": round(hits / len(splitsets), 4) if splitsets else None})
    return rows
