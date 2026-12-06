"""Read phylogenetic trees (Newick or Nexus, optionally gzipped) with Bio.Phylo."""
from __future__ import annotations

import gzip
import hashlib
import io
from dataclasses import dataclass, field
from pathlib import Path

from Bio import Phylo
from Bio.Phylo.BaseTree import Tree

NEWICK_SUFFIXES = {".nwk", ".newick", ".tre", ".tree", ".trees", ".treefile", ".con", ".t"}


@dataclass
class NamedTree:
    """A tree together with a short label used in tables and figures."""
    label: str
    tree: Tree
    source: str = ""
    index: int = 0


@dataclass
class TreeFile:
    path: str
    sha256: str
    format: str
    n_read: int
    n_kept: int
    burnin: int
    thin: int
    trees: list[NamedTree] = field(default_factory=list)


def _read_text(path: Path) -> str:
    raw = path.read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return raw.decode("utf-8-sig", errors="replace")


def file_stem(path: str | Path) -> str:
    """File name without the .gz and format suffixes: 'run1.trees.gz' -> 'run1'."""
    name = Path(path).name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    stem, dot, ext = name.rpartition(".")
    return stem if dot and stem else name


def sha256(path: str | Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def detect_format(text: str) -> str:
    """'nexus' if the file starts with #NEXUS, otherwise 'newick'."""
    return "nexus" if text.lstrip().upper().startswith("#NEXUS") else "newick"


def normalize_name(name: str | None) -> str | None:
    """Make labels comparable across programs: strip quotes/whitespace, spaces -> underscores."""
    if name is None:
        return None
    return "_".join(str(name).strip().strip("'\"").split())


def _burnin_count(burnin: float, n: int) -> int:
    if burnin < 0:
        raise ValueError("burn-in must be >= 0")
    if burnin < 1:
        return int(round(burnin * n))
    return min(int(burnin), n)


def read_trees(path: str | Path, fmt: str | None = None, burnin: float = 0, thin: int = 1,
               label: str | None = None, normalize: bool = True) -> TreeFile:
    """Read every tree in a file.

    burnin: number of trees to discard from the start (>= 1), or a fraction (< 1).
    thin:   keep one tree out of every `thin` after burn-in.
    """
    path = Path(path)
    if thin < 1:
        raise ValueError("thin must be >= 1")
    text = _read_text(path)
    fmt = (fmt or detect_format(text)).lower()
    if fmt not in {"newick", "nexus"}:
        raise ValueError(f"unsupported tree format: {fmt}")
    try:
        trees = list(Phylo.parse(io.StringIO(text), fmt))
    except Exception as exc:  # Bio.Phylo raises several exception types for malformed files
        raise ValueError(f"{path.name}: could not parse as {fmt}: {exc}") from exc
    if not trees:
        raise ValueError(f"{path.name}: no trees found")
    n = len(trees)
    b = _burnin_count(burnin, n)
    kept_idx = list(range(b, n, thin))
    if not kept_idx:
        raise ValueError(f"{path.name}: burn-in removed all {n} trees")
    stem = label or file_stem(path)
    out = []
    for i in kept_idx:
        t = trees[i]
        if t.count_terminals() < 2:
            raise ValueError(f"{path.name}: tree {i + 1} has fewer than 2 leaves; is this a {fmt} tree file?")
        if normalize:
            for c in t.get_terminals():
                c.name = normalize_name(c.name)
        lab = stem if n == 1 else f"{stem}#{i + 1}"
        out.append(NamedTree(label=lab, tree=t, source=str(path), index=i))
    return TreeFile(path=str(path), sha256=sha256(path), format=fmt, n_read=n, n_kept=len(out),
                    burnin=b, thin=thin, trees=out)


def read_many(paths, fmt=None, burnin: float = 0, thin: int = 1,
              first: bool = False) -> tuple[list[NamedTree], list[TreeFile]]:
    """Read several files; returns all trees and per-file metadata. first=True keeps one tree per file."""
    files = [read_trees(p, fmt, burnin, thin) for p in paths]
    if first:
        for f in files:
            f.trees = f.trees[:1]
            f.trees[0].label = file_stem(f.path)
            f.n_kept = 1
    stems = [file_stem(f.path) for f in files]
    if len(set(stems)) < len(stems):  # same stem in different folders: disambiguate labels
        for k, f in enumerate(files):
            for t in f.trees:
                t.label = f"{k + 1}:{t.label}"
    return [t for f in files for t in f.trees], files


def tree_from_string(newick: str) -> Tree:
    """Convenience for tests and notebooks."""
    return Phylo.read(io.StringIO(newick), "newick")


def write_newick(tree: Tree, path: str | Path) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        Phylo.write(tree, fh, "newick")


def newick_string(tree: Tree) -> str:
    buf = io.StringIO()
    Phylo.write(tree, buf, "newick")
    return buf.getvalue().strip()
