"""Read interaction networks (STRING, BioGRID, plain edge lists) and gene lists.

Every reader returns a tidy edge table with columns ``a``, ``b`` and ``weight`` (one row per
undirected pair, self-loops removed, duplicates collapsed to the highest weight), which
:func:`to_graph` turns into a :class:`networkx.Graph`.
"""
from __future__ import annotations

import gzip
import hashlib
import io
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import networkx as nx
import pandas as pd

# ---------------------------------------------------------------------------------- utilities


def open_text(path):
    """Open plain or gzip text by its magic bytes, always as UTF-8."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"no such file: {path}")
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def tidy_edges(a, b, w=None) -> pd.DataFrame:
    """Undirected, loop-free, de-duplicated edge table (keeps the highest weight per pair)."""
    df = pd.DataFrame({"a": pd.Series(a, dtype=str).str.strip(), "b": pd.Series(b, dtype=str).str.strip()})
    df["weight"] = 1.0 if w is None else pd.to_numeric(pd.Series(w), errors="coerce").fillna(1.0).to_numpy()
    df = df[(df.a != df.b) & (df.a != "") & (df.b != "") & (df.a != "nan") & (df.b != "nan")]
    lo = df[["a", "b"]].min(axis=1)
    hi = df[["a", "b"]].max(axis=1)
    df = pd.DataFrame({"a": lo.to_numpy(), "b": hi.to_numpy(), "weight": df.weight.to_numpy()})
    return (df.sort_values("weight", ascending=False).drop_duplicates(["a", "b"])
            .sort_values(["a", "b"]).reset_index(drop=True))


def to_graph(edges: pd.DataFrame, nodes=None) -> nx.Graph:
    g = nx.Graph()
    if nodes is not None:
        g.add_nodes_from(nodes)
    g.add_weighted_edges_from(edges[["a", "b", "weight"]].itertuples(index=False, name=None))
    return g


# ---------------------------------------------------------------------------------- STRING


def read_string_info(path) -> dict[str, str]:
    """STRING ``protein.info`` (or its 3-column slice): protein id -> preferred gene name."""
    out = {}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 2:
                out[parts[0]] = parts[1]
    return out


def read_string_aliases(path) -> dict[str, list[tuple[str, str]]]:
    """STRING ``protein.aliases``: alias -> [(protein id, source), ...]."""
    out: dict[str, list[tuple[str, str]]] = defaultdict(list)
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            pid, alias, source = line.rstrip("\r\n").split("\t")[:3]
            out[alias].append((pid, source))
    return dict(out)


def read_string_links(path, min_score: int = 0, info: dict | None = None) -> tuple[pd.DataFrame, dict]:
    """STRING ``protein.links`` / ``protein.physical.links`` (space separated, header line).

    Scores (0-1000) become weights in 0-1. With ``info`` the protein ids are replaced by gene
    names; a name shared by two proteins keeps the protein id for the second one so that no
    two proteins are merged. Returns the edge table and the id -> node-name map used.
    """
    rows_a, rows_b, rows_s = [], [], []
    with open_text(path) as fh:
        header = fh.readline().split()
        if len(header) < 3 or not header[0].startswith("protein1"):
            raise ValueError(f"{path}: not a STRING links file (header {' '.join(header[:3])!r})")
        score_col = header.index("combined_score") if "combined_score" in header else len(header) - 1
        for line in fh:
            parts = line.split()
            if len(parts) <= score_col:
                continue
            s = int(parts[score_col])
            if s >= min_score:
                rows_a.append(parts[0])
                rows_b.append(parts[1])
                rows_s.append(s / 1000.0)
    names = _unique_names(set(rows_a) | set(rows_b), info)
    a = [names[x] for x in rows_a]
    b = [names[x] for x in rows_b]
    return tidy_edges(a, b, rows_s), names


def _unique_names(ids, info: dict | None) -> dict[str, str]:
    if not info:
        return {i: i for i in ids}
    out, seen = {}, set()
    for i in sorted(ids):
        nm = info.get(i, i)
        if nm in seen:
            nm = i
        seen.add(nm)
        out[i] = nm
    return out


# ---------------------------------------------------------------------------------- BioGRID


def read_biogrid(path, physical_only: bool = True, organism: int | None = None,
                 min_evidence: int = 1) -> pd.DataFrame:
    """BioGRID TAB3 file (``BIOGRID-ORGANISM-*.tab3.txt``), using official gene symbols.

    ``organism`` (NCBI taxid) keeps only interactions where both partners belong to it.
    ``min_evidence`` keeps pairs reported by at least that many distinct publications;
    the weight is the number of publications.
    """
    with open_text(path) as fh:
        df = pd.read_csv(fh, sep="\t", dtype=str, low_memory=False)
    need = {"Official Symbol Interactor A", "Official Symbol Interactor B", "Experimental System Type"}
    if not need <= set(df.columns):
        df.columns = [c.lstrip("#") for c in df.columns]
    if not need <= set(df.columns):
        raise ValueError(f"{path}: not a BioGRID TAB3 file (missing {sorted(need - set(df.columns))})")
    if physical_only:
        df = df[df["Experimental System Type"].str.lower() == "physical"]
    if organism is not None:
        org = str(organism)
        df = df[(df["Organism ID Interactor A"] == org) & (df["Organism ID Interactor B"] == org)]
    a, b = df["Official Symbol Interactor A"], df["Official Symbol Interactor B"]
    lo = pd.concat([a, b], axis=1).min(axis=1)
    hi = pd.concat([a, b], axis=1).max(axis=1)
    pub = df["Publication Source"] if "Publication Source" in df.columns else pd.Series(range(len(df)), index=df.index)
    t = pd.DataFrame({"a": lo, "b": hi, "pub": pub}).dropna()
    t = t.groupby(["a", "b"]).pub.nunique().reset_index(name="weight")
    t = t[t.weight >= min_evidence]
    return tidy_edges(t.a, t.b, t.weight.astype(float))


# ---------------------------------------------------------------------------------- edge lists


def read_edgelist(path, weight_column: str | None = None) -> pd.DataFrame:
    """Two or three column edge list: TSV, CSV, whitespace or Cytoscape SIF (A rel B).

    A header line is detected when the third column is not numeric. SIF lines with several
    targets (``A pp B C D``) are expanded.
    """
    with open_text(path) as fh:
        text = fh.read()
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if not lines:
        raise ValueError(f"{path}: empty edge list")
    sep = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else None)
    rows = [[c.strip().strip('"') for c in (ln.split(sep) if sep else ln.split())] for ln in lines]
    if str(path).lower().endswith((".sif", ".sif.gz")):
        a, b = [], []
        for r in rows:
            for t in r[2:]:
                a.append(r[0])
                b.append(t)
        return tidy_edges(a, b)
    header = None
    if len(rows[0]) >= 3 and not _is_number(rows[0][2]) or (weight_column and weight_column in rows[0]):
        header, rows = rows[0], rows[1:]
    elif len(rows[0]) == 2 and len(rows) > 1 and rows[0][0].lower() in {"source", "gene1", "node1", "from",
                                                                         "protein1", "interactor_a"}:
        header, rows = rows[0], rows[1:]
    wi = 2
    if header and weight_column:
        if weight_column not in header:
            raise ValueError(f"{path}: no column {weight_column!r} (columns: {', '.join(header)})")
        wi = header.index(weight_column)
    a = [r[0] for r in rows if len(r) >= 2]
    b = [r[1] for r in rows if len(r) >= 2]
    w = None
    if all(len(r) > wi for r in rows) and all(_is_number(r[wi]) for r in rows):
        w = [float(r[wi]) for r in rows]
    return tidy_edges(a, b, w)


def _is_number(x: str) -> bool:
    try:
        float(x)
        return True
    except (TypeError, ValueError):
        return False


# ---------------------------------------------------------------------------------- gene lists


def read_gene_list(path_or_text) -> list[str]:
    """Genes from a file (first column; header such as GENE/symbol skipped) or a comma list."""
    p = Path(str(path_or_text))
    if not p.exists():
        if "," in str(path_or_text) or "/" not in str(path_or_text) and "\\" not in str(path_or_text):
            return [g.strip() for g in str(path_or_text).split(",") if g.strip()]
        raise FileNotFoundError(f"no such file: {p}")
    out = []
    with open_text(p) as fh:
        for i, line in enumerate(fh):
            if not line.strip() or line.startswith("#"):
                continue
            first = line.replace(",", "\t").split("\t")[0].split()[0].strip('"')
            if i == 0 and first.lower() in {"gene", "genes", "symbol", "gene_symbol", "hgnc_symbol", "name", "id"}:
                continue
            out.append(first)
    return list(dict.fromkeys(out))


@dataclass
class Resolver:
    """Maps user gene identifiers onto node names of a network.

    Order: exact node name, case-insensitive node name, then aliases (HGNC id, Entrez id,
    UniProt, previous and alias symbols from STRING). An alias that points to several nodes
    is ambiguous and left unmapped.
    """
    nodes: set
    id_to_node: dict = field(default_factory=dict)       # STRING protein id -> node name
    aliases: dict = field(default_factory=dict)          # alias -> [(protein id, source)]

    def __post_init__(self):
        # every name the database knows, including proteins left without links by the cut-off
        self.known = set(self.nodes) | set(self.id_to_node.values())
        self._upper = {}
        for n in self.known:
            self._upper.setdefault(str(n).upper(), set()).add(n)

    def resolve(self, gene: str):
        """Returns (name, how). The name may be known but absent from the graph: check ``in nodes``."""
        if gene in self.known:
            return gene, "name"
        hits = self._upper.get(gene.upper(), set())
        if len(hits) == 1:
            return next(iter(hits)), "name (case)"
        for key in (gene, gene.upper()):
            if key in self.aliases:
                targets = {self.id_to_node.get(pid) for pid, _ in self.aliases[key]} - {None}
                targets &= self.known
                if len(targets) == 1:
                    src = sorted({s for _, s in self.aliases[key]})[0]
                    return next(iter(targets)), "alias:" + src.replace("Ensembl_HGNC_", "")
                if len(targets) > 1:
                    return None, "ambiguous"
        return None, "not found"

    def map_genes(self, genes, hgnc_ids=None):
        """Returns (mapped names, table of every input, how it was mapped and whether it has links)."""
        rows, mapped = [], []
        for i, g in enumerate(genes):
            node, how = self.resolve(g)
            if node is None and hgnc_ids is not None and hgnc_ids[i]:
                node, how2 = self.resolve(hgnc_ids[i])
                how = how2 if node is not None else how
            rows.append({"input": g, "node": node, "how": how, "has_links": node in self.nodes})
            if node is not None:
                mapped.append(node)
        return list(dict.fromkeys(mapped)), pd.DataFrame(rows)


def read_gene_table(path) -> tuple[list[str], list[str] | None]:
    """Gene list plus an optional HGNC_ID column (as in the Hart et al. CEG/NEG files)."""
    p = Path(path)
    if p.exists():
        with open_text(p) as fh:
            first = fh.readline()
        cols = first.rstrip("\r\n").split("\t")
        if "HGNC_ID" in cols:
            with open_text(p) as fh:
                df = pd.read_csv(fh, sep="\t", dtype=str).dropna(subset=[cols[0]])
            df = df[df[cols[0]].str.strip() != ""]
            return df[cols[0]].str.strip().tolist(), df["HGNC_ID"].fillna("").tolist()
    return read_gene_list(path), None


# ---------------------------------------------------------------------------------- one entry point


@dataclass
class Loaded:
    graph: nx.Graph
    edges: pd.DataFrame
    fmt: str
    source: str
    resolver: Resolver
    notes: list = field(default_factory=list)


def detect_format(path) -> str:
    name = Path(path).name.lower()
    if "biogrid" in name or ".tab3" in name:
        return "biogrid"
    with open_text(path) as fh:
        head = fh.readline()
    if head.startswith("protein1") or ".protein." in name and "links" in name:
        return "string"
    if head.startswith("#BioGRID Interaction ID") or head.startswith("BioGRID Interaction ID"):
        return "biogrid"
    return "edgelist"


def load_network(path, fmt: str = "auto", min_score: int = 0, info=None, aliases=None,
                 organism: int | None = None, all_biogrid: bool = False, weight_column: str | None = None) -> Loaded:
    fmt = detect_format(path) if fmt == "auto" else fmt
    info_map = read_string_info(info) if info else None
    alias_map = read_string_aliases(aliases) if aliases else {}
    notes = []
    id_to_node = {}
    if fmt == "string":
        edges, id_to_node = read_string_links(path, min_score=min_score, info=info_map)
        if info_map:
            renamed = sum(1 for k, v in id_to_node.items() if v != k)
            notes.append(f"{renamed:,} of {len(id_to_node):,} STRING proteins shown by gene name")
        if min_score:
            notes.append(f"STRING combined_score >= {min_score}")
    elif fmt == "biogrid":
        edges = read_biogrid(path, physical_only=not all_biogrid, organism=organism)
        notes.append("BioGRID: " + ("all" if all_biogrid else "physical") + " interactions; weight = publications")
    elif fmt == "edgelist":
        edges = read_edgelist(path, weight_column=weight_column)
    else:
        raise ValueError(f"unknown format {fmt!r} (use auto, string, biogrid or edgelist)")
    if edges.empty:
        raise ValueError(f"{path}: no edges left (check --min-score / the file format)")
    g = to_graph(edges)
    # aliases point to STRING protein ids: map ids of proteins that are not in the network too,
    # so a gene that exists but has no edge is reported as "not in network" rather than "unknown"
    if info_map:
        for pid, nm in info_map.items():
            id_to_node.setdefault(pid, nm)
    res = Resolver(nodes=set(g.nodes), id_to_node=id_to_node, aliases=alias_map)
    return Loaded(graph=g, edges=edges, fmt=fmt, source=str(path), resolver=res, notes=notes)


def write_tsv(df: pd.DataFrame, path) -> None:
    """Tab-separated, UTF-8, always with Unix line endings.

    pandas ends lines with os.linesep ("\r\n" on Windows) and text mode on Windows would turn
    each "\n" into "\r\n" again, leaving a blank line after every row; both are pinned here.
    """
    buf = io.StringIO()
    df.to_csv(buf, sep="\t", index=False, float_format="%.6g", lineterminator="\n")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(buf.getvalue())
