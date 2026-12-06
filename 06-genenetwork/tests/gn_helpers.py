"""Small synthetic inputs shared by the tests."""
import gzip
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
LINKS = DATA / "9606.protein.links.v12.0.min700.txt.gz"
PHYSICAL = DATA / "9606.protein.physical.links.v12.0.min400.txt.gz"
INFO = DATA / "9606.protein.info.v12.0.names.txt.gz"
ALIASES = DATA / "9606.protein.aliases.v12.0.genes.txt.gz"
CEG = DATA / "CEGv2.txt"
NEG = DATA / "NEGv1.txt"


def karate_string(tmp: Path, gz: bool = True) -> tuple[Path, Path]:
    """Zachary's karate club written as a STRING links file (both directions) plus an info file."""
    g = nx.karate_club_graph()
    links = tmp / ("k.links.txt.gz" if gz else "k.links.txt")
    opener = gzip.open if gz else open
    with opener(links, "wt", encoding="utf-8") as f:
        f.write("protein1 protein2 combined_score\n")
        for a, b in g.edges:
            s = 400 + (a * 7 + b * 3) % 600
            f.write(f"9606.P{a} 9606.P{b} {s}\n9606.P{b} 9606.P{a} {s}\n")
    info = tmp / "k.info.txt"
    with open(info, "w", encoding="utf-8") as f:
        f.write("#string_protein_id\tpreferred_name\tprotein_size\n")
        for v in g:
            f.write(f"9606.P{v}\tG{v}\t100\n")
    return links, info


def write(tmp: Path, name: str, text: str) -> Path:
    p = tmp / name
    p.write_text(text, encoding="utf-8")
    return p
