"""Small synthetic inputs shared by the tests."""
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
JASPAR = DATA / "JASPAR2024_CORE_vertebrates_nr.jaspar"
PROMOTERS = DATA / "hg38_refseq_promoters.fa.gz"

TATA = """>T1 TATA-like
A  [ 1 18  0 19  2 18  9 ]
C  [ 1  0  1  0  0  0  2 ]
G  [ 0  1  0  0  1  1  8 ]
T  [18  1 19  1 17  1  1 ]
"""


def random_seq(n: int, gc: float = 0.42, seed: int = 0) -> str:
    rng = np.random.default_rng(seed)
    p = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(rng.choice(list("ACGT"), size=n, p=p))


def background(n: int, seed: int = 0) -> str:
    """Bulk-genome-like DNA: GC ~ 40 % and no CpG (vertebrate DNA keeps ~ 20 % of the expected CpG)."""
    return no_cpg(random_seq(n, 0.4, seed))


def no_cpg(s: str) -> str:
    while "CG" in s:
        s = s.replace("CG", "TG")
    return s


def cpg_rich(n: int, seed: int = 1) -> str:
    """GC ~ 70 %, CpG at about the expected frequency: an island by any definition."""
    rng = np.random.default_rng(seed)
    return "".join(rng.choice(["CG", "GC", "CC", "GG", "CA", "TG", "AG", "CT"], size=n // 2,
                              p=[.25, .15, .12, .12, .1, .1, .08, .08]))


def write(tmp: Path, name: str, text: str) -> Path:
    p = tmp / name
    p.write_text(text, encoding="utf-8")
    return p


def fasta(tmp: Path, name: str, recs: dict, desc: str = "") -> Path:
    return write(tmp, name, "".join(f">{k}{' ' + desc if desc else ''}\n{v}\n" for k, v in recs.items()))
