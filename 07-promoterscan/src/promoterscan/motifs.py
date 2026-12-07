"""Position frequency matrices -> log-odds PWMs, exact p-values and fast genome-scale scanning.

Scoring follows the usual convention (Biopython `Bio.motifs`, MEME/FIMO, HOMER):

    p_ij  = (count_ij + pseudo * bg_j) / (N_i + pseudo)
    score = sum_i log2(p_i,x_i / bg_x_i)

so a site scores the same here and in `Bio.motifs` given the same pseudocounts and background
(checked in tests/ and scripts/validate.py). P-values are exact for an i.i.d. background: the score
distribution is computed by dynamic programming over integer-rounded scores, as in FIMO
(Grant et al. 2011) and TFM-Pvalue.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .seqio import _open_text

UNIFORM = np.full(4, 0.25)


@dataclass
class Motif:
    id: str
    name: str
    counts: np.ndarray                      # (L, 4) A C G T
    meta: dict = field(default_factory=dict)

    @property
    def length(self) -> int:
        return self.counts.shape[0]

    @property
    def label(self) -> str:
        return f"{self.name} ({self.id})" if self.name and self.name != self.id else self.id

    def probabilities(self, pseudo: float = 0.8, bg=UNIFORM) -> np.ndarray:
        bg = np.asarray(bg, dtype=float)
        n = self.counts.sum(1, keepdims=True)
        return (self.counts + pseudo * bg) / (n + pseudo)

    def pwm(self, pseudo: float = 0.8, bg=UNIFORM) -> np.ndarray:
        return np.log2(self.probabilities(pseudo, bg) / np.asarray(bg, dtype=float))

    def consensus(self) -> str:
        p = self.probabilities(0.0) if self.counts.sum() else self.counts
        out = []
        for row in p:
            j = int(np.argmax(row))
            out.append("ACGT"[j] if row[j] >= 0.5 else "ACGT"[j].lower())
        return "".join(out)

    def ic(self) -> np.ndarray:
        """Information content (bits) per position against a uniform background."""
        p = self.probabilities(0.0) if self.counts.min() >= 0 and self.counts.sum() else self.counts
        with np.errstate(divide="ignore", invalid="ignore"):
            h = -np.nansum(np.where(p > 0, p * np.log2(p), 0), axis=1)
        return 2 - h


# ---------------------------------------------------------------------------------------- readers

def read_motifs(path: str | Path) -> list[Motif]:
    """JASPAR (`>ID NAME` + four `A [ ... ]` rows), MEME minimal format, or a bare 4-row matrix."""
    with _open_text(path) as fh:
        text = fh.read()
    if re.search(r"^MEME version", text, re.M):
        return _read_meme(text)
    if ">" in text:
        return _read_jaspar(text)
    rows = [[float(x) for x in ln.replace("[", " ").replace("]", " ").split() if _num(x)]
            for ln in text.splitlines() if ln.strip()]
    return [Motif(Path(path).stem, Path(path).stem, np.array(rows[:4]).T)]


def _num(x):
    try:
        float(x)
        return True
    except ValueError:
        return False


def _read_jaspar(text: str) -> list[Motif]:
    out = []
    for block in text.split(">")[1:]:
        lines = [ln for ln in block.strip().splitlines() if ln.strip()]
        head = lines[0].split()
        mid, name = head[0], (head[1] if len(head) > 1 else head[0])
        rows = {}
        for ln in lines[1:]:
            ln = ln.strip()
            key = ln[0].upper()
            vals = [float(x) for x in ln[1:].replace("[", " ").replace("]", " ").split() if _num(x)]
            rows[key] = vals
        counts = np.array([rows[b] for b in "ACGT"], dtype=float).T
        out.append(Motif(mid, name, counts))
    return out


def _read_meme(text: str) -> list[Motif]:
    out = []
    parts = re.split(r"^MOTIF\s+", text, flags=re.M)[1:]
    for part in parts:
        lines = part.splitlines()
        head = lines[0].split()
        mid, name = head[0], (head[1] if len(head) > 1 else head[0])
        m = re.search(r"letter-probability matrix:.*?w=\s*(\d+)(?:.*?nsites=\s*([\d.]+))?", part)
        if not m:
            continue
        w = int(m.group(1))
        nsites = float(m.group(2)) if m.group(2) else 20.0
        idx = next(i for i, ln in enumerate(lines) if "letter-probability" in ln)
        rows = []
        for ln in lines[idx + 1:]:
            vals = [float(x) for x in ln.split() if _num(x)]
            if len(vals) == 4:
                rows.append(vals)
            if len(rows) == w:
                break
        out.append(Motif(mid, name, np.array(rows) * nsites))
    return out


def write_jaspar(motifs: list[Motif], path: str | Path) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for m in motifs:
            fh.write(f">{m.id}\t{m.name}\n")
            for j, b in enumerate("ACGT"):
                fh.write(f"{b}  [" + " ".join(f"{int(round(v)):6d}" for v in m.counts[:, j]) + " ]\n")


def select(motifs: list[Motif], query: str | None) -> list[Motif]:
    """Keep motifs whose id or name matches any comma-separated term (case-insensitive; `*` wildcard)."""
    if not query:
        return motifs
    pats = [re.compile("^" + re.escape(q.strip()).replace(r"\*", ".*") + "$", re.I) for q in query.split(",") if q.strip()]
    keep = [m for m in motifs if any(p.match(m.id) or p.match(m.name) or
                                     any(p.match(part) for part in re.split(r"::", m.name)) for p in pats)]
    if not keep:
        raise ValueError(f"no motif matches {query!r}")
    return keep


# ---------------------------------------------------------------------------------------- p-values

class ScoreDistribution:
    """Exact null distribution of a PWM score under an i.i.d. background."""

    def __init__(self, pwm: np.ndarray, bg=UNIFORM, bins_per_bit: int = 100):
        bg = np.asarray(bg, dtype=float)
        self.scale = bins_per_bit
        ints = np.round(pwm * bins_per_bit).astype(np.int64)
        self.offset = int(ints.min(1).sum())
        span = int((ints.max(1) - ints.min(1)).sum())
        dist = np.zeros(span + 1)
        dist[0] = 1.0
        cur = 0
        for row in ints:
            row0 = row - row.min()
            width = int(row0.max())
            new = np.zeros(span + 1)
            for k in range(4):
                new[row0[k]:row0[k] + cur + 1] += bg[k] * dist[:cur + 1]
            cur += width
            dist = new
        self.sf = np.cumsum(dist[::-1])[::-1]              # P(S >= offset + i)

    def pvalue(self, score):
        i = np.ceil(np.asarray(score) * self.scale - self.offset - 1e-9).astype(np.int64)
        i = np.clip(i, 0, len(self.sf) - 1)
        p = self.sf[i]
        return np.where(np.asarray(score) * self.scale - self.offset > len(self.sf) - 1, 0.0, p)

    def threshold(self, p: float) -> float:
        """Smallest score whose p-value is <= p."""
        if p >= 1:
            return -np.inf
        ok = np.flatnonzero(self.sf <= p)
        if len(ok) == 0:
            return np.inf
        return (ok[0] + self.offset) / self.scale


# ---------------------------------------------------------------------------------------- scanning

K = 4                    # bases per lookup block
BASE = 5                 # alphabet incl. N
NEG = -1e9


def kmer_index(codes: np.ndarray, k: int = K) -> np.ndarray:
    """Index of the k-mer starting at each position (base-5, padded with A past the end)."""
    pad = np.concatenate((codes, np.zeros(k, dtype=codes.dtype))).astype(np.int32)
    idx = np.zeros(len(codes), dtype=np.int32)
    for j in range(k):
        idx = idx * BASE + pad[j:j + len(codes)]
    return idx


def block_tables(pwm: np.ndarray, k: int = K) -> list[np.ndarray]:
    """Split an (L,4) PWM into lookup tables over base-5 k-mers; N inside the motif scores NEG."""
    L = pwm.shape[0]
    nb = -(-L // k)
    pad = np.zeros((nb * k, BASE))
    pad[:L, :4] = pwm
    pad[:L, 4] = NEG
    tables = []
    for b in range(nb):
        t = np.zeros(BASE ** k)
        for j in range(k):
            col = pad[b * k + j]
            t += np.repeat(np.tile(col, BASE ** j), BASE ** (k - 1 - j))
        tables.append(t.astype(np.float32))
    return tables


def scan_scores(kidx: np.ndarray, pwm: np.ndarray, k: int = K) -> np.ndarray:
    """Score of the motif starting at every position (positions running off the end are garbage and
    must be masked by the caller; sequences are separated by N runs so windows across them get NEG)."""
    n = len(kidx)
    out = np.zeros(n, dtype=np.float32)
    for b, t in enumerate(block_tables(pwm, k)):
        sl = kidx[b * k:]
        out[:n - b * k] += t[sl]
        if b:
            out[n - b * k:] = NEG
    return out


def revcomp_pwm(pwm: np.ndarray) -> np.ndarray:
    return pwm[::-1, ::-1].copy()
