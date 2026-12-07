"""Vectorised engine: every index for every protein of a proteome from one integer array.

All sequences are concatenated into one array of residue codes; composition is a single bincount, dipeptide
weights a single lookup, and the isoelectric point a bisection run on all proteins at once. A human proteome
(20,000 proteins, 11 million residues) takes a few seconds.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import scales as S

CODE_LUT = np.full(256, S.CODE["X"], dtype=np.uint8)
for _a, _i in S.CODE.items():
    CODE_LUT[ord(_a)] = _i
_IDX = {a: S.CODE[a] for a in S.ALPHABET}


def encode(seqs: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """Concatenated residue codes and start offsets (len n+1)."""
    lengths = np.fromiter((len(s) for s in seqs), dtype=np.int64, count=len(seqs))
    offsets = np.zeros(len(seqs) + 1, dtype=np.int64)
    np.cumsum(lengths, out=offsets[1:])
    buf = np.frombuffer("".join(seqs).encode("ascii", errors="replace"), dtype=np.uint8)
    return CODE_LUT[buf], offsets


class Proteome:
    """Encoded sequences plus their composition matrix."""

    def __init__(self, seqs: list[str]):
        if any(len(s) == 0 for s in seqs):
            raise ValueError("empty sequence")
        self.seqs = seqs
        self.codes, self.offsets = encode(seqs)
        self.n = len(seqs)
        self.length = np.diff(self.offsets)
        self.owner = np.repeat(np.arange(self.n), self.length)
        self.counts = np.bincount(self.owner * S.N_ALL + self.codes, minlength=self.n * S.N_ALL) \
            .reshape(self.n, S.N_ALL).astype(float)
        self.first = self.codes[self.offsets[:-1]]
        self.last = self.codes[self.offsets[1:] - 1]

    def count(self, letters: str) -> np.ndarray:
        return self.counts[:, [_IDX[a] for a in letters]].sum(axis=1)

    def frac(self, letters: str) -> np.ndarray:
        return self.count(letters) / self.length

    # ------------------------------------------------------------------ mass, hydropathy, simple indices

    def molecular_weight(self, monoisotopic: bool = False) -> np.ndarray:
        m = S.mass_vector(monoisotopic)
        return self.counts @ m + (S.WATER_MONO if monoisotopic else S.WATER_AVG)

    def gravy(self, scale: str = "kd") -> np.ndarray:
        return self.counts @ S.vector(S.HYDROPATHY[scale], 0.0) / self.length

    def aliphatic_index(self) -> np.ndarray:
        return 100 * (self.count("A") + 2.9 * self.count("V") + 3.9 * self.count("IL")) / self.length

    def aromaticity(self) -> np.ndarray:
        return self.frac("FWY")

    def extinction(self) -> tuple[np.ndarray, np.ndarray]:
        """Molar extinction coefficient at 280 nm: (all Cys reduced, all Cys paired as cystines)."""
        red = self.count("W") * S.EXT_TRP + self.count("Y") * S.EXT_TYR
        return red, red + np.floor(self.count("C") / 2) * S.EXT_CYSTINE

    def instability_index(self) -> np.ndarray:
        """Guruprasad et al. 1990: (10 / L) * sum of dipeptide weights."""
        w = S.diwv_matrix()[self.codes[:-1], self.codes[1:]]
        same = self.owner[:-1] == self.owner[1:]
        total = np.bincount(self.owner[:-1][same], weights=w[same], minlength=self.n)
        return 10.0 * total / self.length

    # ------------------------------------------------------------------ charge and pI

    def _charge_terms(self, scale: str):
        pk = S.PKA[scale]
        n_pk = np.full(self.n, pk["nTer"])
        c_pk = np.full(self.n, pk["cTer"])
        if scale == "bjellqvist":
            for a, v in S.BJELLQVIST_NTERM.items():
                n_pk[self.first == _IDX[a]] = v
            for a, v in S.BJELLQVIST_CTERM.items():
                c_pk[self.last == _IDX[a]] = v
        pos = [(self.count(a), pk[a]) for a in S.POSITIVE]
        neg = [(self.count(a), pk[a]) for a in S.NEGATIVE]
        return n_pk, c_pk, pos, neg

    def charge(self, ph, scale: str = "bjellqvist", terms=None) -> np.ndarray:
        """Net charge (Henderson-Hasselbalch) at pH; `ph` may be a scalar or one value per protein."""
        n_pk, c_pk, pos, neg = terms or self._charge_terms(scale)
        ph = np.asarray(ph, dtype=float)
        q = 1.0 / (1.0 + 10 ** (ph - n_pk)) - 1.0 / (1.0 + 10 ** (c_pk - ph))
        for cnt, pk in pos:
            q = q + cnt / (1.0 + 10 ** (ph - pk))
        for cnt, pk in neg:
            q = q - cnt / (1.0 + 10 ** (pk - ph))
        return q

    def isoelectric_point(self, scale: str = "bjellqvist", tol: float = 1e-6) -> np.ndarray:
        """Bisection on [0, 14] for all proteins at once (charge falls monotonically with pH)."""
        terms = self._charge_terms(scale)
        lo, hi = np.zeros(self.n), np.full(self.n, 14.0)
        while np.max(hi - lo) > tol:
            mid = (lo + hi) / 2
            above = self.charge(mid, scale, terms) > 0
            lo = np.where(above, mid, lo)
            hi = np.where(above, hi, mid)
        return (lo + hi) / 2

    # ------------------------------------------------------------------ membrane segments

    def tm_segments(self, window: int = 19, threshold: float = 1.6) -> np.ndarray:
        """Kyte & Doolittle 1982: stretches whose 19-residue mean hydropathy exceeds 1.6 (one count per run)."""
        kd = S.vector(S.HYDROPATHY["kd"], 0.0)[self.codes]
        cs = np.concatenate([[0.0], np.cumsum(kd)])
        start = np.arange(len(kd) - window + 1)
        if len(start) == 0:
            return np.zeros(self.n, dtype=int)
        mean = (cs[start + window] - cs[start]) / window
        ok = self.owner[start] == self.owner[start + window - 1]
        hit = ok & (mean > threshold)
        prev = np.concatenate([[False], hit[:-1]]) & np.concatenate([[False], ok[:-1]])
        prev &= np.concatenate([[False], self.owner[start[1:]] == self.owner[start[:-1]]])
        run_start = hit & ~prev
        return np.bincount(self.owner[start][run_start], minlength=self.n)

    # ------------------------------------------------------------------ everything

    def table(self, ids=None, names=None, ph: float = 7.0, pka: str = "bjellqvist",
              hydropathy: str = "kd") -> pd.DataFrame:
        mw = self.molecular_weight()
        ext_red, ext_cys = self.extinction()
        pi = self.isoelectric_point(pka)
        nonstd = self.counts[:, S.N_STD:].sum(axis=1).astype(int)
        df = pd.DataFrame({
            "id": ids if ids is not None else [f"seq{i + 1}" for i in range(self.n)],
            "name": names if names is not None else [""] * self.n,
            "length": self.length,
            "mw": mw,
            "mw_mono": self.molecular_weight(True),
            "pi": pi,
            f"charge_ph{ph:g}": self.charge(ph, pka),
            "gravy": self.gravy(hydropathy),
            "instability": self.instability_index(),
            "aliphatic": self.aliphatic_index(),
            "aromaticity": self.aromaticity(),
            "ext_reduced": ext_red,
            "ext_cystines": ext_cys,
            "abs01_reduced": ext_red / mw,
            "abs01_cystines": ext_cys / mw,
            "helix": self.frac(S.HELIX), "turn": self.frac(S.TURN), "sheet": self.frac(S.SHEET),
            "ivywrel": self.frac(S.IVYWREL),
            "cvp_bias": 100 * (self.frac(S.CHARGED) - self.frac(S.POLAR_UNCHARGED)),
            "charged": self.frac(S.CHARGED),
            "acidic": self.frac("DE"), "basic": self.frac("KR"),
            "disorder_promoting": self.frac(S.DISORDER_PROMOTING),
            "tm_segments": self.tm_segments(),
            "first_residue": [S.ALPHABET[c] for c in self.first],
            "nonstandard": nonstd,
        })
        df["stable"] = df.instability < 40
        return df

    def composition(self) -> pd.DataFrame:
        """Percent of each standard residue per protein."""
        return pd.DataFrame(100 * self.counts[:, :S.N_STD] / self.length[:, None], columns=list(S.STANDARD))


# ---------------------------------------------------------------------- single-protein helpers

def window_profile(seq: str, scale: dict, window: int) -> np.ndarray:
    """Mean of a residue scale in a centred sliding window (NaN at the edges)."""
    v = np.array([scale.get(a, 0.0) for a in seq])
    out = np.full(len(seq), np.nan)
    if len(seq) >= window:
        m = np.convolve(v, np.ones(window) / window, mode="valid")
        h = window // 2
        out[h:h + len(m)] = m
    return out


def local_instability(seq: str, window: int = 30) -> np.ndarray:
    """Instability index of each window of `window` residues, centred."""
    codes, _ = encode([seq])
    w = S.diwv_matrix()[codes[:-1], codes[1:]]
    out = np.full(len(seq), np.nan)
    if len(seq) > window:
        cs = np.concatenate([[0.0], np.cumsum(w)])
        s = (cs[window - 1:] - cs[:len(cs) - window + 1]) * 10.0 / window
        h = window // 2
        out[h:h + len(s)] = s[:len(seq) - h]
    return out


def tm_runs(seq: str, window: int = 19, threshold: float = 1.6) -> list[tuple[int, int]]:
    """(start, end) 1-based residue spans of the hydrophobic stretches counted by `tm_segments`."""
    prof = window_profile(seq, S.HYDROPATHY["kd"], window)
    hit = np.nan_to_num(prof, nan=-9) > threshold
    runs, i = [], 0
    while i < len(hit):
        if hit[i]:
            j = i
            while j + 1 < len(hit) and hit[j + 1]:
                j += 1
            h = window // 2
            runs.append((max(1, i - h + 1), min(len(seq), j + h + 1)))
            i = j + 1
        else:
            i += 1
    return runs


def half_life(seq: str) -> dict:
    t = S.HALF_LIFE.get(seq[0])
    if not t:
        return {}
    return {"mammalian reticulocytes, in vitro": t[0], "yeast, in vivo": t[1], "E. coli, in vivo": t[2]}


def formula(seq: str) -> str | None:
    """Molecular formula (ExPASy style, e.g. C535H841N143O153S8); None if the sequence has B, Z, J or X."""
    tot = np.array([0, 2, 0, 1, 0, 0])  # one water
    for a in seq:
        if a not in S.RESIDUE_ATOMS:
            return None
        tot = tot + np.array(S.RESIDUE_ATOMS[a])
    return "".join(f"{e}{n}" for e, n in zip(S.ELEMENTS, tot) if n)
