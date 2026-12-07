"""Scan many sequences with many motifs: one concatenated array, k-mer lookup tables, both strands."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .motifs import Motif, ScoreDistribution, kmer_index, revcomp_pwm, scan_scores
from .seqio import encode


@dataclass
class Bank:
    """Sequences joined by runs of N so that no motif window spans two of them."""
    codes: np.ndarray
    starts: np.ndarray            # start of each sequence in `codes`
    lengths: np.ndarray
    ids: list[str]

    @classmethod
    def build(cls, seqs: list[str], ids: list[str], sep: int = 64) -> "Bank":
        parts, starts, pos = [], [], sep
        spacer = np.full(sep, 4, dtype=np.int8)
        parts.append(spacer)
        for s in seqs:
            c = encode(s)
            starts.append(pos)
            parts += [c, spacer]
            pos += len(c) + sep
        return cls(np.concatenate(parts), np.array(starts), np.array([len(s) for s in seqs]), list(ids))

    def composition(self) -> np.ndarray:
        cnt = np.bincount(self.codes[self.codes < 4], minlength=4)[:4].astype(float)
        f = (cnt + 1) / (cnt.sum() + 4)
        return (f + f[::-1]) / 2              # strand-symmetric

    def locate(self, pos: np.ndarray):
        i = np.searchsorted(self.starts, pos, side="right") - 1
        return i, pos - self.starts[i]


_G = {}


def _init(codes, starts, lengths):
    _G["kidx"] = kmer_index(codes)
    _G["starts"], _G["lengths"] = starts, lengths


def _scan_one(args):
    mid, pwm, thr = args
    kidx, starts = _G["kidx"], _G["starts"]
    L = pwm.shape[0]
    res = []
    for strand, w in (("+", pwm), ("-", revcomp_pwm(pwm))):
        sc = scan_scores(kidx, w)
        pos = np.flatnonzero(sc >= thr - 1e-4)
        if len(pos):
            i = np.searchsorted(starts, pos, side="right") - 1
            off = pos - starts[i]
            ok = (i >= 0) & (off >= 0) & (off + L <= _G["lengths"][np.maximum(i, 0)])
            res.append((strand, i[ok], off[ok], sc[pos[ok]]))
    return mid, res


def scan(bank: Bank, motifs: list[Motif], pvalue: float = 1e-4, bg=None, pseudo: float = 0.8,
         jobs: int = 1, log=None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (hits, motif_table). Hits have 0-based starts on the + strand of each sequence."""
    bg = bank.composition() if bg is None else np.asarray(bg, dtype=float)
    pwms, info, dists = {}, [], {}
    for m in motifs:
        w = m.pwm(pseudo, bg)
        d = ScoreDistribution(w, bg)
        thr = d.threshold(pvalue)
        pwms[m.id] = w
        dists[m.id] = d
        info.append({"motif": m.id, "tf": m.name, "length": m.length, "consensus": m.consensus(),
                     "max_score": float(w.max(1).sum()), "threshold": thr})
    tasks = [(m.id, pwms[m.id], next(x["threshold"] for x in info if x["motif"] == m.id)) for m in motifs]
    frames = []
    if jobs > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(jobs, initializer=_init, initargs=(bank.codes, bank.starts, bank.lengths)) as ex:
            results = ex.map(_scan_one, tasks, chunksize=4)
            results = list(results)
    else:
        _init(bank.codes, bank.starts, bank.lengths)
        results = [_scan_one(t) for t in tasks]
    for mid, res in results:
        for strand, i, off, sc in res:
            frames.append(pd.DataFrame({"motif": mid, "seq_idx": i.astype(np.int32), "start": off.astype(np.int32),
                                        "strand": strand, "score": sc.astype(np.float32)}))
    cols = ["motif", "seq_idx", "start", "strand", "score"]
    hits = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=cols)
    if len(hits):
        pv = np.empty(len(hits))
        for mid, idx in hits.groupby("motif").indices.items():
            pv[idx] = dists[mid].pvalue(hits["score"].to_numpy()[idx].astype(float))
        hits["pvalue"] = pv
        hits["motif"] = hits["motif"].astype("category")
    else:
        hits["pvalue"] = []
    return hits, pd.DataFrame(info)
