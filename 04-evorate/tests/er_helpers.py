"""Shared helpers for the EvoRate tests."""
from pathlib import Path

import numpy as np

from evorate.codon import genetic_code
from evorate.methods import CodonModel

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def simulate_pair(t: float, kappa: float, omega: float, n: int, seed: int = 0, code: int = 1):
    """Two codon sequences separated by distance t under the GY94 model (uniform codon frequencies)."""
    gc = genetic_code(code)
    pi = np.full(gc.n, 1 / gc.n)
    P = CodonModel(gc, pi).P(t, kappa, omega)
    P = np.clip(P, 0, None)
    P /= P.sum(1, keepdims=True)
    rng = np.random.default_rng(seed)
    x = rng.integers(0, gc.n, n)
    y = np.array([rng.choice(gc.n, p=P[i]) for i in x])
    return "".join(gc.codons[i] for i in x), "".join(gc.codons[j] for j in y)
