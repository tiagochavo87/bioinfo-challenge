"""dN/dS estimators for one pair of aligned coding sequences.

Every function takes ``F``, the (n, n) table of aligned codon pairs (``F[i, j]`` = number of alignment columns
with sense codon *i* in sequence 1 and sense codon *j* in sequence 2). Columns with a gap, an ambiguous base
or a stop codon in either sequence never enter ``F`` (pairwise deletion). Working on ``F`` makes the methods,
the codon bootstrap and the sliding windows the same code.

Methods
-------
* ``ng86``  Nei & Gojobori (1986): counting sites and differences, equal weight for every pathway that avoids
  stop codons, Jukes-Cantor correction. Sites follow PAML (mutations to stop codons are not sites; S and N are
  then rescaled so that S + N = 3 x codons).
* ``lwl85`` Li, Wu & Luo (1985): positions split into 0-, 2- and 4-fold degenerate, transitions and
  transversions corrected separately with Kimura's two-parameter model, so the method allows for a
  transition / transversion bias.
* ``ml_gy94`` maximum likelihood under the codon model of Goldman & Yang (1994) with F3x4 codon frequencies
  from the pair, estimating t, kappa and omega = dN/dS; a likelihood-ratio test of omega = 1 comes with it.
"""
from __future__ import annotations

import math
import warnings

import numpy as np
from scipy import optimize, stats

from .codon import GeneticCode

NAN = float("nan")


def _jc(p: float) -> float:
    """Jukes-Cantor distance; NaN when the proportion is too high to correct (saturation)."""
    a = 1 - 4 * p / 3
    return -0.75 * math.log(a) + 0.0 if a > 0 else NAN  # + 0.0 turns -0.0 into 0.0


def _ratio(dn: float, ds: float) -> float:
    if not (ds == ds and dn == dn) or ds <= 0:
        return NAN
    return dn / ds


# ------------------------------------------------------------------ NG86


def ng86_parts(F: np.ndarray, gc: GeneticCode) -> tuple[float, float, float, float, float]:
    """Raw NG86 totals (codons, S, N, Sd, Nd) before the stop-codon rescaling."""
    L = float(F.sum())
    s_c = gc.ng_syn / 3.0
    n_c = 3.0 - gc.ng_stop / 3.0 - s_c
    r, c = F.sum(1), F.sum(0)
    S = 0.5 * float(r @ s_c + c @ s_c)
    N = 0.5 * float(r @ n_c + c @ n_c)
    Sd = float((F * gc.ng_sd).sum())
    Nd = float((F * gc.ng_nd).sum())
    return L, S, N, Sd, Nd


def ng86_from_parts(L: float, S: float, N: float, Sd: float, Nd: float) -> dict:
    if L <= 0 or S <= 0 or N <= 0:
        return dict(codons=L, S=S, N=N, Sd=Sd, Nd=Nd, pS=NAN, pN=NAN, dS=NAN, dN=NAN, omega=NAN,
                    se_dS=NAN, se_dN=NAN)
    y = 3 * L / (S + N)
    S, N = S * y, N * y
    pS, pN = Sd / S, Nd / N
    dS, dN = _jc(pS), _jc(pN)

    def se(p, sites):
        return math.sqrt(9 * p * (1 - p) / ((3 - 4 * p) ** 2 * sites)) if 0 <= p < 0.75 else NAN

    return dict(codons=L, S=S, N=N, Sd=Sd, Nd=Nd, pS=pS, pN=pN, dS=dS, dN=dN, omega=_ratio(dN, dS),
                se_dS=se(pS, S), se_dN=se(pN, N))


def ng86(F: np.ndarray, gc: GeneticCode) -> dict:
    """Nei & Gojobori (1986) dN, dS and omega, with the large-sample standard errors and the Z-test of
    Nei & Kumar (2000) for dN != dS."""
    out = ng86_from_parts(*ng86_parts(F, gc))
    sd = math.hypot(out["se_dN"], out["se_dS"])
    if sd == sd and sd > 0 and out["dN"] == out["dN"] and out["dS"] == out["dS"]:
        z = (out["dN"] - out["dS"]) / sd
        out["z"], out["p_z"] = z, 2 * stats.norm.sf(abs(z))
    else:
        out["z"], out["p_z"] = NAN, NAN
    return out


# ------------------------------------------------------------------ LWL85


def lwl85(F: np.ndarray, gc: GeneticCode) -> dict:
    """Li, Wu & Luo (1985). Degeneracy classes are averaged between the two codons of each column."""
    fold_counts = np.stack([(gc.fold == k).sum(1) for k in range(3)], axis=1)  # (n, 3)
    r, c = F.sum(1), F.sum(0)
    L = 0.5 * (r @ fold_counts + c @ fold_counts)                              # L0, L2, L4
    P = np.einsum("ij,ijk->k", F, gc.lwl_ts)
    Q = np.einsum("ij,ijk->k", F, gc.lwl_tv)
    out = dict(L0=L[0], L2=L[1], L4=L[2], dN=NAN, dS=NAN, omega=NAN)
    if (L <= 0).any():
        return out
    P, Q = P / L, Q / L
    a, b = 1 - 2 * P - Q, 1 - 2 * Q
    if (a <= 0).any() or (b <= 0).any():
        return out  # saturated
    A = -0.5 * np.log(a) + 0.25 * np.log(b)   # transitional distance per class
    B = -0.5 * np.log(b)                      # transversional distance per class
    dS = 3 * (L[1] * A[1] + L[2] * (A[2] + B[2])) / (L[1] + 3 * L[2])
    dN = 3 * (L[1] * B[1] + L[0] * (A[0] + B[0])) / (2 * L[1] + 3 * L[0])
    out.update(dS=float(dS), dN=float(dN), omega=_ratio(float(dN), float(dS)))
    return out


# ------------------------------------------------------------------ ML (Goldman & Yang 1994)


def f3x4(F: np.ndarray, gc: GeneticCode) -> np.ndarray:
    """Codon frequencies from the nucleotide frequencies at each codon position of both sequences."""
    counts = F.sum(1) + F.sum(0)
    f = np.full((3, 4), 1e-12)
    for k, cod in enumerate(gc.codons):
        for p in range(3):
            f[p, "TCAG".index(cod[p])] += counts[k]
    f /= f.sum(1, keepdims=True)
    pi = np.array([f[0, "TCAG".index(c[0])] * f[1, "TCAG".index(c[1])] * f[2, "TCAG".index(c[2])]
                   for c in gc.codons])
    return pi / pi.sum()


class CodonModel:
    """GY94-type rate matrix with fixed codon frequencies; caches the eigen-decomposition per (kappa, omega)."""

    def __init__(self, gc: GeneticCode, pi: np.ndarray):
        self.gc, self.pi = gc, np.maximum(pi, 1e-12)
        self.sq = np.sqrt(self.pi)
        self.one = gc.one_diff.astype(float)
        self.ts = (gc.one_diff & gc.ts).astype(float)
        self.ns = (gc.one_diff & ~gc.syn).astype(float)
        self._key = None

    def rates(self, kappa: float, omega: float) -> tuple[np.ndarray, float]:
        R = self.one * (1 + (kappa - 1) * self.ts) * (1 + (omega - 1) * self.ns)
        mr = float(self.pi @ R @ self.pi)
        return R, mr

    def decompose(self, kappa: float, omega: float):
        key = (kappa, omega)
        if key != self._key:
            R, mr = self.rates(kappa, omega)
            Bsym = self.sq[:, None] * R * self.sq[None, :]
            Bsym[np.diag_indices_from(Bsym)] = -(R @ self.pi)
            w, U = np.linalg.eigh(Bsym / mr)
            self._eig = (w, U)
            self._key = key
        return self._eig

    def P(self, t: float, kappa: float, omega: float) -> np.ndarray:
        """Full transition matrix P(t) (used by tests and diagnostics)."""
        w, U = self.decompose(kappa, omega)
        M = (U * np.exp(w * t)) @ U.T
        return M * (1 / self.sq)[:, None] * self.sq[None, :]

    def lnL(self, F_idx, t: float, kappa: float, omega: float) -> float:
        """log-likelihood of the observed codon pairs; only the needed P(t) entries are computed."""
        i, j, n = F_idx
        w, U = self.decompose(kappa, omega)
        pij = ((U[i] * U[j]) @ np.exp(w * t)) * self.sq[j] / self.sq[i]
        return float((n * (np.log(self.pi[i]) + np.log(np.maximum(pij, 1e-300)))).sum())

    def syn_fraction(self, kappa: float, omega: float) -> float:
        """Proportion of substitutions that are synonymous under the model (rho_S)."""
        R, mr = self.rates(kappa, omega)
        flux = self.pi[:, None] * R * self.pi[None, :]
        return float((flux * self.gc.syn).sum() / flux.sum())


def ml_gy94(F: np.ndarray, gc: GeneticCode, fix_omega: float | None = None, t0: float | None = None) -> dict:
    """Maximum-likelihood t, kappa and omega for one pair (codon frequencies F3x4 from the pair).

    dS and dN follow Goldman & Yang (1994) / PAML: S = 3 L rho1_S with rho1_S the synonymous fraction of
    substitutions when omega = 1, dS = t rho_S / (3 rho1_S) and dN = t rho_N / (3 rho1_N).
    """
    L = float(F.sum())
    out = dict(t=NAN, kappa=NAN, omega=NAN, lnL=NAN, dN=NAN, dS=NAN, S=NAN, N=NAN)
    if L <= 0:
        return out
    model = CodonModel(gc, f3x4(F, gc))
    i, j = np.nonzero(F)
    F_idx = (i, j, F[i, j])
    lo, hi = np.log([1e-6, 0.01, 1e-3]), np.log([50.0, 999.0, 99.0])

    def unpack(x):
        t, k = math.exp(x[0]), math.exp(x[1])
        w = fix_omega if fix_omega is not None else math.exp(x[2])
        return t, k, w

    def nll(x):
        return -model.lnL(F_idx, *unpack(x))

    if t0 is None or not (t0 == t0) or t0 <= 0:
        t0 = 0.3
    t0 = min(max(t0, 1e-4), 10.0)
    starts = [(t0, 2.0, 0.3), (t0, 3.0, 1.2)]
    best = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for t_s, k_s, w_s in starts:
            x0 = np.log([t_s, k_s, w_s])
            nd = 2 if fix_omega is not None else 3
            r = optimize.minimize(nll, x0[:nd], method="L-BFGS-B",
                                  bounds=list(zip(lo[:nd], hi[:nd])), options={"ftol": 1e-12, "gtol": 1e-8})
            if best is None or r.fun < best.fun:
                best = r
    t, kappa, omega = unpack(best.x)
    rho_s = model.syn_fraction(kappa, omega)
    rho1_s = model.syn_fraction(kappa, 1.0)
    dS = t * rho_s / (3 * rho1_s) if rho1_s > 0 else NAN
    dN = t * (1 - rho_s) / (3 * (1 - rho1_s)) if rho1_s < 1 else NAN
    out.update(t=t, kappa=kappa, omega=omega, lnL=-float(best.fun), dN=dN, dS=dS,
               S=3 * L * rho1_s, N=3 * L * (1 - rho1_s))
    return out


def ml_with_lrt(F: np.ndarray, gc: GeneticCode, t0: float | None = None) -> dict:
    """ML estimates plus the likelihood-ratio test of omega = 1 (chi-square, 1 d.f.)."""
    free = ml_gy94(F, gc, t0=t0)
    if free["lnL"] != free["lnL"]:
        return {**free, "lnL_w1": NAN, "lrt": NAN, "p_lrt": NAN}
    null = ml_gy94(F, gc, fix_omega=1.0, t0=free["t"])
    stat = max(0.0, 2 * (free["lnL"] - null["lnL"]))
    return {**free, "lnL_w1": null["lnL"], "lrt": stat, "p_lrt": float(stats.chi2.sf(stat, 1))}
