"""Estimators: PAML reference values, model sanity and recovery of a known omega from simulated data."""
import numpy as np
import pandas as pd
import pytest

from er_helpers import DATA, simulate_pair
from evorate.codon import genetic_code
from evorate.io import encode, pair_table, read_alignment
from evorate.methods import CodonModel, f3x4, lwl85, ml_gy94, ml_with_lrt, ng86

GC = genetic_code(1)


@pytest.fixture(scope="module")
def abglobin():
    names, seqs = read_alignment(DATA / "validation" / "abglobin.fasta")
    X = {n: encode(s, GC) for n, s in zip(names, seqs)}
    ref = pd.read_csv(DATA / "validation" / "abglobin_paml.tsv", sep="\t", comment="#")
    return X, ref


def test_identical_sequences_give_zero():
    x = encode("ATGGCTGCAAAACTG" * 10, GC)
    r = ng86(pair_table(x, x, GC.n), GC)
    assert r["dN"] == 0 and r["dS"] == 0 and np.isnan(r["omega"])


def test_ng86_matches_paml(abglobin):
    X, ref = abglobin
    for _, r in ref.iterrows():
        out = ng86(pair_table(X[r.seq_1], X[r.seq_2], GC.n), GC)
        assert out["dN"] == pytest.approx(r.ng86_dN, abs=6e-5)
        assert out["dS"] == pytest.approx(r.ng86_dS, abs=6e-5)
        assert out["S"] + out["N"] == pytest.approx(3 * out["codons"])


@pytest.mark.parametrize("row", [0, 3, 6])  # close, medium and saturated (marsupial) pairs
def test_ml_matches_codeml(abglobin, row):
    X, ref = abglobin
    r = ref.iloc[row]
    out = ml_gy94(pair_table(X[r.seq_1], X[r.seq_2], GC.n), GC)
    for k in ("t", "kappa", "omega", "dN", "dS"):
        assert out[k] == pytest.approx(getattr(r, f"ml_{k}"), abs=3e-4), k
    assert out["S"] == pytest.approx(r.ml_S, abs=0.06)
    assert out["lnL"] == pytest.approx(r.ml_lnL, abs=0.15)


def test_rate_matrix_is_a_proper_markov_chain(abglobin):
    X, ref = abglobin
    F = pair_table(X["human"], X["rat"], GC.n)
    m = CodonModel(GC, f3x4(F, GC))
    P = m.P(0.7, 2.5, 0.3)
    assert np.allclose(P.sum(1), 1, atol=1e-10)
    assert (P > -1e-12).all()
    D = m.pi[:, None] * P
    assert np.allclose(D, D.T, atol=1e-12)          # reversibility


def test_lwl85_close_to_ng86(abglobin):
    X, _ = abglobin
    F = pair_table(X["human"], X["goat-cow"], GC.n)
    a, b = ng86(F, GC), lwl85(F, GC)
    assert b["dN"] == pytest.approx(a["dN"], rel=0.05)
    assert b["dS"] == pytest.approx(a["dS"], rel=0.05)


@pytest.mark.parametrize("omega,expect", [(0.2, "purifying"), (2.5, "positive")])
def test_ml_recovers_simulated_omega(omega, expect):
    s1, s2 = simulate_pair(t=0.6, kappa=2.0, omega=omega, n=1500, seed=3)
    F = pair_table(encode(s1, GC), encode(s2, GC), GC.n)
    r = ml_with_lrt(F, GC)
    assert r["omega"] == pytest.approx(omega, rel=0.3)
    assert r["kappa"] == pytest.approx(2.0, rel=0.35)
    assert r["p_lrt"] < 1e-3
    assert (r["omega"] < 1) == (expect == "purifying")


def test_ml_neutral_is_not_significant():
    s1, s2 = simulate_pair(t=0.5, kappa=2.0, omega=1.0, n=600, seed=11)
    r = ml_with_lrt(pair_table(encode(s1, GC), encode(s2, GC), GC.n), GC)
    assert r["p_lrt"] > 0.01
