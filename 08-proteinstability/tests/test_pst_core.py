import numpy as np
import pandas as pd
import pytest

from proteinstability.core import Proteome, formula, half_life, local_instability, tm_runs, window_profile
from proteinstability import scales as S
from pst_helpers import EXPASY, HBB, INSULIN

REF = pd.DataFrame(EXPASY)


@pytest.fixture(scope="module")
def table():
    return Proteome(list(REF.sequence)).table(list(REF.accession))


@pytest.mark.parametrize("col,digits", [("mw", 2), ("aliphatic", 2), ("gravy", 3), ("ext_cystines", 0),
                                        ("ext_reduced", 0)])
def test_matches_expasy_exactly(table, col, digits):
    assert np.allclose(table[col].round(digits), REF[col], atol=0.1 * 10 ** -digits)


def test_pi_matches_expasy(table):
    d = (table.pi.round(2) - REF.pi).abs()
    assert (d <= 0.005).sum() >= 44 and d.max() <= 0.05


def test_instability_matches_expasy_for_standard_sequences(table):
    std = REF.sequence.map(lambda s: set(s) <= set(S.STANDARD))
    assert ((table.instability.round(2) - REF.instability).abs()[std] <= 0.011).all()


def test_formula_matches_expasy():
    for r in EXPASY:
        if r["formula"]:
            assert formula(r["sequence"]) == r["formula"], r["accession"]
    assert formula("AXA") is None


def test_textbook_examples():
    p = Proteome(["SDKEVDEVDAALSDLEITLE", "QWGRRCCGWGPGRRYCVRWC"])
    assert p.aliphatic_index()[0] == pytest.approx(117.0)
    assert p.instability_index()[1] == pytest.approx(83.68, abs=0.005)


def test_vectorised_equals_one_by_one():
    seqs = [INSULIN, HBB, "MKKLLPTAAAGLLLLAAQPAMA", "WWWW"]
    allp = Proteome(seqs).table()
    for i, s in enumerate(seqs):
        one = Proteome([s]).table().iloc[0]
        for c in ("mw", "pi", "gravy", "instability", "aliphatic", "charge_ph7", "tm_segments"):
            assert allp.iloc[i][c] == pytest.approx(one[c])


def test_charge_falls_with_ph_and_is_zero_at_pi():
    p = Proteome([INSULIN, HBB])
    ph = np.linspace(0, 14, 50)
    q = np.array([p.charge(x) for x in ph])
    assert (np.diff(q, axis=0) < 0).all()
    assert np.abs(p.charge(p.isoelectric_point())).max() < 1e-4


def test_pi_without_charged_side_chains_is_set_by_termini():
    pi = Proteome(["GGGGGGGG"]).isoelectric_point()[0]
    assert pi == pytest.approx((7.5 + 3.55) / 2, abs=1e-4)


def test_terminal_residue_pks_only_with_bjellqvist():
    a, b = Proteome(["AGGGGGD"]), Proteome(["GGGGGGG"])
    assert a.isoelectric_point()[0] != pytest.approx(b.isoelectric_point()[0], abs=0.3)
    e = Proteome(["AGGGGGG", "GGGGGGG"]).isoelectric_point("emboss")
    assert e[0] == pytest.approx(e[1])


def test_hydrophobic_segments_counted_per_run_and_never_across_proteins():
    polar = "SKDEQNRSTGKDEQNRST"
    one = polar + "L" * 22 + polar
    two = polar + "L" * 22 + polar * 2 + "I" * 22 + polar
    tail, head = polar + "L" * 12, "L" * 12 + polar   # 24 L only if the two proteins were glued together
    p = Proteome([one, two, polar * 3, tail, head])
    assert list(p.tm_segments()) == [1, 2, 0, 0, 0]
    assert len(tm_runs(two)) == 2


def test_ambiguous_letters_follow_expasy():
    p = Proteome(["GAVLKAAAAAG", "GAVLKBAAAAG", "GAVLKXAAAAG"])
    assert list(np.round(p.molecular_weight(), 2)) == [899.06, 942.63, 939.31]
    assert list(np.round(p.gravy(), 3)) == [1.282, 0.800, 1.118]


def test_empty_sequence_rejected():
    with pytest.raises(ValueError):
        Proteome(["MK", ""])


def test_profiles_and_half_life():
    w = window_profile("A" * 9 + "R" * 9, S.HYDROPATHY["kd"], 9)
    assert np.isnan(w[0]) and w[4] == pytest.approx(1.8) and w[13] == pytest.approx(-4.5)
    li = local_instability(HBB, 30)
    assert np.isnan(li[0]) and np.isfinite(li[len(HBB) // 2])
    assert half_life("MKV")["mammalian reticulocytes, in vitro"] == "30 hours"
    assert half_life("RKV")["E. coli, in vivo"] == "2 min"
