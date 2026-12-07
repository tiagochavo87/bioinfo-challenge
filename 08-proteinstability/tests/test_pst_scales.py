from proteinstability import scales as S


def test_dipeptide_table_complete_and_published_values():
    m = S.diwv_matrix()
    assert m.shape == (S.N_ALL, S.N_ALL)
    c = S.CODE
    assert m[c["F"], c["Y"]] == 33.601 and m[c["K"], c["Q"]] == 24.64      # ExPASy's own two odd weights
    assert m[c["M"], c["H"]] == 58.28 and m[c["Y"], c["R"]] == -15.91
    assert (m[S.N_STD:, :] == 1).all() and (m[:, S.N_STD:] == 1).all()     # non-standard pairs are neutral


def test_tables_cover_every_residue():
    for a in S.STANDARD:
        assert a in S.AVG_RESIDUE and a in S.MONO_RESIDUE and a in S.HALF_LIFE and a in S.RESIDUE_ATOMS
        for scale in S.HYDROPATHY.values():
            assert a in scale
    assert len(S.PKA) == 9 and all(set(v) == {"C", "D", "E", "H", "K", "R", "Y", "cTer", "nTer"} for v in S.PKA.values())


def test_residue_mass_plus_water_gives_amino_acid():
    # glycine 75.0666 Da, tryptophan 204.2252 Da (average)
    assert abs(S.AVG_RESIDUE["G"] + S.WATER_AVG - 75.067) < 1e-3
    assert abs(S.AVG_RESIDUE["W"] + S.WATER_AVG - 204.228) < 5e-3
    assert abs(S.MONO_RESIDUE["G"] + S.WATER_MONO - 75.032028) < 1e-5
