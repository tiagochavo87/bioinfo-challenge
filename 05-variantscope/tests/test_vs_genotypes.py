import numpy as np

from variantscope.genotypes import ABSENT, MISSING, decode_gt, genotype_classes, parse_block


def test_decode_gt():
    assert decode_gt("0|1") == (0, 1)
    assert decode_gt("./.") == (MISSING, MISSING)
    assert decode_gt("1") == (1, ABSENT)
    assert decode_gt(".") == (MISSING, ABSENT)
    assert decode_gt("10/2") == (10, 2)


def test_fast_and_slow_paths_agree():
    lines = ["0|0\t0|1\t1|1\t./.", "0/0\t1/1\t0/1\t0|0"]
    fast = parse_block(lines, ["GT", "GT"], 4)
    slow = parse_block([s.replace("\t", ":5\t") + ":5" for s in lines], ["GT:DP", "GT:DP"], 4)
    for a, b in zip(fast, slow):
        assert np.array_equal(a, b)
    assert fast[0].tolist() == [[0, 0, 1, MISSING], [0, 1, 0, 0]]


def test_mixed_widths_and_haploid():
    a1, a2 = parse_block(["0|0\t10|1\t1|2", "1\t0\t."], ["GT", "GT"], 3)
    assert a1[0].tolist() == [0, 10, 1] and a2[0].tolist() == [0, 1, 2]
    assert a2[1].tolist() == [ABSENT, ABSENT, ABSENT]
    cls = genotype_classes(a1, a2)
    assert cls["het"][0].tolist() == [False, True, True]
    assert cls["hom_alt"][1].tolist() == [True, False, False]
    assert cls["hom_ref"][1].tolist() == [False, True, False]
    assert cls["missing"][1].tolist() == [False, False, True]
