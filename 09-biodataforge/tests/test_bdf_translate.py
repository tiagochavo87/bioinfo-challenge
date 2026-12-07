from biodataforge.features import Segment, Transcript
from biodataforge.seqs import Genome
from biodataforge.translate import check_cds, compare_protein, pick_code, translate


def test_genetic_codes():
    assert translate("ATGTGA", 1) == "M*"
    assert translate("ATGTGA", 3) == "MW"            # yeast mitochondria: TGA = Trp
    assert translate("ATGAGA", 2) == "M*"            # vertebrate mitochondria: AGA = stop
    assert translate("GTGAAA", 11, first_is_start=True) == "MK"
    assert translate("ATGNNN", 1) == "MX"


def test_pick_code():
    t = Transcript("t", "chrM", "+")
    assert pick_code(t, 1, 2) == 2 and pick_code(Transcript("t", "chr1", "+"), 1, 2) == 1
    t.transl_table = 11
    assert pick_code(t, 1, 2) == 11


def _tx(seq, **kw):
    g = Genome({"c": seq})
    t = Transcript("t", "c", "+", cds=[Segment("c", 1, len(seq), "+")], **kw)
    return check_cds(t, g, 1)


def test_statuses():
    assert _tx("ATGAAATAA")["status"] == "ok"
    assert _tx("ATGTAAAAATAA")["status"] == "internal stop"
    assert _tx("ATGAAAAAA")["status"] == "no stop codon"
    assert _tx("AAGAAATAA")["status"] == "no start codon"
    assert _tx("ATGAAAATAA")["status"] == "length not a multiple of 3"
    assert _tx("AAGAAATAA", partial5=True)["status"] == "ok"


def test_compare_protein():
    assert compare_protein("MKV", "MKV*")["reference"] == "identical"
    d = compare_protein("TKV", "MKV")
    assert d["reference"] == "differs" and d["detail"] == "M1T"
