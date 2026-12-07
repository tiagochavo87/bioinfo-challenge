import gzip

import pytest

from proteinstability.seqio import clean, parse_header, read_any, read_fasta
from pst_helpers import write


def test_uniprot_header():
    acc, name, org, gene = parse_header("sp|P00698|LYSC_CHICK Lysozyme C OS=Gallus gallus OX=9031 GN=LYZ PE=1 SV=1")
    assert (acc, name, org, gene) == ("P00698", "Lysozyme C", "Gallus gallus", "LYZ")
    assert parse_header("my_protein some description")[:2] == ("my_protein", "some description")


def test_clean_sequence():
    assert clean("mk tl-v*") == ("MKTLV", 0)
    assert clean("MK1 2TL.V") == ("MKTLV", 0)
    assert clean("MK#V") == ("MKXV", 1)


def test_fasta_plain_and_gzip(tmp_path):
    text = ">a desc\nMKV\nLL\n>b\nMKKK*\n>c\n\n"
    write(tmp_path, "p.fa", text)
    with gzip.open(tmp_path / "p.fa.gz", "wt", encoding="utf-8") as fh:
        fh.write(text)
    for f in ("p.fa", "p.fa.gz"):
        r = read_fasta(tmp_path / f)
        assert r.ids == ["a", "b"] and r.seqs == ["MKVLL", "MKKK"]   # empty record c dropped


def test_not_fasta(tmp_path):
    with pytest.raises(ValueError):
        read_fasta(write(tmp_path, "x.fa", "hello\n"))
    with pytest.raises(ValueError):
        read_any(write(tmp_path, "x.tsv", "a\tb\n1\t2\n"))


def test_tsv_input_and_min_length(tmp_path):
    r = read_any(write(tmp_path, "t.tsv", "id\tsequence\tother\np1\tMKVL\t1\np2\tMK\t2\n"), min_length=3)
    assert r.ids == ["p1"] and r.seqs == ["MKVL"]


def test_windows_line_endings(tmp_path):
    p = tmp_path / "w.fa"
    p.write_bytes(b">a\r\nMKV\r\nLL\r\n")
    assert read_fasta(p).seqs == ["MKVLL"]
