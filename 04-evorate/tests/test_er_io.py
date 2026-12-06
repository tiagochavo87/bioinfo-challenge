"""Reading GenBank CDS, alignments and ortholog tables; codon alignment."""
import pytest

from er_helpers import DATA
from evorate.codon import genetic_code
from evorate.io import GAP, STOP, codon_align, encode, read_alignment, read_cds, read_pairs, translate

GC11 = genetic_code(11)


def test_read_cds_from_genbank():
    cds = read_cds(DATA / "chloroplast" / "A_thaliana.gb")
    assert len(cds) == 85
    psba = next(c for c in cds if c.gene == "psbA")
    assert len(psba.seq) == 3 * 354 and psba.table == 11
    rps12 = [c for c in cds if c.gene == "rps12"]
    assert rps12 and all(len(c.seq) % 3 == 0 for c in rps12)    # trans-spliced gene joined correctly


def test_codon_alignment_keeps_reading_frame():
    a = "ATGGCTAAAGGTCTGTAA"           # M A K G L *
    b = "ATGGCTGGTCTGTAA"              # M A G L *  (one codon deleted)
    s1, s2 = codon_align(a, b, GC11)
    assert len(s1) == len(s2) and len(s1) % 3 == 0
    assert s1.replace("-", "") == a[:-3] and s2.replace("-", "") == b[:-3]
    assert translate(s2.replace("---", "NNN"), GC11) == "MAXGL"


def test_encode_marks_gaps_and_stops():
    x = encode("ATG---TAANNNGCT", GC11)
    assert x[1] == GAP and x[2] == STOP and x[3] < 0 and x[4] >= 0


def test_read_alignment_formats(tmp_path):
    names, seqs = read_alignment(DATA / "lysin" / "lysin.fasta")
    assert len(names) == 25 and len(seqs[0]) == 405
    phy = tmp_path / "x.phy"
    phy.write_text("2 9\nseqA  ATG AAA CCC\nseqB  ... ..G ..T\n", encoding="utf-8")
    names, seqs = read_alignment(phy)
    assert names == ["seqA", "seqB"] and seqs[1] == "ATGAAGCCT"     # PAML dot notation
    bad = tmp_path / "bad.fasta"
    bad.write_text(">a\nATGA\n>b\nATGA\n", encoding="utf-8")
    with pytest.raises(ValueError, match="multiple of 3"):
        read_alignment(bad)


def test_read_pairs_orthologfinder_table():
    df = read_pairs(DATA / "chloroplast" / "A_thaliana__N_tabacum.orthologs.tsv")
    assert {"a", "b", "tie"} <= set(df.columns) and len(df) == 97
