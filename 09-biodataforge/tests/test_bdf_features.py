import pytest

from biodataforge import features as F
from biodataforge.seqs import Genome
from biodataforge.translate import cds_sequence, check_all
from bdf_helpers import EX1, G1_PROTEIN, G2_PROTEIN, GENBANK, MINUS_CDS, TOY, TOY_GTF, write


@pytest.fixture
def toy(tmp_path):
    return F.read_annotation(write(tmp_path, "toy.gtf", TOY_GTF)), Genome({"toy": TOY})


def test_gtf_stop_codon_joined_and_translated(toy):
    ann, g = toy
    t1, t2 = ann.transcripts
    assert [(s.start, s.end) for s in t1.cds] == [(3, 9), (24, 31)]        # stop codon 29-31 joined
    assert [(s.start, s.end) for s in t2.cds] == [(37, 48)]                # minus strand, stop 37-39 joined
    assert cds_sequence(t1, g) == EX1 + "CTGCCTAA" and cds_sequence(t2, g) == MINUS_CDS
    df = check_all(ann.transcripts, g)
    assert list(df.protein) == [G1_PROTEIN, G2_PROTEIN] and set(df.status) == {"ok"}
    assert t1.phase_conflicts == 0


def test_wrong_phase_is_detected(tmp_path):
    ann = F.read_annotation(write(tmp_path, "p.gtf", TOY_GTF.replace('\t2\tgene_id "g1"', '\t1\tgene_id "g1"')))
    assert ann.transcripts[0].phase_conflicts == 1


@pytest.mark.parametrize("fmt", ["gff3", "gtf", "bed"])
def test_round_trip_keeps_cds(toy, tmp_path, fmt):
    ann, g = toy
    text = {"gff3": F.to_gff3, "gtf": F.to_gtf, "bed": F.to_bed12}[fmt](ann)
    back = F.read_annotation(write(tmp_path, f"x.{fmt}", text))
    seqs = sorted(cds_sequence(t, g) for t in back.transcripts if t.cds)
    assert seqs == sorted([EX1 + "CTGCCTAA", MINUS_CDS])


def test_gff3_output_has_phases_and_hierarchy(toy):
    text = F.to_gff3(toy[0], {"toy": len(TOY)})
    cds = [ln.split("\t") for ln in text.splitlines() if "\tCDS\t" in ln]
    assert [c[7] for c in cds if c[6] == "+"] == ["0", "2"]
    assert "##sequence-region toy 1 50" in text and "Parent=gene:g1" in text


def test_gtf_writer_splits_stop_across_exons(tmp_path):
    # stop codon split by an intron: CDS ends 2 bases before the end of exon 1, last base in exon 2
    gff = ("##gff-version 3\n"
           "c\t.\tmRNA\t1\t30\t.\t+\t.\tID=m\n"
           "c\t.\tCDS\t1\t10\t.\t+\t0\tParent=m\n"
           "c\t.\tCDS\t21\t22\t.\t+\t2\tParent=m\n")
    ann = F.read_annotation(write(tmp_path, "s.gff3", gff))
    gtf = F.to_gtf(ann)
    stops = [ln.split("\t")[3:5] for ln in gtf.splitlines() if "\tstop_codon\t" in ln]
    assert stops == [["10", "10"], ["21", "22"]]


def test_bed_and_genepred_are_zero_based(tmp_path):
    bed = F.read_annotation(write(tmp_path, "a.bed", "toy\t2\t31\tt1\t0\t+\t2\t31\t0\t2\t7,8,\t0,21,\n"))
    t = bed.transcripts[0]
    assert [(s.start, s.end) for s in t.exons] == [(3, 9), (24, 31)] and t.cds_length == 15
    gp = F.read_annotation(write(tmp_path, "a.txt", "ONE\tt1\ttoy\t+\t2\t31\t2\t31\t2\t2,23,\t9,31,\n"))
    assert [(s.start, s.end) for s in gp.transcripts[0].cds] == [(3, 9), (24, 31)]
    assert gp.transcripts[0].gene_name == "ONE"


def test_gff3_dangling_parent_is_an_issue(tmp_path):
    ann = F.read_annotation(write(tmp_path, "d.gff3", "##gff-version 3\nc\t.\texon\t1\t5\t.\t+\t.\tParent=nope\n"))
    assert any(i[1] == "parent" for i in ann.issues)


def test_genbank_trans_splicing_and_order():
    ann = F.read_annotation(GENBANK / "NC_000932.gb")
    rps12 = {t.id: t for t in ann.transcripts if t.gene_name == "rps12"}
    assert set(rps12) == {"NP_051037.1", "NP_051038.1"} and all(t.trans_spliced for t in rps12.values())
    t = rps12["NP_051038.1"]
    assert [s.strand for s in t.cds] == ["-", "+", "+"]                  # exon 1 on the other strand
    df = check_all(ann.transcripts, Genome(ann.seqs), 11)
    assert (df.set_index("transcript_id").loc[list(rps12), "reference"] == "identical").all()


def test_rename_drops_unmapped(toy):
    ann, _ = toy
    out = F.rename(ann, {"other": "x"})
    assert not out.transcripts and any(i[1] == "renamed_away" for i in out.issues)
