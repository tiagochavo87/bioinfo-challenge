import gzip

import pytest

from biodataforge.io import sniff, stem
from biodataforge.seqs import Genome, fai_text, md5_digest, read_fasta, refget_digest, scan_fasta
from bdf_helpers import CHR22, GENBANK, TOY, TOY_GTF, YEAST, fasta, write


def test_published_digests():
    # GA4GH VRS documentation example and the refget compliance sequence (S. cerevisiae chromosome I)
    assert refget_digest("ACGT") == "aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"
    assert refget_digest("acgt") == refget_digest("ACGT")
    chr1 = read_fasta(YEAST / "Ensembl_R64-1-1.fa.gz")["I"]
    assert refget_digest(chr1) == "lZyxiD_ByprhOUzrR1o1bq0ezO_1gkrn"
    assert md5_digest(chr1) == "6681ac2f62509cfc220d78751b8dc524"


def test_scan_fasta_and_fai(tmp_path):
    p = write(tmp_path, "a.fa", ">s1 first one\nACGTN\nacgt\n>s2\nGGGG\nCC\n")
    df = scan_fasta(p)
    assert list(df.name) == ["s1", "s2"] and list(df.length) == [9, 6]
    assert df.n_count[0] == 1 and df.lowercase_percent[0] == pytest.approx(100 * 4 / 9, abs=1e-3)
    assert df.description[0] == "first one"
    assert fai_text(df) == "s1\t9\t14\t5\t6\ns2\t6\t29\t4\t5\n"   # what samtools faidx writes


def test_crlf_fai_matches_samtools(tmp_path):
    # samtools faidx 1.19 on this file: the \r is part of each line, so linewidth = bases + 2
    p = tmp_path / "crlf.fa"
    p.write_bytes(b">s1 first one\r\nACGTN\r\nacgt\r\n>s2\r\nGGGG\r\nCC\r\n")
    df = scan_fasta(p)
    assert list(df.length) == [9, 6] and df.n_count[0] == 1
    assert fai_text(df) == "s1\t9\t15\t5\t7\ns2\t6\t33\t4\t6\n"


def test_irregular_lines_are_not_indexable(tmp_path):
    df = scan_fasta(write(tmp_path, "b.fa", ">s\nACG\nACGTA\nAC\n"))
    assert not df.attrs["indexable"]
    with pytest.raises(ValueError):
        fai_text(df)


def test_crlf_and_gzip_give_same_digest(tmp_path):
    a = tmp_path / "a.fa"
    a.write_bytes(b">s\r\nACGT\r\nGG\r\n")
    b = tmp_path / "b.fa.gz"
    with gzip.open(b, "wb") as fh:
        fh.write(b">s\nACGTGG\n")
    assert scan_fasta(a).md5[0] == scan_fasta(b).md5[0] == md5_digest("ACGTGG")
    assert read_fasta(a) == {"s": "ACGTGG"}


def test_genome_windows():
    g = Genome.from_fasta(CHR22 / "GRCh38_chr22_two_windows.fa")
    assert g.names == ["chr22"] and g.is_window("chr22")
    assert g.fetch("chr22", 36239999, 36240003) == "ACTGA"
    assert g.fetch("chr22", 36239990, 36240003) is None          # outside the window
    assert g.fetch("chr22", 36640000, 36640000) is not None       # second window
    with pytest.raises(ValueError):
        Genome({"x": "AC", "x:1-2": "AC"})


def test_sniff_formats(tmp_path):
    assert sniff(fasta(tmp_path, "x.txt", {"a": "ACGT"})) == "fasta"
    assert sniff(write(tmp_path, "r.fq", "@r1\nACGT\n+\nIIII\n")) == "fastq"
    assert sniff(write(tmp_path, "g.txt", TOY_GTF)) == "gtf"
    assert sniff(write(tmp_path, "g3.txt", "##gff-version 3\ntoy\t.\tgene\t1\t9\t.\t+\t.\tID=g\n")) == "gff3"
    assert sniff(write(tmp_path, "b.txt", "chr1\t0\t10\tx\n")) == "bed"
    assert sniff(CHR22 / "Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz") == "genepred"
    assert sniff(CHR22 / "phase3_chr22_APOL1_40kb.vcf.gz") == "vcf"
    assert sniff(GENBANK / "NC_005816.gb") == "genbank"
    assert sniff(write(tmp_path, "t.csv", "a,b\n1,2\n")) == "table"
    assert sniff(write(tmp_path, "e.txt", "\n")) == "empty"
    assert stem("x/genes.gtf.gz") == "genes" and stem("a.vcf.gz") == "a"
    assert TOY
