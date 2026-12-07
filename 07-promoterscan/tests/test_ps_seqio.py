import gzip

import numpy as np
import pandas as pd

from promoterscan.seqio import encode, parse_tss_offset, read_sequences, revcomp_codes, write_fasta, write_tsv, Record
from ps_helpers import write


def test_encode_and_mask():
    assert encode("ACGTNacgt").tolist() == [0, 1, 2, 3, 4, 0, 1, 2, 3]
    assert encode("ACgtN", mask_lower=True).tolist() == [0, 1, 4, 4, 4]
    assert encode("RYKM-").tolist() == [4] * 5


def test_revcomp_codes():
    assert revcomp_codes(encode("AACGTN")).tolist() == encode("NACGTT").tolist()


def test_read_fasta_plain_gzip_and_case(tmp_path):
    p = write(tmp_path, "a.fa", ">s1 tss=10 x\nACGTacgt\nNN\n>s2\nCCCC\n")
    recs = read_sequences(p)
    assert [r.id for r in recs] == ["s1", "s2"]
    assert recs[0].seq == "ACGTacgtNN"            # soft-masking is kept
    assert parse_tss_offset(recs[0].description) == 10
    gz = tmp_path / "a.fa.gz"
    write_fasta(recs, gz)
    assert [r.seq.upper() for r in read_sequences(gz)] == ["ACGTACGTNN", "CCCC"]


def test_read_genbank(tmp_path):
    gb = """LOCUS       TEST                      12 bp    DNA     linear   UNK 01-JAN-2000
DEFINITION  test.
ACCESSION   TEST
VERSION     TEST.1
FEATURES             Location/Qualifiers
ORIGIN
        1 acgtacgtcg cg
//
"""
    recs = read_sequences(write(tmp_path, "t.gb", gb))
    assert recs[0].seq == "ACGTACGTCGCG"


def test_tsv_has_unix_line_endings(tmp_path):
    p = write_tsv(pd.DataFrame({"a": [1, 2], "b": ["x", "y"]}), tmp_path / "t.tsv")
    raw = p.read_bytes()
    assert b"\r\n" not in raw and raw.count(b"\n") == 3
    g = write_tsv(pd.DataFrame({"a": [1]}), tmp_path / "t.tsv.gz")
    assert b"\r" not in gzip.open(g).read()


def test_write_fasta_unix(tmp_path):
    p = tmp_path / "o.fa"
    write_fasta([Record("x", "A" * 130, "d")], p)
    assert b"\r" not in p.read_bytes()
    assert np.all([len(ln) <= 60 for ln in p.read_text(encoding="utf-8").splitlines()[1:]])
