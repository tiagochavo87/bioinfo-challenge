import gzip
import io

import pytest

from variantscope.io import (BgzfWriter, open_text, parse_region, read_fasta_region, read_header, read_panel,
                             same_contig)
from variantscope.remote import inflate_blocks

from vs_helpers import HEADER, PANEL, write_vcf


def test_header_parsing_keeps_quoted_commas():
    h = read_header(io.StringIO(HEADER))
    assert h.samples == ["S1", "S2", "S3", "S4"]
    assert h.filters["LowQual"]["Description"] == "Low quality, with a comma, inside quotes"
    assert set(h.format) == {"GT", "DP"} and h.contigs["chr1"]["length"] == "1000"
    assert h.text().endswith("S4\n")


def test_header_errors():
    with pytest.raises(ValueError):
        read_header(io.StringIO("chr1\t1\t.\tA\tG\n"))
    with pytest.raises(ValueError):
        read_header(io.StringIO(""))


def test_regions_and_contig_names():
    assert parse_region("22:16,050,000-16,100,000") == ("22", 16050000, 16100000)
    assert parse_region("chr22")[0] == "chr22" and parse_region(None) is None
    with pytest.raises(ValueError):
        parse_region("22:200-100")
    assert same_contig("chr22", "22") and not same_contig("chr2", "22")


def test_panel_formats(tmp_path):
    p = read_panel(PANEL)
    assert len(p) == 2504 and p["HG00096"] == {"population": "GBR", "superpopulation": "EUR"}
    two = tmp_path / "two.tsv"
    two.write_text("T1\tcase\nT2\tcontrol\n", encoding="utf-8")
    assert read_panel(two)["T2"]["population"] == "control"


def test_bgzf_round_trip(tmp_path):
    text = "".join(f"line {i}\n" for i in range(30000))
    p = tmp_path / "x.gz"
    with BgzfWriter(p) as w:
        w.write(text)
    assert gzip.decompress(p.read_bytes()).decode() == text
    blocks = inflate_blocks(p.read_bytes())
    assert len(blocks) > 2 and blocks[-1][1] == b""          # EOF marker block
    with open_text(p) as fh:
        assert fh.readline() == "line 0\n"


def test_open_text_plain(tmp_path):
    with open_text(write_vcf(tmp_path)) as fh:
        assert fh.readline().startswith("##fileformat")


def test_fasta_slice_with_coordinates_in_header(tmp_path):
    fa = tmp_path / "s.fa"
    fa.write_text(">chr9:101-112\nACGTAC\nGTTTTA\n", encoding="utf-8")
    first, seq = read_fasta_region(fa, "9", 1, 10**9)
    assert first == 101 and seq == "ACGTACGTTTTA"
    first, seq = read_fasta_region(fa, "chr9", 105, 108)
    assert first == 105 and seq == "ACGT"
