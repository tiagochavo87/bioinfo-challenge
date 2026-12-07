import pandas as pd

from biodataforge.contigs import Resolver
from biodataforge.seqs import Genome
from biodataforge import variants as V
from bdf_helpers import write

REF = "GGGCACACACAGTTT"   # CA repeat at 4-11


def _vcf(tmp_path, body, header=""):
    meta = ("##fileformat=VCFv4.2\n##INFO=<ID=AC,Number=A,Type=Integer,Description=\"x\">\n"
            "##INFO=<ID=AD,Number=R,Type=Integer,Description=\"x\">\n##INFO=<ID=DP,Number=1,Type=Integer,"
            "Description=\"x\">\n##contig=<ID=c,length=15>\n" + header)
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
    return V.read_vcf(write(tmp_path, "v.vcf", meta + cols + body))


def test_left_align_and_trim():
    g = Genome({"c": REF})
    assert V.normalize_alleles("c", 9, ["ACA", "A"], g) == (3, ["GCA", "G"])      # deletion of CA, leftmost
    assert V.normalize_alleles("c", 11, ["A", "ACA"], g) == (3, ["G", "GCA"])     # insertion shifted left
    assert V.normalize_alleles("c", 4, ["CAC", "CTC"], g) == (5, ["A", "T"])      # MNV trimmed to SNV


def test_split_multiallelic_with_info_and_genotypes(tmp_path):
    v = _vcf(tmp_path, "c\t4\t.\tC\tT,G\t50\tPASS\tAC=3,1;AD=10,3,1;DP=14\tGT\t0/1\t1/2\n")
    recs, n = V.split(v)
    assert n == 1 and [r.alts for r in recs] == [["T"], ["G"]]
    assert recs[0].info == "AC=3;AD=10,3;DP=14" and recs[1].info == "AC=1;AD=10,1;DP=14"
    assert recs[0].rest == "GT\t0/1\t1/0" and recs[1].rest == "GT\t0/0\t0/1"


def test_normalize_counts_and_ref_mismatch(tmp_path):
    v = _vcf(tmp_path, "c\t9\t.\tACA\tA\t.\tPASS\t.\tGT\t0/1\t0/0\nc\t12\t.\tT\tG\t.\tPASS\t.\tGT\t0/1\t0/0\n")
    g = Genome({"c": REF})
    recs, st = V.normalize(v, g, Resolver(g.names))
    assert st["left_shifted"] == 1 and st["skipped_ref_mismatch"] == 1
    assert (recs[0].pos, recs[0].ref) == (3, "GCA") and "mismatch" in recs[1].note


def test_ref_concordance_and_checks(tmp_path):
    v = _vcf(tmp_path, "c\t4\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t0/0\nc\t3\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\t0/0\n"
                       "c\t3\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\t0/0\n")
    right, wrong = Genome({"c": REF}), Genome({"c": "T" * 15})
    df = V.ref_concordance(v, {"right": (right, Resolver(["c"])), "wrong": (wrong, Resolver(["c"]))})
    assert list(df.match_percent) == [100.0, 0.0] and df.verdict[0] == "same build"
    codes = {i[1] for i in V.check_records(v)}
    assert {"unsorted", "duplicate"} <= codes


def test_tidy_one_row_per_allele(tmp_path):
    v = _vcf(tmp_path, "c\t4\trs1\tC\tT,CA\t50\tPASS\tAC=3,1;AD=10,3,1;DP=14\tGT\t0/1\t1/2\n")
    df = V.tidy(v, v.records)
    assert list(df.alt) == ["T", "CA"] and list(df.type) == ["SNV", "insertion"]
    assert list(df.AC) == [3, 1] and list(df.AD) == [3, 1] and list(df.DP) == [14, 14]
    assert isinstance(df, pd.DataFrame)


def test_write_vcf_sorted_with_contigs(tmp_path):
    v = _vcf(tmp_path, "c\t9\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0\nc\t4\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t0/0\n")
    p = V.write_vcf(v, v.records, tmp_path / "o.vcf.gz", contigs={"c": 15}, command="x")
    back = V.read_vcf(p)
    assert [r.pos for r in back.records] == [4, 9] and back.contig_header == {"c": 15}
