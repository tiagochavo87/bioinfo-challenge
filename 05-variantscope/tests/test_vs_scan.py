import math

import pytest

from variantscope.io import parse_region, read_panel
from variantscope.popgen import summary_counts
from variantscope.scan import Filters, parse_types, scan

from vs_helpers import write_panel, write_vcf


@pytest.fixture
def toy(tmp_path):
    return str(write_vcf(tmp_path))


def test_counts_by_hand(toy):
    r = scan(toy)
    assert r.funnel == {"records read": 8, "no ALT allele in the selected samples": 1, "kept": 7}
    s = summary_counts(r.alleles, r.sites)
    assert (s["records"], s["alleles"], s["snv_sites"], s["indel_sites"]) == (7, 8, 4, 2)
    assert (s["ts"], s["tv"], s["multiallelic_sites"], s["multiallelic_snv_sites"], s["sv_alleles"]) == (2, 3, 1, 1, 1)
    a = r.alleles.set_index(["pos", "alt"])
    assert a.loc[(10, "G"), ["AC", "AN"]].tolist() == [3, 8]
    assert a.loc[(30, "T"), ["AC", "AN"]].tolist() == [2, 6]
    assert a.loc[(30, "C"), "AC"] == 2
    assert a.loc[(80, "T"), ["AC", "AN"]].tolist() == [2, 3]          # haploid calls carry one allele
    assert a.loc[(40, "A"), "indel_len"] == -1 and a.loc[(50, "CGG"), "type"] == "INS"
    assert r.sites.set_index("pos").loc[30, "missing_frac"] == 0.25


def test_per_sample_counters(toy):
    ss = scan(toy).sample_stats.set_index("sample")
    assert ss.loc["S1", ["het", "hom_ref", "hom_alt", "missing"]].tolist() == [4, 2, 1, 0]
    assert ss.loc["S3", ["het", "hom_ref", "hom_alt", "missing"]].tolist() == [2, 4, 0, 1]
    assert ss.loc["S4", ["het", "hom_ref", "hom_alt", "missing"]].tolist() == [0, 4, 2, 1]
    assert ss["snv_ts"].tolist() == [2, 1, 0, 1]
    assert ss["snv_tv"].tolist() == [1, 1, 3, 1]
    assert ss["indel"].tolist() == [1, 1, 0, 0]
    assert ss["singleton"].tolist() == [2, 1, 0, 0]


@pytest.mark.parametrize("filters, dropped, kept", [
    (Filters(pass_only=True), {"FILTER not PASS": 1}, 6),
    (Filters(min_qual=60), {"QUAL below threshold": 2}, 5),
    (Filters(types=parse_types("snv")), {"type not selected": 4}, 4),
    (Filters(max_missing=0.2), {"too many missing genotypes": 2}, 5),
    (Filters(min_af=0.5), {"allele frequency outside range": 6}, 1),
    (Filters(biallelic_only=True), {"multiallelic": 1}, 6),
    (Filters(region=parse_region("chr1:15-45")), {}, 3),
    (Filters(region=parse_region("1:15-45")), {}, 3),
    (Filters(keep_monomorphic=True), {}, 8),
])
def test_filters(toy, filters, dropped, kept):
    f = scan(toy, filters).funnel
    for k, v in dropped.items():
        assert f[k] == v
    assert f["kept"] == kept


def test_bad_type():
    with pytest.raises(ValueError):
        parse_types("snv,banana")


def test_groups_and_sample_subset(tmp_path, toy):
    panel = read_panel(write_panel(tmp_path))
    r = scan(toy, panel=panel)
    assert r.groups == ["A", "B"]
    a = r.alleles.set_index(["pos", "alt"])
    assert a.loc[(10, "G"), ["AF_A", "AF_B"]].tolist() == [0.75, 0.0]
    assert a.loc[(20, "A"), ["AC_A", "AC_B", "AN_B"]].tolist() == [0, 3, 4]
    sub = scan(toy, samples=["S3", "S4"])
    assert sorted(sub.sites["pos"]) == [20, 30, 80]
    assert sub.alleles.set_index(["pos", "alt"]).loc[(30, "T"), "AC"] == 1
    only_b = scan(toy, panel=panel, groups_keep=["PB"])
    assert only_b.samples == ["S3", "S4"]
    with pytest.raises(ValueError):
        scan(toy, samples=["nobody"])


def test_sites_only_counts_from_info(tmp_path):
    rec = ["chr1\t5\t.\tA\tG\t50\tPASS\tAC=3;AN=10;AC_X=3;AN_X=4;AC_Y=0;AN_Y=6",
           "chr1\t9\t.\tC\tT,A\t50\tPASS\tAC=1,2;AN=10;AC_X=0,2;AN_X=4;AC_Y=1,0;AN_Y=6",
           "chr1\t12\t.\tG\tA\t50\tPASS\tAC=0;AN=10;AC_X=0;AN_X=4;AC_Y=0;AN_Y=6"]
    p = tmp_path / "sites.vcf"
    p.write_text("##fileformat=VCFv4.2\n"
                 + "".join(f'##INFO=<ID={k},Number=A,Type=Integer,Description="x">\n'
                           for k in ("AC", "AN", "AC_X", "AN_X", "AC_Y", "AN_Y"))
                 + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "\n".join(rec) + "\n", encoding="utf-8")
    r = scan(str(p))
    assert r.info_counts and r.groups == ["X", "Y"] and not r.has_genotypes
    a = r.alleles.set_index(["pos", "alt"])
    assert a.loc[(5, "G"), ["AC", "AN", "AF_X", "AF_Y"]].tolist() == [3, 10, 0.75, 0.0]
    assert a.loc[(9, "A"), ["AC", "AC_X"]].tolist() == [2, 2]
    assert r.funnel["no ALT allele in the selected samples"] == 1


def test_somatic_vaf(tmp_path):
    p = tmp_path / "somatic.vcf"
    p.write_text("##fileformat=VCFv4.2\n"
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
                 '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="allelic depths">\n'
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tNORMAL\n"
                 "chr17\t7675088\t.\tC\tT\t.\tPASS\t.\tGT:AD\t0/1:30,10\t0/0:40,0\n"
                 "chr17\t7676000\t.\tG\tGA\t.\tPASS\t.\tGT:AD\t0/1:5,15\t0/0:.\n", encoding="utf-8")
    r = scan(str(p))
    assert r.vaf_samples == ["TUMOR", "NORMAL"]
    a = r.alleles.set_index("pos")
    assert a.loc[7675088, "VAF:TUMOR"] == 0.25 and a.loc[7675088, "VAF:NORMAL"] == 0.0
    assert a.loc[7676000, "VAF:TUMOR"] == 0.75 and math.isnan(a.loc[7676000, "VAF:NORMAL"])
