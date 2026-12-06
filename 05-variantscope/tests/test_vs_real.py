"""Real 1000 Genomes data committed in data/: counts frozen from `bcftools stats` (htslib 1.21 via pysam)."""
import gzip

import pandas as pd
import pytest

from variantscope.io import parse_region, read_panel
from variantscope.popgen import summary_counts, tstv_by_filter
from variantscope.remote import fetch_region
from variantscope.scan import Filters, scan

from vs_helpers import NYGC, PANEL, PHASE3, REF38


def test_phase3_matches_bcftools_stats():
    r = scan(str(PHASE3), Filters(keep_monomorphic=True))
    s = summary_counts(r.alleles, r.sites)
    # bcftools: records 1421, SNPs 1379, indels 42, others 0, multiallelic 8 (7 SNP-only), ts 966, tv 420
    assert (s["records"], s["snv_sites"], s["indel_sites"]) == (1421, 1379, 42)
    assert (s["multiallelic_sites"], s["multiallelic_snv_sites"]) == (8, 7)
    assert (s["ts"], s["tv"]) == (966, 420)
    assert len(r.samples) == 2504


def test_phase3_frequencies_match_info_tags():
    r = scan(str(PHASE3), panel=read_panel(PANEL))
    a = r.alleles
    assert (a["AF"] - a["info_AF"]).abs().max() < 1e-6
    for g in ("AFR", "AMR", "EAS", "EUR", "SAS"):
        assert (a[f"AF_{g}"] - a[f"info_{g}_AF"]).abs().max() <= 5e-5      # INFO rounded to 4 digits
    g1 = a[a["id"] == "rs73885319"].iloc[0]                                  # APOL1 G1
    assert g1["AF_AFR"] > 0.2 and g1["AF_EUR"] == 0 and g1["AF_EAS"] == 0


def test_phase3_population_groups():
    r = scan(str(PHASE3), panel=read_panel(PANEL), group_by="population", groups_keep=["YRI", "CEU", "CHB"])
    assert r.groups == ["CEU", "CHB", "YRI"] and len(r.samples) == 99 + 103 + 108


def test_nygc_sites_only_matches_bcftools_and_reference():
    r = scan(str(NYGC), reference=str(REF38))
    s = summary_counts(r.alleles, r.sites)
    # bcftools: records 2051, SNPs 1815, indels 236, ts 1213, tv 602
    assert (s["records"], s["snv_sites"], s["indel_sites"], s["ts"], s["tv"]) == (2051, 1815, 236, 1213, 602)
    assert r.info_counts and r.groups == ["AFR", "AMR", "EAS", "EUR", "SAS"]
    ctx = r.alleles["context"]
    assert (ctx == "REF_MISMATCH").sum() == 0 and ctx.str.contains(r"\[").sum() == 1815
    t = tstv_by_filter(r.alleles).set_index("filter")
    assert t.loc["PASS", "ts_tv"] > 1.8 > 1.0 > t.drop("PASS")["ts_tv"].max()


def test_pass_only_and_region_via_local_index():
    full = scan(str(NYGC), Filters(pass_only=True))
    assert full.funnel["FILTER not PASS"] > 0
    reg = Filters(region=parse_region("chr22:36265000-36267000"))
    via_index = scan(str(NYGC), reg)                                    # .tbi next to the file is used
    expected = [ln for ln in gzip.open(NYGC, "rt", encoding="utf-8")
                if not ln.startswith("#") and 36265000 <= int(ln.split("\t")[1]) <= 36267000]
    assert via_index.funnel["kept"] == len(expected) > 0


def test_fetch_from_local_tabix(tmp_path):
    out = tmp_path / "slice.vcf.gz"
    st = fetch_region(str(PHASE3), "22:36661000-36663000", out, samples=["NA19238", "HG00096", "NA18525"],
                      keep_info=["AC", "AN", "AFR_AF"], log=lambda s: None)
    lines = [ln for ln in gzip.open(out, "rt", encoding="utf-8")]
    body = [ln for ln in lines if not ln.startswith("#")]
    assert st.records == len(body) > 0 and st.samples == 3
    assert lines[[i for i, ln in enumerate(lines) if ln.startswith("#CHROM")][0]].rstrip().split("\t")[9:] == \
        ["HG00096", "NA18525", "NA19238"]                                    # file order is kept
    assert all(set(kv.split("=")[0] for kv in ln.split("\t")[7].split(";")) <= {"AC", "AN", "AFR_AF"} for ln in body)
    assert not any(ln.startswith("##INFO=<ID=EAS_AF") for ln in lines)
    with pytest.raises(ValueError):
        fetch_region(str(PHASE3), "chr5:1-10", tmp_path / "x.vcf.gz", log=lambda s: None)


def test_whole_table_types():
    r = scan(str(PHASE3))
    assert set(r.alleles["type"]) <= {"SNV", "INS", "DEL"}
    assert isinstance(r.alleles, pd.DataFrame) and r.pca_matrix is not None
