import pandas as pd

from biodataforge.features import Segment, Transcript
from biodataforge.regions import GeneIndex
from biodataforge.tables import guess_gene, read_raw, tidy_table
from bdf_helpers import write


def test_tidy_table(tmp_path):
    text = ("Gene Symbol,Fold Change,Sex,Sex,empty\n"
            " TP53 ,\"1,5\",male,M,\n"
            "1-Mar,2.0,Male,M,\n"
            "SEP-02,NA,female,F,\n"
            "BRCA1,<0.001,FEMALE,F,\n")
    raw, delim, _ = read_raw(write(tmp_path, "t.csv", text))
    assert delim == ","
    df, issues, cols = tidy_table(raw)
    codes = {i[1] for i in issues}
    assert {"whitespace", "na_spellings", "empty_columns", "duplicate_column", "date_genes", "case_variants",
            "censored"} <= codes
    assert list(df.columns) == ["gene_symbol", "fold_change", "sex", "sex_2"]
    assert df.gene_symbol[0] == "TP53" and df.fold_change[2] == ""


def test_guess_gene():
    assert "MARCHF1" in guess_gene("1-Mar") and "MTARC1" in guess_gene("1-Mar")
    assert "SEPTIN2" in guess_gene("Sep-02") and guess_gene("TP53") == ""


def test_decimal_comma_is_fixed(tmp_path):
    raw, _, _ = read_raw(write(tmp_path, "d.tsv", "x\tv\na\t1,5\nb\t2\nc\t3.25\n"))
    df, issues, _ = tidy_table(raw)
    assert list(df.v) == ["1.5", "2", "3.25"] and any(i[1] == "decimal_comma" for i in issues)


def test_regions_by_strand():
    plus = Transcript("p", "c", "+", gene_name="P", exons=[Segment("c", 100, 200, "+"), Segment("c", 300, 400, "+")],
                      cds=[Segment("c", 150, 200, "+"), Segment("c", 300, 350, "+")])
    minus = Transcript("m", "c", "-", gene_name="M", exons=[Segment("c", 5000, 6000, "-")])
    gi = GeneIndex([plus, minus], flank=1000)
    assert gi.classify("c", 160)[:2] == ("CDS", "P")
    assert gi.classify("c", 120)[0] == "UTR" and gi.classify("c", 250)[0] == "intron"
    assert gi.classify("c", 50)[0] == "upstream" and gi.classify("c", 900)[0] == "downstream"
    assert gi.classify("c", 6500)[:2] == ("upstream", "M")            # minus strand: upstream is to the right
    assert gi.classify("c", 5500)[0] == "exon (non-coding)" and gi.classify("x", 1)[0] == "intergenic"
    assert isinstance(pd.DataFrame(), pd.DataFrame)
