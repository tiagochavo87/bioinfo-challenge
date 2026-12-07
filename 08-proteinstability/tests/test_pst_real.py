"""The committed data sets and the headline results of the README."""
import numpy as np
import pandas as pd
import pytest

from proteinstability import analysis as A
from proteinstability.core import Proteome
from proteinstability.seqio import read_fasta, read_table, records_from_table
from pst_helpers import DATA, PROTEOMES

META = pd.read_csv(DATA / "organisms.tsv", sep="\t")


def _table(key):
    r = read_fasta(PROTEOMES / f"{key}.fasta.gz")
    return Proteome(r.seqs).table(r.ids, r.names)


def test_all_sixteen_proteomes_present():
    assert len(META) == 16
    for _, m in META.iterrows():
        assert len(read_fasta(PROTEOMES / f"{m.key}.fasta.gz")) == m.proteins


def test_human_pi_is_bimodal_and_most_proteins_unstable():
    s = A.summarize(_table("human"))
    assert s["proteins"] == 20611
    assert s["acidic_mode"] < 6.5 and s["basic_mode"] > 8.5
    assert s["unstable_fraction"] > 0.7


def test_halophile_proteome_is_acidic():
    assert A.summarize(_table("hsal"))["median_pi"] < 5


@pytest.fixture(scope="module")
def per():
    tables = {k: _table(k) for k in META.key}
    return A.per_proteome(tables, META), tables


def test_thermal_signatures_rise_with_growth_temperature(per):
    p, tables = per
    cor = A.trait_correlations(p, "ogt_c").set_index("column")
    for c in ("ivywrel", "cvp_bias", "charged", "aliphatic"):
        assert cor.loc[c, "spearman_rho"] > 0.65 and cor.loc[c, "p"] < 0.01
    fam = A.family_summary(A.shared_families(tables, META.set_index("key").ogt_c, 8)).set_index("column")
    assert fam.loc["ivywrel", "families_rising"] / fam.loc["ivywrel", "families"] > 0.95
    assert abs(fam.loc["instability", "median_rho"]) < 0.15


def test_meltome_table():
    rows = read_table(DATA / "meltome_tm.tsv.gz")
    assert len(rows) == 15761
    df = pd.DataFrame(rows)
    assert df.organism.value_counts().to_dict() == {"human": 10093, "ecoli": 2890, "yeast": 1595, "bsub": 1183}
    h = df[df.organism == "human"]
    rec = records_from_table(h.to_dict("records"))
    ii = Proteome(rec.seqs).instability_index()
    tm = h.tm.astype(float).to_numpy()
    assert np.median(tm[ii < 40]) - np.median(tm[ii >= 40]) > 2
