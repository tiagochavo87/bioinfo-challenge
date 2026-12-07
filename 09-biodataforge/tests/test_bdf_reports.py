"""Sequence differences, report findings and the embedded validation summary."""
import json
import random

import pandas as pd

from biodataforge import seqdiff
from biodataforge.cli import main
from biodataforge.report import Report, validation_summary
from bdf_helpers import CHR22, MT


def _random(n, seed=1):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_seqdiff_counts_substitutions_and_indels():
    a = _random(6000)
    b = list(a)
    for p in (500, 2500, 4500):              # three substitutions
        b[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[b[p]]
    b = "".join(b)
    b = b[:3000] + "GG" + b[3000:]           # a 2-bp insertion after position 3000
    b = b[:5000] + b[5001:]                  # a 1-bp deletion further on
    r = seqdiff.compare(a, b)
    assert r["substitutions"] == 3
    assert r["indel_events"] == 2
    assert r["net_length_change"] == 1
    assert list(r["runs"].offset) == [0, 2, 1]
    assert r["first_difference"] == 501


def test_seqdiff_identical_and_unrelated():
    a = _random(3000, 2)
    r = seqdiff.compare(a, a)
    assert r["substitutions"] == 0 and r["indel_events"] == 0 and r["aligned_percent_a"] > 99
    u = seqdiff.compare(a, _random(3000, 3))
    assert u["aligned_bp"] == 0


def test_hg19_chrm_against_rcrs():
    from biodataforge.seqs import read_fasta
    a = next(iter(read_fasta(MT / "Broad_b37_MT.fa").values()))
    b = next(iter(read_fasta(MT / "UCSC_hg19_chrM.fa").values()))
    r = seqdiff.compare(a, b)
    assert r["net_length_change"] == 2 and r["indel_events"] == 3 and 30 <= r["substitutions"] <= 40


def test_report_findings_and_validation(tmp_path):
    rep = Report("t", "s")
    rep.findings([("good", "all **fine**"), ("bad", "a `chr1` problem")])
    rep.table(pd.DataFrame({"a": [1, 20000], "verdict": ["same build", "different build or coordinates"]}))
    rep.validation(("variants",))
    html = rep.to_html()
    assert "finding good" in html and "<b>fine</b>" in html and "<code>chr1</code>" in html
    assert "v-good" in html and "v-bad" in html and "20,000" in html
    assert "bcftools norm" in html and "sortable" in html
    rows, versions = validation_summary()
    assert len(rows) >= 10 and "bcftools" in versions


def test_variants_report_genes_by_build(tmp_path):
    out = tmp_path / "v"
    rc = main(["variants", str(CHR22 / "phase3_chr22_APOL1_40kb.vcf.gz"),
               "--fasta", f"GRCh37={CHR22 / 'GRCh37_22_two_windows.fa'}",
               "--fasta", f"GRCh38={CHR22 / 'GRCh38_chr22_two_windows.fa'}",
               "--genes", f"GRCh37={CHR22 / 'Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz'}",
               "--genes", f"GRCh38={CHR22 / 'UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz'}",
               "--allow-name-match", "-o", str(out)])
    assert rc == 0
    b = pd.read_csv(out / "genes_by_build.tsv", sep="\t")
    assert b.set_index("gene_build").genes_hit["GRCh37"].startswith("APOL1 746")
    assert b.set_index("gene_build").genes_hit["GRCh38"].startswith("CACNG2 1,431")
    d = json.loads((out / "biodataforge_variants.json").read_text())
    assert any("CACNG2" in f for f in d["findings"])
    for p in ("build_map", "ref_matrix", "callset_profile", "normalisation"):
        assert (out / "plots" / f"{p}.png").exists()


def test_contigs_differences(tmp_path):
    out = tmp_path / "mt"
    rc = main(["contigs", f"b37={MT / 'Broad_b37_MT.fa'}", f"hg19={MT / 'UCSC_hg19_chrM.fa'}",
               "--allow-name-match", "-o", str(out)])
    assert rc == 0
    d = pd.read_csv(out / "differences.tsv", sep="\t")
    assert len(d) == 1 and d.indel_events[0] == 3
    assert (out / "plots" / "drift.png").exists()
