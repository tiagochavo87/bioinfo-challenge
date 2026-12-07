"""Headline results on the committed public data."""
import pandas as pd
import pytest

from biodataforge import features as F
from biodataforge.contigs import compare
from biodataforge.seqs import Genome, scan_fasta
from biodataforge.translate import check_all
from bdf_helpers import CHR22, GENBANK, MT, YEAST


@pytest.fixture(scope="module")
def r64():
    return F.read_annotation(YEAST / "Ensembl_R64-1-1.genes.gtf.gz"), Genome.from_fasta(YEAST / "Ensembl_R64-1-1.fa.gz")


def test_yeast_annotation_fits_its_assembly(r64):
    ann, g = r64
    df = check_all(ann.transcripts, g, 1, mito=3)
    assert len(df) == 6692 and (df.status == "ok").sum() == 6690
    assert set(df[df.status != "ok"].gene_name) == {"FLO8", "CRS5"}
    std = check_all(ann.transcripts, g, 1)          # mitochondrial genes with the standard code
    assert (std[std.seqid == "MT"].status == "internal stop").sum() == 20


def test_yeast_gtf_phase_column(r64):
    ann, _ = r64
    assert sum(t.phase_conflicts > 0 for t in ann.transcripts) == 183


def test_older_annotation_breaks_on_newer_assembly(r64):
    _, g = r64
    ef2 = F.read_annotation(YEAST / "Ensembl_EF2.genes.gtf.gz")
    df = check_all([t for t in ef2.transcripts if t.seqid in g], g, 1, mito=3)
    assert (df.status == "ok").mean() < 0.2
    assert (df[df.seqid == "MT"].status == "ok").all()           # the one chromosome that did not change


def test_chloroplast_rna_editing():
    ann = F.read_annotation(GENBANK / "NC_000932.gb")
    df = check_all(ann.transcripts, Genome(ann.seqs), 11)
    assert len(df) == 85 and (df.reference == "identical").sum() == 84
    nd = df[df.reference == "differs"].iloc[0]
    assert nd.gene_name == "ndhD" and nd.start_codon == "ACG" and nd.status == "no start codon"


def test_human_mitochondrion_names():
    tabs = {p.stem: scan_fasta(p) for p in MT.glob("*.fa")}
    out = compare(tabs)
    assert len(out["sequences"]) == 2
    rcrs = out["sequences"].set_index("length").loc[16569]
    assert rcrs.md5 == "c68f52674c9fb33aef52dcf399755519"   # rCRS, the M5 of MT in GRCh37 and chrM in GRCh38
    n = out["names"]
    assert set(n[(n.source == "UCSC_hg19_chrM")].status) == {"same name, different sequence",
                                                             "name-key match, different sequence"}


def test_build_detection_windows():
    from biodataforge.contigs import Resolver
    from biodataforge.variants import read_vcf, ref_concordance
    v = read_vcf(CHR22 / "phase3_chr22_APOL1_40kb.vcf.gz")
    refs = {lab: Genome.from_fasta(CHR22 / f) for lab, f in
            (("GRCh37", "GRCh37_22_two_windows.fa"), ("GRCh38", "GRCh38_chr22_two_windows.fa"))}
    df = ref_concordance(v, {k: (g, Resolver(g.names, allow_key=True)) for k, g in refs.items()})
    pct = dict(zip(df.reference, df.match_percent))
    assert pct["GRCh37"] == 100 and 15 < pct["GRCh38"] < 30
    assert isinstance(df, pd.DataFrame)
