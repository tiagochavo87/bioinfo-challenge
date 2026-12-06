import gzip

from orthologfinder.io import default_name, parse_fasta_header, read_proteome, write_fasta

from of_helpers import data_dir  # noqa: F401  (fixture)


def test_header_formats():
    h = parse_fasta_header("gi|84626162|gb|AAC71217.2| DNA polymerase III, beta subunit [Mycoplasma genitalium G37]")
    assert h == {"id": "AAC71217.2", "gene": "", "product": "DNA polymerase III, beta subunit"}
    h = parse_fasta_header("sp|P0A7G6|RECA_ECOLI Protein RecA OS=Escherichia coli (strain K12) OX=83333 GN=recA PE=1 SV=2")
    assert h == {"id": "P0A7G6", "gene": "recA", "product": "Protein RecA"}
    h = parse_fasta_header("lcl|NC_000932.1_prot_NP_051039.1_2 [gene=psbA] [locus_tag=ArthCp002] "
                           "[protein=photosystem II protein D1] [protein_id=NP_051039.1]")
    assert h["gene"] == "psbA" and h["product"] == "photosystem II protein D1"
    assert parse_fasta_header("prot1")["id"] == "prot1"
    assert parse_fasta_header("a|b")["id"] == "a_b"


def test_default_name():
    assert default_name("x/M_genitalium.faa.gz") == "M_genitalium"
    assert default_name("A_thaliana.gb") == "A_thaliana"


def test_genbank_chloroplast(data_dir):
    p = read_proteome(data_dir / "chloroplast" / "A_thaliana.gb")
    assert p.source_format == "genbank" and len(p) == 85
    assert p.table.loc["NP_051039.1", "gene"] == "psbA"
    assert p.table["start"].notna().all()
    t = read_proteome(data_dir / "chloroplast" / "N_tabacum.gb")
    assert len(t) == 98
    # the two copies of ndhB in the inverted repeat are two proteins
    assert (t.table["gene"] == "ndhB").sum() == 2


def test_fasta_gz_and_duplicate_ids(tmp_path, data_dir):
    p = read_proteome(data_dir / "mycoplasma" / "M_genitalium.faa.gz")
    assert len(p) == 476 and p.name == "M_genitalium"
    f = tmp_path / "dup.faa.gz"
    with gzip.open(f, "wt", encoding="utf-8") as fh:
        fh.write(">x desc\nMKV*\n>x other\nMKL\n>empty\n\n")
    d = read_proteome(f)
    assert d.ids == ["x", "x_2"]
    assert d.table.loc["x", "seq"] == "MKV"


def test_write_fasta_internal_ids(tmp_path, data_dir):
    p = read_proteome(data_dir / "chloroplast" / "A_thaliana.gb")
    m = write_fasta(p, tmp_path / "a.faa")
    assert len(m) == 85 and m["p000001"] == p.ids[0]
    text = (tmp_path / "a.faa").read_text(encoding="utf-8")
    assert text.startswith(">p000001\n") and max(len(x) for x in text.splitlines()) <= 60
