import json

import pandas as pd

from biodataforge.cli import main
from bdf_helpers import CHR22, GENBANK, MT, TOY, TOY_GTF, fasta, write


def test_inspect(tmp_path, capsys):
    files = [str(CHR22 / "phase3_chr22_APOL1_40kb.vcf.gz"), str(GENBANK / "NC_005816.gb"),
             str(write(tmp_path, "toy.gtf", TOY_GTF))]
    assert main(["inspect", *files, "--fasta", f"toy={fasta(tmp_path, 'toy.fa', {'toy': TOY})}",
                 "-o", str(tmp_path / "i")]) == 0
    files_tsv = pd.read_csv(tmp_path / "i" / "files.tsv", sep="\t")
    assert list(files_tsv.format) == ["vcf", "genbank", "gtf"]
    fit = pd.read_csv(tmp_path / "i" / "contig_fit.tsv", sep="\t").set_index("file")
    assert fit.loc["toy.gtf", "verdict"] == "works as is"
    assert fit.loc["phase3_chr22_APOL1_40kb.vcf.gz", "verdict"] == "contigs missing"
    assert "report:" in capsys.readouterr().out


def test_contigs(tmp_path):
    fas = [f"{p.stem}={p}" for p in sorted(MT.glob("*.fa"))]
    assert main(["contigs", *fas, "--reference", "UCSC_hg38_chrM", "-o", str(tmp_path / "c")]) == 0
    seqs = pd.read_csv(tmp_path / "c" / "sequences.tsv", sep="\t")
    assert len(seqs) == 2 and sorted(seqs.length) == [16569, 16571]
    js = json.loads((tmp_path / "c" / "biodataforge_contigs.json").read_text(encoding="utf-8"))
    assert any(c["status"] == "same name, different sequence" for c in js["conflicts"])
    assert (tmp_path / "c" / "plots" / "contig_grid.png").exists()


def test_annotation_two_assemblies(tmp_path):
    shifted = "A" + TOY[:-1]          # same name, one base inserted at the start
    a = fasta(tmp_path, "a.fa", {"toy": TOY})
    b = fasta(tmp_path, "b.fa", {"toy": shifted})
    gtf = write(tmp_path, "toy.gtf", TOY_GTF)
    assert main(["annotation", str(gtf), "--fasta", f"right={a}", "--fasta", f"shifted={b}",
                 "-o", str(tmp_path / "a")]) == 0
    fit = pd.read_csv(tmp_path / "a" / "assembly_fit.tsv", sep="\t").set_index("fasta")
    assert fit.loc["right", "ok"] == 2 and fit.loc["shifted", "ok"] == 0
    assert ">t1 gene=ONE status=ok" in (tmp_path / "a" / "proteins.faa").read_text(encoding="utf-8")


def test_annotation_genbank_with_reference_proteins(tmp_path):
    assert main(["annotation", str(GENBANK / "NC_005816.gb"), "--proteins", str(GENBANK / "NC_005816.faa"),
                 "-o", str(tmp_path / "g"), "--no-plots"]) == 0
    df = pd.read_csv(tmp_path / "g" / "cds_check.tsv.gz", sep="\t")
    assert len(df) == 10 and (df.status == "ok").all() and (df.reference == "identical").all()


def test_variants_build_detection_and_genes(tmp_path):
    out = tmp_path / "v"
    assert main(["variants", str(CHR22 / "nygc30x_chr22_APOL1_40kb.sites.vcf.gz"),
                 "--fasta", f"GRCh37={CHR22 / 'GRCh37_22_two_windows.fa'}",
                 "--fasta", f"GRCh38={CHR22 / 'GRCh38_chr22_two_windows.fa'}",
                 "--genes", f"GRCh38={CHR22 / 'UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz'}",
                 "--allow-name-match", "-o", str(out)]) == 0
    conc = pd.read_csv(out / "ref_concordance.tsv", sep="\t").set_index("reference")
    assert conc.loc["GRCh38", "match_percent"] == 100 and conc.loc["GRCh37", "match_percent"] < 30
    td = pd.read_csv(out / "nygc30x_chr22_APOL1_40kb.sites.variants.tsv.gz", sep="\t")
    assert len(td) == 2051 and "APOL1" in set(td.gene) and (out / "nygc30x_chr22_APOL1_40kb.sites.norm.vcf.gz").exists()


def test_variants_without_name_proof_refuses_genes(tmp_path, capsys):
    rc = main(["variants", str(CHR22 / "phase3_chr22_APOL1_40kb.vcf.gz"),
               "--fasta", f"GRCh38={CHR22 / 'GRCh38_chr22_two_windows.fa'}",
               "--genes", f"GRCh38={CHR22 / 'Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz'}", "-o", str(tmp_path)])
    assert rc == 2 and "allow-name-match" in capsys.readouterr().err


def test_tidy(tmp_path):
    t = write(tmp_path, "m.tsv", "Gene\tLevel\tGroup\t\n1-Mar\t1,5\tCase\t\nTP53\tNA\tcase\t\n")
    assert main(["tidy", str(t), "-o", str(tmp_path / "t")]) == 0
    tidy = pd.read_csv(tmp_path / "t" / "m.tidy.tsv", sep="\t", keep_default_na=False)
    assert list(tidy.columns) == ["gene", "level", "group"] and str(tidy.level[0]) == "1.5"
    assert (tmp_path / "t" / "date_genes.tsv").exists()


def test_convert_genbank(tmp_path):
    gb = str(GENBANK / "NC_005816.gb")
    for to, name in (("gff3", "x.gff3"), ("gtf", "x.gtf"), ("bed", "x.bed"), ("fasta", "x.fa"),
                     ("proteins", "x.faa"), ("transcripts", "x.tsv")):
        assert main(["convert", gb, "--to", to, "-o", str(tmp_path / name)]) == 0
    assert (tmp_path / "x.gff3").read_text(encoding="utf-8").startswith("##gff-version 3")
    assert (tmp_path / "x.faa").read_text(encoding="utf-8").count(">") == 10


def test_convert_renames_contigs(tmp_path):
    gtf = write(tmp_path, "toy.gtf", TOY_GTF)
    fa = fasta(tmp_path, "chr.fa", {"chrtoy": TOY})
    alias = write(tmp_path, "alias.tsv", "a\tb\ntoy\tchrtoy\n")
    assert main(["convert", str(gtf), "--to", "gtf", "--fasta", str(fa), "--alias", str(alias),
                 "-o", str(tmp_path / "o.gtf")]) == 0
    assert all(ln.startswith("chrtoy\t") for ln in (tmp_path / "o.gtf").read_text(encoding="utf-8").splitlines())


def test_errors_exit_2(tmp_path, capsys):
    assert main(["annotation", str(write(tmp_path, "toy.gtf", TOY_GTF)), "-o", str(tmp_path / "x")]) == 2
    assert "error" in capsys.readouterr().err


def test_command_is_recorded_quoted(tmp_path):
    import shlex
    out = tmp_path / "out dir (1)"
    argv = ["inspect", str(GENBANK / "NC_005816.gb"), "--name", "plasmid pPCP1 (Y. pestis)", "-o", str(out)]
    assert main(argv) == 0
    cmd = json.loads((out / "biodataforge_inspect.json").read_text(encoding="utf-8"))["meta"]["command"]
    assert shlex.split(cmd) == ["biodataforge", *argv]
