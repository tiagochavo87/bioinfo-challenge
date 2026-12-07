"""End-to-end runs of both commands on small slices of the shipped data."""
import json

import pandas as pd

from er_helpers import DATA
from evorate.cli import main

GB_A, GB_B = DATA / "chloroplast" / "A_thaliana.gb", DATA / "chloroplast" / "N_tabacum.gb"


def test_pairs_on_four_chloroplast_genes(tmp_path):
    full = pd.read_csv(DATA / "chloroplast" / "A_thaliana__N_tabacum.orthologs.tsv", sep="\t")
    sub = full[full["gene_a"].isin(["psbA", "rbcL", "matK", "ndhB"])]
    pairs = tmp_path / "pairs.tsv"
    sub.to_csv(pairs, sep="\t", index=False)
    out = tmp_path / "o"
    assert main(["pairs", str(GB_A), str(GB_B), "--orthologs", str(pairs), "--bootstrap", "30",
                 "--windows", "matK", "-o", str(out)]) == 0
    g = pd.read_csv(out / "genes.tsv", sep="\t").set_index("gene")
    assert sorted(g.index) == ["matK", "ndhB", "psbA", "rbcL"]     # ndhB: 4 tied IR pairs -> 1 gene
    assert g.loc["psbA", "omega"] < g.loc["rbcL", "omega"] < g.loc["matK", "omega"] < 1
    assert (g["selection"] == "purifying").all()
    rep = json.loads((out / "evorate_report.json").read_text(encoding="utf-8"))
    assert rep["summary"]["pairs"]["duplicate_copies_skipped"] == 3
    assert (out / "plots" / "windows_matK.png").exists() and (out / "alignments").is_dir()
    assert "Reproducibility" in (out / "evorate_report.html").read_text(encoding="utf-8")


def test_pairs_by_gene_name_without_ortholog_table(tmp_path):
    out = tmp_path / "o"
    assert main(["pairs", str(GB_A), str(GB_B), "--methods", "ng86", "--bootstrap", "0", "--no-plots",
                 "-o", str(out)]) == 0
    g = pd.read_csv(out / "genes.tsv", sep="\t")
    assert 75 <= len(g) <= 80 and "ml_omega" not in g


def test_align_on_six_lysins(tmp_path):
    lines = (DATA / "lysin" / "lysin.fasta").read_text(encoding="utf-8").splitlines()
    starts = [i for i, ln in enumerate(lines) if ln.startswith(">")]
    six = tmp_path / "six.fasta"
    six.write_text("\n".join(lines[: starts[6]]) + "\n", encoding="utf-8")
    out = tmp_path / "o"
    assert main(["align", str(six), "--methods", "ng86,ml", "--bootstrap", "0", "--window", "20", "-o",
                 str(out)]) == 0
    s = json.loads((out / "evorate_report.json").read_text(encoding="utf-8"))["summary"]
    assert s["pairs"] == 15 and s["sequences"] == 6
    m = pd.read_csv(out / "omega_matrix.tsv", sep="\t", index_col=0)
    assert m.loc["1_H._rufescens", "4_H._kamtschatkana"] > 1         # abalone lysin: ω > 1 between close species
    for f in ("pairs.tsv", "windows.tsv", "sites.tsv", "plots/windows.png", "plots/omega_heatmap.png"):
        assert (out / f).exists(), f


def test_bad_method_and_missing_file(tmp_path, capsys):
    assert main(["align", str(DATA / "lysin" / "lysin.fasta"), "--methods", "yn00", "-o", str(tmp_path)]) == 1
    assert main(["align", str(tmp_path / "nope.fasta"), "-o", str(tmp_path)]) == 1
    assert "error" in capsys.readouterr().err


def test_command_is_recorded_quoted(tmp_path):
    import shlex
    out = tmp_path / "out dir (1)"
    argv = ["pairs", str(GB_A), str(GB_B), "--methods", "ng86", "--bootstrap", "0", "--no-plots",
            "--name-a", "A. thaliana (Col-0)", "-o", str(out)]
    assert main(argv) == 0
    cmd = json.loads((out / "evorate_report.json").read_text(encoding="utf-8"))["meta"]["command"]
    assert shlex.split(cmd) == ["evorate", *argv]
