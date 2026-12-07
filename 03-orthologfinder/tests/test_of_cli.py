import json

import pandas as pd
import pytest

from orthologfinder.cli import main

from of_helpers import data_dir  # noqa: F401  (fixture)


def test_rbh_chloroplast_from_recorded_hits(tmp_path, data_dir, capsys):
    out = tmp_path / "cp"
    code = main(["rbh", str(data_dir / "chloroplast" / "A_thaliana.gb"), str(data_dir / "chloroplast" / "N_tabacum.gb"),
                 "--hits-dir", str(data_dir / "hits"), "-o", str(out)])
    assert code == 0
    s = json.loads((out / "orthologfinder_report.json").read_text(encoding="utf-8"))["summary"]
    assert s["rbh_pairs"] == 97 and s["rbh_tied"] == 24
    assert s["status"]["A_thaliana"] == {"RBH": 85, "best hit not reciprocal": 0, "no hit": 0}
    assert s["validation"]["precision"] == 1.0 and s["validation"]["recall"] == 1.0
    o = pd.read_csv(out / "orthologs.tsv", sep="\t")
    psba = o[o["gene_a"] == "psbA"].iloc[0]
    assert psba["gene_b"] == "psbA" and psba["pident"] > 99
    for f in ["orthologfinder_report.html", "orthologfinder_report.md", "protein_status.tsv", "identity_sweep.tsv",
              "validation.tsv", "nonreciprocal.tsv", "plots/gene_order.png", "plots/status.png"]:
        assert (out / f).exists(), f
    assert "97 RBH pairs" in capsys.readouterr().out


def test_rbh_explicit_hits_and_filters(tmp_path, data_dir):
    h = data_dir / "hits"
    out = tmp_path / "strict"
    code = main(["rbh", str(data_dir / "mycoplasma" / "M_genitalium.faa.gz"),
                 str(data_dir / "mycoplasma" / "M_gallisepticum.faa.gz"),
                 "--hits-ab", str(h / "M_genitalium__vs__M_gallisepticum.tsv.gz"),
                 "--hits-ba", str(h / "M_gallisepticum__vs__M_genitalium.tsv.gz"),
                 "--min-identity", "40", "--min-coverage", "0.7", "--truth", "none", "--no-plots", "-o", str(out)])
    assert code == 0
    s = json.loads((out / "orthologfinder_report.json").read_text(encoding="utf-8"))["summary"]
    assert s["validation"] is None and not (out / "plots").exists()
    o = pd.read_csv(out / "orthologs.tsv", sep="\t")
    assert (o["pident"] >= 40).all() and (o[["cov_a", "cov_b"]] >= 0.7).all().all()
    assert 0 < s["rbh_pairs"] < 372


def test_hits_in_wrong_order_are_rejected(tmp_path, data_dir, capsys):
    h = data_dir / "hits"
    code = main(["rbh", str(data_dir / "mycoplasma" / "M_genitalium.faa.gz"),
                 str(data_dir / "mycoplasma" / "M_gallisepticum.faa.gz"),
                 "--hits-ab", str(h / "M_gallisepticum__vs__M_genitalium.tsv.gz"),
                 "--hits-ba", str(h / "M_genitalium__vs__M_gallisepticum.tsv.gz"), "-o", str(tmp_path / "x")])
    assert code == 1 and "in that order" in capsys.readouterr().err
    assert main(["rbh", "a.faa", "b.faa", "-o", str(tmp_path / "y")]) == 1


def test_groups_mycoplasma(tmp_path, data_dir):
    out = tmp_path / "g"
    code = main(["groups", str(data_dir / "mycoplasma" / "*.faa.gz"), "--hits-dir", str(data_dir / "hits"),
                 "-o", str(out)])
    assert code == 0
    s = json.loads((out / "orthologfinder_groups.json").read_text(encoding="utf-8"))["summary"]
    g = s["groups"]
    assert g["core_all_proteomes"] == 261 and g["core_single_copy"] == 254
    assert sum(s["proteomes"].values()) == 820 + 763 + 476 + 674
    pm = pd.read_csv(out / "presence_absence.tsv", sep="\t", index_col=0)
    assert pm.to_numpy().sum() == sum(s["proteomes"].values())
    core = pd.read_csv(out / "core_single_copy.tsv", sep="\t")
    assert len(core) == 254 and (core["n_proteomes"] == 4).all()
    assert (out / "plots" / "occupancy.png").exists()


def test_check_and_version(capsys):
    assert main(["check"]) == 0
    assert "docker" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        main(["--version"])


def test_command_is_recorded_quoted(tmp_path, data_dir):
    import shlex
    out = tmp_path / "out dir (1)"
    argv = ["rbh", str(data_dir / "chloroplast" / "A_thaliana.gb"), str(data_dir / "chloroplast" / "N_tabacum.gb"),
            "--hits-dir", str(data_dir / "hits"), "-o", str(out)]
    assert main(argv) == 0
    cmd = json.loads((out / "orthologfinder_report.json").read_text(encoding="utf-8"))["meta"]["command"]
    assert shlex.split(cmd) == ["orthologfinder", *argv]
