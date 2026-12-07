import json
import os
import subprocess
import sys

import pytest

from phylocompare.cli import main


def test_compare_ml_vs_beast_is_identical(data_dir, tmp_path, capsys):
    rc = main(["compare", str(data_dir / "pythonidae_ml.nex"), str(data_dir / "pythonidae_beast_mcc.nex"),
               "-o", str(tmp_path), "--no-plots"])
    assert rc == 0
    rep = json.loads((tmp_path / "phylocompare_report.json").read_text(encoding="utf-8"))
    assert rep["distance"]["rf"] == 0 and rep["distance"]["max_rf"] == 60
    assert "RF = 0 / 60" in capsys.readouterr().out


def test_compare_writes_all_outputs(data_dir, tmp_path):
    rc = main(["compare", str(data_dir / "pythonidae_ml.nex"), str(data_dir / "gene_trees" / "CYTB_nj.nwk"),
               "-o", str(tmp_path), "--outgroup", "Candoia_aspera"])
    assert rc == 0
    for name in ["phylocompare_report.html", "phylocompare_report.md", "phylocompare_report.json", "splits.tsv",
                 "plots/tanglegram.png"]:
        assert (tmp_path / name).stat().st_size > 0
    rep = json.loads((tmp_path / "phylocompare_report.json").read_text(encoding="utf-8"))
    assert rep["distance"]["rf"] == 22
    assert rep["n_conflicting"] + rep["n_unresolved"] == 22


def test_matrix_on_mcmc_runs(data_dir, tmp_path):
    runs = sorted(str(p) for p in (data_dir / "mrbayes").glob("run*.t.gz"))
    rc = main(["matrix", *runs, "--burnin", "0.25", "--thin", "4", "-o", str(tmp_path)])
    assert rc == 0
    rep = json.loads((tmp_path / "phylocompare_report.json").read_text(encoding="utf-8"))
    assert rep["n_trees"] == 4 * 19
    kinds = {r["kind"] for r in rep["by_file"]}
    assert kinds == {"within", "between"}
    for name in ["rf_matrix.tsv", "rf_normalized_matrix.tsv", "weighted_rf_matrix.tsv", "pcoa.tsv",
                 "plots/rf_heatmap.png", "plots/tree_space_pcoa.png"]:
        assert (tmp_path / name).exists()


def test_consensus_with_reference(data_dir, tmp_path):
    rc = main(["consensus", str(data_dir / "pythonidae_ml_bootstraps.nwk.gz"), "--reference",
               str(data_dir / "pythonidae_ml.nex"), "-o", str(tmp_path), "--no-plots"])
    assert rc == 0
    rep = json.loads((tmp_path / "phylocompare_report.json").read_text(encoding="utf-8"))
    assert rep["n_trees"] == 1001
    assert 0 < rep["reference"]["mean_support"] <= 1
    assert (tmp_path / "consensus.nwk").read_text(encoding="utf-8").strip().endswith(";")
    assert (tmp_path / "reference_with_support.nwk").exists()


def test_missing_file_returns_error(tmp_path, capsys):
    assert main(["compare", str(tmp_path / "nope.nwk"), str(tmp_path / "nope2.nwk"), "-o", str(tmp_path)]) == 1
    assert "error" in capsys.readouterr().err


def test_too_few_shared_taxa(tmp_path):
    a, b = tmp_path / "a.nwk", tmp_path / "b.nwk"
    a.write_text("((A,B),(C,D));", encoding="utf-8")
    b.write_text("((W,X),(Y,Z));", encoding="utf-8")
    assert main(["compare", str(a), str(b), "-o", str(tmp_path / "o")]) == 1


def test_invalid_min_freq(data_dir, tmp_path):
    assert main(["consensus", str(data_dir / "pythonidae_ml.nex"), "--min-freq", "0.3", "-o", str(tmp_path)]) == 1


@pytest.mark.parametrize("cmd", ["compare", "matrix", "consensus"])
def test_help(cmd):
    with pytest.raises(SystemExit) as e:
        main([cmd, "--help"])
    assert e.value.code == 0


def test_module_entry_point(data_dir, tmp_path):
    r = subprocess.run([sys.executable, "-m", "phylocompare", "--version"], capture_output=True, text=True,
                       encoding="utf-8", env={**os.environ, "MPLBACKEND": "Agg"})
    assert r.returncode == 0 and "phylocompare" in r.stdout


def test_wildcards_are_expanded_for_windows_shells(data_dir, tmp_path):
    from phylocompare.cli import expand
    assert len(expand([str(data_dir / "mrbayes" / "run*.t.gz")])) == 4
    assert expand(["no_such_file.nwk"]) == ["no_such_file.nwk"]


def test_command_is_recorded_quoted(data_dir, tmp_path):
    import shlex
    out = tmp_path / "out dir (1)"
    argv = ["compare", str(data_dir / "pythonidae_ml.nex"), str(data_dir / "pythonidae_beast_mcc.nex"),
            "-o", str(out), "--no-plots"]
    assert main(argv) == 0
    cmd = json.loads((out / "phylocompare_report.json").read_text(encoding="utf-8"))["meta"]["command"]
    assert shlex.split(cmd) == ["phylocompare", *argv]
