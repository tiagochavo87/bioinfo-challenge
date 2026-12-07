import json
import subprocess
import sys

import pandas as pd

from proteinstability.cli import main
from pst_helpers import HBB, INSULIN, PROTEOMES, fasta, write

SMALL = {"ins": INSULIN, "hbb": HBB, "tm": "MSSKK" + "L" * 22 + "KKDEQ" * 8, "acid": "MDDEEDEEGSDEEDDE" * 3}


def test_profile(tmp_path, capsys):
    f = fasta(tmp_path, "s.fa", SMALL)
    assert main(["profile", str(f), "-o", str(tmp_path / "o")]) == 0
    out = tmp_path / "o"
    for name in ("proteinstability_report.html", "proteinstability_report.md", "proteinstability_report.json",
                 "proteins.tsv.gz", "composition.tsv.gz", "plots/virtual_gel.png", "plots/distributions.png"):
        assert (out / name).exists(), name
    df = pd.read_csv(out / "proteins.tsv.gz", sep="\t")
    assert list(df.id) == list(SMALL) and df.loc[2, "tm_segments"] == 1
    js = json.loads((out / "proteinstability_report.json").read_text(encoding="utf-8"))
    assert js["summary"]["proteins"] == 4 and "sha256" in json.dumps(js["meta"])
    assert "report:" in capsys.readouterr().out


def test_profile_options(tmp_path):
    f = fasta(tmp_path, "s.fa", SMALL)
    assert main(["profile", str(f), "-o", str(tmp_path / "o"), "--pka", "emboss", "--ph", "7.4",
                 "--hydropathy", "hw", "--no-plots"]) == 0
    df = pd.read_csv(tmp_path / "o" / "proteins.tsv.gz", sep="\t")
    assert "charge_ph7.4" in df and not (tmp_path / "o" / "plots").exists()


def test_compare_with_trait(tmp_path):
    files = [str(PROTEOMES / f"{k}.fasta.gz") for k in ("cpsy", "dpsy", "tthe", "pfur")]
    assert main(["compare", *files, "--meta", str(PROTEOMES.parent / "organisms.tsv"), "--trait", "ogt_c",
                 "--min-family", "4", "-o", str(tmp_path / "c")]) == 0
    per = pd.read_csv(tmp_path / "c" / "proteomes.tsv", sep="\t")
    assert list(per.proteome) == ["cpsy", "dpsy", "tthe", "pfur"] and "ogt_c" in per
    assert (tmp_path / "c" / "family_summary.tsv").exists()
    assert (tmp_path / "c" / "plots" / "shared_families.png").exists()


def test_compare_errors(tmp_path):
    f = str(PROTEOMES / "cpsy.fasta.gz")
    assert main(["compare", f, "-o", str(tmp_path / "x")]) == 2
    assert main(["compare", f, str(PROTEOMES / "dpsy.fasta.gz"), "--trait", "ogt_c", "-o", str(tmp_path / "x")]) == 2


def test_tm(tmp_path):
    rows = ["id\torganism\ttm\tsequence"]
    import numpy as np
    rng = np.random.default_rng(0)
    for i in range(80):
        s = "M" + "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 120))
        rows.append(f"p{i}\t{'a' if i % 2 else 'b'}\t{40 + rng.normal(5, 3):.2f}\t{s}")
    t = write(tmp_path, "tm.tsv", "\n".join(rows) + "\n")
    assert main(["tm", str(t), "-o", str(tmp_path / "t"), "--folds", "3"]) == 0
    sv = pd.read_csv(tmp_path / "t" / "stable_vs_unstable.tsv", sep="\t")
    assert set(sv.organism) == {"a", "b"}
    assert (tmp_path / "t" / "plots" / "tm_prediction.png").exists()
    assert main(["tm", str(write(tmp_path, "bad.tsv", "id\tsequence\nx\tMKV\n")), "-o", str(tmp_path / "b")]) == 2


def test_protein_card(tmp_path, capsys):
    f = fasta(tmp_path, "s.fa", SMALL)
    assert main(["protein", str(f), "--id", "hbb", "-o", str(tmp_path / "p")]) == 0
    out = capsys.readouterr().out
    assert "hbb: 147 aa" in out and "MW 15998.41 Da" in out and "pI 6.74" in out
    assert (tmp_path / "p" / "plots" / "protein_hbb.png").exists()
    assert main(["protein", "--sequence", "MKTAYIAKQRQISFVKSHFSRQ", "-o", str(tmp_path / "q"), "--no-plots"]) == 0
    assert main(["protein", str(f), "--id", "nope", "-o", str(tmp_path / "r")]) == 2


def test_tsv_outputs_have_unix_line_endings(tmp_path):
    f = fasta(tmp_path, "s.fa", SMALL)
    main(["profile", str(f), "-o", str(tmp_path / "o"), "--no-plots"])
    assert b"\r\n" not in (tmp_path / "o" / "instability_drivers.tsv").read_bytes()


def test_module_entry_point(tmp_path):
    r = subprocess.run([sys.executable, "-m", "proteinstability", "--version"], capture_output=True, text=True)
    assert r.returncode == 0 and "proteinstability" in r.stdout


def test_command_is_recorded_quoted(tmp_path):
    import shlex
    f = fasta(tmp_path, "p.fa", {"HBB": HBB, "INS": INSULIN})
    out = tmp_path / "out dir (1)"
    argv = ["profile", str(f), "--name", "human HBB & insulin (test)", "--no-plots", "-o", str(out)]
    assert main(argv) == 0
    cmd = json.loads((out / "proteinstability_report.json").read_text(encoding="utf-8"))["meta"]["command"]
    assert shlex.split(cmd) == ["proteinstability", *argv]
