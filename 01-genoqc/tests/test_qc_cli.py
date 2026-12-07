import gzip
import json

import numpy as np
import pytest

from genoqc.cli import main
from genoqc.io import detect_format, read_sequences
from genoqc.metrics import sequence_stats, sliding_windows
from genoqc.qc import Thresholds, evaluate_sequence, robust_z


def _fasta(tmp_path, records, name="t.fa", gz=False):
    text = "".join(f">{i}\n{s}\n" for i, s in records)
    p = tmp_path / (name + (".gz" if gz else ""))
    if gz:
        with gzip.open(p, "wt", encoding="utf-8") as fh:
            fh.write(text)
    else:
        p.write_text(text, encoding="utf-8")
    return p


def _rand(n, seed=0):
    return "".join(np.random.default_rng(seed).choice(list("ACGT"), n))


def test_detect_format():
    assert detect_format("x.fna.gz") == "fasta"
    assert detect_format("x.gbk") == "genbank"
    with pytest.raises(ValueError):
        detect_format("x.txt")


def test_read_gz(tmp_path):
    p = _fasta(tmp_path, [("a", "ACGT"), ("b", "GG")], gz=True)
    recs = list(read_sequences(p))
    assert [r.id for r in recs] == ["a", "b"]


def test_empty_file_raises(tmp_path):
    p = tmp_path / "e.fa"
    p.write_text("", encoding="utf-8")
    with pytest.raises(ValueError):
        list(read_sequences(p))


def test_robust_z_flags_spike():
    v = np.array([40.0] * 50 + [41.0] * 50 + [80.0])
    z = robust_z(v)
    assert abs(z[-1]) > 3.5 and np.all(np.abs(z[:-1]) < 3.5)


@pytest.mark.parametrize("seq,check,expected", [
    (_rand(2000) + "N" * 30, "N content", "WARN"),
    (_rand(2000) + "N" * 300, "N content", "FAIL"),
    (_rand(2000) + "RY", "IUPAC ambiguous bases", "WARN"),
    (_rand(2000) + "X", "Invalid characters", "FAIL"),
    ("ACGT" * 10, "Sequence length", "WARN"),
    (_rand(2000) + "A" * 25, "Longest homopolymer", "WARN"),
])
def test_rules(seq, check, expected):
    st = sequence_stats("x", seq)
    checks, _ = evaluate_sequence(st, sliding_windows(seq, 200, 100), Thresholds())
    assert {c.name: c.status for c in checks}[check] == expected


def test_cli_end_to_end(tmp_path):
    fa = _fasta(tmp_path, [("chr1", _rand(20000, 1)), ("ctg2", _rand(3000, 2) + "N" * 50)])
    out = tmp_path / "out"
    code = main([str(fa), "-o", str(out), "-w", "500", "-s", "250"])
    assert code == 0
    for f in ["genoqc_report.html", "genoqc_report.md", "genoqc_report.json",
              "sequence_summary.tsv", "windows.tsv.gz", "plots/composition.png"]:
        assert (out / f).exists(), f
    data = json.loads((out / "genoqc_report.json").read_text(encoding="utf-8"))
    assert data["status"] == "WARN"
    assert data["assembly"]["N50"] == 20000
    assert data["assembly"]["n_count"] == 50
    html = (out / "genoqc_report.html").read_text(encoding="utf-8")
    assert "data:image/png;base64" in html and "ctg2" in html


def test_cli_fail_exit_code_and_strict(tmp_path):
    bad = _fasta(tmp_path, [("x", _rand(2000) + "N" * 500)], name="bad.fa")
    assert main([str(bad), "-o", str(tmp_path / "o1"), "--no-plots", "--report", "json"]) == 2
    warn = _fasta(tmp_path, [("x", _rand(2000) + "RY")], name="warn.fa")
    assert main([str(warn), "-o", str(tmp_path / "o2"), "--no-plots", "--report", "json"]) == 0
    assert main([str(warn), "-o", str(tmp_path / "o3"), "--no-plots", "--report", "json", "--strict"]) == 1


def test_cli_missing_file(tmp_path, capsys):
    assert main([str(tmp_path / "nope.fa")]) == 1
    assert "error" in capsys.readouterr().err


def test_genbank_circular_topology(tmp_path):
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio import SeqIO
    rec = SeqRecord(Seq(_rand(5000)), id="pl1", name="pl1", description="test plasmid",
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    p = tmp_path / "p.gb"
    SeqIO.write(rec, p, "genbank")
    recs = list(read_sequences(p))
    assert recs[0].topology == "circular"


def test_gc_outlier_relative_to_whole_genome(tmp_path):
    # "contaminant" contig with ~70% GC in a ~35% GC genome
    rng = np.random.default_rng(3)
    host = "".join(rng.choice(list("ACGT"), 40000, p=[.325, .175, .175, .325]))
    cont = "".join(rng.choice(list("ACGT"), 5000, p=[.15, .35, .35, .15]))
    fa = _fasta(tmp_path, [("host", host), ("contam", cont)])
    data_dir = tmp_path / "o"
    main([str(fa), "-o", str(data_dir), "--no-plots", "--report", "json"])
    d = json.loads((data_dir / "genoqc_report.json").read_text(encoding="utf-8"))
    by_id = {s["id"]: s for s in d["sequences"]}
    assert len(by_id["contam"]["gc_outlier_windows"]) > 0
    assert by_id["contam"]["status"] == "WARN"
    assert by_id["host"]["status"] == "PASS"


def test_command_and_versions_are_recorded_quoted(tmp_path):
    import shlex
    fa = _fasta(tmp_path, [("chr1", _rand(5000, 3))], name="my genome (v1).fa")
    out = tmp_path / "out dir (1)"
    argv = [str(fa), "-o", str(out), "-w", "500", "-s", "250", "--no-plots", "--report", "json"]
    assert main(argv) == 0
    meta = json.loads((out / "genoqc_report.json").read_text(encoding="utf-8"))["meta"]
    assert shlex.split(meta["command"]) == ["genoqc", *argv]
    assert {"numpy", "pandas", "biopython", "matplotlib", "python"} <= set(meta["versions"])
