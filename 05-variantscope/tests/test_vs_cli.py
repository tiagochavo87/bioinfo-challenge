import gzip
import json

from variantscope.cli import main

from vs_helpers import NYGC, PANEL, PHASE3, REF38, write_panel, write_vcf


def test_stats_end_to_end(tmp_path):
    out = tmp_path / "o"
    rc = main(["stats", str(PHASE3), "--panel", str(PANEL), "--window", "10000", "--focus", "rs73885319",
               "--highlight", "APOL1:36649117-36663577", "-o", str(out)])
    assert rc == 0
    d = json.loads((out / "variantscope_report.json").read_text(encoding="utf-8"))
    assert d["summary"]["records"] > 1000 and d["samples"] == 2504
    assert len(d["fst"]) == 10 and d["focus"][0]["id"] == "rs73885319"
    assert all(c["max_abs_diff"] <= 5e-5 for c in d["info_checks"])
    for f in ("variantscope_report.html", "variantscope_report.md", "alleles.tsv.gz", "samples.tsv", "groups.tsv",
              "fst_matrix.tsv", "windows.tsv", "pca.tsv", "plots/density.png", "plots/pca.png", "plots/fst.png"):
        assert (out / f).exists(), f
    html = (out / "variantscope_report.html").read_text(encoding="utf-8")
    assert "Ts/Tv" in html and "Self-check against INFO tags" in html


def test_stats_sites_only_with_reference(tmp_path):
    out = tmp_path / "n"
    assert main(["stats", str(NYGC), "--reference", str(REF38), "--pass-only", "-o", str(out)]) == 0
    d = json.loads((out / "variantscope_report.json").read_text(encoding="utf-8"))
    assert d["funnel"]["FILTER not PASS"] > 0 and d["summary"]["cpg_transition_fraction"] > 0.1
    assert (out / "plots" / "contexts96.png").exists() and (out / "contexts96.tsv").exists()


def test_filter_writes_valid_bgzf(tmp_path, capsys):
    vcf, panel = write_vcf(tmp_path), write_panel(tmp_path)
    out = tmp_path / "f.vcf.gz"
    assert main(["filter", str(vcf), "--types", "snv", "--panel", str(panel), "--groups", "B", "-o", str(out)]) == 0
    lines = gzip.open(out, "rt", encoding="utf-8").read().splitlines()
    head = [ln for ln in lines if ln.startswith("#CHROM")][0].split("\t")
    body = [ln.split("\t") for ln in lines if not ln.startswith("#")]
    assert head[9:] == ["S3", "S4"] and [b[1] for b in body] == ["20", "30", "80"]
    assert all(len(b) == 11 for b in body)
    assert "3 of 8 records kept" in capsys.readouterr().out


def test_errors_are_reported(tmp_path, capsys):
    assert main(["stats", str(tmp_path / "missing.vcf"), "-o", str(tmp_path / "x")]) == 1
    assert main(["stats", str(write_vcf(tmp_path)), "--groups", "A", "-o", str(tmp_path / "y")]) == 1
    assert main(["stats", str(write_vcf(tmp_path)), "--min-af", "0.99", "-o", str(tmp_path / "z")]) == 1
    assert "error:" in capsys.readouterr().err


def test_fetch_command_local(tmp_path):
    out = tmp_path / "f.vcf.gz"
    assert main(["fetch", str(PHASE3), "-r", "22:36661000-36662000", "--panel", str(PANEL), "--groups", "YRI",
                 "--drop-info", "-o", str(out)]) == 0
    head = [ln for ln in gzip.open(out, "rt", encoding="utf-8") if ln.startswith("#CHROM")][0]
    assert len(head.split("\t")) == 9 + 108


def test_command_and_reference_hash_are_recorded(tmp_path):
    import hashlib
    import shlex
    out = tmp_path / "out dir (1)"
    argv = ["stats", str(NYGC), "--reference", str(REF38), "--pass-only", "--name", "NYGC 30x (chr22)", "-o", str(out)]
    assert main(argv) == 0
    meta = json.loads((out / "variantscope_report.json").read_text(encoding="utf-8"))["meta"]
    assert shlex.split(meta["command"]) == ["variantscope", *argv]
    assert meta["reference_sha256"] == hashlib.sha256(REF38.read_bytes()).hexdigest()
