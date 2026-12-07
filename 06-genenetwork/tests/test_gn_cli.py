import json

from genenetwork.cli import main

from gn_helpers import karate_string, write


def test_analyze_end_to_end(tmp_path, capsys):
    links, info = karate_string(tmp_path)
    s = write(tmp_path, "set.txt", "GENE\nG0\nG33\nG32\nG2\nNOT_A_GENE\n")
    c = write(tmp_path, "ctl.txt", "G10\nG11\nG12\nG15\nG16\nG20\n")
    out = tmp_path / "o"
    rc = main(["analyze", str(links), "--info", str(info), "--gene-set", f"leaders={s}", "--control", f"ctl={c}",
               "--graphml", "-o", str(out)])
    assert rc == 0
    d = json.loads((out / "genenetwork_report.json").read_text(encoding="utf-8"))
    assert d["summary"]["nodes"] == 34 and d["methods"]["betweenness"].startswith("exact")
    assert d["top_genes"][0]["gene"] in ("G0", "G33")
    assert {t["background"] for t in d["geneset_tests"]} == {"all other genes", "ctl"}
    for f in ("nodes.tsv", "hubs.tsv", "modules.tsv", "edges.tsv.gz", "robustness.tsv", "geneset_tests.tsv",
              "geneset_mapping.tsv", "network.graphml", "genenetwork_report.md", "plots/hub_network.png",
              "plots/robustness.png", "plots/geneset_auc.png", "plots/roles.png", "plots/module_map.png",
              "plots/network_leaders.png"):
        assert (out / f).exists(), f
    html = (out / "genenetwork_report.html").read_text(encoding="utf-8")
    assert "Hubs and bottlenecks" in html and "NOT_A_GENE" not in html
    assert "not found" in (out / "geneset_mapping.tsv").read_text(encoding="utf-8")
    assert "degree AUC" in capsys.readouterr().out


def test_seeds_subnetwork_and_lcc(tmp_path):
    links, info = karate_string(tmp_path)
    out = tmp_path / "s"
    assert main(["analyze", str(links), "--info", str(info), "--seeds", "G0,MISSING", "--lcc", "--no-plots",
                 "--no-robustness", "-o", str(out)]) == 0
    d = json.loads((out / "genenetwork_report.json").read_text(encoding="utf-8"))
    assert d["summary"]["nodes"] == 17 and any("MISSING" in n for n in d["notes"])


def test_edge_list_and_compare(tmp_path, capsys):
    a = write(tmp_path, "a.tsv", "A\tB\nB\tC\nC\tD\nD\tA\nA\tC\n")
    b = write(tmp_path, "b.tsv", "A\tB\nB\tC\nC\tE\n")
    assert main(["analyze", str(a), "--no-plots", "-o", str(tmp_path / "x")]) == 0
    assert main(["compare", str(a), str(b), "--labels", "one,two", "-o", str(tmp_path / "c")]) == 0
    d = json.loads((tmp_path / "c" / "genenetwork_compare.json").read_text(encoding="utf-8"))
    assert d["comparison"]["shared_nodes"] == 3 and d["comparison"]["shared_edges"] == 2
    assert d["labels"] == ["one", "two"]
    assert "shared links" in capsys.readouterr().out


def test_errors_are_reported(tmp_path, capsys):
    links, info = karate_string(tmp_path)
    assert main(["analyze", str(tmp_path / "missing.txt"), "-o", str(tmp_path / "x")]) == 1
    assert main(["analyze", str(links), "--min-score", "1001", "-o", str(tmp_path / "y")]) == 1
    assert main(["analyze", str(links), "--seeds", "NOPE", "-o", str(tmp_path / "z")]) == 1
    assert main(["analyze", str(links), "--gene-set", "bad", "-o", str(tmp_path / "w")]) == 1
    assert "error:" in capsys.readouterr().err


def test_command_and_side_file_hashes_are_recorded(tmp_path):
    import hashlib
    import shlex
    links, info = karate_string(tmp_path)
    out = tmp_path / "out dir (1)"
    argv = ["analyze", str(links), "--info", str(info), "--name", "karate club (Zachary 1977)", "--no-plots",
            "--no-robustness", "-o", str(out)]
    assert main(argv) == 0
    meta = json.loads((out / "genenetwork_report.json").read_text(encoding="utf-8"))["meta"]
    assert shlex.split(meta["command"]) == ["genenetwork", *argv]
    assert meta["info_sha256"] == hashlib.sha256(info.read_bytes()).hexdigest()
    assert meta["aliases"] is None and meta["aliases_sha256"] is None
    assert main(["compare", str(links), str(links), "--info", str(info), "--no-plots", "-o", str(tmp_path / "c")]) == 0
    meta = json.loads((tmp_path / "c" / "genenetwork_compare.json").read_text(encoding="utf-8"))["meta"]
    assert meta["info_sha256"] == [hashlib.sha256(info.read_bytes()).hexdigest()] * 2
