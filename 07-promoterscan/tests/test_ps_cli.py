import json

import pytest

from promoterscan.cli import main
from ps_helpers import TATA, background, cpg_rich, fasta, random_seq, write

SITE = "TATAAAAG"


def _promoters(n=60):
    out = {}
    for i in range(n):
        s = (background(300, i) + cpg_rich(300, i)) if i % 2 else random_seq(600, 0.45, i)
        if i % 3 != 2:
            s = s[:466] + SITE + s[474:]
        out[f"G{i}"] = s
    return out


def test_extract_then_analyze(tmp_path):
    genome = "".join(_promoters(20).values())
    g = fasta(tmp_path, "g.fa", {"chr1": genome})
    ann = write(tmp_path, "a.bed", "".join(f"chr1\t{600 * i + 500}\t{600 * i + 590}\tG{i}\t0\t+\n" for i in range(20)))
    out = tmp_path / "p.fa.gz"
    assert main(["extract", str(ann), str(g), "-o", str(out), "--upstream", "500", "--downstream", "100"]) == 0
    assert (tmp_path / "p.tss.tsv.gz").exists()
    mot = write(tmp_path, "m.jaspar", TATA)
    assert main(["analyze", str(out), str(mot), "-o", str(tmp_path / "an"), "--genes", "G0,G1",
                 "--highlight", "TATA-like", "-p", "1e-3"]) == 0
    d = json.loads((tmp_path / "an" / "promoterscan_report.json").read_text(encoding="utf-8"))
    assert d["promoters"] == 20 and d["tss_index"] == 500
    for f in ("promoters.tsv.gz", "motif_enrichment.tsv", "motif_positions.tsv", "motifs_by_class.tsv",
              "promoterscan_report.html", "promoterscan_report.md", "plots/cpg_classes.png",
              "plots/gene_promoters.png", "plots/key_motifs_by_position.png"):
        assert (tmp_path / "an" / f).exists(), f
    assert b"\r\n" not in (tmp_path / "an" / "motif_positions.tsv").read_bytes()


def test_analyze_with_explicit_tss(tmp_path):
    p = fasta(tmp_path, "p.fa", _promoters(150))
    mot = write(tmp_path, "m.jaspar", TATA)
    assert main(["analyze", str(p), str(mot), "--tss", "500", "-o", str(tmp_path / "o"), "--no-plots",
                 "-p", "1e-3"]) == 0
    d = json.loads((tmp_path / "o" / "promoterscan_report.json").read_text(encoding="utf-8"))
    assert d["enriched"] == 1
    assert -40 <= d["top_positional"][0]["peak"] <= -20


def test_analyze_without_tss_fails_cleanly(tmp_path, capsys):
    p = fasta(tmp_path, "p.fa", {"a": "ACGT" * 50})
    assert main(["analyze", str(p), str(write(tmp_path, "m.jaspar", TATA)), "-o", str(tmp_path / "o")]) == 2
    assert "TSS position unknown" in capsys.readouterr().err


def test_scan(tmp_path):
    p = fasta(tmp_path, "s.fa", {"x": random_seq(300, 0.5, 1)[:100] + SITE + random_seq(300, 0.5, 2)})
    assert main(["scan", str(p), str(write(tmp_path, "m.jaspar", TATA)), "-p", "1e-3", "-o", str(tmp_path / "s")]) == 0
    sites = (tmp_path / "s" / "sites.tsv").read_text(encoding="utf-8").splitlines()
    assert any("\t101\t107\t+\t" in ln and SITE[:7] in ln for ln in sites[1:])
    assert (tmp_path / "s" / "plots" / "site_map.png").exists()


@pytest.mark.parametrize("crit", ["ggf", "tj"])
def test_cpg(tmp_path, crit):
    seq = background(3000, 1) + cpg_rich(1200, 2) + background(3000, 3)
    p = fasta(tmp_path, "c.fa", {"chrA": seq, "chrB": background(5000, 4)})
    ann = write(tmp_path, "a.bed", "chrA\t3500\t4000\tG\t0\t+\nchrB\t100\t900\tH\t0\t+\n")
    assert main(["cpg", str(p), "-o", str(tmp_path / "c"), "--criteria", crit, "--tss", str(ann)]) == 0
    d = json.loads((tmp_path / "c" / "promoterscan_cpg.json").read_text(encoding="utf-8"))
    assert d["islands"] == 1
    assert d["tss_overlap"][0]["covered"] == 1
    bed = (tmp_path / "c" / "cpg_islands.bed").read_text(encoding="utf-8").split("\t")
    assert bed[0] == "chrA" and abs(int(bed[1]) - 3000) < 80


def test_tf_filter_error(tmp_path, capsys):
    p = fasta(tmp_path, "s.fa", {"x": "ACGT" * 30})
    assert main(["scan", str(p), str(write(tmp_path, "m.jaspar", TATA)), "--tf", "NOPE", "-o", str(tmp_path / "s")]) == 2
    assert "no motif matches" in capsys.readouterr().err


def test_cpg_reads_a_folder_of_chromosomes(tmp_path):
    d = tmp_path / "genome"
    d.mkdir()
    fasta(d, "chr2.fa", {"chr2": background(2000, 1) + cpg_rich(800, 1) + background(2000, 2)})
    fasta(d, "chr10.fa", {"chr10": background(3000, 3)})
    fasta(d, "chr1.fa", {"chr1": background(3000, 4)})
    assert main(["cpg", str(d), "-o", str(tmp_path / "c"), "--criteria", "ggf", "--no-plots"]) == 0
    lines = (tmp_path / "c" / "sequences.tsv").read_text(encoding="utf-8").splitlines()
    col = lines[0].split("\t").index("islands")
    assert [r.split("\t")[0] for r in lines[1:]] == ["chr1", "chr2", "chr10"]
    assert [int(r.split("\t")[col]) for r in lines[1:]] == [0, 1, 0]


def test_soft_masked_repeats_are_not_scanned(tmp_path):
    recs = _promoters(150)
    masked = {k: (v[:450] + v[450:520].lower() + v[520:]) for k, v in recs.items()}   # TATA sits in a "repeat"
    mot = write(tmp_path, "m.jaspar", TATA)
    p1 = fasta(tmp_path, "a.fa", masked)
    assert main(["analyze", str(p1), str(mot), "--tss", "500", "-o", str(tmp_path / "m"), "--no-plots", "-p", "1e-3"]) == 0
    assert main(["analyze", str(p1), str(mot), "--tss", "500", "-o", str(tmp_path / "k"), "--no-plots", "-p", "1e-3",
                 "--keep-repeats"]) == 0
    m = json.loads((tmp_path / "m" / "promoterscan_report.json").read_text(encoding="utf-8"))
    k = json.loads((tmp_path / "k" / "promoterscan_report.json").read_text(encoding="utf-8"))
    assert m["repeats_masked"] and not k["repeats_masked"]
    assert m["sites"] < k["sites"]
    assert k["top_positional"][0]["p_position"] < 1e-6 < m["top_positional"][0]["p_position"]


def test_command_is_recorded_quoted(tmp_path):
    import shlex
    p = fasta(tmp_path, "p.fa", _promoters(60))
    mot = write(tmp_path, "m.jaspar", TATA)
    out = tmp_path / "out dir (1)"
    argv = ["analyze", str(p), str(mot), "--tss", "500", "--name", "toy promoters (n=60)", "-o", str(out),
            "--no-plots", "-p", "1e-3"]
    assert main(argv) == 0
    cmd = json.loads((out / "promoterscan_report.json").read_text(encoding="utf-8"))["meta"]["command"]
    assert shlex.split(cmd) == ["promoterscan", *argv]
