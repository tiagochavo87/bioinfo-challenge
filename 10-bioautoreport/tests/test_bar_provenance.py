"""Reading the provenance blocks of tools 01-09 and handling their command lines."""
import shlex

from bioautoreport import provenance as P

SHA = "a" * 64


def test_free_text_name_is_glued_back():
    cmd = "promoterscan scan x.fa m.jaspar --tf TBP,SP1 --name six human core promoters -o out"
    argv = P.split_command(cmd)
    assert argv == ["promoterscan", "scan", "x.fa", "m.jaspar", "--tf", "TBP,SP1", "--name",
                    "six human core promoters", "-o", "out"]
    assert not P.shell_safe(cmd)
    assert shlex.split(P.quote_posix(argv)) == argv


def test_labels_with_parentheses_and_hyphenated_words():
    cmd = "genenetwork compare a.gz b.gz --labels functional (score >= 700),physical (score >= 700) -o x"
    argv = P.split_command(cmd)
    assert argv[argv.index("--labels") + 1] == "functional (score >= 700),physical (score >= 700)"
    cmd2 = "variantscope stats v.vcf.gz --name 1000 Genomes 30x, chr22 35.6-37.6 Mb, sites -o out"
    assert P.split_command(cmd2)[-3] == "1000 Genomes 30x, chr22 35.6-37.6 Mb, sites"


def test_simple_command_is_shell_safe():
    assert P.shell_safe("phylocompare compare data/a.nex data/b.nwk -o examples/x --outgroup Candoia_aspera")


def test_powershell_quoting():
    ps = P.quote_powershell(["tool", "--tf", "TBP,SP1", "--name", "it's (big)", "--x", "run1#26", "data/a.fa"])
    assert ps == "tool --tf 'TBP,SP1' --name 'it''s (big)' --x 'run1#26' data/a.fa"


def test_replace_outdir():
    assert P.replace_outdir(["t", "a", "-o", "old"], "new") == ["t", "a", "-o", "new"]
    assert P.replace_outdir(["t", "a", "--outdir=old"], "new") == ["t", "a", "--outdir=new"]
    assert P.replace_outdir(["t", "a"], "new") == ["t", "a", "-o", "new"]


def test_inputs_from_every_layout():
    meta = {
        "input": "data/v.vcf.gz", "sha256": SHA, "panel": "data/p.panel", "panel_sha256": "b" * 64,
        "gene_sets": {"essential": {"path": "data/CEG.txt", "sha256": "c" * 64}},
        "inputs": [{"name": "A_thaliana", "file": "A.gb", "sha256": "d" * 64}],
    }
    roles = {f.role: f.path for f in P._inputs({}, meta)}
    assert roles == {"input": "data/v.vcf.gz", "panel": "data/p.panel", "essential": "data/CEG.txt",
                     "A_thaliana": "A.gb"}
    compare = {"inputs": ["x.gz", "y.gz"], "sha256": ["e" * 64, "f" * 64]}
    assert [f.path for f in P._inputs({}, compare)] == ["x.gz", "y.gz"]
    genoqc = {"input": {"path": "data/g.gb", "sha256": SHA}, "meta": {}}
    assert [f.path for f in P._inputs(genoqc, {})] == ["data/g.gb"]


def test_versions_under_three_spellings():
    assert P._versions({"tool": "orthologfinder 0.1.0", "python": "3.13", "pandas": "3.1.2"},
                       "orthologfinder") == {"orthologfinder": "0.1.0", "python": "3.13", "pandas": "3.1.2"}
    assert P._versions({"genoqc_version": "0.1.0", "python": "3.13"}, "genoqc") == {"genoqc": "0.1.0",
                                                                                   "python": "3.13"}
    assert P._versions({"versions": {"evorate": "0.1.0", "numpy": "2.5"}}, "evorate")["numpy"] == "2.5"


def test_genoqc_command_is_rebuilt():
    d = {"input": {"path": "data/x.fna", "sha256": SHA},
         "parameters": {"window": 500, "step": 250, "thresholds": {"gc_outlier_z": 3.5}}}
    assert P.reconstruct_genoqc(d) == "genoqc data/x.fna -w 500 -s 250 --gc-z 3.5"


def test_checklist():
    p = P.extract({"meta": {"command": "x y -o z", "inputs": [{"path": "a", "sha256": SHA}],
                            "parameters": {}, "versions": {"x": "1", "python": "3", "numpy": "2", "pandas": "3"},
                            "date": "2026-12-07"}}, "x")
    assert all(P.checklist(p).values())
    q = P.extract({"meta": {"tool": "x 1"}}, "x")
    c = P.checklist(q)
    assert c["tool version"] and not c["command"] and not c["timestamp"] and not c["inputs hashed"]
