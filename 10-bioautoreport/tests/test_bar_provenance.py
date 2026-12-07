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


def test_quoted_commands_from_tools_after_0_1_0_are_split_exactly():
    argv = ["promoterscan", "scan", "x.fa", "--name", "six -- core (n=6)", "-o", "out dir"]
    cmd = shlex.join(argv)
    meta = {"command": cmd, "versions": {"promoterscan": "0.1.1"}}
    p = P.extract({"meta": meta}, "promoterscan")
    assert p.quoted and p.argv() == argv
    assert P.shell_safe(cmd, quoted=True)
    # the same text from a 0.1.0 report is read with the legacy heuristic and judged unsafe
    old = P.extract({"meta": {**meta, "versions": {"promoterscan": "0.1.0"}}}, "promoterscan")
    assert not old.quoted
    assert not P.shell_safe("promoterscan scan x.fa --name six core promoters -o out", quoted=False)
    # a hand-edited, unquoted command in a new report is not shell-safe
    assert not P.shell_safe("promoterscan scan x.fa --name a (b) -o out", quoted=True)


def test_genoqc_0_1_1_command_is_used_as_recorded():
    data = {"meta": {"genoqc_version": "0.1.1", "command": "genoqc 'my genome.fa' -o out",
                     "versions": {"numpy": "2.0", "pandas": "2.2"}},
            "input": {"path": "my genome.fa", "sha256": SHA}, "parameters": {"window": 1000}}
    p = P.extract(data, "genoqc")
    assert p.command_source == "recorded" and p.argv() == ["genoqc", "my genome.fa", "-o", "out"]
    assert p.versions["genoqc"] == "0.1.1" and p.versions["numpy"] == "2.0"


def test_side_file_hashes_in_lists_are_inputs():
    meta = {"inputs": ["a.gz", "b.gz"], "sha256": [SHA, "b" * 64],
            "info": ["i.txt", None], "info_sha256": ["c" * 64, None],
            "aliases": "al.txt", "aliases_sha256": "d" * 64}
    roles = {f.role: f.path for f in P.extract({"meta": meta}, "genenetwork").inputs}
    assert roles == {"input[0]": "a.gz", "input[1]": "b.gz", "info[0]": "i.txt", "aliases": "al.txt"}
