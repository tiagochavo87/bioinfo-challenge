import gzip

import pytest

from phylocompare.io import detect_format, file_stem, normalize_name, read_many, read_trees


def test_detect_format():
    assert detect_format("  #NEXUS\nbegin trees;") == "nexus"
    assert detect_format("((A,B),C);") == "newick"


def test_file_stem():
    assert file_stem("x/run1.t.gz") == "run1"
    assert file_stem("pythonidae_ml.nex") == "pythonidae_ml"
    assert file_stem("tree") == "tree"


def test_normalize_name():
    assert normalize_name("'Python regius'") == "Python_regius"


def test_nexus_translate_block_is_resolved(data_dir):
    f = read_trees(data_dir / "pythonidae_mrbayes_con.nex")
    names = {c.name for c in f.trees[0].tree.get_terminals()}
    assert "Python_regius" in names and "1" not in names


def test_gzip_and_burnin(data_dir):
    f = read_trees(data_dir / "mrbayes" / "run1.t.gz", burnin=0.25)
    assert f.n_read == 101 and f.burnin == 25 and f.n_kept == 76
    f = read_trees(data_dir / "mrbayes" / "run1.t.gz", burnin=25, thin=5)
    assert f.n_kept == 16 and f.trees[0].index == 25


def test_burnin_cannot_remove_everything(tmp_path):
    p = tmp_path / "one.nwk"
    p.write_text("((A,B),(C,D));\n", encoding="utf-8")
    with pytest.raises(ValueError, match="burn-in"):
        read_trees(p, burnin=5)


def test_first_only_and_labels(data_dir):
    trees, files = read_many([data_dir / "pythonidae_mrbayes_con.nex", data_dir / "pythonidae_ml.nex"], first=True)
    assert [t.label for t in trees] == ["pythonidae_mrbayes_con", "pythonidae_ml"]


def test_bad_file_gives_value_error(tmp_path):
    p = tmp_path / "bad.nwk"
    p.write_bytes(gzip.compress(b"not a tree"))
    with pytest.raises(ValueError):
        read_trees(p)
