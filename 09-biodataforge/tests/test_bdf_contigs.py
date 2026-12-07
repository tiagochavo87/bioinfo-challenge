import pandas as pd

from biodataforge.contigs import ALIAS, EXACT, KEY, MISSING, Resolver, compare, name_key, read_aliases
from biodataforge.seqs import scan_fasta
from bdf_helpers import fasta, write


def test_name_key():
    assert name_key("chr1") == name_key("1") == name_key("Chr1") == "1"
    assert name_key("chrM") == name_key("MT") == name_key("Mito") == name_key("mitochondrion") == "mt"
    assert name_key("chrX") == "x" and name_key("chrI") == "i"


def test_compare_classifies_names(tmp_path):
    a = scan_fasta(fasta(tmp_path, "a.fa", {"1": "ACGTACGT", "MT": "GGGG", "2": "TTTT"}))
    b = scan_fasta(fasta(tmp_path, "b.fa", {"chr1": "ACGTACGT", "chrM": "GGGA", "2": "TTTA"}))
    out = compare({"a": a, "b": b})
    st = out["names"][out["names"].source == "a"].set_index("name").status.to_dict()
    assert st == {"1": "renamed", "MT": "name-key match, different sequence", "2": "same name, different sequence"}
    p = out["pairs"].iloc[0]
    assert p.shared_sequences == 1 and p.same_name_different_sequence == 1 and p.name_key_different_sequence == 1


def test_resolver_trusts_exact_then_alias_then_guess():
    alias = pd.DataFrame({"ens": ["I", "MT"], "ucsc": ["chrI", "chrM"]})
    r = Resolver(["chrI", "chrM", "chr2"], alias)
    assert r.resolve("chrI") == ("chrI", EXACT)
    assert r.resolve("I") == ("chrI", ALIAS)
    assert r.resolve("2") == (None, KEY)                       # refused without --allow-name-match
    assert Resolver(["chr2"], allow_key=True).resolve("2") == ("chr2", KEY)
    assert r.resolve("Z") == (None, MISSING)


def test_read_ncbi_assembly_report(tmp_path):
    text = ("# Assembly name:  R64\n"
            "# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\tGenBank-Accn\t"
            "Relationship\tRefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name\n"
            "I\tassembled-molecule\tI\tChromosome\tBK006935.2\t=\tNC_001133.9\tPrimary Assembly\t230218\tchrI\n"
            "Mito\tassembled-molecule\tMT\tMitochondrion\tAJ011856.1\t=\tNC_001224.1\tnon-nuclear\t85779\tchrM\n")
    al = read_aliases(write(tmp_path, "assembly_report.txt", text))
    assert {"Sequence-Name", "GenBank-Accn", "RefSeq-Accn", "UCSC-style-name"} <= set(al.columns)
    r = Resolver(["NC_001133.9", "NC_001224.1"], al)
    assert r.resolve("chrI") == ("NC_001133.9", ALIAS) and r.resolve("Mito") == ("NC_001224.1", ALIAS)
