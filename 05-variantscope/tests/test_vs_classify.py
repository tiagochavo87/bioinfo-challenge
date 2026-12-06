from variantscope import classify as C


def test_allele_types_after_trimming():
    assert C.allele_type("A", "G") == "SNV"
    assert C.allele_type("ACG", "ATG") == "SNV"          # shared flanks trimmed away
    assert C.allele_type("AC", "GT") == "MNP"
    assert C.allele_type("A", "AGG") == "INS"
    assert C.allele_type("ATT", "A") == "DEL"
    assert C.allele_type("AATAATT", "A") == "DEL"       # APOL1 G2
    assert C.allele_type("T", "GG") == "COMPLEX"
    assert C.allele_type("T", "<DEL>") == "SV"
    assert C.allele_type("T", "<INS:ME:ALU>") == "SV"
    assert C.allele_type("G", "G]17:198982]") == "SV"
    assert C.allele_type("A", "*") == "STAR"


def test_trim_offset_and_lengths():
    assert C.trim("ACG", "ATG") == ("C", "T", 1)
    assert C.indel_length("A", "AGG") == 2
    assert C.indel_length("ATT", "A") == -2


def test_transitions_and_spectrum():
    assert C.is_transition("A", "G") and C.is_transition("C", "T")
    assert not C.is_transition("A", "C")
    assert C.spectrum_class("G", "A") == "C>T"
    assert C.spectrum_class("A", "C") == "T>G"
    assert C.spectrum_class("T", "A") == "T>A"


def test_context_is_reverse_complemented_to_pyrimidine():
    assert C.context_class("A", "C", "T", "G") == "A[C>T]G"
    # G>A in 5'-C G T-3' is C>T in 5'-A C G-3' on the other strand
    assert C.context_class("C", "G", "A", "T") == "A[C>T]G"
    assert C.context_class("N", "C", "T", "G") is None
    ch = C.context_channels()
    assert len(ch) == 96 and len(set(ch)) == 96 and ch[0] == "A[C>A]A" and ch[-1] == "T[T>G]T"
