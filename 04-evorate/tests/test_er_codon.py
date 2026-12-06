"""Genetic-code tables: sites, pathways and degeneracy classes checked by hand."""
import numpy as np

from evorate.codon import genetic_code


def test_standard_code_has_61_sense_codons():
    gc = genetic_code(1)
    assert gc.n == 61 and gc.stops == {"TAA", "TAG", "TGA"}
    assert genetic_code(2).n == 60          # vertebrate mitochondria: AGA/AGG are stops, TGA is Trp


def test_ng86_synonymous_neighbours():
    gc = genetic_code(1)
    syn = dict(zip(gc.codons, gc.ng_syn))
    assert syn["TTT"] == 1      # Phe: only TTC
    assert syn["CTG"] == 4      # Leu: TTG + CTA/CTC/CTT
    assert syn["ATG"] == 0      # Met
    stop = dict(zip(gc.codons, gc.ng_stop))
    assert stop["TGG"] == 2     # Trp: TAG and TGA


def test_pathways_through_stop_codons_are_skipped():
    gc = genetic_code(1)
    i, j = gc.index["TAT"], gc.index["TGG"]      # Tyr -> Trp: via TGT (Cys) or via TAG (stop)
    assert gc.ng_nd[i, j] == 2 and gc.ng_sd[i, j] == 0
    i, j = gc.index["CTT"], gc.index["TTA"]      # Leu -> Leu in two steps, both paths synonymous? no:
    # CTT->TTT (Phe) ->TTA (Leu): 2 nonsyn; CTT->CTA (Leu)->TTA (Leu): 2 syn; average 1 + 1
    assert gc.ng_sd[i, j] == 1 and gc.ng_nd[i, j] == 1
    assert np.allclose(gc.ng_sd + gc.ng_nd, gc.ng_sd.T + gc.ng_nd.T)


def test_degeneracy_classes():
    gc = genetic_code(1)
    fold = dict(zip(gc.codons, map(tuple, gc.fold)))
    assert fold["CTG"] == (1, 0, 2)    # 1st position 2-fold (TTG), 3rd 4-fold
    assert fold["ATG"] == (0, 0, 0)
    assert fold["TTT"][2] == 1         # 2-fold
    assert fold["GGG"][2] == 2         # Gly 4-fold
