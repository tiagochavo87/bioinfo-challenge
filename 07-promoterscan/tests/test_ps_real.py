"""Checks on the committed public data (JASPAR 2024, hg38 RefSeq promoters)."""
import numpy as np

from promoterscan import architecture as A
from promoterscan.motifs import read_motifs, select
from promoterscan.scanner import Bank, scan
from promoterscan.seqio import parse_tss_offset, read_sequences
from ps_helpers import JASPAR, PROMOTERS


def test_jaspar_release():
    ms = read_motifs(JASPAR)
    assert len(ms) == 879                                  # CORE vertebrates, non-redundant, JASPAR 2024
    assert len({m.id for m in ms}) == 879
    assert all(m.counts.shape[1] == 4 and (m.counts >= 0).all() for m in ms)


def test_promoter_set():
    recs = read_sequences(PROMOTERS)
    assert len(recs) == 19094
    assert {len(r.seq) for r in recs} == {1500}
    assert {parse_tss_offset(r.description) for r in recs} == {1000}
    gapdh = next(r for r in recs if r.id == "GAPDH")
    assert "NM_002046" in gapdh.description and "chr12" in gapdh.description


def test_tata_box_sits_30_bp_upstream():
    """The best-known fact about core promoters, recovered from real data in a few seconds."""
    recs = read_sequences(PROMOTERS)[::4]
    tbp = select(read_motifs(JASPAR), "TBP")
    hits, mt = scan(Bank.build([r.seq for r in recs], [r.id for r in recs]), tbp, 1e-4)
    pos = A.positional(hits, mt, 1500, 1000)
    assert pos.q_position.iloc[0] < 1e-10
    assert -35 <= pos.peak.iloc[0] <= -20
    assert np.isfinite(pos.enrichment.iloc[0]) and pos.enrichment.iloc[0] > 2
