import itertools

import numpy as np
import pytest
from Bio import motifs as bm
from Bio.Seq import Seq

from promoterscan.motifs import Motif, ScoreDistribution, read_motifs, select, write_jaspar
from promoterscan.scanner import Bank, scan
from ps_helpers import JASPAR, TATA, random_seq, write

MEME = """MEME version 4

ALPHABET= ACGT

strands: + -

Background letter frequencies
A 0.25 C 0.25 G 0.25 T 0.25

MOTIF M1 ZZZ
letter-probability matrix: alength= 4 w= 3 nsites= 10 E= 0
 1.0 0.0 0.0 0.0
 0.0 0.5 0.5 0.0
 0.0 0.0 0.0 1.0
"""


def test_read_jaspar_and_meme(tmp_path):
    m = read_motifs(write(tmp_path, "t.jaspar", TATA))[0]
    assert (m.id, m.name, m.length) == ("T1", "TATA-like", 7)
    assert m.consensus().upper().startswith("TATAWA") or m.consensus()[:4] == "TATA"
    me = read_motifs(write(tmp_path, "m.meme", MEME))[0]
    assert me.name == "ZZZ" and me.counts[1].tolist() == [0, 5, 5, 0]


def test_jaspar_roundtrip(tmp_path):
    ms = read_motifs(JASPAR)[:5]
    p = tmp_path / "x.jaspar"
    write_jaspar(ms, p)
    back = read_motifs(p)
    assert [m.id for m in back] == [m.id for m in ms]
    assert all(np.array_equal(a.counts, b.counts) for a, b in zip(ms, back))


def test_select_by_name_id_wildcard_and_dimer():
    ms = read_motifs(JASPAR)
    assert {m.name for m in select(ms, "TBP")} == {"TBP"}
    assert select(ms, "MA0060.4")[0].name == "NFYA"
    assert any("::" in m.name for m in select(ms, "ELK1"))       # heterodimers containing ELK1
    assert len(select(ms, "SP*")) >= 5
    with pytest.raises(ValueError):
        select(ms, "NOT_A_TF")


@pytest.mark.parametrize("idx", [0, 7, 100, 500])
def test_scores_identical_to_biopython(idx):
    """Log-odds PWM and per-position scores on both strands match Bio.motifs exactly."""
    m = read_motifs(JASPAR)[idx]
    bg = np.array([0.3, 0.2, 0.2, 0.3])
    seq = random_seq(400, 0.45, idx)
    bio = bm.Motif(counts={b: list(m.counts[:, j]) for j, b in enumerate("ACGT")})
    pssm = bio.counts.normalize(pseudocounts={b: 0.8 * bg[j] for j, b in enumerate("ACGT")}).log_odds(
        {b: bg[j] for j, b in enumerate("ACGT")})
    ours = m.pwm(0.8, bg)
    assert np.allclose(ours, np.array([pssm[b] for b in "ACGT"]).T, atol=1e-9)
    fwd = pssm.calculate(Seq(seq))
    rev = pssm.reverse_complement().calculate(Seq(seq))
    thr = float(min(fwd.max(), rev.max())) - 2
    bank = Bank.build([seq], ["s"])
    hits, mt = scan(bank, [m], pvalue=1.0, bg=bg, pseudo=0.8)
    plus = hits[hits.strand == "+"].sort_values("start")
    minus = hits[hits.strand == "-"].sort_values("start")
    assert np.allclose(plus.score.to_numpy(), fwd, atol=1e-4)
    assert np.allclose(minus.score.to_numpy(), rev, atol=1e-4)
    assert (fwd >= thr).sum() == (plus.score >= thr).sum()


def test_pvalue_matches_full_enumeration():
    m = read_motifs(JASPAR)[3]                          # 6-bp Arnt: 4^6 sequences can be enumerated
    w = m.pwm()
    scores = np.array([w[np.arange(m.length), list(k)].sum() for k in itertools.product(range(4), repeat=m.length)])
    d = ScoreDistribution(w, bins_per_bit=1000)
    for s in np.quantile(scores, [0.5, 0.9, 0.99, 0.999]):
        assert d.pvalue(s) == pytest.approx((scores >= s - 1e-3).mean(), abs=2e-3)
    t = d.threshold(1e-3)
    assert (scores >= t + 1e-3).mean() <= 1.2e-3


def test_threshold_monotone_and_nonuniform_background():
    m = read_motifs(JASPAR)[10]
    bg = np.array([0.2, 0.3, 0.3, 0.2])
    d = ScoreDistribution(m.pwm(0.8, bg), bg)
    t = [d.threshold(p) for p in (1e-2, 1e-3, 1e-4, 1e-5)]
    assert t == sorted(t)
    assert d.pvalue(-1e6) == pytest.approx(1.0)


def test_scan_respects_sequence_borders_and_n():
    m = Motif("x", "x", np.array([[10, 0, 0, 0]] * 4, dtype=float))      # AAAA
    seqs = ["CCAAAACC", "AA", "CCAANAACC", "AAAA"]
    hits, _ = scan(Bank.build(seqs, list("abcd")), [m], pvalue=1e-2, bg=np.full(4, .25))
    got = sorted(zip(hits.seq_idx, hits.start, hits.strand))
    assert got == [(0, 2, "+"), (3, 0, "+")]
    assert all(s.strand == "+" for s in hits.itertuples())       # TTTT absent


def test_parallel_equals_serial():
    ms = read_motifs(JASPAR)[:6]
    seqs = [random_seq(500, 0.5, i) for i in range(20)]
    bank = Bank.build(seqs, [str(i) for i in range(20)])
    a, _ = scan(bank, ms, 1e-3, jobs=1)
    b, _ = scan(bank, ms, 1e-3, jobs=2)
    key = ["motif", "seq_idx", "start", "strand"]
    a = a.assign(motif=a.motif.astype(str)).sort_values(key).reset_index(drop=True)
    b = b.assign(motif=b.motif.astype(str)).sort_values(key).reset_index(drop=True)
    assert a[key].equals(b[key])
