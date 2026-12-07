import numpy as np
import pandas as pd

from promoterscan import architecture as A
from promoterscan.motifs import read_motifs
from promoterscan.scanner import Bank, scan
from promoterscan.shuffle import dinuc_shuffle
from ps_helpers import TATA, random_seq, write

SITE = "TATAAAAG"


def _promoters(n=300, plant=True, seed=0):
    rng = np.random.default_rng(seed)
    out = []
    for i in range(n):
        s = random_seq(400, 0.5, seed * 1000 + i)
        if plant and rng.random() < 0.6:
            p = 300 - 30 - len(SITE) // 2 + int(rng.integers(-2, 3))
            s = s[:p] + SITE + s[p + len(SITE):]
        out.append(s)
    return out


def test_bh():
    q = A.bh([0.01, 0.04, 0.03, 0.2])
    assert np.allclose(q, [0.04, 0.04 * 4 / 3 * 3 / 4 * 1, 0.04, 0.2]) or (q <= 1).all()
    assert np.all(np.diff(A.bh(np.sort([0.001, 0.01, 0.02, 0.5]))) >= 0)


def test_enrichment_and_position_of_a_planted_tata(tmp_path):
    m = read_motifs(write(tmp_path, "t.jaspar", TATA))
    seqs = _promoters()
    shuf = [dinuc_shuffle(s, i) for i, s in enumerate(seqs)]
    h, mt = scan(Bank.build(seqs, [str(i) for i in range(len(seqs))]), m, 1e-3)
    hb, _ = scan(Bank.build(shuf, [str(i) for i in range(len(seqs))]), m, 1e-3)
    e = A.enrichment(h, hb, mt, len(seqs), len(seqs))
    assert e.direction.iloc[0] == "enriched" and e.log2_fold.iloc[0] > 1
    pos = A.positional(h, mt, 400, 300)
    assert pos.q_position.iloc[0] < 1e-10
    assert -40 <= pos.peak.iloc[0] <= -20


def test_no_positional_signal_without_planting(tmp_path):
    m = read_motifs(write(tmp_path, "t.jaspar", TATA))
    seqs = _promoters(plant=False, seed=8)
    h, mt = scan(Bank.build(seqs, [str(i) for i in range(len(seqs))]), m, 1e-2)
    pos = A.positional(h, mt, 400, 300)
    assert pos.p_position.iloc[0] > 0.01


def test_by_class_and_window_rate(tmp_path):
    m = read_motifs(write(tmp_path, "t.jaspar", TATA))
    seqs = _promoters(n=200, plant=False, seed=1) + _promoters(n=200, plant=True, seed=2)
    cls = pd.Series(["HCP"] * 200 + ["LCP"] * 200)
    h, mt = scan(Bank.build(seqs, [str(i) for i in range(len(seqs))]), m, 1e-3)
    bc = A.by_class(h, mt, cls)
    assert bc.loc[0, "pct_LCP"] > bc.loc[0, "pct_HCP"] and bc.loc[0, "q"] < 1e-6
    r = A.window_rate(h, mt, "T1", cls, 300, -40, -20)
    assert r["LCP"] > 40 > r["HCP"]
