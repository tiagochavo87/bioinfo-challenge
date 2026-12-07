"""Check PromoterScan against independent references and write docs/validation.md.

Run from the 07-promoterscan folder:

    python scripts/validate.py

1. Motif scores: every one of the 879 JASPAR 2024 matrices is scored on both strands of 60 real promoters
   (90 kb) by PromoterScan and by Biopython's Bio.motifs (PositionSpecificScoringMatrix.calculate), with the
   same pseudocounts and background. Reported: largest absolute difference and agreement of the sites
   called at the p < 1e-4 threshold.
2. P-values: PromoterScan's exact score thresholds are compared with Biopython's
   ScoreDistribution.threshold_fpr and with Monte-Carlo estimates from 4 million random positions.
3. CpG islands (only if scripts/fetch_data.py --ucsc --chroms chr21,chr22 has been run): islands called
   on the soft-masked hg38 sequence with the Gardiner-Garden & Frommer rules are compared with UCSC's
   cpgIslandExt track, which uses the same thresholds with a different scanning algorithm.
"""
from __future__ import annotations

import gzip
import json
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from Bio import motifs as bm  # noqa: E402
from Bio.Seq import Seq  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "src"))
from promoterscan.cpg import Rules, find_islands, overlap_bp  # noqa: E402
from promoterscan.motifs import ScoreDistribution, read_motifs  # noqa: E402
from promoterscan.scanner import Bank, scan  # noqa: E402
from promoterscan.seqio import encode, iter_fasta, read_sequences  # noqa: E402

PVAL = 1e-4


def bio_pssm(m, bg, pseudo=0.8):
    counts = {b: list(m.counts[:, j]) for j, b in enumerate("ACGT")}
    bgd = {b: float(bg[j]) for j, b in enumerate("ACGT")}
    pc = {b: pseudo * float(bg[j]) for j, b in enumerate("ACGT")}
    return bm.Motif(counts=counts).counts.normalize(pseudocounts=pc).log_odds(bgd), bgd


def motif_scores():
    recs = read_sequences(HERE / "data" / "hg38_refseq_promoters.fa.gz")
    rng = np.random.default_rng(7)
    pick = [recs[i] for i in rng.choice(len(recs), 60, replace=False)]
    seq = "".join(r.seq for r in pick).upper().replace("N", "A")
    ms = read_motifs(HERE / "data" / "JASPAR2024_CORE_vertebrates_nr.jaspar")
    bank = Bank.build([seq], ["concat"])
    bg = bank.composition()
    worst, n_sites_ours, n_sites_bio, n_both, n_pos = 0.0, 0, 0, 0, 0
    sample_x, sample_y = [], []
    t_ours = t_bio = 0.0
    for m in ms:                                   # one motif at a time keeps memory small
        t0 = time.time()
        hits, mt = scan(bank, [m], pvalue=1.0, bg=bg)
        t_ours += time.time() - t0
        thr = float(ScoreDistribution(m.pwm(0.8, bg), bg).threshold(PVAL))
        t0 = time.time()
        pssm, _ = bio_pssm(m, bg)
        refs = {"+": np.asarray(pssm.calculate(Seq(seq)), dtype=float),
                "-": np.asarray(pssm.reverse_complement().calculate(Seq(seq)), dtype=float)}
        t_bio += time.time() - t0
        for strand, ref in refs.items():
            ours = hits[hits.strand == strand].sort_values("start").score.to_numpy(dtype=float)
            worst = max(worst, float(np.max(np.abs(ours - ref))))
            n_pos += len(ref)
            a_, b_ = ours >= thr - 1e-4, ref >= thr
            n_sites_ours += int(a_.sum())
            n_sites_bio += int(b_.sum())
            n_both += int((a_ & b_).sum())
            if len(sample_x) < 40000:
                k = rng.choice(len(ref), 20, replace=False)
                sample_x += list(ref[k])
                sample_y += list(ours[k])
    return {"motifs": len(ms), "positions_compared": n_pos, "max_abs_diff": worst,
            "sites_promoterscan": n_sites_ours, "sites_biopython": n_sites_bio, "sites_shared": n_both,
            "seconds_promoterscan": t_ours, "seconds_biopython": t_bio}, (sample_x, sample_y), bg


def pvalues(bg):
    ms = read_motifs(HERE / "data" / "JASPAR2024_CORE_vertebrates_nr.jaspar")
    rng = np.random.default_rng(3)
    rows = []
    for m in [ms[i] for i in rng.choice(len(ms), 25, replace=False)]:
        w = m.pwm(0.8, bg)
        ours = ScoreDistribution(w, bg).threshold(PVAL)
        pssm, bgd = bio_pssm(m, bg)
        bio = float(pssm.distribution(background=bgd, precision=10 ** 3).threshold_fpr(PVAL))
        hit = 0
        for _ in range(8):                                   # 8 x 500,000 random sites
            X = rng.choice(4, size=(500_000, m.length), p=bg)
            hit += int((w[np.arange(m.length), X].sum(1) >= ours - 1e-6).sum())
        rows.append({"motif": m.id, "tf": m.name, "length": m.length, "threshold": ours, "threshold_biopython": bio,
                     "empirical_fpr": hit / 4_000_000})
    return rows


def cgi():
    big = HERE / "data" / "large"
    ucsc = big / "hg38.cpgIslandExt.txt.gz"
    chroms = [c for c in ("chr21", "chr22") if (big / "hg38" / f"{c}.fa").exists()]
    if not ucsc.exists() or not chroms:
        return None
    ref = {}
    with gzip.open(ucsc, "rt", encoding="utf-8") as fh:
        for ln in fh:
            f = ln.split("\t")
            ref.setdefault(f[1], []).append((int(f[2]), int(f[3])))
    rows = []
    for c in chroms:
        seq = next(iter_fasta(big / "hg38" / f"{c}.fa")).seq
        ours = find_islands(encode(seq, mask_lower=True), Rules.named("ggf"))
        r = sorted(ref.get(c, []))
        ov = overlap_bp(ours, r)
        bp_o, bp_r = sum(b - a for a, b in ours), sum(b - a for a, b in r)
        hit_r = sum(1 for iv in r if overlap_bp(ours, [iv]) > 0)
        hit_o = sum(1 for iv in ours if overlap_bp(r, [iv]) > 0)
        rows.append({"chrom": c, "islands_promoterscan": len(ours), "islands_ucsc": len(r),
                     "ucsc_islands_recovered": hit_r / max(len(r), 1),
                     "promoterscan_islands_in_ucsc": hit_o / max(len(ours), 1),
                     "bp_jaccard": ov / max(bp_o + bp_r - ov, 1)})
    return rows


def main():
    out = {}
    print("1/3 motif scores vs Biopython ...")
    out["scores"], (x, y), bg = motif_scores()
    print(json.dumps(out["scores"], indent=1))
    print("2/3 p-value thresholds ...")
    out["pvalues"] = pvalues(bg)
    print("3/3 CpG islands vs UCSC ...")
    out["cpg"] = cgi()
    (HERE / "docs" / "img").mkdir(parents=True, exist_ok=True)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.4))
    a1.scatter(x, y, s=2, alpha=0.3, color="#257de0", rasterized=True)
    lim = [min(x), max(x)]
    a1.plot(lim, lim, color="#e4572e", lw=0.8)
    a1.set_xlabel("Biopython Bio.motifs score (bits)")
    a1.set_ylabel("PromoterScan score (bits)")
    a1.set_title(f"879 JASPAR motifs, {out['scores']['positions_compared'] / 1e6:.0f} M scores:\n"
                 f"largest difference {out['scores']['max_abs_diff']:.1e} bits")
    pv = out["pvalues"]
    a2.scatter([r["threshold_biopython"] for r in pv], [r["threshold"] for r in pv], color="#2a9d8f", s=18,
               label="score threshold at p = 1e-4")
    t = [min(r["threshold"] for r in pv), max(r["threshold"] for r in pv)]
    a2.plot(t, t, color="#e4572e", lw=0.8)
    a2.set_xlabel("Biopython threshold_fpr(1e-4)")
    a2.set_ylabel("PromoterScan exact threshold")
    med = np.median([r["empirical_fpr"] for r in pv])
    a2.set_title(f"P-value thresholds, 25 motifs\nMonte-Carlo false-positive rate: median {med:.2e}")
    for ax in (a1, a2):
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(HERE / "docs" / "img" / "validation.png", dpi=150, facecolor="white")
    with open(HERE / "docs" / "validation.json", "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=2)
    s = out["scores"]
    L = ["# PromoterScan validation", "", "Generated by `python scripts/validate.py`.", "",
         "## 1. Motif scores vs Biopython", "",
         f"All {s['motifs']} JASPAR 2024 vertebrate matrices, both strands of 60 real promoters "
         f"({s['positions_compared']:,} scores). Same pseudocounts (0.8, split by background) and background.", "",
         "| measure | value |", "|---|---|",
         f"| largest absolute score difference (bits) | {s['max_abs_diff']:.2e} |",
         f"| sites at p < 1e-4, PromoterScan | {s['sites_promoterscan']:,} |",
         f"| sites at p < 1e-4, Biopython scores | {s['sites_biopython']:,} |",
         f"| shared | {s['sites_shared']:,} |",
         "## 2. P-value thresholds", "",
         "| motif | TF | length | PromoterScan | Biopython | Monte-Carlo FPR at PromoterScan threshold |",
         "|---|---|---:|---:|---:|---:|"]
    L += [f"| {r['motif']} | {r['tf']} | {r['length']} | {r['threshold']:.2f} | {r['threshold_biopython']:.2f} | "
          f"{r['empirical_fpr']:.2e} |" for r in pv]
    L += ["", "## 3. CpG islands vs UCSC (hg38, Gardiner-Garden & Frommer rules, repeats masked)", ""]
    if out["cpg"]:
        L += ["| chrom | PromoterScan | UCSC | UCSC islands recovered | PromoterScan islands in UCSC | bp Jaccard |",
              "|---|---:|---:|---:|---:|---:|"]
        L += [f"| {r['chrom']} | {r['islands_promoterscan']:,} | {r['islands_ucsc']:,} | "
              f"{100 * r['ucsc_islands_recovered']:.1f} % | {100 * r['promoterscan_islands_in_ucsc']:.1f} % | "
              f"{r['bp_jaccard']:.3f} |" for r in out["cpg"]]
    else:
        L += ["Not run: needs `python scripts/fetch_data.py --ucsc --chroms chr21,chr22`."]
    L += ["", "![validation](img/validation.png)", ""]
    with open(HERE / "docs" / "validation.md", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(L))
    print("wrote docs/validation.md")


if __name__ == "__main__":
    main()
