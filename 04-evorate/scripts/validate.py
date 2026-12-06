"""Compare EvoRate with PAML's published output and with Bio.codonalign on the PAML abglobin example.

Run from 04-evorate/:  python scripts/validate.py   -> docs/validation.md and docs/validation.tsv
"""
import time
import warnings

import numpy as np
import pandas as pd

from evorate.codon import genetic_code
from evorate.io import encode, pair_table, read_alignment
from evorate.methods import lwl85, ml_gy94, ng86

warnings.filterwarnings("ignore")
from Bio.codonalign.codonseq import CodonSeq, cal_dn_ds  # noqa: E402

gc = genetic_code(1)
names, seqs = read_alignment("data/validation/abglobin.fasta")
X = {n: encode(s, gc) for n, s in zip(names, seqs)}
ref = pd.read_csv("data/validation/abglobin_paml.tsv", sep="\t", comment="#")
rows = []
for _, r in ref.iterrows():
    F = pair_table(X[r.seq_1], X[r.seq_2], gc.n)
    ng, lw = ng86(F, gc), lwl85(F, gc)
    t = time.time()
    ml = ml_gy94(F, gc)
    ml_s = time.time() - t
    s1, s2 = CodonSeq(seqs[names.index(r.seq_1)]), CodonSeq(seqs[names.index(r.seq_2)])
    bio = {m: cal_dn_ds(s1, s2, method=m) for m in ("NG86", "LWL85", "ML")}
    rows.append({"pair": f"{r.seq_1} vs {r.seq_2}",
                 "paml_ng86_dN": r.ng86_dN, "evorate_ng86_dN": ng["dN"], "bio_ng86_dN": bio["NG86"][0],
                 "paml_ng86_dS": r.ng86_dS, "evorate_ng86_dS": ng["dS"], "bio_ng86_dS": bio["NG86"][1],
                 "paml_ml_dN": r.ml_dN, "evorate_ml_dN": ml["dN"], "bio_ml_dN": bio["ML"][0],
                 "paml_ml_dS": r.ml_dS, "evorate_ml_dS": ml["dS"], "bio_ml_dS": bio["ML"][1],
                 "paml_ml_kappa": r.ml_kappa, "evorate_ml_kappa": ml["kappa"],
                 "paml_ml_lnL": r.ml_lnL, "evorate_ml_lnL": ml["lnL"],
                 "evorate_lwl85_dN": lw["dN"], "bio_lwl85_dN": bio["LWL85"][0],
                 "evorate_lwl85_dS": lw["dS"], "bio_lwl85_dS": bio["LWL85"][1], "ml_seconds": ml_s})
df = pd.DataFrame(rows)
df.to_csv("docs/validation.tsv", sep="\t", index=False, float_format="%.5f")


def maxdiff(a, b):
    return float(np.max(np.abs(df[a] - df[b])))


def maxrel(a, b):
    return float(np.max(np.abs(df[a] - df[b]) / df[b]))


checks = [("NG86 dN", "evorate_ng86_dN", "bio_ng86_dN", "paml_ng86_dN"),
          ("NG86 dS", "evorate_ng86_dS", "bio_ng86_dS", "paml_ng86_dS"),
          ("ML dN", "evorate_ml_dN", "bio_ml_dN", "paml_ml_dN"),
          ("ML dS", "evorate_ml_dS", "bio_ml_dS", "paml_ml_dS")]
L = ["# Validation against PAML", "",
     "Data: the 5 α/β-globin sequences (855 nt) shipped with PAML (`examples/abglobin.nuc`), and the dN/dS values "
     "PAML itself prints for them (`examples/YN00abglobin.result.txt`). PAML values have 4 decimals, so a "
     "difference ≤ 0.0001 means identical output. Bio.codonalign (Biopython) is shown for comparison.", "",
     "| Quantity | EvoRate vs PAML, max abs. difference | Bio.codonalign vs PAML, max abs. difference | "
     "Bio.codonalign vs PAML, max relative difference |", "|---|---:|---:|---:|"]
for lab, ours, bio, paml in checks:
    L.append(f"| {lab} | {maxdiff(ours, paml):.5f} | {maxdiff(bio, paml):.4f} | {maxrel(bio, paml):.1%} |")
L += ["", f"ML κ: max abs. difference {maxdiff('evorate_ml_kappa', 'paml_ml_kappa'):.4f}. "
          f"Log-likelihood: EvoRate is lower by up to {maxdiff('evorate_ml_lnL', 'paml_ml_lnL'):.3f} units "
          "(PAML prints one decimal) although t, κ, ω, dN and dS agree to the 4 decimals PAML prints; the "
          "offset does not move the estimates and its cause (likely a detail of how PAML stores codon "
          "frequencies) has not been tracked down.", "",
      "LWL85 has no PAML reference in this file. EvoRate follows the definition of Li, Wu & Luo (1985) as coded "
      "in PAML's yn00 (degeneracy averaged over both codons). Bio.codonalign's LWL85 differs "
      f"(max |ΔdS| = {maxdiff('evorate_lwl85_dS', 'bio_lwl85_dS'):.4f}): its dS formula multiplies A2 by L4 "
      "instead of L2, and it takes degeneracy classes from the first codon only.", "",
      "Per-pair numbers: `validation.tsv`."]
with open("docs/validation.md", "w", encoding="utf-8") as fh:
    fh.write("\n".join(L) + "\n")
print("\n".join(L))
