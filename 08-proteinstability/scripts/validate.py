"""Cross-checks of ProteinStability against ExPASy ProtParam, Biopython and the `peptides` package.

  1. ExPASy ProtParam: values read from the web server for 47 proteins (tests/data/expasy_protparam.json)
  2. Biopython Bio.SeqUtils.ProtParam on every protein of the 16 committed proteomes
  3. peptides (Larralde) for the aliphatic index, instability index and charge with all nine pKa sets

Biopython and peptides are needed only here: `pip install biopython peptides`.
Run from 08-proteinstability/: python scripts/validate.py   -> docs/validation.md, docs/validation.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from proteinstability.core import Proteome, formula  # noqa: E402
from proteinstability.scales import PKA  # noqa: E402
from proteinstability.seqio import read_fasta  # noqa: E402

STD = set("ACDEFGHIKLMNPQRSTVWY")
results, lines = {}, ["# Validation", "", f"Run {time.strftime('%Y-%m-%d')} with `python scripts/validate.py`.", ""]


def expasy():
    ref = json.loads((ROOT / "tests/data/expasy_protparam.json").read_text(encoding="utf-8"))["proteins"]
    R = pd.DataFrame(ref)
    df = Proteome(list(R.sequence)).table(list(R.accession))
    checks = [("molecular weight", "mw", 2), ("theoretical pI", "pi", 2), ("instability index", "instability", 2),
              ("aliphatic index", "aliphatic", 2), ("GRAVY", "gravy", 3), ("ext. coefficient, cystines", "ext_cystines", 0),
              ("ext. coefficient, reduced", "ext_reduced", 0)]
    rows, odd = [], {}
    for lab, col, nd in checks:
        same = np.isclose(df[col].round(nd), R[col], atol=1.01 * 10 ** -nd / 1)  # ±1 in the last printed digit
        exact = np.isclose(df[col].round(nd), R[col], atol=0.1 * 10 ** -nd)
        rows.append({"property": lab, "identical as printed": f"{int(exact.sum())}/{len(R)}",
                     "within one last digit": f"{int(same.sum())}/{len(R)}",
                     "largest difference": float((df[col].round(nd) - R[col]).abs().max())})
        odd[col] = [f"{a} ({R[col][i]} vs {df[col][i]:.{nd}f})" for i, a in enumerate(R.accession) if not same[i]]
    f = [formula(s) for s in R.sequence]
    nf = sum(1 for a, b in zip(f, R.formula) if b is not None)
    rows.append({"property": "molecular formula", "identical as printed":
                 f"{sum(1 for a, b in zip(f, R.formula) if b is not None and a == b)}/{nf}",
                 "within one last digit": "", "largest difference": None})
    t = pd.DataFrame(rows)
    results["expasy"] = {"table": t.to_dict("records"), "outside": odd, "proteins": len(R)}
    lines.extend(["## 1. ExPASy ProtParam", "",
                  f"{len(R)} proteins from 11 organisms (44 by UniProt accession, a 46-residue ribosomal protein "
                  "with pI 13 and a synthetic sequence with B, Z, X and U), queried on the ExPASy server on "
                  "2026-12-07 (`tests/data/expasy_protparam.json`).", "", t.to_markdown(index=False), ""])
    for col, items in odd.items():
        if items:
            lines.append(f"* {col}: " + "; ".join(items))
    lines.append("")


def biopython():
    from Bio import __version__ as biov
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    seqs = []
    for p in sorted((ROOT / "data/proteomes").glob("*.fasta.gz")):
        seqs += [s for s in read_fasta(p).seqs if set(s) <= STD and len(s) > 1]
    t0 = time.time()
    df = Proteome(seqs).table()
    t_ours = time.time() - t0
    t0 = time.time()
    bp = {k: [] for k in ("mw", "pi", "gravy", "instability", "aromaticity", "ext_cystines", "ext_reduced",
                          "charge", "helix", "turn", "sheet")}
    for s in seqs:
        a = ProteinAnalysis(s)
        bp["mw"].append(a.molecular_weight()); bp["pi"].append(a.isoelectric_point()); bp["gravy"].append(a.gravy())
        bp["instability"].append(a.instability_index()); bp["aromaticity"].append(a.aromaticity())
        e = a.molar_extinction_coefficient(); bp["ext_reduced"].append(e[0]); bp["ext_cystines"].append(e[1])
        bp["charge"].append(a.charge_at_pH(7.0))
        h, tu, sh = a.secondary_structure_fraction(); bp["helix"].append(h); bp["turn"].append(tu); bp["sheet"].append(sh)
    t_bio = time.time() - t0
    rows = []
    for k, v in bp.items():
        ours = df["charge_ph7" if k == "charge" else k].to_numpy()
        v = np.array(v)
        d = np.abs(ours - v)
        row = {"property": k, "proteins": len(v), "largest |difference|": float(d.max()), "median |difference|": float(np.median(d))}
        if k == "pi":
            inside = (v > 4.0501) & (v < 11.9999)
            row["note"] = (f"{int((~inside).sum())} proteins at Biopython's search limits (4.05 or 12); "
                           f"largest difference for the others {d[inside].max():.1e}")
        if k == "mw":
            row["note"] = f"largest relative difference {np.max(d / v):.1e} (different mass tables, see below)"
        rows.append(row)
    t = pd.DataFrame(rows).fillna("")
    results["biopython"] = {"version": biov, "table": t.to_dict("records"), "seconds_ours": t_ours, "seconds_biopython": t_bio}
    lines.extend(["## 2. Biopython", "",
                  f"All {len(seqs):,} proteins of the 16 committed proteomes made of the 20 standard residues, "
                  f"Biopython {biov} `ProteinAnalysis`. ProteinStability took {t_ours:.1f} s, Biopython {t_bio:.0f} s.", "",
                  t.to_markdown(index=False, floatfmt=".3g"), "",
                  "Molecular weights differ by design: Biopython subtracts water from free-amino-acid masses, "
                  "ProteinStability adds residue masses exactly as ExPASy does (section 1). Biopython's pI search "
                  "stops at 4.05 and 12; ExPASy and ProteinStability search 0-14 (ExPASy gives 13.00 for the "
                  "arginine-rich ribosomal protein in section 1).", ""])


def peptides_pkg():
    import peptides
    seqs = []
    for p in ("ecoli", "mjan", "hsal"):
        seqs += [s for s in read_fasta(ROOT / f"data/proteomes/{p}.fasta.gz").seqs if set(s) <= STD]
    prot = Proteome(seqs)
    rows = []
    ali = np.array([peptides.Peptide(s).aliphatic_index() for s in seqs])
    ii = np.array([peptides.Peptide(s).instability_index() for s in seqs])
    rows.append({"property": "aliphatic index", "largest |difference|": float(np.abs(ali - prot.aliphatic_index()).max())})
    rows.append({"property": "instability index", "largest |difference|": float(np.abs(ii - prot.instability_index()).max())})
    # peptides has no terminal-residue pKs, so compare the plain sets (Bjellqvist without terminal corrections excluded)
    name = {"emboss": "EMBOSS", "lehninger": "Lehninger", "solomon": "Solomon", "sillero": "Sillero",
            "rodwell": "Rodwell", "stryer": "Stryer", "dawson": "Dawson", "murray": "Murray"}
    for ours, theirs in name.items():
        q = np.array([peptides.Peptide(s).charge(pH=7.4, pKscale=theirs) for s in seqs])
        rows.append({"property": f"charge at pH 7.4, {theirs} pKa set",
                     "largest |difference|": float(np.abs(q - prot.charge(7.4, ours)).max())})
    t = pd.DataFrame(rows)
    results["peptides"] = {"version": peptides.__version__, "proteins": len(seqs), "table": t.to_dict("records")}
    lines.extend(["## 3. peptides", "", f"peptides {peptides.__version__}, {len(seqs):,} proteins (E. coli, "
                  "M. jannaschii, H. salinarum).", "", t.to_markdown(index=False, floatfmt=".2g"), "",
                  "The small instability-index difference comes from two of the 400 weights: peptides uses 33.6 for "
                  "FY and 24.68 for KQ, while ExPASy and Biopython use 33.601 and 24.64 (ProteinStability follows "
                  "ExPASy, which section 1 confirms).", ""])


def ambiguous():
    lines.extend(["## 4. Non-standard letters", "",
                  "Probes with poly-B, poly-Z, poly-X and poly-U sequences on the ExPASy server showed how it treats "
                  "them, and ProteinStability follows it where the rule is consistent:", "",
                  "* masses: B 114.6532, Z 128.7473, X 111.3306, U 150.0388, O 237.3018 Da per residue (same as ExPASy)",
                  "* GRAVY: B and Z take the Kyte-Doolittle value of Asx/Glx (-3.5), X, U and O count as 0, and the "
                  "sum is divided by the full length (same as ExPASy)",
                  "* instability index: ExPASy gives dipeptides with X or Z a weight of 0, with B or O a weight of 1, "
                  "and with U values that match no published weight; ProteinStability gives every dipeptide that "
                  "contains a non-standard letter the neutral weight 1. This is why three proteins with U or X "
                  "differ from ExPASy by up to 0.8 in section 1.", ""])


if __name__ == "__main__":
    expasy()
    for f in (biopython, peptides_pkg):
        try:
            f()
        except ImportError as e:
            lines.extend([f"## {f.__name__}", "", f"skipped: {e}", ""])
    ambiguous()
    (ROOT / "docs").mkdir(exist_ok=True)
    (ROOT / "docs/validation.md").write_text("\n".join(lines), encoding="utf-8", newline="\n")
    (ROOT / "docs/validation.json").write_text(json.dumps(results, indent=2, default=float), encoding="utf-8",
                                               newline="\n")
    print("\n".join(lines))
