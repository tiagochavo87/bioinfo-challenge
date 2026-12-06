"""Cross-check VariantScope against bcftools stats (htslib, through pysam) and scikit-allel.

    pip install pysam scikit-allel      # validation only; VariantScope itself needs neither
    python scripts/validate.py          # writes docs/validation.tsv and prints a summary

Uses the committed slices in data/ and, when present, the larger files from scripts/fetch_1000g.py.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "src"))

from variantscope import popgen  # noqa: E402
from variantscope.io import read_panel  # noqa: E402
from variantscope.scan import Filters, scan  # noqa: E402

DATA = HERE / "data"
PANEL = DATA / "1000g_phase3.panel"
FILES = [DATA / "phase3_chr22_APOL1_40kb.vcf.gz", DATA / "nygc30x_chr22_APOL1_40kb.sites.vcf.gz",
         DATA / "large" / "phase3_chr22_36-38Mb.vcf.gz", DATA / "large" / "nygc30x_chr22_35.6-37.6Mb.sites.vcf.gz"]
rows: list[dict] = []


def add(dataset, metric, ours, reference, tool, tol=0.0):
    ok = (abs(ours - reference) <= tol) if isinstance(ours, (int, float)) else ours == reference
    rows.append({"dataset": dataset, "metric": metric, "variantscope": ours, "reference": reference,
                 "reference_tool": tool, "match": bool(ok)})


def bcftools_checks(path: Path):
    try:
        from pysam import bcftools
    except ImportError:
        print("pysam not installed: skipping bcftools stats", file=sys.stderr)
        return
    sn, tstv = {}, None
    for line in bcftools.stats(str(path)).splitlines():
        f = line.split("\t")
        if f[0] == "SN":
            sn[f[2].rstrip(":")] = int(f[3])
        elif f[0] == "TSTV":
            tstv = (int(f[2]), int(f[3]))
    r = scan(str(path), Filters(keep_monomorphic=True))
    s = popgen.summary_counts(r.alleles, r.sites)
    ds, tool = path.name, "bcftools stats"
    add(ds, "records", s["records"], sn["number of records"], tool)
    add(ds, "SNV sites", s["snv_sites"], sn["number of SNPs"], tool)
    add(ds, "multiallelic sites", s["multiallelic_sites"], sn["number of multiallelic sites"], tool)
    add(ds, "multiallelic SNV sites", s["multiallelic_snv_sites"], sn["number of multiallelic SNP sites"], tool)
    add(ds, "transitions", s["ts"], tstv[0], tool)
    add(ds, "transversions", s["tv"], tstv[1], tool)
    t = r.alleles.groupby("site")["type"].agg(set)
    indel_sites = int(t.map(lambda x: bool(x & {"INS", "DEL"})).sum())
    other_sites = int(t.map(lambda x: "SV" in x or x == {"COMPLEX"}).sum())
    add(ds, "indel + other sites", indel_sites + other_sites, sn["number of indels"] + sn["number of others"], tool,
        tol=max(2, 0.001 * sn["number of indels"]))


def allel_checks(path: Path):
    try:
        import allel
    except ImportError:
        print("scikit-allel not installed: skipping Fst / π checks", file=sys.stderr)
        return
    panel = read_panel(PANEL)
    r = scan(str(path), panel=panel)
    a = r.alleles
    ds, tool = path.name, "scikit-allel"
    cs = allel.read_vcf(str(path), fields=["samples", "variants/POS", "variants/ALT", "variants/REF",
                                           "calldata/GT", "variants/is_snp", "variants/numalt"], alt_number=1)
    snp = cs["variants/is_snp"] & (cs["variants/numalt"] == 1)
    gt = allel.GenotypeArray(cs["calldata/GT"][snp])
    pos = cs["variants/POS"][snp]
    samples = list(cs["samples"])
    sub = {g: [i for i, s in enumerate(samples) if panel[s]["superpopulation"] == g] for g in r.groups}
    ac = {g: gt.count_alleles(subpop=idx, max_allele=1) for g, idx in sub.items()}
    ours = popgen.pairwise_fst(a, r.groups)[0]
    for g1, g2 in (("AFR", "EUR"), ("EAS", "EUR"), ("AFR", "EAS")):
        num, den = allel.hudson_fst(ac[g1], ac[g2])
        ok = np.isfinite(num) & np.isfinite(den)
        ref = float(np.sum(num[ok]) / np.sum(den[ok]))
        add(ds, f"Hudson Fst {g1}-{g2}", round(float(ours.loc[g1, g2]), 6), round(ref, 6), tool, tol=1e-6)
    lo, hi = int(a["pos"].min()), int(a["pos"].max())
    gs = popgen.group_summary(a, r.groups, r.sample_stats, hi - lo + 1).set_index("group")
    for g in ("AFR", "EUR"):
        pi = allel.sequence_diversity(pos, ac[g], start=lo, stop=hi) * 1000
        add(ds, f"π per kb {g}", round(float(gs.loc[g, "pi_per_kb"]), 6), round(float(pi), 6), tool, tol=1e-6)
    g = "EUR"
    ref_d = float(allel.tajima_d(ac[g], pos=pos, start=lo, stop=hi))
    bs = a[(a["type"] == "SNV") & ~a["multiallelic"]]
    p, n = bs[f"AF_{g}"], bs[f"AN_{g}"]
    seg = (p > 0) & (p < 1)
    pi_sum = float((2 * p * (1 - p) * n / (n - 1))[seg].sum())
    add(ds, f"Tajima's D {g}", round(popgen.tajima_d(pi_sum, int(seg.sum()), int(n[seg].median())), 6),
        round(ref_d, 6), tool, tol=1e-6)


def main() -> int:
    for f in FILES:
        if f.exists():
            print(f"· {f.name}", file=sys.stderr)
            bcftools_checks(f)
    for f in (FILES[0], FILES[2]):
        if f.exists():
            allel_checks(f)
    df = pd.DataFrame(rows)
    out = HERE / "docs" / "validation.tsv"
    out.parent.mkdir(exist_ok=True)
    df.to_csv(out, sep="\t", index=False)
    print(df.to_string(index=False))
    print(f"\n{int(df['match'].sum())} of {len(df)} checks match → {out}")
    return 0 if df["match"].all() else 1


if __name__ == "__main__":
    raise SystemExit(main())
