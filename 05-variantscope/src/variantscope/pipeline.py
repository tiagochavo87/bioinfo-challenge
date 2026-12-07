"""`stats` and `filter`: run the scan, compute summaries, write tables, figures and the report."""
from __future__ import annotations

import hashlib
import platform
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__, popgen
from .io import open_writer, read_panel
from .report import Report
from .scan import Filters, ScanResult, scan


@dataclass
class StatsOptions:
    filters: Filters = field(default_factory=Filters)
    panel: str | None = None
    group_by: str = "superpopulation"
    groups: list[str] | None = None
    samples: list[str] | None = None
    reference: str | None = None
    window: int = 50000
    highlight: list[tuple[str, int, int]] = field(default_factory=list)
    focus: list[str] = field(default_factory=list)
    plots: bool = True
    name: str | None = None
    command: str = ""
    log: object = print


def sha256(path: str) -> str | None:
    p = Path(path)
    if not p.exists():
        return None
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_sample_list(text: str | None) -> list[str] | None:
    """Comma-separated names, or a file with one sample per line."""
    if not text:
        return None
    p = Path(text)
    if p.exists():
        with open(p, encoding="utf-8") as fh:
            return [ln.split()[0] for ln in fh if ln.strip() and not ln.startswith("#")]
    return [s.strip() for s in text.split(",") if s.strip()]


def _versions() -> dict:
    import matplotlib
    return {"variantscope": __version__, "python": platform.python_version(), "numpy": np.__version__,
            "pandas": pd.__version__, "matplotlib": matplotlib.__version__}


def _span(res: ScanResult) -> tuple[int, int]:
    f = res.alleles
    if f.empty:
        return 0, 0
    return int(f["pos"].min()), int(f["pos"].max())


def run_stats(vcf: str, outdir: str | Path, o: StatsOptions) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    log = o.log
    panel = read_panel(o.panel) if o.panel else None
    log(f"reading {vcf} …")
    res = scan(vcf, o.filters, panel=panel, group_by=o.group_by, samples=o.samples, groups_keep=o.groups,
               reference=o.reference, log=log)
    if res.alleles.empty:
        raise ValueError("no variant left after filtering")
    a, sites, ss, groups = res.alleles, res.sites, res.sample_stats, res.groups
    name = o.name or Path(vcf.rstrip("/")).name.split(".vcf")[0]
    reg = o.filters.region
    lo, hi = (reg[1], reg[2]) if reg and reg[2] < 2**31 - 1 else _span(res)
    length = max(1, hi - lo + 1)
    summary = popgen.summary_counts(a, sites)
    spec = popgen.spectrum(a)
    sub12 = popgen.substitutions12(a)
    ctx = popgen.contexts96(a) if res.reference_used else None
    ind = popgen.indel_lengths(a)
    gt = res.has_genotypes
    cnt = gt or res.info_counts
    win = popgen.windows(a, groups if cnt else [], o.window, lo, hi)

    tables: dict[str, pd.DataFrame] = {"spectrum": spec, "substitutions": sub12, "indel_lengths": ind,
                                       "windows": win}
    if ctx is not None:
        tables["contexts96"] = ctx
    tstv_filter = popgen.tstv_by_filter(a)
    if len(tstv_filter) > 1:
        tables["tstv_by_filter"] = tstv_filter
    focus = popgen.focus_table(a, o.focus, groups if cnt else [])
    if not focus.empty:
        tables["focus"] = focus
    pcs, var = None, []
    if cnt:
        afs = popgen.af_spectrum(a, groups)
        tables["af_spectrum"] = afs
        tables["sfs_folded"] = popgen.sfs(a)
        gsum = popgen.group_summary(a, groups, ss, length)
        tables["groups"] = gsum
        if gt:
            tables["samples"] = ss
        if len(groups) > 1:
            fst_mat, fst_long = popgen.pairwise_fst(a, groups)
            tables["fst"] = fst_long
            fst_mat.to_csv(out / "fst_matrix.tsv", sep="\t", float_format="%.5f")
            top = popgen.top_differentiated(a, groups)
            tables["top_differentiated"] = top
            tables["private_shared"] = popgen.private_shared(a, groups)
        if gt and res.pca_matrix is not None and res.pca_matrix.shape[0] >= 10 and len(res.samples) >= 4:
            pcs, var = popgen.pca(res.pca_matrix, res.samples, res.sample_groups)
            tables["pca"] = pcs
    for k, df in tables.items():
        df.to_csv(out / f"{k}.tsv", sep="\t", index=False, float_format="%.6g")
    a.to_csv(out / "alleles.tsv.gz", sep="\t", index=False, float_format="%.6g")
    funnel = pd.DataFrame({"step": list(res.funnel), "records": list(res.funnel.values())})

    # --- figures
    figs: dict[str, Path] = {}
    if o.plots:
        from . import plots as P
        pdir = out / "plots"
        figs["overview"] = P.overview(summary, spec, pdir / "overview.png")
        if ctx is not None:
            figs["contexts96"] = P.contexts96(ctx, pdir / "contexts96.png")
        figs["indels"] = P.indel_lengths(ind, pdir / "indel_lengths.png")
        figs["qual"] = P.qual_filter(sites, dict(res.filter_counts), pdir / "qual_filter.png", o.filters.min_qual)
        if len(win) > 1:
            figs["density"] = P.density(win, groups if cnt else [], pdir / "density.png", o.highlight)
        if cnt:
            figs["af"] = P.af_spectrum(tables["af_spectrum"], pdir / "af_spectrum.png")
            if gt:
                figs["samples"] = P.sample_boxes(ss, groups, pdir / "samples.png")
            if pcs is not None:
                figs["pca"] = P.pca_plot(pcs, var, groups, pdir / "pca.png", res.pca_matrix.shape[0])
            if len(groups) > 1:
                figs["fst"] = P.fst_heatmap(fst_mat, pdir / "fst.png")
                if not tables["top_differentiated"].empty:
                    figs["top"] = P.top_diff(tables["top_differentiated"], groups, pdir / "top_differentiated.png")
            if res.vaf_samples:
                figs["vaf"] = P.vaf_hist(a, res.vaf_samples, pdir / "vaf.png")

    # --- validation against the file's own INFO tags (1000 Genomes ships AF and <SUPERPOP>_AF)
    checks = []
    if gt and "info_AF" in a and not o.samples and not o.groups and o.filters.max_missing is None:
        d = (a["AF"] - a["info_AF"]).abs()
        checks.append({"tag": "AF", "alleles": int(d.notna().sum()), "max_abs_diff": float(d.max())})
    for g in groups:
        if gt and f"info_{g}_AF" in a:
            d = (a[f"AF_{g}"] - a[f"info_{g}_AF"]).abs()
            checks.append({"tag": f"{g}_AF", "alleles": int(d.notna().sum()), "max_abs_diff": float(d.max())})
    check_df = pd.DataFrame(checks)

    # --- report
    rg = f"{reg[0]}:{reg[1]:,}-{reg[2]:,}" if reg and reg[2] < 2**31 - 1 else \
        f"{a['chrom'].iloc[0]}:{lo:,}-{hi:,}"
    rep = Report(title=f"VariantScope · {name}",
                 subtitle=f"{rg} · {len(res.samples):,} samples · {len(groups)} group(s) by {res.group_by}")
    tstv = summary.get("ts_tv")
    rep.tiles = [(f"{summary['records']:,}", "variant sites"), (f"{summary['snv_sites']:,}", "SNV sites"),
                 (f"{summary['indel_sites']:,}", "indel sites"),
                 (f"{tstv:.2f}" if tstv else "–", "Ts/Tv"),
                 (f"{summary['multiallelic_sites']:,}", "multiallelic sites")]
    if gt:
        rep.tiles.append((f"{len(res.samples):,}", "samples"))
    if cnt:
        rep.tiles.append((f"{(a['AC'] == 1).sum() / len(a) * 100:.0f}%", "singletons"))
    rep.h2("What was read")
    rep.table(funnel)
    rep.note("Each line is one reason a record was dropped, in the order the filters run; 'kept' records "
             "feed everything below. Counts are VCF records (sites), not ALT alleles.")
    rep.h2("Variant types and substitutions")
    if "overview" in figs:
        rep.figure(figs["overview"])
    rep.table(pd.DataFrame([summary]).T.reset_index().rename(columns={"index": "metric", 0: "value"}))
    rep.note("Ts/Tv counts every SNV ALT allele, as bcftools stats does. Whole-genome human data sit near 2.0–2.1; "
             "much lower values point to false-positive calls (random errors give Ts/Tv ≈ 0.5), exomes run near "
             "3.0 because coding CpG sites are transition-rich.")
    if "contexts96" in figs:
        rep.figure(figs["contexts96"])
        mism = int((a["context"] == "REF_MISMATCH").sum())
        n_ctx = int(ctx["count"].sum())
        cpg = int(ctx.loc[ctx["channel"].str.endswith("[C>T]G"), "count"].sum())
        summary["cpg_transition_fraction"] = cpg / n_ctx if n_ctx else None
        rep.text(f"{cpg:,} of {n_ctx:,} SNVs ({cpg / max(1, n_ctx) * 100:.1f}%) are C>T at CpG sites (N[C>T]G), the "
                 "4 tallest red bars: methylated cytosines deaminate to thymine about ten times faster than other "
                 "bases mutate, which is also why Ts/Tv is above 2.")
        rep.note(f"Context taken from the reference FASTA; {mism} SNVs whose REF base disagrees with the FASTA "
                 "were left out (wrong genome build if this is large).")
    rep.h2("Indels")
    if "indels" in figs:
        rep.figure(figs["indels"])
    fs = int(ind.loc[ind["frameshift"], "count"].sum()) if not ind.empty else 0
    tot = int(ind["count"].sum()) if not ind.empty else 0
    rep.text(f"{tot:,} simple insertion/deletion alleles; {fs:,} ({fs / max(1, tot) * 100:.0f}%) change the length "
             "by a number of bases that is not a multiple of 3 (frameshift if they fall in a coding exon).")
    rep.h2("QUAL and FILTER")
    if "qual" in figs:
        rep.figure(figs["qual"])
    if "tstv_by_filter" in tables:
        rep.table(tables["tstv_by_filter"].round(3))
        rep.note("Ts/Tv split by FILTER value: calls removed by the filters usually have a lower Ts/Tv, the "
                 "signature of sequencing errors, which are closer to random (Ts/Tv ≈ 0.5).")
    if "density" in figs:
        rep.h2("Along the chromosome")
        rep.figure(figs["density"])
        rep.note("π: average pairwise differences per kb from biallelic SNVs (unbiased 2p(1−p)·n/(n−1)). "
                 "Tajima's D < 0 means an excess of rare variants (growth or a recent sweep), > 0 an excess of "
                 "intermediate ones (balancing selection or population structure). Single windows are noisy.")
    if "focus" in tables:
        rep.h2("Variants of interest")
        rep.table(tables["focus"].round(4))
    if cnt:
        rep.h2("Allele frequencies")
        if "af" in figs:
            rep.figure(figs["af"])
        rep.table(tables["af_spectrum"])
        if res.info_counts:
            rep.note("Sites-only VCF: allele counts read from the INFO tags AC/AN (and AC_<group>/AN_<group>), "
                     "so there are no per-sample statistics or PCA.")
    if gt:
        rep.h2("Samples")
        if "samples" in figs:
            rep.figure(figs["samples"])
        cols = ["group", "nonref_sites", "het", "hom_alt", "missing_rate", "het_hom_ratio", "ts_tv", "singleton",
                "F_inbreeding"]
        rep.table(ss.groupby("group")[cols[1:]].median().reset_index().round(4))
        rep.note("Medians per group; the full table is samples.tsv. F compares each sample's homozygosity with "
                 "the expectation from its own group's allele frequencies (as PLINK --het does); it is only "
                 "meaningful over many sites, so treat it as a sanity check for a region of a few Mb.")
    if cnt:
        rep.h2("Groups compared")
        rep.table(tables["groups"].round(4))
        if "fst" in figs:
            rep.figure(figs["fst"])
            rep.note("Hudson's F_ST, ratio of averages over biallelic SNVs (Bhatia et al. 2013).")
        if "private_shared" in tables and not tables["private_shared"].empty:
            rep.table(tables["private_shared"])
            rep.note("Number of groups in which each ALT allele was seen: most alleles private to one group are rare.")
        if "top" in figs:
            rep.figure(figs["top"])
            rep.table(tables["top_differentiated"].round(4))
        if "pca" in figs:
            rep.figure(figs["pca"])
        if "vaf" in figs:
            rep.h2("Variant allele fraction")
            rep.figure(figs["vaf"])
    if not check_df.empty:
        rep.h2("Self-check against INFO tags")
        rep.table(check_df)
        rep.note("Frequencies recomputed from the genotypes, compared with the AF tags the file ships with "
                 "(1000 Genomes rounds them to 4 significant digits, so differences up to 5e-5 are rounding).")

    rep.meta = {"input": vcf, "sha256": sha256(vcf), "filters": o.filters.describe(), "panel": o.panel,
                "panel_sha256": sha256(o.panel) if o.panel else None, "group_by": res.group_by,
                "reference": o.reference,
                "reference_sha256": sha256(o.reference) if o.reference else None, "window_bp": o.window, "command": o.command, "versions": _versions(),
                "argv": sys.argv[1:]}
    data = {"summary": summary, "funnel": res.funnel, "filters_seen": dict(res.filter_counts),
            "groups": tables.get("groups", pd.DataFrame()).to_dict(orient="records"),
            "fst": tables.get("fst", pd.DataFrame()).to_dict(orient="records"),
            "top_differentiated": tables.get("top_differentiated", pd.DataFrame()).head(10).to_dict(orient="records"),
            "pca_variance": var, "tstv_by_filter": tables.get("tstv_by_filter", pd.DataFrame()).to_dict(
                orient="records"), "focus": tables.get("focus", pd.DataFrame()).to_dict(orient="records"), "info_checks": checks, "spectrum": spec.to_dict(orient="records"),
            "region": rg, "samples": len(res.samples)}
    rep.write(out, "variantscope_report", data)
    return {**data, "outdir": str(out)}


def run_filter(vcf: str, out_path: str | Path, o: StatsOptions) -> dict:
    panel = read_panel(o.panel) if o.panel else None
    w = open_writer(out_path)
    try:
        res = scan(vcf, o.filters, panel=panel, group_by=o.group_by, samples=o.samples, groups_keep=o.groups,
                   writer=w.write, log=o.log)
    finally:
        w.close()
    return {"funnel": res.funnel, "samples": len(res.samples), "out": str(out_path)}
