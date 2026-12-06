"""Workflows: `evorate pairs` (orthologous genes between two annotated genomes) and `evorate align`
(all pairs of one codon alignment)."""
from __future__ import annotations

import platform
import re
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

from . import __version__
from . import plots
from .codon import genetic_code
from .io import (CDS, codon_align, encode, pair_table, read_alignment, read_cds, read_pairs, sha256, strip_stop,
                 translate)
from .methods import ml_gy94, ng86
from .report import Report
from .selection import Options, analyze_pair, classify, gene_class, primary, site_contributions, site_table, windows


@dataclass
class RunOptions:
    sel: Options = field(default_factory=Options)
    threads: int = 1
    window: int = 30
    step: int = 5
    window_max_ds: float | None = None
    plots: bool = True
    code: int | None = None
    command: str = ""


METHOD_NAMES = {"ng86": "Nei & Gojobori 1986", "lwl85": "Li, Wu & Luo 1985",
                "ml": "maximum likelihood, Goldman & Yang 1994 (F3x4)"}


def _meta(opts: RunOptions, inputs: list[Path], code: int) -> dict:
    import Bio
    return {"tool": f"evorate {__version__}", "command": opts.command, "python": platform.python_version(),
            "biopython": Bio.__version__, "numpy": np.__version__, "scipy": scipy.__version__,
            "pandas": pd.__version__,
            "parameters": {"methods": list(opts.sel.methods), "genetic_code": code, "bootstrap": opts.sel.bootstrap,
                           "seed": opts.sel.seed, "alpha": opts.sel.alpha, "min_dS": opts.sel.min_ds,
                           "saturation_dS": opts.sel.saturation, "window": opts.window, "step": opts.step},
            "inputs": [{"file": p.name, "sha256": sha256(p)} for p in inputs]}


def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("_") or "x"


def _job(args):
    F, code, sel = args
    return analyze_pair(F, genetic_code(code), sel)


def _run_all(Fs: list[np.ndarray], code: int, opts: RunOptions) -> list[dict]:
    jobs = [(F, code, opts.sel) for F in Fs]
    if opts.threads > 1 and len(jobs) > 1:
        with ProcessPoolExecutor(max_workers=opts.threads) as ex:
            return list(ex.map(_job, jobs, chunksize=max(1, len(jobs) // (4 * opts.threads))))
    return [_job(j) for j in jobs]


def _fmt(x, nd=3):
    return "–" if x is None or x != x else f"{x:.{nd}f}"


# ------------------------------------------------------------------ pairs of orthologous genes


def match_pairs(cds_a: list[CDS], cds_b: list[CDS], orthologs: str | None) -> tuple[list[tuple[CDS, CDS]], dict]:
    """Ortholog pairs from an OrthologFinder table (ids) or, without one, from shared gene names.

    Tied pairs (identical copies such as the chloroplast inverted repeat) are kept once per gene pair.
    """
    by_id_a = {c.id: c for c in cds_a}
    by_id_b = {c.id: c for c in cds_b}
    info = {"source": "", "input_pairs": 0, "kept": 0, "duplicate_copies_skipped": 0, "unknown_ids": []}
    pairs, seen = [], set()
    if orthologs:
        df = read_pairs(orthologs)
        info["source"] = Path(orthologs).name
        info["input_pairs"] = len(df)
        for _, r in df.iterrows():
            a, b = by_id_a.get(r["a"]), by_id_b.get(r["b"])
            if a is None or b is None:
                info["unknown_ids"].append(r["a"] if a is None else r["b"])
                continue
            key = (a.gene or a.id, b.gene or b.id) if str(r["tie"]).lower() == "true" else (a.id, b.id)
            if key in seen:
                info["duplicate_copies_skipped"] += 1
                continue
            seen.add(key)
            pairs.append((a, b))
    else:
        info["source"] = "shared gene names"
        first_b = {}
        for c in cds_b:
            if c.gene and c.gene not in first_b:
                first_b[c.gene] = c
        names_a = [c.gene for c in cds_a if c.gene]
        info["input_pairs"] = len(set(names_a) & set(first_b))
        for c in cds_a:
            if c.gene in first_b:
                if c.gene in seen:
                    info["duplicate_copies_skipped"] += 1
                    continue
                seen.add(c.gene)
                pairs.append((c, first_b[c.gene]))
    if info["unknown_ids"] and not pairs:
        raise ValueError("none of the ids in the ortholog table were found as protein_id in the GenBank files")
    info["kept"] = len(pairs)
    return pairs, info


def run_pairs(path_a: str, path_b: str, outdir: str | Path, opts: RunOptions, orthologs: str | None = None,
              name_a: str | None = None, name_b: str | None = None, window_genes: list[str] | None = None) -> dict:
    outdir = Path(outdir)
    (outdir / "alignments").mkdir(parents=True, exist_ok=True)
    pa, pb = Path(path_a), Path(path_b)
    name_a = name_a or re.sub(r"\.(gb|gbk|genbank|gbff)(\.gz)?$", "", pa.name)
    name_b = name_b or re.sub(r"\.(gb|gbk|genbank|gbff)(\.gz)?$", "", pb.name)
    cds_a, cds_b = read_cds(pa), read_cds(pb)
    code = opts.code or cds_a[0].table
    gc = genetic_code(code)
    pairs, pinfo = match_pairs(cds_a, cds_b, orthologs)
    if not pairs:
        raise ValueError("no ortholog pairs to analyse")

    meta_rows, Fs, encoded = [], [], {}
    name_count: dict[str, int] = {}
    for a, b in pairs:
        base = a.gene or b.gene or a.id
        name_count[base] = name_count.get(base, 0) + 1
    for a, b in pairs:
        s1, s2 = codon_align(a.seq, b.seq, gc)
        x, y = encode(s1, gc), encode(s2, gc)
        F = pair_table(x, y, gc.n)
        Fs.append(F)
        p1, p2 = translate(s1.replace("---", "NNN"), gc), translate(s2.replace("---", "NNN"), gc)
        ok = [(u, v) for u, v in zip(p1, p2) if u != "X" and v != "X"]
        gene = a.gene or b.gene or a.id
        if name_count[gene] > 1:          # e.g. a full gene and a fragment with the same name
            gene = f"{gene} ({a.id})"
        fname = _safe(f"{gene}__{a.id}__{b.id}") + ".fasta"
        (outdir / "alignments" / fname).write_text(f">{name_a}|{a.id}|{a.gene}\n{s1}\n>{name_b}|{b.id}|{b.gene}\n{s2}\n",
                                                   encoding="utf-8")
        encoded[gene] = (x, y)
        meta_rows.append(dict(gene=gene, gene_b=b.gene, id_a=a.id, id_b=b.id, product=a.product or b.product,
                              category=gene_class(gene), codons_a=len(strip_stop(a.seq, gc)) // 3,
                              codons_b=len(strip_stop(b.seq, gc)) // 3,
                              aa_identity=100 * sum(u == v for u, v in ok) / len(ok) if ok else np.nan,
                              alignment=f"alignments/{fname}", note="; ".join(n for n in (a.note, b.note) if n)))
    rows = _run_all(Fs, code, opts)
    df = pd.DataFrame([{**m, **r} for m, r in zip(meta_rows, rows)])
    df = classify(df, opts.sel)
    m = primary(df)
    df = df.sort_values("omega", ascending=False, na_position="last").reset_index(drop=True)
    df.to_csv(outdir / "genes.tsv", sep="\t", index=False, float_format="%.5g")

    # all genes together (concatenated alignment)
    Ftot = np.sum(Fs, axis=0)
    cat_ng = ng86(Ftot, gc)
    cat_ml = ml_gy94(Ftot, gc) if "ml" in opts.sel.methods else None
    ok = df[df["selection"].isin(["purifying", "positive", "not significant"])]
    by_cat = (ok.groupby("category")["omega"].agg(genes="count", median="median",
                                                  q1=lambda s: s.quantile(0.25), q3=lambda s: s.quantile(0.75))
              .sort_values("median").reset_index())
    by_cat.to_csv(outdir / "categories.tsv", sep="\t", index=False, float_format="%.4g")
    agree = method_agreement(df)

    summary = {
        "genome_a": name_a, "genome_b": name_b, "genetic_code": code, "pairs": pinfo,
        "genes_analysed": int(len(df)), "primary_method": m,
        "selection_counts": df["selection"].value_counts().to_dict(),
        "median_omega": float(ok["omega"].median()) if len(ok) else None,
        "concatenated": {"codons": cat_ng["codons"], "ng86_dN": cat_ng["dN"], "ng86_dS": cat_ng["dS"],
                         "ng86_omega": cat_ng["omega"],
                         **({"ml_dN": cat_ml["dN"], "ml_dS": cat_ml["dS"], "ml_omega": cat_ml["omega"],
                             "ml_kappa": cat_ml["kappa"]} if cat_ml else {})},
        "lowest_omega": ok.nsmallest(5, "omega")[["gene", "omega"]].to_dict("records"),
        "highest_omega": ok.nlargest(5, "omega")[["gene", "omega"]].to_dict("records"),
        "method_agreement": agree,
        "positive": df.loc[df["selection"] == "positive", "gene"].tolist(),
    }

    figs = {}
    wins = {}
    for g0 in (window_genes or []):
        # a repeated name (e.g. "ycf1 (NP_051117.1)") is matched by its bare name: the longest copy wins
        cands = [k for k in encoded if k == g0 or k.startswith(g0 + " (")]
        if not cands:
            continue
        g = max(cands, key=lambda k: int((encoded[k][0] >= 0).sum()))
        x, y = encoded[g]
        X = np.vstack([x, y])
        con = site_contributions(X, gc)
        w = windows(con, opts.window, opts.step)
        w.to_csv(outdir / f"windows_{_safe(g)}.tsv", sep="\t", index=False, float_format="%.5g")
        wins[g] = (w, site_table(con))
    if opts.plots:
        pdir = outdir / "plots"
        figs["rank"] = plots.omega_rank(df, pdir / "omega_by_gene.png", m)
        figs["scatter"] = plots.dn_ds_scatter(df, pdir / "dn_vs_ds.png", hue="category")
        if df["category"].nunique() > 1:
            figs["cats"] = plots.omega_by_category(df, pdir / "omega_by_category.png")
        if len([k for k in ("ng86", "lwl85", "ml") if f"{k}_omega" in df]) > 1:
            figs["methods"] = plots.method_comparison(df, pdir / "methods.png")
        for g, (w, st) in wins.items():
            figs[f"win_{g}"] = plots.window_plot(w, st, pdir / f"windows_{_safe(g)}.png",
                                                 f"{g}: {name_a} vs {name_b}", opts.window)

    rep = Report(f"EvoRate · {name_a} vs {name_b}",
                 f"dN/dS of {len(df)} orthologous genes · genetic code {code} · primary method: {METHOD_NAMES[m]}")
    cnt = summary["selection_counts"]
    rep.tiles = [(str(len(df)), "genes analysed"),
                 (_fmt(summary["median_omega"]), "median ω (dN/dS)"),
                 (_fmt(summary["concatenated"].get(f"{m}_omega")), "ω of all genes concatenated"),
                 (str(cnt.get("purifying", 0)), "purifying selection (q < %.2g)" % opts.sel.alpha),
                 (str(cnt.get("positive", 0)), "ω > 1 significant")]
    rep.h2("What the numbers mean")
    rep.text("dN = nonsynonymous substitutions per nonsynonymous site; dS = synonymous substitutions per synonymous "
             "site; ω = dN/dS. ω < 1: amino-acid changes were removed by purifying selection; ω ≈ 1: neutral; "
             "ω > 1: amino-acid changes were favoured (positive selection). A pairwise ω averages over all codons "
             "and the whole time since divergence, so a gene with a few positively selected sites usually still "
             "shows ω < 1.")
    rep.text(f"Selection call: likelihood-ratio test of ω = 1 ({'ML' if m == 'ml' else 'NG86 Z-test'}), "
             f"Benjamini-Hochberg q-values over all genes, q < {opts.sel.alpha}. Genes with fewer than one "
             f"synonymous difference or dS < {opts.sel.min_ds} are labelled 'too few synonymous changes': their ω "
             f"is a ratio over almost nothing.")
    rep.text(f"Pairs: {pinfo['kept']} from {pinfo['source']} ({pinfo['input_pairs']} input pairs, "
             f"{pinfo['duplicate_copies_skipped']} duplicate copies skipped).")
    if figs:
        rep.h2("ω gene by gene")
        rep.figure(figs["rank"])
        rep.h2("dN against dS")
        rep.figure(figs["scatter"])
        if "cats" in figs:
            rep.h2("ω by functional class")
            rep.figure(figs["cats"])
    rep.table(by_cat)
    cols = ["gene", "category", "codons", "aa_identity", "selection", "omega", "dN", "dS", "q",
            "ng86_omega", "ng86_omega_lo", "ng86_omega_hi", "lwl85_omega", "ml_kappa", "flags"]
    rep.h2("All genes")
    rep.text("omega/dN/dS: primary method. ng86_omega_lo/hi: 95 % codon-bootstrap interval of the NG86 ω. "
             "Full table with every method: genes.tsv; codon alignments: alignments/.")
    rep.table(df[[c for c in cols if c in df.columns]], max_rows=250)
    if "methods" in figs:
        rep.h2("Do the methods agree?")
        rep.text("; ".join(f"{k}: Spearman ρ = {v['spearman']:.3f}, median |Δω| = {v['median_abs_diff']:.4f}"
                           for k, v in agree.items()))
        rep.figure(figs["methods"])
    for g in wins:
        rep.h2(f"Sliding windows: {g}")
        rep.figure(figs.get(f"win_{g}", Path()))
    rep.meta = _meta(opts, [pa, pb] + ([Path(orthologs)] if orthologs else []), code)
    rep.write(outdir, "evorate_report", {"summary": summary})
    return summary


def method_agreement(df: pd.DataFrame) -> dict:
    out = {}
    have = [k for k in ("ng86", "lwl85", "ml") if f"{k}_omega" in df]
    for i, a in enumerate(have):
        for b in have[i + 1:]:
            d = df[[f"{a}_omega", f"{b}_omega"]].replace([np.inf, -np.inf], np.nan).dropna()
            if len(d) < 3:
                continue
            out[f"{a} vs {b}"] = {"genes": int(len(d)),
                                  "spearman": float(d.corr(method="spearman").iloc[0, 1]),
                                  "median_abs_diff": float((d.iloc[:, 0] - d.iloc[:, 1]).abs().median())}
    return out


# ------------------------------------------------------------------ one codon alignment, all pairs


def run_align(path: str, outdir: str | Path, opts: RunOptions, name: str | None = None) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    p = Path(path)
    name = name or re.sub(r"\.(fa|fasta|fas|fna|phy|phylip|nuc|txt)(\.gz)?$", "", p.name)
    code = opts.code or 1
    gc = genetic_code(code)
    names, seqs = read_alignment(p)
    X = np.vstack([encode(s, gc) for s in seqs])
    n_stop = int((X == -3).sum())
    pairs = [(i, j) for i in range(len(names)) for j in range(i)]
    Fs = [pair_table(X[i], X[j], gc.n) for i, j in pairs]
    rows = _run_all(Fs, code, opts)
    df = pd.DataFrame([{"seq_1": names[i], "seq_2": names[j], **r} for (i, j), r in zip(pairs, rows)])
    df = classify(df, opts.sel)
    m = primary(df)
    df.to_csv(outdir / "pairs.tsv", sep="\t", index=False, float_format="%.5g")
    mats = {}
    usable_mask = df["selection"].isin(["purifying", "positive", "not significant"]).values
    for k in ("omega", "dN", "dS"):
        M = pd.DataFrame(np.nan, index=names, columns=names)
        for (i, j), v, u in zip(pairs, df[k], usable_mask):
            if k != "omega" or u:          # ω of near-identical pairs is left blank
                M.iloc[i, j] = M.iloc[j, i] = v
        M.to_csv(outdir / f"{k}_matrix.tsv", sep="\t", float_format="%.5g")
        mats[k] = M

    # windows pool the usable pairs, optionally only the closely related ones (saturated pairs hide signal)
    use = df["selection"].isin(["purifying", "positive", "not significant"])
    if opts.window_max_ds is not None:
        use &= df["dS"] <= opts.window_max_ds
    wpairs = [pr for pr, u in zip(pairs, use) if u]
    if not wpairs:
        raise ValueError("no pair is usable for the sliding windows (try a larger --window-max-ds)")
    con = site_contributions(X, gc, wpairs)
    win = windows(con, opts.window, opts.step)
    win.to_csv(outdir / "windows.tsv", sep="\t", index=False, float_format="%.5g")
    sites = site_table(con)
    sites.to_csv(outdir / "sites.tsv", sep="\t", index=False, float_format="%.5g")
    Ftot = np.sum(Fs, axis=0)
    pooled = ng86(Ftot, gc)
    usable = df[df["selection"].isin(["purifying", "positive", "not significant"])]
    hot = win[win["omega"] > 1]
    summary = {
        "alignment": name, "sequences": len(names), "codons": int(X.shape[1]), "pairs": len(df),
        "stop_codons_masked": n_stop, "genetic_code": code, "primary_method": m,
        "selection_counts": df["selection"].value_counts().to_dict(),
        "median_omega": float(usable["omega"].median()) if len(usable) else None,
        "pairs_omega_gt_1": int((usable["omega"] > 1).sum()),
        "pooled_ng86": {"dN": pooled["dN"], "dS": pooled["dS"], "omega": pooled["omega"]},
        "window_pairs": len(wpairs), "window_max_dS": opts.window_max_ds,
        "windows_omega_gt_1": [f"{int(r.start)}-{int(r.end)}" for r in hot.itertuples()],
        "max_window": (win.loc[win["omega"].idxmax(), ["start", "end", "omega"]].to_dict()
                       if win["omega"].notna().any() else None),
        "method_agreement": method_agreement(df),
    }
    figs = {}
    if opts.plots:
        pdir = outdir / "plots"
        figs["heat"] = plots.omega_heatmap(mats["omega"], pdir / "omega_heatmap.png", m)
        figs["scatter"] = plots.dn_ds_scatter(df, pdir / "dn_vs_ds.png", hue="selection")
        figs["divergence"] = plots.omega_vs_divergence(df, pdir / "omega_vs_ds.png", m)
        figs["win"] = plots.window_plot(win, sites, pdir / "windows.png",
                                        f"{name}: {len(wpairs)} pairs pooled", opts.window)
        if len([k for k in ("ng86", "lwl85", "ml") if f"{k}_omega" in df]) > 1:
            figs["methods"] = plots.method_comparison(df, pdir / "methods.png")

    rep = Report(f"EvoRate · {name}", f"{len(names)} sequences × {X.shape[1]} codons · {len(df)} pairs · "
                                      f"genetic code {code} · primary method: {METHOD_NAMES[m]}")
    cnt = summary["selection_counts"]
    rep.tiles = [(str(len(df)), "pairs"), (_fmt(summary["median_omega"]), "median pairwise ω"),
                 (f"{summary['pairs_omega_gt_1']}", "pairs with ω > 1"),
                 (str(cnt.get("positive", 0)), "ω > 1 significant (q < %.2g)" % opts.sel.alpha),
                 (str(len(hot)), f"windows ({opts.window} codons) with ω > 1")]
    rep.h2("Pairwise ω")
    rep.text("Each cell is ω = dN/dS between two sequences. Pairs that are almost identical have too few "
             "synonymous differences for a ratio and are left blank.")
    if figs:
        rep.figure(figs["heat"])
        rep.figure(figs["scatter"])
        rep.h2("Does ω depend on how far apart the sequences are?")
        rep.text("Each dot is a pair. When ω falls as dS grows, the amino-acid changes are concentrated in recent "
                 "divergences (or synonymous sites are saturating in old ones), and the pooled ω of distant pairs "
                 "underestimates selection between close relatives.")
        rep.figure(figs["divergence"])
        rep.h2("Along the gene")
        sel_txt = (f"the {len(wpairs)} usable pairs with dS ≤ {opts.window_max_ds}" if opts.window_max_ds is not None
                   else f"the {len(wpairs)} usable pairs")
        rep.text(f"NG86 counts pooled over {sel_txt} in windows of {opts.window} codons (step "
                 f"{opts.step}). The lower panel shows the cumulative synonymous and nonsynonymous differences: "
                 "where the nonsynonymous curve climbs faster, amino-acid changes accumulate faster than silent ones. "
                 "Pairs share branches of the tree, so pooled windows are descriptive, not a test.")
        rep.figure(figs["win"])
    if len(hot):
        rep.table(hot[["start", "end", "Sd", "Nd", "pS", "pN", "omega"]])
    rep.h2("All pairs")
    cols = ["seq_1", "seq_2", "codons", "selection", "omega", "dN", "dS", "q", "ng86_omega", "ng86_omega_lo",
            "ng86_omega_hi", "lwl85_omega", "ml_kappa", "flags"]
    rep.table(df[[c for c in cols if c in df.columns]], max_rows=120)
    if "methods" in figs:
        rep.h2("Do the methods agree?")
        rep.figure(figs["methods"])
    rep.meta = _meta(opts, [p], code)
    rep.write(outdir, "evorate_report", {"summary": summary})
    return summary
