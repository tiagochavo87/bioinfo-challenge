"""The four commands: profile, compare, tm and protein. Each writes tables, figures and a report."""
from __future__ import annotations

import gzip
import platform
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from . import analysis as A
from . import plots as P
from . import scales as S
from .core import Proteome, formula, half_life, local_instability, tm_runs, window_profile
from .report import Report
from .seqio import Records, read_any, read_table, records_from_table, sha256


def _versions() -> dict:
    import matplotlib
    import scipy
    return {"proteinstability": __version__, "python": platform.python_version(), "numpy": np.__version__,
            "scipy": scipy.__version__, "pandas": pd.__version__, "matplotlib": matplotlib.__version__}


def _meta(inputs: dict, params: dict, command: str) -> dict:
    files = {}
    for k, v in inputs.items():
        for i, p in enumerate(v if isinstance(v, (list, tuple)) else [v]):
            if p and Path(p).is_file():
                files[k if not isinstance(v, (list, tuple)) else f"{k}[{i}]"] = {"path": str(p), "sha256": sha256(p)}
    return {"command": command, "inputs": files, "parameters": params, "versions": _versions(),
            "date": time.strftime("%Y-%m-%d %H:%M:%S")}


def write_tsv(df: pd.DataFrame, path: Path) -> Path:
    """Tab-separated, Unix line endings on every platform, gzip if the name ends in .gz."""
    path = Path(path)
    text = df.to_csv(sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    if path.suffix == ".gz":
        with gzip.GzipFile(path, "wb", compresslevel=6, mtime=0) as fh:
            fh.write(text.encode("utf-8"))
    else:
        path.write_bytes(text.encode("utf-8"))
    return path


def _label(path: str) -> str:
    name = Path(path).name
    for suf in (".gz", ".fasta", ".fa", ".faa", ".fas", ".tsv", ".txt"):
        if name.endswith(suf):
            name = name[: -len(suf)]
    return name


@dataclass
class Options:
    ph: float = 7.0
    pka: str = "bjellqvist"
    hydropathy: str = "kd"
    min_length: int = 1
    plots: bool = True
    name: str | None = None
    command: str = ""
    log: object = print


def _profile_records(rec: Records, o: Options) -> tuple[pd.DataFrame, pd.DataFrame]:
    prot = Proteome(rec.seqs)
    df = prot.table(rec.ids, rec.names, ph=o.ph, pka=o.pka, hydropathy=o.hydropathy)
    if any(rec.organisms):
        df.insert(2, "organism", rec.organisms)
    if any(rec.genes):
        df.insert(2, "gene", rec.genes)
    return df, prot.composition()


def _params(o: Options) -> dict:
    return {"ph": o.ph, "pka_set": o.pka, "hydropathy_scale": o.hydropathy, "min_length": o.min_length,
            "instability_cutoff": 40, "membrane_window": 19, "membrane_threshold": 1.6}


# =========================================================================================== profile

def run_profile(path: str, outdir: str, o: Options) -> dict:
    t0 = time.time()
    rec = read_any(path, o.min_length)
    o.log(f"{len(rec):,} proteins read from {path}")
    df, comp = _profile_records(rec, o)
    o.log(f"indices computed in {time.time() - t0:.1f} s")
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(df, out / "proteins.tsv.gz")
    write_tsv(pd.concat([df[["id"]], comp.round(3)], axis=1), out / "composition.tsv.gz")
    summ = A.summarize(df)
    corr = A.index_correlations(df)
    drv = A.instability_drivers(df, comp)
    memb = A.membrane_vs_soluble(df)
    pooled = pd.Series((comp.to_numpy() * df.length.to_numpy()[:, None]).sum(0) / df.length.sum(), index=comp.columns)
    write_tsv(drv, out / "instability_drivers.tsv")
    name = o.name or _label(path)
    figs = {}
    if o.plots:
        pl = out / "plots"
        figs["gel"] = P.virtual_gel(df, pl / "virtual_gel.png", f"Theoretical 2-D gel · {name}")
        figs["dist"] = P.distributions(df, pl / "distributions.png")
        figs["drivers"] = P.instability_drivers(drv, pl / "instability_drivers.png")
        figs["corr"] = P.index_heatmap(corr, pl / "index_correlations.png")
        figs["comp"] = P.composition_bars(pooled, pl / "composition.png", f"Amino acid composition · {name}")
    cols = ["id", "name", "length", "mw", "pi", "instability", "aliphatic", "gravy", "tm_segments"]
    cols = [c for c in cols if c in df]
    rep = Report(f"ProteinStability · {name}", f"{summ['proteins']:,} proteins, {summ['residues']:,} residues")
    rep.tiles = [(f"{summ['proteins']:,}", "proteins"),
                 (f"{summ['median_mw_kda']:.1f} kDa", "median molecular weight"),
                 (f"{summ['median_pi']:.2f}", f"median pI · {summ['acidic_fraction']:.0%} acidic"),
                 (f"{summ['unstable_fraction']:.0%}", "instability index ≥ 40"),
                 (f"{summ['median_gravy']:+.3f}", "median GRAVY"),
                 (f"{summ['membrane_fraction']:.0%}", "with a hydrophobic segment")]
    rep.h2("1. The proteome on a theoretical 2-D gel")
    rep.text("Each dot is one protein at its computed isoelectric point and molecular weight; colour shows the "
             "instability index (green below Guruprasad's 40 cut-off, red above).")
    if "gel" in figs:
        rep.figure(figs["gel"])
    rep.h2("2. Distributions")
    if summ["acidic_mode"] and summ["basic_mode"]:
        rep.text(f"pI peaks near {summ['acidic_mode']:.1f} and {summ['basic_mode']:.1f}; few proteins sit near "
                 f"physiological pH. {summ['unstable_fraction']:.0%} of the proteins have an instability index of 40 "
                 f"or more and would be called unstable.")
    if "dist" in figs:
        rep.figure(figs["dist"])
    rep.h2("3. What drives the instability index")
    rep.text("The index sums dipeptide weights fitted on 44 proteins in 1990. Correlating it with each residue's "
             "percentage shows which compositions it rewards and which it penalises.")
    if "drivers" in figs:
        rep.figure(figs["drivers"])
    rep.table(drv.head(10))
    if "corr" in figs:
        rep.figure(figs["corr"])
    rep.h2("4. Membrane-like vs soluble proteins")
    rep.text("Proteins with at least one 19-residue window of mean Kyte-Doolittle hydropathy above 1.6 "
             "(transmembrane helices, but also signal peptides and some buried cores).")
    rep.table(memb)
    rep.h2("5. Extremes")
    for lab, col, asc in [("Highest instability index", "instability", False), ("Lowest instability index", "instability", True),
                          ("Most acidic", "pi", True), ("Most basic", "pi", False),
                          ("Most hydrophobic (GRAVY)", "gravy", False)]:
        rep.text(lab)
        rep.table(df.sort_values(col, ascending=asc)[cols].head(8))
    if "comp" in figs:
        rep.h2("6. Composition")
        rep.figure(figs["comp"])
    if rec.replaced or summ["nonstandard_proteins"]:
        rep.note(f"{summ['nonstandard_proteins']} protein(s) contain U, O, B, Z, J or X; {rec.replaced} other "
                 "character(s) were read as X. ExPASy conventions apply (see README).")
    rep.note("Tables: proteins.tsv.gz (every index for every protein), composition.tsv.gz, instability_drivers.tsv.")
    rep.meta = _meta({"proteins": path}, _params(o), o.command)
    data = {"summary": summ, "index_correlations": corr.round(4).to_dict(), "membrane_vs_soluble": memb.to_dict("records")}
    rep.write(out, "proteinstability_report", data)
    return data["summary"]


# =========================================================================================== compare

def run_compare(paths: list[str], outdir: str, o: Options, meta_path: str | None = None, trait: str | None = None,
                min_family: int = 8) -> dict:
    meta = pd.read_csv(meta_path, sep="\t") if meta_path else None
    if meta is not None and "key" not in meta.columns:
        raise ValueError(f"{meta_path}: needs a 'key' column matching the file names (e.g. ecoli for ecoli.fasta.gz)")
    if trait and (meta is None or trait not in meta.columns):
        raise ValueError(f"--trait {trait}: column not found in --meta")
    tables, comps = {}, {}
    for p in paths:
        key = _label(p)
        if key in tables:
            raise ValueError(f"two inputs are both called {key}")
        rec = read_any(p, o.min_length)
        tables[key], comps[key] = _profile_records(rec, o)
        o.log(f"{key}: {len(rec):,} proteins")
    if len(tables) < 2:
        raise ValueError("compare needs at least two proteomes")
    per = A.per_proteome(tables, meta)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(per, out / "proteomes.tsv")
    pooled = A.composition_by_proteome(comps, tables)
    write_tsv(pooled.round(4).reset_index(names="proteome"), out / "composition_by_proteome.tsv")
    allp = pd.concat([t.assign(proteome=k) for k, t in tables.items()], ignore_index=True)
    write_tsv(allp, out / "proteins.tsv.gz")
    cor = fam = fs = None
    if trait:
        cor = A.trait_correlations(per, trait)
        write_tsv(cor, out / "trait_correlations.tsv")
        fam = A.shared_families(tables, per.set_index("proteome")[trait], min_family)
        if len(fam):
            fs = A.family_summary(fam)
            write_tsv(fam, out / "families.tsv.gz")
            write_tsv(fs, out / "family_summary.tsv")
    figs = {}
    if o.plots:
        pl = out / "plots"
        figs["box"] = P.indices_by_proteome(tables, per, pl / "indices_by_proteome.png", trait)
        figs["ridges"] = P.pi_ridges(tables, per, pl / "pi_landscape.png", trait)
        figs["comp"] = P.composition_heatmap(pooled, per, pl / "composition_heatmap.png", trait)
        if trait:
            figs["trend"] = P.trait_trends(per, cor, pl / "trait_trends.png", trait)
            if fs is not None:
                figs["fam"] = P.family_rhos(fam, fs, pl / "shared_families.png")
    n = sum(len(t) for t in tables.values())
    rep = Report(o.name or f"ProteinStability · {len(tables)} proteomes",
                 f"{n:,} proteins" + (f", ordered by {trait}" if trait else ""))
    rep.tiles = [(str(len(tables)), "proteomes"), (f"{n:,}", "proteins")]
    if cor is not None:
        best = cor.iloc[0]
        rep.tiles.append((f"ρ = {best.spearman_rho:+.2f}", f"strongest: {best['index']} vs {trait}"))
    if fs is not None:
        top = fs.iloc[0]
        rep.tiles.append((f"{int(top.families_rising)}/{int(top.families)}", f"families where {top['index']} rises"))
    rep.h2("1. Proteome by proteome")
    rep.table(per.round(4))
    if "box" in figs:
        rep.figure(figs["box"])
    if "ridges" in figs:
        rep.figure(figs["ridges"])
    if cor is not None:
        rep.h2(f"2. Which indices follow {trait}")
        rep.text("Spearman correlation between the proteome medians and the trait. The right-hand column names the "
                 "study that proposed the index as a signature of growth temperature, where there is one.")
        rep.table(cor.drop(columns=["column"]))
        if "trend" in figs:
            rep.figure(figs["trend"])
    if fs is not None:
        rep.h2("3. Same protein family, different host")
        rep.text(f"Proteome medians mix protein functions. Families with the same Swiss-Prot name in at least "
                 f"{min_family} proteomes ({fam.family.nunique()} families) compare like with like: for each family "
                 "and index, ρ is computed across the proteomes that have it, and a sign test asks whether rises "
                 "outnumber falls.")
        rep.table(fs.drop(columns=["column"]))
        if "fam" in figs:
            rep.figure(figs["fam"])
    rep.h2("4. Composition")
    if "comp" in figs:
        rep.figure(figs["comp"])
    rep.note("Tables: proteomes.tsv, proteins.tsv.gz, composition_by_proteome.tsv" +
             (", trait_correlations.tsv, families.tsv.gz, family_summary.tsv" if trait else "") + ".")
    rep.meta = _meta({"proteomes": paths, "meta": meta_path}, {**_params(o), "trait": trait, "min_family": min_family},
                     o.command)
    data = {"proteomes": per.to_dict("records"),
            "trait_correlations": cor.to_dict("records") if cor is not None else None,
            "family_summary": fs.to_dict("records") if fs is not None else None}
    rep.write(out, "proteinstability_compare", data)
    return {"proteomes": len(tables), "proteins": n, "top": cor.iloc[0].to_dict() if cor is not None else None}


# =========================================================================================== tm

def run_tm(path: str, outdir: str, o: Options, tm_col: str = "tm", group: str = "organism", folds: int = 5) -> dict:
    rows = read_table(path)
    if not rows or tm_col not in rows[0] or "sequence" not in rows[0]:
        raise ValueError(f"{path}: needs 'id', 'sequence' and '{tm_col}' columns")
    rows = [r for r in rows if r[tm_col] not in ("", "NA", "nan") and len(r["sequence"]) >= max(o.min_length, 2)]
    rec = records_from_table(rows)
    prot = Proteome(rec.seqs)
    df = prot.table(rec.ids, ph=o.ph, pka=o.pka, hydropathy=o.hydropathy)
    comp = prot.composition()
    df["tm"] = [float(r[tm_col]) for r in rows]
    if group in rows[0]:
        df[group] = [r[group] for r in rows]
    else:
        group = None
    o.log(f"{len(df):,} proteins with a melting temperature")
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(df, out / "proteins_tm.tsv.gz")
    cor = A.tm_correlations(df, group)
    sv = A.stable_vs_unstable(df, group)
    res = A.residue_tm_correlations(df, comp, group)
    models = {}
    for g, sub in (df.groupby(group) if group else [("all", df)]):
        if len(sub) >= 10 * folds:
            models[g] = A.tm_model(sub.reset_index(drop=True), comp.loc[sub.index].reset_index(drop=True), folds)
    write_tsv(cor, out / "tm_correlations.tsv")
    write_tsv(sv, out / "stable_vs_unstable.tsv")
    write_tsv(res.round(4).reset_index(names="residue"), out / "residue_tm_correlations.tsv")
    scores = pd.DataFrame([{"organism": g, "predictor": k, "cv_r2": v["r2"], "cv_spearman": v["spearman"]}
                           for g, m in models.items() for k, v in m["scores"].items()])
    write_tsv(scores, out / "tm_models.tsv")
    figs = {}
    if o.plots:
        pl = out / "plots"
        figs["bins"] = P.tm_by_instability(df, sv, pl / "tm_by_instability.png")
        figs["corr"] = P.tm_correlation_heatmap(cor, pl / "tm_correlations.png")
        if models:
            figs["pred"] = P.tm_prediction(df, models, pl / "tm_prediction.png")
        figs["res"] = P.residue_tm_heatmap(res, pl / "residue_tm.png")
    ii = cor[cor.column == "instability"]
    rep = Report(o.name or "ProteinStability · sequence indices vs measured melting temperature",
                 f"{len(df):,} proteins" + (f" from {df[group].nunique()} organisms" if group else ""))
    rep.tiles = [(f"{len(df):,}", "proteins with a Tm")]
    for _, r in sv.iterrows():
        rep.tiles.append((f"{r['difference (C)']:+.1f} °C", f"{r.organism}: stable − unstable median Tm"))
    rep.h2("1. Proteins called stable vs unstable")
    rep.text("Guruprasad et al. proposed that an instability index of 40 or more marks a protein as unstable. "
             "If the index measured resistance to heat, proteins above 40 should melt at lower temperatures.")
    rep.table(sv)
    if "bins" in figs:
        rep.figure(figs["bins"])
    rep.h2("2. Every index against Tm")
    rep.text("Spearman ρ, and ρ after removing the effect of protein length (longer proteins melt earlier in "
             "these experiments).")
    if "corr" in figs:
        rep.figure(figs["corr"])
    rep.table(cor.drop(columns=["column"]))
    if models:
        rep.h2("3. How much of Tm can sequence composition predict?")
        rep.text(f"Ridge regression on the 20 residue percentages plus log length, {folds}-fold cross-validated, "
                 "compared with each single index in a linear model.")
        rep.table(scores)
        if "pred" in figs:
            rep.figure(figs["pred"])
    rep.h2("4. Residues and heat resistance")
    if "res" in figs:
        rep.figure(figs["res"])
    rep.note("Tables: proteins_tm.tsv.gz, tm_correlations.tsv, stable_vs_unstable.tsv, tm_models.tsv, "
             "residue_tm_correlations.tsv.")
    rep.meta = _meta({"table": path}, {**_params(o), "tm_column": tm_col, "group": group, "folds": folds}, o.command)
    data = {"stable_vs_unstable": sv.to_dict("records"), "correlations": cor.to_dict("records"),
            "models": scores.to_dict("records")}
    rep.write(out, "proteinstability_tm", data)
    return {"proteins": len(df), "instability_rho": ii.set_index("organism").spearman_rho.round(3).to_dict()}


# =========================================================================================== protein

def protein_text(seq: str, row: pd.Series, name: str) -> list[tuple[str, str]]:
    hl = half_life(seq)
    f = formula(seq)
    nneg, npos = seq.count("D") + seq.count("E"), seq.count("R") + seq.count("K")
    items = [("Number of amino acids", f"{len(seq)}"), ("Molecular weight (average)", f"{row.mw:.2f} Da"),
             ("Monoisotopic mass", f"{row.mw_mono:.4f} Da"), ("Theoretical pI", f"{row.pi:.2f}"),
             ("Negatively charged residues (Asp + Glu)", str(nneg)),
             ("Positively charged residues (Arg + Lys)", str(npos)),
             ("Formula", f or "– (ambiguous residues)")]
    ch = [c for c in row.index if c.startswith("charge_ph")][0]
    items.append((f"Net charge at pH {ch[9:]}", f"{row[ch]:+.2f}"))
    if row.ext_reduced == 0 and row.ext_cystines == 0:
        items.append(("Extinction coefficient (280 nm)", "no Trp, Tyr or Cys: not visible at 280 nm"))
    else:
        items.append(("Ext. coefficient, all Cys paired", f"{row.ext_cystines:.0f} M⁻¹cm⁻¹ · Abs 0.1 % = {row.abs01_cystines:.3f}"))
        items.append(("Ext. coefficient, all Cys reduced", f"{row.ext_reduced:.0f} M⁻¹cm⁻¹ · Abs 0.1 % = {row.abs01_reduced:.3f}"))
    for k, v in hl.items():
        items.append((f"Half-life, {k}", v))
    items += [("Instability index", f"{row.instability:.2f} ({'stable' if row.instability < 40 else 'unstable'})"),
              ("Aliphatic index", f"{row.aliphatic:.2f}"), ("GRAVY", f"{row.gravy:.3f}"),
              ("Aromaticity", f"{row.aromaticity:.3f}"),
              ("Hydrophobic segments (KD window 19 > 1.6)", str(int(row.tm_segments))),
              ("IVYWREL fraction", f"{row.ivywrel:.3f}"), ("CvP bias", f"{row.cvp_bias:+.1f} %")]
    return items


def run_protein(path: str | None, outdir: str, o: Options, ids: list[str] | None = None, sequence: str | None = None,
                ii_window: int = 30) -> dict:
    if sequence:
        from .seqio import clean
        s, _ = clean(sequence)
        rec = Records(ids=["sequence"], names=[""], organisms=[""], genes=[""], seqs=[s])
    else:
        rec = read_any(path)
        if ids:
            want = {i.upper() for i in ids}
            keep = [i for i, (a, g) in enumerate(zip(rec.ids, rec.genes)) if a.upper() in want or g.upper() in want]
            if not keep:
                raise KeyError(f"none of {', '.join(ids)} found in {path} (matched against ids and GN= gene names)")
            rec = rec.subset(keep)
        elif len(rec) > 20:
            raise ValueError(f"{path} has {len(rec):,} proteins: pick some with --id, or use `profile`")
    df, _ = _profile_records(rec, o)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(df, out / "proteins.tsv")
    rep = Report(o.name or ("ProteinStability · " + ", ".join(rec.ids[:4]) + (" …" if len(rec) > 4 else "")),
                 "ProtParam-style card for each protein")
    cards = []
    for i, seq in enumerate(rec.seqs):
        row = df.iloc[i]
        title = f"{rec.ids[i]} {rec.names[i]}".strip()
        items = protein_text(seq, row, title)
        rep.h2(title)
        rep.table(pd.DataFrame(items, columns=["property", "value"]), max_rows=60)
        if o.plots:
            prof = {"kd9": window_profile(seq, S.HYDROPATHY["kd"], 9), "kd19": window_profile(seq, S.HYDROPATHY["kd"], 19),
                    "tm": tm_runs(seq), "instability": local_instability(seq, ii_window), "ii_window": ii_window}
            ph = np.linspace(0, 14, 281)
            one = Proteome([seq])
            q = np.array([one.charge(v, o.pka)[0] for v in ph])
            safe = "".join(c if c.isalnum() else "_" for c in rec.ids[i])[:40]
            rep.figure(P.protein_card(seq, row, prof, (ph, q), out / "plots" / f"protein_{safe}.png", title))
        cards.append({"id": rec.ids[i], "properties": dict(items), "hydrophobic_segments": tm_runs(seq)})
    rep.meta = _meta({"sequences": path}, {**_params(o), "ii_window": ii_window}, o.command)
    rep.write(out, "proteinstability_protein", {"proteins": cards})
    return {"proteins": len(rec), "cards": cards}
