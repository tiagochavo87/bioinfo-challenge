"""Workflows: `rbh` (two proteomes, in depth) and `groups` (several proteomes, ortholog groups)."""
from __future__ import annotations

import itertools
import platform
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from . import groups as G
from . import plots
from .hits import HitFilter, apply_filter, merge_hsps, read_tabular
from .io import Proteome, read_proteome, write_fasta
from .rbh import best_hits, category_counts, classify, reciprocal_best_hits
from .report import Report
from .search import FIELDS, Backend, SearchOptions, get_backend
from .validate import read_truth_pairs, validate_by_label, validate_by_pairs

SWEEP = list(range(0, 95, 5))


@dataclass
class RunOptions:
    backend: str = "auto"
    search: SearchOptions = field(default_factory=SearchOptions)
    filt: HitFilter = field(default_factory=HitFilter)
    tie_tolerance: float = 0.0
    truth: str = "auto"            # auto | gene | product | none | path to a 2-column file of id pairs
    plots: bool = True
    hits_dir: Path | None = None   # reuse "<A>__vs__<B>.tsv" files from here instead of searching
    command: str = ""


@dataclass
class PairResult:
    a: Proteome
    b: Proteome
    pairs_ab: pd.DataFrame          # merged HSPs, before filters
    pairs_ba: pd.DataFrame
    filt_ab: pd.DataFrame           # after filters
    filt_ba: pd.DataFrame
    rbh: pd.DataFrame
    status_a: pd.DataFrame
    status_b: pd.DataFrame


# ------------------------------------------------------------------ search

def hits_name(a: str, b: str) -> str:
    return f"{a}__vs__{b}.tsv"


def run_search(pa: Proteome, pb: Proteome, backend: Backend, workdir: Path) -> tuple[Path, Path]:
    """Search both directions, then save the hits with real protein ids as <A>__vs__<B>.tsv."""
    workdir.mkdir(parents=True, exist_ok=True)
    fa, fb = workdir / f"{pa.name}.input.faa", workdir / f"{pb.name}.input.faa"
    map_a, map_b = write_fasta(pa, fa), write_fasta(pb, fb)
    out = []
    for (fq, mq), (fs, ms), (nq, ns) in [((fa, map_a), (fb, map_b), (pa.name, pb.name)),
                                         ((fb, map_b), (fa, map_a), (pb.name, pa.name))]:
        raw = workdir / f"{nq}__vs__{ns}.raw.tsv"
        print(f"  {backend.name}: {nq} -> {ns}", file=sys.stderr)
        backend.search(fq, fs, raw)
        df = read_tabular(raw, mq, ms) if raw.stat().st_size else pd.DataFrame(columns=FIELDS)
        dest = workdir / hits_name(nq, ns)
        df.to_csv(dest, sep="\t", header=False, index=False)
        raw.unlink()
        out.append(dest)
    for f in workdir.iterdir():            # database files are not needed any more
        if f.name.startswith((pa.name, pb.name)) and (".blastdb" in f.name or ".dockerdb" in f.name
                                                       or ".diamonddb" in f.name or f.suffix == ".faa"):
            f.unlink()
    return out[0], out[1]


def load_hits(path: Path, q: Proteome, s: Proteome) -> pd.DataFrame:
    df = read_tabular(path, qlen=q.table["length"].to_dict(), slen=s.table["length"].to_dict())
    unknown_q = set(df["qseqid"]) - set(q.ids)
    unknown_s = set(df["sseqid"]) - set(s.ids)
    if unknown_q or unknown_s:
        ex = sorted(unknown_q)[:3] + sorted(unknown_s)[:3]
        raise ValueError(f"{path}: {len(unknown_q)} query / {len(unknown_s)} subject ids are not in the proteomes "
                         f"(e.g. {ex}); was the search run on {q.name} vs {s.name}, in that order?")
    return df


# ------------------------------------------------------------------ core

def compute_pair(pa: Proteome, pb: Proteome, hsps_ab: pd.DataFrame, hsps_ba: pd.DataFrame,
                 filt: HitFilter, tie: float = 0.0) -> PairResult:
    pairs_ab, pairs_ba = merge_hsps(hsps_ab), merge_hsps(hsps_ba)
    fab, fba = apply_filter(pairs_ab, filt), apply_filter(pairs_ba, filt)
    rbh = reciprocal_best_hits(fab, fba, tie)
    sa = classify(pa.ids, fab, set(rbh["a"]), tie)
    sb = classify(pb.ids, fba, set(rbh["b"]), tie)
    return PairResult(pa, pb, pairs_ab, pairs_ba, fab, fba, rbh, sa, sb)


def choose_truth(truth: str, pa: Proteome, pb: Proteome) -> str:
    if truth != "auto":
        return truth
    frac = min((pa.table["gene"] != "").mean(), (pb.table["gene"] != "").mean())
    return "gene" if frac >= 0.3 else "product"


def validate(res: PairResult, truth: str):
    if truth == "none":
        return None, None
    if truth in {"gene", "product"}:
        return validate_by_label(res.rbh, res.a.table, res.b.table, truth)
    return validate_by_pairs(res.rbh, read_truth_pairs(truth), set(res.a.ids), set(res.b.ids))


def identity_sweep(res: PairResult, filt: HitFilter, tie: float, truth: str) -> pd.DataFrame:
    rows = []
    for t in SWEEP:
        f = HitFilter(filt.evalue, max(t, 0), filt.min_coverage)
        rbh = reciprocal_best_hits(apply_filter(res.pairs_ab, f), apply_filter(res.pairs_ba, f), tie)
        row = {"min_identity": t, "rbh_pairs": len(rbh)}
        if truth != "none":
            tmp = PairResult(res.a, res.b, res.pairs_ab, res.pairs_ba, res.filt_ab, res.filt_ba, rbh,
                             res.status_a, res.status_b)
            summ, _ = validate(tmp, truth)
            row.update(precision=summ["precision"], recall=summ["recall"])
        rows.append(row)
    return pd.DataFrame(rows)


def annotate(rbh: pd.DataFrame, pa: Proteome, pb: Proteome) -> pd.DataFrame:
    out = rbh.copy()
    out.insert(1, "gene_a", out["a"].map(pa.table["gene"]))
    out.insert(3, "gene_b", out["b"].map(pb.table["gene"]))
    out["product_a"] = out["a"].map(pa.table["product"])
    out["product_b"] = out["b"].map(pb.table["product"])
    return out


def nonreciprocal(status: pd.DataFrame, other_status: pd.DataFrame, own: Proteome, other: Proteome) -> pd.DataFrame:
    s = status[status["status"] == "best hit not reciprocal"].copy()
    back = other_status.set_index("id")["best_hit"]
    s["best_hit_gene"] = s["best_hit"].map(other.table["gene"])
    s["its_best_hit"] = s["best_hit"].map(back)
    s["its_best_hit_gene"] = s["its_best_hit"].map(own.table["gene"])
    s["gene"] = s["id"].map(own.table["gene"])
    s["product"] = s["id"].map(own.table["product"])
    return s[["id", "gene", "product", "best_hit", "best_hit_gene", "best_pident", "best_bitscore",
              "its_best_hit", "its_best_hit_gene"]].sort_values("best_bitscore", ascending=False)


def _meta(opts: RunOptions, proteomes: list[Proteome], backend_info: str) -> dict:
    import Bio
    return {"tool": f"orthologfinder {__version__}", "command": opts.command,
            "python": platform.python_version(), "biopython": Bio.__version__, "pandas": pd.__version__,
            "numpy": np.__version__, "search": backend_info,
            "parameters": {**opts.filt.as_dict(), "tie_tolerance": opts.tie_tolerance,
                           "search_evalue": opts.search.evalue, "max_targets": opts.search.max_targets,
                           "sensitive": opts.search.sensitive},
            "inputs": [{"name": p.name, "file": p.path.name, "format": p.source_format, "proteins": len(p),
                        "sha256": p.sha256} for p in proteomes]}


def obtain_hits(pa: Proteome, pb: Proteome, opts: RunOptions, outdir: Path,
                hits_ab: str | None = None, hits_ba: str | None = None,
                backend: Backend | None = None) -> tuple[pd.DataFrame, pd.DataFrame, str]:
    """Hits from explicit files, from --hits-dir, or from a fresh search (saved in outdir/search/)."""
    if hits_ab is None and opts.hits_dir is not None:
        cand = [Path(opts.hits_dir) / hits_name(pa.name, pb.name), Path(opts.hits_dir) / hits_name(pb.name, pa.name)]
        ab = next((c for c in (cand[0], Path(str(cand[0]) + ".gz")) if c.exists()), None)
        ba = next((c for c in (cand[1], Path(str(cand[1]) + ".gz")) if c.exists()), None)
        if ab and ba:
            hits_ab, hits_ba = str(ab), str(ba)
    if hits_ab and hits_ba:
        return (load_hits(Path(hits_ab), pa, pb), load_hits(Path(hits_ba), pb, pa),
                f"precomputed tabular hits ({Path(hits_ab).name}, {Path(hits_ba).name})")
    if hits_ab or hits_ba:
        raise ValueError("give both --hits-ab and --hits-ba (one search in each direction)")
    backend = backend or get_backend(opts.backend, opts.search)
    fab, fba = run_search(pa, pb, backend, outdir / "search")
    return load_hits(fab, pa, pb), load_hits(fba, pb, pa), backend.version()


# ------------------------------------------------------------------ rbh workflow

def run_rbh(path_a: str, path_b: str, outdir: str | Path, opts: RunOptions, name_a: str | None = None,
            name_b: str | None = None, hits_ab: str | None = None, hits_ba: str | None = None) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    pa, pb = read_proteome(path_a, name_a), read_proteome(path_b, name_b)
    if pa.name == pb.name:
        pb.name = pb.name + "_B"
    print(f"{pa.name}: {len(pa)} proteins · {pb.name}: {len(pb)} proteins", file=sys.stderr)
    h_ab, h_ba, binfo = obtain_hits(pa, pb, opts, outdir, hits_ab, hits_ba)
    res = compute_pair(pa, pb, h_ab, h_ba, opts.filt, opts.tie_tolerance)
    truth = choose_truth(opts.truth, pa, pb)
    vsum, vtab = validate(res, truth)
    sweep = identity_sweep(res, opts.filt, opts.tie_tolerance, truth)

    rbh = annotate(res.rbh, pa, pb)
    rbh.to_csv(outdir / "orthologs.tsv", sep="\t", index=False, float_format="%.4g")
    status = pd.concat([res.status_a.assign(proteome=pa.name), res.status_b.assign(proteome=pb.name)])
    status["gene"] = [ (pa if p == pa.name else pb).table["gene"].get(i, "") for p, i in zip(status["proteome"], status["id"])]
    status[["proteome", "id", "gene", "status", "best_hit", "best_pident", "best_bitscore", "n_best"]].to_csv(
        outdir / "protein_status.tsv", sep="\t", index=False, float_format="%.4g")
    sweep.to_csv(outdir / "identity_sweep.tsv", sep="\t", index=False, float_format="%.4g")
    if vtab is not None:
        vtab.to_csv(outdir / "validation.tsv", sep="\t", index=False)

    counts = {pa.name: category_counts(res.status_a), pb.name: category_counts(res.status_b)}
    unique = res.rbh[~res.rbh["tie"]]
    summary = {
        "proteins": {pa.name: len(pa), pb.name: len(pb)},
        "hits_after_filters": {f"{pa.name}->{pb.name}": len(res.filt_ab), f"{pb.name}->{pa.name}": len(res.filt_ba)},
        "rbh_pairs": int(len(res.rbh)), "rbh_unique": int(len(unique)), "rbh_tied": int(res.rbh["tie"].sum()),
        "status": counts,
        "fraction_with_ortholog": {pa.name: res.rbh["a"].nunique() / len(pa), pb.name: res.rbh["b"].nunique() / len(pb)},
        "rbh_identity": {"median": float(res.rbh["pident"].median()) if len(res.rbh) else None,
                         "mean": float(res.rbh["pident"].mean()) if len(res.rbh) else None},
        "gene_order_spearman": None,
        "validation": vsum,
    }

    figs = {}
    pos_unit = "position (kb)" if pa.table["start"].notna().all() and pb.table["start"].notna().all() else "gene index"
    pos_a = pa.table["start"] / 1000 if pos_unit.startswith("position") else pa.table["order"] + 1
    pos_b = pb.table["start"] / 1000 if pos_unit.startswith("position") else pb.table["order"] + 1
    if len(res.rbh) > 2:
        summary["gene_order_spearman"] = float(pd.Series(res.rbh["a"].map(pos_a).values).corr(
            pd.Series(res.rbh["b"].map(pos_b).values), method="spearman"))
    if opts.plots and len(res.rbh):
        pdir = outdir / "plots"
        best_a = best_hits(res.filt_ab, opts.tie_tolerance)
        figs["status"] = plots.status_bars(counts, pdir / "status.png")
        figs["idcov"] = plots.identity_coverage(best_a, set(zip(res.rbh["a"], res.rbh["b"])), pdir / "identity_coverage.png")
        figs["order"] = plots.gene_order(res.rbh, pos_a, pos_b, pa.name, pb.name, pdir / "gene_order.png", pos_unit)
        figs["lengths"] = plots.lengths(res.rbh, pa.name, pb.name, pdir / "lengths.png")
        figs["sweep"] = plots.threshold_sweep(sweep, pdir / "identity_sweep.png")

    # ---------------- report
    f = opts.filt
    rep = Report(f"OrthologFinder: {plots._pretty(pa.name)} vs {plots._pretty(pb.name)}",
                 f"Reciprocal Best Hits · E ≤ {f.evalue:g} · identity ≥ {f.min_identity:g}% · "
                 f"coverage ≥ {f.min_coverage:.0%} of both proteins · {binfo}")
    rep.tiles = [(f"{len(pa):,}", f"proteins in {pa.name}"), (f"{len(pb):,}", f"proteins in {pb.name}"),
                 (f"{len(res.rbh):,}", "RBH ortholog pairs"),
                 (f"{summary['fraction_with_ortholog'][pa.name]:.0%}", f"of {pa.name} with an ortholog"),
                 (f"{summary['rbh_identity']['median'] or 0:.1f}%", "median RBH identity")]
    if vsum and vsum.get("precision") == vsum.get("precision"):
        rep.tiles.append((f"{vsum['precision']:.1%}", f"precision vs {vsum['key']} reference"))
    rep.h2("What happened to each protein")
    rep.text("RBH: the two proteins are each other's best hit. Best hit not reciprocal: the protein's best hit "
             "prefers another protein (often a paralog, a fusion/fission or a fast-evolving copy). No hit: nothing "
             "passed the filters.")
    if "status" in figs:
        rep.figure(figs["status"])
    rep.table(pd.DataFrame([{"proteome": n, **c, "total": sum(c.values())} for n, c in counts.items()]))
    rep.h2("Ortholog pairs")
    rep.text(f"{len(res.rbh)} RBH pairs, {summary['rbh_tied']} of them among tied best hits (identical or "
             f"near-identical copies). Full table: orthologs.tsv.")
    rep.table(rbh[["a", "gene_a", "b", "gene_b", "pident", "evalue", "bitscore", "cov_a", "cov_b", "tie",
                   "product_a"]], max_rows=150)
    if figs:
        rep.h2("Identity and coverage")
        rep.figure(figs["idcov"])
        rep.h2("Gene order")
        rho = summary["gene_order_spearman"]
        rep.text(f"Each dot is an RBH pair placed by its position in both genomes. Diagonal runs are blocks of "
                 f"conserved gene order; breaks are rearrangements. Spearman ρ of positions: "
                 f"{rho:.2f}." if rho is not None else "Too few pairs for a gene-order test.")
        rep.figure(figs["order"])
        rep.h2("Protein lengths")
        rep.figure(figs["lengths"])
    rep.h2("Effect of the identity cut-off")
    rep.text("RBH needs no identity cut-off by itself; raising it removes divergent but genuine orthologs.")
    if "sweep" in figs:
        rep.figure(figs["sweep"])
    rep.table(sweep)
    if vsum:
        rep.h2("Validation against annotation")
        if vsum["key"] in {"gene", "product"}:
            rep.text(f"Reference: proteins with the same {vsum['key']} name in both annotations are assumed "
                     f"orthologous. Precision {vsum['precision']:.1%} ({vsum['match']} of "
                     f"{vsum['match'] + vsum['mismatch']} labelled RBH pairs agree); recall {vsum['recall']:.1%} "
                     f"({vsum['recovered_labels']} of {vsum['shared_labels']} shared names recovered).")
            mism = vtab[vtab["agreement"] == "mismatch"]
            if len(mism):
                rep.text("RBH pairs whose names disagree (check these by hand: renamed genes, paralogs or errors):")
                rep.table(mism)
            if vsum["missed_labels"]:
                rep.text("Shared names without an RBH pair: " + ", ".join(vsum["missed_labels"]))
        else:
            rep.text(f"Reference list: {vsum['reference_pairs']} pairs. Precision {vsum['precision']:.1%}, "
                     f"recall {vsum['recall']:.1%}.")
    nr = pd.concat([nonreciprocal(res.status_a, res.status_b, pa, pb).assign(direction=f"{pa.name}→{pb.name}"),
                    nonreciprocal(res.status_b, res.status_a, pb, pa).assign(direction=f"{pb.name}→{pa.name}")])
    nr.to_csv(outdir / "nonreciprocal.tsv", sep="\t", index=False, float_format="%.4g")
    if len(nr):
        rep.h2("Best hits that are not reciprocal")
        rep.text("its_best_hit is the protein that the partner prefers. When it shares the gene name, the query is "
                 "usually a second copy (paralog) of the same gene.")
        rep.table(nr, max_rows=60)
    rep.meta = _meta(opts, [pa, pb], binfo)
    rep.write(outdir, "orthologfinder_report", {"summary": summary})
    return summary


# ------------------------------------------------------------------ groups workflow

def run_groups(paths: list[str], outdir: str | Path, opts: RunOptions) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    proteomes = [read_proteome(p) for p in paths]
    names = [p.name for p in proteomes]
    if len(set(names)) != len(names):
        raise ValueError(f"proteome names must be unique (file names without extension): {names}")
    if len(proteomes) < 2:
        raise ValueError("give at least two proteomes")
    backend = None
    if opts.hits_dir is None:
        backend = get_backend(opts.backend, opts.search)
        opts.hits_dir = outdir / "search"
    rbh_tables, info, binfo = {}, [], "precomputed"
    for pa, pb in itertools.combinations(proteomes, 2):
        print(f"{pa.name} vs {pb.name}", file=sys.stderr)
        f_ab = Path(opts.hits_dir) / hits_name(pa.name, pb.name)
        f_ba = Path(opts.hits_dir) / hits_name(pb.name, pa.name)
        have = all(f.exists() or Path(str(f) + ".gz").exists() for f in (f_ab, f_ba))
        if not have and backend is None:
            backend = get_backend(opts.backend, opts.search)
        if have:
            h_ab, h_ba, binfo_pair = obtain_hits(pa, pb, opts, outdir)
        else:
            fab, fba = run_search(pa, pb, backend, Path(opts.hits_dir))
            h_ab, h_ba, binfo_pair = load_hits(fab, pa, pb), load_hits(fba, pb, pa), backend.version()
        binfo = binfo_pair if not binfo_pair.startswith("precomputed") else "precomputed tabular hits"
        res = compute_pair(pa, pb, h_ab, h_ba, opts.filt, opts.tie_tolerance)
        rbh_tables[(pa.name, pb.name)] = res.rbh
        info.append({"a": pa.name, "b": pb.name, "rbh_pairs": len(res.rbh),
                     "median_identity": float(res.rbh["pident"].median()) if len(res.rbh) else float("nan")})
    groups, members = G.ortholog_groups(rbh_tables, {p.name: p.ids for p in proteomes})
    pm = G.presence_matrix(groups, names)
    occ = G.occupancy_summary(groups, len(names))
    pairs = pd.DataFrame(info)

    # annotation of each group: most common gene / product label among its members
    ann = members.copy()
    lookup = {p.name: p.table for p in proteomes}
    ann["gene"] = [lookup[p]["gene"].get(i, "") for p, i in zip(ann["proteome"], ann["id"])]
    ann["product"] = [lookup[p]["product"].get(i, "") for p, i in zip(ann["proteome"], ann["id"])]

    def top_label(s: pd.Series) -> str:
        s = s[s != ""]
        return s.value_counts().index[0] if len(s) else ""
    lab = ann.groupby("group").agg(gene=("gene", top_label), product=("product", top_label))
    groups = groups.merge(lab, left_on="group", right_index=True, how="left")
    groups.to_csv(outdir / "ortholog_groups.tsv", sep="\t", index=False, float_format="%.3g")
    members.to_csv(outdir / "group_members.tsv", sep="\t", index=False)
    pm.to_csv(outdir / "presence_absence.tsv", sep="\t")
    pairs.to_csv(outdir / "pairwise_rbh.tsv", sep="\t", index=False, float_format="%.4g")
    core = groups[(groups["n_proteomes"] == len(names)) & groups["single_copy"]]
    core.to_csv(outdir / "core_single_copy.tsv", sep="\t", index=False, float_format="%.3g")

    mat_n = pd.DataFrame(np.nan, index=names, columns=names)
    mat_id = mat_n.copy()
    for r in info:
        mat_n.loc[r["a"], r["b"]] = mat_n.loc[r["b"], r["a"]] = r["rbh_pairs"]
        mat_id.loc[r["a"], r["b"]] = mat_id.loc[r["b"], r["a"]] = r["median_identity"]
    figs = {}
    if opts.plots:
        pdir = outdir / "plots"
        figs["occ"] = plots.occupancy(groups, len(names), pdir / "occupancy.png")
        figs["n"] = plots.pair_heatmap(mat_n, pdir / "pairwise_rbh.png", "RBH pairs between proteomes")
        figs["id"] = plots.pair_heatmap(mat_id, pdir / "pairwise_identity.png", "Median RBH identity (%)",
                                        fmt="{:.1f}")

    summary = {"proteomes": {p.name: len(p) for p in proteomes}, "groups": occ,
               "pairwise": info}
    rep = Report(f"OrthologFinder groups: {len(names)} proteomes",
                 f"Connected components of the pairwise RBH graph · E ≤ {opts.filt.evalue:g} · "
                 f"coverage ≥ {opts.filt.min_coverage:.0%} · {binfo}")
    rep.tiles = [(str(len(names)), "proteomes"), (f"{occ['groups_with_2plus_members']:,}", "ortholog groups (≥2 proteins)"),
                 (f"{occ['core_all_proteomes']:,}", f"groups in all {len(names)}"),
                 (f"{occ['core_single_copy']:,}", "single-copy core"), (f"{occ['singletons']:,}", "proteins without RBH")]
    rep.h2("Pairwise RBH")
    rep.table(pairs)
    if figs:
        rep.figure(figs["n"])
        rep.figure(figs["id"])
        rep.h2("Group occupancy")
        rep.figure(figs["occ"])
    rep.text("A group is single-copy when it holds at most one protein per proteome. density = fraction of all "
             "possible RBH links inside the group that were found (1 = every member is the RBH of every other).")
    rep.h2(f"Single-copy core ({len(core)} groups)")
    rep.table(core, max_rows=100)
    rep.h2("Largest groups")
    rep.table(groups[groups["size"] > 1].head(40))
    rep.meta = _meta(opts, proteomes, binfo)
    rep.write(outdir, "orthologfinder_groups", {"summary": summary})
    return summary
