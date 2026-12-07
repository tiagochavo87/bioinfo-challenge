"""The six commands: inspect, contigs, annotation, variants, tidy and convert."""
from __future__ import annotations

import platform
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from . import contigs as C
from . import features as F
from . import plots as P
from . import tables as T
from . import translate as TR
from . import variants as V
from .io import has_crlf, open_text, save_text, sha256, sniff, stem, write_tsv
from .regions import GeneIndex, annotate
from .report import Report
from .seqs import Genome, scan_fasta

ISSUE_COLUMNS = ["severity", "code", "message", "count", "example"]


def _versions() -> dict:
    import Bio
    import matplotlib
    return {"biodataforge": __version__, "python": platform.python_version(), "numpy": np.__version__,
            "pandas": pd.__version__, "biopython": Bio.__version__, "matplotlib": matplotlib.__version__}


def _meta(files: dict, params: dict, command: str) -> dict:
    inputs = {}
    for k, v in files.items():
        for i, p in enumerate(v if isinstance(v, (list, tuple)) else [v]):
            if p and Path(p).is_file():
                key = k if not isinstance(v, (list, tuple)) else f"{k}[{i}]"
                inputs[key] = {"path": str(p), "sha256": sha256(p)}
    return {"command": command, "inputs": inputs, "parameters": params, "versions": _versions(),
            "date": time.strftime("%Y-%m-%d %H:%M:%S")}


@dataclass
class Options:
    plots: bool = True
    name: str | None = None
    command: str = ""
    allow_name_match: bool = False
    log: object = print


def issues_df(issues: list) -> pd.DataFrame:
    df = pd.DataFrame(issues, columns=ISSUE_COLUMNS)
    if len(df):
        df["_o"] = df.severity.map({"error": 0, "warning": 1, "info": 2})
        df = df.sort_values(["_o"], kind="stable").drop(columns="_o").reset_index(drop=True)
    return df


def labelled(items: list[str] | None) -> dict[str, str]:
    """['GRCh37=b37.fa', 'x.fa'] -> {'GRCh37': 'b37.fa', 'x': 'x.fa'}."""
    out = {}
    for it in items or []:
        if "=" in it and not Path(it).exists():
            lab, path = it.split("=", 1)
        else:
            lab, path = stem(it), it
        if lab in out:
            raise ValueError(f"label '{lab}' given twice; name them with LABEL=PATH")
        out[lab] = path
    return out


def _aliases(paths: list[str] | None) -> pd.DataFrame | None:
    if not paths:
        return None
    return pd.concat([C.read_aliases(p) for p in paths], ignore_index=True).fillna("")


def _fmt_int(n) -> str:
    return f"{int(n):,}"


# ======================================================================================================= inspect

def _fasta_usage(names) -> dict[str, int]:
    from .seqs import parse_region
    out: dict[str, int] = {}
    for n in names:
        reg = parse_region(n)
        k = reg[0] if reg else n
        out[k] = out.get(k, 0) + 1
    return out


def contig_usage(path, fmt: str) -> dict[str, int]:
    if fmt == "fasta":
        return _fasta_usage(scan_fasta(path).name)
    if fmt in F.READERS:
        return F.read_annotation(path, fmt).contig_usage()
    if fmt == "vcf":
        return V.read_vcf(path).contig_usage()
    return {}


def inspect_file(path) -> dict:
    path = Path(path)
    fmt = sniff(path)
    summary: dict = {"file": path.name, "format": fmt, "size_bytes": path.stat().st_size}
    issues: list = []
    usage: dict = {}
    if fmt != "empty" and has_crlf(path):
        issues.append(("info", "crlf", "Windows line endings (read fine here; some Unix tools choke)", 1, ""))
    if fmt == "fasta":
        df = scan_fasta(path)
        usage = _fasta_usage(df.name)
        protein = df.non_iupac.sum() > 0.05 * max(df.length.sum(), 1)
        lens = df.length.sort_values(ascending=False).to_numpy()
        n50 = int(lens[np.searchsorted(np.cumsum(lens), lens.sum() / 2)]) if len(lens) else 0
        summary.update({"kind": "protein" if protein else "nucleotide", "sequences": len(df),
                        "total_length": int(df.length.sum()), "min_length": int(df.length.min()),
                        "max_length": int(df.length.max()), "N50": n50,
                        "gc_percent": None if protein else round(float(
                            (df.gc_percent * (df.length - df.n_count)).sum() / max((df.length - df.n_count).sum(), 1)),
                            3),
                        "n_count": int(df.n_count.sum()),
                        "lowercase_percent": round(float((df.lowercase_percent * df.length).sum()
                                                         / max(df.length.sum(), 1)), 3),
                        "indexable_by_samtools": bool(df.attrs.get("indexable"))})
        dup = df.name[df.name.duplicated()].tolist()
        if dup:
            issues.append(("error", "duplicate_names", "sequence names used twice", len(dup), dup[0]))
        empty = df.name[df.length == 0].tolist()
        if empty:
            issues.append(("error", "empty_sequence", "sequences with no residues", len(empty), empty[0]))
        if not protein and df.non_iupac.sum():
            bad = df.name[df.non_iupac > 0].tolist()
            issues.append(("error", "non_iupac", "characters outside the IUPAC nucleotide code", int(df.non_iupac.sum()),
                           bad[0]))
        if not df.attrs.get("indexable") and not path.name.endswith(".gz"):
            issues.append(("warning", "line_width", "lines of unequal width: samtools faidx will refuse it", 1, ""))
        if summary["lowercase_percent"] > 0:
            issues.append(("info", "soft_masked", f"{summary['lowercase_percent']:.1f} % lower-case (soft-masked "
                           "repeats); digests and REF checks ignore case", 1, ""))
        if df.description.astype(bool).any():
            issues.append(("info", "descriptions", "headers carry a description after the name; tools use only "
                           "the first word", int(df.description.astype(bool).sum()), df.description.iloc[0][:60]))
    elif fmt == "fastq":
        n, bases, lmin, lmax, qmin, bad = 0, 0, 10 ** 9, 0, 255, 0
        with open_text(path) as fh:
            while True:
                h = fh.readline()
                if not h:
                    break
                s, p, q = fh.readline().strip(), fh.readline(), fh.readline().strip()
                if not h.startswith("@") or not p.startswith("+") or len(s) != len(q):
                    bad += 1
                n += 1
                bases += len(s)
                lmin, lmax = min(lmin, len(s)), max(lmax, len(s))
                if q:
                    qmin = min(qmin, min(map(ord, q)))
        summary.update({"reads": n, "bases": bases, "min_length": lmin if n else 0, "max_length": lmax,
                        "quality_encoding": "phred+33" if qmin < 59 else "phred+64 (old Illumina)"})
        if bad:
            issues.append(("error", "fastq_record", "records whose header, '+' line or quality length is wrong",
                           bad, ""))
    elif fmt in F.READERS:
        ann = F.read_annotation(path, fmt)
        usage = ann.contig_usage()
        types = ann.features.type.value_counts()
        summary.update({"features": len(ann.features), "feature_types": ", ".join(f"{k} {v}" for k, v in
                                                                                    types.head(8).items()),
                        "transcripts": len(ann.transcripts),
                        "coding_transcripts": sum(t.coding for t in ann.transcripts),
                        "genes": len({t.gene_id for t in ann.transcripts}), "contigs": len(usage)})
        pc = sum(t.phase_conflicts > 0 for t in ann.transcripts)
        if pc:
            ann.issues.append(("warning", "phase", "coding transcripts whose CDS phases disagree with the "
                               "segment lengths", pc, next(t.id for t in ann.transcripts if t.phase_conflicts)))
        ts = sum(t.trans_spliced for t in ann.transcripts)
        if ts:
            ann.issues.append(("info", "trans_spliced", "trans-spliced transcripts (pieces on both strands)", ts,
                               next(t.id for t in ann.transcripts if t.trans_spliced)))
        issues += ann.issues
        if fmt == "genbank":
            summary["sequences"] = len(ann.seqs)
            summary["total_length"] = sum(len(s) for s in ann.seqs.values())
    elif fmt == "vcf":
        v = V.read_vcf(path)
        usage = v.contig_usage()
        kinds: dict[str, int] = {}
        for r in v.records:
            for a in r.alts:
                k = V.allele_type(r.ref, a)
                kinds[k] = kinds.get(k, 0) + 1
        summary.update({"records": len(v.records), "samples": len(v.samples), "contigs": len(usage),
                        "alleles": ", ".join(f"{k} {n:,}" for k, n in sorted(kinds.items(), key=lambda x: -x[1])),
                        "fileformat": v.meta[0].split("=", 1)[-1] if v.meta else ""})
        issues += V.check_records(v)
    elif fmt == "table":
        raw, delim, iss = T.read_raw(path)
        _, iss2, cols = T.tidy_table(raw)
        summary.update({"rows": len(raw), "columns": raw.shape[1], "delimiter": {"\t": "tab"}.get(delim, delim)})
        issues += iss + iss2
    else:
        issues.append(("error", "format", "format not recognised", 1, ""))
    summary["errors"] = sum(1 for i in issues if i[0] == "error")
    summary["warnings"] = sum(1 for i in issues if i[0] == "warning")
    return {"summary": summary, "issues": issues, "usage": usage, "format": fmt}


def run_inspect(files: list[str], outdir, o: Options, fasta: list[str] | None = None,
                alias: list[str] | None = None) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    results = {}
    for f in files:
        o.log(f"inspecting {f}")
        results[f] = inspect_file(f)
    overview = pd.DataFrame([{k: r["summary"].get(k) for k in ("file", "format", "size_bytes", "errors", "warnings")}
                             | {"records": r["summary"].get("records") or r["summary"].get("sequences")
                                or r["summary"].get("features") or r["summary"].get("rows") or r["summary"].get("reads"),
                                "contigs": len(r["usage"]) or None} for r in results.values()])
    write_tsv(overview, outdir / "files.tsv")
    all_issues = pd.concat([issues_df(r["issues"]).assign(file=Path(f).name) for f, r in results.items()],
                           ignore_index=True)
    write_tsv(all_issues, outdir / "issues.tsv")
    fit = None
    refs = labelled(fasta)
    aliases = _aliases(alias)
    if refs:
        rows = []
        for lab, fa in refs.items():
            names = list(_fasta_usage(scan_fasta(fa).name))
            res = C.Resolver(names, aliases, allow_key=o.allow_name_match)
            for f, r in results.items():
                if not r["usage"] or Path(f) == Path(fa):
                    continue
                u = C.describe_usage(r["usage"], res)
                counts = u.groupby("found_by").records.sum().to_dict()
                tot = sum(counts.values())
                if counts.get(C.EXACT, 0) == tot:
                    verdict = "works as is"
                elif counts.get(C.MISSING, 0) == 0 and counts.get(C.KEY, 0) == 0:
                    verdict = "works after renaming (alias)"
                elif counts.get(C.MISSING, 0) == 0:
                    verdict = "names match only by guess (chr prefix / MT): prove it with `contigs`"
                else:
                    verdict = "contigs missing"
                rows.append({"file": Path(f).name, "fasta": lab, "contigs_used": len(u), "records": tot,
                             **{f"by_{k.replace('-', '_')}": counts.get(k, 0) for k in
                                (C.EXACT, C.ALIAS, C.KEY, C.MISSING)},
                             "unresolved": ", ".join(u.name[u.found_by.isin([C.KEY, C.MISSING])].head(6)),
                             "verdict": verdict})
        fit = pd.DataFrame(rows)
        write_tsv(fit, outdir / "contig_fit.tsv")
    title = o.name or f"Inspection of {len(files)} file(s)"
    plots = {}
    if o.plots and len(all_issues):
        plots["issues"] = P.issue_overview(all_issues, outdir / "plots" / "issues.png")
    findings = []
    ne, nw = int(overview.errors.sum()), int(overview.warnings.sum())
    findings.append(("good" if not ne else "bad", f"{len(files)} file(s) in {overview.format.nunique()} formats "
                     f"({', '.join(f'{k} {v}' for k, v in overview.format.value_counts().items())}): "
                     f"**{ne} errors, {nw} warnings**."))
    for r in all_issues[all_issues.severity.isin(["error", "warning"])].itertuples():
        findings.append(("bad" if r.severity == "error" else "warn",
                         f"`{r.file}`: {r.message} ({int(r.count):,}" + (f"; e.g. {r.example}" if str(r.example)
                                                                         not in ("", "nan", "''") else "") + ")."))
    if fit is not None and len(fit):
        for f, g in fit.groupby("file", sort=False):
            exact = list(g[g.verdict == "works as is"].fasta)
            alias_ok = list(g[g.verdict.str.startswith("works after")].fasta)
            guess = list(g[g.verdict.str.startswith("names match only")].fasta)
            none = (g.by_exact + g.by_alias + g.by_name_key).sum() == 0
            if exact:
                findings.append(("good", f"`{f}`: every contig name exists in **{', '.join(exact)}**"
                                 + (f"; on {', '.join(guess)} only by a name guess" if guess else "") + "."))
            elif alias_ok:
                findings.append(("good", f"`{f}`: fits **{', '.join(alias_ok)}** after renaming with the alias table."))
            elif guess:
                findings.append(("warn", f"`{f}`: its contigs match {', '.join(guess)} only by a name guess "
                                         "(chr22 / 22); prove the sequence with `contigs` or `variants`."))
            elif none:
                findings.append(("info", f"`{f}`: no contig in common with the references given (another genome)."))
            else:
                findings.append(("bad", f"`{f}`: some contigs are missing from every reference given."))
    rep = Report(title, "BioDataForge inspect · format sniffed from content, never from the extension",
                 meta=_meta({"files": files, "fasta": list(refs.values()), "alias": alias}, {}, o.command))
    rep.tiles = [(str(len(files)), "files"), (str(ne), "errors", "bad" if ne else "good"),
                 (str(nw), "warnings", "warn" if nw else "good")]
    rep.lead("A first look at any set of files before they enter a pipeline: what each one is (from its content, "
             "not its extension), whether it is internally consistent, and whether its contig names exist in the "
             "reference it will be used with.")
    rep.h2("Key findings")
    rep.findings(findings)
    rep.h2("Files")
    rep.table(overview)
    rep.figure(plots.get("issues"))
    if fit is not None and len(fit):
        rep.h2("Do the contig names fit the reference?")
        rep.text("Every contig named in each file looked up in each FASTA: by exact name, through an alias table "
                 "(two names, one sequence) or only by a name guess such as adding 'chr'. A name guess is not "
                 "evidence that the sequences agree.")
        rep.table(fit)
    for f, r in results.items():
        rep.h2(f"{Path(f).name} · {r['format']}")
        rep.table(pd.DataFrame([{"field": k, "value": v} for k, v in r["summary"].items()]))
        iss = issues_df(r["issues"])
        if len(iss):
            rep.table(iss)
        else:
            rep.note("No issues found.")
    rep.validation()
    rep.write(outdir, "biodataforge_inspect", {"files": {Path(f).name: {"summary": r["summary"],
                                                                         "issues": issues_df(r["issues"]).to_dict("records")}
                                                          for f, r in results.items()},
                                                "contig_fit": None if fit is None else fit.to_dict("records")})
    return {"files": len(files), "errors": int(overview.errors.sum()), "warnings": int(overview.warnings.sum()),
            "fit": None if fit is None else fit.to_dict("records")}


# ======================================================================================================= contigs

def run_contigs(fastas: list[str], outdir, o: Options, reference: str | None = None,
                check: list[str] | None = None) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    srcs = labelled(fastas)
    if len(srcs) < 1:
        raise ValueError("give at least one FASTA")
    tables = {}
    for lab, f in srcs.items():
        o.log(f"digesting {f}")
        tables[lab] = scan_fasta(f)
    labels = list(tables)
    reference = reference or labels[0]
    if reference not in tables:
        raise ValueError(f"--reference {reference} is not one of {labels}")
    comp = C.compare(tables)
    alias = C.alias_table(comp["sequences"], labels)
    per = pd.concat([t.drop(columns=[c for c in t.columns if c.startswith("fai_")]).assign(source=lab)
                     for lab, t in tables.items()], ignore_index=True)
    per = per[["source"] + [c for c in per.columns if c != "source"]]
    write_tsv(per, outdir / "contigs.tsv")
    write_tsv(comp["sequences"], outdir / "sequences.tsv")
    write_tsv(comp["names"], outdir / "names.tsv")
    write_tsv(comp["pairs"], outdir / "pairs.tsv")
    write_tsv(alias, outdir / "alias.tsv")
    for lab, t in tables.items():
        if t.attrs.get("indexable") and len(labels) == 1:
            from .seqs import fai_text
            save_text(outdir / f"{lab}.fai", fai_text(t))
    src_summary = pd.DataFrame([{"source": lab, "file": Path(srcs[lab]).name, "sequences": len(t),
                                 "total_bp": int(t.length.sum()), "N": int(t.n_count.sum()),
                                 "lowercase_%": round(float((t.lowercase_percent * t.length).sum() / max(t.length.sum(), 1)), 2),
                                 "indexable": bool(t.attrs.get("indexable")),
                                 "identical_to_" + reference: int(t.sha512t24u.isin(tables[reference].sha512t24u).sum())}
                                for lab, t in tables.items()])
    names = comp["names"]
    danger = names[names.status.isin(["same name, different sequence", "name-key match, different sequence"])]
    danger = danger[danger.source < danger.other_source] if len(danger) else danger
    plots = []
    if o.plots and len(labels) > 1:
        plots.append(P.contig_grid(tables, reference, outdir / "plots" / "contig_grid.png",
                                   f"Contigs of {len(labels)} sources against {reference}"))
        if len(labels) > 2:
            plots.append(P.pair_matrix(comp["pairs"], labels, outdir / "plots" / "shared_sequences.png"))
    usage_rows = []
    for f in check or []:
        fmt = sniff(f)
        used = contig_usage(f, fmt)
        for lab in labels:
            res = C.Resolver(list(tables[lab].name), alias, allow_key=False)
            u = C.describe_usage(used, res)
            c = u.groupby("found_by").records.sum().to_dict()
            usage_rows.append({"file": Path(f).name, "format": fmt, "fasta": lab, "contigs_used": len(u),
                               "exact": c.get(C.EXACT, 0), "via_alias": c.get(C.ALIAS, 0),
                               "name_guess_only": c.get(C.KEY, 0), "missing": c.get(C.MISSING, 0)})
    usage = pd.DataFrame(usage_rows)
    if len(usage):
        write_tsv(usage, outdir / "file_usage.tsv")
    shared_all = int((comp["sequences"]["sources"] == len(labels)).sum())
    diffs, drift_items = _contig_differences(tables, srcs, danger, reference, o)
    if len(diffs):
        write_tsv(diffs, outdir / "differences.tsv")
        if o.plots:
            plots.append(P.drift(drift_items, outdir / "plots" / "drift.png"))
    if o.plots and len(labels) > 1:
        plots.append(P.length_gc(tables, outdir / "plots" / "length_gc.png"))
    findings = _contig_findings(tables, comp, danger, diffs, usage, reference)
    title = o.name or f"Contigs of {len(labels)} sequence sources"
    rep = Report(title, "BioDataForge contigs · sequences matched by GA4GH refget digest (sha512t24u) and MD5, "
                 "never by name", meta=_meta({"fasta": list(srcs.values()), "check": check or []},
                                              {"reference": reference}, o.command))
    rep.tiles = [(str(len(labels)), "sources"), (_fmt_int(len(comp["sequences"])), "distinct sequences"),
                 (_fmt_int(shared_all), "in every source", "good" if shared_all else ""),
                 (_fmt_int(len(diffs) if len(diffs) else len(danger)), "contigs whose name hides a different sequence",
                  "bad" if len(danger) else "good")]
    if len(diffs):
        rep.tiles.append((_fmt_int(int(diffs.indel_events.fillna(0).sum())), "indels that shift coordinates", "bad"))
    rep.lead("Two files that use the same contig name do not necessarily hold the same sequence, and two files "
             "with different names may hold identical ones. Here every sequence is identified by its content "
             "(the GA4GH refget digest and the MD5 used in SAM/CRAM headers), so names are compared only after "
             "the sequences are.")
    rep.h2("Key findings")
    rep.findings(findings)
    rep.h2("Sources")
    rep.table(src_summary)
    for p in plots:
        if p.stem in ("contig_grid", "shared_sequences", "length_gc"):
            rep.figure(p, {"contig_grid": f"Each row is one contig (by what its name means); each column a source. "
                           f"Green: same sequence and name as {reference}; blue: same sequence under another name; "
                           "red: a name that means the same contig, but the sequence differs.",
                           "shared_sequences": "Number (and share of the smaller set) of byte-identical sequences "
                           "between every pair of sources.",
                           "length_gc": "Identical sequences sit exactly on top of each other; a dot that moves "
                           "slightly is a different version of the contig."}[p.stem])
    if len(labels) > 1:
        rep.h2("Pairs")
        rep.table(comp["pairs"])
        rep.h2("Names that point to different sequences")
        if len(danger):
            rep.text("The same name, or names that any converter would treat as equivalent (chr1 / 1, chrM / MT), "
                     "for different sequences. Data placed on one of these contigs cannot be moved to the other "
                     "by renaming.")
            rep.table(danger, collapsed=len(danger) > 12)
        else:
            rep.note("None: every shared name refers to the same sequence.")
        if len(diffs):
            rep.h2("How the conflicting contigs differ")
            rep.text("Each pair was anchored by the 31-mers that occur once in both sequences; anchors with the same "
                     "offset form gap-free runs whose bases are compared one by one. A change of offset between "
                     "runs is an insertion or deletion: from there on, every coordinate (gene, variant, read "
                     "alignment) is shifted. Counts are alignment-free estimates; a dedicated aligner may place "
                     "indels in repeats a few bases differently.")
            for p in plots:
                if p.stem == "drift":
                    rep.figure(p, "Offset between the two versions along the contig. A flat line at 0 with red "
                               "ticks means substitutions only; every step moves all downstream coordinates.")
            rep.table(diffs)
        rep.h2("Alias table")
        rep.text("Names that denote the same sequence; pass `alias.tsv` to `--alias` of the other commands.")
        rep.table(alias.drop(columns=["sha512t24u"]), max_rows=60, collapsed=len(alias) > 20)
    if len(usage):
        rep.h2("Contig names used by other files")
        rep.text("Each file's contig names looked up in each FASTA. `exact` only means the name exists there; "
                 "it says nothing about whether the sequence is the one the file was made on (see Key findings).")
        rep.table(usage)
    rep.h2("Every sequence")
    rep.table(per.drop(columns=["description"]), max_rows=120, collapsed=True)
    rep.validation(("fasta",))
    rep.write(outdir, "biodataforge_contigs", {"findings": [t for _, t in findings],
                                               "sources": src_summary.to_dict("records"),
                                               "pairs": comp["pairs"].to_dict("records"),
                                               "conflicts": danger.to_dict("records"),
                                               "differences": diffs.to_dict("records"),
                                               "file_usage": usage.to_dict("records")})
    return {"sources": len(labels), "sequences": len(comp["sequences"]), "shared_by_all": shared_all,
            "conflicts": len(danger), "pairs": comp["pairs"], "differences": diffs}


def _contig_differences(tables, srcs, danger, reference, o):
    """Run seqdiff on every distinct pair of sequences that share a name (or name key) but not a digest."""
    from . import seqdiff
    from .seqs import read_fasta
    if not len(danger):
        return pd.DataFrame(), []
    dig = {(lab, n): d for lab, t in tables.items() for n, d in zip(t.name, t.sha512t24u)}
    pairs, seen = [], set()
    order = [reference] + [lab for lab in tables if lab != reference]
    rank = danger.assign(_r=[sorted((order.index(x), order.index(y))) for x, y in
                             zip(danger.source, danger.other_source)]).sort_values("_r", kind="stable")
    for r in rank.itertuples():
        a, b = (r.source, r.name), (r.other_source, r.other_name)
        if order.index(a[0]) > order.index(b[0]):
            a, b = b, a
        key = frozenset((dig.get(a), dig.get(b)))
        if key in seen:
            continue
        seen.add(key)
        pairs.append((a, b))
    pos = {(lab, n): i for lab, t in tables.items() for i, n in enumerate(t.name)}
    pairs.sort(key=lambda p: (order.index(p[0][0]), pos.get(p[0], 0)))
    need = {lab for p in pairs for lab, _ in p}
    seqs = {}
    for lab in need:
        o.log(f"comparing sequences of {lab}")
        seqs[lab] = read_fasta(srcs[lab])
    rows, items = [], []
    for (la, na), (lb, nb) in pairs:
        res = seqdiff.compare(seqs[la][na], seqs[lb][nb])
        rows.append({"source_a": la, "contig_a": na, "source_b": lb, "contig_b": nb,
                     **{k: v for k, v in res.items() if k not in ("runs", "substitution_positions")}})
        lab = f"{la} {na}  →  {lb} {nb}" if na != nb else f"{na}: {la} → {lb}"
        items.append((lab, res))
    return pd.DataFrame(rows), items


def _contig_findings(tables, comp, danger, diffs, usage, reference) -> list[tuple[str, str]]:
    out = []
    labels = list(tables)
    groups: dict[frozenset, list[str]] = {}
    for lab, t in tables.items():
        groups.setdefault(frozenset(t.sha512t24u), []).append(lab)
    for dset, members in groups.items():
        if len(members) > 1:
            naming = {tuple(sorted(tables[m].name)) for m in members}
            extra = (f", under {len(naming)} naming systems (e.g. "
                     + " / ".join(dict.fromkeys(tables[m].name.iloc[0] for m in members)) + "): "
                     "alias.tsv maps one to the other") if len(naming) > 1 else ", with the same names"
            what = f"the same {len(dset)} sequences" if len(dset) > 1 else "the same sequence"
            out.append(("good", f"**{', '.join(members)}** hold exactly {what} (identical digests){extra}."))
    group_of = {m: i for i, members in enumerate(groups.values()) for m in members}
    members_of = {i: members for i, members in enumerate(groups.values())}
    if len(danger):
        d2 = danger.assign(_ga=danger.source.map(group_of), _gb=danger.other_source.map(group_of))
        d2["_key"] = [tuple(sorted((x, y))) for x, y in zip(d2._ga, d2._gb)]
        for key, sub in d2.groupby("_key", sort=False):
            ga, gb = key
            ref_g = group_of[reference]
            if gb == ref_g:
                ga, gb = gb, ga
            names_a = ", ".join(members_of[ga])
            names_b = ", ".join(members_of[gb])
            dig = {(lab, nm): d for lab, t in tables.items() for nm, d in zip(t.name, t.sha512t24u)}
            n = len({dig[(r.source, r.name)] if r.source in members_of[gb] else dig[(r.other_source, r.other_name)]
                     for r in sub.itertuples()})
            how = ""
            if len(diffs):
                d = diffs[(diffs.source_a.map(group_of).isin([ga, gb])) & (diffs.source_b.map(group_of).isin([ga, gb]))]
                if len(d):
                    subs = int(d.substitutions.fillna(0).sum())
                    ind = int(d.indel_events.fillna(0).sum())
                    how = (f" Across them: **{subs:,} substitutions and {ind:,} insertions/deletions**; coordinates "
                           f"drift by up to {int(d.max_shift.fillna(0).max()):,} bp")
                    if d.first_difference.notna().any():
                        how += f", from position {int(d.first_difference.min()):,} on"
                    how += "."
            same = sub.status.str.startswith("same name").any()
            kind = "the same name" if same else "names any converter treats as equal (chrM / MT, chr1 / 1)"
            out.append(("bad", f"**{names_a}** and **{names_b}** use {kind} for {n} contig{'s' if n > 1 else ''} "
                               f"whose sequences differ.{how} Annotations or variants made on one cannot be used on "
                               "the other by renaming."))
    allseq = comp["sequences"]
    if len(labels) > 1:
        for lab in labels:
            col = allseq[lab].fillna("").astype(str) if lab in allseq else pd.Series(dtype=str)
            names = list(col[(allseq.sources == 1) & (col != "")])
            if len(danger):
                names = [n for n in names if not ((danger.source == lab) & (danger.name == n)).any()]
            if names:
                out.append(("info", f"**{lab}** has {len(names)} sequence{'s' if len(names) > 1 else ''} found in "
                                    f"no other source: {', '.join(names[:6])}."))
    if len(usage):
        conflicting = set()
        for r in danger.itertuples():
            conflicting.add(frozenset((r.source, r.other_source)))
        for f, u in usage.groupby("file"):
            fits = list(u[(u.missing == 0) & (u.name_guess_only == 0) & (u.via_alias == 0)].fasta)
            bad = [(x, y) for i, x in enumerate(fits) for y in fits[i + 1:] if frozenset((x, y)) in conflicting]
            if bad:
                x, y = bad[0]
                out.append(("warn", f"`{f}`: every contig name exists in both **{x}** and **{y}**, so a name check "
                                    "passes on both, but those sequences differ. Test which one it belongs to with "
                                    "`biodataforge annotation` (translation) or `variants` (REF concordance)."))
    if not out:
        out.append(("good", "Nothing to reconcile: one source, or every source agrees."))
    return out


# ======================================================================================================= annotation

def _proteins_ref(path: str | None) -> dict:
    """Protein FASTA as {id: sequence}; 'sp|P12345|NAME_X' headers are also reachable by each part."""
    if not path:
        return {}
    from .seqs import read_fasta
    out = {}
    for name, seq in read_fasta(path).items():
        for k in {name, *[p for p in name.split("|") if p]}:
            out.setdefault(k, seq.upper())
    return out


def run_annotation(annot: str, fastas: list[str] | None, outdir, o: Options, alias: list[str] | None = None,
                   code: int = 1, mito: int | None = None, plastid: int | None = None,
                   proteins: str | None = None) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ann = F.read_annotation(annot)
    o.log(f"{annot}: {len(ann.transcripts):,} transcripts ({ann.fmt})")
    refs = labelled(fastas)
    genomes: dict[str, Genome] = {}
    if not refs:
        if not ann.seqs:
            raise ValueError("give --fasta (the annotation carries no sequence)")
        genomes[stem(annot)] = Genome(ann.seqs, label=Path(annot).name)
    for lab, f in refs.items():
        o.log(f"loading {f}")
        genomes[lab] = Genome.from_fasta(f)
    aliases = _aliases(alias)
    reference = _proteins_ref(proteins)
    fit_rows, checks, maps = [], {}, []
    for lab, g in genomes.items():
        res = C.Resolver(g.names, aliases, allow_key=o.allow_name_match)
        used = ann.contig_usage()
        how = {c: res.resolve(c) for c in used}
        mapping = {c: t for c, (t, _) in how.items() if t}
        a2 = ann if all(c == t for c, t in mapping.items()) and len(mapping) == len(used) else F.rename(ann, mapping)
        df = TR.check_all(a2.transcripts, g, code, mito, plastid, reference=reference)
        checks[lab] = df
        counts = df.status.value_counts().to_dict()
        fit_rows.append({"fasta": lab, "contigs_used": len(used),
                         "contigs_found": len(mapping),
                         "found_by": ", ".join(sorted({h for _, h in how.values()})),
                         "coding_transcripts": len(df), **{s: counts.get(s, 0) for s in TR.STATUS_ORDER},
                         "ok_percent": round(100 * counts.get("ok", 0) / max(len(df), 1), 2),
                         "reference_identical": int((df.reference == "identical").sum()),
                         "reference_differs": int((df.reference == "differs").sum())})
        maps.append(pd.DataFrame([{"fasta": lab, "annotation_contig": c, "fasta_contig": t or "", "found_by": h}
                                  for c, (t, h) in how.items()]))
    fit = pd.DataFrame(fit_rows)
    best = fit.sort_values("ok_percent", ascending=False).iloc[0]
    primary = next(iter(genomes))
    df = checks[primary]
    if len(genomes) > 1:
        base = df.set_index("transcript_id").protein
        fit[f"same_protein_as_{primary}_%"] = [
            round(100 * float((checks[lab].set_index("transcript_id").protein.reindex(base.index) == base).mean()), 2)
            for lab in fit.fasta]
    write_tsv(fit, outdir / "assembly_fit.tsv")
    write_tsv(pd.concat(maps, ignore_index=True), outdir / "contig_map.tsv")
    write_tsv(df.drop(columns=["protein"]), outdir / "cds_check.tsv.gz")
    for lab, d in checks.items():
        if lab != primary:
            write_tsv(d.drop(columns=["protein"]), outdir / f"cds_check_{lab}.tsv.gz")
    faa = "".join(f">{r.transcript_id} gene={r.gene_name or r.gene_id} status={r.status.replace(' ', '_')} "
                  f"table={r.transl_table}\n{r.protein}\n" for r in df.itertuples() if r.protein)
    save_text(outdir / "proteins.faa", faa)
    write_tsv(F.transcript_table(ann), outdir / "transcripts.tsv.gz")
    phase = sum(t.phase_conflicts > 0 for t in ann.transcripts)
    if phase:
        ann.issues.append(("warning", "phase", "coding transcripts whose CDS phase column disagrees with the "
                           "segment lengths (translation here uses the first segment's phase only)", phase,
                           next(t.id for t in ann.transcripts if t.phase_conflicts)))
    iss = issues_df(ann.issues)
    write_tsv(iss, outdir / "issues.tsv")
    tt = F.transcript_table(ann)
    plots = {}
    if o.plots and len(df):
        plots["overview"] = P.annotation_overview(tt, outdir / "plots" / "annotation_overview.png",
                                                  f"{Path(annot).name} at a glance")
        if len(fit) > 1:
            plots["fit"] = P.status_bars(fit, outdir / "plots" / "assembly_fit.png",
                                         f"{Path(annot).name}: does it fit each sequence?")
            plots["agree"] = P.protein_agreement(fit, primary, outdir / "plots" / "protein_agreement.png")
        # every panel on the main FASTA's contig names, so the rows line up
        cmap = pd.concat(maps, ignore_index=True)
        to_primary = {}
        prim = cmap[cmap.fasta == primary].set_index("annotation_contig").fasta_contig.to_dict()
        for r in cmap.itertuples():
            if r.fasta_contig and prim.get(r.annotation_contig):
                to_primary[(r.fasta, r.fasta_contig)] = prim[r.annotation_contig]
        sub = {lab: checks[lab].assign(seqid=[to_primary.get((lab, c), c) for c in checks[lab].seqid])
               for lab in list(checks)[:3]}
        prim_lengths = {n: genomes[primary].span(n)[1] for n in genomes[primary].names}
        if len(prim_lengths) <= 60:
            plots["map"] = P.cds_map(sub, prim_lengths, outdir / "plots" / "cds_map.png",
                                     f"Every CDS of {Path(annot).name}, translated")
        if any((d.status == "internal stop").sum() >= 20 for d in checks.values()):
            plots["stops"] = P.stop_positions(checks, outdir / "plots" / "stop_positions.png")
    by_contig = df.groupby("seqid").status.value_counts().unstack(fill_value=0).reset_index()
    problems = df[df.status != "ok"].drop(columns=["protein"])
    diffs = df[df.reference == "differs"].drop(columns=["protein"])
    codes = df.transl_table.value_counts().rename_axis("transl_table").reset_index(name="transcripts")
    findings = _annotation_findings(ann, df, fit, checks, primary, diffs, bool(reference), mito)
    title = o.name or f"Annotation check: {Path(annot).name}"
    rep = Report(title, "BioDataForge annotation · every CDS extracted, translated with its genetic code and "
                 "checked for start, stop, frame and internal stops",
                 meta=_meta({"annotation": annot, "fasta": list(refs.values()), "alias": alias or [],
                             "proteins": proteins}, {"code": code, "mito_code": mito, "plastid_code": plastid,
                                                     "allow_name_match": o.allow_name_match}, o.command))
    ok = int((df.status == "ok").sum())
    okp = 100 * ok / max(len(df), 1)
    rep.tiles = [(_fmt_int(len(ann.transcripts)), "transcripts"), (_fmt_int(len(df)), "coding"),
                 (f"{okp:.2f} %" if 99 < okp < 100 else f"{okp:.1f} %", f"translate cleanly on {primary}", "good" if okp >= 99 else ("warn" if okp >= 90
                                                                                               else "bad")),
                 (str(best.fasta), "best-fitting sequence", "good")]
    worst = fit.sort_values("ok_percent").iloc[0]
    if len(fit) > 1 and worst.ok_percent < 90:
        rep.tiles.append((f"{worst.ok_percent:.1f} %", f"on {worst.fasta}", "bad"))
    if reference:
        n_ref = int((df.reference == "identical").sum())
        rep.tiles.append((f"{n_ref}/{int(df.reference.isin(['identical', 'differs']).sum())}",
                          "identical to the reference proteins", "good"))
    rep.lead("A gene annotation is a list of coordinates; it only means something on the sequence it was made "
             "for. The functional test is to translate every coding sequence: on the right assembly almost all "
             "start with a start codon, end with a stop and have no stop in between; on a different assembly with "
             "the same contig names, every insertion or deletion breaks the reading frame of the genes downstream.")
    rep.h2("Key findings")
    rep.findings(findings)
    rep.h2("The annotation")
    rep.table(pd.DataFrame([{"file": Path(annot).name, "format": ann.fmt, "transcripts": len(ann.transcripts),
                             "genes": len({t.gene_id for t in ann.transcripts}), "coding": len(df),
                             "contigs": len(ann.contig_usage()),
                             "multi-exon": int((tt.exons > 1).sum()),
                             "trans-spliced": int(tt.trans_spliced.sum()) if "trans_spliced" in tt else 0}]))
    rep.figure(plots.get("overview"))
    rep.h2("Does the annotation fit the sequence?")
    rep.text("A CDS 'translates cleanly' when it starts with a start codon of its genetic code, ends with a stop, "
             "has a length divisible by three and no stop codon inside.")
    rep.table(fit)
    rep.figure(plots.get("fit"), "Share of coding transcripts in each translation class, per FASTA.")
    rep.figure(plots.get("agree"), f"Proteins translated on each FASTA compared residue by residue with those from "
               f"{primary}. A protein can be 'ok' on both and still differ by a substitution.")
    rep.figure(plots.get("map"), "Every CDS at its position, coloured by the check. Clusters of red past a point "
               "on a chromosome mark an insertion or deletion between the assemblies.")
    rep.figure(plots.get("stops"), "Position of the first premature stop inside each failing CDS. When an "
               "insertion or deletion upstream has moved a gene's coordinates by a number of bases that is not a "
               "multiple of three, the whole gene is read off-frame and a stop appears within the first few codons; "
               "a genuine nonsense mutation can sit anywhere.")
    rep.h2(f"Status by contig ({primary})")
    rep.table(by_contig, max_rows=100, collapsed=len(by_contig) > 25)
    rep.h2("Genetic codes used")
    rep.text("NCBI translation tables: 1 standard, 2 vertebrate mitochondrial, 3 yeast mitochondrial, 4 mould and "
             "Mycoplasma, 11 bacterial and plastid. GenBank `/transl_table` wins over the command-line codes.")
    rep.table(codes)
    if len(diffs):
        rep.h2("Translations that differ from the reference protein")
        rep.text("The reference is the protein in the file (GenBank /translation) or --proteins. A difference "
                 "at the first residue only is a non-ATG start that the reference reads as Met; others can be RNA "
                 "editing, selenocysteine, ribosomal slippage or an error.")
        rep.table(diffs)
    rep.h2("Coding transcripts that fail a check")
    if len(problems):
        rep.table(problems, max_rows=150, collapsed=len(problems) > 15)
    else:
        rep.note("None.")
    rep.h2("Annotation file issues")
    rep.table(iss) if len(iss) else rep.note("None.")
    rep.validation(("annotation",))
    rep.write(outdir, "biodataforge_annotation", {"findings": [t for _, t in findings],
                                                  "fit": fit.to_dict("records"),
                                                  "status": df.status.value_counts().to_dict(),
                                                  "problems": problems.head(500).to_dict("records"),
                                                  "reference_differs": diffs.to_dict("records"),
                                                  "issues": iss.to_dict("records")})
    return {"transcripts": len(ann.transcripts), "coding": len(df), "ok": ok, "fit": fit, "best": best.fasta}


def _annotation_findings(ann, df, fit, checks, primary, diffs, has_ref, mito) -> list[tuple[str, str]]:
    out = []
    for r in fit.sort_values("ok_percent", ascending=False).itertuples():
        bad = {k: v for k, v in zip([s for s in TR.STATUS_ORDER if s != "ok"],
                                    [fit.loc[fit.fasta == r.fasta, s].iloc[0] for s in TR.STATUS_ORDER if s != "ok"])
               if v}
        what = "; ".join(f"{v:,} {k}" for k, v in sorted(bad.items(), key=lambda x: -x[1]))
        via = f" (contigs found by {r.found_by})" if r.found_by and r.found_by != C.EXACT else ""
        if r.ok_percent >= 99:
            out.append(("good", f"On **{r.fasta}**{via}, **{r.ok_percent:.2f} %** of {r.coding_transcripts:,} coding "
                                f"transcripts translate cleanly" + (f" ({what})." if what else ".")))
        elif r.ok_percent >= 90:
            out.append(("warn", f"On **{r.fasta}**{via}, {r.ok_percent:.1f} % translate cleanly ({what})."))
        else:
            out.append(("bad", f"On **{r.fasta}**{via}, only **{r.ok_percent:.1f} %** translate cleanly ({what}): "
                               "the annotation was not made on this sequence, even where the contig names agree."))
    col = f"same_protein_as_{primary}_%"
    if col in fit:
        for r in fit[fit.fasta != primary].itertuples():
            v = fit.loc[fit.fasta == r.fasta, col].iloc[0]
            if v >= 99.99:
                out.append(("good", f"**{r.fasta}** gives exactly the same proteins as {primary}."))
            else:
                out.append(("bad" if v < 90 else "warn",
                            f"**{r.fasta}** gives the same protein as {primary} for {v:.1f} % of transcripts."))
    fails = df[df.status != "ok"]
    if 0 < len(fails) <= 8:
        out.append(("info", f"Failing on {primary}: " + "; ".join(
            f"{r.gene_name or r.gene_id} ({r.status}"
            + (f" at codon {int(r.first_internal_stop)}" if r.status == "internal stop" and
               pd.notna(r.first_internal_stop) else "") + ")" for r in fails.itertuples())
            + ". A handful of failures on the right assembly are usually real (strain-specific nonsense "
              "mutations, RNA editing of a start codon, pseudogenes annotated as coding, selenoproteins)."))
    mt = df[df.seqid.map(lambda c: C.name_key(str(c)) == "mt")]
    if len(mt) and mito is None and (mt.transl_table == 1).any() and (mt.status == "internal stop").sum() >= 3:
        out.append(("warn", f"{int((mt.status == 'internal stop').sum())} mitochondrial CDS have internal stops "
                            "with the standard code: give `--mito-code` (2 vertebrate, 3 yeast, 4 mould, 5 "
                            "invertebrate)."))
    elif len(mt) and mito:
        out.append(("good", f"{len(mt)} mitochondrial CDS translated with genetic code {mito}: "
                            f"{int((mt.status == 'ok').sum())} ok."))
    if has_ref and "reference" in df:
        n = int((df.reference == "identical").sum())
        tot = int(df.reference.isin(["identical", "differs"]).sum())
        out.append(("good" if n == tot else "info", f"**{n}/{tot}** translations identical to the reference "
                                                    "proteins" + (f"; the {tot - n} other"
                                                                  f"{'s' if tot - n > 1 else ''}: " + "; ".join(
                                                                      f"{r.gene_name}: {r.detail}" for r in
                                                                      diffs.head(3).itertuples()) if tot > n else ".")))
    ts = [t for t in ann.transcripts if t.trans_spliced]
    if ts:
        out.append(("info", f"{len(ts)} trans-spliced transcript{'s' if len(ts) > 1 else ''} "
                            f"({', '.join(sorted({t.gene_name or t.gene_id for t in ts}))}): pieces joined in the "
                            "order the file gives, not by coordinate."))
    pc = sum(t.phase_conflicts > 0 for t in ann.transcripts)
    if pc:
        out.append(("warn", f"{pc:,} coding transcripts have a `phase` column that disagrees with the lengths of "
                            "their CDS pieces. Splicing by coordinates (as here, and as gffread does) is unaffected; "
                            "a tool that trusts the phase column would read them in the wrong frame."))
    return out


# ======================================================================================================= variants

def run_variants(vcfs: list[str], fastas: list[str], outdir, o: Options, genes: list[str] | None = None,
                 alias: list[str] | None = None, do_split: bool = True, rename: bool = False,
                 build: str | None = None) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    refs = labelled(fastas)
    if not refs:
        raise ValueError("give at least one --fasta")
    genomes = {lab: Genome.from_fasta(f) for lab, f in refs.items()}
    aliases = _aliases(alias)
    resolvers = {lab: C.Resolver(g.names, aliases, allow_key=o.allow_name_match) for lab, g in genomes.items()}
    gene_files = labelled(genes)
    for lab in gene_files:
        if lab not in genomes:
            raise ValueError(f"--genes {lab}=...: no --fasta labelled {lab}")
    indexes = {}
    for lab, f in gene_files.items():
        ann = F.read_annotation(f)
        res = C.Resolver(genomes[lab].names, aliases, allow_key=o.allow_name_match)
        used = ann.contig_usage()
        mapping = {c: t for c in used for t, h in [res.resolve(c)] if t}
        if not mapping:
            raise ValueError(f"none of the contigs of {Path(f).name} ({', '.join(list(used)[:4])}) is in {lab}: "
                             f"give --alias or --allow-name-match")
        indexes[lab] = (GeneIndex(F.rename(ann, mapping).transcripts), Path(f).name)
    conc_all, summaries, tidy_all, issues_all, norm_rows = [], [], [], [], []
    mats, by_build, panels, forced = [], [], [], {}
    for vf in vcfs:
        o.log(f"reading {vf}")
        v = V.read_vcf(vf)
        lab_v = stem(vf)
        conc = V.ref_concordance(v, {lab: (genomes[lab], resolvers[lab]) for lab in genomes})
        conc.insert(0, "vcf", lab_v)
        conc_all.append(conc)
        issues_all.append(issues_df(V.check_records(v)).assign(vcf=lab_v))
        chosen = build or (conc.sort_values("match_percent", ascending=False).iloc[0]["reference"]
                           if conc.match_percent.notna().any() else None)
        row = conc.set_index("reference").loc[chosen] if chosen else None
        forced[lab_v] = build is not None
        warn = ""
        if row is None or (row.match_percent or 0) < 99:
            warn = (f"REF agrees with {chosen} for only {row.match_percent}% of records"
                    if row is not None else "no reference overlaps this VCF")
            issues_all.append(issues_df([("error", "build", warn, 1, chosen or "")]).assign(vcf=lab_v))
        if chosen is None:
            continue
        g, res = genomes[chosen], resolvers[chosen]
        recs, stats = V.normalize(v, g, res, do_split=do_split, rename=rename)
        norm_rows.append({"vcf": lab_v, "reference": chosen, **stats})
        contigs = None
        if rename:
            contigs = {n: g.span(n)[1] for n in g.names if not g.is_window(n)} or None
        V.write_vcf(v, recs, outdir / f"{lab_v}.norm.vcf.gz", contigs=contigs, command=o.command)
        td = V.tidy(v, recs)
        if not rename:   # positions are on the VCF's own names; gene index is on the FASTA's names
            td["_contig"] = td["chrom"].map(lambda c: res.resolve(c)[0] or c)
        else:
            td["_contig"] = td["chrom"]
        if chosen in indexes:
            gi, gname = indexes[chosen]
            tmp = annotate(td.rename(columns={"chrom": "_orig", "_contig": "chrom"}), gi)
            td = tmp.rename(columns={"chrom": "_contig", "_orig": "chrom"})
            td["genes_from"] = gname
        td = td.drop(columns=["_contig"])
        write_tsv(td, outdir / f"{lab_v}.variants.tsv.gz")
        td.insert(0, "vcf", lab_v)
        tidy_all.append(td)
        mats.extend(_ref_matrices(v, lab_v, genomes, resolvers, conc))
        for blab, (gi, gname) in indexes.items():
            m = conc.set_index("reference").match_percent.get(blab)
            contig_of = {c: resolvers[blab].resolve(c)[0] for c in v.contig_usage()}
            hits = [gi.classify(contig_of.get(c) or c, p, p + max(len(r), 1) - 1)
                    for c, p, r in zip(td.chrom, td.pos, td.ref)]
            hit = pd.DataFrame(hits, columns=["region", "gene", "gene_id"])
            gcount = hit[hit.gene != ""].groupby("gene").size().sort_values(ascending=False)
            coding = hit[hit.region == "CDS"].groupby("gene").size()
            by_build.append({"vcf": lab_v, "gene_build": blab, "genes_from": gname, "ref_match_%": m,
                             "used": blab == chosen, "alleles": len(hit),
                             "in_genes": int((hit.gene != "").sum()), "coding": int((hit.region == "CDS").sum()),
                             "genes_hit": ", ".join(f"{g} {n:,}" + (f" ({int(coding.get(g, 0))} CDS)"
                                                                    if coding.get(g, 0) else "")
                                                    for g, n in gcount.head(5).items()) or "none"})
            main_contig = max(contig_of.values(), key=lambda c: (c is not None,
                                                                   list(contig_of.values()).count(c)))
            panels.append({"label": f"{lab_v} on {blab} genes · REF matches {blab} for "
                                    f"{m if m is not None else '–'} %" + ("" if (m or 0) >= 99 else
                                                                          ": wrong build"),
                           "ok": (m or 0) >= 99, "contig": main_contig or "?",
                           "positions": [p for c, p in zip(td.chrom, td.pos) if contig_of.get(c) == main_contig],
                           "transcripts": gi.by_contig.get(main_contig, []),
                           "hit_genes": set(gcount.head(6).index)})
        summaries.append({"vcf": lab_v, "records": len(v.records), "samples": len(v.samples),
                          "alleles": len(td), "reference": chosen,
                          "ref_match_%": row.match_percent if row is not None else None,
                          "SNV": int((td.type == "SNV").sum()),
                          "indels": int(td.type.isin(["insertion", "deletion"]).sum()),
                          "other": int((~td.type.isin(["SNV", "insertion", "deletion"])).sum()),
                          "genes_from": indexes[chosen][1] if chosen in indexes else "", "warning": warn})
    conc = pd.concat(conc_all, ignore_index=True)
    write_tsv(conc, outdir / "ref_concordance.tsv")
    summ = pd.DataFrame(summaries)
    norm = pd.DataFrame(norm_rows)
    write_tsv(norm, outdir / "normalisation.tsv")
    iss = pd.concat(issues_all, ignore_index=True) if issues_all else issues_df([])
    write_tsv(iss, outdir / "issues.tsv")
    tidy = pd.concat(tidy_all, ignore_index=True) if tidy_all else pd.DataFrame()
    regions = pd.DataFrame()
    genes_tab = pd.DataFrame()
    if len(tidy) and "region" in tidy:
        regions = tidy.groupby(["vcf", "region"]).size().unstack(fill_value=0).reset_index()
        genes_tab = (tidy[tidy.gene != ""].groupby(["vcf", "gene"])
                     .agg(alleles=("pos", "size"), coding=("region", lambda s: int((s == "CDS").sum())))
                     .reset_index().sort_values(["vcf", "alleles"], ascending=[True, False]))
        write_tsv(genes_tab, outdir / "genes.tsv")
    by_build = pd.DataFrame(by_build)
    if len(by_build):
        write_tsv(by_build, outdir / "genes_by_build.tsv")
    plots = {}
    if o.plots and len(conc):
        plots["conc"] = P.concordance(conc, outdir / "plots" / "ref_concordance.png")
        if mats:
            plots["matrix"] = P.ref_matrix(mats, outdir / "plots" / "ref_matrix.png")
        if panels:
            plots["map"] = P.build_map(panels, outdir / "plots" / "build_map.png")
        if len(tidy):
            plots["profile"] = P.callset_profile(tidy, outdir / "plots" / "callset_profile.png")
        if len(norm):
            plots["norm"] = P.norm_actions(norm, outdir / "plots" / "normalisation.png")
        if len(tidy) and "region" in tidy:
            plots["regions"] = P.region_bars(tidy.assign(run=tidy.vcf + " · " + tidy.genes_from.fillna("")),
                                             outdir / "plots" / "regions.png")
    findings = _variant_findings(conc, summ, norm, by_build, forced, iss)
    title = o.name or f"Variants: {', '.join(stem(v) for v in vcfs)}"
    rep = Report(title, "BioDataForge variants · REF checked against every reference, multi-allelic records split, "
                 "alleles trimmed and left-aligned (bcftools norm -m -any rules), one row per allele",
                 meta=_meta({"vcf": vcfs, "fasta": list(refs.values()), "genes": list(gene_files.values()),
                             "alias": alias or []}, {"split": do_split, "rename": rename, "build": build,
                                                     "allow_name_match": o.allow_name_match}, o.command))
    used_ok = [s_["ref_match_%"] is not None and s_["ref_match_%"] >= 99 for s_ in summaries]
    rep.tiles = [(str(len(vcfs)), "VCF files"), (_fmt_int(sum(s_["records"] for s_ in summaries)), "records"),
                 (f"{sum(used_ok)}/{len(summaries)}", "on the build used", "good" if all(used_ok) else "bad"),
                 (_fmt_int(int(norm.multiallelic_split.sum()) if len(norm) else 0), "multi-allelic split"),
                 (_fmt_int(int(norm.left_shifted.sum() + norm.trimmed.sum()) if len(norm) else 0),
                  "alleles re-spelled (trim / left-align)")]
    rep.lead("Coordinates mean nothing without the reference they refer to. A VCF does not always say which build it "
             "was called on, contig names (`22` or `chr22`) do not tell builds apart, and a GRCh37 file read on "
             "GRCh38 raises no error: it just puts every variant in the wrong place. The REF column does tell: on "
             "the right reference every REF allele equals the reference bases.")
    rep.h2("Key findings")
    rep.findings(findings)
    rep.h2("Which reference is each VCF on?")
    rep.text("For SNVs a random base matches the REF allele about one time in four, so ~25 % means wrong build "
             "(or shifted coordinates) and ~100 % means the right one. Contig names are resolved first; a name "
             "that matches only by guess (chr22 vs 22) is reported as such.")
    rep.table(conc)
    rep.figure(plots.get("conc"))
    rep.figure(plots.get("matrix"), "Single-base REF alleles against the reference base at the same position. "
               "On the right build everything sits on the diagonal; on the wrong one the counts follow base "
               "composition, as for unrelated sequence.")
    if len(by_build):
        rep.h2("Which genes? It depends on the build")
        rep.text("The same positions looked up in the genes of every build given with `--genes`. Only the build "
                 "whose REF alleles match gives meaningful gene names.")
        rep.table(by_build)
        rep.figure(plots.get("map"), "Variant density over the gene models of each build. Green: the build the "
                   "REF alleles match. Red: another build; the gene names there are an artefact of the coordinates.")
    rep.h2("The call sets")
    rep.table(summ)
    rep.figure(plots.get("profile"))
    rep.h2("Normalisation")
    rep.text("Multi-allelic records are split into one record per ALT (INFO Number=A/R/G fields and genotypes "
             "split with them), then each allele is trimmed to its shortest form and indels in repeats are moved "
             "to the left-most equivalent position (Tan et al. 2015). The result is what `bcftools norm -m -any "
             "-f` writes, so two call sets can be compared allele by allele.")
    rep.table(norm)
    rep.figure(plots.get("norm"))
    if len(regions):
        rep.h2("Where the variants fall")
        rep.table(regions)
        rep.figure(plots.get("regions"))
        rep.table(genes_tab, max_rows=40)
    rep.h2("Issues")
    rep.table(iss) if len(iss) else rep.note("None.")
    rep.validation(("variants",))
    rep.write(outdir, "biodataforge_variants", {"findings": [t for _, t in findings],
                                                "concordance": conc.to_dict("records"),
                                                "summary": summ.to_dict("records"),
                                                "normalisation": norm.to_dict("records"),
                                                "genes_by_build": by_build.to_dict("records"),
                                                "regions": regions.to_dict("records"),
                                                "issues": iss.to_dict("records")})
    return {"concordance": conc, "summary": summ, "normalisation": norm, "genes_by_build": by_build}


def _ref_matrices(v, lab_v, genomes, resolvers, conc, limit: int = 20000):
    out = []
    idx = {b: i for i, b in enumerate("ACGT")}
    for lab, g in genomes.items():
        m = np.zeros((4, 4), dtype=int)
        n = 0
        names = {c: resolvers[lab].resolve(c)[0] for c in v.contig_usage()}
        for r in v.records:
            if len(r.ref) != 1 or r.ref.upper() not in idx or not names.get(r.chrom):
                continue
            b = g.fetch(names[r.chrom], r.pos, r.pos)
            if b is None or b.upper() not in idx:
                continue
            m[idx[r.ref.upper()], idx[b.upper()]] += 1
            n += 1
            if n >= limit:
                break
        if n:
            pct = conc.set_index("reference").match_percent.get(lab)
            out.append((f"{lab_v}\non {lab}", m, (pct or 0) >= 99))
    return out


def _variant_findings(conc, summ, norm, by_build, forced, iss) -> list[tuple[str, str]]:
    out = []
    for vcf, c in conc.groupby("vcf", sort=False):
        c = c.sort_values("match_percent", ascending=False)
        best = c.iloc[0]
        others = "; ".join(f"{r.reference} {r.match_percent} %" for r in c.iloc[1:].itertuples()
                           if r.match_percent is not None)
        used = summ.set_index("vcf").reference.get(vcf) if len(summ) else None
        if best.match_percent is not None and best.match_percent >= 99:
            msg = (f"**{vcf}** is on **{best.reference}**: REF equals the reference for {best.match_percent} % of "
                   f"{int(best.tested):,} records" + (f" (against {others}: chance level)." if others else "."))
            if "name-key" in str(best.found_by):
                msg += " Its contig names matched only by guess (e.g. 22 → chr22), which the REF check now backs up."
            out.append(("good", msg))
        else:
            out.append(("bad", f"**{vcf}** matches none of the references well (best: {best.reference}, "
                               f"{best.match_percent} %). Check the build, or whether REF was left-aligned on another "
                               "sequence."))
        if used and used != best.reference:
            u = c.set_index("reference").match_percent.get(used)
            out.append(("bad", f"**{vcf}** was processed on **{used}** because `--build` said so, but its REF alleles "
                               f"match {used} for only {u} %. Every position, gene and region below is placed on the "
                               "wrong sequence."))
    if len(by_build):
        for vcf, b in by_build.groupby("vcf", sort=False):
            good = b[b["ref_match_%"].fillna(0) >= 99]
            bad = b[b["ref_match_%"].fillna(0) < 99]
            for r in good.itertuples():
                out.append(("good", f"On **{r.gene_build}** genes, {r.in_genes:,} of {r.alleles:,} alleles of {vcf} "
                                    f"fall in genes: {r.genes_hit}."))
            for _, r in bad.iterrows():
                used = " (the build used here)" if r["used"] else ""
                out.append(("bad", f"On **{r['gene_build']}** genes{used}, where REF matches only "
                                   f"{r['ref_match_%']} %, the same positions of {vcf} fall in: {r['genes_hit']}. "
                                   "No error is raised; only the gene names are wrong."))
    if len(norm):
        sp = int(norm.multiallelic_split.sum())
        ls = int(norm.left_shifted.sum())
        tr = int(norm.trimmed.sum())
        out.append(("info", f"Normalisation: {sp:,} multi-allelic records split, {tr:,} alleles trimmed and "
                            f"{ls:,} indels moved to their left-most position (identical to bcftools norm on the "
                            "validation data)."))
    if len(iss):
        e = iss[iss.severity == "error"]
        e = e[e.code != "build"]
        if len(e):
            out.append(("bad", f"{len(e)} record-level error(s): " + "; ".join(e.message.head(3)) + "."))
    return out


# ======================================================================================================= tidy

def run_tidy(path: str, outdir, o: Options) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    raw, delim, iss = T.read_raw(path)
    df, iss2, cols = T.tidy_table(raw)
    dates = T.date_gene_table(df)
    issues = issues_df(iss + iss2)
    out = outdir / (stem(path) + ".tidy.tsv")
    write_tsv(df, out)
    write_tsv(cols, outdir / "columns.tsv")
    write_tsv(issues, outdir / "issues.tsv")
    if len(dates):
        write_tsv(dates, outdir / "date_genes.tsv")
    plots = {}
    if o.plots:
        plots["cols"] = P.table_columns(raw, cols, T.NA_TOKENS, outdir / "plots" / "columns.png")
        plots["cats"] = P.categories(df, cols, outdir / "plots" / "categories.png")
    findings = []
    dropped = raw.shape[1] - df.shape[1]
    if not len(issues):
        findings.append(("good", f"Nothing to fix: {len(raw):,} rows × {raw.shape[1]} columns, read as is."))
    for r in issues.itertuples():
        kind = {"error": "bad", "warning": "warn"}.get(r.severity, "info")
        ex = f" (e.g. `{r.example}`)" if str(r.example) not in ("", "nan", "''") else ""
        findings.append((kind, f"{r.message}: **{int(r.count):,}**{ex}."))
    if dropped > 0:
        findings.append(("info", f"Columns {raw.shape[1]} → {df.shape[1]}. Read with pandas as is, the file would "
                                 "have carried " + ", ".join(f"`Unnamed: {i}`" for i, c in enumerate(raw.columns)
                                                              if not str(c).strip())[:200]
                                 + " or similar placeholder columns." if any(not str(c).strip() for c in raw.columns)
                         else f"Columns {raw.shape[1]} → {df.shape[1]}."))
    if len(dates):
        findings.append(("bad", f"{len(dates)} value(s) look like gene symbols turned into dates by a spreadsheet; "
                                "they cannot be repaired automatically."))
    rep = Report(o.name or f"Tidy table: {Path(path).name}",
                 "BioDataForge tidy · NA spellings, whitespace, empty and duplicated columns, numbers, categories, "
                 "dates that used to be gene symbols", meta=_meta({"table": path}, {}, o.command))
    rep.tiles = [(_fmt_int(len(raw)), "rows"), (f"{raw.shape[1]} → {df.shape[1]}", "columns",
                                                "warn" if dropped else "good"),
                 (str(int((issues.severity == 'error').sum())), "errors",
                  "bad" if (issues.severity == 'error').any() else "good"),
                 (str(int((issues.severity == 'warning').sum())), "warnings",
                  "warn" if (issues.severity == 'warning').any() else "good"),
                 (str(len(dates)), "gene symbols turned into dates", "bad" if len(dates) else "good")]
    rep.lead("Sample sheets and supplementary tables break pipelines in small ways: a trailing tab that creates an "
             "empty column, `NA`, `n/a` and `-` meaning the same thing, numbers with decimal commas, `Male` and "
             "`male` as two categories, and gene symbols such as SEPT2 or MARCH1 converted to dates. This report "
             "lists what was found and what was changed; the tidy table is written as UTF-8 TSV.")
    rep.h2("Key findings")
    rep.findings(findings)
    rep.h2("Issues")
    rep.table(issues) if len(issues) else rep.note("None.")
    rep.h2("Columns")
    rep.figure(plots.get("cols"), "Each column of the original file. Grey with a red outline: dropped (no values).")
    rep.table(cols)
    rep.figure(plots.get("cats"), "Category columns after unifying case and whitespace.")
    if len(dates):
        rep.h2("Gene symbols that became dates")
        rep.text("These cannot be restored automatically: '1-Mar' was MARCH1 (now MARCHF1) or MARC1 (now MTARC1). "
                 "Go back to the source, or re-export with the column formatted as text.")
        rep.table(dates)
    rep.h2("First rows after tidying")
    rep.table(df.head(15))
    rep.write(outdir, "biodataforge_tidy", {"findings": [t for _, t in findings],
                                            "issues": issues.to_dict("records"), "columns": cols.to_dict("records"),
                                            "date_genes": dates.to_dict("records")})
    return {"rows": len(df), "columns_in": raw.shape[1], "columns_out": df.shape[1], "issues": len(issues),
            "output": str(out)}


# ======================================================================================================= convert

CONVERSIONS = {"gff3", "gtf", "bed", "transcripts", "proteins", "cds", "fasta", "tsv", "vcf"}


def run_convert(path: str, to: str, out: str, o: Options, fasta: str | None = None,
                alias: list[str] | None = None, code: int = 1, mito: int | None = None,
                plastid: int | None = None) -> dict:
    fmt = sniff(path)
    aliases = _aliases(alias)
    genome = Genome.from_fasta(fasta) if fasta else None
    if to not in CONVERSIONS:
        raise ValueError(f"--to must be one of {sorted(CONVERSIONS)}")
    if fmt == "table":
        raw, _, _ = T.read_raw(path)
        df, _, _ = T.tidy_table(raw)
        write_tsv(df, out)
        return {"from": fmt, "to": "tsv", "records": len(df)}
    if fmt == "vcf":
        v = V.read_vcf(path)
        recs = v.records
        if to == "tsv":
            write_tsv(V.tidy(v, recs), out)
            return {"from": fmt, "to": to, "records": len(recs)}
        if to == "vcf":
            if genome is None:
                raise ValueError("vcf -> vcf renames contigs: give --fasta")
            res = C.Resolver(genome.names, aliases, allow_key=o.allow_name_match)
            m = res.mapping(v.contig_usage())
            new = [V.Record(m.get(r.chrom, r.chrom), r.pos, r.id, r.ref, r.alts, r.qual, r.filt, r.info, r.rest)
                   for r in recs]
            V.write_vcf(v, new, out, contigs={n: genome.span(n)[1] for n in genome.names
                                              if not genome.is_window(n)} or None, command=o.command)
            return {"from": fmt, "to": to, "records": len(new), "renamed": len([k for k, x in m.items() if k != x])}
        raise ValueError("a VCF converts to tsv or vcf")
    if fmt not in F.READERS:
        raise ValueError(f"cannot convert a {fmt} file")
    ann = F.read_annotation(path, fmt)
    lengths = None
    if genome is not None:
        res = C.Resolver(genome.names, aliases, allow_key=o.allow_name_match)
        m = res.mapping(ann.contig_usage())
        if any(k != x for k, x in m.items()) or len(m) < len(ann.contig_usage()):
            ann = F.rename(ann, m)
        lengths = {n: genome.span(n)[1] for n in genome.names if not genome.is_window(n)}
    elif ann.seqs:
        genome = Genome(ann.seqs, label=Path(path).name)
    if to == "gff3":
        text = F.to_gff3(ann, lengths)
    elif to == "gtf":
        text = F.to_gtf(ann)
    elif to == "bed":
        text = F.to_bed12(ann)
    elif to in ("transcripts", "tsv"):
        write_tsv(F.transcript_table(ann), out)
        return {"from": fmt, "to": to, "records": len(ann.transcripts)}
    elif to == "fasta":
        if not ann.seqs:
            raise ValueError("this file carries no sequence")
        text = "".join(f">{k}\n" + "\n".join(v[i:i + 70] for i in range(0, len(v), 70)) + "\n"
                       for k, v in ann.seqs.items())
    elif to in ("proteins", "cds"):
        if genome is None:
            raise ValueError("give --fasta to extract sequences")
        parts = []
        for t in ann.transcripts:
            if not t.cds:
                continue
            nt = TR.cds_sequence(t, genome)
            if nt is None:
                continue
            if to == "cds":
                parts.append(f">{t.id} gene={t.gene_name or t.gene_id}\n{nt}\n")
            else:
                tb = TR.pick_code(t, code, mito, plastid)
                aa = TR.translate(nt, tb, first_is_start=not t.partial5 and t.codon_start == 1)
                parts.append(f">{t.id} gene={t.gene_name or t.gene_id}\n{aa.rstrip('*') if aa.endswith('*') else aa}\n")
        text = "".join(parts)
        save_text(out, text)
        return {"from": fmt, "to": to, "records": len(parts), "issues": len(ann.issues)}
    else:
        raise ValueError(f"an annotation converts to gff3, gtf, bed, transcripts, proteins, cds or fasta, not {to}")
    save_text(out, text)
    return {"from": fmt, "to": to, "records": len(ann.transcripts), "issues": len(ann.issues)}
