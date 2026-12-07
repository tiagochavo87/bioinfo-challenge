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
    rep = Report(title, "BioDataForge inspect · format sniffed from content, never from the extension",
                 meta=_meta({"files": files, "fasta": list(refs.values()), "alias": alias}, {}, o.command))
    rep.tiles = [(str(len(files)), "files"), (str(int(overview.errors.sum())), "errors"),
                 (str(int(overview.warnings.sum())), "warnings")]
    rep.h2("Files")
    rep.table(overview)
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
    title = o.name or f"Contigs of {len(labels)} sequence sources"
    rep = Report(title, "BioDataForge contigs · sequences matched by GA4GH refget digest (sha512t24u) and MD5, "
                 "never by name", meta=_meta({"fasta": list(srcs.values()), "check": check or []},
                                              {"reference": reference}, o.command))
    rep.tiles = [(str(len(labels)), "sources"), (_fmt_int(len(comp["sequences"])), "distinct sequences"),
                 (_fmt_int(shared_all), "in every source"), (_fmt_int(len(danger)), "names that lie")]
    rep.h2("Sources")
    rep.table(src_summary)
    for p in plots:
        rep.figure(p)
    if len(labels) > 1:
        rep.h2("Pairs")
        rep.table(comp["pairs"])
        rep.h2("Names that point to different sequences")
        if len(danger):
            rep.text("The same name, or names that any converter would treat as equivalent (chr1 / 1, chrM / MT), "
                     "for different sequences. Data placed on one of these contigs cannot be moved to the other "
                     "by renaming.")
            rep.table(danger)
        else:
            rep.note("None: every shared name refers to the same sequence.")
        rep.h2("Alias table")
        rep.text("Names that denote the same sequence; pass alias.tsv to --alias of the other commands.")
        rep.table(alias.drop(columns=["sha512t24u"]), max_rows=60)
    if len(usage):
        rep.h2("Contig names used by other files")
        rep.table(usage)
    rep.h2("Every sequence")
    rep.table(per.drop(columns=["description"]), max_rows=120)
    rep.write(outdir, "biodataforge_contigs", {"sources": src_summary.to_dict("records"),
                                               "pairs": comp["pairs"].to_dict("records"),
                                               "conflicts": danger.to_dict("records"),
                                               "file_usage": usage.to_dict("records")})
    return {"sources": len(labels), "sequences": len(comp["sequences"]), "shared_by_all": shared_all,
            "conflicts": len(danger), "pairs": comp["pairs"]}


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
    plots = []
    if o.plots and len(df):
        if len(fit) > 1:
            plots.append(P.status_bars(fit, outdir / "plots" / "assembly_fit.png",
                                       f"{Path(annot).name}: does it fit each sequence?"))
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
            plots.append(P.cds_map(sub, prim_lengths, outdir / "plots" / "cds_map.png",
                                   f"Every CDS of {Path(annot).name}, translated"))
    by_contig = df.groupby("seqid").status.value_counts().unstack(fill_value=0).reset_index()
    problems = df[df.status != "ok"].drop(columns=["protein"])
    diffs = df[df.reference == "differs"].drop(columns=["protein"])
    codes = df.transl_table.value_counts().rename_axis("transl_table").reset_index(name="transcripts")
    title = o.name or f"Annotation check: {Path(annot).name}"
    rep = Report(title, "BioDataForge annotation · every CDS extracted, translated with its genetic code and "
                 "checked for start, stop, frame and internal stops",
                 meta=_meta({"annotation": annot, "fasta": list(refs.values()), "alias": alias or [],
                             "proteins": proteins}, {"code": code, "mito_code": mito, "plastid_code": plastid,
                                                     "allow_name_match": o.allow_name_match}, o.command))
    ok = int((df.status == "ok").sum())
    rep.tiles = [(_fmt_int(len(ann.transcripts)), "transcripts"), (_fmt_int(len(df)), "coding"),
                 (f"{100 * ok / max(len(df), 1):.1f} %", f"translate cleanly on {primary}"),
                 (str(best.fasta), "best-fitting sequence")]
    rep.h2("Does the annotation fit the sequence?")
    rep.text("A CDS 'translates cleanly' when it starts with a start codon of its genetic code, ends with a stop, "
             "has a length divisible by three and no stop codon inside. On the assembly an annotation was made "
             "for, nearly all do; on another assembly with the same contig names, everything past the first "
             "insertion or deletion breaks.")
    rep.table(fit)
    for p in plots:
        rep.figure(p)
    rep.h2(f"Status by contig ({primary})")
    rep.table(by_contig, max_rows=100)
    rep.h2("Genetic codes used")
    rep.table(codes)
    if len(diffs):
        rep.h2("Translations that differ from the reference protein")
        rep.text("The reference is the protein in the file (GenBank /translation) or --proteins. A difference "
                 "at the first residue only is a non-ATG start that the reference reads as Met; others can be RNA "
                 "editing, selenocysteine, ribosomal slippage or an error.")
        rep.table(diffs)
    rep.h2("Coding transcripts that fail a check")
    if len(problems):
        rep.table(problems, max_rows=150)
    else:
        rep.note("None.")
    rep.h2("Annotation file issues")
    rep.table(iss) if len(iss) else rep.note("None.")
    rep.write(outdir, "biodataforge_annotation", {"fit": fit.to_dict("records"),
                                                  "status": df.status.value_counts().to_dict(),
                                                  "problems": problems.head(500).to_dict("records"),
                                                  "reference_differs": diffs.to_dict("records"),
                                                  "issues": iss.to_dict("records")})
    return {"transcripts": len(ann.transcripts), "coding": len(df), "ok": ok, "fit": fit, "best": best.fasta}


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
    plots = []
    if o.plots and len(conc):
        plots.append(P.concordance(conc, outdir / "plots" / "ref_concordance.png"))
        if len(tidy) and "region" in tidy:
            plots.append(P.region_bars(tidy.assign(run=tidy.vcf + " · " + tidy.genes_from.fillna("")),
                                       outdir / "plots" / "regions.png"))
    title = o.name or f"Variants: {', '.join(stem(v) for v in vcfs)}"
    rep = Report(title, "BioDataForge variants · REF checked against every reference, multi-allelic records split, "
                 "alleles trimmed and left-aligned (bcftools norm -m -any rules), one row per allele",
                 meta=_meta({"vcf": vcfs, "fasta": list(refs.values()), "genes": list(gene_files.values()),
                             "alias": alias or []}, {"split": do_split, "rename": rename, "build": build,
                                                     "allow_name_match": o.allow_name_match}, o.command))
    rep.tiles = [(str(len(vcfs)), "VCF files"), (_fmt_int(sum(s["records"] for s in summaries)), "records"),
                 (_fmt_int(int(norm.left_shifted.sum()) if len(norm) else 0), "indels left-aligned"),
                 (_fmt_int(int(norm.multiallelic_split.sum()) if len(norm) else 0), "multi-allelic split")]
    rep.h2("Which reference is each VCF on?")
    rep.text("For SNVs a random base matches the REF allele about one time in four, so ~25 % means wrong build "
             "(or shifted coordinates) and ~100 % means the right one. Contig names are resolved first; a name "
             "that matches only by guess (chr22 vs 22) is reported as such.")
    rep.table(conc)
    if plots:
        rep.figure(plots[0])
    rep.h2("Summary")
    rep.table(summ)
    rep.h2("Normalisation")
    rep.table(norm)
    if len(regions):
        rep.h2("Where the variants fall")
        rep.table(regions)
        if len(plots) > 1:
            rep.figure(plots[1])
        rep.table(genes_tab, max_rows=40)
    rep.h2("Issues")
    rep.table(iss) if len(iss) else rep.note("None.")
    rep.write(outdir, "biodataforge_variants", {"concordance": conc.to_dict("records"),
                                                "summary": summ.to_dict("records"),
                                                "normalisation": norm.to_dict("records"),
                                                "regions": regions.to_dict("records"),
                                                "issues": iss.to_dict("records")})
    return {"concordance": conc, "summary": summ, "normalisation": norm}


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
    rep = Report(o.name or f"Tidy table: {Path(path).name}",
                 "BioDataForge tidy · NA spellings, whitespace, empty and duplicated columns, numbers, categories, "
                 "dates that used to be gene symbols", meta=_meta({"table": path}, {}, o.command))
    rep.tiles = [(_fmt_int(len(raw)), "rows"), (f"{raw.shape[1]} → {df.shape[1]}", "columns"),
                 (str(int((issues.severity == 'error').sum())), "errors"),
                 (str(int((issues.severity == 'warning').sum())), "warnings")]
    rep.h2("Issues")
    rep.table(issues) if len(issues) else rep.note("None.")
    rep.h2("Columns")
    rep.table(cols)
    if len(dates):
        rep.h2("Gene symbols that became dates")
        rep.text("These cannot be restored automatically: '1-Mar' was MARCH1 (now MARCHF1) or MARC1 (now MTARC1). "
                 "Go back to the source, or re-export with the column formatted as text.")
        rep.table(dates)
    rep.h2("First rows after tidying")
    rep.table(df.head(15))
    rep.write(outdir, "biodataforge_tidy", {"issues": issues.to_dict("records"), "columns": cols.to_dict("records"),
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
