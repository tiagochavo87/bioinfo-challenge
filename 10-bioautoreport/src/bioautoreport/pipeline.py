"""The three commands: collect (one report over many runs), rerun (do they reproduce?) and table (statistics)."""
from __future__ import annotations

import datetime as dt
import os
import platform
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from . import collect as C
from . import plots as PL
from . import provenance as P
from . import rerun as RR
from . import tablestats as TS
from .report import Report, clean


@dataclass
class Options:
    name: str | None = None
    plots: bool = True
    command: str = ""
    log: object = print


def _meta(o: Options, inputs: dict | None = None, parameters: dict | None = None) -> dict:
    v = C.environment_now()
    return {"command": o.command, "inputs": inputs or {}, "parameters": parameters or {},
            "versions": {"bioautoreport": __version__, **{k: x for k, x in v.items() if x}},
            "platform": platform.platform(), "date": dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")}


def _rel(path: Path, start: Path) -> str:
    try:
        return Path(os.path.relpath(path, start)).as_posix()
    except ValueError:  # another drive on Windows
        return Path(path).resolve().as_uri()


def _plural(n: int, word: str, plural: str | None = None) -> str:
    return f"{n:,} {word if n == 1 else (plural or word + 's')}"


def _q(x) -> str:
    """p or q value as text; 0 means below the smallest double."""
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "–"
    return "< 1e-300" if x == 0 else f"{x:.2g}"


def _eq(x) -> str:
    t = _q(x)
    return t if t.startswith("<") else f"= {t}"


def _join(items, n: int = 4) -> str:
    items = list(items)
    s = ", ".join(items[:n])
    return s + (f" and {len(items) - n} more" if len(items) > n else "")


# =============================================================================================== collect

def methods_text(r: C.Run) -> str:
    v = r.prov.versions
    tool = f"**{r.display} {r.prov.tool_version or '?'}**"
    sub = f" (`{r.subcommand}`)" if r.subcommand else ""
    ins = [f"{Path(f.path).name} (SHA-256 `{f.sha256[:12]}…`)" for f in r.prov.inputs]
    ins_txt = ("on " + _join(ins, 5)) if ins else "on inputs that the report does not identify"
    par = []
    for k, x in (r.prov.parameters or {}).items():
        if isinstance(x, (int, float, str, bool)) and not isinstance(x, bool) or isinstance(x, bool):
            par.append(f"{k} = {x}")
        elif isinstance(x, list) and len(x) <= 4 and all(isinstance(y, (int, float, str)) for y in x):
            par.append(f"{k} = {', '.join(map(str, x))}")
    par_txt = f" with {_join(par, 8)}" if par else ""
    libs = [f"{k if k != 'python' else 'Python'} {x}" for k, x in v.items() if k not in C.TOOLS]
    env = f", under {', '.join(libs)}" if libs else ""
    res = r.headline.replace("**", "")
    date = f" ({r.prov.timestamp[:10]})" if r.prov.timestamp else ""
    return f"{tool}{sub} was run {ins_txt}{par_txt}{env}{date}. Result: {res}."


def replay_scripts(runs: list[C.Run], here: Path) -> tuple[str, str]:
    """Paths are relative to `here`, the folder the scripts are written to."""
    sh = ["#!/usr/bin/env bash", "# Re-create every report collected by BioAutoReport (written by bioautoreport collect).",
          "# Commands are re-quoted: the tools record them unquoted, which a shell would split or misread.",
          "set -euo pipefail", 'ROOT="$(cd "$(dirname "$0")" && pwd)"', ""]
    ps = ["# Re-create every report collected by BioAutoReport (written by bioautoreport collect).",
          "# Run from this folder with the .venv active: .\\replay.ps1", "$ErrorActionPreference = 'Stop'",
          "$Root = $PSScriptRoot", ""]
    for r in runs:
        if not r.prov.command:
            continue
        rel = _rel(r.project.resolve(), here.resolve())
        note = "  # rebuilt from the recorded input and parameters" if r.prov.command_source == "reconstructed" else ""
        missing = [f.resolved or f.path for f in r.prov.inputs if f.status == "missing"]
        skip = f"# needs {', '.join(missing)} (not on disk; see the tool's fetch script)" if missing else ""
        sh += [f"# {r.id}" + (f"  {skip}" if skip else ""),
               f'(cd "$ROOT/{rel}" && {P.quote_posix(r.argv)}){note}', ""]
        ps += [f"# {r.id}" + (f"  {skip}" if skip else ""),
               f"Push-Location (Join-Path $Root '{rel}'); {P.quote_powershell(r.argv)}; Pop-Location{note}", ""]
    return "\n".join(sh), "\n".join(ps)


def collect_findings(runs: list[C.Run], it: pd.DataFrame, lin: pd.DataFrame, vt: pd.DataFrame,
                     conflicts: pd.DataFrame, now: dict) -> list[tuple[str, str]]:
    F = []
    n_in = len(it)
    st = it["on disk"].value_counts() if n_in else pd.Series(dtype=int)
    present = n_in - st.get("missing", 0) - st.get("unresolved", 0)
    if st.get("changed", 0):
        ch = it[it["on disk"] == "changed"]
        F.append(("bad", f"**{st['changed']}** input file(s) no longer match the SHA-256 in their report: "
                         f"{_join(sorted(set(ch['file'])))}. Those results describe a file that no longer exists."))
    elif present:
        F.append(("good", f"**{present} of {n_in}** input files named in the reports are on disk and every one "
                          "still matches its recorded SHA-256."))
    if st.get("missing", 0):
        miss = it[it["on disk"] == "missing"]
        F.append(("warn", f"**{st['missing']}** inputs are not on disk ({_join(sorted(set(miss['file'])), 3)}): "
                          f"{_plural(miss['run'].nunique(), 'run')} cannot be repeated until the tool's fetch "
                          "script downloads them (they are large files kept out of git)."))
    cross = lin[lin["tools"] > 1] if len(lin) else lin
    if len(cross):
        r = cross.iloc[0]
        names = r["file"].split(" = ")
        alias = f" under {len(names)} names ({', '.join(names)})" if len(names) > 1 else ""
        F.append(("info", f"**{r['file'].split(' = ')[0]}** (`{r['sha256']}…`) is the most shared input: the same "
                          f"bytes are stored {r['copies']} times{alias} and read by {r['runs']} runs of "
                          f"{r['tools']} tools ({r['used by']}). {len(cross) - 1} other file(s) also cross tools."))
    if len(conflicts):
        F.append(("bad", f"**{len(conflicts)}** file name(s) point to different contents in different runs: "
                         f"{_join(conflicts['file name'])}."))
    libs = [c for c in vt.columns if c not in ("run", "tool", "tool version")]
    drift = []
    for lib in libs:
        vals = vt[lib].dropna().value_counts()
        if len(vals) > 1:
            drift.append(f"{lib} " + " / ".join(f"{k} ({v} runs)" for k, v in vals.items()))
    if drift:
        F.append(("warn", "The reports were made with different library versions: " + "; ".join(drift)
                  + f". This environment has {', '.join(f'{k} {now.get(k)}' for k in libs if now.get(k))}."))
    gaps: dict[str, set] = {}
    for r in runs:
        for k, ok in r.checks.items():
            if not ok:
                gaps.setdefault(k, set()).add(r.display)
    if gaps:
        label = {"parameters": "`parameters` block", "command": "command line"}
        parts = [f"no {label.get(k, k)} ({_join(sorted(v), 5)})" for k, v in gaps.items() if k != "inputs hashed"]
        if parts:
            F.append(("warn", "Provenance gaps: " + "; ".join(parts) + "."))
    unh = [(r, u) for r in runs for u in r.unhashed]
    if unh:
        files = sorted({Path(u).name for _, u in unh})
        tools = sorted({r.display for r, _ in unh})
        F.append(("warn", f"{_join(tools)} read {_join(files)} without recording a SHA-256 "
                          f"({_plural(len({r.id for r, _ in unh}), 'run')}): a changed copy would go unnoticed."))
    rec = [r for r in runs if r.prov.command_source == "recorded"]
    unsafe = [r for r in rec if r.shell_safe is False]
    if unsafe:
        F.append(("warn", f"**{len(unsafe)} of {len(rec)}** recorded commands cannot be pasted back into a shell "
                          "as written (a `--name` with spaces or parentheses was stored without quotes). The "
                          "replay scripts below quote them correctly for bash and PowerShell."))
    rebuilt = [r for r in runs if r.prov.command_source == "reconstructed"]
    if rebuilt:
        F.append(("info", f"{_plural(len(rebuilt), 'command')} rebuilt from the recorded input and parameters "
                          f"({_join(sorted({r.display for r in rebuilt}))} does not store its command line)."))
    return F


def tool_cards(runs: list[C.Run], outdir: Path) -> dict[str, list[dict]]:
    cards: dict[str, list[dict]] = {}
    for r in runs:
        h = r.html_path
        bad = any(f.status == "changed" for f in r.prov.inputs)
        cards.setdefault(f"{r.number} · {r.display}", []).append({
            "title": r.example.replace("_", " "), "tag": r.subcommand, "kind": "bad" if bad else r.kind,
            "sub": f"{sum(r.checks.values())}/{len(r.checks)} provenance items · "
                   f"{_plural(len(r.prov.inputs), 'input')} · {(r.prov.timestamp or 'no date')[:10]}",
            "metrics": r.metrics[:5], "text": r.headline, "link": _rel(h, outdir) if h else ""})
    return cards


def run_collect(roots: list[str], outdir: str, o: Options, exclude: list[str] | None = None, do_rerun: bool = False,
                only: list[str] | None = None, timeout: int = 900, rtol: float = 1e-6) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    roots_p = [Path(r) for r in roots]
    base = roots_p[0].resolve() if roots_p[0].is_dir() else roots_p[0].resolve().parent
    o.log(f"scanning {', '.join(roots)} …")
    runs = C.collect(roots_p, base, exclude, log=o.log)
    if not runs:
        raise ValueError("no report JSON of tools 01-09 found (looked for genoqc_*.json, phylocompare_*.json, …)")
    now = C.environment_now()
    rt, it, ct = C.runs_table(runs), C.inputs_table(runs), C.checklist_table(runs)
    vt, lin, conf = C.versions_table(runs), C.lineage(runs), C.name_conflicts(runs)
    title = o.name or f"{_plural(len(runs), 'run')} of {_plural(rt['tool'].nunique(), 'tool')}, in one report"
    rep = Report(title=title, subtitle="Results, data lineage, input integrity and provenance of every report "
                                       f"found under {', '.join(Path(r).resolve().name + '/' for r in roots)}", tool="BioAutoReport · collect")
    n_tools = len({r.tool for r in runs})
    match = int((it["on disk"] == "match").sum()) if len(it) else 0
    complete = sum(all(r.checks.values()) for r in runs)
    rep.tiles = [(len(runs), "runs (reports)"), (n_tools, "tools"),
                 (len(lin), "distinct input files"),
                 (f"{match}/{len(it)}", "inputs verified by SHA-256", "good" if match == len(it) else "warn"),
                 (f"{complete}/{len(runs)}", "runs with complete provenance", "good" if complete == len(runs) else
                  "warn"),
                 (int((lin["tools"] > 1).sum()) if len(lin) else 0, "inputs shared across tools")]

    rr_rows = None
    results = []
    if do_rerun:
        sel = [r for r in runs if not only or any(x in r.id for x in only)]
        o.log(f"rerunning {len(sel)} run(s) …")
        for r in sel:
            results.append(RR.rerun(r, timeout=timeout, rtol=rtol, log=o.log))
        rr_rows = rerun_table(results)

    rep.h2("Key findings")
    F = collect_findings(runs, it, lin, vt, conf, now)
    if rr_rows is not None:
        F = rerun_findings(rr_rows, rtol) + F
    rep.findings(F)

    rep.h2("Results at a glance")
    rep.text("One card per report: the numbers that matter and what they mean, taken from the report's JSON. "
             "The link opens the original HTML report.")
    for tool, cs in tool_cards(runs, out).items():
        rep.h3(tool)
        rep.cards(cs)

    rep.h2("All runs")
    rep.table(rt, max_rows=500, search=True)

    if rr_rows is not None:
        rerun_section(rep, rr_rows, results, out, o, rtol)

    rep.h2("Data lineage")
    rep.text("Every input file is identified by its SHA-256, not its name: two copies of the same bytes are one "
             "dataset, and one name with two contents would be two.")
    if o.plots:
        by_sha: dict[str, list[str]] = {}
        for r in runs:
            for f in r.prov.inputs:
                by_sha.setdefault(f.sha256, []).append(r.id)
        rep.figure(PL.lineage(lin, {r.id: r.display for r in runs}, by_sha, out / "plots" / "lineage.png"),
                   "Line width grows with the number of runs of a tool that read the file.")
    shared = lin[lin["runs"] > 1].drop(columns=["sha256_full"]) if len(lin) else lin
    rep.table(shared, max_rows=100, caption="Inputs read by more than one run")
    if len(conf):
        rep.table(conf, caption="One name, different contents")
    else:
        rep.note("No file name points to two different contents.")

    rep.h2("Input integrity")
    rep.text("Each input named in a report is found on disk (by its recorded path, through the command line or "
             "under `data/`) and hashed again.")
    if o.plots:
        rep.figure(PL.inputs_status(it, out / "plots" / "inputs.png"))
    rep.table(it.assign(sha256=it["sha256"].str[:16] + "…") if len(it) else it, max_rows=1000, collapsed=True,
              search=True)

    rep.h2("Provenance completeness")
    rep.text("What a report must record to be repeated: the command, a hash of every input, the parameters, the "
             "tool and library versions, and when it was made.")
    if o.plots:
        rep.figure(PL.provenance_matrix(ct, out / "plots" / "provenance.png"))
    unh = pd.DataFrame([{"run": r.id, "tool": r.display, "file without SHA-256": u} for r in runs for u in r.unhashed])
    if len(unh):
        rep.table(unh, caption="Files read (they are on the command line) but not hashed in the report")

    rep.h2("Software versions")
    if o.plots:
        rep.figure(PL.versions(vt, now, out / "plots" / "versions.png"))
    rep.table(vt, max_rows=500, collapsed=True)

    sh, ps = replay_scripts(runs, out)
    (out / "replay.sh").write_text(sh + "\n", encoding="utf-8", newline="\n")
    (out / "replay.ps1").write_text(ps + "\n", encoding="utf-8", newline="\n")
    rep.h2("Replay")
    rep.text(f"`replay.sh` and `replay.ps1` (next to this report) re-create every report from "
             f"{_rel(base, out)}. The same commands, quoted:")
    rep.code("\n".join(x for x in ps.splitlines() if x.startswith(("Push-Location", "# "))
                       and not x.startswith("# Run") and not x.startswith("# Re-create")), "PowerShell")

    methods = ["# Methods", "", f"Generated by BioAutoReport {__version__} from {_plural(len(runs), 'report')} on "
               f"{dt.date.today().isoformat()}. Every input is cited by its SHA-256.", ""]
    for r in runs:
        methods += [f"## {r.number} {r.display}: {r.example}", "", methods_text(r), ""]
    (out / "methods.md").write_text("\n".join(methods), encoding="utf-8", newline="\n")
    rep.h2("Methods")
    rep.text("A methods paragraph for each run, written from its provenance (also in `methods.md`).")
    for r in runs[:200]:
        rep.text(methods_text(r))

    for name, df in (("runs", rt), ("inputs", it), ("provenance", ct), ("versions", vt),
                     ("lineage", lin.drop(columns=["sha256_full"]) if len(lin) else lin)):
        df.to_csv(out / f"{name}.tsv", sep="\t", index=False, lineterminator="\n")
    if rr_rows is not None:
        rr_rows.to_csv(out / "rerun.tsv", sep="\t", index=False, lineterminator="\n")
    rep.meta = _meta(o, {"roots": [str(x) for x in roots]},
                     {"exclude": exclude or [], "rerun": do_rerun, "only": only or [], "rtol": rtol})
    data = {"summary": {"runs": len(runs), "tools": n_tools, "inputs": len(it), "inputs_match": match,
                        "complete_provenance": complete},
            "findings": [t for _, t in F],
            "runs": [{"id": r.id, "tool": r.tool, "subcommand": r.subcommand, "headline": r.headline,
                      "metrics": {k: v for k, v in r.metrics}, "command": r.prov.command,
                      "command_source": r.prov.command_source, "shell_safe": r.shell_safe, "timestamp": r.prov.timestamp,
                      "versions": r.prov.versions, "checks": r.checks, "unhashed": r.unhashed,
                      "inputs": [{"role": f.role, "path": f.resolved or f.path, "sha256": f.sha256,
                                  "status": f.status} for f in r.prov.inputs]} for r in runs]}
    if rr_rows is not None:
        data["rerun"] = rr_rows.to_dict(orient="records")
    rep.write(out, "bioautoreport_collect", data)
    return {"runs": len(runs), "tools": n_tools, "inputs": len(it), "match": match, "complete": complete,
            "findings": F, "rerun": rr_rows}


# ================================================================================================= rerun

def rerun_table(results: list[RR.RerunResult]) -> pd.DataFrame:
    rows = []
    for x in results:
        c = x.comparison
        files = x.files or []
        rows.append({"run": x.run.id, "tool": x.run.display, "status": x.status,
                     "verdict": c.verdict if c else x.reason, "values compared": c.leaves if c else 0,
                     "identical": c.identical if c else 0, "within tolerance": c.within_tolerance if c else 0,
                     "different": c.different if c else 0, "text or structure different": (c.text_different +
                                                                                          c.only_committed +
                                                                                          c.only_rerun) if c else 0,
                     "max relative difference": c.max_rel_diff if c else None,
                     "tables identical": f"{sum(f['result'] == 'identical' for f in files)}/{len(files)}"
                     if files else "", "seconds": round(x.seconds, 1), "note": x.reason if c else ""})
    return pd.DataFrame(rows)


def rerun_findings(rows: pd.DataFrame, rtol: float) -> list[tuple[str, str]]:
    F = []
    done = rows[rows["status"] == "rerun"]
    if done.empty:
        return [("warn", "No run could be repeated (inputs missing or commands not recorded).")]
    ident = done[done["verdict"] == "identical"]
    tol = done[done["verdict"].str.startswith("reproduced")]
    drift = done[done["verdict"] == "numbers drift"]
    diff = done[done["verdict"] == "different"]
    F.append(("good" if len(ident) + len(tol) == len(done) else "warn",
              f"**{len(ident) + len(tol)} of {len(done)}** repeated runs reproduce their committed JSON "
              f"({len(ident)} bit-for-bit, {len(tol)} within a relative tolerance of {rtol:g}); "
              f"{int(done['values compared'].sum()):,} values compared."))
    if len(drift):
        F.append(("warn", f"{_join(drift['run'].str.split('/').str[-1])}: only floating-point numbers move (largest "
                          f"relative difference {drift['max relative difference'].max():.1e}); no category, "
                          "count or label changes. Typical of numerical optimisation run with other library "
                          "versions."))
    if len(diff):
        F.append(("bad", f"{_join(diff['run'].str.split('/').str[-1])}: labels or structure differ from the "
                         "committed report."))
    sk = rows[rows["status"] == "skipped"]
    if len(sk):
        F.append(("info", f"{_plural(len(sk), 'run')} skipped: {_join(sorted(set(sk['verdict'].str.split(':').str[0])))}."))
    fl = rows[rows["status"] == "failed"]
    if len(fl):
        F.append(("bad", f"{_plural(len(fl), 'run')} failed: {_join(fl['run'] + ' (' + fl['verdict'] + ')')}."))
    return F


def rerun_section(rep: Report, rows: pd.DataFrame, results: list[RR.RerunResult], out: Path, o: Options,
                  rtol: float):
    rep.h2("Do the runs reproduce?")
    rep.text("Each recorded command is run again on the same inputs into a temporary folder, and the new JSON is "
             f"compared value by value with the committed one (relative tolerance {rtol:g}; dates and the "
             "provenance block are ignored). Tables (TSV, Newick, FASTA…) are compared byte for byte.")
    if o.plots:
        rep.figure(PL.rerun_summary(rows, out / "plots" / "rerun.png"))
    rep.table(rows, max_rows=500)
    ex = []
    for x in results:
        if x.comparison:
            for path, a, b, rel in x.comparison.examples:
                ex.append({"run": x.run.id.split("/")[-1], "value": path, "committed": a, "rerun": b,
                           "relative difference": rel})
    if ex:
        rep.table(pd.DataFrame(ex), max_rows=300, collapsed=True, caption="Values that differ (first 25 per run)",
                  search=True)
    ft = pd.DataFrame([{"run": x.run.id.split("/")[-1], **f} for x in results for f in x.files])
    if len(ft):
        rep.table(ft[ft["result"] != "identical"], max_rows=300, collapsed=True,
                  caption="Output tables that are not byte-identical")
    cmd = pd.DataFrame([{"run": x.run.id, "command run": P.quote_posix(x.argv), "stderr (last lines)": x.stderr_tail}
                        for x in results if x.status != "skipped"])
    if len(cmd):
        rep.table(cmd, collapsed=True, caption="Commands executed")


def run_rerun(roots: list[str], outdir: str, o: Options, only: list[str] | None = None,
              exclude: list[str] | None = None, timeout: int = 900, rtol: float = 1e-6, keep: str | None = None) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    roots_p = [Path(r) for r in roots]
    base = roots_p[0].resolve() if roots_p[0].is_dir() else roots_p[0].resolve().parent
    runs = [r for r in C.collect(roots_p, base, exclude) if not only or any(x in r.id for x in only)]
    if not runs:
        raise ValueError("no report JSON of tools 01-09 matches")
    results = []
    for i, r in enumerate(runs, 1):
        o.log(f"[{i}/{len(runs)}] {r.id}")
        results.append(RR.rerun(r, workdir=Path(keep) if keep else None, timeout=timeout, rtol=rtol, log=o.log))
    rows = rerun_table(results)
    done = rows[rows["status"] == "rerun"]
    ok = done["verdict"].isin(["identical", "reproduced (within tolerance)"]).sum()
    rep = Report(title=o.name or f"Do {_plural(len(runs), 'run')} reproduce?",
                 subtitle="Every recorded command run again on the same inputs and compared with the committed "
                          "report", tool="BioAutoReport · rerun")
    rep.tiles = [(len(done), "runs repeated"), (int((done["verdict"] == "identical").sum()), "bit-for-bit identical",
                                               "good"),
                 (int(ok), "reproduced (incl. tolerance)", "good" if ok == len(done) else "warn"),
                 (int((done["verdict"] == "numbers drift").sum()), "numbers drift", "warn"),
                 (int((rows["status"] == "skipped").sum()), "skipped"),
                 (f"{done['seconds'].sum():.0f} s", "compute time")]
    rep.h2("Key findings")
    F = rerun_findings(rows, rtol)
    rep.findings(F)
    rerun_section(rep, rows, results, out, o, rtol)
    rows.to_csv(out / "rerun.tsv", sep="\t", index=False, lineterminator="\n")
    rep.meta = _meta(o, {"roots": roots}, {"only": only or [], "timeout": timeout, "rtol": rtol})
    rep.write(out, "bioautoreport_rerun", {"summary": {"runs": len(runs), "repeated": len(done),
                                                       "reproduced": int(ok)},
                                           "findings": [t for _, t in F], "runs": rows.to_dict(orient="records")})
    return {"rows": rows, "findings": F}


# ================================================================================================= table

def table_findings(ts: TS.TableStats, alpha: float = 0.05) -> list[tuple[str, str]]:
    F = []
    df = ts.df
    if ts.group and len(ts.tests):
        sig = ts.tests[ts.tests["q"] < alpha]
        F.append(("info", f"**{len(sig)} of {len(ts.tests)}** numeric columns differ between the "
                          f"{len(ts.group_counts[ts.group_counts >= 3])} `{ts.group}` groups (q < {alpha})."))
        for _, r in sig.head(3).iterrows():
            eff = f"{r['effect size']} {r['effect']:.2f}"
            F.append(("good", f"**{r['column']}**: highest in {r['highest median']}, lowest in {r['lowest median']}"
                              f" ({r['test']}, {eff}, q {_eq(r['q'])})."))
    if ts.target and len(ts.target_table):
        tt = ts.target_table
        sig = tt[tt["q"] < alpha]
        top = tt.iloc[0]
        F.append(("info", f"**{len(sig)} of {len(tt)}** columns correlate with **{ts.target}** (Spearman, q < "
                          f"{alpha}); strongest: {top['column']} (ρ = {top['spearman_rho']:.2f}, q {_eq(top['q'])})."))
    if len(ts.pairs):
        nonred = ts.pairs[~ts.pairs["redundant (|ρ| ≥ 0.95)"]]
        red = ts.pairs[ts.pairs["redundant (|ρ| ≥ 0.95)"]]
        if len(nonred):
            r = nonred.iloc[0]
            F.append(("info", f"Strongest non-redundant correlation: **{r['column 1']}** and **{r['column 2']}** "
                              f"(ρ = {r['spearman_rho']:.2f}, n = {r['n']:,}, q {_eq(r['q'])})."))
        if len(red):
            F.append(("warn", f"{_plural(len(red), 'pair')} of columns are near-duplicates (|ρ| ≥ 0.95), e.g. "
                              f"{red.iloc[0]['column 1']} and {red.iloc[0]['column 2']}: count them once."))
    pr = ts.profile
    miss = pr[pr["missing"] > 0]
    if len(miss):
        F.append(("warn", f"{_plural(len(miss), 'column')} have missing values: "
                          + _join([f"{r.column} ({r.missing:,})" for r in miss.itertuples()], 4) + "."))
    if "outliers (|robust z| > 3.5)" in pr:
        out = pr[pr["outliers (|robust z| > 3.5)"].fillna(0) > 0].sort_values("outliers (|robust z| > 3.5)",
                                                                               ascending=False)
        if len(out):
            col = "outliers (|robust z| > 3.5)"
            F.append(("info", "Columns with the most outliers (|robust z| > 3.5): " + _join(
                [f"{r['column']} ({int(r[col]):,})" for _, r in out.iterrows()], 3) + "."))
    const = pr[pr["kind"].isin(["constant", "empty"])]
    if len(const):
        F.append(("warn", f"Constant or empty columns: {_join(const['column'])}."))
    return F


def run_table(path: str, outdir: str, o: Options, group: str | None = None, target: str | None = None,
              sep: str | None = None, columns: list[str] | None = None, exclude: list[str] | None = None,
              alpha: float = 0.05) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    ts = TS.analyse(Path(path), group, target, sep, columns, exclude)
    df = ts.df
    title = o.name or Path(path).name
    rep = Report(title=title, subtitle=f"{df.shape[0]:,} rows × {df.shape[1]} columns from {Path(path).name}"
                 + (f", grouped by {group}" if group else "") + (f", against {target}" if target else ""),
                 tool="BioAutoReport · table")
    n_sig_c = int((ts.pairs["q"] < alpha).sum()) if len(ts.pairs) else 0
    miss_pct = 100 * df.isna().to_numpy().mean() if df.size else 0
    rep.tiles = [(f"{df.shape[0]:,}", "rows"), (df.shape[1], "columns"), (len(ts.numeric), "numeric columns"),
                 (f"{miss_pct:.1f} %", "missing cells", "warn" if miss_pct > 5 else "good"),
                 (f"{n_sig_c}/{len(ts.pairs)}", f"correlated pairs (q < {alpha})")]
    if group and len(ts.tests):
        rep.tiles.append((f"{int((ts.tests['q'] < alpha).sum())}/{len(ts.tests)}", f"differ by {group}"))
    rep.h2("Key findings")
    F = table_findings(ts, alpha)
    rep.findings(F)
    rep.note("Rank-based tests throughout (no normality assumed): Spearman ρ, Kruskal–Wallis or Mann–Whitney; "
             "q = Benjamini–Hochberg FDR within each family of tests. Associations, not causes.")
    figs = out / "plots"
    if group:
        rep.h2(f"Differences by {group}")
        gc = ts.group_counts.rename_axis(group).reset_index(name="rows")
        rep.table(gc, max_rows=60, caption=f"rows per {group}")
        if len(ts.tests):
            top = ts.tests["column"].head(6).tolist()
            if o.plots:
                rep.figure(PL.group_panels(df, group, top, figs / "groups.png"),
                           "The six columns with the largest effect sizes; boxes span the quartiles, points are the "
                           "rows (up to 400 per group).")
            rep.table(ts.tests, max_rows=200, search=True)
            rep.table(ts.medians, max_rows=200, collapsed=True, caption=f"Median of each column per {group}")
            ts.tests.to_csv(out / "group_tests.tsv", sep="\t", index=False, lineterminator="\n")
    if target:
        rep.h2(f"What goes with {target}")
        if o.plots:
            rep.figure(PL.target_panels(df, target, ts.target_table, figs / "target.png", group))
        rep.table(ts.target_table, max_rows=200, search=True)
        ts.target_table.to_csv(out / "target_correlations.tsv", sep="\t", index=False, lineterminator="\n")
    if len(ts.numeric) > 1:
        rep.h2("Correlations")
        if o.plots:
            rep.figure(PL.correlation_heatmap(ts.rho, figs / "correlations.png"),
                       "Spearman ρ between numeric columns, ordered by hierarchical clustering on 1 − |ρ|.")
        rep.table(ts.pairs, max_rows=300, search=True, collapsed=len(ts.pairs) > 40)
        ts.pairs.to_csv(out / "correlations.tsv", sep="\t", index=False, lineterminator="\n")
    rep.h2("Distributions")
    if o.plots:
        order = ts.tests["column"].tolist() if group and len(ts.tests) else ts.numeric
        rep.figure(PL.distributions(df, order, figs / "distributions.png", group))
    rep.h2("Column profile")
    rep.table(ts.profile, max_rows=500, search=True)
    ts.profile.to_csv(out / "profile.tsv", sep="\t", index=False, lineterminator="\n")
    rep.h2("Data preview")
    rep.table(df.head(200), max_rows=200, collapsed=True, search=True)
    sha = P.sha256_file(Path(path))
    rep.meta = _meta(o, {"table": {"path": str(path), "sha256": sha}},
                     {"group": group, "target": target, "sep": sep, "columns": columns, "exclude": exclude,
                      "alpha": alpha, "tests": "Spearman; Kruskal-Wallis (k > 2) or Mann-Whitney (k = 2); "
                                               "Benjamini-Hochberg"})
    rep.write(out, "bioautoreport_table", {
        "summary": {"rows": int(df.shape[0]), "columns": int(df.shape[1]), "numeric": len(ts.numeric),
                    "correlated_pairs": n_sig_c, "pairs_tested": len(ts.pairs)},
        "findings": [t for _, t in F], "group_tests": ts.tests.to_dict(orient="records") if len(ts.tests) else [],
        "target": ts.target_table.to_dict(orient="records") if len(ts.target_table) else [],
        "top_correlations": ts.pairs.head(50).to_dict(orient="records") if len(ts.pairs) else [],
        "profile": ts.profile.replace({np.nan: None}).to_dict(orient="records")})
    return {"stats": ts, "findings": F}


__all__ = ["Options", "run_collect", "run_rerun", "run_table", "clean"]
