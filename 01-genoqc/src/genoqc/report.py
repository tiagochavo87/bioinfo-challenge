"""Export results: JSON, TSV, Markdown and self-contained HTML."""
from __future__ import annotations

import base64
import html
import json
import math
from pathlib import Path

import pandas as pd

from .pipeline import QCResult

_BADGE = {"PASS": "#2a9d8f", "WARN": "#e9a23b", "FAIL": "#d62828"}


def _clean(o):
    """Convert NaN/numpy values into JSON-serializable types."""
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if hasattr(o, "item"):
        o = o.item()
    if isinstance(o, float) and math.isnan(o):
        return None
    return o


def summary_table(result: QCResult) -> pd.DataFrame:
    rows = []
    for r in result.sequences:
        s = r.stats
        rows.append({
            "id": s.id, "status": r.status, "length": s.length, "topology": s.topology,
            "gc_percent": s.gc_percent, "gc_skew": s.gc_skew, "at_skew": s.at_skew,
            "n_count": s.n_count, "n_percent": s.n_percent, "n_gaps": s.n_gaps,
            "ambiguous": s.ambiguous_count, "invalid": s.invalid_count,
            "lowercase_percent": s.lowercase_percent,
            "longest_homopolymer": s.longest_homopolymer, "cpg_obs_exp": s.cpg_obs_exp,
            "gc_outlier_windows": len(r.gc_outliers),
            "ori_estimate": r.ori_ter.get("ori_estimate"), "ter_estimate": r.ori_ter.get("ter_estimate"),
            **{f"count_{k}": v for k, v in s.composition.items()},
        })
    return pd.DataFrame(rows)


def windows_table(result: QCResult) -> pd.DataFrame:
    frames = []
    for r in result.sequences:
        w = r.windows
        frames.append(pd.DataFrame({"id": r.stats.id, "start": w["start"], "end": w["end"], "mid": w["mid"],
                                    "gc_percent": w["gc"], "gc_skew": w["skew"], "cum_gc_skew": w["cum_skew"]}))
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def to_json(result: QCResult) -> dict:
    return _clean({
        "status": result.status,
        "input": {"path": result.input_path, "sha256": result.input_sha256},
        "parameters": {"window": result.window, "step": result.step,
                       "thresholds": result.thresholds.to_dict()},
        "assembly": result.assembly,
        "sequences": [
            {"status": r.status, **r.stats.to_dict(),
             "checks": [c.to_dict() for c in r.checks],
             "gc_outlier_windows": r.gc_outliers, "ori_ter": r.ori_ter}
            for r in result.sequences
        ],
        "meta": result.meta,
    })


def _fmt(v):
    if isinstance(v, float):
        return "NA" if math.isnan(v) else f"{v:,.4g}" if abs(v) < 1000 else f"{v:,.0f}"
    if isinstance(v, int):
        return f"{v:,}"
    return str(v)


def _asm_rows(result: QCResult):
    a = result.assembly
    keys = ["n_sequences", "total_length", "min_length", "max_length", "mean_length",
            "N50", "L50", "N90", "L90", "gc_percent", "n_count", "n_percent", "n_per_100kb",
            "ambiguous_count", "invalid_count"]
    return [(k, _fmt(a[k])) for k in keys]


def to_markdown(result: QCResult, figs: dict[str, Path], outdir: Path) -> str:
    L = [f"# GenoQC report: `{Path(result.input_path).name}`", "",
         f"**Overall status: {result.status}**  ", f"SHA-256: `{result.input_sha256}`  ",
         f"Window/step: {result.window}/{result.step} bp · GenoQC {result.meta['genoqc_version']} · "
         f"{result.meta['timestamp_utc']}", "", "## Assembly summary", "", "| metric | value |", "|---|---|"]
    L += [f"| {k} | {v} |" for k, v in _asm_rows(result)]
    L += ["", "## Per-sequence QC", ""]
    df = summary_table(result)[["id", "status", "length", "gc_percent", "n_percent", "ambiguous",
                                "longest_homopolymer", "cpg_obs_exp", "gc_outlier_windows"]]
    L.append(df.to_markdown(index=False) if _has_tabulate() else df.to_string(index=False))
    for r in result.sequences:
        L += ["", f"### {r.stats.id}: {r.status}", "", "| check | status | value | rule |", "|---|---|---|---|"]
        L += [f"| {c.name} | {c.status} | {c.value} | {c.rule.replace('|', chr(92) + '|')} |" for c in r.checks]
    L += ["", "## Figures", ""]
    for name, p in figs.items():
        L.append(f"![{name}]({p.relative_to(outdir).as_posix()})")
    return "\n".join(L) + "\n"


def _has_tabulate() -> bool:
    try:
        import tabulate  # noqa: F401
        return True
    except ImportError:
        return False


def _img(p: Path) -> str:
    b64 = base64.b64encode(p.read_bytes()).decode()
    return f'<img src="data:image/png;base64,{b64}" alt="{html.escape(p.stem)}">'


def _badge(status: str) -> str:
    return f'<span class="badge" style="background:{_BADGE[status]}">{status}</span>'


def to_html(result: QCResult, figs: dict[str, Path]) -> str:
    e = html.escape
    asm = "".join(f"<tr><th>{e(k)}</th><td>{e(v)}</td></tr>" for k, v in _asm_rows(result))
    df = summary_table(result)
    cols = ["id", "status", "length", "topology", "gc_percent", "gc_skew", "n_percent", "n_gaps",
            "ambiguous", "invalid", "lowercase_percent", "longest_homopolymer", "cpg_obs_exp", "gc_outlier_windows"]
    head = "".join(f"<th>{c}</th>" for c in cols)
    body = ""
    for _, row in df[cols].iterrows():
        body += "<tr>" + "".join(
            f"<td>{_badge(row[c]) if c == 'status' else e(_fmt(row[c]) if not isinstance(row[c], str) else row[c])}</td>"
            for c in cols) + "</tr>"
    details = ""
    for r in result.sequences:
        rows = "".join(f"<tr><td>{e(c.name)}</td><td>{_badge(c.status)}</td><td>{e(c.value)}</td>"
                       f"<td class='muted'>{e(c.rule)}</td></tr>" for c in r.checks)
        ot = r.ori_ter
        ori = (f"<p class='muted'>Cumulative GC skew: min at {ot['ori_estimate']:,} bp, max at "
               f"{ot['ter_estimate']:,} bp (ori/ter candidates for circular bacterial chromosomes).</p>"
               if ot.get("ori_estimate") is not None else "")
        img = _img(figs[f"windows:{r.stats.id}"]) if f"windows:{r.stats.id}" in figs else ""
        details += (f"<details {'open' if len(result.sequences) <= 3 else ''}><summary>{e(r.stats.id)} "
                    f"{_badge(r.status)}</summary><table>{rows}</table>{ori}{img}</details>")
    overview = "".join(f"<figure>{_img(figs[k])}</figure>" for k in
                       ["composition", "gc_hist", "lengths", "dinucleotide_rho"] if k in figs)
    m = result.meta
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>GenoQC: {e(Path(result.input_path).name)}</title>
<style>
body{{font-family:system-ui,-apple-system,Segoe UI,sans-serif;max-width:1100px;margin:2rem auto;padding:0 1rem;color:#1d2731;line-height:1.45}}
h1{{font-size:1.6rem;margin-bottom:.2rem}} h2{{margin-top:2rem;border-bottom:1px solid #dde3ea;padding-bottom:.3rem}}
table{{border-collapse:collapse;font-size:.85rem;margin:.6rem 0;width:100%}} th,td{{border-bottom:1px solid #eef1f4;padding:.3rem .5rem;text-align:left}}
th{{background:#f6f8fa}} .muted{{color:#6b7785;font-size:.8rem}}
.badge{{color:#fff;border-radius:4px;padding:.05rem .45rem;font-size:.75rem;font-weight:600}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:1rem}} figure{{margin:0}} img{{max-width:100%}}
details{{border:1px solid #dde3ea;border-radius:6px;padding:.5rem .8rem;margin:.6rem 0}} summary{{cursor:pointer;font-weight:600}}
.asm{{max-width:420px}} .scroll{{overflow-x:auto}}
</style></head><body>
<h1>GenoQC report {_badge(result.status)}</h1>
<p class="muted">Input: <code>{e(result.input_path)}</code><br>SHA-256: <code>{result.input_sha256}</code><br>
Window {result.window} bp, step {result.step} bp · GenoQC {e(m['genoqc_version'])} · Python {e(m['python'])} · {e(m['timestamp_utc'])}</p>
<h2>Assembly summary</h2><table class="asm">{asm}</table>
<h2>Overview</h2><div class="grid">{overview}</div>
<h2>Per-sequence summary</h2><div class="scroll"><table><tr>{head}</tr>{body}</table></div>
<h2>Per-sequence checks</h2>{details}
<p class="muted">GC% = (G+C)/(A+C+G+T), excluding N/ambiguous bases. Windows with &lt;50% canonical bases are ignored.
GC outliers use robust z = 0.6745·(x − median)/MAD. CpG o/e = f(CG)/(f(C)·f(G)).</p>
</body></html>"""


def write_all(result: QCResult, figs: dict[str, Path], outdir: Path, formats: set[str]) -> dict[str, Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    out = {}
    if "json" in formats:
        p = outdir / "genoqc_report.json"
        p.write_text(json.dumps(to_json(result), indent=2), encoding="utf-8")
        out["json"] = p
    if "tsv" in formats:
        p = outdir / "sequence_summary.tsv"
        summary_table(result).to_csv(p, sep="\t", index=False)
        out["tsv"] = p
        p2 = outdir / "windows.tsv.gz"
        windows_table(result).to_csv(p2, sep="\t", index=False, float_format="%.5g")
        out["windows"] = p2
    if "md" in formats:
        p = outdir / "genoqc_report.md"
        p.write_text(to_markdown(result, figs, outdir), encoding="utf-8")
        out["md"] = p
    if "html" in formats:
        p = outdir / "genoqc_report.html"
        p.write_text(to_html(result, figs), encoding="utf-8")
        out["html"] = p
    return out
