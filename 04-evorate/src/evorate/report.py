"""Self-contained HTML, Markdown and JSON reports built from simple blocks."""
from __future__ import annotations

import base64
import html
import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

CSS = """
body{font-family:system-ui,-apple-system,'Segoe UI',sans-serif;max-width:1180px;margin:2rem auto;padding:0 1rem;
color:#1f2937;line-height:1.5}
h1{margin-bottom:.2rem}h2{margin-top:2.2rem;border-bottom:2px solid #e5e7eb;padding-bottom:.3rem}
.sub{color:#6b7280;margin-top:0}.tiles{display:flex;gap:12px;flex-wrap:wrap;margin:1.2rem 0}
.tile{flex:1 1 150px;border:1px solid #e5e7eb;border-radius:10px;padding:.8rem 1rem;border-top:4px solid #0f766e}
.tile b{display:block;font-size:1.6rem}.tile span{color:#6b7280;font-size:.85rem}
table{border-collapse:collapse;font-size:.85rem;margin:.6rem 0;display:block;overflow-x:auto;max-width:100%}
th,td{border-bottom:1px solid #e5e7eb;padding:.3rem .6rem;text-align:left;vertical-align:top}
th{background:#f9fafb}img{max-width:100%;margin:.6rem 0}.muted{color:#6b7280;font-size:.85rem}
.pill{border-radius:999px;padding:.05rem .55rem;font-size:.75rem;color:#fff}
.purifying{background:#257de0}.positive{background:#e4572e}.ns{background:#6b7280}.fewsyn{background:#b45309}.ident{background:#9ca3af}
code{background:#f3f4f6;padding:0 .25rem;border-radius:4px}
"""


PILLS = {"purifying": "purifying", "positive": "positive", "not significant": "ns",
         "too few synonymous changes": "fewsyn", "identical": "ident"}


def clean(o):
    """Make numpy / NaN values JSON-serializable."""
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set)):
        return [clean(v) for v in o]
    if o is pd.NA or o is pd.NaT:
        return None
    if hasattr(o, "item") and not isinstance(o, (str, bytes)):
        o = o.item()
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return None
    return o


@dataclass
class Report:
    title: str
    subtitle: str = ""
    tiles: list[tuple[str, str]] = field(default_factory=list)
    blocks: list[tuple[str, object]] = field(default_factory=list)
    meta: dict = field(default_factory=dict)

    def h2(self, text: str):
        self.blocks.append(("h2", text))

    def text(self, text: str):
        self.blocks.append(("text", text))

    def table(self, df: pd.DataFrame, max_rows: int = 200):
        self.blocks.append(("table", df.head(max_rows)))
        if len(df) > max_rows:
            self.text(f"… {len(df) - max_rows} more rows in the TSV file.")

    def figure(self, path: Path):
        self.blocks.append(("figure", Path(path)))

    # ------------------------------------------------------------ renderers

    def to_html(self) -> str:
        e = html.escape
        out = [f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>{e(self.title)}</title>"
               f"<style>{CSS}</style></head><body><h1>{e(self.title)}</h1><p class='sub'>{e(self.subtitle)}</p>"]
        if self.tiles:
            out.append("<div class='tiles'>" + "".join(
                f"<div class='tile'><b>{e(v)}</b><span>{e(lab)}</span></div>" for v, lab in self.tiles) + "</div>")
        for kind, obj in self.blocks:
            if kind == "h2":
                out.append(f"<h2>{e(obj)}</h2>")
            elif kind == "text":
                out.append(f"<p>{e(obj)}</p>")
            elif kind == "table":
                out.append(_html_table(obj))
            elif kind == "figure":
                b64 = base64.b64encode(obj.read_bytes()).decode()
                out.append(f"<img src='data:image/png;base64,{b64}' alt='{e(obj.stem)}'>")
        out.append("<h2>Reproducibility</h2><pre class='muted'>" + e(json.dumps(clean(self.meta), indent=2))
                   + "</pre></body></html>")
        return "\n".join(out)

    def to_markdown(self, outdir: Path) -> str:
        L = [f"# {self.title}", "", self.subtitle, ""]
        if self.tiles:
            L += ["| " + " | ".join(lab for _, lab in self.tiles) + " |",
                  "|" + "---|" * len(self.tiles),
                  "| " + " | ".join(f"**{v}**" for v, _ in self.tiles) + " |", ""]
        for kind, obj in self.blocks:
            if kind == "h2":
                L += [f"## {obj}", ""]
            elif kind == "text":
                L += [str(obj), ""]
            elif kind == "table":
                L += [_md_table(obj), ""]
            elif kind == "figure":
                L += [f"![{obj.stem}]({obj.relative_to(outdir).as_posix()})", ""]
        L += ["## Reproducibility", "", "```json", json.dumps(clean(self.meta), indent=2), "```", ""]
        return "\n".join(L)

    def write(self, outdir: Path, stem: str, data: dict) -> dict[str, Path]:
        outdir.mkdir(parents=True, exist_ok=True)
        paths = {"html": outdir / f"{stem}.html", "md": outdir / f"{stem}.md", "json": outdir / f"{stem}.json"}
        paths["html"].write_text(self.to_html(), encoding="utf-8")
        paths["md"].write_text(self.to_markdown(outdir), encoding="utf-8")
        paths["json"].write_text(json.dumps(clean({**data, "meta": self.meta}), indent=2, ensure_ascii=False),
                                 encoding="utf-8")
        return paths


def _fmt(v) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "–"
    if isinstance(v, float):
        return f"{v:.4g}"
    return str(v)


def _html_table(df: pd.DataFrame) -> str:
    e = html.escape
    head = "".join(f"<th>{e(str(c))}</th>" for c in df.columns)
    rows = []
    for _, r in df.iterrows():
        cells = []
        for c in df.columns:
            v = r[c]
            if c == "selection" and v in PILLS:
                cells.append(f"<td><span class='pill {PILLS[v]}'>{e(v)}</span></td>")
            else:
                cells.append(f"<td>{e(_fmt(v))}</td>")
        rows.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(rows)}</tbody></table>"


def _md_table(df: pd.DataFrame) -> str:
    cols = [str(c) for c in df.columns]
    L = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        L.append("| " + " | ".join(_fmt(r[c]).replace("|", "\\|") for c in df.columns) + " |")
    return "\n".join(L)
