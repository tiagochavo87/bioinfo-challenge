"""Self-contained HTML, Markdown and JSON reports built from simple blocks (same layout as tools 01-09)."""
from __future__ import annotations

import base64
import html
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

CSS = """
:root{--accent:#5b3fa8;--accent2:#8b6fd6;--ok:#2a9d8f;--bad:#e4572e;--warn:#f2a600;--ink:#1f2937;--muted:#6b7280;
--line:#e5e7eb}
body{font-family:system-ui,-apple-system,'Segoe UI',sans-serif;max-width:1180px;margin:0 auto 3rem;padding:0 1rem;
color:var(--ink);line-height:1.55}
header.band{background:linear-gradient(120deg,#3b2a78,#5b3fa8 55%,#8b6fd6);color:#fff;border-radius:0 0 14px 14px;
padding:1.6rem 1.8rem 1.2rem;margin-bottom:1.2rem}
header.band h1{margin:0 0 .2rem;font-size:1.75rem}header.band p{margin:0;opacity:.9}
header.band .tool{font-size:.8rem;letter-spacing:.08em;text-transform:uppercase;opacity:.8}
h2{margin-top:2.4rem;border-bottom:2px solid var(--line);padding-bottom:.3rem;scroll-margin-top:1rem}
h3{margin:1.4rem 0 .4rem;color:var(--accent)}
.tiles{display:flex;gap:12px;flex-wrap:wrap;margin:1.2rem 0}
.tile{flex:1 1 150px;border:1px solid var(--line);border-radius:10px;padding:.8rem 1rem;border-top:4px solid var(--accent2);
background:#fff}
.tile b{display:block;font-size:1.6rem}.tile span{color:var(--muted);font-size:.85rem}
.tile.good{border-top-color:var(--ok)}.tile.bad{border-top-color:var(--bad)}.tile.warn{border-top-color:var(--warn)}
nav.toc{background:#f8f7fc;border:1px solid var(--line);border-radius:10px;padding:.6rem 1rem;font-size:.88rem}
nav.toc a{color:var(--accent);text-decoration:none;margin-right:1.1rem;white-space:nowrap;line-height:1.9}
.findings{display:grid;gap:8px;margin:1rem 0 .6rem}
.finding{border-left:5px solid var(--accent2);background:#f8f7fc;padding:.55rem .9rem;border-radius:0 8px 8px 0}
.finding.good{border-color:var(--ok);background:#effaf8}.finding.bad{border-color:var(--bad);background:#fdf0ec}
.finding.warn{border-color:var(--warn);background:#fff8e6}
.finding b.tag{font-size:.72rem;text-transform:uppercase;letter-spacing:.06em;margin-right:.5rem;color:var(--muted)}
table{border-collapse:collapse;font-size:.83rem;margin:.6rem 0;display:block;overflow-x:auto;max-width:100%}
th,td{border-bottom:1px solid var(--line);padding:.3rem .6rem;text-align:left;vertical-align:top}
th{background:#f9fafb;cursor:pointer;user-select:none;position:sticky;top:0}th:hover{background:#efedf8}
td.num{text-align:right;font-variant-numeric:tabular-nums}
tr:hover td{background:#fbfaff}
figure{margin:1rem 0}figure img{max-width:100%;border:1px solid var(--line);border-radius:8px}
figcaption{color:var(--muted);font-size:.85rem;margin-top:.2rem}
.muted{color:var(--muted);font-size:.85rem}p.lead{font-size:1.02rem}
code{background:#f3f4f6;padding:0 .25rem;border-radius:4px}
details{margin:.6rem 0}summary{cursor:pointer;color:var(--accent);font-weight:600}
input.filter{margin:.4rem 0;padding:.3rem .6rem;border:1px solid var(--line);border-radius:6px;width:260px}
.sev-error{color:#b91c1c;font-weight:600}.sev-warning{color:#b45309;font-weight:600}.sev-info{color:var(--muted)}
.v-good{color:#047857;font-weight:600}.v-bad{color:#b91c1c;font-weight:600}
.cards{display:grid;grid-template-columns:repeat(auto-fill,minmax(330px,1fr));gap:12px;margin:1rem 0}
.card{border:1px solid var(--line);border-radius:10px;padding:.75rem 1rem;border-top:4px solid var(--accent2);background:#fff}
.card.good{border-top-color:var(--ok)}.card.bad{border-top-color:var(--bad)}.card.warn{border-top-color:var(--warn)}
.card h4{margin:0;font-size:1rem}.card h4 small{color:var(--muted);font-weight:400}
.card .sub{color:var(--muted);font-size:.8rem;margin:.1rem 0 .4rem}
.card dl{display:grid;grid-template-columns:auto 1fr;gap:.1rem .7rem;font-size:.82rem;margin:.3rem 0}
.card dt{color:var(--muted)}.card dd{margin:0;font-weight:600;font-variant-numeric:tabular-nums}
.card p{font-size:.85rem;margin:.4rem 0 0}.card a{color:var(--accent);font-size:.8rem}
pre.code{background:#1f2937;color:#e5e7eb;padding:.7rem 1rem;border-radius:8px;overflow-x:auto;font-size:.78rem;
line-height:1.45}
footer{margin-top:2.5rem;color:var(--muted);font-size:.8rem;border-top:1px solid var(--line);padding-top:.6rem}
"""

JS = r"""
document.querySelectorAll('table.sortable').forEach(function(t){
  t.querySelectorAll('th').forEach(function(th,i){th.title='click to sort';th.addEventListener('click',function(){
    var tb=t.tBodies[0],rows=Array.from(tb.rows),asc=th.dataset.asc!=='1';th.dataset.asc=asc?'1':'0';
    var num=function(s){var x=parseFloat(s.replace(/[,%\s]/g,''));return isNaN(x)?null:x};
    rows.sort(function(a,b){var x=a.cells[i].innerText,y=b.cells[i].innerText,nx=num(x),ny=num(y);
      var c=(nx!==null&&ny!==null)?nx-ny:x.localeCompare(y);return asc?c:-c});
    rows.forEach(function(r){tb.appendChild(r)});});});});
document.querySelectorAll('input.filter').forEach(function(inp){inp.addEventListener('input',function(){
  var q=inp.value.toLowerCase(),t=document.getElementById(inp.dataset.table);
  Array.from(t.tBodies[0].rows).forEach(function(r){r.style.display=r.innerText.toLowerCase().indexOf(q)>=0?'':'none'});});});
"""

VERDICT_GOOD = ("match", "reproduced", "identical", "ok", "True", "PASS", "complete")
VERDICT_BAD = ("changed", "different", "not reproduced", "failed", "False", "FAIL", "missing")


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
    tiles: list[tuple] = field(default_factory=list)
    blocks: list[tuple[str, object]] = field(default_factory=list)
    meta: dict = field(default_factory=dict)
    tool: str = "BioAutoReport"

    def h2(self, text: str):
        self.blocks.append(("h2", text))

    def h3(self, text: str):
        self.blocks.append(("h3", text))

    def text(self, text: str):
        self.blocks.append(("text", text))

    def lead(self, text: str):
        self.blocks.append(("lead", text))

    def note(self, text: str):
        self.blocks.append(("note", text))

    def findings(self, items: list[tuple[str, str]]):
        """[(kind, text)] with kind good / bad / warn / info: the conclusions, shown first."""
        if items:
            self.blocks.append(("findings", list(items)))

    def table(self, df: pd.DataFrame, max_rows: int = 200, collapsed: bool = False, caption: str = "",
              search: bool = False):
        self.blocks.append(("table", (df.head(max_rows), collapsed, caption, search or len(df) > 25)))
        if len(df) > max_rows:
            self.note(f"… {len(df) - max_rows:,} more rows in the TSV file.")

    def cards(self, items: list[dict]):
        """[{title, tag, sub, metrics: [(label, value)], text, link, kind}] shown as a grid."""
        if items:
            self.blocks.append(("cards", list(items)))

    def code(self, text: str, caption: str = ""):
        self.blocks.append(("code", (text, caption)))

    def figure(self, path: Path | None, caption: str = ""):
        if path:
            self.blocks.append(("figure", (Path(path), caption)))

    # ------------------------------------------------------------ renderers

    def _tile_class(self, t) -> str:
        return f" {t[2]}" if len(t) > 2 and t[2] else ""

    def to_html(self) -> str:
        e = html.escape
        heads = [obj for kind, obj in self.blocks if kind == "h2"]
        out = [f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
               f"<meta name='viewport' content='width=device-width,initial-scale=1'><title>{e(self.title)}</title>"
               f"<style>{CSS}</style></head><body><header class='band'><div class='tool'>{e(self.tool)}</div>"
               f"<h1>{e(self.title)}</h1><p>{e(self.subtitle)}</p></header>"]
        if self.tiles:
            out.append("<div class='tiles'>" + "".join(
                f"<div class='tile{self._tile_class(t)}'><b>{e(str(t[0]))}</b><span>{e(t[1])}</span></div>"
                for t in self.tiles) + "</div>")
        if len(heads) > 2:
            out.append("<nav class='toc'>" + "".join(f"<a href='#{_anchor(h)}'>{e(h)}</a>" for h in heads)
                       + "<a href='#reproducibility'>Reproducibility</a></nav>")
        n_table = 0
        for kind, obj in self.blocks:
            if kind == "h2":
                out.append(f"<h2 id='{_anchor(obj)}'>{e(obj)}</h2>")
            elif kind == "h3":
                out.append(f"<h3>{e(obj)}</h3>")
            elif kind == "text":
                out.append(f"<p>{_inline(obj)}</p>")
            elif kind == "lead":
                out.append(f"<p class='lead'>{_inline(obj)}</p>")
            elif kind == "note":
                out.append(f"<p class='muted'>{_inline(obj)}</p>")
            elif kind == "findings":
                tags = {"good": "fine", "bad": "problem", "warn": "check", "info": "note"}
                out.append("<div class='findings'>" + "".join(
                    f"<div class='finding {k}'><b class='tag'>{tags.get(k, k)}</b>{_inline(t)}</div>"
                    for k, t in obj) + "</div>")
            elif kind == "table":
                df, collapsed, caption, search = obj
                n_table += 1
                tid = f"t{n_table}"
                body = (f"<input class='filter' data-table='{tid}' placeholder='filter rows…'>" if search else "") \
                    + _html_table(df, tid)
                if caption:
                    body = f"<p class='muted'>{_inline(caption)}</p>" + body
                if collapsed:
                    body = f"<details><summary>{len(df):,} rows: show table</summary>{body}</details>"
                out.append(body)
            elif kind == "cards":
                cs = []
                for c in obj:
                    k = f" {c['kind']}" if c.get("kind") else ""
                    tag = f" <small>{e(c['tag'])}</small>" if c.get("tag") else ""
                    dl = "".join(f"<dt>{e(str(a))}</dt><dd>{e(_fmt(b))}</dd>" for a, b in c.get("metrics", []))
                    txt = f"<p>{_inline(c['text'])}</p>" if c.get("text") else ""
                    link = f"<a href='{e(c['link'])}'>open the report</a>" if c.get("link") else ""
                    cs.append(f"<div class='card{k}'><h4>{e(c['title'])}{tag}</h4><div class='sub'>{e(c.get('sub', ''))}"
                              f"</div><dl>{dl}</dl>{txt}{link}</div>")
                out.append("<div class='cards'>" + "".join(cs) + "</div>")
            elif kind == "code":
                text, caption = obj
                if caption:
                    out.append(f"<p class='muted'>{_inline(caption)}</p>")
                out.append(f"<pre class='code'>{e(text)}</pre>")
            elif kind == "figure":
                path, caption = obj
                raw = path.read_bytes()
                b64 = base64.b64encode(raw).decode()
                width = int.from_bytes(raw[16:20], "big") if raw[:8] == b"\x89PNG\r\n\x1a\n" else 0
                size = f" style='width:{round(width / 1.5)}px'" if width else ""
                cap = f"<figcaption>{_inline(caption)}</figcaption>" if caption else ""
                out.append(f"<figure><img src='data:image/png;base64,{b64}' alt='{e(path.stem)}'{size}>{cap}</figure>")
        out.append("<h2 id='reproducibility'>Reproducibility</h2><details><summary>command, input SHA-256, "
                   "parameters, versions</summary><pre class='muted'>" + e(json.dumps(clean(self.meta), indent=2))
                   + "</pre></details>")
        out.append(f"<footer>{e(self.tool)} {e(str(self.meta.get('versions', {}).get('bioautoreport', '')))} · "
                   f"{e(str(self.meta.get('date', '')))} · self-contained report: tables, figures and data are "
                   f"embedded</footer><script>{JS}</script></body></html>")
        return "\n".join(out)

    def to_markdown(self, outdir: Path) -> str:
        L = [f"# {self.title}", "", self.subtitle, ""]
        if self.tiles:
            L += ["| " + " | ".join(t[1] for t in self.tiles) + " |",
                  "|" + "---|" * len(self.tiles),
                  "| " + " | ".join(f"**{t[0]}**" for t in self.tiles) + " |", ""]
        icon = {"good": "✅", "bad": "❌", "warn": "⚠️", "info": "ℹ️"}
        for kind, obj in self.blocks:
            if kind == "h2":
                L += [f"## {obj}", ""]
            elif kind == "h3":
                L += [f"### {obj}", ""]
            elif kind in ("text", "note", "lead"):
                L += [str(obj), ""]
            elif kind == "findings":
                L += [f"- {icon.get(k, '•')} {t}" for k, t in obj] + [""]
            elif kind == "table":
                df, _, caption, _ = obj
                L += ([caption, ""] if caption else []) + [_md_table(df), ""]
            elif kind == "cards":
                for c in obj:
                    L += [f"**{c['title']}**" + (f" ({c['tag']})" if c.get("tag") else "") + (f" · {c['sub']}" if c.get("sub") else ""),
                          ""]
                    L += [f"- {a}: **{_fmt(b)}**" for a, b in c.get("metrics", [])]
                    if c.get("text"):
                        L += [f"- {c['text']}"]
                    if c.get("link"):
                        L += [f"- [report]({c['link']})"]
                    L += [""]
            elif kind == "code":
                text, caption = obj
                L += ([caption, ""] if caption else []) + ["```", text, "```", ""]
            elif kind == "figure":
                path, caption = obj
                L += [f"![{path.stem}]({path.relative_to(outdir).as_posix()})", ""]
                if caption:
                    L += [f"*{caption}*", ""]
        L += ["## Reproducibility", "", "```json", json.dumps(clean(self.meta), indent=2), "```", ""]
        return "\n".join(L)

    def write(self, outdir: Path, stem: str, data: dict) -> dict[str, Path]:
        outdir.mkdir(parents=True, exist_ok=True)
        paths = {"html": outdir / f"{stem}.html", "md": outdir / f"{stem}.md", "json": outdir / f"{stem}.json"}
        paths["html"].write_text(self.to_html(), encoding="utf-8", newline="\n")
        paths["md"].write_text(self.to_markdown(outdir), encoding="utf-8", newline="\n")
        paths["json"].write_text(json.dumps(clean({**data, "meta": self.meta}), indent=2, ensure_ascii=False),
                                 encoding="utf-8", newline="\n")
        return paths


def _anchor(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", str(text).lower()).strip("-")


def _inline(text: str) -> str:
    """Escape, then allow `code` and **bold** (the only markup the reports use)."""
    t = html.escape(str(text))
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    return re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", t)


def _fmt(v) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "–"
    if isinstance(v, (bool, np.bool_)):
        return str(bool(v))
    if isinstance(v, (int, np.integer)):
        return f"{int(v):,}" if abs(int(v)) >= 10000 else str(int(v))
    if isinstance(v, (float, np.floating)):
        return f"{v:.4g}"
    return str(v)


P_COLUMNS = {"p", "q", "p_value", "q_value", "pvalue", "p value", "q value"}


def _html_table(df: pd.DataFrame, tid: str = "") -> str:
    e = html.escape
    head = "".join(f"<th>{e(str(c))}</th>" for c in df.columns)
    rows = []
    for _, r in df.iterrows():
        cells = []
        for c in df.columns:
            v = r[c]
            sv = _fmt(v)
            if str(c).lower() in P_COLUMNS and isinstance(v, (int, float, np.integer, np.floating)) and v == 0:
                sv = "< 1e-300"
            if c == "severity" and v in ("error", "warning", "info"):
                cls = f" class='sev-{v}'"
            elif isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool):
                cls = " class='num'"
            elif sv in VERDICT_GOOD and c in ("verdict", "status", "result", "on disk") or sv.startswith("identical"):
                cls = " class='v-good'"
            elif sv in VERDICT_BAD and c in ("verdict", "status", "result", "on disk"):
                cls = " class='v-bad'"
            else:
                cls = ""
            cells.append(f"<td{cls}>{e(sv)}</td>")
        rows.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table class='sortable' id='{tid}'><thead><tr>{head}</tr></thead><tbody>{''.join(rows)}</tbody></table>"


def _md_table(df: pd.DataFrame) -> str:
    cols = [str(c) for c in df.columns]
    L = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        L.append("| " + " | ".join(_fmt(r[c]).replace("|", "\\|") for c in df.columns) + " |")
    return "\n".join(L)
