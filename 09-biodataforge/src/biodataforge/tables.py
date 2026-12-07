"""Tidying delimited tables: delimiter, header, empty and duplicated columns, NA spellings, stray whitespace,
numbers that are not quite numbers, inconsistent capitalisation, and gene symbols that a spreadsheet turned into dates
(SEPT2 -> 2-Sep, MARCH1 -> 1-Mar; Zeeberg et al. 2004, Ziemann et al. 2016)."""
from __future__ import annotations

import csv
import io
import re

import pandas as pd

from .io import open_text

NA_TOKENS = {"", "na", "n/a", "nan", "null", "none", "-", "--", ".", "?", "#n/a", "missing", "nd", "n.d."}
_MONTH = "jan|feb|mar|apr|may|jun|jul|aug|sep|sept|oct|nov|dec"
_DATE_GENE = re.compile(rf"^(\d{{1,2}})[-/ ]({_MONTH})$|^({_MONTH})[-/ ](\d{{1,2}})$", re.I)
_ISO_DATE = re.compile(r"^(19|20)\d\d-\d\d-\d\d( 00:00:00)?$")
_NUM = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$")
_DEC_COMMA = re.compile(r"^[+-]?\d+,\d+$")
_CENSORED = re.compile(r"^[<>]=?\s*[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$")

# what a date-like cell most likely was before a spreadsheet converted it (old symbol / current HGNC symbol)
DATE_GENES = {
    "sep": ["SEPT{n} / SEPTIN{n}"], "sept": ["SEPT{n} / SEPTIN{n}"],
    "mar": ["MARCH{n} / MARCHF{n}", "MARC{n} / MTARC{n}"],
    "dec": ["DEC{n} / DELEC{n}"], "oct": ["OCT{n} / POU family (e.g. OCT4 = POU5F1)"],
    "nov": ["NOV / CCN3"], "apr": ["APR-{n} (aliases)"], "feb": ["FEB{n} (aliases)"],
}


def snake(name: str) -> str:
    s = re.sub(r"[^0-9a-zA-Z]+", "_", str(name).strip()).strip("_")
    s = re.sub(r"([a-z0-9])([A-Z])", r"\1_\2", s).lower()
    return s or "column"


def read_raw(path) -> tuple[pd.DataFrame, str, list]:
    with open_text(path) as fh:
        text = fh.read()
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    counts = {d: sum(ln.count(d) for ln in lines[:50]) for d in ("\t", ",", ";", "|")}
    delim = max(counts, key=counts.get) if max(counts.values()) else "\t"
    rows = list(csv.reader(io.StringIO("\n".join(lines)), delimiter=delim))
    width = max(len(r) for r in rows) if rows else 0
    ragged = sum(len(r) != width for r in rows)
    rows = [r + [""] * (width - len(r)) for r in rows]
    df = pd.DataFrame(rows[1:], columns=rows[0] if rows else [], dtype=str)
    issues = []
    if ragged:
        issues.append(("warning", "ragged", "rows with fewer cells than the widest row (padded)", ragged, ""))
    return df, delim, issues


def tidy_table(df: pd.DataFrame) -> tuple[pd.DataFrame, list, pd.DataFrame]:
    """Returns the tidy table, the issues found and one row per column describing what was done to it."""
    issues, cols = [], []
    df = df.copy()
    orig_names = [str(c) for c in df.columns]
    df.columns = list(range(df.shape[1]))     # positions: duplicated or blank names stay addressable
    # cells: strip whitespace, unify NA spellings
    ws = 0
    for c in df.columns:
        s = df[c].fillna("")
        stripped = s.str.strip()
        ws += int((stripped != s).sum())
        df[c] = stripped
    if ws:
        issues.append(("info", "whitespace", "cells with leading or trailing spaces (stripped)", ws, ""))
    na_seen: dict[str, int] = {}
    for c in df.columns:
        low = df[c].str.lower()
        mask = low.isin(NA_TOKENS)
        for tok, n in df.loc[mask & (df[c] != ""), c].value_counts().items():
            na_seen[tok] = na_seen.get(tok, 0) + int(n)
        df.loc[mask, c] = ""
    if na_seen:
        issues.append(("info", "na_spellings", "missing values written as " + ", ".join(f"'{k}' ({v})" for k, v in
                                                                                    na_seen.items()) + " (now empty)",
                       sum(na_seen.values()), next(iter(na_seen))))
    # columns: empty, unnamed, duplicated names
    empty = [c for c in df.columns if (df[c] == "").all()]
    if empty:
        issues.append(("warning", "empty_columns", "columns with no values (dropped)", len(empty),
                       repr(orig_names[empty[0]])))
    df = df.drop(columns=empty)
    new, seen = [], {}
    renamed = 0
    for pos in df.columns:
        c = orig_names[pos]
        n = snake(c) if c.strip() else "column"
        if n != c:
            renamed += 1
        if n in seen:
            seen[n] += 1
            n = f"{n}_{seen[n]}"
            issues.append(("warning", "duplicate_column", "duplicated column name (suffixed)", 1, c))
        else:
            seen[n] = 1
        new.append(n)
    orig = [orig_names[p] for p in df.columns]
    df.columns = new
    if renamed:
        issues.append(("info", "column_names", "column names converted to snake_case", renamed, orig[0]))
    dups = int(df.duplicated().sum())
    if dups:
        issues.append(("warning", "duplicate_rows", "identical rows", dups, ""))
    for o, c in zip(orig, df.columns):
        cols.append(_column(df, o, c, issues))
    return df, issues, pd.DataFrame(cols)


def _column(df, orig, c, issues) -> dict:
    s = df[c]
    filled = s[s != ""]
    info = {"column": c, "original": orig, "filled": int(len(filled)), "empty": int((s == "").sum()),
            "distinct": int(filled.nunique()), "kind": "text", "action": ""}
    if filled.empty:
        return info
    is_num = filled.str.match(_NUM)
    dec_comma = filled.str.match(_DEC_COMMA)
    cens = filled.str.match(_CENSORED)
    if (is_num | dec_comma | cens).mean() >= 0.9 and (is_num | dec_comma).mean() >= 0.5:
        info["kind"] = "number"
        if dec_comma.any():
            df.loc[s.str.match(_DEC_COMMA), c] = s[s.str.match(_DEC_COMMA)].str.replace(",", ".")
            info["action"] += f"{int(dec_comma.sum())} decimal commas -> points; "
            issues.append(("warning", "decimal_comma", f"'{c}': numbers written with a decimal comma (converted)",
                           int(dec_comma.sum()), filled[dec_comma].iloc[0]))
        if cens.any():
            info["action"] += f"{int(cens.sum())} censored values (< or >) kept as text; "
            issues.append(("warning", "censored", f"'{c}': censored values such as '<0.001' in a numeric column",
                           int(cens.sum()), filled[cens].iloc[0]))
        odd = filled[~(is_num | dec_comma | cens)]
        if len(odd):
            issues.append(("warning", "not_a_number", f"'{c}': text in a numeric column", len(odd), odd.iloc[0]))
        return info
    dates = filled[filled.str.match(_DATE_GENE)]
    symbols = filled.str.match(r"^[A-Za-z][A-Za-z0-9\-\.]{0,15}$").mean()
    if len(dates) and symbols + len(dates) / len(filled) >= 0.8:
        info["kind"] = "gene symbols?"
        info["action"] += f"{len(dates)} date-like values flagged; "
        issues.append(("error", "date_genes", f"'{c}': gene symbols turned into dates by a spreadsheet "
                       f"(e.g. {dates.iloc[0]} -> {guess_gene(dates.iloc[0])})", len(dates), dates.iloc[0]))
    iso = filled[filled.str.match(_ISO_DATE)]
    if len(iso) and len(iso) < len(filled) and symbols > 0.5:
        issues.append(("error", "iso_date_genes", f"'{c}': ISO dates among gene-like values", len(iso), iso.iloc[0]))
    low = filled.str.lower()
    if 1 < filled.nunique() <= 50 and low.nunique() < filled.nunique():
        variants = [v for v in filled.unique() if (low == v.lower()).sum() and v != v.lower()]
        issues.append(("warning", "case_variants", f"'{c}': the same category in different capitalisation "
                       f"({filled.nunique()} spellings, {low.nunique()} categories)",
                       int(filled.nunique() - low.nunique()), variants[0] if variants else ""))
        info["kind"] = "category"
    elif 1 < filled.nunique() <= 50:
        info["kind"] = "category"
    return info


def guess_gene(cell: str) -> str:
    m = _DATE_GENE.match(cell.strip())
    if not m:
        return ""
    day = m.group(1) or m.group(4)
    mon = (m.group(2) or m.group(3)).lower()
    opts = DATE_GENES.get(mon, [])
    return " or ".join(o.format(n=int(day)) for o in opts) or "unknown"


def date_gene_table(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for c in df.columns:
        for v in df[c][df[c].str.match(_DATE_GENE)].unique():
            rows.append({"column": c, "value": v, "count": int((df[c] == v).sum()), "was_probably": guess_gene(v)})
    return pd.DataFrame(rows, columns=["column", "value", "count", "was_probably"])
