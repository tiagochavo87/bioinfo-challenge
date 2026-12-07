"""Which contig is which: matching sequence names across assemblies and files by sequence digest, not by name."""
from __future__ import annotations

import re
from itertools import combinations
from pathlib import Path

import pandas as pd

from .io import open_text

_MITO = {"m", "mt", "mito", "mitochondrion", "mitochondria", "chrm", "chrmt", "mtdna", "dna_mt"}
_PREFIX = re.compile(r"^(chromosome|chrom|chr)[_\-]?", re.I)

# how a name in a file was found in a FASTA, from safest to most dangerous
EXACT, ALIAS, KEY, MISSING = "exact", "alias", "name-key", "missing"


def name_key(name: str) -> str:
    """What people mean by a name: 'chr1', 'Chr1', '1' -> '1'; 'chrM', 'MT', 'Mito' -> 'mt'. A guess, never proof."""
    n = name.strip()
    low = n.lower()
    if low in _MITO:
        return "mt"
    k = _PREFIX.sub("", n).lower()
    return "mt" if k in _MITO else k


def compare(tables: dict[str, pd.DataFrame]) -> dict[str, pd.DataFrame]:
    """tables: source label -> scan_fasta() output. Returns sequences (one row per distinct sequence, names per
    source), names (every name of every source classified against every other source) and pairs (summary)."""
    labels = list(tables)
    seq_rows: dict[str, dict] = {}
    for lab, df in tables.items():
        for r in df.itertuples():
            row = seq_rows.setdefault(r.sha512t24u, {"sha512t24u": r.sha512t24u, "md5": r.md5, "length": r.length,
                                                      **{lb: "" for lb in labels}})
            row[lab] = ",".join(filter(None, [row[lab], r.name]))
    sequences = pd.DataFrame(list(seq_rows.values()))
    sequences["sources"] = (sequences[labels] != "").sum(axis=1)
    sequences = sequences.sort_values(["sources", "length"], ascending=[False, False]).reset_index(drop=True)

    by_name = {lab: dict(zip(df.name, df.sha512t24u)) for lab, df in tables.items()}
    by_digest = {lab: {} for lab in labels}
    for lab, df in tables.items():
        for n, d in zip(df.name, df.sha512t24u):
            by_digest[lab].setdefault(d, []).append(n)
    by_key = {lab: {} for lab in labels}
    for lab, df in tables.items():
        for n in df.name:
            by_key[lab].setdefault(name_key(n), []).append(n)
    length = {lab: dict(zip(df.name, df.length)) for lab, df in tables.items()}

    rows = []
    for a in labels:
        for b in labels:
            if a == b:
                continue
            for name, dig in by_name[a].items():
                same = by_digest[b].get(dig, [])
                if name in by_name[b]:
                    status = "identical" if by_name[b][name] == dig else "same name, different sequence"
                    other = name
                elif same:
                    status, other = "renamed", ",".join(same)
                else:
                    keyed = by_key[b].get(name_key(name), [])
                    status = "name-key match, different sequence" if keyed else "absent"
                    other = ",".join(keyed)
                lb = length[b].get(other.split(",")[0]) if other else None
                rows.append({"source": a, "name": name, "length": length[a][name], "other_source": b,
                             "other_name": other, "other_length": lb, "status": status})
    names = pd.DataFrame(rows, columns=["source", "name", "length", "other_source", "other_name", "other_length",
                                        "status"])
    pairs = []
    for a, b in combinations(labels, 2):
        sub = names[(names.source == a) & (names.other_source == b)]
        sa, sb = set(by_name[a].values()), set(by_name[b].values())
        pairs.append({"source_a": a, "source_b": b, "sequences_a": len(sa), "sequences_b": len(sb),
                      "shared_sequences": len(sa & sb),
                      "shared_bp": int(sequences.loc[sequences.sha512t24u.isin(sa & sb), "length"].sum()),
                      "identical_names": int((sub.status == "identical").sum()),
                      "renamed": int((sub.status == "renamed").sum()),
                      "same_name_different_sequence": int((sub.status == "same name, different sequence").sum()),
                      "name_key_different_sequence": int((sub.status == "name-key match, different sequence").sum()),
                      "only_in_a": len(sa - sb), "only_in_b": len(sb - sa)})
    return {"sequences": sequences, "names": names, "pairs": pd.DataFrame(pairs)}


def alias_table(sequences: pd.DataFrame, labels: list[str]) -> pd.DataFrame:
    """One row per sequence found in at least two sources: the name each source gives it (an alias file)."""
    sub = sequences[sequences["sources"] >= 2]
    return sub[["sha512t24u", "length", *labels]].reset_index(drop=True)


class Resolver:
    """Maps contig names used in a file to the names of one FASTA. Order of trust: exact name, an alias row
    (two names of the same sequence), then - only if allowed - the name heuristic (chr prefix, MT/chrM)."""

    def __init__(self, target_names, aliases: pd.DataFrame | None = None, allow_key: bool = False):
        self.target = list(target_names)
        tset = set(self.target)
        self.alias: dict[str, str] = {}
        if aliases is not None and not aliases.empty:
            cols = [c for c in aliases.columns if c not in ("sha512t24u", "md5", "length", "sources")]
            for _, r in aliases[cols].iterrows():
                names = [x for c in cols for x in str(r[c]).split(",") if x and x != "nan"]
                hits = [x for x in names if x in tset]
                if hits:
                    for x in names:
                        self.alias.setdefault(x, hits[0])
        self.allow_key = allow_key
        self.key: dict[str, list[str]] = {}
        for n in self.target:
            self.key.setdefault(name_key(n), []).append(n)

    def resolve(self, name: str) -> tuple[str | None, str]:
        if name in self.target:
            return name, EXACT
        if name in self.alias:
            return self.alias[name], ALIAS
        k = self.key.get(name_key(name), [])
        if len(k) == 1:
            return (k[0], KEY) if self.allow_key else (None, KEY)
        return None, MISSING

    def mapping(self, names) -> dict[str, str]:
        out = {}
        for n in names:
            t, how = self.resolve(n)
            if t is not None:
                out[n] = t
        return out


def read_aliases(path) -> pd.DataFrame:
    """An alias table written by `biodataforge contigs`, or any TSV/CSV whose columns are naming systems
    (e.g. NCBI's assembly_report.txt: Sequence-Name, GenBank-Accn, RefSeq-Accn, UCSC-style-name)."""
    with open_text(path) as fh:
        lines = fh.read().splitlines()
    header_idx = 0
    for i, ln in enumerate(lines):  # NCBI assembly reports: last '#' line is the header
        if ln.startswith("# Sequence-Name"):
            header_idx = i
    if lines and lines[header_idx].startswith("# "):
        lines[header_idx] = lines[header_idx][2:]
    body = [ln for i, ln in enumerate(lines) if i >= header_idx and (i == header_idx or not ln.startswith("#"))]
    sep = "\t" if "\t" in body[0] else ","
    rows = [ln.split(sep) for ln in body if ln.strip()]
    df = pd.DataFrame(rows[1:], columns=[c.strip() for c in rows[0]]).fillna("")
    drop = [c for c in df.columns if c.lower() in ("sequence-role", "assigned-molecule-location/type",
                                                    "relationship", "sequence-length", "assembly-unit")]
    df = df.drop(columns=drop).replace("na", "")
    return df


def describe_usage(used: dict[str, int], resolver: Resolver) -> pd.DataFrame:
    rows = []
    for name, n in used.items():
        t, how = resolver.resolve(name)
        rows.append({"name": name, "records": n, "fasta_name": t or "", "found_by": how})
    return pd.DataFrame(rows, columns=["name", "records", "fasta_name", "found_by"])


def label_of(path) -> str:
    from .io import stem
    return stem(Path(path))
