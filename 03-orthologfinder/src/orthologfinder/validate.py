"""Check RBH pairs against a reference: shared gene names, product names or a user list of pairs."""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

UNINFORMATIVE = re.compile(r"^(hypothetical|uncharacteri[sz]ed|conserved hypothetical|predicted protein|"
                           r"putative uncharacterized|(expressed )?protein of unknown function|unknown|orf\d*|ycf\d*$|$)")


def norm_gene(name: str) -> str:
    """Gene symbols: case-insensitive; exon/copy suffixes are not used in GenBank gene names."""
    return str(name or "").strip().lower()


def norm_product(name: str) -> str:
    s = str(name or "").lower()
    s = re.sub(r"\b(putative|probable|possible|predicted)\b", " ", s)
    s = re.sub(r"[^a-z0-9]+", " ", s)
    s = re.sub(r"\s+", " ", s).strip()
    return "" if UNINFORMATIVE.match(s) else s


STOP = {"protein", "subunit", "chain", "family", "type", "component", "the", "of", "and", "like", "domain",
        "containing", "related", "superfamily", "subfamily", "precursor", "enzyme", "system"}
SYNONYMS = {"longation": "elongation", "1": "i", "2": "ii", "3": "iii", "4": "iv"}


def product_tokens(label: str) -> set[str]:
    return {SYNONYMS.get(t, t) for t in label.split() if t not in STOP}


def product_similarity(x: str, y: str) -> float:
    """Overlap coefficient |A∩B| / min(|A|, |B|) of the informative words of two normalized product names.

    "lipoprotein" vs "mycoplasma specific lipoprotein A" scores 1; "chaperonin GroEL" vs "60 kDa chaperonin
    Cpn60" scores 0.5; "GTP pyrophosphokinase" vs "guanosine polyphosphate pyrophosphohydrolase" scores 0.
    """
    a, b = product_tokens(x), product_tokens(y)
    return len(a & b) / min(len(a), len(b)) if a and b else 0.0


def label_series(table: pd.DataFrame, key: str) -> pd.Series:
    if key == "gene":
        return table["gene"].map(norm_gene)
    if key == "product":
        return table["product"].map(norm_product)
    raise ValueError(key)


def validate_by_label(rbh: pd.DataFrame, table_a: pd.DataFrame, table_b: pd.DataFrame,
                      key: str = "gene", min_similarity: float = 0.5) -> tuple[dict, pd.DataFrame]:
    """Compare RBH pairs with the pairs implied by identical labels in both proteomes.

    * precision = RBH pairs whose labels agree / RBH pairs where both proteins carry a label
    * recall    = labels shared by both proteomes that are recovered by at least one RBH pair

    Gene symbols must be identical. Product names are written in many ways ("DNA gyrase A subunit" vs
    "DNA gyrase subunit A"), so they agree when the overlap coefficient of their informative words is at least
    ``min_similarity``; recall still counts only identical product names (a lower bound).
    """
    la, lb = label_series(table_a, key), label_series(table_b, key)
    df = rbh[["a", "b"]].copy()
    df["label_a"] = df["a"].map(la).fillna("")
    df["label_b"] = df["b"].map(lb).fillna("")
    both = (df["label_a"] != "") & (df["label_b"] != "")
    if key == "product":
        df["similarity"] = [product_similarity(x, y) if x and y else float("nan")
                            for x, y in zip(df["label_a"], df["label_b"])]
        same = df["similarity"] >= min_similarity
    else:
        same = df["label_a"] == df["label_b"]
    df["agreement"] = "unlabelled"
    df.loc[both & same, "agreement"] = "match"
    df.loc[both & ~same, "agreement"] = "mismatch"
    shared = (set(la[la != ""]) & set(lb[lb != ""]))
    found = set(df.loc[df["label_a"] == df["label_b"], "label_a"])
    n_match = int((df["agreement"] == "match").sum())
    n_mis = int((df["agreement"] == "mismatch").sum())
    missed = sorted(shared - found)
    summary = {
        "key": key, "rbh_pairs": int(len(df)), "labelled_pairs": int(both.sum()),
        "match": n_match, "mismatch": n_mis,
        "precision": n_match / (n_match + n_mis) if (n_match + n_mis) else float("nan"),
        "shared_labels": len(shared), "recovered_labels": len(found & shared),
        "recall": len(found & shared) / len(shared) if shared else float("nan"),
        "missed_labels": missed,
    }
    return summary, df


def read_truth_pairs(path: str | Path) -> set[tuple[str, str]]:
    df = pd.read_csv(path, sep=None, engine="python", header=None, comment="#", dtype=str)
    if str(df.iloc[0, 0]).lower() in {"a", "id_a", "protein_a", "query"}:
        df = df.iloc[1:]
    return set(zip(df.iloc[:, 0].str.strip(), df.iloc[:, 1].str.strip()))


def validate_by_pairs(rbh: pd.DataFrame, truth: set[tuple[str, str]], ids_a: set[str],
                      ids_b: set[str]) -> tuple[dict, pd.DataFrame]:
    truth = {(a, b) for a, b in truth if a in ids_a and b in ids_b}
    pred = set(zip(rbh["a"], rbh["b"]))
    tp = pred & truth
    df = rbh[["a", "b"]].copy()
    df["agreement"] = ["match" if p in truth else "not in reference" for p in zip(df["a"], df["b"])]
    summary = {"key": "pairs", "rbh_pairs": len(pred), "reference_pairs": len(truth), "match": len(tp),
               "precision": len(tp) / len(pred) if pred else float("nan"),
               "recall": len(tp) / len(truth) if truth else float("nan"),
               "missed_pairs": sorted(f"{a}\t{b}" for a, b in truth - pred)}
    return summary, df
