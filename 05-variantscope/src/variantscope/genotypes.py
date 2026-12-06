"""Turn the genotype columns of many VCF lines into two allele-index matrices, fast.

Each genotype becomes (allele 1, allele 2) as small integers: 0 = REF, k = k-th ALT, MISSING (-1) for '.',
and ABSENT (-2) as the second allele of a haploid call. Most 1000 Genomes lines hold nothing but
fixed-width diploid GTs ("0|1"), which are decoded with NumPy straight from the bytes of the line;
anything else (FORMAT with more fields, multi-digit alleles, haploid calls) goes through a cached parser.
"""
from __future__ import annotations

import re

import numpy as np

MISSING = -1
ABSENT = -2

_GT_FIRST = re.compile(r"(?:^|\t)([^\t:]*)")
_cache: dict[str, tuple[int, int]] = {}


def decode_gt(gt: str) -> tuple[int, int]:
    """'0|1' -> (0, 1); './.' -> (-1, -1); '1' -> (1, -2); '.' -> (-1, -2); '10/2' -> (10, 2)."""
    hit = _cache.get(gt)
    if hit is not None:
        return hit
    parts = re.split(r"[/|]", gt) if gt else ["."]
    vals = [MISSING if (p in (".", "") or not p.isdigit()) else int(p) for p in parts[:2]]
    if len(vals) == 1:
        vals.append(ABSENT)
    res = (vals[0], vals[1])
    if len(_cache) < 100000:
        _cache[gt] = res
    return res


def parse_block(sample_texts: list[str], formats: list[str], n_samples: int) -> tuple[np.ndarray, np.ndarray]:
    """Decode the sample part ('0|0\\t0|1\\t…') of each line into (A1, A2), int16 matrices of shape (lines, samples)."""
    m = len(sample_texts)
    a1 = np.full((m, n_samples), MISSING, dtype=np.int16)
    a2 = np.full((m, n_samples), MISSING, dtype=np.int16)
    if n_samples == 0 or m == 0:
        return a1, a2
    width = 4 * n_samples - 1
    fast = [i for i in range(m) if formats[i] == "GT" and len(sample_texts[i]) == width]
    if fast:
        buf = ("\t".join(sample_texts[i] for i in fast) + "\t").encode("ascii", "replace")
        arr = np.frombuffer(buf, dtype=np.uint8).reshape(len(fast), n_samples, 4)
        c0, sep, c2 = arr[:, :, 0], arr[:, :, 1], arr[:, :, 2]
        ok = (((c0 >= 48) & (c0 <= 57)) | (c0 == 46)) & (((c2 >= 48) & (c2 <= 57)) | (c2 == 46)) \
            & ((sep == 124) | (sep == 47)) & (arr[:, :, 3] == 9)
        good = ok.all(axis=1)
        idx = np.asarray(fast)[good]
        v0 = np.where(c0[good] == 46, MISSING, c0[good].astype(np.int16) - 48)
        v2 = np.where(c2[good] == 46, MISSING, c2[good].astype(np.int16) - 48)
        a1[idx], a2[idx] = v0, v2
        done = set(idx.tolist())
    else:
        done = set()
    for i in range(m):
        if i in done:
            continue
        txt = sample_texts[i]
        if not formats[i].startswith("GT"):
            continue                               # no genotype field: leave as missing
        gts = _GT_FIRST.findall(txt) if ":" in formats[i] else txt.split("\t")
        if len(gts) != n_samples:
            raise ValueError(f"line has {len(gts)} genotype columns, header declares {n_samples} samples")
        pairs = np.array([decode_gt(g) for g in gts], dtype=np.int16)
        a1[i], a2[i] = pairs[:, 0], pairs[:, 1]
    return a1, a2


def genotype_classes(a1: np.ndarray, a2: np.ndarray) -> dict[str, np.ndarray]:
    """Boolean masks: missing, hom_ref, het, hom_alt (haploid calls count as homozygous)."""
    missing = (a1 < 0) | (a2 == MISSING)
    hap = (a2 == ABSENT) & ~missing
    hom_ref = ~missing & (a1 == 0) & ((a2 == 0) | hap)
    het = ~missing & ~hap & (a1 != a2)
    hom_alt = ~missing & ~hom_ref & ~het
    return {"missing": missing, "hom_ref": hom_ref, "het": het, "hom_alt": hom_alt}


def field_values(sample_text: str, fmt: str, key: str) -> list[str] | None:
    """Raw values of one FORMAT key for every sample of a line (slow path, for a handful of samples)."""
    keys = fmt.split(":")
    if key not in keys:
        return None
    k = keys.index(key)
    out = []
    for s in sample_text.split("\t"):
        p = s.split(":")
        out.append(p[k] if k < len(p) else ".")
    return out
