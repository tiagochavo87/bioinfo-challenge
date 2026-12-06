"""Allele classification: SNV / MNP / insertion / deletion / complex / symbolic, Ts/Tv and substitution classes."""
from __future__ import annotations

TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

# Pyrimidine-centred classes used for mutational spectra (C>T stands for C>T and G>A, and so on).
SPECTRUM_CLASSES = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
INDEL_TYPES = {"INS", "DEL", "COMPLEX"}
ALL_TYPES = ["SNV", "MNP", "INS", "DEL", "COMPLEX", "SV", "STAR"]


def trim(ref: str, alt: str) -> tuple[str, str, int]:
    """Remove the bases REF and ALT share, suffix first, keeping one base; return (ref, alt, offset of POS)."""
    r, a = ref.upper(), alt.upper()
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    off = 0
    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        r, a, off = r[1:], a[1:], off + 1
    return r, a, off


def allele_type(ref: str, alt: str) -> str:
    """Type of one REF/ALT pair.

    SNV and MNP keep the length; INS / DEL add or remove bases after a shared anchor; COMPLEX changes the
    length and the sequence at once; SV is a symbolic allele (<DEL>, <CN0>, <INS:ME:ALU>) or a breakend;
    STAR is the '*' allele of a deletion that spans the site.
    """
    if alt == "*":
        return "STAR"
    if alt.startswith("<") or "[" in alt or "]" in alt or alt == "." or not alt.isalpha() or not ref.isalpha():
        return "SV"
    r, a, _ = trim(ref, alt)
    if len(r) == len(a):
        return "SNV" if len(r) == 1 else "MNP"
    if len(r) == 1 and a[0] == r[0]:
        return "INS"
    if len(a) == 1 and r[0] == a[0]:
        return "DEL"
    return "COMPLEX"


def indel_length(ref: str, alt: str) -> int:
    """Net length change (+ insertion, − deletion); 0 for same-length alleles."""
    return len(alt) - len(ref)


def snv_change(ref: str, alt: str) -> tuple[str, str] | None:
    """(ref base, alt base) of an SNV after trimming, or None."""
    r, a, _ = trim(ref, alt)
    if len(r) == 1 and len(a) == 1 and r in "ACGT" and a in "ACGT" and r != a:
        return r, a
    return None


def is_transition(r: str, a: str) -> bool:
    return (r, a) in TRANSITIONS


def spectrum_class(r: str, a: str) -> str:
    """Collapse the 12 substitutions into 6 pyrimidine-centred classes (G>A is reported as C>T)."""
    if r in "GA":
        r, a = r.translate(COMPLEMENT), a.translate(COMPLEMENT)
    return f"{r}>{a}"


def context_class(left: str, r: str, a: str, right: str) -> str | None:
    """96-channel trinucleotide label, e.g. 'A[C>T]G', reverse-complemented to a pyrimidine reference."""
    tri = (left + r + right).upper()
    if len(tri) != 3 or any(b not in "ACGT" for b in tri):
        return None
    if r in "GA":
        tri = tri.translate(COMPLEMENT)[::-1]
        a = a.translate(COMPLEMENT)
    return f"{tri[0]}[{tri[1]}>{a}]{tri[2]}"


def context_channels() -> list[str]:
    """All 96 channels in the usual COSMIC order (by class, then 5' base, then 3' base)."""
    out = []
    for cls in SPECTRUM_CLASSES:
        for l5 in "ACGT":
            for r3 in "ACGT":
                out.append(f"{l5}[{cls}]{r3}")
    return out
