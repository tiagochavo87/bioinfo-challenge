"""Published constants behind every index: masses, hydropathy, dipeptide weights, pKa sets, N-end rule.

Sources (all as used by ExPASy ProtParam unless stated):
  * average and monoisotopic masses of the free amino acids: as tabulated in Biopython / ExPASy
    (a polypeptide = sum of free amino acids - (n - 1) water)
  * hydropathy: Kyte & Doolittle 1982 (GRAVY); Hopp & Woods 1981; Eisenberg 1984 consensus
  * dipeptide instability weights (DIWV): Guruprasad, Reddy & Pandit 1990, derived from 12 unstable
    and 32 stable proteins
  * aliphatic index: Ikai 1980
  * extinction coefficients at 280 nm in water: Pace et al. 1995
  * pKa sets: Bjellqvist et al. 1993/1994 with terminal-residue pKs (ExPASy Compute pI/Mw), EMBOSS,
    Lehninger, Solomon, Sillero, Rodwell, Stryer, Dawson, Murray (as compiled by Kiraga 2008)
  * N-end rule half-lives: Bachmair et al. 1986, Gonda et al. 1989, Tobias et al. 1991 (ExPASy table)
"""
from __future__ import annotations

import numpy as np

# 20 standard residues first, then the extra letters a sequence may carry
STANDARD = "ACDEFGHIKLMNPQRSTVWY"
ALPHABET = STANDARD + "UOBZJX"        # U selenocysteine, O pyrrolysine, B = D/N, Z = E/Q, J = I/L, X unknown
CODE = {a: i for i, a in enumerate(ALPHABET)}
N_STD, N_ALL = len(STANDARD), len(ALPHABET)
WATER_AVG, WATER_MONO = 18.01524, 18.010565

# Average masses of residues (ExPASy Compute pI/Mw; a polypeptide = sum of residues + one water).
# B, Z and X carry the values ExPASy uses (read back from ProtParam on poly-B/Z/X test sequences).
AVG_RESIDUE = {"A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388, "E": 129.1155,
               "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594, "L": 113.1594, "K": 128.1741,
               "M": 131.1926, "F": 147.1766, "P": 97.1167, "S": 87.0782, "T": 101.1051, "W": 186.2132,
               "Y": 163.1760, "V": 99.1326, "U": 150.0388, "O": 237.3018,
               "B": 114.6532, "Z": 128.7473, "X": 111.3306, "J": 113.1594}
# Monoisotopic residue masses (free amino acid minus water, as tabulated in Biopython / ExPASy)
MONO_RESIDUE = {"A": 71.037114, "C": 103.009185, "D": 115.026943, "E": 129.042593, "F": 147.068414,
                "G": 57.021464, "H": 137.058912, "I": 113.084064, "K": 128.094963, "L": 113.084064,
                "M": 131.040485, "N": 114.042927, "P": 97.052764, "Q": 128.058578, "R": 156.101111,
                "S": 87.032028, "T": 101.047679, "V": 99.068414, "W": 186.079313, "Y": 163.06333,
                "U": 150.953638, "O": 237.147727, "J": 113.084064}

HYDROPATHY = {
    "kd": {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2,
           "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
           "Y": -1.3, "V": 4.2},
    "hw": {"A": -0.5, "R": 3.0, "N": 0.2, "D": 3.0, "C": -1.0, "Q": 0.2, "E": 3.0, "G": 0.0, "H": -0.5,
           "I": -1.8, "L": -1.8, "K": 3.0, "M": -1.3, "F": -2.5, "P": 0.0, "S": 0.3, "T": -0.4, "W": -3.4,
           "Y": -2.3, "V": -1.5},
    "eisenberg": {"A": 0.62, "R": -2.53, "N": -0.78, "D": -0.90, "C": 0.29, "Q": -0.85, "E": -0.74,
                  "G": 0.48, "H": -0.40, "I": 1.38, "L": 1.06, "K": -1.50, "M": 0.64, "F": 1.19,
                  "P": 0.12, "S": -0.18, "T": -0.05, "W": 0.81, "Y": 0.26, "V": 1.08},
}
HYDROPATHY_NAMES = {"kd": "Kyte-Doolittle", "hw": "Hopp-Woods", "eisenberg": "Eisenberg consensus"}

# Guruprasad et al. 1990: weight of dipeptide XY = DIWV_ROWS[X][index of Y in STANDARD]
DIWV_ROWS = {
    "A": "1 44.94 -7.49 1 1 1 -7.49 1 1 1 1 1 20.26 1 1 1 1 1 1 1",
    "C": "1 1 20.26 1 1 1 33.6 1 1 20.26 33.6 1 20.26 -6.54 1 1 33.6 -6.54 24.68 1",
    "D": "1 1 1 1 -6.54 1 1 1 -7.49 1 1 1 1 1 -6.54 20.26 -14.03 1 1 1",
    "E": "1 44.94 20.26 33.6 1 1 -6.54 20.26 1 1 1 1 20.26 20.26 1 20.26 1 1 -14.03 1",
    "F": "1 1 13.34 1 1 1 1 1 -14.03 1 1 1 20.26 1 1 1 1 1 1 33.601",
    "G": "-7.49 1 1 -6.54 1 13.34 1 -7.49 -7.49 1 1 -7.49 1 1 1 1 -7.49 1 13.34 -7.49",
    "H": "1 1 1 1 -9.37 -9.37 1 44.94 24.68 1 1 24.68 -1.88 1 1 1 -6.54 1 -1.88 44.94",
    "I": "1 1 1 44.94 1 1 13.34 1 -7.49 20.26 1 1 -1.88 1 1 1 1 -7.49 1 1",
    "K": "1 1 1 1 1 -7.49 1 -7.49 1 -7.49 33.6 1 -6.54 24.64 33.6 1 1 -7.49 1 1",
    "L": "1 1 1 1 1 1 1 1 -7.49 1 1 1 20.26 33.6 20.26 1 1 1 24.68 1",
    "M": "13.34 1 1 1 1 1 58.28 1 1 1 -1.88 1 44.94 -6.54 -6.54 44.94 -1.88 1 1 24.68",
    "N": "1 -1.88 1 1 -14.03 -14.03 1 44.94 24.68 1 1 1 -1.88 -6.54 1 1 -7.49 1 -9.37 1",
    "P": "20.26 -6.54 -6.54 18.38 20.26 1 1 1 1 1 -6.54 1 20.26 20.26 -6.54 20.26 1 20.26 -1.88 1",
    "Q": "1 -6.54 20.26 20.26 -6.54 1 1 1 1 1 1 1 20.26 20.26 1 44.94 1 -6.54 1 -6.54",
    "R": "1 1 1 1 1 -7.49 20.26 1 1 1 1 13.34 20.26 20.26 58.28 44.94 1 1 58.28 -6.54",
    "S": "1 33.6 1 20.26 1 1 1 1 1 1 1 1 44.94 20.26 20.26 20.26 1 1 1 1",
    "T": "1 1 1 20.26 13.34 -7.49 1 1 1 1 1 -14.03 1 -6.54 1 1 1 1 -14.03 1",
    "V": "1 1 -14.03 1 1 -7.49 1 1 -1.88 1 1 1 20.26 1 1 1 -7.49 1 1 -6.54",
    "W": "-14.03 1 1 1 1 -9.37 24.68 1 1 13.34 24.68 13.34 1 1 1 1 -14.03 -7.49 1 1",
    "Y": "24.68 1 24.68 -6.54 1 -7.49 13.34 1 1 1 44.94 1 13.34 1 -15.91 1 -7.49 1 -9.37 13.34",
}

EXT_TRP, EXT_TYR, EXT_CYSTINE = 5500, 1490, 125

# pKa sets: side chains and termini. "bjellqvist" adds the terminal-residue pKs ExPASy uses.
PKA = {
    "bjellqvist": {"C": 9.0, "D": 4.05, "E": 4.45, "H": 5.98, "K": 10.0, "R": 12.0, "Y": 10.0, "cTer": 3.55, "nTer": 7.5},
    "emboss": {"C": 8.5, "D": 3.9, "E": 4.1, "H": 6.5, "K": 10.8, "R": 12.5, "Y": 10.1, "cTer": 3.6, "nTer": 8.6},
    "lehninger": {"C": 8.18, "D": 3.65, "E": 4.25, "H": 6.0, "K": 10.53, "R": 12.48, "Y": 10.07, "cTer": 2.34, "nTer": 9.69},
    "solomon": {"C": 8.3, "D": 3.9, "E": 4.3, "H": 6.0, "K": 10.5, "R": 12.5, "Y": 10.1, "cTer": 3.2, "nTer": 8.2},
    "sillero": {"C": 9.0, "D": 4.0, "E": 4.5, "H": 6.4, "K": 10.4, "R": 12.0, "Y": 10.0, "cTer": 3.2, "nTer": 8.2},
    "rodwell": {"C": 8.33, "D": 3.86, "E": 4.25, "H": 6.0, "K": 11.5, "R": 11.5, "Y": 10.7, "cTer": 3.1, "nTer": 8.0},
    "stryer": {"C": 8.5, "D": 4.4, "E": 4.4, "H": 6.5, "K": 10.0, "R": 12.0, "Y": 10.0, "cTer": 3.2, "nTer": 8.2},
    "dawson": {"C": 8.3, "D": 3.9, "E": 4.3, "H": 6.0, "K": 10.5, "R": 12.0, "Y": 10.1, "cTer": 3.2, "nTer": 8.2},
    "murray": {"C": 8.33, "D": 3.68, "E": 4.25, "H": 6.0, "K": 11.5, "R": 11.5, "Y": 10.07, "cTer": 2.15, "nTer": 9.52},
}
BJELLQVIST_NTERM = {"A": 7.59, "M": 7.0, "S": 6.93, "P": 8.36, "T": 6.82, "V": 7.44, "E": 7.7}
BJELLQVIST_CTERM = {"D": 4.55, "E": 4.75}
POSITIVE, NEGATIVE = ("K", "R", "H"), ("D", "E", "C", "Y")

# N-end rule (ExPASy ProtParam table): mammalian reticulocytes in vitro, yeast in vivo, E. coli in vivo
HALF_LIFE = {
    "A": ("4.4 hours", ">20 hours", ">10 hours"), "R": ("1 hour", "2 min", "2 min"),
    "N": ("1.4 hours", "3 min", ">10 hours"), "D": ("1.1 hours", "3 min", ">10 hours"),
    "C": ("1.2 hours", ">20 hours", ">10 hours"), "Q": ("0.8 hours", "10 min", ">10 hours"),
    "E": ("1 hour", "30 min", ">10 hours"), "G": ("30 hours", ">20 hours", ">10 hours"),
    "H": ("3.5 hours", "10 min", ">10 hours"), "I": ("20 hours", "30 min", ">10 hours"),
    "L": ("5.5 hours", "3 min", "2 min"), "K": ("1.3 hours", "3 min", "2 min"),
    "M": ("30 hours", ">20 hours", ">10 hours"), "F": ("1.1 hours", "3 min", "2 min"),
    "P": (">20 hours", ">20 hours", "?"), "S": ("1.9 hours", ">20 hours", ">10 hours"),
    "T": ("7.2 hours", ">20 hours", ">10 hours"), "W": ("2.8 hours", "3 min", "2 min"),
    "Y": ("2.8 hours", "10 min", "2 min"), "V": ("100 hours", ">20 hours", ">10 hours"),
}

# residues that favour helix, turn and sheet (as in Biopython >= 1.82: Haimov & Srebnik 2016,
# Hutchinson & Thornton 1994, Kim & Berg 1993); fractions, not a structure prediction
HELIX, TURN, SHEET = "EMALK", "NPGSD", "VIYFWLT"
# residue groups
CHARGED, POLAR_UNCHARGED = "DEKR", "NQST"
IVYWREL = "IVYWREL"           # Zeldovich et al. 2007: fraction correlates with growth temperature
DISORDER_PROMOTING = "ARGQSPEK"   # Dunker et al. 2001
ORDER_PROMOTING = "WCFIYVLN"


def vector(table: dict, fill: float = np.nan) -> np.ndarray:
    """Per-code lookup array over ALPHABET."""
    return np.array([table.get(a, fill) for a in ALPHABET], dtype=float)


def diwv_matrix() -> np.ndarray:
    """N_ALL x N_ALL matrix; pairs with a non-standard residue weigh 1 (neutral), like ExPASy."""
    m = np.ones((N_ALL, N_ALL))
    for a, row in DIWV_ROWS.items():
        m[CODE[a], :N_STD] = [float(x) for x in row.split()]
    return m


def mass_vector(monoisotopic: bool = False) -> np.ndarray:
    """Residue masses over ALPHABET; monoisotopic B/Z/X are the means of their candidates."""
    if not monoisotopic:
        return vector(AVG_RESIDUE)
    t = dict(MONO_RESIDUE)
    t["B"] = (t["D"] + t["N"]) / 2
    t["Z"] = (t["E"] + t["Q"]) / 2
    t["X"] = float(np.mean([t[a] for a in STANDARD]))
    return vector(t)


# hydropathy of ambiguous letters as in ExPASy: B and Z take the (identical) value of their two candidates,
# X, U and O count as 0; GRAVY is divided by the full length
for _s in HYDROPATHY.values():
    _s.setdefault("B", (_s["D"] + _s["N"]) / 2)
    _s.setdefault("Z", (_s["E"] + _s["Q"]) / 2)
    _s.setdefault("J", (_s["I"] + _s["L"]) / 2)

# elemental composition of residues (amino acid minus water): C, H, N, O, S, Se
ELEMENTS = ("C", "H", "N", "O", "S", "Se")
RESIDUE_ATOMS = {
    "A": (3, 5, 1, 1, 0, 0), "R": (6, 12, 4, 1, 0, 0), "N": (4, 6, 2, 2, 0, 0), "D": (4, 5, 1, 3, 0, 0),
    "C": (3, 5, 1, 1, 1, 0), "E": (5, 7, 1, 3, 0, 0), "Q": (5, 8, 2, 2, 0, 0), "G": (2, 3, 1, 1, 0, 0),
    "H": (6, 7, 3, 1, 0, 0), "I": (6, 11, 1, 1, 0, 0), "L": (6, 11, 1, 1, 0, 0), "K": (6, 12, 2, 1, 0, 0),
    "M": (5, 9, 1, 1, 1, 0), "F": (9, 9, 1, 1, 0, 0), "P": (5, 7, 1, 1, 0, 0), "S": (3, 5, 1, 2, 0, 0),
    "T": (4, 7, 1, 2, 0, 0), "W": (11, 10, 2, 1, 0, 0), "Y": (9, 9, 1, 2, 0, 0), "V": (5, 9, 1, 1, 0, 0),
    "U": (3, 5, 1, 1, 0, 1), "O": (12, 19, 3, 2, 0, 0),
}
