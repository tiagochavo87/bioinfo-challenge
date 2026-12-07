# Validation

Run 2026-12-07 with `python scripts/validate.py`.

## 1. ExPASy ProtParam

47 proteins from 11 organisms (44 by UniProt accession, a 46-residue ribosomal protein with pI 13 and a synthetic sequence with B, Z, X and U), queried on the ExPASy server on 2026-12-07 (`tests/data/expasy_protparam.json`).

| property                   | identical as printed   | within one last digit   |   largest difference |
|:---------------------------|:-----------------------|:------------------------|---------------------:|
| molecular weight           | 47/47                  | 47/47                   |                 0    |
| theoretical pI             | 44/47                  | 44/47                   |                 0.04 |
| instability index          | 39/47                  | 44/47                   |                 0.8  |
| aliphatic index            | 47/47                  | 47/47                   |                 0    |
| GRAVY                      | 47/47                  | 47/47                   |                 0    |
| ext. coefficient, cystines | 47/47                  | 47/47                   |                 0    |
| ext. coefficient, reduced  | 47/47                  | 47/47                   |                 0    |
| molecular formula          | 45/47                  |                         |               nan    |

* pi: P06454 (3.66 vs 3.69); Q60268 (4.62 vs 4.66); P02945 (4.58 vs 4.62)
* instability: P07203 (47.96 vs 47.16); P33369 (34.9 vs 34.94); ambiguous_BZX (35.7 vs 35.79)

## 2. Biopython

All 45,582 proteins of the 16 committed proteomes made of the 20 standard residues, Biopython 1.88 `ProteinAnalysis`. ProteinStability took 1.3 s, Biopython 5 s.

| property     |   proteins |   largest |difference| |   median |difference| | note                                                                                              |
|:-------------|-----------:|-----------------------:|----------------------:|:--------------------------------------------------------------------------------------------------|
| mw           |      45582 |              46.9      |              0.434    | largest relative difference 1.5e-05 (different mass tables, see below)                            |
| pi           |      45582 |               1.3      |              1.49e-05 | 308 proteins at Biopython's search limits (4.05 or 12); largest difference for the others 3.3e-05 |
| gravy        |      45582 |               4.44e-16 |              5.55e-17 |                                                                                                   |
| instability  |      45582 |               2.84e-14 |              0        |                                                                                                   |
| aromaticity  |      45582 |               5.55e-17 |              0        |                                                                                                   |
| ext_cystines |      45582 |               0        |              0        |                                                                                                   |
| ext_reduced  |      45582 |               0        |              0        |                                                                                                   |
| charge       |      45582 |               3.55e-13 |              3.55e-15 |                                                                                                   |
| helix        |      45582 |               1.11e-16 |              0        |                                                                                                   |
| turn         |      45582 |               1.11e-16 |              0        |                                                                                                   |
| sheet        |      45582 |               1.11e-16 |              0        |                                                                                                   |

Molecular weights differ by design: Biopython subtracts water from free-amino-acid masses, ProteinStability adds residue masses exactly as ExPASy does (section 1). Biopython's pI search stops at 4.05 and 12; ExPASy and ProteinStability search 0-14 (ExPASy gives 13.00 for the arginine-rich ribosomal protein in section 1).

## 3. peptides

peptides 0.5.0, 6,793 proteins (E. coli, M. jannaschii, H. salinarum).

| property                            |   largest |difference| |
|:------------------------------------|-----------------------:|
| aliphatic index                     |                5.7e-14 |
| instability index                   |                0.024   |
| charge at pH 7.4, EMBOSS pKa set    |                6.4e-14 |
| charge at pH 7.4, Lehninger pKa set |                4.5e-14 |
| charge at pH 7.4, Solomon pKa set   |                5.7e-14 |
| charge at pH 7.4, Sillero pKa set   |                3.2e-14 |
| charge at pH 7.4, Rodwell pKa set   |                4.3e-14 |
| charge at pH 7.4, Stryer pKa set    |                4.3e-14 |
| charge at pH 7.4, Dawson pKa set    |                5.7e-14 |
| charge at pH 7.4, Murray pKa set    |                4.6e-14 |

The small instability-index difference comes from two of the 400 weights: peptides uses 33.6 for FY and 24.68 for KQ, while ExPASy and Biopython use 33.601 and 24.64 (ProteinStability follows ExPASy, which section 1 confirms).

## 4. Non-standard letters

Probes with poly-B, poly-Z, poly-X and poly-U sequences on the ExPASy server showed how it treats them, and ProteinStability follows it where the rule is consistent:

* masses: B 114.6532, Z 128.7473, X 111.3306, U 150.0388, O 237.3018 Da per residue (same as ExPASy)
* GRAVY: B and Z take the Kyte-Doolittle value of Asx/Glx (-3.5), X, U and O count as 0, and the sum is divided by the full length (same as ExPASy)
* instability index: ExPASy gives dipeptides with X or Z a weight of 0, with B or O a weight of 1, and with U values that match no published weight; ProteinStability gives every dipeptide that contains a non-standard letter the neutral weight 1. This is why three proteins with U or X differ from ExPASy by up to 0.8 in section 1.
