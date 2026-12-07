# Four human proteins

ProtParam-style card for each protein

## P02768 Albumin

| property | value |
|---|---|
| Number of amino acids | 609 |
| Molecular weight (average) | 69366.68 Da |
| Monoisotopic mass | 69321.4957 Da |
| Theoretical pI | 5.92 |
| Negatively charged residues (Asp + Glu) | 98 |
| Positively charged residues (Arg + Lys) | 87 |
| Formula | C3076H4833N821O919S42 |
| Net charge at pH 7 | -10.32 |
| Ext. coefficient, all Cys paired | 41435 M⁻¹cm⁻¹ · Abs 0.1 % = 0.597 |
| Ext. coefficient, all Cys reduced | 39310 M⁻¹cm⁻¹ · Abs 0.1 % = 0.567 |
| Half-life, mammalian reticulocytes, in vitro | 30 hours |
| Half-life, yeast, in vivo | >20 hours |
| Half-life, E. coli, in vivo | >10 hours |
| Instability index | 39.06 (stable) |
| Aliphatic index | 77.57 |
| GRAVY | -0.354 |
| Aromaticity | 0.092 |
| Hydrophobic segments (KD window 19 > 1.6) | 0 |
| IVYWREL fraction | 0.371 |
| CvP bias | +14.9 % |

![protein_P02768](plots/protein_P02768.png)

## P04637 Cellular tumor antigen p53

| property | value |
|---|---|
| Number of amino acids | 393 |
| Molecular weight (average) | 43653.18 Da |
| Monoisotopic mass | 43625.3782 Da |
| Theoretical pI | 6.33 |
| Negatively charged residues (Asp + Glu) | 50 |
| Positively charged residues (Arg + Lys) | 46 |
| Formula | C1898H2980N548O592S22 |
| Net charge at pH 7 | -3.47 |
| Ext. coefficient, all Cys paired | 36035 M⁻¹cm⁻¹ · Abs 0.1 % = 0.825 |
| Ext. coefficient, all Cys reduced | 35410 M⁻¹cm⁻¹ · Abs 0.1 % = 0.811 |
| Half-life, mammalian reticulocytes, in vitro | 30 hours |
| Half-life, yeast, in vivo | >20 hours |
| Half-life, E. coli, in vivo | >10 hours |
| Instability index | 73.59 (unstable) |
| Aliphatic index | 59.08 |
| GRAVY | -0.756 |
| Aromaticity | 0.061 |
| Hydrophobic segments (KD window 19 > 1.6) | 0 |
| IVYWREL fraction | 0.323 |
| CvP bias | +1.8 % |

![protein_P04637](plots/protein_P04637.png)

## P06454 Prothymosin alpha

| property | value |
|---|---|
| Number of amino acids | 111 |
| Molecular weight (average) | 12202.96 Da |
| Monoisotopic mass | 12195.9689 Da |
| Theoretical pI | 3.69 |
| Negatively charged residues (Asp + Glu) | 54 |
| Positively charged residues (Arg + Lys) | 10 |
| Formula | C479H741N133O238S1 |
| Net charge at pH 7 | -44.38 |
| Extinction coefficient (280 nm) | no Trp, Tyr or Cys: not visible at 280 nm |
| Half-life, mammalian reticulocytes, in vitro | 30 hours |
| Half-life, yeast, in vivo | >20 hours |
| Half-life, E. coli, in vivo | >10 hours |
| Instability index | 72.90 (unstable) |
| Aliphatic index | 30.00 |
| GRAVY | -1.971 |
| Aromaticity | 0.000 |
| Hydrophobic segments (KD window 19 > 1.6) | 0 |
| IVYWREL fraction | 0.396 |
| CvP bias | +41.4 % |

![protein_P06454](plots/protein_P06454.png)

## P68871 Hemoglobin subunit beta

| property | value |
|---|---|
| Number of amino acids | 147 |
| Molecular weight (average) | 15998.41 Da |
| Monoisotopic mass | 15988.2902 Da |
| Theoretical pI | 6.74 |
| Negatively charged residues (Asp + Glu) | 15 |
| Positively charged residues (Arg + Lys) | 14 |
| Formula | C729H1128N196O202S4 |
| Net charge at pH 7 | -0.72 |
| Ext. coefficient, all Cys paired | 15595 M⁻¹cm⁻¹ · Abs 0.1 % = 0.975 |
| Ext. coefficient, all Cys reduced | 15470 M⁻¹cm⁻¹ · Abs 0.1 % = 0.967 |
| Half-life, mammalian reticulocytes, in vitro | 30 hours |
| Half-life, yeast, in vivo | >20 hours |
| Half-life, E. coli, in vivo | >10 hours |
| Instability index | 6.16 (stable) |
| Aliphatic index | 93.47 |
| GRAVY | 0.014 |
| Aromaticity | 0.088 |
| Hydrophobic segments (KD window 19 > 1.6) | 0 |
| IVYWREL fraction | 0.354 |
| CvP bias | +5.4 % |

![protein_P68871](plots/protein_P68871.png)

## Reproducibility

```json
{
  "command": "proteinstability protein data/proteomes/human.fasta.gz --id P04637 --id P02768 --id P68871 --id P06454 --name Four human proteins -o examples/four_human_proteins",
  "inputs": {
    "sequences": {
      "path": "data/proteomes/human.fasta.gz",
      "sha256": "838c63c9ff2201f85ff2da11de8cde10afddf1657068c3d5a859e24996c9390b"
    }
  },
  "parameters": {
    "ph": 7.0,
    "pka_set": "bjellqvist",
    "hydropathy_scale": "kd",
    "min_length": 1,
    "instability_cutoff": 40,
    "membrane_window": 19,
    "membrane_threshold": 1.6,
    "ii_window": 30
  },
  "versions": {
    "proteinstability": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.3",
    "scipy": "1.18.1",
    "pandas": "3.0.5",
    "matplotlib": "3.11.2"
  },
  "date": "2026-12-07 02:16:17"
}
```
