# Bacteriorhodopsin

ProtParam-style card for each protein

## P02945 Bacteriorhodopsin

| property | value |
|---|---|
| Number of amino acids | 262 |
| Molecular weight (average) | 28256.26 Da |
| Monoisotopic mass | 28237.8814 Da |
| Theoretical pI | 4.62 |
| Negatively charged residues (Asp + Glu) | 21 |
| Positively charged residues (Arg + Lys) | 14 |
| Formula | C1324H2049N305O356S10 |
| Net charge at pH 7 | -7.47 |
| Ext. coefficient, all Cys paired | 60390 M⁻¹cm⁻¹ · Abs 0.1 % = 2.137 |
| Ext. coefficient, all Cys reduced | 60390 M⁻¹cm⁻¹ · Abs 0.1 % = 2.137 |
| Half-life, mammalian reticulocytes, in vitro | 30 hours |
| Half-life, yeast, in vivo | >20 hours |
| Half-life, E. coli, in vivo | >10 hours |
| Instability index | 27.03 (stable) |
| Aliphatic index | 117.29 |
| GRAVY | 0.723 |
| Aromaticity | 0.122 |
| Hydrophobic segments (KD window 19 > 1.6) | 6 |
| IVYWREL fraction | 0.435 |
| CvP bias | -1.9 % |

![protein_P02945](plots/protein_P02945.png)

## Reproducibility

```json
{
  "command": "proteinstability protein data/proteomes/hsal.fasta.gz --id P02945 --name Bacteriorhodopsin -o examples/bacteriorhodopsin",
  "inputs": {
    "sequences": {
      "path": "data/proteomes/hsal.fasta.gz",
      "sha256": "e309e49a70255d704810cfde4db290e16b4b750cea38008522fa3660c12d2c4f"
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
  "date": "2026-12-07 02:16:18"
}
```
