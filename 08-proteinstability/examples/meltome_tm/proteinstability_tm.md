# Sequence indices vs Meltome melting temperatures

15,761 proteins from 4 organisms

| proteins with a Tm | bsub: stable − unstable median Tm | ecoli: stable − unstable median Tm | human: stable − unstable median Tm | yeast: stable − unstable median Tm |
|---|---|---|---|---|
| **15,761** | **-0.1 °C** | **+1.1 °C** | **+3.7 °C** | **-0.4 °C** |

## 1. Proteins called stable vs unstable

Guruprasad et al. proposed that an instability index of 40 or more marks a protein as unstable. If the index measured resistance to heat, proteins above 40 should melt at lower temperatures.

| organism | stable (II < 40) | unstable (II >= 40) | median Tm stable | median Tm unstable | difference (C) | Mann-Whitney p |
|---|---|---|---|---|---|---|
| bsub | 795 | 388 | 44.05 | 44.2 | -0.1475 | 0.4199 |
| ecoli | 1790 | 1100 | 52.08 | 50.98 | 1.102 | 2.477e-06 |
| human | 2349 | 7744 | 54.42 | 50.77 | 3.652 | 1.943e-173 |
| yeast | 709 | 886 | 49.34 | 49.69 | -0.353 | 0.05714 |

![tm_by_instability](plots/tm_by_instability.png)

## 2. Every index against Tm

Spearman ρ, and ρ after removing the effect of protein length (longer proteins melt earlier in these experiments).

![tm_correlations](plots/tm_correlations.png)

| organism | index | proteins | spearman_rho | p | rho_given_length |
|---|---|---|---|---|---|
| bsub | instability index | 1183 | 0.05579 | 0.05508 | 0.05149 |
| bsub | aliphatic index | 1183 | -0.1869 | 9.175e-11 | -0.1848 |
| bsub | GRAVY | 1183 | -0.1152 | 7.192e-05 | -0.1085 |
| bsub | isoelectric point | 1183 | -0.2032 | 1.712e-12 | -0.2021 |
| bsub | IVYWREL fraction | 1183 | -0.03719 | 0.2012 | -0.04959 |
| bsub | CvP bias (%) | 1183 | 0.07565 | 0.009244 | 0.05507 |
| bsub | charged fraction (DEKR) | 1183 | 0.05486 | 0.05927 | 0.03532 |
| bsub | aromaticity | 1183 | 0.0516 | 0.07603 | 0.05831 |
| bsub | disorder-promoting fraction | 1183 | -0.03402 | 0.2424 | -0.02966 |
| bsub | length | 1183 | -0.104 | 0.0003388 | – |
| ecoli | instability index | 2890 | -0.1186 | 1.608e-10 | -0.1257 |
| ecoli | aliphatic index | 2890 | 0.007572 | 0.6841 | -0.0003731 |
| ecoli | GRAVY | 2890 | 0.1063 | 1.027e-08 | 0.1125 |
| ecoli | isoelectric point | 2890 | -0.01303 | 0.4838 | -0.02788 |
| ecoli | IVYWREL fraction | 2890 | -0.1427 | 1.283e-14 | -0.1675 |
| ecoli | CvP bias (%) | 2890 | -0.1459 | 3.261e-15 | -0.1818 |
| ecoli | charged fraction (DEKR) | 2890 | -0.1563 | 2.879e-17 | -0.1926 |
| ecoli | aromaticity | 2890 | -0.0003397 | 0.9854 | 0.02195 |
| ecoli | disorder-promoting fraction | 2890 | -0.0468 | 0.01186 | -0.04958 |
| ecoli | length | 2890 | -0.1971 | 1.064e-26 | – |
| human | instability index | 10093 | -0.3043 | 3.222e-215 | -0.2467 |
| human | aliphatic index | 10093 | 0.1774 | 3.644e-72 | 0.1554 |
| human | GRAVY | 10093 | 0.3028 | 5.723e-213 | 0.2793 |
| human | isoelectric point | 10093 | 0.03807 | 0.0001305 | -0.01379 |
| human | IVYWREL fraction | 10093 | 0.04626 | 3.322e-06 | 0.00101 |
| human | CvP bias (%) | 10093 | -0.1039 | 1.259e-25 | -0.1883 |
| human | charged fraction (DEKR) | 10093 | -0.2343 | 6.893e-126 | -0.2674 |
| human | aromaticity | 10093 | 0.2034 | 9.959e-95 | 0.1584 |
| human | disorder-promoting fraction | 10093 | -0.2401 | 2.413e-132 | -0.2195 |
| human | length | 10093 | -0.3696 | 0 | – |
| yeast | instability index | 1595 | 0.06055 | 0.01558 | 0.0658 |
| yeast | aliphatic index | 1595 | -0.08561 | 0.0006199 | -0.08711 |
| yeast | GRAVY | 1595 | -0.04083 | 0.1031 | -0.04026 |
| yeast | isoelectric point | 1595 | -0.2929 | 6.335e-33 | -0.3065 |
| yeast | IVYWREL fraction | 1595 | -0.1591 | 1.682e-10 | -0.164 |
| yeast | CvP bias (%) | 1595 | -0.1374 | 3.567e-08 | -0.1555 |
| yeast | charged fraction (DEKR) | 1595 | -0.06303 | 0.01181 | -0.07314 |
| yeast | aromaticity | 1595 | -0.07771 | 0.001899 | -0.07331 |
| yeast | disorder-promoting fraction | 1595 | -0.0536 | 0.0323 | -0.06053 |
| yeast | length | 1595 | -0.04806 | 0.05501 | – |

## 3. How much of Tm can sequence composition predict?

Ridge regression on the 20 residue percentages plus log length, 5-fold cross-validated, compared with each single index in a linear model.

| organism | predictor | cv_r2 | cv_spearman |
|---|---|---|---|
| bsub | composition | 0.07707 | 0.3196 |
| bsub | instability | 0.0004367 | 0.03511 |
| bsub | aliphatic | 0.03233 | 0.1821 |
| bsub | gravy | 0.02286 | 0.1092 |
| bsub | ivywrel | -0.0001687 | 0.028 |
| bsub | cvp_bias | 0.004727 | 0.06223 |
| ecoli | composition | 0.1158 | 0.3211 |
| ecoli | instability | 0.01136 | 0.1141 |
| ecoli | aliphatic | 0.0007264 | -0.001445 |
| ecoli | gravy | 0.01934 | 0.1011 |
| ecoli | ivywrel | 0.02005 | 0.1403 |
| ecoli | cvp_bias | 0.02048 | 0.1438 |
| human | composition | 0.2393 | 0.5003 |
| human | instability | 0.06831 | 0.3038 |
| human | aliphatic | 0.02714 | 0.1764 |
| human | gravy | 0.08723 | 0.3024 |
| human | ivywrel | 0.0001763 | 0.03974 |
| human | cvp_bias | 0.005999 | 0.1018 |
| yeast | composition | 0.2253 | 0.4514 |
| yeast | instability | 0.003285 | 0.04621 |
| yeast | aliphatic | 0.007212 | 0.07635 |
| yeast | gravy | 0.0001571 | 0.01956 |
| yeast | ivywrel | 0.02304 | 0.1526 |
| yeast | cvp_bias | 0.01425 | 0.1311 |

![tm_prediction](plots/tm_prediction.png)

## 4. Residues and heat resistance

![residue_tm](plots/residue_tm.png)

Tables: proteins_tm.tsv.gz, tm_correlations.tsv, stable_vs_unstable.tsv, tm_models.tsv, residue_tm_correlations.tsv.

## Reproducibility

```json
{
  "command": "proteinstability tm data/meltome_tm.tsv.gz --name Sequence indices vs Meltome melting temperatures -o examples/meltome_tm",
  "inputs": {
    "table": {
      "path": "data/meltome_tm.tsv.gz",
      "sha256": "91b47c544d510c09a4706f3a0da0de2c83e797fd262861a7b0faf4f027809735"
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
    "tm_column": "tm",
    "group": "organism",
    "folds": 5
  },
  "versions": {
    "proteinstability": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.3",
    "scipy": "1.18.1",
    "pandas": "3.0.5",
    "matplotlib": "3.11.2"
  },
  "date": "2026-12-07 02:16:13"
}
```
