# ProteinStability · Human proteome (Swiss-Prot, 20,611 proteins)

20,611 proteins, 11,462,402 residues

| proteins | median molecular weight | median pI · 49% acidic | instability index ≥ 40 | median GRAVY | with a hydrophobic segment |
|---|---|---|---|---|---|
| **20,611** | **46.0 kDa** | **7.07** | **78%** | **-0.362** | **39%** |

## 1. The proteome on a theoretical 2-D gel

Each dot is one protein at its computed isoelectric point and molecular weight; colour shows the instability index (green below Guruprasad's 40 cut-off, red above).

![virtual_gel](plots/virtual_gel.png)

## 2. Distributions

pI peaks near 5.9 and 8.9; few proteins sit near physiological pH. 78% of the proteins have an instability index of 40 or more and would be called unstable.

![distributions](plots/distributions.png)

## 3. What drives the instability index

The index sums dipeptide weights fitted on 44 proteins in 1990. Correlating it with each residue's percentage shows which compositions it rewards and which it penalises.

![instability_drivers](plots/instability_drivers.png)

| residue | rho | p | median_pct_unstable | median_pct_stable |
|---|---|---|---|---|
| P | 0.4889 | 0 | 6.038 | 4.431 |
| I | -0.4526 | 0 | 3.941 | 5.319 |
| V | -0.444 | 0 | 5.621 | 7.067 |
| F | -0.4256 | 0 | 3.419 | 4.478 |
| R | 0.3916 | 0 | 5.833 | 4.515 |
| Y | -0.3693 | 0 | 2.518 | 3.247 |
| S | 0.3447 | 0 | 8 | 6.851 |
| Q | 0.3149 | 0 | 4.631 | 3.638 |
| N | -0.2723 | 0 | 3.289 | 3.771 |
| E | 0.2554 | 3.33e-304 | 6.793 | 5.556 |

![index_correlations](plots/index_correlations.png)

## 4. Membrane-like vs soluble proteins

Proteins with at least one 19-residue window of mean Kyte-Doolittle hydropathy above 1.6 (transmembrane helices, but also signal peptides and some buried cores).

| index | membrane (median) | soluble (median) | Mann-Whitney p |
|---|---|---|---|
| GRAVY | -0.1382 | -0.4979 | 0 |
| instability index | 44.78 | 50.84 | 2.115e-262 |
| aliphatic index | 89.67 | 76.21 | 0 |
| isoelectric point | 7.461 | 6.933 | 0.009727 |

## 5. Extremes

Highest instability index

| id | name | length | mw | pi | instability | aliphatic | gravy | tm_segments |
|---|---|---|---|---|---|---|---|---|
| Q156A1 | Ataxin-8 | 80 | 1.027e+04 | 5.275 | 196.7 | 0 | -3.433 | 0 |
| P04553 | Sperm protamine P1 | 51 | 6823 | 12.08 | 167.7 | 3.922 | -2.273 | 0 |
| Q8WVK2 | U4/U6.U5 small nuclear ribonucleoprotein 27 kDa protein | 155 | 1.886e+04 | 11.62 | 143.4 | 28.32 | -2.001 | 0 |
| Q8IYB3 | Serine/arginine repetitive matrix protein 1 | 904 | 1.023e+05 | 11.84 | 141.5 | 34.99 | -1.659 | 1 |
| Q07283 | Trichohyalin | 1943 | 2.539e+05 | 5.728 | 139.6 | 44.22 | -2.505 | 0 |
| P04554 | Protamine-2 | 102 | 1.305e+04 | 11.9 | 138.3 | 33.33 | -2.11 | 0 |
| Q16629 | Serine/arginine-rich splicing factor 7 | 238 | 2.737e+04 | 11.83 | 137.8 | 34.03 | -1.397 | 0 |
| Q01130 | Serine/arginine-rich splicing factor 2 | 221 | 2.548e+04 | 11.86 | 133.7 | 28.64 | -1.624 | 0 |

Lowest instability index

| id | name | length | mw | pi | instability | aliphatic | gravy | tm_segments |
|---|---|---|---|---|---|---|---|---|
| Q502X0 | MORN repeat-containing protein 2 | 79 | 8939 | 5.397 | -19.69 | 46.96 | -0.6595 | 0 |
| A0A0J9YXG5 | T cell receptor beta joining 1-4 | 16 | 1741 | 5.664 | -15.34 | 91.25 | 0.1875 | 0 |
| A0A0B4J200 | T cell receptor beta joining 2-3 | 16 | 1756 | 5.553 | -14.75 | 66.88 | -0.2625 | 0 |
| O14957 | Cytochrome b-c1 complex subunit 10 | 56 | 6570 | 9.868 | -14.17 | 92.14 | -0.07143 | 0 |
| P02729 | Urine glycopeptide | 8 | 854.8 | 5.152 | -11.29 | 12.5 | -1.287 | 0 |
| A0A075B706 | T cell receptor delta joining 1 | 16 | 1761 | 8.256 | -10.43 | 85 | -0.2687 | 0 |
| P02728 | Erythrocyte membrane glycopeptide | 10 | 1049 | 5.719 | -9.86 | 10 | -1.39 | 0 |
| Q3LI67 | Keratin-associated protein 6-3 | 110 | 1.115e+04 | 7.348 | -7.282 | 20.36 | -0.09455 | 0 |

Most acidic

| id | name | length | mw | pi | instability | aliphatic | gravy | tm_segments |
|---|---|---|---|---|---|---|---|---|
| Q6NVV0 | Putative makorin-5 | 33 | 3805 | 3.309 | 60.95 | 97.58 | -0.4333 | 0 |
| P60006 | Anaphase-promoting complex subunit 15 | 121 | 1.428e+04 | 3.469 | 87.4 | 46.69 | -1.454 | 0 |
| A6NMA1 | Putative uncharacterized protein TRPC5OS | 111 | 1.233e+04 | 3.474 | 49.58 | 118.6 | -0.06126 | 1 |
| Q9NZW4 | Dentin sialophosphoprotein | 1301 | 1.312e+05 | 3.578 | 82.27 | 17.09 | -1.627 | 0 |
| Q8WXC6 | COP9 signalosome complex subunit 9 | 57 | 6211 | 3.595 | 13.63 | 68.6 | -0.3281 | 0 |
| O95424 | Dexamethasone-induced protein | 95 | 1.043e+04 | 3.615 | 38.1 | 131.3 | 0.8295 | 2 |
| A0A3G1DJL1 | Small humanin-like peptide 5 | 24 | 2566 | 3.673 | 56.04 | 89.17 | 0.8833 | 0 |
| P06454 | Prothymosin alpha | 111 | 1.22e+04 | 3.686 | 72.9 | 30 | -1.971 | 0 |

Most basic

| id | name | length | mw | pi | instability | aliphatic | gravy | tm_segments |
|---|---|---|---|---|---|---|---|---|
| A8MUU9 | Putative uncharacterized protein ENSP00000383309 | 505 | 5.531e+04 | 13.3 | 63.03 | 47.17 | -1.02 | 0 |
| Q9UF83 | Uncharacterized protein DKFZp434B061 | 564 | 5.941e+04 | 13.06 | 68.04 | 41.38 | -0.8472 | 0 |
| P62945 | Small ribosomal subunit protein eS32 | 25 | 3456 | 12.96 | 120.4 | 19.6 | -2.648 | 0 |
| P0DW81 | Poly-ADP-ribosylation-amplifying and CtIP-maintaining micropeptide | 44 | 4877 | 12.7 | 107.9 | 40.23 | -1.391 | 0 |
| P62891 | Large ribosomal subunit protein eL39 | 51 | 6407 | 12.55 | 78.82 | 55.49 | -1.451 | 0 |
| P0DW28 | Ribosome biogenesis inhibitor MINAS-60 | 130 | 1.422e+04 | 12.54 | 99.79 | 60.08 | -0.57 | 0 |
| P0CG12 | Decreased expression in renal and prostate cancer protein | 524 | 5.139e+04 | 12.42 | 45.13 | 55.42 | -0.3588 | 0 |
| Q9NV39 | Proline-rich protein 34 | 138 | 1.472e+04 | 12.42 | 80.96 | 68.84 | -0.3558 | 0 |

Most hydrophobic (GRAVY)

| id | name | length | mw | pi | instability | aliphatic | gravy | tm_segments |
|---|---|---|---|---|---|---|---|---|
| A0A1B0GWH6 | LASP1 neighbor protein | 25 | 2949 | 3.799 | 25.01 | 218.4 | 2.608 | 1 |
| Q9NRI7 | Putative pancreatic polypeptide 2 | 21 | 2179 | 7.736 | 41.9 | 181.4 | 2.114 | 1 |
| A0A1W2PQU2 | KANTR integral membrane protein | 76 | 8556 | 7.976 | 36.66 | 174.5 | 1.962 | 3 |
| P0DN84 | Sarcoplasmic/endoplasmic reticulum calcium ATPase regulator DWORF | 35 | 3836 | 6.498 | 26.45 | 161.4 | 1.703 | 1 |
| A2RU14 | Transmembrane protein 218 | 115 | 1.246e+04 | 6.705 | 22.91 | 154.3 | 1.487 | 6 |
| Q9BZL3 | Small integral membrane protein 3 | 60 | 6593 | 6.692 | 29.63 | 168.8 | 1.413 | 1 |
| A6NJY4 | Transmembrane protein 238-like | 79 | 8766 | 4.826 | 41.99 | 176.6 | 1.382 | 3 |
| P03901 | NADH-ubiquinone oxidoreductase chain 4L | 98 | 1.074e+04 | 5.727 | 46 | 146.3 | 1.288 | 3 |

## 6. Composition

![composition](plots/composition.png)

25 protein(s) contain U, O, B, Z, J or X; 0 other character(s) were read as X. ExPASy conventions apply (see README).

Tables: proteins.tsv.gz (every index for every protein), composition.tsv.gz, instability_drivers.tsv.

## Reproducibility

```json
{
  "command": "proteinstability profile data/proteomes/human.fasta.gz --name Human proteome (Swiss-Prot, 20,611 proteins) -o examples/human_proteome",
  "inputs": {
    "proteins": {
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
    "membrane_threshold": 1.6
  },
  "versions": {
    "proteinstability": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.3",
    "scipy": "1.18.1",
    "pandas": "3.0.5",
    "matplotlib": "3.11.2"
  },
  "date": "2026-12-07 02:15:59"
}
```
