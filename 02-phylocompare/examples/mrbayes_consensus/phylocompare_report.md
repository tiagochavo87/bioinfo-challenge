# PhyloCompare consensus: 304 trees

majority > 0.5 consensus of 304 trees · 33 taxa

| trees used | distinct splits seen | splits in consensus / binary tree | splits in every tree | mean RF to consensus | mean support on pythonidae_ml |
|---|---|---|---|---|---|
| **304** | **64** | **29 / 30** | **20** | **5.33** | **0.87** |

## Consensus tree

![consensus_tree](plots/consensus_tree.png)

## Support mapped on the reference tree

![reference_support](plots/reference_support.png)

## Split frequencies

![split_frequencies](plots/split_frequencies.png)

## Trace

![rf_trace](plots/rf_trace.png)

## Genus monophyly

Fraction of input trees in which the species of each genus (label prefix) form a clade.

| genus | n_taxa | trees_monophyletic | fraction |
|---|---|---|---|
| Antaresia | 6 | 0 | 0 |
| Liasis | 4 | 0 | 0 |
| Morelia | 12 | 0 | 0 |
| Python | 6 | 0 | 0 |

## Consensus (Newick)

((((((((((Python_molurus:0,Python_sebae:0)1.00:0.017684179,Python_curtus:0)1.00:0.021282152,Python_regius:0)1.00:0.041587768,((Candoia_aspera:0,Xenopeltis_unicolor:0)0.79:0.054354182,Loxocemus_bicolor:0)1.00:0.073280525)1.00:0.031080204,(Python_reticulatus:0,Python_timoriensis:0)1.00:0.063612916)1.00:0.029890806,(((((((Morelia_kinghorni:0,Morelia_nauta:0)0.63:0.0049486546,Morelia_clastolepis:0)1.00:0.015992655,Morelia_amethistina:0)0.62:0.0083824922,Morelia_tracyae:0)1.00:0.034769955,Morelia_oenpelliensis:0)0.96:0.0064810951,(Morelia_bredli:0,Morelia_spilota:0)1.00:0.032126747)1.00:0.024918366,Morelia_boeleni:0)0.62:0.0060934082,(((((Liasis_fuscus:0,Liasis_mackloti:0)1.00:0.047602659,Liasis_olivaceus:0)0.65:0.012131323,Apodora_papuana:0)1.00:0.017776101,(Antaresia_melanocephalus:0,Antaresia_ramsayi:0)1.00:0.049856646)0.90:0.0087714552,(Bothrochilus_boa:0,Liasis_albertisii:0)1.00:0.034233662)0.67:0.0052511084)1.00:0.017368824,((Morelia_viridisN:0,Morelia_viridisS:0)1.00:0.023739652,Morelia_carinata:0)1.00:0.0133429)1.00:0.0091022531,Antaresia_maculosa:0)1.00:0.012485724,Antaresia_perthensis:0)1.00:0.036284071,Antaresia_childreni:0,Antaresia_stimsoni:0):0;

## Split frequencies

| split | size | count | frequency | mean_length |
|---|---|---|---|---|
| {Antaresia_melanocephalus, Antaresia_ramsayi} | 2 | 304 | 1 | 0.04986 |
| {Bothrochilus_boa, Liasis_albertisii} | 2 | 304 | 1 | 0.03423 |
| {Liasis_fuscus, Liasis_mackloti} | 2 | 304 | 1 | 0.0476 |
| {Apodora_papuana, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus} | 4 | 304 | 1 | 0.01778 |
| {Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta} | 3 | 304 | 1 | 0.01599 |
| {Morelia_bredli, Morelia_spilota} | 2 | 304 | 1 | 0.03213 |
| {Morelia_amethistina, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_tracyae} | 5 | 304 | 1 | 0.03477 |
| {Morelia_amethistina, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 8 | 304 | 1 | 0.02492 |
| {Morelia_viridisN, Morelia_viridisS} | 2 | 304 | 1 | 0.02374 |
| {Morelia_carinata, Morelia_viridisN, Morelia_viridisS} | 3 | 304 | 1 | 0.01334 |
| {Python_molurus, Python_sebae} | 2 | 304 | 1 | 0.01768 |
| {Python_curtus, Python_molurus, Python_sebae} | 3 | 304 | 1 | 0.02128 |
| {Python_curtus, Python_molurus, Python_regius, Python_sebae} | 4 | 304 | 1 | 0.04159 |
| {Python_reticulatus, Python_timoriensis} | 2 | 304 | 1 | 0.06361 |
| {Candoia_aspera, Loxocemus_bicolor, Xenopeltis_unicolor} | 3 | 304 | 1 | 0.07328 |
| {Candoia_aspera, Loxocemus_bicolor, Python_curtus, Python_molurus, Python_regius, Python_reticulatus, Python_sebae, Python_timoriensis, Xenopeltis_unicolor} | 9 | 304 | 1 | 0.02989 |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni, Morelia_carinata, Morelia_viridisN, Morelia_viridisS} | 7 | 304 | 1 | 0.01737 |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni} | 4 | 304 | 1 | 0.009102 |
| {Antaresia_childreni, Antaresia_perthensis, Antaresia_stimsoni} | 3 | 304 | 1 | 0.01249 |
| {Antaresia_childreni, Antaresia_stimsoni} | 2 | 304 | 1 | 0.03628 |
| {Candoia_aspera, Loxocemus_bicolor, Python_curtus, Python_molurus, Python_regius, Python_sebae, Xenopeltis_unicolor} | 7 | 303 | 0.9967 | 0.03108 |
| {Morelia_amethistina, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_tracyae} | 6 | 292 | 0.9605 | 0.006481 |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus} | 6 | 274 | 0.9013 | 0.008771 |
| {Candoia_aspera, Xenopeltis_unicolor} | 2 | 241 | 0.7928 | 0.05435 |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Bothrochilus_boa, Liasis_albertisii, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus} | 8 | 205 | 0.6743 | 0.005251 |
| {Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus} | 3 | 197 | 0.648 | 0.01213 |
| {Morelia_kinghorni, Morelia_nauta} | 2 | 192 | 0.6316 | 0.004949 |
| {Morelia_amethistina, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta} | 4 | 187 | 0.6151 | 0.008382 |
| {Morelia_amethistina, Morelia_boeleni, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 9 | 187 | 0.6151 | 0.006093 |
| {Morelia_clastolepis, Morelia_kinghorni} | 2 | 109 | 0.3586 | 0.004738 |
| {Apodora_papuana, Liasis_olivaceus} | 2 | 107 | 0.352 | 0.01188 |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni, Candoia_aspera, Loxocemus_bicolor, Morelia_carinata, Morelia_viridisN, Morelia_viridisS, Python_curtus, Python_molurus, Python_regius, Python_reticulatus, Python_sebae, Python_timoriensis, Xenopeltis_unicolor} | 16 | 104 | 0.3421 | 0.004099 |
| {Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_tracyae} | 4 | 84 | 0.2763 | 0.006457 |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_melanocephalus, Antaresia_perthensis, Antaresia_ramsayi, Antaresia_stimsoni, Apodora_papuana, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_carinata, Morelia_viridisN, Morelia_viridisS} | 13 | 73 | 0.2401 | 0.005905 |
| {Candoia_aspera, Loxocemus_bicolor} | 2 | 59 | 0.1941 | 0.04266 |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_melanocephalus, Antaresia_perthensis, Antaresia_ramsayi, Antaresia_stimsoni, Apodora_papuana, Bothrochilus_boa, Liasis_albertisii, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_carinata, Morelia_viridisN, Morelia_viridisS} | 15 | 57 | 0.1875 | 0.003668 |
| {Bothrochilus_boa, Liasis_albertisii, Morelia_amethistina, Morelia_boeleni, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 11 | 54 | 0.1776 | 0.003866 |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni, Morelia_amethistina, Morelia_bredli, Morelia_carinata, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae, Morelia_viridisN, Morelia_viridisS} | 15 | 48 | 0.1579 | 0.004651 |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Bothrochilus_boa, Liasis_albertisii, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_boeleni} | 9 | 44 | 0.1447 | 0.003141 |
| {Morelia_amethistina, Morelia_tracyae} | 2 | 33 | 0.1086 | 0.005373 |
| {Candoia_aspera, Loxocemus_bicolor, Morelia_boeleni, Python_curtus, Python_molurus, Python_regius, Python_reticulatus, Python_sebae, Python_timoriensis, Xenopeltis_unicolor} | 10 | 31 | 0.102 | 0.002579 |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Bothrochilus_boa, Liasis_albertisii} | 4 | 27 | 0.0888 | 0.00465 |
| {Bothrochilus_boa, Liasis_albertisii, Morelia_amethistina, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 10 | 27 | 0.0888 | 0.004049 |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni, Morelia_amethistina, Morelia_boeleni, Morelia_bredli, Morelia_carinata, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae, Morelia_viridisN, Morelia_viridisS} | 16 | 26 | 0.0855 | 0.002021 |
| {Bothrochilus_boa, Candoia_aspera, Liasis_albertisii, Loxocemus_bicolor, Python_curtus, Python_molurus, Python_regius, Python_reticulatus, Python_sebae, Python_timoriensis, Xenopeltis_unicolor} | 11 | 14 | 0.0461 | 0.003912 |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_melanocephalus, Antaresia_perthensis, Antaresia_ramsayi, Antaresia_stimsoni, Apodora_papuana, Bothrochilus_boa, Liasis_albertisii, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_boeleni, Morelia_carinata, Morelia_viridisN, Morelia_viridisS} | 16 | 11 | 0.0362 | 0.003712 |
| {Morelia_amethistina, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_spilota, Morelia_tracyae} | 7 | 10 | 0.0329 | 0.002573 |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_melanocephalus, Antaresia_perthensis, Antaresia_ramsayi, Antaresia_stimsoni, Apodora_papuana, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_boeleni, Morelia_carinata, Morelia_viridisN, Morelia_viridisS} | 14 | 9 | 0.0296 | 0.003766 |
| {Bothrochilus_boa, Liasis_albertisii, Morelia_boeleni} | 3 | 6 | 0.0197 | 0.003088 |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Candoia_aspera, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Loxocemus_bicolor, Python_curtus, Python_molurus, Python_regius, Python_reticulatus, Python_sebae, Python_timoriensis, Xenopeltis_unicolor} | 15 | 5 | 0.0164 | 0.00488 |
| {Loxocemus_bicolor, Xenopeltis_unicolor} | 2 | 4 | 0.0132 | 0.01405 |
| {Morelia_clastolepis, Morelia_nauta} | 2 | 3 | 0.0099 | 0.000917 |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni, Morelia_boeleni, Morelia_carinata, Morelia_viridisN, Morelia_viridisS} | 8 | 3 | 0.0099 | 0.001274 |
| {Apodora_papuana, Bothrochilus_boa, Liasis_albertisii, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus} | 6 | 2 | 0.0066 | 0.002438 |
| {Morelia_bredli, Morelia_oenpelliensis, Morelia_spilota} | 3 | 2 | 0.0066 | 0.002666 |
| {Bothrochilus_boa, Candoia_aspera, Liasis_albertisii, Loxocemus_bicolor, Morelia_boeleni, Python_curtus, Python_molurus, Python_regius, Python_reticulatus, Python_sebae, Python_timoriensis, Xenopeltis_unicolor} | 12 | 2 | 0.0066 | 0.001104 |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_boeleni} | 7 | 1 | 0.0033 | 0.004455 |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Bothrochilus_boa, Liasis_albertisii, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_amethistina, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 16 | 1 | 0.0033 | 0.003734 |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_amethistina, Morelia_boeleni, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 15 | 1 | 0.0033 | 0.004419 |
| {Candoia_aspera, Loxocemus_bicolor, Python_reticulatus, Python_timoriensis, Xenopeltis_unicolor} | 5 | 1 | 0.0033 | 0.01583 |

… 4 more rows in the TSV file.

## Reproducibility

```json
{
  "phylocompare_version": "0.1.0",
  "timestamp_utc": "2026-12-06T13:26:26Z",
  "inputs": [
    {
      "path": "run1.t.gz",
      "sha256": "8a819f311abec1f845108af787e59967d617c70588be16c80b8c20a51dea1b69",
      "format": "nexus",
      "trees_read": 101,
      "burnin": 25,
      "thin": 1,
      "trees_used": 76
    },
    {
      "path": "run2.t.gz",
      "sha256": "3f9ffc1af744dd2497cefd6200f1eff0991464ee5f79b144d76e28f58575f514",
      "format": "nexus",
      "trees_read": 101,
      "burnin": 25,
      "thin": 1,
      "trees_used": 76
    },
    {
      "path": "run3.t.gz",
      "sha256": "5cdf0792d3d6512e59a1d945cd902cedd9ed1f973be0f3212892a61f8564457b",
      "format": "nexus",
      "trees_read": 101,
      "burnin": 25,
      "thin": 1,
      "trees_used": 76
    },
    {
      "path": "run4.t.gz",
      "sha256": "730aaef2b723721bc386706823fd504c513d10ff6316a123503b69711b1e6982",
      "format": "nexus",
      "trees_read": 101,
      "burnin": 25,
      "thin": 1,
      "trees_used": 76
    },
    {
      "path": "pythonidae_ml.nex",
      "sha256": "b23041a17f926b46f6dd59e24137079d4f7ad0921207d7a10fa484fd759c9318",
      "format": "nexus",
      "trees_read": 1,
      "burnin": 0,
      "thin": 1,
      "trees_used": 1
    }
  ],
  "parameters": {
    "burnin": 0.25,
    "thin": 1,
    "first_only": false,
    "min_freq": 0.5,
    "greedy": false,
    "reference": "pythonidae_ml.nex"
  },
  "software": {
    "python": "3.13.18",
    "biopython": "1.88",
    "numpy": "2.5.3",
    "pandas": "3.0.5",
    "scipy": "1.18.1"
  },
  "command": "phylocompare consensus data/mrbayes/run1.t.gz data/mrbayes/run2.t.gz data/mrbayes/run3.t.gz data/mrbayes/run4.t.gz --burnin 0.25 --reference data/pythonidae_ml.nex --outgroup Candoia_aspera -o examples/mrbayes_consensus"
}
```
