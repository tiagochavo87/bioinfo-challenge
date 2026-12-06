# PhyloCompare consensus: 1001 trees

majority > 0.5 consensus of 1001 trees · 33 taxa

| trees used | distinct splits seen | splits in consensus / binary tree | splits in every tree | mean RF to consensus | mean support on pythonidae_ml |
|---|---|---|---|---|---|
| **1001** | **167** | **27 / 30** | **8** | **8.51** | **0.84** |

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
| Python | 6 | 9 | 0.009 |

## Consensus (Newick)

(((((((((((Python_molurus:0,Python_sebae:0)0.99:0,Python_curtus:0)0.86:0,Python_regius:0)1.00:0,(Candoia_aspera:0,Loxocemus_bicolor:0,Xenopeltis_unicolor:0)0.97:0)0.94:0,(Python_reticulatus:0,Python_timoriensis:0)1.00:0)0.99:0,(((Apodora_papuana:0,Liasis_olivaceus:0)0.64:0,(Liasis_fuscus:0,Liasis_mackloti:0)1.00:0)0.94:0,(Antaresia_melanocephalus:0,Antaresia_ramsayi:0)1.00:0)0.86:0,(Bothrochilus_boa:0,Liasis_albertisii:0)1.00:0,Morelia_boeleni:0)0.60:0,((((((Morelia_kinghorni:0,Morelia_nauta:0)0.51:0,Morelia_clastolepis:0)0.98:0,Morelia_amethistina:0)0.74:0,Morelia_tracyae:0)1.00:0,Morelia_oenpelliensis:0)0.56:0,(Morelia_bredli:0,Morelia_spilota:0)1.00:0)1.00:0)0.92:0,((Morelia_viridisN:0,Morelia_viridisS:0)1.00:0,Morelia_carinata:0)0.91:0)0.98:0,Antaresia_maculosa:0)0.87:0,Antaresia_perthensis:0)1.00:0,Antaresia_childreni:0,Antaresia_stimsoni:0):0;

## Split frequencies

| split | size | count | frequency | mean_length |
|---|---|---|---|---|
| {Antaresia_melanocephalus, Antaresia_ramsayi} | 2 | 1001 | 1 | – |
| {Bothrochilus_boa, Liasis_albertisii} | 2 | 1001 | 1 | – |
| {Liasis_fuscus, Liasis_mackloti} | 2 | 1001 | 1 | – |
| {Morelia_bredli, Morelia_spilota} | 2 | 1001 | 1 | – |
| {Morelia_amethistina, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_tracyae} | 5 | 1001 | 1 | – |
| {Morelia_amethistina, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 8 | 1001 | 1 | – |
| {Morelia_viridisN, Morelia_viridisS} | 2 | 1001 | 1 | – |
| {Python_reticulatus, Python_timoriensis} | 2 | 1001 | 1 | – |
| {Python_curtus, Python_molurus, Python_regius, Python_sebae} | 4 | 998 | 0.997 | – |
| {Antaresia_childreni, Antaresia_stimsoni} | 2 | 998 | 0.997 | – |
| {Candoia_aspera, Loxocemus_bicolor, Python_curtus, Python_molurus, Python_regius, Python_reticulatus, Python_sebae, Python_timoriensis, Xenopeltis_unicolor} | 9 | 994 | 0.993 | – |
| {Python_molurus, Python_sebae} | 2 | 993 | 0.992 | – |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni} | 4 | 978 | 0.977 | – |
| {Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta} | 3 | 977 | 0.976 | – |
| {Candoia_aspera, Loxocemus_bicolor, Xenopeltis_unicolor} | 3 | 970 | 0.969 | – |
| {Apodora_papuana, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus} | 4 | 942 | 0.9411 | – |
| {Candoia_aspera, Loxocemus_bicolor, Python_curtus, Python_molurus, Python_regius, Python_sebae, Xenopeltis_unicolor} | 7 | 938 | 0.9371 | – |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni, Morelia_carinata, Morelia_viridisN, Morelia_viridisS} | 7 | 921 | 0.9201 | – |
| {Morelia_carinata, Morelia_viridisN, Morelia_viridisS} | 3 | 907 | 0.9061 | – |
| {Antaresia_childreni, Antaresia_perthensis, Antaresia_stimsoni} | 3 | 866 | 0.8651 | – |
| {Python_curtus, Python_molurus, Python_sebae} | 3 | 865 | 0.8641 | – |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus} | 6 | 862 | 0.8611 | – |
| {Morelia_amethistina, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta} | 4 | 738 | 0.7373 | – |
| {Apodora_papuana, Liasis_olivaceus} | 2 | 643 | 0.6424 | – |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni, Morelia_amethistina, Morelia_bredli, Morelia_carinata, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae, Morelia_viridisN, Morelia_viridisS} | 15 | 597 | 0.5964 | – |
| {Morelia_amethistina, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_tracyae} | 6 | 563 | 0.5624 | – |
| {Morelia_kinghorni, Morelia_nauta} | 2 | 512 | 0.5115 | – |
| {Morelia_clastolepis, Morelia_kinghorni} | 2 | 480 | 0.4795 | – |
| {Candoia_aspera, Xenopeltis_unicolor} | 2 | 432 | 0.4316 | – |
| {Morelia_amethistina, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_spilota, Morelia_tracyae} | 7 | 402 | 0.4016 | – |
| {Candoia_aspera, Loxocemus_bicolor} | 2 | 374 | 0.3736 | – |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Bothrochilus_boa, Liasis_albertisii, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus} | 8 | 331 | 0.3307 | – |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_boeleni} | 7 | 284 | 0.2837 | – |
| {Bothrochilus_boa, Liasis_albertisii, Morelia_amethistina, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 10 | 268 | 0.2677 | – |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Bothrochilus_boa, Liasis_albertisii, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_boeleni} | 9 | 237 | 0.2368 | – |
| {Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_tracyae} | 4 | 234 | 0.2338 | – |
| {Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus} | 3 | 223 | 0.2228 | – |
| {Loxocemus_bicolor, Xenopeltis_unicolor} | 2 | 194 | 0.1938 | – |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_melanocephalus, Antaresia_perthensis, Antaresia_ramsayi, Antaresia_stimsoni, Apodora_papuana, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_carinata, Morelia_viridisN, Morelia_viridisS} | 13 | 187 | 0.1868 | – |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_melanocephalus, Antaresia_perthensis, Antaresia_ramsayi, Antaresia_stimsoni, Apodora_papuana, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Morelia_boeleni, Morelia_carinata, Morelia_viridisN, Morelia_viridisS} | 14 | 166 | 0.1658 | – |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Candoia_aspera, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Loxocemus_bicolor, Morelia_boeleni, Python_curtus, Python_molurus, Python_regius, Python_reticulatus, Python_sebae, Python_timoriensis, Xenopeltis_unicolor} | 16 | 162 | 0.1618 | – |
| {Apodora_papuana, Liasis_fuscus, Liasis_mackloti} | 3 | 132 | 0.1319 | – |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni, Morelia_amethistina, Morelia_boeleni, Morelia_bredli, Morelia_carinata, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae, Morelia_viridisN, Morelia_viridisS} | 16 | 125 | 0.1249 | – |
| {Candoia_aspera, Loxocemus_bicolor, Morelia_boeleni, Python_curtus, Python_molurus, Python_regius, Python_reticulatus, Python_sebae, Python_timoriensis, Xenopeltis_unicolor} | 10 | 119 | 0.1189 | – |
| {Bothrochilus_boa, Liasis_albertisii, Morelia_amethistina, Morelia_boeleni, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 11 | 112 | 0.1119 | – |
| {Python_molurus, Python_regius, Python_sebae} | 3 | 112 | 0.1119 | – |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_stimsoni} | 3 | 92 | 0.0919 | – |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni, Morelia_viridisN, Morelia_viridisS} | 6 | 88 | 0.0879 | – |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Apodora_papuana, Candoia_aspera, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus, Loxocemus_bicolor, Python_curtus, Python_molurus, Python_regius, Python_reticulatus, Python_sebae, Python_timoriensis, Xenopeltis_unicolor} | 15 | 72 | 0.0719 | – |
| {Morelia_amethistina, Morelia_boeleni, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 9 | 58 | 0.0579 | – |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Liasis_fuscus, Liasis_mackloti, Liasis_olivaceus} | 5 | 51 | 0.0509 | – |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni, Morelia_amethistina, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 12 | 47 | 0.047 | – |
| {Antaresia_maculosa, Antaresia_perthensis} | 2 | 40 | 0.04 | – |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Morelia_boeleni} | 3 | 39 | 0.039 | – |
| {Candoia_aspera, Loxocemus_bicolor, Python_reticulatus, Python_timoriensis, Xenopeltis_unicolor} | 5 | 39 | 0.039 | – |
| {Bothrochilus_boa, Candoia_aspera, Liasis_albertisii, Loxocemus_bicolor, Python_curtus, Python_molurus, Python_regius, Python_reticulatus, Python_sebae, Python_timoriensis, Xenopeltis_unicolor} | 11 | 37 | 0.037 | – |
| {Morelia_bredli, Morelia_oenpelliensis, Morelia_spilota} | 3 | 36 | 0.036 | – |
| {Antaresia_melanocephalus, Antaresia_ramsayi, Bothrochilus_boa, Liasis_albertisii} | 4 | 34 | 0.034 | – |
| {Antaresia_childreni, Antaresia_maculosa, Antaresia_perthensis, Antaresia_stimsoni, Bothrochilus_boa, Liasis_albertisii, Morelia_amethistina, Morelia_bredli, Morelia_clastolepis, Morelia_kinghorni, Morelia_nauta, Morelia_oenpelliensis, Morelia_spilota, Morelia_tracyae} | 14 | 33 | 0.033 | – |
| {Morelia_amethistina, Morelia_tracyae} | 2 | 29 | 0.029 | – |

… 107 more rows in the TSV file.

## Reproducibility

```json
{
  "phylocompare_version": "0.1.0",
  "timestamp_utc": "2026-12-06T13:26:29Z",
  "inputs": [
    {
      "path": "pythonidae_ml_bootstraps.nwk.gz",
      "sha256": "1003d72e1c0eb28645321ea7fbf2e173f0a74cf3144f94cb80910278e09d368b",
      "format": "newick",
      "trees_read": 1001,
      "burnin": 0,
      "thin": 1,
      "trees_used": 1001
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
    "burnin": 0,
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
  "command": "phylocompare consensus data/pythonidae_ml_bootstraps.nwk.gz --reference data/pythonidae_ml.nex --outgroup Candoia_aspera -o examples/bootstrap_support"
}
```
