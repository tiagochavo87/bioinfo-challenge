# One yeast genome, four downloads

BioDataForge contigs · sequences matched by GA4GH refget digest (sha512t24u) and MD5, never by name

| sources | distinct sequences | in every source | names that lie |
|---|---|---|---|
| **4** | **34** | **1** | **48** |

## Sources

| source | file | sequences | total_bp | N | lowercase_% | indexable | identical_to_Ensembl_R64 |
|---|---|---|---|---|---|---|---|
| Ensembl_R64 | Ensembl_R64-1-1.fa.gz | 17 | 12157105 | 0 | 0 | False | 17 |
| UCSC_sacCer3 | UCSC_sacCer3.fa | 17 | 12157105 | 0 | 0 | True | 17 |
| NCBI_build3.1 | iGenomes_NCBI_build3.1.fa | 17 | 12157105 | 0 | 0 | True | 17 |
| Ensembl_EF2 | Ensembl_EF2.fa | 18 | 12162995 | 0 | 0 | True | 1 |

![contig_grid](plots/contig_grid.png)

![shared_sequences](plots/shared_sequences.png)

## Pairs

| source_a | source_b | sequences_a | sequences_b | shared_sequences | shared_bp | identical_names | renamed | same_name_different_sequence | name_key_different_sequence | only_in_a | only_in_b |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Ensembl_R64 | UCSC_sacCer3 | 17 | 17 | 17 | 12157105 | 0 | 17 | 0 | 0 | 0 | 0 |
| Ensembl_R64 | NCBI_build3.1 | 17 | 17 | 17 | 12157105 | 17 | 0 | 0 | 0 | 0 | 0 |
| Ensembl_R64 | Ensembl_EF2 | 17 | 18 | 1 | 85779 | 1 | 0 | 16 | 0 | 16 | 17 |
| UCSC_sacCer3 | NCBI_build3.1 | 17 | 17 | 17 | 12157105 | 0 | 17 | 0 | 0 | 0 | 0 |
| UCSC_sacCer3 | Ensembl_EF2 | 17 | 18 | 1 | 85779 | 0 | 1 | 0 | 16 | 16 | 17 |
| NCBI_build3.1 | Ensembl_EF2 | 17 | 18 | 1 | 85779 | 1 | 0 | 16 | 0 | 16 | 17 |

## Names that point to different sequences

The same name, or names that any converter would treat as equivalent (chr1 / 1, chrM / MT), for different sequences. Data placed on one of these contigs cannot be moved to the other by renaming.

| source | name | length | other_source | other_name | other_length | status |
|---|---|---|---|---|---|---|
| Ensembl_EF2 | I | 230208 | Ensembl_R64 | I | 2.302e+05 | same name, different sequence |
| Ensembl_EF2 | II | 813178 | Ensembl_R64 | II | 8.132e+05 | same name, different sequence |
| Ensembl_EF2 | III | 316617 | Ensembl_R64 | III | 3.166e+05 | same name, different sequence |
| Ensembl_EF2 | IV | 1531919 | Ensembl_R64 | IV | 1.532e+06 | same name, different sequence |
| Ensembl_EF2 | IX | 439885 | Ensembl_R64 | IX | 4.399e+05 | same name, different sequence |
| Ensembl_EF2 | V | 576869 | Ensembl_R64 | V | 5.769e+05 | same name, different sequence |
| Ensembl_EF2 | VI | 270148 | Ensembl_R64 | VI | 2.702e+05 | same name, different sequence |
| Ensembl_EF2 | VII | 1090947 | Ensembl_R64 | VII | 1.091e+06 | same name, different sequence |
| Ensembl_EF2 | VIII | 562643 | Ensembl_R64 | VIII | 5.626e+05 | same name, different sequence |
| Ensembl_EF2 | X | 745741 | Ensembl_R64 | X | 7.458e+05 | same name, different sequence |
| Ensembl_EF2 | XI | 666454 | Ensembl_R64 | XI | 6.668e+05 | same name, different sequence |
| Ensembl_EF2 | XII | 1078175 | Ensembl_R64 | XII | 1.078e+06 | same name, different sequence |
| Ensembl_EF2 | XIII | 924429 | Ensembl_R64 | XIII | 9.244e+05 | same name, different sequence |
| Ensembl_EF2 | XIV | 784334 | Ensembl_R64 | XIV | 7.843e+05 | same name, different sequence |
| Ensembl_EF2 | XV | 1091289 | Ensembl_R64 | XV | 1.091e+06 | same name, different sequence |
| Ensembl_EF2 | XVI | 948062 | Ensembl_R64 | XVI | 9.481e+05 | same name, different sequence |
| Ensembl_EF2 | I | 230208 | UCSC_sacCer3 | chrI | 2.302e+05 | name-key match, different sequence |
| Ensembl_EF2 | II | 813178 | UCSC_sacCer3 | chrII | 8.132e+05 | name-key match, different sequence |
| Ensembl_EF2 | III | 316617 | UCSC_sacCer3 | chrIII | 3.166e+05 | name-key match, different sequence |
| Ensembl_EF2 | IV | 1531919 | UCSC_sacCer3 | chrIV | 1.532e+06 | name-key match, different sequence |
| Ensembl_EF2 | IX | 439885 | UCSC_sacCer3 | chrIX | 4.399e+05 | name-key match, different sequence |
| Ensembl_EF2 | V | 576869 | UCSC_sacCer3 | chrV | 5.769e+05 | name-key match, different sequence |
| Ensembl_EF2 | VI | 270148 | UCSC_sacCer3 | chrVI | 2.702e+05 | name-key match, different sequence |
| Ensembl_EF2 | VII | 1090947 | UCSC_sacCer3 | chrVII | 1.091e+06 | name-key match, different sequence |
| Ensembl_EF2 | VIII | 562643 | UCSC_sacCer3 | chrVIII | 5.626e+05 | name-key match, different sequence |
| Ensembl_EF2 | X | 745741 | UCSC_sacCer3 | chrX | 7.458e+05 | name-key match, different sequence |
| Ensembl_EF2 | XI | 666454 | UCSC_sacCer3 | chrXI | 6.668e+05 | name-key match, different sequence |
| Ensembl_EF2 | XII | 1078175 | UCSC_sacCer3 | chrXII | 1.078e+06 | name-key match, different sequence |
| Ensembl_EF2 | XIII | 924429 | UCSC_sacCer3 | chrXIII | 9.244e+05 | name-key match, different sequence |
| Ensembl_EF2 | XIV | 784334 | UCSC_sacCer3 | chrXIV | 7.843e+05 | name-key match, different sequence |
| Ensembl_EF2 | XV | 1091289 | UCSC_sacCer3 | chrXV | 1.091e+06 | name-key match, different sequence |
| Ensembl_EF2 | XVI | 948062 | UCSC_sacCer3 | chrXVI | 9.481e+05 | name-key match, different sequence |
| Ensembl_EF2 | I | 230208 | NCBI_build3.1 | I | 2.302e+05 | same name, different sequence |
| Ensembl_EF2 | II | 813178 | NCBI_build3.1 | II | 8.132e+05 | same name, different sequence |
| Ensembl_EF2 | III | 316617 | NCBI_build3.1 | III | 3.166e+05 | same name, different sequence |
| Ensembl_EF2 | IV | 1531919 | NCBI_build3.1 | IV | 1.532e+06 | same name, different sequence |
| Ensembl_EF2 | IX | 439885 | NCBI_build3.1 | IX | 4.399e+05 | same name, different sequence |
| Ensembl_EF2 | V | 576869 | NCBI_build3.1 | V | 5.769e+05 | same name, different sequence |
| Ensembl_EF2 | VI | 270148 | NCBI_build3.1 | VI | 2.702e+05 | same name, different sequence |
| Ensembl_EF2 | VII | 1090947 | NCBI_build3.1 | VII | 1.091e+06 | same name, different sequence |
| Ensembl_EF2 | VIII | 562643 | NCBI_build3.1 | VIII | 5.626e+05 | same name, different sequence |
| Ensembl_EF2 | X | 745741 | NCBI_build3.1 | X | 7.458e+05 | same name, different sequence |
| Ensembl_EF2 | XI | 666454 | NCBI_build3.1 | XI | 6.668e+05 | same name, different sequence |
| Ensembl_EF2 | XII | 1078175 | NCBI_build3.1 | XII | 1.078e+06 | same name, different sequence |
| Ensembl_EF2 | XIII | 924429 | NCBI_build3.1 | XIII | 9.244e+05 | same name, different sequence |
| Ensembl_EF2 | XIV | 784334 | NCBI_build3.1 | XIV | 7.843e+05 | same name, different sequence |
| Ensembl_EF2 | XV | 1091289 | NCBI_build3.1 | XV | 1.091e+06 | same name, different sequence |
| Ensembl_EF2 | XVI | 948062 | NCBI_build3.1 | XVI | 9.481e+05 | same name, different sequence |

## Alias table

Names that denote the same sequence; pass alias.tsv to --alias of the other commands.

| length | Ensembl_R64 | UCSC_sacCer3 | NCBI_build3.1 | Ensembl_EF2 |
|---|---|---|---|---|
| 85779 | MT | chrM | MT | MT |
| 1531933 | IV | chrIV | IV |  |
| 1091291 | XV | chrXV | XV |  |
| 1090940 | VII | chrVII | VII |  |
| 1078177 | XII | chrXII | XII |  |
| 948066 | XVI | chrXVI | XVI |  |
| 924431 | XIII | chrXIII | XIII |  |
| 813184 | II | chrII | II |  |
| 784333 | XIV | chrXIV | XIV |  |
| 745751 | X | chrX | X |  |
| 666816 | XI | chrXI | XI |  |
| 576874 | V | chrV | V |  |
| 562643 | VIII | chrVIII | VIII |  |
| 439888 | IX | chrIX | IX |  |
| 316620 | III | chrIII | III |  |
| 270161 | VI | chrVI | VI |  |
| 230218 | I | chrI | I |  |

## Contig names used by other files

| file | format | fasta | contigs_used | exact | via_alias | name_guess_only | missing |
|---|---|---|---|---|---|---|---|
| Ensembl_R64-1-1.genes.gtf.gz | gtf | Ensembl_R64 | 17 | 34945 | 0 | 0 | 0 |
| Ensembl_R64-1-1.genes.gtf.gz | gtf | UCSC_sacCer3 | 17 | 0 | 34945 | 0 | 0 |
| Ensembl_R64-1-1.genes.gtf.gz | gtf | NCBI_build3.1 | 17 | 34945 | 0 | 0 | 0 |
| Ensembl_R64-1-1.genes.gtf.gz | gtf | Ensembl_EF2 | 17 | 34945 | 0 | 0 | 0 |
| Ensembl_EF2.genes.gtf.gz | gtf | Ensembl_R64 | 18 | 27989 | 0 | 0 | 16 |
| Ensembl_EF2.genes.gtf.gz | gtf | UCSC_sacCer3 | 18 | 0 | 27989 | 0 | 16 |
| Ensembl_EF2.genes.gtf.gz | gtf | NCBI_build3.1 | 18 | 27989 | 0 | 0 | 16 |
| Ensembl_EF2.genes.gtf.gz | gtf | Ensembl_EF2 | 18 | 28005 | 0 | 0 | 0 |

## Every sequence

| source | name | length | md5 | sha512t24u | gc_percent | n_count | lowercase_percent | non_iupac |
|---|---|---|---|---|---|---|---|---|
| Ensembl_R64 | I | 230218 | 6681ac2f62509cfc220d78751b8dc524 | lZyxiD_ByprhOUzrR1o1bq0ezO_1gkrn | 39.27 | 0 | 0 | 0 |
| Ensembl_R64 | II | 813184 | 97a317c689cbdd7e92a5c159acd290d2 | vw8jTiV5SAPDH4TEIZhNGylzNsQM4NC9 | 38.34 | 0 | 0 | 0 |
| Ensembl_R64 | III | 316620 | 54f4a74aa6392d9e19b82c38aa8ab345 | A_i2Id0FjBI-tQyU4ZaCEdxRzQheDevn | 38.53 | 0 | 0 | 0 |
| Ensembl_R64 | IV | 1531933 | 74180788027e20df3de53dcb2367d9e3 | QXSUMoZW_SSsCCN9_wc-xmubKQSOn3Qb | 37.91 | 0 | 0 | 0 |
| Ensembl_R64 | IX | 439888 | 4eae53ae7b2029b7e1075461c3eb9aac | hb1scjdCWL89PtAkR0AVH9-dNH5R0FsN | 38.9 | 0 | 0 | 0 |
| Ensembl_R64 | MT | 85779 | 71c39cf065b8d574f636b654c274cf1b | DrOlaWEY9iBBQrAAvbrzXsQlzZRV2J59 | 17.11 | 0 | 0 | 0 |
| Ensembl_R64 | V | 576874 | d2787193198c8d260f58f2097f9e1e39 | UN_b-wij0EtsgFqQ2xNsbXs_GYQQIbeQ | 38.51 | 0 | 0 | 0 |
| Ensembl_R64 | VI | 270161 | b7ebc601f9a7df2e1ec5863deeae88a3 | z-qJgWoacRBV77zcMgZN9E_utrdzmQsH | 38.73 | 0 | 0 | 0 |
| Ensembl_R64 | VII | 1090940 | a308c7ebf0b67c4926bc190dc4ba8ed8 | 9wkqGXgK6bvM0gcjBiTDk9tAaqOZojlR | 38.06 | 0 | 0 | 0 |
| Ensembl_R64 | VIII | 562643 | f66a4f8eef89fc3c3a393fe0210169f1 | K8ln7Ygob_lcVjNh-C8kUydzZjRt3UDf | 38.49 | 0 | 0 | 0 |
| Ensembl_R64 | X | 745751 | 6757b8c7d9cca2c56401e2484cf5e2fb | DKiPmNQT_aUFndwpRiUbgkRj4DPHgGjd | 38.37 | 0 | 0 | 0 |
| Ensembl_R64 | XI | 666816 | e72df2471be793f8aa06850348a896fa | RwKcMXVadHZub1qL0Y5c1gmNU1_vHFme | 38.07 | 0 | 0 | 0 |
| Ensembl_R64 | XII | 1078177 | 77945d734ab92ad527d8920c9d78ac1c | 1sw7ZtgO9JRb1kUEuhVz1wBix5_8Opci | 38.48 | 0 | 0 | 0 |
| Ensembl_R64 | XIII | 924431 | 073f9ff1c599c1a6867de2c7e4355394 | V7DQqMKG7bcyxiMZK9wNjkK-udR7hrad | 38.2 | 0 | 0 | 0 |
| Ensembl_R64 | XIV | 784333 | 188bca5110182a786cd42686ec6882c6 | R8nT1N2qQFMc_uVMQUVMw-D2GcVmb5v6 | 38.64 | 0 | 0 | 0 |
| Ensembl_R64 | XV | 1091291 | 7e02090a38f05459102d1a9a83703534 | DPa_ORXLkGyyCbW9SWeqePfortM-Vdlm | 38.16 | 0 | 0 | 0 |
| Ensembl_R64 | XVI | 948066 | 232475e9a61a5e07f9cb2df4a2dad757 | koyLEKoDOQtGHjb4r0m3o2SXxI09Z_sI | 38.06 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrI | 230218 | 6681ac2f62509cfc220d78751b8dc524 | lZyxiD_ByprhOUzrR1o1bq0ezO_1gkrn | 39.27 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrII | 813184 | 97a317c689cbdd7e92a5c159acd290d2 | vw8jTiV5SAPDH4TEIZhNGylzNsQM4NC9 | 38.34 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrIII | 316620 | 54f4a74aa6392d9e19b82c38aa8ab345 | A_i2Id0FjBI-tQyU4ZaCEdxRzQheDevn | 38.53 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrIV | 1531933 | 74180788027e20df3de53dcb2367d9e3 | QXSUMoZW_SSsCCN9_wc-xmubKQSOn3Qb | 37.91 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrIX | 439888 | 4eae53ae7b2029b7e1075461c3eb9aac | hb1scjdCWL89PtAkR0AVH9-dNH5R0FsN | 38.9 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrM | 85779 | 71c39cf065b8d574f636b654c274cf1b | DrOlaWEY9iBBQrAAvbrzXsQlzZRV2J59 | 17.11 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrV | 576874 | d2787193198c8d260f58f2097f9e1e39 | UN_b-wij0EtsgFqQ2xNsbXs_GYQQIbeQ | 38.51 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrVI | 270161 | b7ebc601f9a7df2e1ec5863deeae88a3 | z-qJgWoacRBV77zcMgZN9E_utrdzmQsH | 38.73 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrVII | 1090940 | a308c7ebf0b67c4926bc190dc4ba8ed8 | 9wkqGXgK6bvM0gcjBiTDk9tAaqOZojlR | 38.06 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrVIII | 562643 | f66a4f8eef89fc3c3a393fe0210169f1 | K8ln7Ygob_lcVjNh-C8kUydzZjRt3UDf | 38.49 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrX | 745751 | 6757b8c7d9cca2c56401e2484cf5e2fb | DKiPmNQT_aUFndwpRiUbgkRj4DPHgGjd | 38.37 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXI | 666816 | e72df2471be793f8aa06850348a896fa | RwKcMXVadHZub1qL0Y5c1gmNU1_vHFme | 38.07 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXII | 1078177 | 77945d734ab92ad527d8920c9d78ac1c | 1sw7ZtgO9JRb1kUEuhVz1wBix5_8Opci | 38.48 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXIII | 924431 | 073f9ff1c599c1a6867de2c7e4355394 | V7DQqMKG7bcyxiMZK9wNjkK-udR7hrad | 38.2 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXIV | 784333 | 188bca5110182a786cd42686ec6882c6 | R8nT1N2qQFMc_uVMQUVMw-D2GcVmb5v6 | 38.64 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXV | 1091291 | 7e02090a38f05459102d1a9a83703534 | DPa_ORXLkGyyCbW9SWeqePfortM-Vdlm | 38.16 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXVI | 948066 | 232475e9a61a5e07f9cb2df4a2dad757 | koyLEKoDOQtGHjb4r0m3o2SXxI09Z_sI | 38.06 | 0 | 0 | 0 |
| NCBI_build3.1 | I | 230218 | 6681ac2f62509cfc220d78751b8dc524 | lZyxiD_ByprhOUzrR1o1bq0ezO_1gkrn | 39.27 | 0 | 0 | 0 |
| NCBI_build3.1 | II | 813184 | 97a317c689cbdd7e92a5c159acd290d2 | vw8jTiV5SAPDH4TEIZhNGylzNsQM4NC9 | 38.34 | 0 | 0 | 0 |
| NCBI_build3.1 | III | 316620 | 54f4a74aa6392d9e19b82c38aa8ab345 | A_i2Id0FjBI-tQyU4ZaCEdxRzQheDevn | 38.53 | 0 | 0 | 0 |
| NCBI_build3.1 | IV | 1531933 | 74180788027e20df3de53dcb2367d9e3 | QXSUMoZW_SSsCCN9_wc-xmubKQSOn3Qb | 37.91 | 0 | 0 | 0 |
| NCBI_build3.1 | IX | 439888 | 4eae53ae7b2029b7e1075461c3eb9aac | hb1scjdCWL89PtAkR0AVH9-dNH5R0FsN | 38.9 | 0 | 0 | 0 |
| NCBI_build3.1 | MT | 85779 | 71c39cf065b8d574f636b654c274cf1b | DrOlaWEY9iBBQrAAvbrzXsQlzZRV2J59 | 17.11 | 0 | 0 | 0 |
| NCBI_build3.1 | V | 576874 | d2787193198c8d260f58f2097f9e1e39 | UN_b-wij0EtsgFqQ2xNsbXs_GYQQIbeQ | 38.51 | 0 | 0 | 0 |
| NCBI_build3.1 | VI | 270161 | b7ebc601f9a7df2e1ec5863deeae88a3 | z-qJgWoacRBV77zcMgZN9E_utrdzmQsH | 38.73 | 0 | 0 | 0 |
| NCBI_build3.1 | VII | 1090940 | a308c7ebf0b67c4926bc190dc4ba8ed8 | 9wkqGXgK6bvM0gcjBiTDk9tAaqOZojlR | 38.06 | 0 | 0 | 0 |
| NCBI_build3.1 | VIII | 562643 | f66a4f8eef89fc3c3a393fe0210169f1 | K8ln7Ygob_lcVjNh-C8kUydzZjRt3UDf | 38.49 | 0 | 0 | 0 |
| NCBI_build3.1 | X | 745751 | 6757b8c7d9cca2c56401e2484cf5e2fb | DKiPmNQT_aUFndwpRiUbgkRj4DPHgGjd | 38.37 | 0 | 0 | 0 |
| NCBI_build3.1 | XI | 666816 | e72df2471be793f8aa06850348a896fa | RwKcMXVadHZub1qL0Y5c1gmNU1_vHFme | 38.07 | 0 | 0 | 0 |
| NCBI_build3.1 | XII | 1078177 | 77945d734ab92ad527d8920c9d78ac1c | 1sw7ZtgO9JRb1kUEuhVz1wBix5_8Opci | 38.48 | 0 | 0 | 0 |
| NCBI_build3.1 | XIII | 924431 | 073f9ff1c599c1a6867de2c7e4355394 | V7DQqMKG7bcyxiMZK9wNjkK-udR7hrad | 38.2 | 0 | 0 | 0 |
| NCBI_build3.1 | XIV | 784333 | 188bca5110182a786cd42686ec6882c6 | R8nT1N2qQFMc_uVMQUVMw-D2GcVmb5v6 | 38.64 | 0 | 0 | 0 |
| NCBI_build3.1 | XV | 1091291 | 7e02090a38f05459102d1a9a83703534 | DPa_ORXLkGyyCbW9SWeqePfortM-Vdlm | 38.16 | 0 | 0 | 0 |
| NCBI_build3.1 | XVI | 948066 | 232475e9a61a5e07f9cb2df4a2dad757 | koyLEKoDOQtGHjb4r0m3o2SXxI09Z_sI | 38.06 | 0 | 0 | 0 |
| Ensembl_EF2 | 2-micron | 6318 | 4fce2daa1d5b988f7b1c3f85a72f0561 | Qd8c9hxlf7JfAPWplsl6IW2EG8895HHI | 38.98 | 0 | 0 | 0 |
| Ensembl_EF2 | I | 230208 | 2effd4adbf700613e3749c0c4ef5ce18 | pAs3VVvH4hF340t6QfGScOh7nul59YGc | 39.27 | 0 | 0 | 0 |
| Ensembl_EF2 | II | 813178 | 672ccac60edc61550caa540019ada6fa | RRVJS2fuICWOjfmudJd2886YdpMxTtgc | 38.34 | 0 | 0 | 0 |
| Ensembl_EF2 | III | 316617 | 7728abd795a836a28ac5302a822ae3bf | 6qAFSYhCM0AVWshQv8ngpO37KtPher7N | 38.53 | 0 | 0 | 0 |
| Ensembl_EF2 | IV | 1531919 | 7bc10eeecdbf1c181dcdcdc753601c57 | WXwYKImfNwqXlgsxDaHtxKBKx76ZHyJc | 37.91 | 0 | 0 | 0 |
| Ensembl_EF2 | IX | 439885 | 2fd34473d35a98406b22cf1acc7e4272 | FD4o8mpAdsCUykF6KNPPsNrpTrMutrmP | 38.9 | 0 | 0 | 0 |
| Ensembl_EF2 | MT | 85779 | 71c39cf065b8d574f636b654c274cf1b | DrOlaWEY9iBBQrAAvbrzXsQlzZRV2J59 | 17.11 | 0 | 0 | 0 |
| Ensembl_EF2 | V | 576869 | 2b9aeb682e653932db18aa15141a894f | 3ocB5rffIDm0f47p76kWZpXtXYCs5lX_ | 38.51 | 0 | 0 | 0 |
| Ensembl_EF2 | VI | 270148 | 4f082ebb0ff6891de0977a44b979a828 | wCa62pWTsCCNUu2wgtrisfx0MaMfdoW_ | 38.73 | 0 | 0 | 0 |
| Ensembl_EF2 | VII | 1090947 | 59b012e1e2af76cda86349ab4170189d | -gdOxO2MiU7i_8wAK3wyhQL6GlhL_OU- | 38.06 | 0 | 0 | 0 |
| Ensembl_EF2 | VIII | 562643 | d666bf2e0615bfaea40d4e28f50a7407 | 2_QDtupdWhpgKW-e1toZ87Ai0LUPEj9k | 38.49 | 0 | 0 | 0 |
| Ensembl_EF2 | X | 745741 | cbcd77d72af506742a50e737b2702078 | yEh5xRQOl2f4dqMsubCMsKwSr4tI-ftD | 38.37 | 0 | 0 | 0 |
| Ensembl_EF2 | XI | 666454 | fcb8b3e717b6b60cafa9e4f695ff7fd9 | aQ-UHdy2frJAeG6ph5KUmWF8xdpNHm00 | 38.07 | 0 | 0 | 0 |
| Ensembl_EF2 | XII | 1078175 | e3671a75d26be1bd238fca7603aeb1c7 | nxnUytO11V5wEhfjRr2ZSCGbQ3XyfYk1 | 38.48 | 0 | 0 | 0 |
| Ensembl_EF2 | XIII | 924429 | bd7749aa603a68c807c4b5eaa92bb797 | HFZdaaKKtj4mtz-LmMtX8I1Uc1CyDlA4 | 38.2 | 0 | 0 | 0 |
| Ensembl_EF2 | XIV | 784334 | baeec8552a02417a3d6e793a819f32dd | uNFgfiSqquzpp0Zw3Tk-8x5ugU-sRQ9J | 38.64 | 0 | 0 | 0 |
| Ensembl_EF2 | XV | 1091289 | b851ae530640b418070c789fa2e93c32 | WTbW0swBZEKr4vYKZq5cvQImS34xg1Nx | 38.16 | 0 | 0 | 0 |
| Ensembl_EF2 | XVI | 948062 | 2e4064f6a9abf2a34ab64e37149875fb | D5lRCbxTERiNtQ1ycJamL7O8MYEoMX0H | 38.06 | 0 | 0 | 0 |

## Reproducibility

```json
{
  "command": "biodataforge contigs Ensembl_R64=data/yeast/Ensembl_R64-1-1.fa.gz UCSC_sacCer3=data/large/UCSC_sacCer3.fa NCBI_build3.1=data/large/iGenomes_NCBI_build3.1.fa Ensembl_EF2=data/large/Ensembl_EF2.fa --check data/yeast/Ensembl_R64-1-1.genes.gtf.gz data/yeast/Ensembl_EF2.genes.gtf.gz --name One yeast genome, four downloads -o examples/yeast_assemblies",
  "inputs": {
    "fasta[0]": {
      "path": "data/yeast/Ensembl_R64-1-1.fa.gz",
      "sha256": "fabe84042cf8d8c06b9cb3aa5e6073a3b39883a6a56e987fc3d49818ea449589"
    },
    "fasta[1]": {
      "path": "data/large/UCSC_sacCer3.fa",
      "sha256": "e81d991d9a54de1570a868da6ff6496e070ddb3d68638f61f967068d2e49e27c"
    },
    "fasta[2]": {
      "path": "data/large/iGenomes_NCBI_build3.1.fa",
      "sha256": "127896b113ba69d1efe61cf54758fd724104ae17bd98498654aecf6bbfaec3a6"
    },
    "fasta[3]": {
      "path": "data/large/Ensembl_EF2.fa",
      "sha256": "6772fb62709abc7e4cff6b03f335c6225aba9b034c857a6177abc336a6a37051"
    },
    "check[0]": {
      "path": "data/yeast/Ensembl_R64-1-1.genes.gtf.gz",
      "sha256": "3312f90aaf449a7be5ba16a1baa6f8c1f55471348c94d994c0d7a4b3fb407f99"
    },
    "check[1]": {
      "path": "data/yeast/Ensembl_EF2.genes.gtf.gz",
      "sha256": "5d6e18d8c1c0b23342c907aba1b7335df8d1f7d45fdbc5e6579fca2a49457123"
    }
  },
  "parameters": {
    "reference": "Ensembl_R64"
  },
  "versions": {
    "biodataforge": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.5",
    "pandas": "3.1.2",
    "biopython": "1.88",
    "matplotlib": "3.11.2"
  },
  "date": "2026-12-07 12:00:35"
}
```
