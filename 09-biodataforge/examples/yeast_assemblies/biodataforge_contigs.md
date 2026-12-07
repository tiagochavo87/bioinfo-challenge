# One yeast genome, four downloads

BioDataForge contigs · sequences matched by GA4GH refget digest (sha512t24u) and MD5, never by name

| sources | distinct sequences | in every source | contigs whose name hides a different sequence | indels that shift coordinates |
|---|---|---|---|---|
| **4** | **34** | **1** | **16** | **261** |

Two files that use the same contig name do not necessarily hold the same sequence, and two files with different names may hold identical ones. Here every sequence is identified by its content (the GA4GH refget digest and the MD5 used in SAM/CRAM headers), so names are compared only after the sequences are.

## Key findings

- ✅ **Ensembl_R64, UCSC_sacCer3, NCBI_build3.1** hold exactly the same 17 sequences (identical digests), under 2 naming systems (e.g. I / chrI): alias.tsv maps one to the other.
- ❌ **Ensembl_R64, UCSC_sacCer3, NCBI_build3.1** and **Ensembl_EF2** use the same name for 16 contigs whose sequences differ. Across them: **611 substitutions and 261 insertions/deletions**; coordinates drift by up to 362 bp, from position 395 on. Annotations or variants made on one cannot be used on the other by renaming.
- ℹ️ **Ensembl_EF2** has 1 sequence found in no other source: 2-micron.
- ⚠️ `Ensembl_R64-1-1.genes.gtf.gz`: every contig name exists in both **Ensembl_R64** and **Ensembl_EF2**, so a name check passes on both, but those sequences differ. Test which one it belongs to with `biodataforge annotation` (translation) or `variants` (REF concordance).

## Sources

| source | file | sequences | total_bp | N | lowercase_% | indexable | identical_to_Ensembl_R64 |
|---|---|---|---|---|---|---|---|
| Ensembl_R64 | Ensembl_R64-1-1.fa.gz | 17 | 12,157,105 | 0 | 0 | False | 17 |
| UCSC_sacCer3 | UCSC_sacCer3.fa | 17 | 12,157,105 | 0 | 0 | True | 17 |
| NCBI_build3.1 | iGenomes_NCBI_build3.1.fa | 17 | 12,157,105 | 0 | 0 | True | 17 |
| Ensembl_EF2 | Ensembl_EF2.fa | 18 | 12,162,995 | 0 | 0 | True | 1 |

![contig_grid](plots/contig_grid.png)

*Each row is one contig (by what its name means); each column a source. Green: same sequence and name as Ensembl_R64; blue: same sequence under another name; red: a name that means the same contig, but the sequence differs.*

![shared_sequences](plots/shared_sequences.png)

*Number (and share of the smaller set) of byte-identical sequences between every pair of sources.*

![length_gc](plots/length_gc.png)

*Identical sequences sit exactly on top of each other; a dot that moves slightly is a different version of the contig.*

## Pairs

| source_a | source_b | sequences_a | sequences_b | shared_sequences | shared_bp | identical_names | renamed | same_name_different_sequence | name_key_different_sequence | only_in_a | only_in_b |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Ensembl_R64 | UCSC_sacCer3 | 17 | 17 | 17 | 12,157,105 | 0 | 17 | 0 | 0 | 0 | 0 |
| Ensembl_R64 | NCBI_build3.1 | 17 | 17 | 17 | 12,157,105 | 17 | 0 | 0 | 0 | 0 | 0 |
| Ensembl_R64 | Ensembl_EF2 | 17 | 18 | 1 | 85,779 | 1 | 0 | 16 | 0 | 16 | 17 |
| UCSC_sacCer3 | NCBI_build3.1 | 17 | 17 | 17 | 12,157,105 | 0 | 17 | 0 | 0 | 0 | 0 |
| UCSC_sacCer3 | Ensembl_EF2 | 17 | 18 | 1 | 85,779 | 0 | 1 | 0 | 16 | 16 | 17 |
| NCBI_build3.1 | Ensembl_EF2 | 17 | 18 | 1 | 85,779 | 1 | 0 | 16 | 0 | 16 | 17 |

## Names that point to different sequences

The same name, or names that any converter would treat as equivalent (chr1 / 1, chrM / MT), for different sequences. Data placed on one of these contigs cannot be moved to the other by renaming.

| source | name | length | other_source | other_name | other_length | status |
|---|---|---|---|---|---|---|
| Ensembl_EF2 | I | 230,208 | Ensembl_R64 | I | 2.302e+05 | same name, different sequence |
| Ensembl_EF2 | II | 813,178 | Ensembl_R64 | II | 8.132e+05 | same name, different sequence |
| Ensembl_EF2 | III | 316,617 | Ensembl_R64 | III | 3.166e+05 | same name, different sequence |
| Ensembl_EF2 | IV | 1,531,919 | Ensembl_R64 | IV | 1.532e+06 | same name, different sequence |
| Ensembl_EF2 | IX | 439,885 | Ensembl_R64 | IX | 4.399e+05 | same name, different sequence |
| Ensembl_EF2 | V | 576,869 | Ensembl_R64 | V | 5.769e+05 | same name, different sequence |
| Ensembl_EF2 | VI | 270,148 | Ensembl_R64 | VI | 2.702e+05 | same name, different sequence |
| Ensembl_EF2 | VII | 1,090,947 | Ensembl_R64 | VII | 1.091e+06 | same name, different sequence |
| Ensembl_EF2 | VIII | 562,643 | Ensembl_R64 | VIII | 5.626e+05 | same name, different sequence |
| Ensembl_EF2 | X | 745,741 | Ensembl_R64 | X | 7.458e+05 | same name, different sequence |
| Ensembl_EF2 | XI | 666,454 | Ensembl_R64 | XI | 6.668e+05 | same name, different sequence |
| Ensembl_EF2 | XII | 1,078,175 | Ensembl_R64 | XII | 1.078e+06 | same name, different sequence |
| Ensembl_EF2 | XIII | 924,429 | Ensembl_R64 | XIII | 9.244e+05 | same name, different sequence |
| Ensembl_EF2 | XIV | 784,334 | Ensembl_R64 | XIV | 7.843e+05 | same name, different sequence |
| Ensembl_EF2 | XV | 1,091,289 | Ensembl_R64 | XV | 1.091e+06 | same name, different sequence |
| Ensembl_EF2 | XVI | 948,062 | Ensembl_R64 | XVI | 9.481e+05 | same name, different sequence |
| Ensembl_EF2 | I | 230,208 | UCSC_sacCer3 | chrI | 2.302e+05 | name-key match, different sequence |
| Ensembl_EF2 | II | 813,178 | UCSC_sacCer3 | chrII | 8.132e+05 | name-key match, different sequence |
| Ensembl_EF2 | III | 316,617 | UCSC_sacCer3 | chrIII | 3.166e+05 | name-key match, different sequence |
| Ensembl_EF2 | IV | 1,531,919 | UCSC_sacCer3 | chrIV | 1.532e+06 | name-key match, different sequence |
| Ensembl_EF2 | IX | 439,885 | UCSC_sacCer3 | chrIX | 4.399e+05 | name-key match, different sequence |
| Ensembl_EF2 | V | 576,869 | UCSC_sacCer3 | chrV | 5.769e+05 | name-key match, different sequence |
| Ensembl_EF2 | VI | 270,148 | UCSC_sacCer3 | chrVI | 2.702e+05 | name-key match, different sequence |
| Ensembl_EF2 | VII | 1,090,947 | UCSC_sacCer3 | chrVII | 1.091e+06 | name-key match, different sequence |
| Ensembl_EF2 | VIII | 562,643 | UCSC_sacCer3 | chrVIII | 5.626e+05 | name-key match, different sequence |
| Ensembl_EF2 | X | 745,741 | UCSC_sacCer3 | chrX | 7.458e+05 | name-key match, different sequence |
| Ensembl_EF2 | XI | 666,454 | UCSC_sacCer3 | chrXI | 6.668e+05 | name-key match, different sequence |
| Ensembl_EF2 | XII | 1,078,175 | UCSC_sacCer3 | chrXII | 1.078e+06 | name-key match, different sequence |
| Ensembl_EF2 | XIII | 924,429 | UCSC_sacCer3 | chrXIII | 9.244e+05 | name-key match, different sequence |
| Ensembl_EF2 | XIV | 784,334 | UCSC_sacCer3 | chrXIV | 7.843e+05 | name-key match, different sequence |
| Ensembl_EF2 | XV | 1,091,289 | UCSC_sacCer3 | chrXV | 1.091e+06 | name-key match, different sequence |
| Ensembl_EF2 | XVI | 948,062 | UCSC_sacCer3 | chrXVI | 9.481e+05 | name-key match, different sequence |
| Ensembl_EF2 | I | 230,208 | NCBI_build3.1 | I | 2.302e+05 | same name, different sequence |
| Ensembl_EF2 | II | 813,178 | NCBI_build3.1 | II | 8.132e+05 | same name, different sequence |
| Ensembl_EF2 | III | 316,617 | NCBI_build3.1 | III | 3.166e+05 | same name, different sequence |
| Ensembl_EF2 | IV | 1,531,919 | NCBI_build3.1 | IV | 1.532e+06 | same name, different sequence |
| Ensembl_EF2 | IX | 439,885 | NCBI_build3.1 | IX | 4.399e+05 | same name, different sequence |
| Ensembl_EF2 | V | 576,869 | NCBI_build3.1 | V | 5.769e+05 | same name, different sequence |
| Ensembl_EF2 | VI | 270,148 | NCBI_build3.1 | VI | 2.702e+05 | same name, different sequence |
| Ensembl_EF2 | VII | 1,090,947 | NCBI_build3.1 | VII | 1.091e+06 | same name, different sequence |
| Ensembl_EF2 | VIII | 562,643 | NCBI_build3.1 | VIII | 5.626e+05 | same name, different sequence |
| Ensembl_EF2 | X | 745,741 | NCBI_build3.1 | X | 7.458e+05 | same name, different sequence |
| Ensembl_EF2 | XI | 666,454 | NCBI_build3.1 | XI | 6.668e+05 | same name, different sequence |
| Ensembl_EF2 | XII | 1,078,175 | NCBI_build3.1 | XII | 1.078e+06 | same name, different sequence |
| Ensembl_EF2 | XIII | 924,429 | NCBI_build3.1 | XIII | 9.244e+05 | same name, different sequence |
| Ensembl_EF2 | XIV | 784,334 | NCBI_build3.1 | XIV | 7.843e+05 | same name, different sequence |
| Ensembl_EF2 | XV | 1,091,289 | NCBI_build3.1 | XV | 1.091e+06 | same name, different sequence |
| Ensembl_EF2 | XVI | 948,062 | NCBI_build3.1 | XVI | 9.481e+05 | same name, different sequence |

## How the conflicting contigs differ

Each pair was anchored by the 31-mers that occur once in both sequences; anchors with the same offset form gap-free runs whose bases are compared one by one. A change of offset between runs is an insertion or deletion: from there on, every coordinate (gene, variant, read alignment) is shifted. Counts are alignment-free estimates; a dedicated aligner may place indels in repeats a few bases differently.

![drift](plots/drift.png)

*Offset between the two versions along the contig. A flat line at 0 with red ticks means substitutions only; every step moves all downstream coordinates.*

| source_a | contig_a | source_b | contig_b | length_a | length_b | anchors | aligned_bp | aligned_percent_a | substitutions | indel_events | max_shift | net_length_change | out_of_order_runs | first_difference |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Ensembl_R64 | I | Ensembl_EF2 | I | 230,218 | 230,208 | 222,801 | 230,043 | 99.92 | 72 | 24 | 10 | -10 | 0 | 3836 |
| Ensembl_R64 | II | Ensembl_EF2 | II | 813,184 | 813,178 | 798,941 | 813,083 | 99.99 | 147 | 33 | 6 | -6 | 0 | 11,053 |
| Ensembl_R64 | III | Ensembl_EF2 | III | 316,620 | 316,617 | 308,111 | 316,620 | 100 | 7 | 4 | 4 | -3 | 0 | 101,652 |
| Ensembl_R64 | IV | Ensembl_EF2 | IV | 1,531,933 | 1,531,919 | 1,469,818 | 1,531,884 | 100 | 49 | 21 | 15 | -14 | 0 | 24,415 |
| Ensembl_R64 | IX | Ensembl_EF2 | IX | 439,888 | 439,885 | 436,345 | 439,879 | 100 | 1 | 7 | 4 | -3 | 0 | 128,404 |
| Ensembl_R64 | V | Ensembl_EF2 | V | 576,874 | 576,869 | 565,396 | 576,873 | 100 | 16 | 5 | 5 | -5 | 0 | 9168 |
| Ensembl_R64 | VI | Ensembl_EF2 | VI | 270,161 | 270,148 | 268,483 | 270,126 | 99.99 | 15 | 12 | 13 | -13 | 0 | 4827 |
| Ensembl_R64 | VII | Ensembl_EF2 | VII | 1,090,940 | 1,090,947 | 1,072,832 | 1,090,829 | 99.99 | 55 | 45 | 7 | 7 | 0 | 72,713 |
| Ensembl_R64 | VIII | Ensembl_EF2 | VIII | 562,643 | 562,643 | 554,154 | 560,675 | 99.65 | 4 | 20 | 7 | 0 | 0 | 2252 |
| Ensembl_R64 | X | Ensembl_EF2 | X | 745,751 | 745,741 | 731,774 | 745,673 | 99.99 | 69 | 25 | 12 | -10 | 0 | 59,472 |
| Ensembl_R64 | XI | Ensembl_EF2 | XI | 666,816 | 666,454 | 663,630 | 666,408 | 99.94 | 53 | 17 | 362 | -362 | 0 | 395 |
| Ensembl_R64 | XII | Ensembl_EF2 | XII | 1,078,177 | 1,078,175 | 1,004,436 | 1,074,840 | 99.69 | 9 | 12 | 4 | -2 | 0 | 32,903 |
| Ensembl_R64 | XIII | Ensembl_EF2 | XIII | 924,431 | 924,429 | 904,434 | 924,431 | 100 | 14 | 4 | 2 | -2 | 0 | 9542 |
| Ensembl_R64 | XIV | Ensembl_EF2 | XIV | 784,333 | 784,334 | 780,042 | 784,320 | 100 | 20 | 7 | 3 | 1 | 0 | 23,472 |
| Ensembl_R64 | XV | Ensembl_EF2 | XV | 1,091,291 | 1,091,289 | 1,077,195 | 1,091,285 | 100 | 73 | 15 | 3 | -2 | 0 | 8477 |
| Ensembl_R64 | XVI | Ensembl_EF2 | XVI | 948,066 | 948,062 | 925,980 | 948,061 | 100 | 7 | 10 | 4 | -4 | 0 | 126,769 |

## Alias table

Names that denote the same sequence; pass `alias.tsv` to `--alias` of the other commands.

| length | Ensembl_R64 | UCSC_sacCer3 | NCBI_build3.1 | Ensembl_EF2 |
|---|---|---|---|---|
| 85,779 | MT | chrM | MT | MT |
| 1,531,933 | IV | chrIV | IV |  |
| 1,091,291 | XV | chrXV | XV |  |
| 1,090,940 | VII | chrVII | VII |  |
| 1,078,177 | XII | chrXII | XII |  |
| 948,066 | XVI | chrXVI | XVI |  |
| 924,431 | XIII | chrXIII | XIII |  |
| 813,184 | II | chrII | II |  |
| 784,333 | XIV | chrXIV | XIV |  |
| 745,751 | X | chrX | X |  |
| 666,816 | XI | chrXI | XI |  |
| 576,874 | V | chrV | V |  |
| 562,643 | VIII | chrVIII | VIII |  |
| 439,888 | IX | chrIX | IX |  |
| 316,620 | III | chrIII | III |  |
| 270,161 | VI | chrVI | VI |  |
| 230,218 | I | chrI | I |  |

## Contig names used by other files

Each file's contig names looked up in each FASTA. `exact` only means the name exists there; it says nothing about whether the sequence is the one the file was made on (see Key findings).

| file | format | fasta | contigs_used | exact | via_alias | name_guess_only | missing |
|---|---|---|---|---|---|---|---|
| Ensembl_R64-1-1.genes.gtf.gz | gtf | Ensembl_R64 | 17 | 34,945 | 0 | 0 | 0 |
| Ensembl_R64-1-1.genes.gtf.gz | gtf | UCSC_sacCer3 | 17 | 0 | 34,945 | 0 | 0 |
| Ensembl_R64-1-1.genes.gtf.gz | gtf | NCBI_build3.1 | 17 | 34,945 | 0 | 0 | 0 |
| Ensembl_R64-1-1.genes.gtf.gz | gtf | Ensembl_EF2 | 17 | 34,945 | 0 | 0 | 0 |
| Ensembl_EF2.genes.gtf.gz | gtf | Ensembl_R64 | 18 | 27,989 | 0 | 0 | 16 |
| Ensembl_EF2.genes.gtf.gz | gtf | UCSC_sacCer3 | 18 | 0 | 27,989 | 0 | 16 |
| Ensembl_EF2.genes.gtf.gz | gtf | NCBI_build3.1 | 18 | 27,989 | 0 | 0 | 16 |
| Ensembl_EF2.genes.gtf.gz | gtf | Ensembl_EF2 | 18 | 28,005 | 0 | 0 | 0 |

## Every sequence

| source | name | length | md5 | sha512t24u | gc_percent | n_count | lowercase_percent | non_iupac |
|---|---|---|---|---|---|---|---|---|
| Ensembl_R64 | I | 230,218 | 6681ac2f62509cfc220d78751b8dc524 | lZyxiD_ByprhOUzrR1o1bq0ezO_1gkrn | 39.27 | 0 | 0 | 0 |
| Ensembl_R64 | II | 813,184 | 97a317c689cbdd7e92a5c159acd290d2 | vw8jTiV5SAPDH4TEIZhNGylzNsQM4NC9 | 38.34 | 0 | 0 | 0 |
| Ensembl_R64 | III | 316,620 | 54f4a74aa6392d9e19b82c38aa8ab345 | A_i2Id0FjBI-tQyU4ZaCEdxRzQheDevn | 38.53 | 0 | 0 | 0 |
| Ensembl_R64 | IV | 1,531,933 | 74180788027e20df3de53dcb2367d9e3 | QXSUMoZW_SSsCCN9_wc-xmubKQSOn3Qb | 37.91 | 0 | 0 | 0 |
| Ensembl_R64 | IX | 439,888 | 4eae53ae7b2029b7e1075461c3eb9aac | hb1scjdCWL89PtAkR0AVH9-dNH5R0FsN | 38.9 | 0 | 0 | 0 |
| Ensembl_R64 | MT | 85,779 | 71c39cf065b8d574f636b654c274cf1b | DrOlaWEY9iBBQrAAvbrzXsQlzZRV2J59 | 17.11 | 0 | 0 | 0 |
| Ensembl_R64 | V | 576,874 | d2787193198c8d260f58f2097f9e1e39 | UN_b-wij0EtsgFqQ2xNsbXs_GYQQIbeQ | 38.51 | 0 | 0 | 0 |
| Ensembl_R64 | VI | 270,161 | b7ebc601f9a7df2e1ec5863deeae88a3 | z-qJgWoacRBV77zcMgZN9E_utrdzmQsH | 38.73 | 0 | 0 | 0 |
| Ensembl_R64 | VII | 1,090,940 | a308c7ebf0b67c4926bc190dc4ba8ed8 | 9wkqGXgK6bvM0gcjBiTDk9tAaqOZojlR | 38.06 | 0 | 0 | 0 |
| Ensembl_R64 | VIII | 562,643 | f66a4f8eef89fc3c3a393fe0210169f1 | K8ln7Ygob_lcVjNh-C8kUydzZjRt3UDf | 38.49 | 0 | 0 | 0 |
| Ensembl_R64 | X | 745,751 | 6757b8c7d9cca2c56401e2484cf5e2fb | DKiPmNQT_aUFndwpRiUbgkRj4DPHgGjd | 38.37 | 0 | 0 | 0 |
| Ensembl_R64 | XI | 666,816 | e72df2471be793f8aa06850348a896fa | RwKcMXVadHZub1qL0Y5c1gmNU1_vHFme | 38.07 | 0 | 0 | 0 |
| Ensembl_R64 | XII | 1,078,177 | 77945d734ab92ad527d8920c9d78ac1c | 1sw7ZtgO9JRb1kUEuhVz1wBix5_8Opci | 38.48 | 0 | 0 | 0 |
| Ensembl_R64 | XIII | 924,431 | 073f9ff1c599c1a6867de2c7e4355394 | V7DQqMKG7bcyxiMZK9wNjkK-udR7hrad | 38.2 | 0 | 0 | 0 |
| Ensembl_R64 | XIV | 784,333 | 188bca5110182a786cd42686ec6882c6 | R8nT1N2qQFMc_uVMQUVMw-D2GcVmb5v6 | 38.64 | 0 | 0 | 0 |
| Ensembl_R64 | XV | 1,091,291 | 7e02090a38f05459102d1a9a83703534 | DPa_ORXLkGyyCbW9SWeqePfortM-Vdlm | 38.16 | 0 | 0 | 0 |
| Ensembl_R64 | XVI | 948,066 | 232475e9a61a5e07f9cb2df4a2dad757 | koyLEKoDOQtGHjb4r0m3o2SXxI09Z_sI | 38.06 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrI | 230,218 | 6681ac2f62509cfc220d78751b8dc524 | lZyxiD_ByprhOUzrR1o1bq0ezO_1gkrn | 39.27 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrII | 813,184 | 97a317c689cbdd7e92a5c159acd290d2 | vw8jTiV5SAPDH4TEIZhNGylzNsQM4NC9 | 38.34 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrIII | 316,620 | 54f4a74aa6392d9e19b82c38aa8ab345 | A_i2Id0FjBI-tQyU4ZaCEdxRzQheDevn | 38.53 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrIV | 1,531,933 | 74180788027e20df3de53dcb2367d9e3 | QXSUMoZW_SSsCCN9_wc-xmubKQSOn3Qb | 37.91 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrIX | 439,888 | 4eae53ae7b2029b7e1075461c3eb9aac | hb1scjdCWL89PtAkR0AVH9-dNH5R0FsN | 38.9 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrM | 85,779 | 71c39cf065b8d574f636b654c274cf1b | DrOlaWEY9iBBQrAAvbrzXsQlzZRV2J59 | 17.11 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrV | 576,874 | d2787193198c8d260f58f2097f9e1e39 | UN_b-wij0EtsgFqQ2xNsbXs_GYQQIbeQ | 38.51 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrVI | 270,161 | b7ebc601f9a7df2e1ec5863deeae88a3 | z-qJgWoacRBV77zcMgZN9E_utrdzmQsH | 38.73 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrVII | 1,090,940 | a308c7ebf0b67c4926bc190dc4ba8ed8 | 9wkqGXgK6bvM0gcjBiTDk9tAaqOZojlR | 38.06 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrVIII | 562,643 | f66a4f8eef89fc3c3a393fe0210169f1 | K8ln7Ygob_lcVjNh-C8kUydzZjRt3UDf | 38.49 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrX | 745,751 | 6757b8c7d9cca2c56401e2484cf5e2fb | DKiPmNQT_aUFndwpRiUbgkRj4DPHgGjd | 38.37 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXI | 666,816 | e72df2471be793f8aa06850348a896fa | RwKcMXVadHZub1qL0Y5c1gmNU1_vHFme | 38.07 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXII | 1,078,177 | 77945d734ab92ad527d8920c9d78ac1c | 1sw7ZtgO9JRb1kUEuhVz1wBix5_8Opci | 38.48 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXIII | 924,431 | 073f9ff1c599c1a6867de2c7e4355394 | V7DQqMKG7bcyxiMZK9wNjkK-udR7hrad | 38.2 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXIV | 784,333 | 188bca5110182a786cd42686ec6882c6 | R8nT1N2qQFMc_uVMQUVMw-D2GcVmb5v6 | 38.64 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXV | 1,091,291 | 7e02090a38f05459102d1a9a83703534 | DPa_ORXLkGyyCbW9SWeqePfortM-Vdlm | 38.16 | 0 | 0 | 0 |
| UCSC_sacCer3 | chrXVI | 948,066 | 232475e9a61a5e07f9cb2df4a2dad757 | koyLEKoDOQtGHjb4r0m3o2SXxI09Z_sI | 38.06 | 0 | 0 | 0 |
| NCBI_build3.1 | I | 230,218 | 6681ac2f62509cfc220d78751b8dc524 | lZyxiD_ByprhOUzrR1o1bq0ezO_1gkrn | 39.27 | 0 | 0 | 0 |
| NCBI_build3.1 | II | 813,184 | 97a317c689cbdd7e92a5c159acd290d2 | vw8jTiV5SAPDH4TEIZhNGylzNsQM4NC9 | 38.34 | 0 | 0 | 0 |
| NCBI_build3.1 | III | 316,620 | 54f4a74aa6392d9e19b82c38aa8ab345 | A_i2Id0FjBI-tQyU4ZaCEdxRzQheDevn | 38.53 | 0 | 0 | 0 |
| NCBI_build3.1 | IV | 1,531,933 | 74180788027e20df3de53dcb2367d9e3 | QXSUMoZW_SSsCCN9_wc-xmubKQSOn3Qb | 37.91 | 0 | 0 | 0 |
| NCBI_build3.1 | IX | 439,888 | 4eae53ae7b2029b7e1075461c3eb9aac | hb1scjdCWL89PtAkR0AVH9-dNH5R0FsN | 38.9 | 0 | 0 | 0 |
| NCBI_build3.1 | MT | 85,779 | 71c39cf065b8d574f636b654c274cf1b | DrOlaWEY9iBBQrAAvbrzXsQlzZRV2J59 | 17.11 | 0 | 0 | 0 |
| NCBI_build3.1 | V | 576,874 | d2787193198c8d260f58f2097f9e1e39 | UN_b-wij0EtsgFqQ2xNsbXs_GYQQIbeQ | 38.51 | 0 | 0 | 0 |
| NCBI_build3.1 | VI | 270,161 | b7ebc601f9a7df2e1ec5863deeae88a3 | z-qJgWoacRBV77zcMgZN9E_utrdzmQsH | 38.73 | 0 | 0 | 0 |
| NCBI_build3.1 | VII | 1,090,940 | a308c7ebf0b67c4926bc190dc4ba8ed8 | 9wkqGXgK6bvM0gcjBiTDk9tAaqOZojlR | 38.06 | 0 | 0 | 0 |
| NCBI_build3.1 | VIII | 562,643 | f66a4f8eef89fc3c3a393fe0210169f1 | K8ln7Ygob_lcVjNh-C8kUydzZjRt3UDf | 38.49 | 0 | 0 | 0 |
| NCBI_build3.1 | X | 745,751 | 6757b8c7d9cca2c56401e2484cf5e2fb | DKiPmNQT_aUFndwpRiUbgkRj4DPHgGjd | 38.37 | 0 | 0 | 0 |
| NCBI_build3.1 | XI | 666,816 | e72df2471be793f8aa06850348a896fa | RwKcMXVadHZub1qL0Y5c1gmNU1_vHFme | 38.07 | 0 | 0 | 0 |
| NCBI_build3.1 | XII | 1,078,177 | 77945d734ab92ad527d8920c9d78ac1c | 1sw7ZtgO9JRb1kUEuhVz1wBix5_8Opci | 38.48 | 0 | 0 | 0 |
| NCBI_build3.1 | XIII | 924,431 | 073f9ff1c599c1a6867de2c7e4355394 | V7DQqMKG7bcyxiMZK9wNjkK-udR7hrad | 38.2 | 0 | 0 | 0 |
| NCBI_build3.1 | XIV | 784,333 | 188bca5110182a786cd42686ec6882c6 | R8nT1N2qQFMc_uVMQUVMw-D2GcVmb5v6 | 38.64 | 0 | 0 | 0 |
| NCBI_build3.1 | XV | 1,091,291 | 7e02090a38f05459102d1a9a83703534 | DPa_ORXLkGyyCbW9SWeqePfortM-Vdlm | 38.16 | 0 | 0 | 0 |
| NCBI_build3.1 | XVI | 948,066 | 232475e9a61a5e07f9cb2df4a2dad757 | koyLEKoDOQtGHjb4r0m3o2SXxI09Z_sI | 38.06 | 0 | 0 | 0 |
| Ensembl_EF2 | 2-micron | 6318 | 4fce2daa1d5b988f7b1c3f85a72f0561 | Qd8c9hxlf7JfAPWplsl6IW2EG8895HHI | 38.98 | 0 | 0 | 0 |
| Ensembl_EF2 | I | 230,208 | 2effd4adbf700613e3749c0c4ef5ce18 | pAs3VVvH4hF340t6QfGScOh7nul59YGc | 39.27 | 0 | 0 | 0 |
| Ensembl_EF2 | II | 813,178 | 672ccac60edc61550caa540019ada6fa | RRVJS2fuICWOjfmudJd2886YdpMxTtgc | 38.34 | 0 | 0 | 0 |
| Ensembl_EF2 | III | 316,617 | 7728abd795a836a28ac5302a822ae3bf | 6qAFSYhCM0AVWshQv8ngpO37KtPher7N | 38.53 | 0 | 0 | 0 |
| Ensembl_EF2 | IV | 1,531,919 | 7bc10eeecdbf1c181dcdcdc753601c57 | WXwYKImfNwqXlgsxDaHtxKBKx76ZHyJc | 37.91 | 0 | 0 | 0 |
| Ensembl_EF2 | IX | 439,885 | 2fd34473d35a98406b22cf1acc7e4272 | FD4o8mpAdsCUykF6KNPPsNrpTrMutrmP | 38.9 | 0 | 0 | 0 |
| Ensembl_EF2 | MT | 85,779 | 71c39cf065b8d574f636b654c274cf1b | DrOlaWEY9iBBQrAAvbrzXsQlzZRV2J59 | 17.11 | 0 | 0 | 0 |
| Ensembl_EF2 | V | 576,869 | 2b9aeb682e653932db18aa15141a894f | 3ocB5rffIDm0f47p76kWZpXtXYCs5lX_ | 38.51 | 0 | 0 | 0 |
| Ensembl_EF2 | VI | 270,148 | 4f082ebb0ff6891de0977a44b979a828 | wCa62pWTsCCNUu2wgtrisfx0MaMfdoW_ | 38.73 | 0 | 0 | 0 |
| Ensembl_EF2 | VII | 1,090,947 | 59b012e1e2af76cda86349ab4170189d | -gdOxO2MiU7i_8wAK3wyhQL6GlhL_OU- | 38.06 | 0 | 0 | 0 |
| Ensembl_EF2 | VIII | 562,643 | d666bf2e0615bfaea40d4e28f50a7407 | 2_QDtupdWhpgKW-e1toZ87Ai0LUPEj9k | 38.49 | 0 | 0 | 0 |
| Ensembl_EF2 | X | 745,741 | cbcd77d72af506742a50e737b2702078 | yEh5xRQOl2f4dqMsubCMsKwSr4tI-ftD | 38.37 | 0 | 0 | 0 |
| Ensembl_EF2 | XI | 666,454 | fcb8b3e717b6b60cafa9e4f695ff7fd9 | aQ-UHdy2frJAeG6ph5KUmWF8xdpNHm00 | 38.07 | 0 | 0 | 0 |
| Ensembl_EF2 | XII | 1,078,175 | e3671a75d26be1bd238fca7603aeb1c7 | nxnUytO11V5wEhfjRr2ZSCGbQ3XyfYk1 | 38.48 | 0 | 0 | 0 |
| Ensembl_EF2 | XIII | 924,429 | bd7749aa603a68c807c4b5eaa92bb797 | HFZdaaKKtj4mtz-LmMtX8I1Uc1CyDlA4 | 38.2 | 0 | 0 | 0 |
| Ensembl_EF2 | XIV | 784,334 | baeec8552a02417a3d6e793a819f32dd | uNFgfiSqquzpp0Zw3Tk-8x5ugU-sRQ9J | 38.64 | 0 | 0 | 0 |
| Ensembl_EF2 | XV | 1,091,289 | b851ae530640b418070c789fa2e93c32 | WTbW0swBZEKr4vYKZq5cvQImS34xg1Nx | 38.16 | 0 | 0 | 0 |
| Ensembl_EF2 | XVI | 948,062 | 2e4064f6a9abf2a34ab64e37149875fb | D5lRCbxTERiNtQ1ycJamL7O8MYEoMX0H | 38.06 | 0 | 0 | 0 |

## How these numbers were validated

BioDataForge was run on public data next to the reference tools and every output compared, record by record (scripts/validate.py; it needs samtools 1.19.2 · bcftools 1.19 · gffread 0.12.7 · bedtools v2.31.1, so it runs on Linux or WSL). This is a check of the tool, not of the files in this report.

| area | reference tool | compared | result |
|---|---|---|---|
| FASTA index and digests | samtools faidx / dict | 11 FASTA files, 76 sequences | 11/11 .fai identical; MD5 = M5 for every sequence |
| GA4GH refget digest | published test values | yeast chrI, ACGT | identical |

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
  "date": "2026-12-07 13:03:19"
}
```
