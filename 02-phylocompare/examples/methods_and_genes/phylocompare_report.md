# PhyloCompare: 8 trees

8 file(s) · 33 shared taxa · unrooted RF

| trees | shared taxa | mean RF | RF range | mean normalized RF | identical pairs |
|---|---|---|---|---|---|
| **8** | **33** | **31.61** | **0–54** | **0.528** | **3.6%** |

## RF heatmap (clustered)

![rf_heatmap](plots/rf_heatmap.png)

## Tree space

![tree_space_pcoa](plots/tree_space_pcoa.png)

Most central tree (smallest mean RF to the others): pythonidae_ml.

## Genus monophyly

Genus = label text before the first underscore. A genus counts as monophyletic in an unrooted tree when its species form one side of a split (that is, with the root placed outside it).

| genus | n_taxa | trees_monophyletic | fraction |
|---|---|---|---|
| Antaresia | 6 | 0 | 0 |
| Liasis | 4 | 0 | 0 |
| Morelia | 12 | 0 | 0 |
| Python | 6 | 0 | 0 |

## RF matrix

| tree | pythonidae_ml | pythonidae_mrbayes_con | pythonidae_beast_mcc | 12S_nj | 16S_nj | CR_nj | CYTB_nj | concatenated_nj |
|---|---|---|---|---|---|---|---|---|
| pythonidae_ml | 0 | 5 | 0 | 40 | 50 | 30 | 22 | 10 |
| pythonidae_mrbayes_con | 5 | 0 | 5 | 41 | 49 | 29 | 23 | 9 |
| pythonidae_beast_mcc | 0 | 5 | 0 | 40 | 50 | 30 | 22 | 10 |
| 12S_nj | 40 | 41 | 40 | 0 | 54 | 40 | 44 | 40 |
| 16S_nj | 50 | 49 | 50 | 54 | 0 | 48 | 52 | 48 |
| CR_nj | 30 | 29 | 30 | 40 | 48 | 0 | 42 | 28 |
| CYTB_nj | 22 | 23 | 22 | 44 | 52 | 42 | 0 | 24 |
| concatenated_nj | 10 | 9 | 10 | 40 | 48 | 28 | 24 | 0 |

## Reproducibility

```json
{
  "phylocompare_version": "0.1.0",
  "timestamp_utc": "2026-12-06T13:26:22Z",
  "inputs": [
    {
      "path": "pythonidae_ml.nex",
      "sha256": "b23041a17f926b46f6dd59e24137079d4f7ad0921207d7a10fa484fd759c9318",
      "format": "nexus",
      "trees_read": 1,
      "burnin": 0,
      "thin": 1,
      "trees_used": 1
    },
    {
      "path": "pythonidae_mrbayes_con.nex",
      "sha256": "e99990961de5c84d3354e0570d90f916474249c5ab0ebe5d26d0506bc350bab2",
      "format": "nexus",
      "trees_read": 2,
      "burnin": 0,
      "thin": 1,
      "trees_used": 1
    },
    {
      "path": "pythonidae_beast_mcc.nex",
      "sha256": "b2473d718228c2a49d5c52e32103b7fea773e9781f231100e9a5d7e8ea158777",
      "format": "nexus",
      "trees_read": 1,
      "burnin": 0,
      "thin": 1,
      "trees_used": 1
    },
    {
      "path": "12S_nj.nwk",
      "sha256": "7bbf9c74e6474c0718c8bec74ecd935c0f5b01431e39ab4829e436487ba282db",
      "format": "newick",
      "trees_read": 1,
      "burnin": 0,
      "thin": 1,
      "trees_used": 1
    },
    {
      "path": "16S_nj.nwk",
      "sha256": "179d71ddce6a92eefe228e86cd2ba94471db05bc6a94d3faac9d8e9659f7b44c",
      "format": "newick",
      "trees_read": 1,
      "burnin": 0,
      "thin": 1,
      "trees_used": 1
    },
    {
      "path": "CR_nj.nwk",
      "sha256": "40b5db87cd4b69b40d9af5f2669952129bcda70318009ef1152c5b56d9b025ee",
      "format": "newick",
      "trees_read": 1,
      "burnin": 0,
      "thin": 1,
      "trees_used": 1
    },
    {
      "path": "CYTB_nj.nwk",
      "sha256": "7783eda3c7a5d22027e8eff6464028f04809949d171c6c44bae51193685cb2fd",
      "format": "newick",
      "trees_read": 1,
      "burnin": 0,
      "thin": 1,
      "trees_used": 1
    },
    {
      "path": "concatenated_nj.nwk",
      "sha256": "ddd43ea88790a8db0359b66693df3a4e90a14db63c1adafdbc22d3ec81445986",
      "format": "newick",
      "trees_read": 1,
      "burnin": 0,
      "thin": 1,
      "trees_used": 1
    }
  ],
  "parameters": {
    "rooted": false,
    "burnin": 0,
    "thin": 1,
    "first_only": true
  },
  "software": {
    "python": "3.13.18",
    "biopython": "1.88",
    "numpy": "2.5.3",
    "pandas": "3.0.5",
    "scipy": "1.18.1"
  },
  "command": "phylocompare matrix --first data/pythonidae_ml.nex data/pythonidae_mrbayes_con.nex data/pythonidae_beast_mcc.nex data/gene_trees/12S_nj.nwk data/gene_trees/16S_nj.nwk data/gene_trees/CR_nj.nwk data/gene_trees/CYTB_nj.nwk data/gene_trees/concatenated_nj.nwk -o examples/methods_and_genes"
}
```
