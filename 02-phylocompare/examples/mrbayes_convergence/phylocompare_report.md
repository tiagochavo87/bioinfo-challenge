# PhyloCompare: 152 trees

4 file(s) · 33 shared taxa · unrooted RF

| trees | shared taxa | mean RF | RF range | mean normalized RF | identical pairs |
|---|---|---|---|---|---|
| **152** | **33** | **7.73** | **0–16** | **0.129** | **0.7%** |

## Within vs between files

For independent MCMC runs, between-run RF close to within-run RF suggests the runs sample the same distribution of topologies.

| group_a | group_b | kind | n_pairs | mean | median | max |
|---|---|---|---|---|---|---|
| run1.t.gz | run1.t.gz | within | 703 | 7.349 | 8 | 14 |
| run1.t.gz | run2.t.gz | between | 1444 | 7.878 | 8 | 16 |
| run1.t.gz | run3.t.gz | between | 1444 | 7.485 | 8 | 16 |
| run1.t.gz | run4.t.gz | between | 1444 | 7.489 | 8 | 16 |
| run2.t.gz | run2.t.gz | within | 703 | 8.242 | 8 | 16 |
| run2.t.gz | run3.t.gz | between | 1444 | 7.999 | 8 | 16 |
| run2.t.gz | run4.t.gz | between | 1444 | 8.025 | 8 | 14 |
| run3.t.gz | run3.t.gz | within | 703 | 7.818 | 8 | 16 |
| run3.t.gz | run4.t.gz | between | 1444 | 7.548 | 8 | 16 |
| run4.t.gz | run4.t.gz | within | 703 | 7.468 | 8 | 14 |

## RF heatmap (clustered)

![rf_heatmap](plots/rf_heatmap.png)

## Tree space

![tree_space_pcoa](plots/tree_space_pcoa.png)

Most central tree (smallest mean RF to the others): run1#36.

## Genus monophyly

Genus = label text before the first underscore. A genus counts as monophyletic in an unrooted tree when its species form one side of a split (that is, with the root placed outside it).

| genus | n_taxa | trees_monophyletic | fraction |
|---|---|---|---|
| Antaresia | 6 | 0 | 0 |
| Liasis | 4 | 0 | 0 |
| Morelia | 12 | 0 | 0 |
| Python | 6 | 0 | 0 |

## Reproducibility

```json
{
  "phylocompare_version": "0.1.0",
  "timestamp_utc": "2026-12-06T13:26:24Z",
  "inputs": [
    {
      "path": "run1.t.gz",
      "sha256": "8a819f311abec1f845108af787e59967d617c70588be16c80b8c20a51dea1b69",
      "format": "nexus",
      "trees_read": 101,
      "burnin": 25,
      "thin": 2,
      "trees_used": 38
    },
    {
      "path": "run2.t.gz",
      "sha256": "3f9ffc1af744dd2497cefd6200f1eff0991464ee5f79b144d76e28f58575f514",
      "format": "nexus",
      "trees_read": 101,
      "burnin": 25,
      "thin": 2,
      "trees_used": 38
    },
    {
      "path": "run3.t.gz",
      "sha256": "5cdf0792d3d6512e59a1d945cd902cedd9ed1f973be0f3212892a61f8564457b",
      "format": "nexus",
      "trees_read": 101,
      "burnin": 25,
      "thin": 2,
      "trees_used": 38
    },
    {
      "path": "run4.t.gz",
      "sha256": "730aaef2b723721bc386706823fd504c513d10ff6316a123503b69711b1e6982",
      "format": "nexus",
      "trees_read": 101,
      "burnin": 25,
      "thin": 2,
      "trees_used": 38
    }
  ],
  "parameters": {
    "rooted": false,
    "burnin": 0.25,
    "thin": 2,
    "first_only": false
  },
  "software": {
    "python": "3.13.18",
    "biopython": "1.88",
    "numpy": "2.5.3",
    "pandas": "3.0.5",
    "scipy": "1.18.1"
  },
  "command": "phylocompare matrix data/mrbayes/run1.t.gz data/mrbayes/run2.t.gz data/mrbayes/run3.t.gz data/mrbayes/run4.t.gz --burnin 0.25 --thin 2 -o examples/mrbayes_convergence"
}
```
