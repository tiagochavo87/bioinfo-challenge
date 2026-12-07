# Quick check: GenoQC, PhyloCompare and EvoRate run again

Every recorded command run again on the same inputs and compared with the committed report

| runs repeated | bit-for-bit identical | reproduced (incl. tolerance) | numbers drift | skipped | compute time |
|---|---|---|---|---|---|
| **11** | **9** | **9** | **2** | **0** | **48 s** |

## Key findings

- ⚠️ **9 of 11** repeated runs reproduce their committed JSON (9 bit-for-bit, 0 within a relative tolerance of 1e-06); 3,207 values compared.
- ⚠️ abalone_lysin, chloroplast: only floating-point numbers move (largest relative difference 7.2e-05); no category, count or label changes. Typical of numerical optimisation run with other library versions.

## Do the runs reproduce?

Each recorded command is run again on the same inputs into a temporary folder, and the new JSON is compared value by value with the committed one (relative tolerance 1e-06; dates and the provenance block are ignored). Tables (TSV, Newick, FASTA…) are compared byte for byte.

![rerun](plots/rerun.png)

| run | tool | status | verdict | values compared | identical | within tolerance | different | text or structure different | max relative difference | tables identical | seconds | note |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 01-genoqc/examples/arabidopsis_chloroplast | GenoQC | rerun | identical | 116 | 116 | 0 | 0 | 0 | 0 | 2/2 | 2.5 |  |
| 01-genoqc/examples/demo_draft | GenoQC | rerun | identical | 634 | 634 | 0 | 0 | 0 | 0 | 2/2 | 4.2 | exit code 2 (the tool's verdict) |
| 01-genoqc/examples/ecoli_k12_10kb | GenoQC | rerun | identical | 101 | 101 | 0 | 0 | 0 | 0 | 2/2 | 2.4 |  |
| 01-genoqc/examples/ypestis_pPCP1 | GenoQC | rerun | identical | 101 | 101 | 0 | 0 | 0 | 0 | 2/2 | 2.3 |  |
| 02-phylocompare/examples/bootstrap_support | PhyloCompare | rerun | identical | 955 | 955 | 0 | 0 | 0 | 0 | 5/5 | 3.9 |  |
| 02-phylocompare/examples/methods_and_genes | PhyloCompare | rerun | identical | 73 | 73 | 0 | 0 | 0 | 0 | 5/5 | 1.5 |  |
| 02-phylocompare/examples/ml_vs_nj | PhyloCompare | rerun | identical | 258 | 258 | 0 | 0 | 0 | 0 | 1/1 | 1.5 |  |
| 02-phylocompare/examples/mrbayes_consensus | PhyloCompare | rerun | identical | 440 | 440 | 0 | 0 | 0 | 0 | 5/5 | 3.1 |  |
| 02-phylocompare/examples/mrbayes_convergence | PhyloCompare | rerun | identical | 431 | 431 | 0 | 0 | 0 | 0 | 6/6 | 2.4 |  |
| 04-evorate/examples/abalone_lysin | EvoRate | rerun | numbers drift | 49 | 46 | 0 | 3 | 0 | 7.193e-05 | 2/6 | 14.6 |  |
| 04-evorate/examples/chloroplast | EvoRate | rerun | numbers drift | 49 | 43 | 1 | 5 | 0 | 1.241e-05 | 3/5 | 9.9 |  |

Values that differ (first 25 per run)

| run | value | committed | rerun | relative difference |
|---|---|---|---|---|
| abalone_lysin | /summary/method_agreement/ng86 vs ml/spearman | 0.9739026494134656 | 0.9739157997202249 | 1.35e-05 |
| abalone_lysin | /summary/method_agreement/ng86 vs ml/median_abs_diff | 0.04174683460080461 | 0.04174983762376652 | 7.193e-05 |
| abalone_lysin | /summary/method_agreement/lwl85 vs ml/spearman | 0.9612791559513411 | 0.9612836451944412 | 4.67e-06 |
| chloroplast | /summary/concatenated/ml_dN | 0.0669230362283294 | 0.06692296529943212 | 1.06e-06 |
| chloroplast | /summary/concatenated/ml_omega | 0.16135782466091586 | 0.16135751283862365 | 1.932e-06 |
| chloroplast | /summary/concatenated/ml_kappa | 2.360823839487486 | 2.3608499774203264 | 1.107e-05 |
| chloroplast | /summary/method_agreement/ng86 vs ml/median_abs_diff | 0.023007904386398617 | 0.023008165358941325 | 1.134e-05 |
| chloroplast | /summary/method_agreement/lwl85 vs ml/median_abs_diff | 0.027877620734689135 | 0.0278772748616323 | 1.241e-05 |

Output tables that are not byte-identical

| run | file | result |
|---|---|---|
| abalone_lysin | dN_matrix.tsv | different (16 of 26 lines identical) |
| abalone_lysin | dS_matrix.tsv | different (5 of 26 lines identical) |
| abalone_lysin | omega_matrix.tsv | different (5 of 26 lines identical) |
| abalone_lysin | pairs.tsv | different (259 of 301 lines identical) |
| chloroplast | categories.tsv | different (8 of 10 lines identical) |
| chloroplast | genes.tsv | different (54 of 80 lines identical) |

Commands executed

| run | command run | stderr (last lines) |
|---|---|---|
| 01-genoqc/examples/arabidopsis_chloroplast | genoqc data/NC_000932.gb -w 1000 -s 500 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20 -o /tmp/bioautoreport_ea46moe2/01-genoqc__examples__arabidopsis_chloroplast |  |
| 01-genoqc/examples/demo_draft | genoqc examples/demo_draft.fasta -w 1000 -s 500 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20 -o /tmp/bioautoreport_5awg8fof/01-genoqc__examples__demo_draft |  |
| 01-genoqc/examples/ecoli_k12_10kb | genoqc data/ecoli_k12_first10kb.fasta -w 500 -s 100 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20 -o /tmp/bioautoreport_9jfe4090/01-genoqc__examples__ecoli_k12_10kb |  |
| 01-genoqc/examples/ypestis_pPCP1 | genoqc data/NC_005816.fna -w 500 -s 250 --max-n-warn 1.0 --max-n-fail 5.0 --min-length 500 --gc-z 3.5 --max-homopolymer 20 -o /tmp/bioautoreport_73x30jb5/01-genoqc__examples__ypestis_pPCP1 |  |
| 02-phylocompare/examples/bootstrap_support | phylocompare consensus data/pythonidae_ml_bootstraps.nwk.gz --reference data/pythonidae_ml.nex --outgroup Candoia_aspera -o /tmp/bioautoreport_84mi9lzr/02-phylocompare__examples__bootstrap_support |  |
| 02-phylocompare/examples/methods_and_genes | phylocompare matrix --first data/pythonidae_ml.nex data/pythonidae_mrbayes_con.nex data/pythonidae_beast_mcc.nex data/gene_trees/12S_nj.nwk data/gene_trees/16S_nj.nwk data/gene_trees/CR_nj.nwk data/gene_trees/CYTB_nj.nwk data/gene_trees/concatenated_nj.nwk -o /tmp/bioautoreport_mpnct85j/02-phylocompare__examples__methods_and_genes |  |
| 02-phylocompare/examples/ml_vs_nj | phylocompare compare data/pythonidae_ml.nex data/gene_trees/concatenated_nj.nwk -o /tmp/bioautoreport_wsqn95_f/02-phylocompare__examples__ml_vs_nj --outgroup Candoia_aspera |  |
| 02-phylocompare/examples/mrbayes_consensus | phylocompare consensus data/mrbayes/run1.t.gz data/mrbayes/run2.t.gz data/mrbayes/run3.t.gz data/mrbayes/run4.t.gz --burnin 0.25 --reference data/pythonidae_ml.nex --outgroup Candoia_aspera -o /tmp/bioautoreport_28jq1n6o/02-phylocompare__examples__mrbayes_consensus |  |
| 02-phylocompare/examples/mrbayes_convergence | phylocompare matrix data/mrbayes/run1.t.gz data/mrbayes/run2.t.gz data/mrbayes/run3.t.gz data/mrbayes/run4.t.gz --burnin 0.25 --thin 2 -o /tmp/bioautoreport_cucc2itw/02-phylocompare__examples__mrbayes_convergence |  |
| 04-evorate/examples/abalone_lysin | evorate align data/lysin/lysin.fasta --name abalone_lysin --window-max-ds 0.2 --threads 4 -o /tmp/bioautoreport_u9nl1zzo/04-evorate__examples__abalone_lysin |  |
| 04-evorate/examples/chloroplast | evorate pairs data/chloroplast/A_thaliana.gb data/chloroplast/N_tabacum.gb --orthologs data/chloroplast/A_thaliana__N_tabacum.orthologs.tsv --name-a A_thaliana --name-b N_tabacum --windows ycf1,matK,rbcL --window 60 --step 10 --threads 4 -o /tmp/bioautoreport_d09xm_fl/04-evorate__examples__chloroplast |  |

## Reproducibility

```json
{
  "command": "bioautoreport rerun .. --exclude 10-bioautoreport --only 01-genoqc --only 02-phylocompare --only 04-evorate --name 'Quick check: GenoQC, PhyloCompare and EvoRate run again' -o examples/rerun_quick",
  "inputs": {
    "roots": [
      ".."
    ]
  },
  "parameters": {
    "only": [
      "01-genoqc",
      "02-phylocompare",
      "04-evorate"
    ],
    "timeout": 900,
    "rtol": 1e-06
  },
  "versions": {
    "bioautoreport": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.5",
    "pandas": "3.1.2",
    "scipy": "1.18.1",
    "biopython": "1.88",
    "matplotlib": "3.11.2",
    "networkx": "3.7"
  },
  "platform": "Linux-6.18.44-fc-v1300-x86_64-with-glibc2.39",
  "date": "2026-12-07 13:42:49"
}
```
