# Data sources

All files are public. The committed files are slices of the official downloads, made by
`scripts/fetch_string.py`, which downloads the originals, checks their SHA-256 and writes the
slices again, so anyone can regenerate and compare them.

## STRING v12.0, *Homo sapiens* (taxid 9606)

Downloaded from <https://stringdb-downloads.org/download/> (STRING licence: CC BY 4.0).

| Official file | Size | SHA-256 |
|---|---:|---|
| `protein.links.v12.0/9606.protein.links.v12.0.txt.gz` | 83,164,437 B | `3e22f32572211aa341d5b4bd08d30c32e693e294603202120936872f87719d4f` |
| `protein.physical.links.v12.0/9606.protein.physical.links.v12.0.txt.gz` | 8,954,065 B | `1ca87209a93cf7685e9c2997fbcfbfc69fedc6a803ccc1df917318a651df0823` |
| `protein.info.v12.0/9606.protein.info.v12.0.txt.gz` | 1,970,090 B | `144de4b0d98c6a7dfde6ddc2591cf88657f27b989eadff4f501450c3ed1f0f1c` |
| `protein.aliases.v12.0/9606.protein.aliases.v12.0.txt.gz` | 19,777,800 B | `b65f730b993ed0c1bd72edf4565d3d425db42861101b29699704810e8f125680` |

Committed slices (same layout as the originals, so the same parser reads both):

| File | What was kept |
|---|---|
| `9606.protein.links.v12.0.min700.txt.gz` | 236,930 pairs with `combined_score` ≥ 700 (high confidence), each pair once (STRING lists A–B and B–A) |
| `9606.protein.physical.links.v12.0.min400.txt.gz` | 210,667 physical pairs with score ≥ 400, each pair once |
| `9606.protein.info.v12.0.names.txt.gz` | protein id, preferred gene name, length (annotation text dropped) for all 19,699 proteins |
| `9606.protein.aliases.v12.0.genes.txt.gz` | 119,501 aliases from six HGNC sources: HGNC id, Entrez id, UniProt, official, previous and alias symbols |

Reference: Szklarczyk D. et al. (2023) *The STRING database in 2023: protein–protein association
networks and functional enrichment analyses for any sequenced genome of interest.* Nucleic Acids Res
51:D638–D646.

## Essential and non-essential human genes

`CEGv2.txt` (684 core essential genes) and `NEGv1.txt` (927 non-essential genes) from the authors'
repository <https://github.com/hart-lab/bagel> (`pipeline-script-example/`), unchanged.

| File | SHA-256 |
|---|---|
| `CEGv2.txt` | `1b1df46f829e2c47dc8a4c164f60f5f1dc67513bafba7d8b9609421e0c75d27e` |
| `NEGv1.txt` | `18a6b37a8f182a1bf501548e6b28fe4fcef02fcd296f873ef500a21eeb433739` |

References: Hart T. et al. (2017) *Evaluation and design of genome-wide CRISPR/SpCas9 knockout screens.*
G3 7:2719–2727 (CEGv2) · Hart T. et al. (2014) *Measuring error rates in genomic perturbation screens:
gold standards for human functional genomics.* Mol Syst Biol 10:733 (NEGv1).

The lists use 2014–2017 gene symbols (`AARS`, `HIST1H2AJ`…); GeneNetwork maps them onto STRING's
current names through the HGNC ids in the file and the STRING alias table.
