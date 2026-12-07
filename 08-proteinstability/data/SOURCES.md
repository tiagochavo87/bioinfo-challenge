# Data sources

| File | What | Source |
|---|---|---|
| `proteomes/<key>.fasta.gz` | reviewed (Swiss-Prot) proteins of 16 organisms, one FASTA per organism, header `sp\|ACCESSION\|ACCESSION protein name OS=organism OX=taxid` | UniProtKB/Swiss-Prot as distributed in NCBI's `swissprot` BLAST database on AWS Open Data (`s3://ncbi-blast-databases/`, build dated 12 Oct 2026, see `proteomes/RELEASE.txt`), read directly from the database files by `scripts/fetch_data.py --swissprot` (no BLAST+ needed); every sequence attached to the organism's NCBI taxid |
| `organisms.tsv` | key, taxid, name, approximate optimal growth temperature (°C), habitat and protein count of each organism | growth temperatures from the descriptions of each species (e.g. *P. furiosus* 100 °C, Fiala & Stetter 1986; *M. jannaschii* 85 °C, Jones et al. 1983; *A. aeolicus* 85 °C, Deckert et al. 1998; *T. maritima* 80 °C, Huber et al. 1986; *C. psychrerythraea* 34H ~8 °C, Methé et al. 2005); rounded values, treat them as approximate |
| `meltome_tm.tsv.gz` | 15,761 proteins with a measured melting temperature: 10,093 human (cell lines), 2,890 *E. coli*, 1,595 *S. cerevisiae*, 1,183 *B. subtilis*; columns id (Swiss-Prot accession, by identical sequence), organism, tm, flip_set, sequence | Meltome Atlas, thermal proteome profiling across 13 species (Jarzab et al. 2020, *Nat Methods* 17:495), as re-distributed by the FLIP benchmark (`splits/meltome/splits.zip` on GitHub, J-SNACKKB/FLIP): the `human` split, and the sequences of the `mixed` split that are identical to a Swiss-Prot entry of the organism. The authors released the data as free to use with attribution |

`tests/data/expasy_protparam.json` holds the values printed by the ExPASy ProtParam server
(https://web.expasy.org/protparam/) for 47 proteins, read on 2026-12-07.

## Why Swiss-Prot subsets and not complete proteomes

Swiss-Prot holds the reviewed entries only. For human, yeast, *E. coli* and *B. subtilis* that is close to the
whole proteome; for the extremophiles it is a few hundred to ~1,800 mostly well-studied proteins (ribosomal
proteins, tRNA synthetases, metabolic enzymes), which is why the comparison report also compares proteins with
the same name across organisms. For complete reference proteomes (reviewed + unreviewed):

```powershell
python scripts\fetch_data.py --uniprot UP000000625,UP000005640   # E. coli K-12, human -> data\large\
proteinstability profile data\large\UP000000625.fasta.gz -o results\ecoli_full
```

(rest.uniprot.org was not reachable from the machine that built the committed examples.)
