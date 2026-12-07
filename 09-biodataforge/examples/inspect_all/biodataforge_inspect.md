# Every committed file, checked

BioDataForge inspect · format sniffed from content, never from the extension

| files | errors | warnings |
|---|---|---|
| **9** | **0** | **3** |

## Files

| file | format | size_bytes | errors | warnings | records | contigs |
|---|---|---|---|---|---|---|
| Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz | genepred | 12472 | 0 | 0 | 344 | 1 |
| GRCh37_22_two_windows.fa | fasta | 81382 | 0 | 0 | 2 | 1 |
| GRCh38_chr22_two_windows.fa | fasta | 81388 | 0 | 0 | 2 | 1 |
| UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz | gtf | 10145 | 0 | 0 | 1317 | 1 |
| nygc30x_chr22_APOL1_40kb.sites.vcf.gz | vcf | 75182 | 0 | 0 | 2051 | 1 |
| phase3_chr22_APOL1_40kb.vcf.gz | vcf | 274352 | 0 | 0 | 1421 | 1 |
| Ensembl_R64-1-1.genes.gtf.gz | gtf | 590965 | 0 | 1 | 34945 | 17 |
| NC_000932.gb | genbank | 305622 | 0 | 0 | 1 | 1 |
| 1000g_phase3.panel | table | 55156 | 0 | 2 | 2504 | – |

## Do the contig names fit the reference?

Every contig named in each file looked up in each FASTA: by exact name, through an alias table (two names, one sequence) or only by a name guess such as adding 'chr'. A name guess is not evidence that the sequences agree.

| file | fasta | contigs_used | records | by_exact | by_alias | by_name_key | by_missing | unresolved | verdict |
|---|---|---|---|---|---|---|---|---|---|
| Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz | GRCh37 | 1 | 344 | 344 | 0 | 0 | 0 |  | works as is |
| GRCh38_chr22_two_windows.fa | GRCh37 | 1 | 2 | 0 | 0 | 2 | 0 | chr22 | names match only by guess (chr prefix / MT): prove it with `contigs` |
| UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz | GRCh37 | 1 | 1317 | 0 | 0 | 1317 | 0 | chr22 | names match only by guess (chr prefix / MT): prove it with `contigs` |
| nygc30x_chr22_APOL1_40kb.sites.vcf.gz | GRCh37 | 1 | 2051 | 0 | 0 | 2051 | 0 | chr22 | names match only by guess (chr prefix / MT): prove it with `contigs` |
| phase3_chr22_APOL1_40kb.vcf.gz | GRCh37 | 1 | 1421 | 1421 | 0 | 0 | 0 |  | works as is |
| Ensembl_R64-1-1.genes.gtf.gz | GRCh37 | 17 | 34945 | 0 | 0 | 0 | 34945 | I, II, III, IV, IX, MT | contigs missing |
| NC_000932.gb | GRCh37 | 1 | 288 | 0 | 0 | 0 | 288 | NC_000932.1 | contigs missing |
| Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz | GRCh38 | 1 | 344 | 0 | 0 | 344 | 0 | 22 | names match only by guess (chr prefix / MT): prove it with `contigs` |
| GRCh37_22_two_windows.fa | GRCh38 | 1 | 2 | 0 | 0 | 2 | 0 | 22 | names match only by guess (chr prefix / MT): prove it with `contigs` |
| UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz | GRCh38 | 1 | 1317 | 1317 | 0 | 0 | 0 |  | works as is |
| nygc30x_chr22_APOL1_40kb.sites.vcf.gz | GRCh38 | 1 | 2051 | 2051 | 0 | 0 | 0 |  | works as is |
| phase3_chr22_APOL1_40kb.vcf.gz | GRCh38 | 1 | 1421 | 0 | 0 | 1421 | 0 | 22 | names match only by guess (chr prefix / MT): prove it with `contigs` |
| Ensembl_R64-1-1.genes.gtf.gz | GRCh38 | 17 | 34945 | 0 | 0 | 0 | 34945 | I, II, III, IV, IX, MT | contigs missing |
| NC_000932.gb | GRCh38 | 1 | 288 | 0 | 0 | 0 | 288 | NC_000932.1 | contigs missing |

## Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz · genepred

| field | value |
|---|---|
| file | Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz |
| format | genepred |
| size_bytes | 12472 |
| features | 344 |
| feature_types | transcript 344 |
| transcripts | 344 |
| coding_transcripts | 213 |
| genes | 77 |
| contigs | 1 |
| errors | 0 |
| warnings | 0 |

| severity | code | message | count | example |
|---|---|---|---|---|
| info | genepred_zero_based | genePred starts are 0-based; converted to 1-based | 344 |  |

## GRCh37_22_two_windows.fa · fasta

| field | value |
|---|---|
| file | GRCh37_22_two_windows.fa |
| format | fasta |
| size_bytes | 81382 |
| kind | nucleotide |
| sequences | 2 |
| total_length | 80004 |
| min_length | 40001 |
| max_length | 40003 |
| N50 | 40003 |
| gc_percent | 43.53 |
| n_count | 0 |
| lowercase_percent | 0 |
| indexable_by_samtools | True |
| errors | 0 |
| warnings | 0 |

No issues found.

## GRCh38_chr22_two_windows.fa · fasta

| field | value |
|---|---|
| file | GRCh38_chr22_two_windows.fa |
| format | fasta |
| size_bytes | 81388 |
| kind | nucleotide |
| sequences | 2 |
| total_length | 80004 |
| min_length | 40001 |
| max_length | 40003 |
| N50 | 40003 |
| gc_percent | 47.02 |
| n_count | 0 |
| lowercase_percent | 0 |
| indexable_by_samtools | True |
| errors | 0 |
| warnings | 0 |

No issues found.

## UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz · gtf

| field | value |
|---|---|
| file | UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz |
| format | gtf |
| size_bytes | 10145 |
| features | 1317 |
| feature_types | exon 629, CDS 542, start_codon 73, stop_codon 73 |
| transcripts | 82 |
| coding_transcripts | 73 |
| genes | 44 |
| contigs | 1 |
| errors | 0 |
| warnings | 0 |

| severity | code | message | count | example |
|---|---|---|---|---|
| info | gtf_stop | GTF CDS lines exclude the stop codon; stop_codon features were joined to the CDS | 73 |  |

## nygc30x_chr22_APOL1_40kb.sites.vcf.gz · vcf

| field | value |
|---|---|
| file | nygc30x_chr22_APOL1_40kb.sites.vcf.gz |
| format | vcf |
| size_bytes | 75182 |
| records | 2051 |
| samples | 0 |
| contigs | 1 |
| alleles | SNV 1,815, deletion 127, insertion 109 |
| fileformat | VCFv4.2 |
| errors | 0 |
| warnings | 0 |

No issues found.

## phase3_chr22_APOL1_40kb.vcf.gz · vcf

| field | value |
|---|---|
| file | phase3_chr22_APOL1_40kb.vcf.gz |
| format | vcf |
| size_bytes | 274352 |
| records | 1421 |
| samples | 2504 |
| contigs | 1 |
| alleles | SNV 1,386, deletion 30, insertion 12, complex 3 |
| fileformat | VCFv4.1 |
| errors | 0 |
| warnings | 0 |

| severity | code | message | count | example |
|---|---|---|---|---|
| info | multiallelic | multi-allelic records (split with --split) | 8 | 22:36646195 |

## Ensembl_R64-1-1.genes.gtf.gz · gtf

| field | value |
|---|---|
| file | Ensembl_R64-1-1.genes.gtf.gz |
| format | gtf |
| size_bytes | 590965 |
| features | 34945 |
| feature_types | exon 7553, transcript 7126, CDS 7050, start_codon 6700, stop_codon 6516 |
| transcripts | 7126 |
| coding_transcripts | 6692 |
| genes | 7126 |
| contigs | 17 |
| errors | 0 |
| warnings | 1 |

| severity | code | message | count | example |
|---|---|---|---|---|
| warning | phase | coding transcripts whose CDS phases disagree with the segment lengths | 183 | YAL003W |
| info | gtf_stop | GTF CDS lines exclude the stop codon; stop_codon features were joined to the CDS | 6516 |  |
| info | gtf_no_stop_feature | coding transcripts with no stop_codon feature (incomplete 3' end, or the stop codon was left out) | 176 |  |

## NC_000932.gb · genbank

| field | value |
|---|---|
| file | NC_000932.gb |
| format | genbank |
| size_bytes | 305622 |
| features | 288 |
| feature_types | gene 131, CDS 104, tRNA 45, rRNA 7, source 1 |
| transcripts | 129 |
| coding_transcripts | 85 |
| genes | 129 |
| contigs | 1 |
| sequences | 1 |
| total_length | 154478 |
| errors | 0 |
| warnings | 0 |

| severity | code | message | count | example |
|---|---|---|---|---|
| info | trans_spliced | trans-spliced transcripts (pieces on both strands) | 2 | NP_051037.1 |

## 1000g_phase3.panel · table

| field | value |
|---|---|
| file | 1000g_phase3.panel |
| format | table |
| size_bytes | 55156 |
| rows | 2504 |
| columns | 6 |
| delimiter | tab |
| errors | 0 |
| warnings | 2 |

| severity | code | message | count | example |
|---|---|---|---|---|
| warning | ragged | rows with fewer cells than the widest row (padded) | 2504 |  |
| warning | empty_columns | columns with no values (dropped) | 2 | '' |

## Reproducibility

```json
{
  "command": "biodataforge inspect data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz data/human_chr22/GRCh37_22_two_windows.fa data/human_chr22/GRCh38_chr22_two_windows.fa data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz data/yeast/Ensembl_R64-1-1.genes.gtf.gz data/genbank/NC_000932.gb data/tables/1000g_phase3.panel --fasta GRCh37=data/human_chr22/GRCh37_22_two_windows.fa --fasta GRCh38=data/human_chr22/GRCh38_chr22_two_windows.fa --name Every committed file, checked -o examples/inspect_all",
  "inputs": {
    "files[0]": {
      "path": "data/human_chr22/Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz",
      "sha256": "2cf5ad26e04f1ec06628a05410804032fe6cfb6c50c31e5c66a2a7945d53a29e"
    },
    "files[1]": {
      "path": "data/human_chr22/GRCh37_22_two_windows.fa",
      "sha256": "d522f716bd4598e478d17d425e04a751af43b9e6971f8bb7076a00d413ef4adc"
    },
    "files[2]": {
      "path": "data/human_chr22/GRCh38_chr22_two_windows.fa",
      "sha256": "20c6bd8523500e8df6de27bf6c9d54b1e17a5346f9a77e1a41f1d6fc3db56259"
    },
    "files[3]": {
      "path": "data/human_chr22/UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz",
      "sha256": "67b29b099ce895440235b1f6d9a85b2ee82218eb4c17bf045de0292fb3b1cc91"
    },
    "files[4]": {
      "path": "data/human_chr22/nygc30x_chr22_APOL1_40kb.sites.vcf.gz",
      "sha256": "c7eb43d2fd45ea0385abf4f181810de8a03b2b369b69a9de810cb9cc00ee1980"
    },
    "files[5]": {
      "path": "data/human_chr22/phase3_chr22_APOL1_40kb.vcf.gz",
      "sha256": "633913bf270cb7d17119b7526cc69fcba47c7cafbf6df6bcaa701ae7f8072a7a"
    },
    "files[6]": {
      "path": "data/yeast/Ensembl_R64-1-1.genes.gtf.gz",
      "sha256": "3312f90aaf449a7be5ba16a1baa6f8c1f55471348c94d994c0d7a4b3fb407f99"
    },
    "files[7]": {
      "path": "data/genbank/NC_000932.gb",
      "sha256": "a8b5d8239001f56a5b8b3ff047b10338b839329cf594aad36bfa4755a0dfb480"
    },
    "files[8]": {
      "path": "data/tables/1000g_phase3.panel",
      "sha256": "b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858"
    },
    "fasta[0]": {
      "path": "data/human_chr22/GRCh37_22_two_windows.fa",
      "sha256": "d522f716bd4598e478d17d425e04a751af43b9e6971f8bb7076a00d413ef4adc"
    },
    "fasta[1]": {
      "path": "data/human_chr22/GRCh38_chr22_two_windows.fa",
      "sha256": "20c6bd8523500e8df6de27bf6c9d54b1e17a5346f9a77e1a41f1d6fc3db56259"
    }
  },
  "parameters": {},
  "versions": {
    "biodataforge": "0.1.0",
    "python": "3.13.18",
    "numpy": "2.5.5",
    "pandas": "3.1.2",
    "biopython": "1.88",
    "matplotlib": "3.11.2"
  },
  "date": "2026-12-07 12:00:45"
}
```
