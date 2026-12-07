# 1000 Genomes phase 3 sample panel

BioDataForge tidy · NA spellings, whitespace, empty and duplicated columns, numbers, categories, dates that used to be gene symbols

| rows | columns | errors | warnings | gene symbols turned into dates |
|---|---|---|---|---|
| **2,504** | **6 → 4** | **0** | **2** | **0** |

Sample sheets and supplementary tables break pipelines in small ways: a trailing tab that creates an empty column, `NA`, `n/a` and `-` meaning the same thing, numbers with decimal commas, `Male` and `male` as two categories, and gene symbols such as SEPT2 or MARCH1 converted to dates. This report lists what was found and what was changed; the tidy table is written as UTF-8 TSV.

## Key findings

- ⚠️ rows with fewer cells than the widest row (padded): **2,504**.
- ⚠️ columns with no values (dropped): **2**.
- ℹ️ Columns 6 → 4. Read with pandas as is, the file would have carried `Unnamed: 4`, `Unnamed: 5` or similar placeholder columns.

## Issues

| severity | code | message | count | example |
|---|---|---|---|---|
| warning | ragged | rows with fewer cells than the widest row (padded) | 2504 |  |
| warning | empty_columns | columns with no values (dropped) | 2 | '' |

## Columns

![columns](plots/columns.png)

*Each column of the original file. Grey with a red outline: dropped (no values).*

| column | original | filled | empty | distinct | kind | action |
|---|---|---|---|---|---|---|
| sample | sample | 2504 | 0 | 2504 | text |  |
| pop | pop | 2504 | 0 | 26 | category |  |
| super_pop | super_pop | 2504 | 0 | 5 | category |  |
| gender | gender | 2504 | 0 | 2 | category |  |

![categories](plots/categories.png)

*Category columns after unifying case and whitespace.*

## First rows after tidying

| sample | pop | super_pop | gender |
|---|---|---|---|
| HG00096 | GBR | EUR | male |
| HG00097 | GBR | EUR | female |
| HG00099 | GBR | EUR | female |
| HG00100 | GBR | EUR | female |
| HG00101 | GBR | EUR | male |
| HG00102 | GBR | EUR | female |
| HG00103 | GBR | EUR | male |
| HG00105 | GBR | EUR | male |
| HG00106 | GBR | EUR | female |
| HG00107 | GBR | EUR | male |
| HG00108 | GBR | EUR | male |
| HG00109 | GBR | EUR | male |
| HG00110 | GBR | EUR | female |
| HG00111 | GBR | EUR | female |
| HG00112 | GBR | EUR | male |

## Reproducibility

```json
{
  "command": "biodataforge tidy data/tables/1000g_phase3.panel --name 1000 Genomes phase 3 sample panel -o examples/1000g_panel",
  "inputs": {
    "table": {
      "path": "data/tables/1000g_phase3.panel",
      "sha256": "b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858"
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
  "date": "2026-12-07 13:03:31"
}
```
