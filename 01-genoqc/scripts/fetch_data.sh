#!/usr/bin/env bash
# Baixa genomas de referência reais do NCBI (E-utilities) para data/.
# Uso: bash scripts/fetch_data.sh
set -euo pipefail
mkdir -p data
EFETCH="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
fetch() {  # $1=acesso $2=rettype(fasta|gbwithparts) $3=arquivo
  [ -s "$3" ] && { echo "ok (cache) $3"; return; }
  curl -fsSL "${EFETCH}?db=nuccore&id=$1&rettype=$2&retmode=text" -o "$3"
  echo "baixado $3"
}
fetch NC_000913.3 fasta data/NC_000913.3_Ecoli_K12_MG1655.fasta   # E. coli K-12 MG1655, 4.64 Mb
fetch NC_001416.1 gb    data/NC_001416.1_lambda.gb                 # fago lambda, 48.5 kb
fetch NC_000932.1 gb    data/NC_000932.gb                          # cloroplasto de A. thaliana, 154 kb
fetch NC_005816.1 fasta data/NC_005816.fna                         # plasmídeo pPCP1 de Y. pestis, 9.6 kb
sha256sum data/* > data/SHA256SUMS
