#!/usr/bin/env bash
# Download real reference genomes from NCBI (E-utilities) into data/.
# Usage: bash scripts/fetch_data.sh
set -euo pipefail
mkdir -p data
EFETCH="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
fetch() {  # $1=accession $2=rettype(fasta|gbwithparts) $3=file
  [ -s "$3" ] && { echo "ok (cache) $3"; return; }
  curl -fsSL "${EFETCH}?db=nuccore&id=$1&rettype=$2&retmode=text" -o "$3"
  echo "downloaded $3"
}
fetch NC_000913.3 fasta data/NC_000913.3_Ecoli_K12_MG1655.fasta   # E. coli K-12 MG1655, 4.64 Mb
fetch NC_001416.1 gb    data/NC_001416.1_lambda.gb                 # phage lambda, 48.5 kb
fetch NC_000932.1 gb    data/NC_000932.gb                          # A. thaliana chloroplast, 154 kb
fetch NC_005816.1 fasta data/NC_005816.fna                         # Y. pestis plasmid pPCP1, 9.6 kb
sha256sum data/* > data/SHA256SUMS
