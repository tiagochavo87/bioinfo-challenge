# Single environment for every project in the challenge (Python stack + NCBI BLAST+ for 03-orthologfinder).
# Build: docker build -t bioinfo-challenge .
# Usage:   docker run --rm -it -v "$PWD":/workspace bioinfo-challenge
FROM python:3.12-slim

RUN apt-get update \
 && apt-get install -y --no-install-recommends make curl git ncbi-blast+ \
 && rm -rf /var/lib/apt/lists/*

ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 MPLBACKEND=Agg
WORKDIR /workspace

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

# Projects (installed in editable mode: when the folder is mounted with -v, local code is used)
COPY . .
RUN pip install --no-cache-dir --no-deps -e 01-genoqc -e 02-phylocompare -e 03-orthologfinder -e 04-evorate -e 05-variantscope -e 06-genenetwork -e 07-promoterscan -e 08-proteinstability -e 09-biodataforge -e 10-bioautoreport

CMD ["bash"]
