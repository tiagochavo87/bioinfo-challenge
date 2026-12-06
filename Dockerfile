# Ambiente único para todos os projetos do desafio.
# Build: docker build -t bioinfo-challenge .
# Uso:   docker run --rm -it -v "$PWD":/workspace bioinfo-challenge
FROM python:3.12-slim

RUN apt-get update \
 && apt-get install -y --no-install-recommends make curl git \
 && rm -rf /var/lib/apt/lists/*

ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 MPLBACKEND=Agg
WORKDIR /workspace

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

# Projetos (instalados em modo editável: ao montar a pasta com -v, o código local é usado)
COPY . .
RUN pip install --no-cache-dir --no-deps -e 01-genoqc

CMD ["bash"]
