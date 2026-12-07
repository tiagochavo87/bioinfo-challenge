"""Download the public data used by BioDataForge (pure Python, works on Windows).

    python scripts/fetch_data.py               # data/large/: the three other yeast assemblies (~37 MB)
    python scripts/fetch_data.py --small       # rebuild the committed files in data/ from their sources
    python scripts/fetch_data.py --validation  # data/large/: chr22 of GRCh37 and GRCh38 (~100 MB) and, if
                                               # bcftools is installed, 10 Mb of 1000 Genomes chr22 sites

Sources (all public, no login): Illumina iGenomes on AWS Open Data (s3://ngi-igenomes), the Broad Institute
reference bucket (s3://broad-references), the 1000 Genomes AWS mirror, and Biopython's test files on GitHub.
Only the bytes of the requested regions are transferred from the big genome FASTA files (HTTP range requests on
the .fai offsets).
"""
from __future__ import annotations

import argparse
import gzip
import shutil
import subprocess
from contextlib import contextmanager
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
DATA = HERE / "data"
LARGE = DATA / "large"

IG = "https://ngi-igenomes.s3.amazonaws.com/igenomes"
YEAST = {
    "Ensembl_R64-1-1": f"{IG}/Saccharomyces_cerevisiae/Ensembl/R64-1-1",
    "UCSC_sacCer3": f"{IG}/Saccharomyces_cerevisiae/UCSC/sacCer3",
    "iGenomes_NCBI_build3.1": f"{IG}/Saccharomyces_cerevisiae/NCBI/build3.1",
    "Ensembl_EF2": f"{IG}/Saccharomyces_cerevisiae/Ensembl/EF2",
}
B37 = "https://broad-references.s3.amazonaws.com/hg19/v0/Homo_sapiens_assembly19.fasta"
G38 = ("https://1000genomes.s3.amazonaws.com/technical/reference/GRCh38_reference_genome/"
       "GRCh38_full_analysis_set_plus_decoy_hla.fa")
HG19 = f"{IG}/Homo_sapiens/UCSC/hg19/Sequence/WholeGenomeFasta/genome.fa"
HG38 = f"{IG}/Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta/genome.fa"
NCBI38 = f"{IG}/Homo_sapiens/NCBI/GRCh38/Sequence/WholeGenomeFasta/genome.fa"
PHASE3 = ("https://1000genomes.s3.amazonaws.com/release/20130502/"
          "ALL.chr22.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz")
NYGC = ("https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/"
        "20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.recalibrated_variants.annotated.vcf.gz")
BIOPYTHON = "https://raw.githubusercontent.com/biopython/biopython/master/Tests/GenBank"


def get(url: str, dest: Path | None = None, byte_range: tuple[int, int] | None = None) -> bytes | None:
    req = urllib.request.Request(url, headers={"User-Agent": "biodataforge-fetch"})
    if byte_range:
        req.add_header("Range", f"bytes={byte_range[0]}-{byte_range[1]}")
    with urllib.request.urlopen(req, timeout=120) as r:
        if dest is None:
            return r.read()
        dest.parent.mkdir(parents=True, exist_ok=True)
        with open(dest, "wb") as fh:
            shutil.copyfileobj(r, fh, 1 << 20)
    return None


def fai(url: str) -> dict:
    text = get(url + ".fai").decode("utf-8")
    out = {}
    for line in text.splitlines():
        f = line.split("\t")
        out[f[0]] = tuple(int(x) for x in f[1:5])
    return out


def region(url: str, index: dict, name: str, start: int, end: int) -> str:
    """Bases start..end (1-based, inclusive) of one sequence of a remote indexed FASTA."""
    length, offset, lbases, lwidth = index[name]
    end = min(end, length)
    a = offset + (start - 1) // lbases * lwidth + (start - 1) % lbases
    b = offset + (end - 1) // lbases * lwidth + (end - 1) % lbases
    seq = get(url, byte_range=(a, b)).decode("ascii").replace("\n", "").replace("\r", "")
    assert len(seq) == end - start + 1, (name, start, end, len(seq))
    return seq


def write_fasta(path: Path, records: list[tuple[str, str]], gz: bool = False):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = "".join(f">{h}\n" + "".join(s[i:i + 60] + "\n" for i in range(0, len(s), 60)) for h, s in records)
    if gz:
        with gz_writer(path) as fh:
            fh.write(text.encode("ascii"))
    else:
        path.write_bytes(text.encode("ascii"))
    print(f"  {path.relative_to(HERE)}")


@contextmanager
def gz_writer(dest: Path):
    """Reproducible gzip: no file name, no time stamp in the header."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(dest, "wb") as raw, gzip.GzipFile(filename="", mode="wb", compresslevel=9, mtime=0,
                                                fileobj=raw) as gz:
        yield gz


def gzip_copy(src: Path, dest: Path):
    with open(src, "rb") as a, gz_writer(dest) as b:
        shutil.copyfileobj(a, b)
    print(f"  {dest.relative_to(HERE)}")


def gzip_filter(src: Path, dest: Path, keep, opener=open):
    with opener(src, "rt", encoding="utf-8") as fh, gz_writer(dest) as out:
        for line in fh:
            if keep(line.split("\t")):
                out.write(line.encode("utf-8"))
    print(f"  {dest.relative_to(HERE)}")


def yeast_large():
    for lab in ("UCSC_sacCer3", "iGenomes_NCBI_build3.1", "Ensembl_EF2"):
        dest = LARGE / f"{lab}.fa"
        if not dest.exists():
            get(f"{YEAST[lab]}/Sequence/WholeGenomeFasta/genome.fa", dest)
        print(f"  {dest.relative_to(HERE)}")


def small():
    tmp = LARGE / "tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    print("yeast (iGenomes: Ensembl R64-1-1 genome and genes, Ensembl EF2 genes)")
    get(f"{YEAST['Ensembl_R64-1-1']}/Sequence/WholeGenomeFasta/genome.fa", tmp / "r64.fa")
    gzip_copy(tmp / "r64.fa", DATA / "yeast" / "Ensembl_R64-1-1.fa.gz")
    get(f"{YEAST['Ensembl_R64-1-1']}/Annotation/Genes/genes.gtf", tmp / "r64.gtf")
    gzip_copy(tmp / "r64.gtf", DATA / "yeast" / "Ensembl_R64-1-1.genes.gtf.gz")
    get(f"{YEAST['Ensembl_EF2']}/Annotation/Genes/genes.gtf", tmp / "ef2.gtf")
    gzip_copy(tmp / "ef2.gtf", DATA / "yeast" / "Ensembl_EF2.genes.gtf.gz")
    print("human mitochondrial genome from five references")
    for url, name, out in [(B37, "MT", "Broad_b37_MT.fa"), (HG19, "chrM", "UCSC_hg19_chrM.fa"),
                           (HG38, "chrM", "UCSC_hg38_chrM.fa"), (G38, "chrM", "1000G_GRCh38_chrM.fa"),
                           (NCBI38, "chrM", "iGenomes_NCBI_GRCh38_chrM.fa")]:
        idx = fai(url)
        write_fasta(DATA / "human_mt" / out, [(name, region(url, idx, name, 1, idx[name][0]))])
    print("human chr22: the APOL1 windows of both builds, in both builds' coordinates")
    w37, w38 = (36640000, 36680000), (36239999, 36280001)
    i37, i38 = fai(B37), fai(G38)
    write_fasta(DATA / "human_chr22" / "GRCh37_22_two_windows.fa",
                [(f"22:{a}-{b}", region(B37, i37, "22", a, b)) for a, b in (w37, w38)])
    write_fasta(DATA / "human_chr22" / "GRCh38_chr22_two_windows.fa",
                [(f"chr22:{a}-{b}", region(G38, i38, "chr22", a, b)) for a, b in (w37, w38)])
    print("gene slices (UCSC hg38 refGene GTF, Ensembl 75 GRCh37 refFlat; iGenomes)")
    get(f"{IG}/Homo_sapiens/UCSC/hg38/Annotation/Genes/genes.gtf", tmp / "hg38.gtf")
    gzip_filter(tmp / "hg38.gtf", DATA / "human_chr22" / "UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz",
                lambda f: f[0] == "chr22" and int(f[3]) <= 37700000 and int(f[4]) >= 35500000)
    get(f"{IG}/Homo_sapiens/Ensembl/GRCh37/Annotation/Genes/refFlat.txt.gz", tmp / "ens37.txt.gz")
    gzip_filter(tmp / "ens37.txt.gz", DATA / "human_chr22" / "Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz",
                lambda f: f[2] == "22" and int(f[4]) <= 38100000 and int(f[5]) >= 35900000, opener=gzip.open)
    print("GenBank (Biopython test files: NCBI RefSeq records)")
    for f in ("NC_000932.gb", "NC_000932.faa", "NC_005816.gb", "NC_005816.faa"):
        get(f"{BIOPYTHON}/{f}", DATA / "genbank" / f)
    print("The two VCF slices and the 1000 Genomes panel are those of 05-variantscope "
          "(python ../05-variantscope/scripts/fetch_1000g.py --small)")
    shutil.rmtree(tmp)


def validation():
    for url, name, out in [(B37, "22", "GRCh37_22.fa"), (G38, "chr22", "GRCh38_chr22.fa")]:
        dest = LARGE / out
        if not dest.exists():
            idx = fai(url)
            print(f"  {name} ({idx[name][0]:,} bp) ...")
            write_fasta(dest, [(name, region(url, idx, name, 1, idx[name][0]))])
    if shutil.which("bcftools") is None:
        print("bcftools not found: skipping the 10 Mb VCF slices (Linux/WSL: apt install bcftools)")
        return
    jobs = [(PHASE3, "22:30000000-40000000", "phase3_chr22_30-40Mb.sites.vcf.gz", None),
            (NYGC, "chr22:30000000-40000000", "nygc30x_chr22_30-40Mb.sites.vcf.gz",
             "^INFO/AC,INFO/AF,INFO/AN,INFO/VariantType")]
    for url, reg, out, keep in jobs:
        dest = LARGE / out
        if dest.exists():
            continue
        print(f"  {out} ...")
        cmd = ["bcftools", "view", "-G", "-r", reg, url, "-Oz", "-o", str(dest)]
        if keep:
            p1 = subprocess.Popen(["bcftools", "view", "-G", "-r", reg, url, "-Ou"], stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, cwd=LARGE)
            subprocess.run(["bcftools", "annotate", "-x", keep, "-Oz", "-o", str(dest)], stdin=p1.stdout,
                           check=True, stderr=subprocess.DEVNULL)
            p1.wait()
        else:
            subprocess.run(cmd, check=True, stderr=subprocess.DEVNULL, cwd=LARGE)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--small", action="store_true", help="rebuild the committed files in data/")
    ap.add_argument("--validation", action="store_true", help="chr22 references and VCF slices for validate.py")
    a = ap.parse_args()
    LARGE.mkdir(parents=True, exist_ok=True)
    if a.small:
        small()
    print("yeast assemblies for the contigs example")
    yeast_large()
    if a.validation:
        print("validation data")
        validation()
    return 0


if __name__ == "__main__":
    sys.exit(main())
