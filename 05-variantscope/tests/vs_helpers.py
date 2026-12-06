"""Shared helpers for the VariantScope tests: a small hand-made VCF whose statistics are known by hand."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
PHASE3 = DATA / "phase3_chr22_APOL1_40kb.vcf.gz"
NYGC = DATA / "nygc30x_chr22_APOL1_40kb.sites.vcf.gz"
PANEL = DATA / "1000g_phase3.panel"
REF38 = DATA / "GRCh38_chr22_APOL1_40kb.fa"

HEADER = """##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=LowQual,Description="Low quality, with a comma, inside quotes">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##contig=<ID=chr1,length=1000>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3	S4
"""
# S1, S2 in group A; S3, S4 in group B
RECORDS = [
    "chr1	10	rs1	A	G	50	PASS	.	GT	0|1	1|1	0|0	0|0",        # SNV ts, AC 3 (A only)
    "chr1	20	.	C	A	60	PASS	.	GT	0|0	0|0	0|1	1|1",        # SNV tv, AC 3 (B only)
    "chr1	30	.	G	T,C	70	PASS	.	GT	0/1	0/2	1/2	./.",        # multiallelic: T tv, C tv
    "chr1	40	.	AT	A	80	PASS	.	GT:DP	0/1:10	0/0:12	0/0:9	0/0:11",  # DEL -1
    "chr1	50	.	C	CGG	5	LowQual	.	GT	0|0	0|1	0|0	0|0",      # INS +2, low QUAL
    "chr1	60	.	AC	GT	90	PASS	.	GT	0|0	0|0	0|0	0|0",        # MNP, nobody carries it
    "chr1	70	.	T	<DEL>	99	PASS	.	GT	0|1	0|0	0|0	0|0",       # SV
    "chr1	80	.	C	T	99	PASS	.	GT	1	0	.	1",                # haploid calls
]
PANEL_TEXT = "sample\tpop\tsuper_pop\nS1\tPA\tA\nS2\tPA\tA\nS3\tPB\tB\nS4\tPB\tB\n"


def write_vcf(tmp_path, records=None, name="toy.vcf"):
    p = Path(tmp_path) / name
    p.write_text(HEADER + "\n".join(RECORDS if records is None else records) + "\n", encoding="utf-8")
    return p


def write_panel(tmp_path):
    p = Path(tmp_path) / "toy.panel"
    p.write_text(PANEL_TEXT, encoding="utf-8")
    return p
