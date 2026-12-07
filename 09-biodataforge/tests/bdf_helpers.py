"""Shared inputs for the tests."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
YEAST = DATA / "yeast"
CHR22 = DATA / "human_chr22"
MT = DATA / "human_mt"
GENBANK = DATA / "genbank"

# toy genome: a plus-strand gene with two exons (CDS ATG AAA G|CT GCC TAA = M K A A) and a one-exon minus-strand
# gene (CDS ATG TTT CCC TGA = M F P).
#   pre 1-2 | exon 3-9 | intron 10-23 | exon 24-31 | spacer 32-36 | minus gene 37-48 | 49-50
EX1, INTRON, EX2 = "ATGAAAG", "GTAAGTTTTTTCAG", "CTGCCTAA"
MINUS_CDS = "ATGTTTCCCTGA"
_RC = MINUS_CDS[::-1].translate(str.maketrans("ACGT", "TGCA"))
TOY = "CC" + EX1 + INTRON + EX2 + "TTTTT" + _RC + "GG"
G1_PROTEIN, G2_PROTEIN = "MKAA", "MFP"

TOY_GTF = "".join("\t".join(x) + "\n" for x in [
    ["toy", "t", "exon", "3", "9", ".", "+", ".", 'gene_id "g1"; transcript_id "t1"; gene_name "ONE";'],
    ["toy", "t", "CDS", "3", "9", ".", "+", "0", 'gene_id "g1"; transcript_id "t1"; gene_name "ONE";'],
    ["toy", "t", "exon", "24", "31", ".", "+", ".", 'gene_id "g1"; transcript_id "t1"; gene_name "ONE";'],
    ["toy", "t", "CDS", "24", "28", ".", "+", "2", 'gene_id "g1"; transcript_id "t1"; gene_name "ONE";'],
    ["toy", "t", "stop_codon", "29", "31", ".", "+", "0", 'gene_id "g1"; transcript_id "t1"; gene_name "ONE";'],
    ["toy", "t", "exon", "37", "48", ".", "-", ".", 'gene_id "g2"; transcript_id "t2";'],
    ["toy", "t", "CDS", "40", "48", ".", "-", "0", 'gene_id "g2"; transcript_id "t2";'],
    ["toy", "t", "stop_codon", "37", "39", ".", "-", "0", 'gene_id "g2"; transcript_id "t2";'],
])


def write(tmp: Path, name: str, text: str) -> Path:
    p = tmp / name
    p.write_text(text, encoding="utf-8", newline="\n")   # LF on every platform
    return p


def fasta(tmp: Path, name: str, recs: dict) -> Path:
    return write(tmp, name, "".join(f">{k}\n{v}\n" for k, v in recs.items()))
