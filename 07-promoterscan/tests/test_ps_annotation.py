import pandas as pd

from promoterscan.annotation import extract_promoters, one_tss_per_gene, read_tss, revcomp
from ps_helpers import write

GENOME = ">chrT\n" + "AAAAACCCCCGGGGGTTTTT" * 5 + "\n"          # 100 bp


def test_refgene_with_bin(tmp_path):
    p = write(tmp_path, "r.txt",
              "1\tNM_2\tchrT\t+\t40\t90\t45\t80\t1\t40,\t90,\t0\tGENEA\tcmpl\tcmpl\t0,\n"
              "1\tNM_1\tchrT\t-\t10\t60\t15\t55\t1\t10,\t60,\t0\tGENEB\tcmpl\tcmpl\t0,\n"
              "1\tNR_5\tchrT\t+\t20\t30\t30\t30\t1\t20,\t30,\t0\tLNC\tnone\tnone\t-1,\n")
    t = read_tss(p)
    assert t.set_index("gene").tss.to_dict() == {"GENEA": 40, "GENEB": 59, "LNC": 20}
    assert t.set_index("gene").coding.to_dict() == {"GENEA": True, "GENEB": True, "LNC": False}


def test_gtf_and_bed(tmp_path):
    gtf = write(tmp_path, "a.gtf", 'chrT\tsrc\ttranscript\t11\t60\t.\t-\t.\tgene_id "g1"; transcript_id "t1"; '
                                   'gene_name "G1"; transcript_type "protein_coding";\n')
    t = read_tss(gtf)
    assert t.tss.tolist() == [59] and t.gene.tolist() == ["G1"] and t.coding.all()
    bed = write(tmp_path, "a.bed", "chrT\t10\t60\tG2\t0\t+\n")
    assert read_tss(bed).tss.tolist() == [10]


def test_one_tss_per_gene_takes_lowest_accession():
    df = pd.DataFrame({"gene": ["A", "A", "B"], "transcript": ["NM_10", "NM_9", "NM_3"], "chrom": "chr1",
                       "strand": "+", "tss": [100, 200, 300], "tx_start": 0, "tx_end": 1, "coding": True})
    out = one_tss_per_gene(df)
    assert out.set_index("gene").transcript.to_dict() == {"A": "NM_9", "B": "NM_3"}


def test_extract_both_strands(tmp_path):
    g = write(tmp_path, "g.fa", GENOME)
    seq = GENOME.split("\n")[1]
    tss = pd.DataFrame({"gene": ["P", "M"], "transcript": ["t1", "t2"], "chrom": "chrT", "strand": ["+", "-"],
                        "tss": [30, 59], "tx_start": 0, "tx_end": 0, "coding": True})
    recs = extract_promoters(tss, g, upstream=10, downstream=5, log=lambda s: None)
    assert recs[0].seq == seq[20:35] and recs[0].seq[10] == seq[30]
    assert recs[1].seq == revcomp(seq[55:70])
    assert recs[1].seq[10] == revcomp(seq[59])          # TSS base sits at index `upstream`
    assert "tss=10" in recs[0].description


def test_extract_skips_promoters_off_the_end(tmp_path):
    g = write(tmp_path, "g.fa", GENOME)
    tss = pd.DataFrame({"gene": ["E"], "transcript": ["t"], "chrom": "chrT", "strand": "+", "tss": [3],
                        "tx_start": 0, "tx_end": 0, "coding": True})
    assert extract_promoters(tss, g, 10, 5, log=lambda s: None) == []
