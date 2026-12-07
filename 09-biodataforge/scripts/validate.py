"""Cross-checks BioDataForge against the reference tools and against NCBI's own records.

Needs (Linux/macOS/WSL): samtools, bcftools, gffread and bedtools on PATH, and
`python scripts/fetch_data.py --validation`. Writes docs/validation.md and docs/validation.json.
Run from 09-biodataforge/.
"""
from __future__ import annotations

import gzip
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "src"))

from biodataforge import features as F  # noqa: E402
from biodataforge import translate as TR  # noqa: E402
from biodataforge import variants as V  # noqa: E402
from biodataforge.contigs import Resolver  # noqa: E402
from biodataforge.regions import GeneIndex  # noqa: E402
from biodataforge.seqs import Genome, fai_text, read_fasta, scan_fasta  # noqa: E402

DATA, LARGE = HERE / "data", HERE / "data" / "large"
TMP = Path(tempfile.mkdtemp(prefix="bdf_validate_"))
RESULTS: dict = {}


def run(cmd: list[str], **kw) -> str:
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw).stdout


def plain(path: Path) -> Path:
    if path.suffix != ".gz":
        return path
    out = TMP / path.stem
    with gzip.open(path, "rb") as a, open(out, "wb") as b:
        shutil.copyfileobj(a, b)
    return out


def tool_version(cmd):
    try:  # samtools --version prints a non-UTF-8 byte further down
        out = subprocess.run(cmd, check=True, capture_output=True).stdout
        return out.decode("utf-8", "replace").splitlines()[0]
    except Exception:  # noqa: BLE001
        return "?"


# ------------------------------------------------------------------------------------- 1. digests and .fai

def check_fasta():
    files = [DATA / "yeast" / "Ensembl_R64-1-1.fa.gz", LARGE / "UCSC_sacCer3.fa", LARGE / "iGenomes_NCBI_build3.1.fa",
             LARGE / "Ensembl_EF2.fa", LARGE / "GRCh37_22.fa", LARGE / "GRCh38_chr22.fa",
             *sorted((DATA / "human_mt").glob("*.fa"))]
    rows = []
    for f in files:
        if not f.exists():
            continue
        p = plain(f)
        df = scan_fasta(p)
        (TMP / "x.fai").write_text(fai_text(df), encoding="utf-8")
        run(["samtools", "faidx", str(p)])
        fai_same = (TMP / "x.fai").read_text(encoding="utf-8") == Path(str(p) + ".fai").read_text(encoding="utf-8")
        m5 = {}
        for line in run(["samtools", "dict", str(p)]).splitlines():
            if line.startswith("@SQ"):
                tags = dict(t.split(":", 1) for t in line.split("\t")[1:])
                m5[tags["SN"]] = tags["M5"]
        md5_same = sum(m5.get(n) == d for n, d in zip(df.name, df.md5))
        rows.append({"file": f.name, "sequences": len(df), "bp": int(df.length.sum()), "fai_identical": fai_same,
                     "md5_equal_samtools_dict": f"{md5_same}/{len(df)}"})
        Path(str(p) + ".fai").unlink()
    RESULTS["fasta"] = rows
    # published digests: refget compliance sequence (S. cerevisiae chromosome I) and the VRS example 'ACGT'
    from biodataforge.seqs import refget_digest
    r64 = read_fasta(DATA / "yeast" / "Ensembl_R64-1-1.fa.gz")
    RESULTS["refget"] = {"yeast_I_sha512t24u": refget_digest(r64["I"]),
                         "expected_I": "lZyxiD_ByprhOUzrR1o1bq0ezO_1gkrn",
                         "ACGT": refget_digest("ACGT"), "expected_ACGT": "aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"}


# ------------------------------------------------------------------------------------- 2. CDS vs gffread

def gffread_cds(annot: Path, genome: Path, flag="-x", extra=()) -> dict:
    out = TMP / "gr.fa"
    run(["gffread", *extra, "-g", str(genome), flag, str(out), str(annot)])
    return {k.split()[0]: v.upper() for k, v in read_fasta(out).items()}


def ours_cds(ann: F.Annotation, g: Genome) -> dict:
    return {t.id: TR.cds_sequence(t, g) for t in ann.transcripts if t.cds}


def compare(a: dict, b: dict, key=lambda k: k) -> dict:
    common = [k for k in a if key(k) in b and a[k] is not None]
    same = sum(a[k] == b[key(k)] for k in common)
    diff = [k for k in common if a[k] != b[key(k)]]
    return {"compared": len(common), "identical": same, "differ": len(diff), "examples": diff[:5],
            "only_ours": len([k for k in a if key(k) not in b]), "only_gffread": len(set(b) - {key(k) for k in a})}


def check_gffread():
    res = {}
    r64fa = plain(DATA / "yeast" / "Ensembl_R64-1-1.fa.gz")
    g = Genome.from_fasta(r64fa)
    gtf = plain(DATA / "yeast" / "Ensembl_R64-1-1.genes.gtf.gz")
    ann = F.read_annotation(gtf)
    ours = ours_cds(ann, g)
    res["yeast_gtf"] = compare(ours, gffread_cds(gtf, r64fa))
    for to, writer in (("gff3", lambda a: F.to_gff3(a)), ("gtf", F.to_gtf), ("bed", F.to_bed12)):
        p = TMP / f"rt.{to}"
        p.write_text(writer(ann), encoding="utf-8")
        gr = gffread_cds(p, r64fa, extra=("--in-bed",) if to == "bed" else ())
        if to == "bed":   # gffread -x gives non-coding BED lines (thickStart = thickEnd) their whole sequence
            gr = {k: v for k, v in gr.items() if k in ours}
        res[f"yeast_written_as_{to}"] = compare(ours, gr, key=(lambda k: f"transcript:{k}") if to == "gff3" else
                                                (lambda k: k))
        back = F.read_annotation(p)
        res[f"yeast_{to}_read_back"] = compare(ours, ours_cds(back, g), key=(lambda k: f"transcript:{k}")
                                               if to == "gff3" else (lambda k: k))
    # proteins, standard code, nuclear genes
    mito = {t.id for t in ann.transcripts if t.seqid == "MT"}      # gffread -y knows only the standard code
    nuc = {k: v for k, v in ours.items() if v and k not in mito}
    aa = {k: TR.translate(v, 1, first_is_start=True).rstrip("*") for k, v in nuc.items()}
    # gffread writes stop codons as '.'
    gp = {k: v.replace(".", "*").rstrip("*") for k, v in gffread_cds(gtf, r64fa, flag="-y").items()}
    gp = {k: v for k, v in gp.items() if k not in mito}
    res["yeast_nuclear_proteins_vs_gffread_y"] = compare(aa, gp)
    # Biopython's translate as a second opinion, all CDS with their own code (3 on MT)
    from Bio.Seq import Seq
    bp = {}
    for t in ann.transcripts:
        if t.cds and ours[t.id]:
            tb = 3 if t.seqid == "MT" else 1
            bp[t.id] = str(Seq(ours[t.id]).translate(table=tb))
    mine = {t.id: TR.translate(ours[t.id], 3 if t.seqid == "MT" else 1) for t in ann.transcripts
            if t.cds and ours[t.id]}
    res["yeast_translation_vs_biopython"] = compare(mine, bp)
    # human: hg38 refGene GTF and Ensembl GRCh37 refFlat on full chr22
    if (LARGE / "GRCh38_chr22.fa").exists():
        g38 = LARGE / "GRCh38_chr22.fa"
        gtf38 = plain(DATA / "human_chr22" / "UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz")
        a38 = F.read_annotation(gtf38)
        res["hg38_refGene_gtf"] = compare(ours_cds(a38, Genome.from_fasta(g38)), gffread_cds(gtf38, g38))
    if (LARGE / "GRCh37_22.fa").exists():
        g37 = LARGE / "GRCh37_22.fa"
        rf = DATA / "human_chr22" / "Ensembl75_GRCh37_refFlat_22_35.9-38.1Mb.txt.gz"
        a37 = F.read_annotation(rf)
        gff = TMP / "rf.gff3"
        gff.write_text(F.to_gff3(a37), encoding="utf-8")
        res["ensembl_refFlat_via_gff3"] = compare(ours_cds(a37, Genome.from_fasta(g37)), gffread_cds(gff, g37),
                                                  key=lambda k: f"transcript:{k}")
    # GenBank -> GFF3 + FASTA -> gffread, chloroplast and pPCP1
    for gb in ("NC_000932.gb", "NC_005816.gb"):
        a = F.read_annotation(DATA / "genbank" / gb)
        fa = TMP / (gb + ".fa")
        fa.write_text("".join(f">{k}\n{v}\n" for k, v in a.seqs.items()), encoding="utf-8")
        gff = TMP / (gb + ".gff3")
        ts = [t.id for t in a.transcripts if t.trans_spliced]
        # gffread cannot hold a transcript whose pieces lie on both strands: leave those out of its input
        cis = F.Annotation(a.features, [t for t in a.transcripts if not t.trans_spliced], a.fmt, a.path, a.seqs,
                           [], a.sequence_regions)
        gff.write_text(F.to_gff3(cis), encoding="utf-8")
        mine = ours_cds(a, Genome(a.seqs))
        r = compare({k: v for k, v in mine.items() if k not in ts}, gffread_cds(gff, fa),
                    key=lambda k: f"transcript:{k}")
        r["trans_spliced_excluded"] = ts
        res[f"genbank_{gb}"] = r
    RESULTS["gffread"] = res


# ------------------------------------------------------------------------------------- 3. GenBank translations

def check_genbank():
    res = {}
    for gb, faa in (("NC_000932.gb", "NC_000932.faa"), ("NC_005816.gb", "NC_005816.faa")):
        a = F.read_annotation(DATA / "genbank" / gb)
        g = Genome(a.seqs)
        df = TR.check_all(a.transcripts, g, 11)
        ref = {}
        for k, v in read_fasta(DATA / "genbank" / faa).items():
            for part in k.split("|"):
                ref[part] = v
        vs_faa = sum(r.protein == ref.get(r.transcript_id, "").rstrip("*") for r in df.itertuples())
        res[gb] = {"cds": len(df), "identical_to_translation_qualifier": int((df.reference == "identical").sum()),
                   "differ": df[df.reference == "differs"][["transcript_id", "gene_name", "start_codon", "detail"]]
                   .to_dict("records"),
                   "identical_to_ncbi_protein_fasta": int(vs_faa),
                   "in_protein_fasta": int(sum(r.transcript_id in ref for r in df.itertuples()))}
    RESULTS["genbank"] = res


# ------------------------------------------------------------------------------------- 4. VCF vs bcftools norm

def _keys(path):
    out = []
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("#"):
                c = line.rstrip("\n").split("\t", 9)
                out.append((c[0], int(c[1]), c[3], c[4], c[7], c[9] if len(c) > 9 else ""))
    return sorted(out)


def norm_pair(vcf: Path, fasta: Path) -> dict:
    v = V.read_vcf(vcf)
    g = Genome.from_fasta(fasta)
    recs, stats = V.normalize(v, g, Resolver(g.names))
    V.write_vcf(v, recs, TMP / "ours.vcf")
    run(["bcftools", "norm", "-f", str(fasta), "-m", "-any", "-c", "w", str(vcf), "-Ov", "-o", str(TMP / "bcf.vcf")])
    a, b = _keys(TMP / "ours.vcf"), _keys(TMP / "bcf.vcf")
    return {"records_in": len(v.records), "records_out": len(a), "bcftools_out": len(b),
            "identical_with_info_and_genotypes": a == b,
            "differing": len(set(a) ^ set(b)), **{k: stats[k] for k in ("multiallelic_split", "left_shifted",
                                                                        "trimmed", "skipped_symbolic")}}


def right_shift(chrom, pos, ref, alt, g: Genome):
    """Move a left-aligned indel as far right as the repeat allows (an equivalent, non-normalised spelling)."""
    if len(ref) == len(alt) or ref[0] != alt[0] or (len(ref) > 1 and len(alt) > 1):
        return None
    ins = len(alt) > len(ref)
    unit = (alt if ins else ref)[1:]
    p = pos
    while True:
        nxt = g.fetch(chrom, p + 1 + (0 if ins else len(unit)), p + 1 + (0 if ins else len(unit)))
        if nxt is None or nxt != unit[0]:
            break
        unit = unit[1:] + nxt
        p += 1
    if p == pos:
        return None
    anchor = g.fetch(chrom, p, p)
    return (p, anchor, anchor + unit) if ins else (p, anchor + unit, anchor)


def check_bcftools():
    res = {}
    pairs = [("phase3_40kb_window", DATA / "human_chr22" / "phase3_chr22_APOL1_40kb.vcf.gz", LARGE / "GRCh37_22.fa"),
             ("nygc30x_40kb_window", DATA / "human_chr22" / "nygc30x_chr22_APOL1_40kb.sites.vcf.gz",
              LARGE / "GRCh38_chr22.fa"),
             ("phase3_10Mb", LARGE / "phase3_chr22_30-40Mb.sites.vcf.gz", LARGE / "GRCh37_22.fa"),
             ("nygc30x_10Mb", LARGE / "nygc30x_chr22_30-40Mb.sites.vcf.gz", LARGE / "GRCh38_chr22.fa")]
    for lab, vcf, fa in pairs:
        if vcf.exists() and fa.exists():
            res[lab] = norm_pair(vcf, fa)
    # stress test: every biallelic indel of the 30x set re-spelled right-shifted
    vcf, fa = LARGE / "nygc30x_chr22_30-40Mb.sites.vcf.gz", LARGE / "GRCh38_chr22.fa"
    if vcf.exists():
        g = Genome.from_fasta(fa)
        v = V.read_vcf(vcf)
        shifted, originals = [], set()
        for r in v.records:
            if len(r.alts) != 1:
                continue
            s = right_shift(r.chrom, r.pos, r.ref.upper(), r.alts[0].upper(), g)
            if s:
                shifted.append(V.Record(r.chrom, s[0], ".", s[1], [s[2]], ".", "PASS", "."))
                originals.add((r.chrom, r.pos, r.ref.upper(), r.alts[0].upper()))
        hdr = V.VCF(meta=["##fileformat=VCFv4.2", "##contig=<ID=chr22,length=50818468>"])
        V.write_vcf(hdr, shifted, TMP / "shifted.vcf")
        res2 = norm_pair(TMP / "shifted.vcf", fa)
        back = {(k[0], k[1], k[2], k[3]) for k in _keys(TMP / "ours.vcf")}
        res2["back_to_original_spelling"] = f"{len(back & originals)}/{len(originals)}"
        res["right_shifted_indels"] = res2
    RESULTS["bcftools"] = res


# ------------------------------------------------------------------------------------- 5. overlaps vs bedtools

def check_bedtools():
    vcf = LARGE / "nygc30x_chr22_30-40Mb.sites.vcf.gz"
    if not vcf.exists():
        return
    ann = F.read_annotation(DATA / "human_chr22" / "UCSC_hg38_refGene_chr22_35.5-37.7Mb.gtf.gz")
    gi = GeneIndex(ann.transcripts, flank=0)
    v = V.read_vcf(vcf)
    ours_body, ours_cds = set(), set()
    for r in v.records:
        end = r.pos + len(r.ref) - 1
        reg, _, _ = gi.classify(r.chrom, r.pos, end)
        if reg not in ("intergenic", "upstream", "downstream"):
            ours_body.add((r.pos, r.ref))
        if reg == "CDS":
            ours_cds.add((r.pos, r.ref))
    bodies = TMP / "bodies.bed"
    bodies.write_text("".join(f"{t.seqid}\t{t.start - 1}\t{t.end}\n" for t in ann.transcripts), encoding="utf-8")
    cds = TMP / "cds.bed"
    cds.write_text("".join(f"{s.seqid}\t{s.start - 1}\t{s.end}\n" for t in ann.transcripts for s in t.cds),
                   encoding="utf-8")
    sites = TMP / "sites.bed"
    sites.write_text("".join(f"{r.chrom}\t{r.pos - 1}\t{r.pos + len(r.ref) - 1}\t{r.pos}\t{r.ref}\n"
                             for r in v.records), encoding="utf-8")

    def bt(target):
        out = run(["bedtools", "intersect", "-u", "-a", str(sites), "-b", str(target)])
        return {(int(c[3]), c[4]) for c in (ln.split("\t") for ln in out.splitlines())}

    b_body, b_cds = bt(bodies), bt(cds)
    RESULTS["bedtools"] = {"records": len(v.records), "in_transcript_ours": len(ours_body),
                           "in_transcript_bedtools": len(b_body), "transcript_sets_identical": ours_body == b_body,
                           "in_cds_ours": len(ours_cds), "in_cds_bedtools": len(b_cds),
                           "cds_sets_identical": ours_cds == b_cds}


# ------------------------------------------------------------------------------------- report

def write_report():
    R = RESULTS
    L = ["# Validation", "", "Generated by `python scripts/validate.py` (needs samtools, bcftools, gffread, bedtools "
         "and `python scripts/fetch_data.py --validation`).", "",
         f"Tools: {R['versions']['samtools']} · {R['versions']['bcftools']} · gffread {R['versions']['gffread']} · "
         f"{R['versions']['bedtools']}", ""]
    L += ["## 1. Sequence digests and FASTA index", "",
          "`contigs` digests against `samtools dict` (M5) and the `.fai` it would write against `samtools faidx`.", "",
          "| file | sequences | bp | .fai identical | MD5 = samtools dict |", "|---|---:|---:|---|---|"]
    for r in R["fasta"]:
        L.append(f"| {r['file']} | {r['sequences']} | {r['bp']:,} | {r['fai_identical']} | "
                 f"{r['md5_equal_samtools_dict']} |")
    rg = R["refget"]
    L += ["", f"GA4GH refget digest of *S. cerevisiae* chromosome I (the refget compliance sequence): "
          f"`{rg['yeast_I_sha512t24u']}` (published: `{rg['expected_I']}`); of `ACGT`: `{rg['ACGT']}` "
          f"(published: `{rg['expected_ACGT']}`).", ""]
    L += ["## 2. Coding sequences against gffread", "",
          "Spliced CDS (`gffread -x`) and proteins (`gffread -y`) compared with BioDataForge's, for the input files "
          "and for the files BioDataForge writes (each written file is also read back).", "",
          "| test | compared | identical | differ | only BioDataForge | only gffread |", "|---|---:|---:|---:|---:|---:|"]
    for k, r in R["gffread"].items():
        L.append(f"| {k} | {r['compared']:,} | {r['identical']:,} | {r['differ']} | {r['only_ours']} | "
                 f"{r['only_gffread']} |")
        if r["differ"]:
            L.append(f"|  ↳ examples | {', '.join(r['examples'])} | | | | |")
    L += ["", "## 3. GenBank translations against NCBI", "",
          "| record | CDS | = /translation | = NCBI protein FASTA | differences |", "|---|---:|---:|---:|---|"]
    for k, r in R["genbank"].items():
        d = "; ".join(f"{x['gene_name']} ({x['transcript_id']}): {x['detail']}" for x in r["differ"]) or "–"
        L.append(f"| {k} | {r['cds']} | {r['identical_to_translation_qualifier']} | "
                 f"{r['identical_to_ncbi_protein_fasta']}/{r['in_protein_fasta']} | {d} |")
    L += ["", "## 4. VCF normalisation against `bcftools norm -m -any -f`", "",
          "| VCF | records in | out (ours / bcftools) | identical incl. INFO and GT | split | left-shifted | "
          "trimmed |", "|---|---:|---:|---|---:|---:|---:|"]
    for k, r in R["bcftools"].items():
        L.append(f"| {k} | {r['records_in']:,} | {r['records_out']:,} / {r['bcftools_out']:,} | "
                 f"{r['identical_with_info_and_genotypes']} | {r['multiallelic_split']} | {r['left_shifted']:,} | "
                 f"{r['trimmed']:,} |")
    if "right_shifted_indels" in R["bcftools"]:
        L += ["", f"Right-shifted indels: every biallelic indel of the 30x slice that sits in a repeat was "
              f"re-spelled at its right-most equivalent position; normalisation returned "
              f"{R['bcftools']['right_shifted_indels']['back_to_original_spelling']} to the original spelling."]
    if "bedtools" in R:
        b = R["bedtools"]
        L += ["", "## 5. Variant–gene overlaps against bedtools", "",
              f"{b['records']:,} 30x records (chr22:30–40 Mb) against the UCSC hg38 RefSeq transcripts of "
              f"chr22:35.5–37.7 Mb: inside a transcript {b['in_transcript_ours']:,} (bedtools "
              f"{b['in_transcript_bedtools']:,}, same set: {b['transcript_sets_identical']}); inside a CDS "
              f"{b['in_cds_ours']:,} (bedtools {b['in_cds_bedtools']:,}, same set: {b['cds_sets_identical']})."]
    (HERE / "docs").mkdir(exist_ok=True)
    (HERE / "docs" / "validation.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    (HERE / "docs" / "validation.json").write_text(json.dumps(R, indent=2, default=str), encoding="utf-8")
    (HERE / "src" / "biodataforge" / "validation.json").write_text(json.dumps(R, indent=2, default=str),
                                                                  encoding="utf-8")  # shown in every report


def main() -> int:
    for tool in ("samtools", "bcftools", "gffread", "bedtools"):
        if shutil.which(tool) is None:
            print(f"{tool} not found on PATH", file=sys.stderr)
            return 1
    RESULTS["versions"] = {"samtools": tool_version(["samtools", "--version"]),
                           "bcftools": tool_version(["bcftools", "--version"]),
                           "gffread": tool_version(["gffread", "--version"]),
                           "bedtools": tool_version(["bedtools", "--version"])}
    for step in (check_fasta, check_gffread, check_genbank, check_bcftools, check_bedtools):
        print(f"{step.__name__} ...", file=sys.stderr)
        step()
    write_report()
    print((HERE / "docs" / "validation.md").read_text(encoding="utf-8"))
    shutil.rmtree(TMP, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
