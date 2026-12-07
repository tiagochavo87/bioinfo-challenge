"""Download and rebuild the data sets of ProteinStability.

Three sources, each optional:

  --swissprot   reviewed proteomes of 16 organisms, read straight from NCBI's Swiss-Prot BLAST database
                on AWS Open Data (s3://ncbi-blast-databases, ~320 MB, no BLAST+ needed). This is how the
                committed files in data/proteomes/ were made.
  --meltome     melting temperatures of the Meltome Atlas (Jarzab et al. 2020) from the FLIP benchmark
                repository on GitHub, matched to Swiss-Prot accessions by identical sequence
                (needs --swissprot in the same run or a previous one).
  --uniprot     complete UniProt reference proteomes (reviewed + unreviewed) from rest.uniprot.org into
                data/large/, for runs beyond the reviewed subsets, e.g. --uniprot UP000000625,UP000005640.

Usage (from 08-proteinstability/):
  python scripts/fetch_data.py --swissprot --meltome
  python scripts/fetch_data.py --uniprot UP000000625
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import re
import struct
import sys
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
LARGE = DATA / "large"
S3 = "https://ncbi-blast-databases.s3.amazonaws.com"
FLIP = "https://raw.githubusercontent.com/J-SNACKKB/FLIP/main/splits/meltome/splits.zip"
UNIPROT = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=%28proteome%3A{}%29"
NCBISTDAA = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ"

# key, NCBI taxid, organism, optimal growth temperature (deg C), habitat note
ORGANISMS = [
    ("cpsy", 167879, "Colwellia psychrerythraea 34H", 8, "psychrophile, Arctic marine sediment"),
    ("dpsy", 177439, "Desulfotalea psychrophila LSv54", 10, "psychrophile, Arctic marine sediment"),
    ("yeast", 559292, "Saccharomyces cerevisiae S288C", 30, "mesophile"),
    ("ecoli", 83333, "Escherichia coli K-12", 37, "mesophile"),
    ("bsub", 224308, "Bacillus subtilis 168", 37, "mesophile"),
    ("mtub", 83332, "Mycobacterium tuberculosis H37Rv", 37, "mesophile, GC-rich genome"),
    ("pfal", 36329, "Plasmodium falciparum 3D7", 37, "mesophile, AT-rich genome"),
    ("human", 9606, "Homo sapiens", 37, "mesophile"),
    ("hsal", 64091, "Halobacterium salinarum NRC-1", 42, "extreme halophile, ~4 M NaCl"),
    ("tthe", 300852, "Thermus thermophilus HB8", 70, "thermophile"),
    ("tmar", 243274, "Thermotoga maritima MSB8", 80, "hyperthermophile"),
    ("ssol", 273057, "Saccharolobus solfataricus P2", 80, "hyperthermophile, acidophile"),
    ("aful", 224325, "Archaeoglobus fulgidus DSM 4304", 83, "hyperthermophile"),
    ("aaeo", 224324, "Aquifex aeolicus VF5", 85, "hyperthermophile"),
    ("mjan", 243232, "Methanocaldococcus jannaschii DSM 2661", 85, "hyperthermophile"),
    ("pfur", 186497, "Pyrococcus furiosus DSM 3638", 100, "hyperthermophile"),
]


def gz_text(path: Path):
    """gzip text writer with a fixed header time, so rebuilt files are byte-identical."""
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", compresslevel=9, mtime=0), encoding="utf-8", newline="\n")


def log(msg: str):
    print(msg, file=sys.stderr, flush=True)


def download(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        log(f"  have {dest.name}")
        return dest
    log(f"  downloading {url}")
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as fh:
        while chunk := r.read(1 << 20):
            fh.write(chunk)
    tmp.replace(dest)
    return dest


# ------------------------------------------------------------------ BLAST v5 database reader

def read_pin(prefix: Path):
    d = prefix.with_suffix(".pin").read_bytes()
    p = 0

    def i32():
        nonlocal p
        v = struct.unpack(">i", d[p:p + 4])[0]
        p += 4
        return v

    def string():
        nonlocal p
        n = i32()
        v = d[p:p + n]
        p += n
        return v

    version, _dbtype, _vol = i32(), i32(), i32()
    if version != 5:
        raise ValueError(f"BLAST database version {version}, expected 5")
    title, _lmdb, date = string(), string(), string()
    n = i32()
    p += 12  # total residues (int64, little endian) + longest sequence (int32)
    hdr = struct.unpack(">%dI" % (n + 1), d[p:p + 4 * (n + 1)])
    p += 4 * (n + 1)
    seq = struct.unpack(">%dI" % (n + 1), d[p:p + 4 * (n + 1)])
    return {"n": n, "hdr": hdr, "seq": seq, "title": title.decode(), "date": date.rstrip(b"\0").decode()}


def _ber(buf: bytes, p: int, end: int):
    """Tiny ASN.1 BER walker (definite and indefinite lengths) -> nested (tag, value) lists."""
    out = []
    while p < end:
        if buf[p] == 0 and buf[p + 1] == 0:
            return out, p + 2
        tag = buf[p]
        p += 1
        length = buf[p]
        p += 1
        constructed = tag & 0x20
        if length == 0x80:
            kids, p = _ber(buf, p, end)
            out.append((tag, kids))
            continue
        if length & 0x80:
            nb = length & 0x7F
            length = int.from_bytes(buf[p:p + nb], "big")
            p += nb
        if constructed:
            kids, _ = _ber(buf, p, p + length)
            out.append((tag, kids))
        else:
            out.append((tag, buf[p:p + length]))
        p += length
    return out, p


def deflines(raw: bytes) -> list[dict]:
    """Blast-def-line-set -> [{title, accession, taxid}] (Swiss-Prot Seq-id = choice 7)."""
    tree, _ = _ber(raw, 0, len(raw))
    res = []
    for _, dls in tree:
        for _, dl in dls:
            rec = {"title": "", "accession": "", "taxid": None}
            for tag, val in dl:
                if tag == 0xA0:
                    rec["title"] = val[0][1].decode("latin-1")
                elif tag == 0xA1:
                    for _, seqids in val:
                        for choice, content in seqids:
                            if choice & 0x1F == 7 and content and isinstance(content[0][1], list):
                                for ftag, fv in content[0][1]:
                                    if ftag & 0x1F == 1 and fv:
                                        rec["accession"] = fv[0][1].decode()
                elif tag == 0xA2:
                    rec["taxid"] = int.from_bytes(val[0][1], "big", signed=True)
            res.append(rec)
    return res


def protein_name(title: str) -> str:
    m = re.search(r"Full=([^;\[]+)", title)
    name = m.group(1) if m else re.sub(r"\s*\[[^\]]*\]\s*$", "", title)
    return name.strip().rstrip(";").strip()


def swissprot_db() -> Path:
    latest = urllib.request.urlopen(f"{S3}/latest-dir", timeout=60).read().decode().strip()
    base = LARGE / "swissprot"
    for ext in ("pin", "phr", "psq", "pjs"):
        download(f"{S3}/{latest}/swissprot.{ext}", base.with_suffix(f".{ext}"))
    return base


def iter_db(prefix: Path):
    pin = read_pin(prefix)
    phr = prefix.with_suffix(".phr").read_bytes()
    psq = prefix.with_suffix(".psq").read_bytes()
    table = bytes.maketrans(bytes(range(len(NCBISTDAA))), NCBISTDAA.encode())
    for i in range(pin["n"]):
        a, b = pin["seq"][i], pin["seq"][i + 1] - 1
        yield deflines(phr[pin["hdr"][i]:pin["hdr"][i + 1]]), psq[a:b].translate(table).decode()


def build_swissprot(prefix: Path):
    pin = read_pin(prefix)
    want = {o[1]: o for o in ORGANISMS}
    recs = {o[0]: [] for o in ORGANISMS}
    for dls, seq in iter_db(prefix):
        for d in dls:
            if d["taxid"] in want:
                recs[want[d["taxid"]][0]].append((d["accession"], protein_name(d["title"]), seq))
    out = DATA / "proteomes"
    out.mkdir(parents=True, exist_ok=True)
    for key, taxid, org, *_ in ORGANISMS:
        rows = sorted(recs[key])
        with gz_text(out / f"{key}.fasta.gz") as fh:
            for acc, name, seq in rows:
                fh.write(f">sp|{acc}|{acc} {name} OS={org} OX={taxid}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")
        log(f"  {key:6s} {len(rows):6,d} proteins  {org}")
    with open(DATA / "organisms.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("key\ttaxid\torganism\togt_c\thabitat\tproteins\n")
        for key, taxid, org, ogt, hab in ORGANISMS:
            fh.write(f"{key}\t{taxid}\t{org}\t{ogt}\t{hab}\t{len(recs[key])}\n")
    (DATA / "proteomes" / "RELEASE.txt").write_text(
        f"{pin['title']}\nNCBI BLAST database dated {pin['date']}\n", encoding="utf-8", newline="\n")


def build_meltome(prefix: Path):
    zpath = download(FLIP, LARGE / "flip_meltome_splits.zip")
    by_seq: dict[str, list[tuple[int, str]]] = {}
    for dls, seq in iter_db(prefix):
        by_seq[seq] = [(d["taxid"], d["accession"]) for d in dls]
    sets = {"human": ("splits/human.csv", {9606}),
            "ecoli": ("splits/mixed_split.csv", {83333}),
            "bsub": ("splits/mixed_split.csv", {224308}),
            "yeast": ("splits/mixed_split.csv", {559292})}
    rows = []
    with zipfile.ZipFile(zpath) as z:
        for key, (member, taxa) in sets.items():
            n = hit = 0
            text = z.read(member).decode("utf-8")
            for r in csv.DictReader(io.StringIO(text)):
                seq = r["sequence"]
                accs = sorted(a for t, a in by_seq.get(seq, []) if t in taxa)
                if key != "human" and not accs:
                    continue  # mixed split: keep only sequences found in this organism
                n += 1
                hit += bool(accs)
                rows.append((";".join(accs) or f"meltome_{key}_{n}", key, float(r["target"]), r["set"], seq))
            log(f"  {key:6s} {n:6,d} proteins with a Tm ({hit:,} matched to Swiss-Prot)")
    with gz_text(DATA / "meltome_tm.tsv.gz") as fh:
        fh.write("id\torganism\ttm\tflip_set\tsequence\n")
        for acc, key, tm, s, seq in rows:
            fh.write(f"{acc}\t{key}\t{tm:.3f}\t{s}\t{seq}\n")


def fetch_uniprot(ids: list[str]):
    for up in ids:
        dest = download(UNIPROT.format(up), LARGE / f"{up}.fasta.gz")
        n = sum(1 for line in gzip.open(dest, "rt", encoding="utf-8") if line.startswith(">"))
        log(f"  {up}: {n:,} proteins -> {dest.relative_to(ROOT)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--swissprot", action="store_true")
    ap.add_argument("--meltome", action="store_true")
    ap.add_argument("--uniprot", help="comma-separated UniProt proteome ids (UP000000625 = E. coli K-12, "
                                      "UP000005640 = human, UP000002311 = yeast)")
    a = ap.parse_args()
    if not (a.swissprot or a.meltome or a.uniprot):
        ap.error("choose at least one of --swissprot, --meltome, --uniprot")
    if a.swissprot or a.meltome:
        prefix = swissprot_db()
        if a.swissprot:
            log("Swiss-Prot proteomes:")
            build_swissprot(prefix)
        if a.meltome:
            log("Meltome melting temperatures:")
            build_meltome(prefix)
    if a.uniprot:
        fetch_uniprot([x.strip() for x in a.uniprot.split(",") if x.strip()])


if __name__ == "__main__":
    main()
