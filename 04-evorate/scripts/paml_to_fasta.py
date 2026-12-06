"""Convert PAML example alignments (sequential or interleaved 'I', dot = same as first sequence) to FASTA.

Usage: python scripts/paml_to_fasta.py INPUT.nuc OUTPUT.fasta
"""
import re
import sys


def read_paml(text):
    lines = [ln.rstrip() for ln in text.splitlines()]
    lines = [ln for ln in lines if ln.strip()]
    head = lines[0].split()
    ns, ls = int(head[0]), int(head[1])
    interleaved = "I" in head[2:]
    body = lines[1:]
    if interleaved:
        names = [body[i].strip() for i in range(ns)]
        seqs = [""] * ns
        rows = [ln for ln in body[ns:] if not re.fullmatch(r"\s*\d+\s*", ln)]
        for k, ln in enumerate(rows):
            seqs[k % ns] += "".join(ln.split())
    else:
        names, seqs, k = [], [], 0
        while len(names) < ns:
            parts = body[k].split()
            name, buf = parts[0], "".join(parts[1:])
            k += 1
            while len(buf) < ls:
                buf += "".join(body[k].split())
                k += 1
            names.append(name)
            seqs.append(buf)
    ref = seqs[0]
    seqs = [s if i == 0 else "".join(r if c == "." else c for c, r in zip(s, ref)) for i, s in enumerate(seqs)]
    assert all(len(s) == ls for s in seqs), {len(s) for s in seqs}
    return names, seqs


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf-8") as fh:
        names, seqs = read_paml(fh.read())
    with open(sys.argv[2], "w", encoding="utf-8", newline="\n") as out:
        for n, s in zip(names, seqs):
            out.write(f">{n.strip('_')}\n")
            for i in range(0, len(s), 60):
                out.write(s[i:i + 60] + "\n")
    print(f"{len(names)} sequences x {len(seqs[0])} nt -> {sys.argv[2]}")
