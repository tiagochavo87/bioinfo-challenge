"""Download the Pythonidae example data (Rawlings et al. 2008) from the DendroPy repository.

The files are pinned to one DendroPy commit so the download is reproducible. Run from 02-phylocompare/:
    python scripts/fetch_data.py
Then rebuild the gene trees with:
    python scripts/build_gene_trees.py
"""
from __future__ import annotations

import gzip
import hashlib
import urllib.request
from pathlib import Path

COMMIT = "f0ba7d91fc082728157437841e00dd994b8f723f"
BASE = f"https://raw.githubusercontent.com/jeetsukumaran/DendroPy/{COMMIT}/tests/unittests/data"
FILES = {  # source path -> (local name, gzip?)
    "trees/pythonidae.mle.nex": ("pythonidae_ml.nex", False),
    "trees/pythonidae.mb.con": ("pythonidae_mrbayes_con.nex", False),
    "trees/pythonidae.beast.summary.tre": ("pythonidae_beast_mcc.nex", False),
    "trees/pythonidae.mlboots.newick.tre": ("pythonidae_ml_bootstraps.nwk.gz", True),
    "trees/pythonidae.mb.run1.t": ("mrbayes/run1.t.gz", True),
    "trees/pythonidae.mb.run2.t": ("mrbayes/run2.t.gz", True),
    "trees/pythonidae.mb.run3.t": ("mrbayes/run3.t.gz", True),
    "trees/pythonidae.mb.run4.t": ("mrbayes/run4.t.gz", True),
    "chars/pythonidae.chars.fasta": ("pythonidae_mtdna.fasta", False),
}
# The bootstrap file truncates one label (PHYLIP-style 21-character limit); restore it so taxa match.
FIXES = {"pythonidae.mlboots.newick.tre": [("Antaresia_melanocepha,", "Antaresia_melanocephalus,"),
                                           ("Antaresia_melanocepha)", "Antaresia_melanocephalus)")]}


def main(outdir: Path = Path("data")) -> None:
    for src, (name, gz) in FILES.items():
        dest = outdir / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(f"{BASE}/{src}", timeout=60) as r:
            raw = r.read()
        text = raw.decode("utf-8")
        for old, new in FIXES.get(Path(src).name, []):
            text = text.replace(old, new)
        data = text.encode("utf-8")
        dest.write_bytes(gzip.compress(data, mtime=0) if gz else data)
        print(f"{name:40s} {len(data):>9,d} bytes  sha256 {hashlib.sha256(data).hexdigest()[:16]}…")


if __name__ == "__main__":
    main()
