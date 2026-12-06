"""End-to-end searches with a real BLAST+/Docker. Skipped when the tool is not installed (as in CI)."""
import json
import os

import pandas as pd
import pytest

from orthologfinder.cli import main
from orthologfinder.search import BlastBackend, docker_running

from of_helpers import data_dir  # noqa: F401  (fixture)


def _run(tmp_path, data_dir, backend):
    out = tmp_path / backend
    code = main(["rbh", str(data_dir / "chloroplast" / "A_thaliana.gb"), str(data_dir / "chloroplast" / "N_tabacum.gb"),
                 "--backend", backend, "--no-plots", "-o", str(out)])
    assert code == 0
    s = json.loads((out / "orthologfinder_report.json").read_text(encoding="utf-8"))["summary"]
    assert s["rbh_pairs"] == 97 and s["validation"]["precision"] == 1.0
    # the fresh search agrees with the recorded hits shipped in data/hits
    rec = pd.read_csv(data_dir / "hits" / "A_thaliana__vs__N_tabacum.tsv.gz", sep="\t", header=None)
    new = pd.read_csv(out / "search" / "A_thaliana__vs__N_tabacum.tsv", sep="\t", header=None)
    assert set(zip(rec[0], rec[1])) == set(zip(new[0], new[1]))


@pytest.mark.skipif(not BlastBackend.available(), reason="BLAST+ (blastp, makeblastdb) not on the PATH")
def test_native_blast(tmp_path, data_dir):
    _run(tmp_path, data_dir, "blast")


@pytest.mark.skipif(not (os.environ.get("ORTHOLOGFINDER_DOCKER_TEST") and docker_running()),
                    reason="set ORTHOLOGFINDER_DOCKER_TEST=1 with Docker running (pulls ncbi/blast, ~1 GB)")
def test_docker_blast(tmp_path, data_dir):
    _run(tmp_path, data_dir, "docker")
