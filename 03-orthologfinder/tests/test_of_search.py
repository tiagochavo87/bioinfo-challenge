from pathlib import Path

import pytest

from orthologfinder import search
from orthologfinder.search import (BlastBackend, DiamondBackend, DockerBlastBackend, SearchError, SearchOptions,
                                   get_backend)


def test_blast_commands():
    cmds = BlastBackend(SearchOptions(evalue=1e-3, threads=4, max_targets=20)).commands("q.faa", "s.faa", "s.db", "o.tsv")
    assert cmds[0] == ["makeblastdb", "-in", "s.faa", "-dbtype", "prot", "-out", "s.db"]
    run = cmds[1]
    assert run[:3] == ["blastp", "-query", "q.faa"]
    assert run[run.index("-outfmt") + 1].endswith("bitscore qlen slen")
    assert "-use_sw_tback" in run and run[run.index("-num_threads") + 1] == "4"
    assert run[run.index("-mt_mode") + 1] == "1"
    assert "-mt_mode" not in BlastBackend(SearchOptions(threads=1)).commands("q", "s", "d", "o")[1]
    fast = BlastBackend(SearchOptions(sensitive=False)).commands("q", "s", "d", "o")[1]
    assert "-use_sw_tback" not in fast


def test_docker_wraps_with_mount(tmp_path):
    b = DockerBlastBackend(SearchOptions(docker_image="ncbi/blast:2.16.0"))
    cmd = b.wrap(["blastp", "-version"], tmp_path)
    assert cmd[:3] == ["docker", "run", "--rm"]
    assert f"{tmp_path.resolve()}:/work" in cmd and "ncbi/blast:2.16.0" in cmd
    assert cmd[-2:] == ["blastp", "-version"]


def test_diamond_commands():
    cmds = DiamondBackend(SearchOptions()).commands("q.faa", "s.faa", "s.db", "o.tsv")
    assert cmds[0][:2] == ["diamond", "makedb"]
    run = cmds[1]
    assert "--more-sensitive" in run and "qlen" in run and run[run.index("--outfmt") + 1] == "6"


def test_auto_without_tools(monkeypatch):
    monkeypatch.setattr(search.shutil, "which", lambda name: None)
    with pytest.raises(SearchError, match="docker pull ncbi/blast"):
        get_backend("auto", SearchOptions())
    with pytest.raises(SearchError, match="not available"):
        get_backend("blast", SearchOptions())
    with pytest.raises(SearchError, match="unknown backend"):
        get_backend("mmseqs", SearchOptions())


def test_search_runs_commands_in_workdir(tmp_path, monkeypatch):
    """The search runs makeblastdb then blastp inside the work dir (no real BLAST needed)."""
    calls = []

    def fake_run(cmd, cwd=None):
        calls.append((cmd, cwd))
        if cmd[0] == "blastp":
            Path(cwd, cmd[cmd.index("-out") + 1]).write_text("", encoding="utf-8")
        return ""
    monkeypatch.setattr(search, "_run", fake_run)
    q, s = tmp_path / "q.faa", tmp_path / "s.faa"
    out = BlastBackend(SearchOptions()).search(q, s, tmp_path / "o.tsv")
    assert out.exists() and [c[0][0] for c in calls] == ["makeblastdb", "blastp"]
    assert all(c[1] == tmp_path for c in calls)
