"""Run the similarity search: BLAST+ (native or Docker) or DIAMOND, always to tabular outfmt 6."""
from __future__ import annotations

import os
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

FIELDS = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
          "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen"]
OUTFMT = "6 " + " ".join(FIELDS)
DOCKER_IMAGE = "ncbi/blast"


class SearchError(RuntimeError):
    pass


@dataclass
class SearchOptions:
    evalue: float = 1e-5
    threads: int = 1
    max_targets: int = 50
    sensitive: bool = True              # BLAST: SEG soft-masking + Smith-Waterman; DIAMOND: --more-sensitive
    docker_image: str = DOCKER_IMAGE
    extra: list[str] = field(default_factory=list)


def _run(cmd: list[str], cwd: Path | None = None) -> str:
    try:
        r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    except FileNotFoundError as exc:
        raise SearchError(f"command not found: {cmd[0]}") from exc
    if r.returncode != 0:
        raise SearchError(f"command failed ({r.returncode}): {' '.join(cmd)}\n{r.stderr.strip()[-2000:]}")
    return r.stdout


def docker_running() -> bool:
    if not shutil.which("docker"):
        return False
    try:
        return subprocess.run(["docker", "info"], capture_output=True, timeout=20).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


class Backend:
    name = "base"

    def __init__(self, opts: SearchOptions):
        self.opts = opts

    @staticmethod
    def available() -> bool:
        raise NotImplementedError

    def version(self) -> str:
        return "unknown"

    def commands(self, query: str, db_fasta: str, db: str, out: str) -> list[list[str]]:
        """Commands to build the database and search, with file names relative to the work dir."""
        raise NotImplementedError

    def wrap(self, cmd: list[str], workdir: Path) -> list[str]:
        return cmd

    def search(self, query: Path, subject: Path, out: Path) -> Path:
        """Search ``query`` against ``subject``; all three files must live in the same directory."""
        workdir = out.parent
        db = subject.stem + f".{self.name}db"
        for cmd in self.commands(query.name, subject.name, db, out.name):
            _run(self.wrap(cmd, workdir), cwd=workdir)
        if not out.exists():
            raise SearchError(f"{self.name}: no output written to {out}")
        return out


class BlastBackend(Backend):
    """NCBI BLAST+ on the PATH."""
    name = "blast"

    @staticmethod
    def available() -> bool:
        return bool(shutil.which("blastp") and shutil.which("makeblastdb"))

    def version(self) -> str:
        return _run(self.wrap(["blastp", "-version"], Path.cwd())).splitlines()[0].strip()

    def commands(self, query, db_fasta, db, out):
        o = self.opts
        blastp = ["blastp", "-query", query, "-db", db, "-out", out, "-outfmt", OUTFMT,
                  "-evalue", str(o.evalue), "-max_target_seqs", str(o.max_targets), "-num_threads", str(o.threads)]
        if o.sensitive:
            # Moreno-Hagelsieb & Latimer (2008): soft-masking + Smith-Waterman final alignments
            # recover more RBH orthologs, at little extra cost.
            blastp += ["-seg", "yes", "-soft_masking", "true", "-use_sw_tback"]
        if o.threads > 1:
            # split the work by query: with the default (split by database) BLAST 2.12 returned slightly
            # different alignments from run to run when -use_sw_tback was on; by query it matches 1 thread.
            blastp += ["-mt_mode", "1"]
        return [["makeblastdb", "-in", db_fasta, "-dbtype", "prot", "-out", db], blastp + list(o.extra)]


class DockerBlastBackend(BlastBackend):
    """BLAST+ inside the official ``ncbi/blast`` image; the work directory is mounted at /work."""
    name = "docker"

    @staticmethod
    def available() -> bool:
        return docker_running()

    def wrap(self, cmd, workdir):
        user = []
        if hasattr(os, "getuid"):          # Linux/macOS: keep output files owned by the user
            user = ["--user", f"{os.getuid()}:{os.getgid()}"]
        return ["docker", "run", "--rm", *user, "-v", f"{Path(workdir).resolve()}:/work", "-w", "/work",
                self.opts.docker_image, *cmd]

    def version(self) -> str:
        return super().version() + f" (docker image {self.opts.docker_image})"


class DiamondBackend(Backend):
    """DIAMOND on the PATH: much faster than BLAST on large proteomes, slightly less sensitive."""
    name = "diamond"

    @staticmethod
    def available() -> bool:
        return bool(shutil.which("diamond"))

    def version(self) -> str:
        return _run(["diamond", "version"]).strip()

    def commands(self, query, db_fasta, db, out):
        o = self.opts
        run = ["diamond", "blastp", "-q", query, "-d", db, "-o", out, "--outfmt", *OUTFMT.split(),
               "--evalue", str(o.evalue), "--max-target-seqs", str(o.max_targets), "--threads", str(o.threads),
               "--quiet"]
        if o.sensitive:
            run.append("--more-sensitive")
        return [["diamond", "makedb", "--in", db_fasta, "-d", db, "--quiet"], run + list(o.extra)]


BACKENDS = {"blast": BlastBackend, "diamond": DiamondBackend, "docker": DockerBlastBackend}

INSTALL_HELP = """No search tool found. Pick one:
  * Docker (Windows/macOS/Linux):  docker pull ncbi/blast   then use --backend docker
  * BLAST+ native: https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/ (Windows installer .exe),
                   or `sudo apt install ncbi-blast+`, or `conda install -c bioconda blast`
  * DIAMOND:       `conda install -c bioconda diamond`
  * or skip the search and pass tabular results with --hits-ab / --hits-ba (BLAST -outfmt 6)."""


def get_backend(name: str, opts: SearchOptions) -> Backend:
    if name == "auto":
        for key in ("blast", "diamond", "docker"):
            if BACKENDS[key].available():
                return BACKENDS[key](opts)
        raise SearchError(INSTALL_HELP)
    if name not in BACKENDS:
        raise SearchError(f"unknown backend {name!r}; choose from auto, {', '.join(BACKENDS)}")
    cls = BACKENDS[name]
    if not cls.available():
        raise SearchError(f"backend {name!r} is not available here.\n{INSTALL_HELP}")
    return cls(opts)


def status() -> dict[str, bool]:
    return {k: cls.available() for k, cls in BACKENDS.items()}
