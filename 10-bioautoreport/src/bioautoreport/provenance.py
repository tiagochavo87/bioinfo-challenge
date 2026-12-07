"""Read the provenance block of a report written by any of the tools 01-09.

The nine tools record the same things (command, inputs with SHA-256, parameters, versions, time) under slightly
different keys; this module turns them into one record and checks it.
"""
from __future__ import annotations

import hashlib
import re
import shlex
from dataclasses import dataclass, field
from pathlib import Path

# options whose value is free text and was recorded without quotes (the tools 0.1.0 join argv with spaces)
FREE_TEXT_OPTIONS = ("--name", "--labels", "--title", "--name-a", "--name-b")
OUT_OPTIONS = ("-o", "--outdir", "--output", "--out")
LIBRARIES = ("python", "numpy", "pandas", "scipy", "biopython", "matplotlib", "networkx", "scikit-learn", "seaborn")
SHA_RE = re.compile(r"^[0-9a-f]{64}$")
# tool versions that wrote ' '.join(argv); later versions write shlex.join(argv), which shlex.split undoes exactly
UNQUOTED_VERSIONS = ("", "0.1.0")


@dataclass
class InputFile:
    role: str
    path: str
    sha256: str
    resolved: str | None = None
    status: str = "unchecked"  # match / changed / missing / unresolved
    size: int | None = None


@dataclass
class Provenance:
    tool: str = ""
    tool_version: str = ""
    command: str | None = None
    command_source: str = "none"  # recorded / reconstructed / none
    timestamp: str | None = None
    parameters: dict = field(default_factory=dict)
    versions: dict = field(default_factory=dict)
    inputs: list[InputFile] = field(default_factory=list)
    has_parameters: bool = False

    @property
    def quoted(self) -> bool:
        """True when the tool recorded its command with shlex.join (tool versions after 0.1.0)."""
        return self.command_source == "recorded" and self.tool_version not in UNQUOTED_VERSIONS

    def argv(self) -> list[str]:
        return split_command(self.command, quoted=self.quoted) if self.command else []


# ----------------------------------------------------------------------------------------------- extraction

def extract(data: dict, tool: str) -> Provenance:
    meta = data.get("meta") or {}
    p = Provenance(tool=tool)
    p.command = meta.get("command") or None
    if p.command:
        p.command_source = "recorded"
    p.timestamp = meta.get("timestamp_utc") or meta.get("date") or meta.get("timestamp")
    p.parameters = meta.get("parameters") or data.get("parameters") or {}
    p.has_parameters = "parameters" in meta or "parameters" in data
    p.versions = _versions(meta, tool)
    p.tool_version = p.versions.get(tool, "")
    p.inputs = _inputs(data, meta)
    return p


def _versions(meta: dict, tool: str) -> dict:
    v: dict[str, str] = {}
    for src in (meta, meta.get("software") or {}, meta.get("versions") or {}):
        if not isinstance(src, dict):
            continue
        for k, val in src.items():
            if not isinstance(val, (str, int, float)):
                continue
            kl = k.lower()
            if kl in LIBRARIES or kl == tool:
                v[kl] = str(val)
            elif kl == f"{tool}_version":
                v[tool] = str(val)
    t = meta.get("tool")
    if isinstance(t, str) and " " in t:  # "orthologfinder 0.1.0"
        name, ver = t.split(" ", 1)
        v[name.lower()] = ver
    return v


def _inputs(data: dict, meta: dict) -> list[InputFile]:
    found: list[InputFile] = []

    def add(role, path, sha):
        if isinstance(path, str) and isinstance(sha, str) and SHA_RE.match(sha):
            found.append(InputFile(role=str(role), path=path, sha256=sha))

    def walk(o, role):
        if isinstance(o, dict):
            path = o.get("path") or o.get("file")
            if "sha256" in o and isinstance(o["sha256"], str):
                add(o.get("name") or role, path or o.get("input"), o["sha256"])
            elif isinstance(o.get("sha256"), list) and isinstance(o.get("inputs"), list):  # genenetwork compare
                for i, (pp, sh) in enumerate(zip(o["inputs"], o["sha256"])):
                    add(f"input[{i}]", pp, sh)
            for k, val in o.items():
                if isinstance(val, str) and isinstance(o.get(f"{k}_sha256"), str):  # panel / panel_sha256
                    add(k, val, o[f"{k}_sha256"])
                elif isinstance(val, list) and isinstance(o.get(f"{k}_sha256"), list):  # compare: one per network
                    for i, (pp, sh) in enumerate(zip(val, o[f"{k}_sha256"])):
                        add(f"{k}[{i}]", pp, sh)
                if isinstance(val, (dict, list)):
                    walk(val, k)
        elif isinstance(o, list):
            for i, x in enumerate(o):
                walk(x, f"{role}[{i}]" if role else str(i))

    walk(meta, "input")
    if isinstance(data.get("input"), dict):  # GenoQC keeps its input next to the results
        walk({"input": data["input"]}, "input")
    seen, out = set(), []
    for f in found:
        key = (f.path, f.sha256)
        if key not in seen:
            seen.add(key)
            out.append(f)
    return out


# ------------------------------------------------------------------------------------------- command lines

def split_command(command: str, quoted: bool = False) -> list[str]:
    """argv from a recorded command.

    quoted=True: the tool wrote shlex.join(argv), so shlex.split is exact. quoted=False (tools 0.1.0): the command
    was ' '.join(argv), so the words of free-text values (--name) are glued back together.
    """
    if quoted:
        try:
            return shlex.split(command, posix=True)
        except ValueError:
            pass
    try:
        raw = shlex.split(command, posix=True) if ("'" in command or '"' in command) else command.split()
    except ValueError:
        raw = command.split()
    out: list[str] = []
    i = 0
    while i < len(raw):
        tok = raw[i]
        out.append(tok)
        i += 1
        if tok in FREE_TEXT_OPTIONS:
            j = i
            while j < len(raw) and not (raw[j].startswith("-") and len(raw[j]) > 1 and raw[j][1].isalpha()
                                        or raw[j].startswith("--")):
                j += 1
            if j > i:
                out.append(" ".join(raw[i:j]))
            i = j
    return out


def shell_safe(command: str, quoted: bool = False) -> bool:
    """Would pasting the recorded command into a POSIX shell give the same argv?"""
    if quoted:
        try:
            return shlex.join(shlex.split(command)) == command
        except ValueError:
            return False
    argv = split_command(command)
    try:
        again = shlex.split(command)
    except ValueError:
        return False
    if again != argv:
        return False
    return not any(re.search(r"[()<>|;&$`]", a) for a in argv)


def quote_posix(argv: list[str]) -> str:
    return shlex.join(argv)


def quote_powershell(argv: list[str]) -> str:
    """Single quotes for anything PowerShell would reinterpret (spaces, commas, parentheses, #, $ ...)."""
    def q(a: str) -> str:
        if a and re.fullmatch(r"[A-Za-z0-9_./:=+\\-]+", a):
            return a
        return "'" + a.replace("'", "''") + "'"
    return " ".join(q(a) for a in argv)


def replace_outdir(argv: list[str], outdir: str) -> list[str]:
    out = list(argv)
    for i, a in enumerate(out):
        if a in OUT_OPTIONS and i + 1 < len(out):
            out[i + 1] = outdir
            return out
        for opt in OUT_OPTIONS:
            if a.startswith(opt + "="):
                out[i] = f"{opt}={outdir}"
                return out
    return out + ["-o", outdir]


def outdir_of(argv: list[str]) -> str | None:
    for i, a in enumerate(argv[:-1]):
        if a in OUT_OPTIONS:
            return argv[i + 1]
    return None


def reconstruct_genoqc(data: dict) -> str | None:
    """GenoQC 0.1.0 records its input and parameters but not the command (0.1.1 does): rebuild it."""
    inp = (data.get("input") or {}).get("path")
    par = data.get("parameters") or {}
    if not inp:
        return None
    t = par.get("thresholds") or {}
    argv = ["genoqc", inp, "-w", str(par.get("window", 1000)), "-s", str(par.get("step", 500))]
    for opt, key in (("--max-n-warn", "max_n_percent_warn"), ("--max-n-fail", "max_n_percent_fail"),
                     ("--min-length", "min_length_warn"), ("--gc-z", "gc_outlier_z"),
                     ("--max-homopolymer", "max_homopolymer_warn")):
        if key in t:
            argv += [opt, str(t[key])]
    return " ".join(argv)


# --------------------------------------------------------------------------------------------- input files

def sha256_file(path: Path, cache: dict | None = None) -> str:
    key = str(path.resolve())
    if cache is not None and key in cache:
        return cache[key]
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    d = h.hexdigest()
    if cache is not None:
        cache[key] = d
    return d


def resolve_input(f: InputFile, project: Path, argv: list[str]) -> Path | None:
    """Find the file a report names: as written, through the command line, or by name under data/."""
    p = Path(f.path)
    cands = [project / p] if not p.is_absolute() else [p]
    name = p.name
    for a in argv:
        val = a.split("=", 1)[1] if "=" in a and not a.startswith("-") else a
        if val.endswith("/" + name) or val.endswith("\\" + name):
            cands.append(project / val)
    for c in cands:
        if c.exists():
            return c
    if name and (project / "data").is_dir():
        hits = sorted((project / "data").rglob(name))
        if len(hits) == 1:
            return hits[0]
    if cands and len(cands) > 1:
        return cands[1]
    return cands[0] if cands else None


def verify_inputs(prov: Provenance, project: Path, cache: dict) -> None:
    argv = prov.argv()
    for f in prov.inputs:
        path = resolve_input(f, project, argv)
        if path is None:
            f.status = "unresolved"
            continue
        try:
            f.resolved = path.relative_to(project).as_posix()
        except ValueError:
            f.resolved = path.as_posix()
        if not path.exists():
            f.status = "missing"
            continue
        if path.is_dir():
            f.status = "unresolved"
            continue
        f.size = path.stat().st_size
        f.status = "match" if sha256_file(path, cache) == f.sha256 else "changed"


# ----------------------------------------------------------------------------------------------- checklist

CHECKS = ("command", "inputs hashed", "parameters", "tool version", "library versions", "timestamp")


def checklist(prov: Provenance) -> dict[str, bool]:
    libs = [k for k in prov.versions if k not in ("python", prov.tool)]
    return {
        "command": prov.command_source == "recorded",
        "inputs hashed": bool(prov.inputs),
        "parameters": prov.has_parameters,
        "tool version": bool(prov.tool_version),
        "library versions": "python" in prov.versions and len(libs) >= 2,
        "timestamp": bool(prov.timestamp),
    }
