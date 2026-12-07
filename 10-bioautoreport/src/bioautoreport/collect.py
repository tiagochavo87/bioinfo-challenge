"""Find the JSON reports of tools 01-09 under a folder and turn each into one run record."""
from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from importlib import metadata
from pathlib import Path

import pandas as pd

from . import provenance as P
from .headlines import headline

TOOLS = {  # name: (number, display name, what it answers)
    "genoqc": ("01", "GenoQC", "genome quality"),
    "phylocompare": ("02", "PhyloCompare", "tree comparison"),
    "orthologfinder": ("03", "OrthologFinder", "orthologs"),
    "evorate": ("04", "EvoRate", "dN/dS"),
    "variantscope": ("05", "VariantScope", "variants"),
    "genenetwork": ("06", "GeneNetwork", "networks"),
    "promoterscan": ("07", "PromoterScan", "promoters"),
    "proteinstability": ("08", "ProteinStability", "proteins"),
    "biodataforge": ("09", "BioDataForge", "data integration"),
}
SKIP_DIRS = {".venv", "venv", ".git", "__pycache__", "node_modules", ".pytest_cache", "site-packages"}
PATHLIKE = re.compile(r"[\w.\-]+/[\w./\-]+\.[A-Za-z][\w.]*$")


@dataclass
class Run:
    id: str
    tool: str
    number: str
    display: str
    project: Path
    json_path: Path
    example: str
    subcommand: str
    data: dict
    prov: P.Provenance
    checks: dict = field(default_factory=dict)
    shell_safe: bool | None = None
    metrics: list = field(default_factory=list)
    headline: str = ""
    kind: str = ""
    unhashed: list = field(default_factory=list)
    n_files: int = 0
    bytes: int = 0

    @property
    def html_path(self) -> Path | None:
        h = self.json_path.with_suffix(".html")
        return h if h.exists() else None

    @property
    def argv(self) -> list[str]:
        return P.split_command(self.prov.command) if self.prov.command else []


def tool_of(path: Path, data: dict) -> str | None:
    stem = path.stem.lower()
    for t in TOOLS:
        if stem == t or stem.startswith(t + "_"):
            return t
    return None


def project_of(json_path: Path, tool: str) -> Path:
    """The tool's folder (where its commands were run): the nearest parent holding pyproject.toml or src/<tool>."""
    for parent in json_path.parents:
        if (parent / "src" / tool).is_dir() or (parent / "pyproject.toml").exists():
            return parent
        if parent.name == "examples":
            return parent.parent
    return json_path.parent


def discover(roots: list[Path], exclude: list[str] | None = None) -> list[Path]:
    out = []
    for root in roots:
        root = Path(root)
        files = [root] if root.is_file() else root.rglob("*.json")
        for f in files:
            if any(part in SKIP_DIRS for part in f.parts):
                continue
            if exclude and any(f.match(x) or x in f.as_posix() for x in exclude):
                continue
            if tool_of(f, {}) is None:
                continue
            out.append(f)
    return sorted(set(out), key=lambda p: (tool_of(p, {}) and TOOLS[tool_of(p, {})][0], p.as_posix()))


def load_run(path: Path, base: Path, cache: dict) -> Run | None:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, UnicodeDecodeError):
        return None
    if not isinstance(data, dict):
        return None
    tool = tool_of(path, data)
    if tool is None:
        return None
    project = project_of(path, tool)
    prov = P.extract(data, tool)
    if not prov.command and tool == "genoqc":
        prov.command = P.reconstruct_genoqc(data)
        prov.command_source = "reconstructed" if prov.command else "none"
    P.verify_inputs(prov, project, cache)
    argv = P.split_command(prov.command) if prov.command else []
    sub = argv[1] if len(argv) > 1 and not argv[1].startswith("-") and tool != "genoqc" else ""
    if not sub:
        parts = path.stem.split("_", 1)
        sub = parts[1] if len(parts) > 1 and parts[1] != "report" else ("qc" if tool == "genoqc" else "")
    try:
        rid = path.parent.relative_to(base).as_posix()
    except ValueError:
        rid = path.parent.as_posix()
    num, disp, _ = TOOLS[tool]
    r = Run(id=rid, tool=tool, number=num, display=disp, project=project, json_path=path,
            example=path.parent.name, subcommand=sub, data=data, prov=prov)
    r.checks = P.checklist(prov)
    r.shell_safe = P.shell_safe(prov.command) if prov.command_source == "recorded" else None
    r.metrics, r.headline, r.kind = headline(tool, data)
    r.unhashed = unhashed_inputs(r)
    r.checks["inputs hashed"] = bool(prov.inputs) and not r.unhashed
    files = [f for f in path.parent.rglob("*") if f.is_file()]
    r.n_files, r.bytes = len(files), sum(f.stat().st_size for f in files)
    return r


def unhashed_inputs(r: Run) -> list[str]:
    """Paths on the command line that are read but carry no SHA-256 in the report."""
    argv = r.argv
    if not argv:
        return []
    hashed = {Path(f.resolved or f.path).name for f in r.prov.inputs}
    outdir = P.outdir_of(argv)
    out = []
    for i, a in enumerate(argv[1:], 1):
        if argv[i - 1] in P.OUT_OPTIONS or a == outdir or a.startswith("-"):
            continue
        val = a.split("=", 1)[1] if re.match(r"^[\w.\-]+=", a) else a
        if not PATHLIKE.search(val) or Path(val).name in hashed:
            continue
        out.append(val)
    return out


def collect(roots: list[Path], base: Path | None = None, exclude: list[str] | None = None,
            log=lambda s: None) -> list[Run]:
    base = Path(base or (roots[0] if Path(roots[0]).is_dir() else Path(roots[0]).parent)).resolve()
    cache: dict = {}
    runs = []
    for f in discover([Path(r).resolve() for r in roots], exclude):
        r = load_run(f, base, cache)
        if r is not None:
            runs.append(r)
            log(f"  {r.id}")
    return runs


# ------------------------------------------------------------------------------------------------- tables

def runs_table(runs: list[Run]) -> pd.DataFrame:
    rows = []
    for r in runs:
        st = [f.status for f in r.prov.inputs]
        rows.append({
            "tool": f"{r.number} {r.display}", "command": r.subcommand, "example": r.example, "headline": r.headline,
            "inputs": len(st), "inputs match": st.count("match"), "inputs changed": st.count("changed"),
            "inputs missing": st.count("missing"),
            "provenance": f"{sum(r.checks.values())}/{len(r.checks)}",
            "command recorded": r.prov.command_source, "date": (r.prov.timestamp or "")[:16].replace("T", " "),
            "id": r.id,
        })
    return pd.DataFrame(rows)


def inputs_table(runs: list[Run]) -> pd.DataFrame:
    rows = []
    for r in runs:
        for f in r.prov.inputs:
            rows.append({"run": r.id, "tool": r.display, "role": f.role, "file": f.resolved or f.path,
                         "sha256": f.sha256, "bytes": f.size, "on disk": f.status})
    return pd.DataFrame(rows, columns=["run", "tool", "role", "file", "sha256", "bytes", "on disk"])


def checklist_table(runs: list[Run]) -> pd.DataFrame:
    rows = []
    for r in runs:
        row = {"run": r.id, "tool": r.display}
        row.update({k: bool(v) for k, v in r.checks.items()})
        row["shell-safe command"] = r.shell_safe
        row["unhashed inputs"] = len(r.unhashed)
        rows.append(row)
    return pd.DataFrame(rows)


def versions_table(runs: list[Run]) -> pd.DataFrame:
    libs = sorted({k for r in runs for k in r.prov.versions if k not in TOOLS},
                  key=lambda k: (k != "python", k))
    rows = []
    for r in runs:
        row = {"run": r.id, "tool": r.display, "tool version": r.prov.tool_version}
        row.update({k: r.prov.versions.get(k) for k in libs})
        rows.append(row)
    return pd.DataFrame(rows)


def environment_now(libs=("python", "numpy", "pandas", "scipy", "biopython", "matplotlib", "networkx")) -> dict:
    import platform
    out = {"python": platform.python_version()}
    for lib in libs[1:]:
        try:
            out[lib] = metadata.version(lib)
        except metadata.PackageNotFoundError:
            out[lib] = None
    return out


def lineage(runs: list[Run]) -> pd.DataFrame:
    """One row per distinct input (by SHA-256): its names, and which runs and tools read it."""
    by: dict[str, dict] = {}
    for r in runs:
        for f in r.prov.inputs:
            e = by.setdefault(f.sha256, {"names": set(), "paths": set(), "runs": [], "tools": set(), "size": None})
            e["names"].add(Path(f.path).name)
            e["paths"].add(f"{r.project.name}/{f.resolved or f.path}")
            e["runs"].append(r.id)
            e["tools"].add(r.display)
            e["size"] = e["size"] or f.size
    rows = []
    for sha, e in by.items():
        rows.append({"file": " = ".join(sorted(e["names"])), "sha256": sha[:12], "bytes": e["size"],
                     "runs": len(set(e["runs"])), "tools": len(e["tools"]), "used by": ", ".join(sorted(e["tools"])),
                     "copies": len(e["paths"]), "stored as": " · ".join(sorted(e["paths"])),
                     "sha256_full": sha})
    df = pd.DataFrame(rows)
    if len(df):
        df = df.sort_values(["tools", "runs", "copies"], ascending=False).reset_index(drop=True)
    return df


def name_conflicts(runs: list[Run]) -> pd.DataFrame:
    """The same file name pointing at different bytes in different runs."""
    by: dict[str, dict[str, list]] = {}
    for r in runs:
        for f in r.prov.inputs:
            by.setdefault(Path(f.path).name, {}).setdefault(f.sha256, []).append(r.id)
    rows = [{"file name": n, "versions": len(v), "sha256 (runs)": "; ".join(f"{s[:12]} ({len(set(x))})"
                                                                            for s, x in v.items())}
            for n, v in by.items() if len(v) > 1]
    return pd.DataFrame(rows, columns=["file name", "versions", "sha256 (runs)"])
