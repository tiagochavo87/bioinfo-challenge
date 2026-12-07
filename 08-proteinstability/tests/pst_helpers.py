"""Shared inputs for the tests."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
PROTEOMES = DATA / "proteomes"
EXPASY = json.loads((Path(__file__).parent / "data" / "expasy_protparam.json").read_text(encoding="utf-8"))["proteins"]

# human insulin precursor (P01308) and haemoglobin beta (P68871)
INSULIN = EXPASY[0]["sequence"]
HBB = EXPASY[1]["sequence"]


def write(tmp: Path, name: str, text: str) -> Path:
    p = tmp / name
    p.write_text(text, encoding="utf-8")
    return p


def fasta(tmp: Path, name: str, recs: dict) -> Path:
    return write(tmp, name, "".join(f">{k}\n{v}\n" for k, v in recs.items()))
