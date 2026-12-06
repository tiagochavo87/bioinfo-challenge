import os
from pathlib import Path

import pytest

os.environ.setdefault("MPLBACKEND", "Agg")
DATA = Path(__file__).resolve().parents[1] / "data"


@pytest.fixture
def data_dir() -> Path:
    return DATA
