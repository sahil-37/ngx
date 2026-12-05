"""Project paths. Override the data root with NGX_DATA, the run root with NGX_RUNS."""
from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = Path(os.environ.get("NGX_DATA", ROOT / "data" / "processed"))
RDS = DATA / "rds"
CACHE = DATA / "cache"
RUNS = Path(os.environ.get("NGX_RUNS", ROOT / "runs"))
CONFIGS = ROOT / "configs"
