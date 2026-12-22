"""Portable path and cache resolver for Conjecture #304."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
CACHE_DIR = Path(os.environ.get("C304_CACHE", str(ROOT / ".cache"))).resolve()
CACHE_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
