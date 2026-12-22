"""Portable path and cache resolver for Conjecture #4 (Solirubrobacterales GAA -> 23rd AA)."""
import os
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
CONJ_DIR = SCRIPT_DIR.parent
DATA_DIR = CONJ_DIR / "data"
RESULTS_DIR = CONJ_DIR / "results"
FIG_DIR = CONJ_DIR / "figures"
CACHE_DIR = Path(os.environ.get("C4_CACHE", str(CONJ_DIR / ".cache")))
CACHE_DIR.mkdir(parents=True, exist_ok=True)
