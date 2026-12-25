"""Portable path resolver for Conjecture #216 scripts.

All scripts share a single external scratch-cache root controlled by C216_CACHE
(defaulting to /tmp/c216_cache). scripts/make_figures.py must never require
C216_CACHE so figures regenerate cleanly from a fresh git checkout.
"""
from pathlib import Path
import os

AUDIT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = AUDIT_DIR / "data"
RESULTS_DIR = AUDIT_DIR / "results"
FIGURES_DIR = AUDIT_DIR / "figures"
CACHE_ROOT = Path(os.environ.get("C216_CACHE", "/tmp/c216_cache")).expanduser()


def pillar_cache(name: str) -> Path:
    p = CACHE_ROOT / name
    p.mkdir(parents=True, exist_ok=True)
    return p
