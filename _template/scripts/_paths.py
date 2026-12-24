"""Portable path resolver for Conjecture #<NN>.

Enforces ONE root cache environment variable (`C<NN>_CACHE`) per audit directory.
All pillar scripts import `pillar_cache("<pillar>")` instead of defining ad-hoc env vars.
"""
from __future__ import annotations

import os
from pathlib import Path

CACHE_ENV = "C<NN>_CACHE"  # Replace <NN> with the conjecture number (e.g., C207_CACHE)

SCRIPT_DIR = Path(__file__).resolve().parent
CONJ_DIR = SCRIPT_DIR.parent
DATA_DIR = CONJ_DIR / "data"
FIG_DIR = CONJ_DIR / "figures"
RESULTS_DIR = CONJ_DIR / "results"


def get_cache_root() -> Path:
    return Path(os.environ.get(CACHE_ENV, CONJ_DIR / "cache")).resolve()


def pillar_cache(name: str) -> Path:
    path = get_cache_root() / name
    path.mkdir(parents=True, exist_ok=True)
    return path
