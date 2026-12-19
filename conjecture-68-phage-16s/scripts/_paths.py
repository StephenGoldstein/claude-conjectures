"""Shared portable path resolution for Conjecture #68 scripts.

Checks the archived repository `data/` directory first, then the cache directory
specified by `C68_CACHE` (defaulting to `<conjecture>/cache`).
"""
import os

SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
CONJ_DIR = os.path.dirname(SCRIPTS_DIR)
DATA_DIR = os.path.join(CONJ_DIR, "data")
DEFAULT_CACHE = os.path.join(CONJ_DIR, "cache")


def get_cache_dir() -> str:
    return os.environ.get("C68_CACHE") or DEFAULT_CACHE


def resolve_file(filename: str) -> str:
    """Return path to `filename` in data/ first, then C68_CACHE / cache/."""
    for d in (DATA_DIR, get_cache_dir()):
        p = os.path.join(d, filename)
        if os.path.exists(p):
            return p
    return os.path.join(get_cache_dir(), filename)
