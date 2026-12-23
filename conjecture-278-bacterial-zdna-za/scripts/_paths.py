"""Portable path helpers for Conjecture #278 (Bacterial Z-alpha-like domains & viral Z-DNA)."""
import os

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CONJ_DIR = os.path.dirname(SCRIPT_DIR)
DATA_DIR = os.path.join(CONJ_DIR, "data")
STRUCT_DIR = os.path.join(DATA_DIR, "structures")
FIG_DIR = os.path.join(CONJ_DIR, "figures")
RESULTS_DIR = os.path.join(CONJ_DIR, "results")


def get_cache_dir():
    return os.environ.get("C278_CACHE", os.path.join(CONJ_DIR, "cache"))


def resolve_file(filename, subdir=None):
    search_dirs = []
    if subdir:
        search_dirs.extend([
            os.path.join(DATA_DIR, subdir),
            os.path.join(get_cache_dir(), subdir),
        ])
    search_dirs.extend([STRUCT_DIR, DATA_DIR, get_cache_dir(), CONJ_DIR])
    for d in search_dirs:
        p = os.path.join(d, filename)
        if os.path.exists(p):
            return p
    return os.path.join(get_cache_dir(), subdir, filename) if subdir else os.path.join(get_cache_dir(), filename)
