"""Portable path helpers for Conjecture #111 (Common hippo heavy-chain-only IgG)."""
import os

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CONJ_DIR = os.path.dirname(SCRIPT_DIR)
DATA_DIR = os.path.join(CONJ_DIR, "data")
FIG_DIR = os.path.join(CONJ_DIR, "figures")
RESULTS_DIR = os.path.join(CONJ_DIR, "results")


def get_cache_dir():
    return os.environ.get("C111_CACHE", os.path.join(CONJ_DIR, "cache"))


def resolve_file(filename):
    for d in (DATA_DIR, get_cache_dir(), CONJ_DIR):
        p = os.path.join(d, filename)
        if os.path.exists(p):
            return p
    return os.path.join(get_cache_dir(), filename)
