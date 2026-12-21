"""Portable path resolver for Conjecture #312 (giant plankton RNA genome) audit scripts."""
from pathlib import Path
import os

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
FIGURES_DIR = ROOT / "figures"
SCRIPTS_DIR = ROOT / "scripts"
STYLE_DIR = ROOT.parent / "style"

CACHE_DIR = Path(os.environ.get("C312_CACHE", str(ROOT / ".cache")))
CACHE_DIR.mkdir(parents=True, exist_ok=True)
DATA_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)
