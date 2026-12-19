#!/usr/bin/env python3
"""Download public RCSB PDB and NCBI GenBank reference files into C68_CACHE.

Populates the ~6.8 MB of external reference structures and genomes needed to
re-run all Conjecture #68 structural, alignment, and RBS scripts locally:
  - 7K00.cif.gz           (RCSB PDB: 2.0 A E. coli 70S ribosome)
  - 7O5H.cif.gz           (RCSB PDB: E. coli 30S-KsgA complex)
  - OZ248351.fna          (NCBI GenBank: Polynucleobacter hahnii ZE-4)
  - LR796341.fna          (NCBI GenBank: empty-site freshwater phage Maltschvirus)
  - CBBGJA010000009.1.fna (NCBI GenBank: GCA_964879565.1 chimeric MAG contig)

Usage:
  python3 conjecture-68-phage-16s/scripts/fetch_cache.py [--cache-dir DIR]
"""
import argparse
import os
import sys
import time
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import get_cache_dir

FILES = [
    ("7K00.cif.gz", "https://files.rcsb.org/download/7K00.cif.gz"),
    ("7O5H.cif.gz", "https://files.rcsb.org/download/7O5H.cif.gz"),
    ("OZ248351.fna", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=OZ248351.1&rettype=fasta&retmode=text"),
    ("LR796341.fna", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=LR796341.1&rettype=fasta&retmode=text"),
    ("CBBGJA010000009.1.fna", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=CBBGJA010000009.1&rettype=fasta&retmode=text"),
]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache-dir", default=get_cache_dir(), help="Destination cache directory")
    ap.add_argument("--force", action="store_true", help="Re-download existing files")
    args = ap.parse_args()

    os.makedirs(args.cache_dir, exist_ok=True)
    for idx, (fname, url) in enumerate(FILES):
        dest = os.path.join(args.cache_dir, fname)
        if os.path.exists(dest) and os.path.getsize(dest) > 0 and not args.force:
            print(f"  [skip] {fname} ({os.path.getsize(dest)/1024:.1f} KB)")
            continue
        if idx > 0 and "ncbi.nlm.nih.gov" in url:
            time.sleep(0.5)
        tmp = dest + ".tmp"
        print(f"  [fetch] {fname} <- {url}", flush=True)
        req = urllib.request.Request(url, headers={"User-Agent": "claude-conjectures-c68/1.0"})
        with urllib.request.urlopen(req, timeout=60) as resp, open(tmp, "wb") as out:
            while True:
                chunk = resp.read(1 << 16)
                if not chunk:
                    break
                out.write(chunk)
        os.replace(tmp, dest)
        print(f"    saved {os.path.getsize(dest)/1024:.1f} KB -> {dest}", flush=True)


if __name__ == "__main__":
    main()
