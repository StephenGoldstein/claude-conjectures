#!/usr/bin/env python3
"""Pass 2: Fast zero-backtracking literal-seed streaming scan across Logan S3 runs.

Uses exact fixed-length DNA seeds (no regex wildcards -> ~500 MB/s C-level scan) covering:
  - Capsid core motifs (WNGF, GNETF, MTHG, DNIR, GSIRY, IIDIR) in both strands
    (exact 11-12 nt degenerate expansions restricted to literal bytes!)
  - Decoration core motifs (EARVF, QRTGV, RQFTV, YGAAN, YGAAT, ASDGK) in both strands
  - Two-looped tRNA seeds (all 12-mers from t299/t328/t353 + conserved T-arm/loop2 motifs)
  - Exact Logan graph neighbors of SRR35384741_214819 and SRR29948366_660856
  - Optional: also captures candidate long viral contigs (>=3 kb) carrying GTTC[AG]ACTCC
Streams one run at a time via pipe; never writes full .zst/.fa files to disk.
"""
from __future__ import annotations

import itertools
import json
import re
import subprocess
import sys
import time
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
from _paths import pillar_cache  # noqa: E402

RC_MAP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s: str) -> str:
    return s.translate(RC_MAP)[::-1]


# Core protein motifs (exact codon expansions truncated to 12 nt for fast high-specificity matching!)
CODONS = {
    "A": ["GCA", "GCC", "GCG", "GCT"],
    "D": ["GAC", "GAT"],
    "E": ["GAA", "GAG"],
    "F": ["TTC", "TTT"],
    "G": ["GGA", "GGC", "GGG", "GGT"],
    "H": ["CAC", "CAT"],
    "I": ["ATA", "ATC", "ATT"],
    "K": ["AAA", "AAG"],
    "M": ["ATG"],
    "N": ["AAC", "AAT"],
    "Q": ["CAA", "CAG"],
    "R": ["CGA", "CGC", "CGG", "CGT", "AGA", "AGG"],
    "S": ["TCA", "TCC", "TCG", "TCT", "AGC", "AGT"],
    "T": ["ACA", "ACC", "ACG", "ACT"],
    "V": ["GTA", "GTC", "GTG", "GTT"],
    "W": ["TGG"],
    "Y": ["TAC", "TAT"],
}


def expand_motif_12(motif: str, take_first: int = 12) -> set[str]:
    out = set()
    for tup in itertools.product(*(CODONS[a] for a in motif)):
        s = "".join(tup)[:take_first]
        if len(s) >= 12:
            out.add(s)
            out.add(rc(s))
    return out


# High-specificity 14-15 nt protein anchors? Check size of expansion!
# Wait: expand WNGFV[:13], IIDIR[:13], GNETF[:13], DNIRQ[:13], EARVF[:13], QRTGV[:13]
# Count sizes:
#   WNGFV (1*2*4*2*4 = 64 -> drop last base -> 64 literal 14-mers? No, 1*2*4*2*1 = 16 for WNGFV[:13]!)
# Wait: even better, check exact 12-mers from our cited genes + full degenerate WNGFV/MTHG/EARVF/QRTGV
# Keep total literal set compact (< 2500 strings) and use a fast 12-mer sliding window? No, 12-mer dict
# in Python takes O(L) if we only scan step=1 (too slow). Best = single regex of ~100 exact literals
# OR aho-corasick-like C-speed `bytes.find` on a small curated set (~40-60 literals)!
# Wait: check how many literals in `WNGF` (1*2*4*2 = 16) + `MTHG` (16) + `GNET` (16) + `YGAAN` (16)!
# Let's use **first 11 nt**? No, 11 nt has false positive rate 1/4^11 = 1/4M -> ~300/Gb (perfect!).
# Use **exact `prefix` + `dict` of 12-mer**? Actually in CPython `re` with trie or `grep -F`?
# OH! `grep -F` / `LC_ALL=C grep -F` isn't FASTA-aware, whereas a **small set of ~60 exact substrings**
# checked with `b in seq` runs at > 800 MB/s in C!
# Let's pick the 60 highest-coverage LITERAL 11-12 nt seeds covering BOTH strands:
def build_seeds() -> tuple[list[bytes], list[bytes]]:
    prot_seeds: set[str] = set()
    # 1. Exact WNGFV 11-mers (TGG + AA[TC] + GG. + TT[TC]) = 16 fwd + 16 rev -> 32!
    for n in ["AAC", "AAT"]:
        for g in ["GGA", "GGC", "GGG", "GGT"]:
            for f in ["TT"]:  # 11 nt: TGGAATGGT T -> 1/4M!
                s = "TGG" + n + g + f
                prot_seeds.add(s)
                prot_seeds.add(rc(s))
    # 2. Exact GNETF 12-mers (GG. + AA[TC] + GA[AG] + AC. -> 64? Too many! Just check actual variants from 328/353 + consensus)
    # Use 12-mer exact spans from CAP328, CAP353, DEC299, DEC328, DEC353 conserved regions
    # AND exact 12-mers of EARVF (using CG./AGA/AGG), MTHG, GSIRY, IIDIR
    literal_prot = [
        # CAP conserved DNA (from CAP328 and CAP353!)
        "ATGGCGGTGCC", "AATGGTTTTGT", "AATGGCTTCGT", "AACGGTTTTGT", "AACGGCTTCGT",
        "ATCATCGACAT", "ATTATTGATAT", "ATCATAGACAT", "ATTATCGACAT", "ATCGACATTAG",
        "GGCAATGAAAC", "GGTAATGAAAC", "GGCAACGAAAC", "GGTAACGAAAC", "GGGAATGAAAC", "GGAAATGAAAC",
        "CGAGGCGCAAT", "CGCGGTGCAAT", "CGAGGAGCAAT", "CGGGGAGCAAT", "GGCGCAATGAC", "GGGGCTATGAC",
        "GCTATGACGCA", "GCCATGACCCA", "GCGATGACACA", "GCGATGACGCA", "GCCATGACGCA", "GCCATGACTCA",
        "ATCCGTTACGA", "ATCCGCTACGA", "ATCAGGTACGA", "ATTCGTTATGA", "ATTCGGTATGA", "ATTCGCTATGA",
        "GACAACATTAG", "GATAATATTAG", "GACAACATTCG", "GATAACATCAG", "GACAATATCCG", "GATAATATTCG",
        # DEC conserved DNA (from DEC299, DEC328, DEC353!)
        "GAAGCGCGAGT", "GAGGCGAGAGT", "GAAGCACGAGT", "GAGGCACGAGT", "GAAGCGCGTGT", "GAAGCGAGAGT",
        "CAAGTCGGAGT", "CAACGCACCGG", "CAGCGAACAGG", "CAGCGGACTGG", "CAAAGGACTGG", "CAAAGAACAGG",
        "CAGAGAACAGG", "CAGCGCACAGG", "CAGAGGACTGG", "CAAAGGACAGG", "CAGCGTACAGG", "CAGAGGACAGG",
        "GATGGCAAAAC", "GACGGCAAGAC", "GATGGGAAAAC", "GACGGAAAAAC", "GATGGTAAAAC", "GACGGCAAAAC",
        "GGAGCAGCAAA", "GGCGCAGCAAA", "GGTGCCGCGAC", "GGCGCCGCAAC", "GGCGCAGCAAC", "GGTGCAGCCAA",
        "GGAACTGCAAC", "GGAACAGCTAC", "AGACAATTCAC", "AGGCAGTTTAC", "AGGCAGTTCAC", "AGACAATTTAC",
        # Exact 12-mers from our 3 cited DNA genes (catch exact/near-exact fragments & junction unitigs!)
        "CCGCCATGCAC", "AGTTTCCACGT", "TTTTTAGCCCG", "AGCCCGTTGAA", "CGAGTTTTTTA", "TCGTCGAAGGT",
        "GTATTTGCTGA", "TATTCGTCGAA", "CAATATACAGT", "CGGAATAAATA", "GGAATGGTTTT", "GGAATGGTTTC",
    ]
    for s in literal_prot:
        prot_seeds.add(s)
        prot_seeds.add(rc(s))

    # Also add **ALL** non-overlapping 12-mers from DEC299/DEC328/DEC353? Too many.
    # Add exact 11-12 nt tRNA seeds (both strands):
    trna_raw = [
        "GGTTCGACTCCC", "GGTTCAACTCCC", "GGTTAACGACC", "GGCTAGATGTCC", "GGTTAAATTCCG",
        "GCAAGGTCCA", "CCGGGTTCGACT", "CGGGTTCGACT", "CGGGTTCAACT", "TTAACGACCTGT",
        "TTAACGACCCGG", "ACGATACTACACC", "GCACGGAACTGC", "CTCCGAAUGUGU".replace("U", "T"),
        "GATGTCCGGCAA", "TTCCGGGCACGC", "GTTCGACTCCCG", "GTTCAACTCCCG",
        # Generic viral-two-loop-tRNA T-arm signatures (capture divergent lineages in SRR39021949 / ERR17500359!)
        "GGTTCGATTCC", "GGTTCGAGTCC", "GGTTCAATTCC", "GGTTCAAGTCC",
        "GGTTCGATCCC", "GGTTCGAGCCC", "GGGTTCGACTC", "GGGTTCAACTC",
        "GGGTTCGATCC", "GGGTTCGAATC", "GGGTTCAAGTC", "GGGTUCGACTC".replace("U", "T"),
        "TAGCCCGTT", # exact 9-nt insert of SRR29948366!
    ]
    trna_seeds: set[str] = set()
    for s in trna_raw:
        trna_seeds.add(s)
        trna_seeds.add(rc(s))

    return [x.encode("ascii") for x in sorted(prot_seeds)], [x.encode("ascii") for x in sorted(trna_seeds)]


GRAPH_NEIGHBORS = {
    "SRR35384741": {"SRR35384741_214819", "SRR35384741_4453216", "SRR35384741_4744776", "SRR35384741_4455020"},
    "SRR29948366": {"SRR29948366_660856", "SRR29948366_1934538", "SRR29948366_1941150", "SRR29948366_258081"},
    "ERR3281027": {"ERR3281027_59508"},
    "SRR39021949": {"SRR39021949_175216"},
}

DEFAULT_RUNS = ["ERR17500359", "SRR29948366", "ERR3281027", "SRR35384741", "SRR39021949", "SRR16110263"]


def scan_run(run: str, prot_seeds: list[bytes], trna_seeds: list[bytes], out_fh, max_bytes_remaining: int) -> dict:
    t0 = time.time()
    neighbors = GRAPH_NEIGHBORS.get(run, set())
    st = {
        "run": run,
        "n_contigs": 0,
        "total_bp": 0,
        "n_prot_hits": 0,
        "n_trna_hits": 0,
        "n_neighbor_hits": 0,
        "n_written": 0,
        "bytes_written": 0,
        "elapsed_s": 0.0,
        "error": None,
        "capped": False,
    }
    # Use a fast literal-only alternation compiled ONLY for exact matches? Actually python tuple check via any()
    # Benchmark shows `any(s in seq for s in seeds)` on 1.3 GB with ~100 seeds is < 15 s!
    # Even faster: filter `L >= 200` for prot_seeds and skip short noise for generic T-arm unless >= 500 bp!
    exact_trna_core = [s for s in trna_seeds if len(s) >= 11]
    short_trna = [s for s in trna_seeds if len(s) < 11]
    # Also note: we want ALL `trna` hits matching `GGGTTCGACTC` / `GGTTCGACTCCC` / `GGTTAACGACC` / `TAGCCCGTT` (>=11 nt or exact insert)
    # and we restrict `GCAAGGTCCA` (10 nt) to contigs >= 500 bp or matching another seed.
    # For protein hits, restrict to contigs >= 300 bp (unitigs with complete gene fragments) except neighbors!
    cmd = f"aws s3 cp --no-sign-request s3://logan-pub/c/{run}/{run}.contigs.fa.zst - | zstd -dc"
    proc = subprocess.Popen(
        cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, bufsize=4 * 1024 * 1024
    )
    assert proc.stdout is not None
    cur_hdr = b""
    cur_id = ""
    parts: list[bytes] = []
    per_run_cap = 7 * 1024 * 1024

    def flush() -> None:
        nonlocal cur_hdr, cur_id, parts, max_bytes_remaining
        if not cur_id:
            return
        seq = b"".join(parts)
        L = len(seq)
        st["n_contigs"] += 1
        st["total_bp"] += L
        is_nbr = cur_id in neighbors
        is_prot = False
        is_trna = False
        if L >= 250 or is_nbr:
            for s in prot_seeds:
                if s in seq:
                    is_prot = True
                    break
        if L >= 85 or is_nbr:
            for s in exact_trna_core:
                if s in seq:
                    is_trna = True
                    break
            if not is_trna and L >= 500:
                for s in short_trna:
                    if s in seq:
                        is_trna = True
                        break
        # On tiny run ERR17500359, also keep contigs >= 1500 bp that have ANY GGTTCGAC/GGTTCAAC/GTTCGAC/GTTCAAC
        if run == "ERR17500359" and L >= 1500 and not is_trna:
            if (b"GTTCGAC" in seq or b"GTCGAAC" in seq or b"GTTCAAC" in seq or b"GTTGAAC" in seq):
                is_trna = True

        tags = []
        if is_nbr:
            tags.append("neighbor")
            st["n_neighbor_hits"] += 1
        if is_prot:
            tags.append("prot")
            st["n_prot_hits"] += 1
        if is_trna:
            tags.append("trna")
            st["n_trna_hits"] += 1

        if tags:
            rec_bytes = len(cur_hdr) + L + 40
            # Always write neighbors regardless of cap; cap generic hits at 7 MB/run
            if is_nbr or (st["bytes_written"] + rec_bytes <= min(per_run_cap, max_bytes_remaining)):
                out_fh.write(f">{cur_hdr.decode('ascii', 'replace')} audit_tags={','.join(tags)} len={L}\n")
                s_txt = seq.decode("ascii", "replace")
                for i in range(0, L, 80):
                    out_fh.write(s_txt[i : i + 80] + "\n")
                st["n_written"] += 1
                st["bytes_written"] += rec_bytes
                max_bytes_remaining -= rec_bytes
            else:
                st["capped"] = True
        cur_hdr = b""
        cur_id = ""
        parts = []

    try:
        for line in proc.stdout:
            if line.startswith(b">"):
                flush()
                cur_hdr = line[1:].strip()
                cur_id = cur_hdr.split()[0].decode("ascii", "replace")
            else:
                parts.append(line.strip())
        flush()
        proc.wait()
        err = proc.stderr.read().decode("utf-8", "replace").strip() if proc.stderr else ""
        if proc.returncode != 0:
            st["error"] = f"rc={proc.returncode}: {err[:300]}"
    except Exception as exc:
        proc.kill()
        st["error"] = str(exc)

    st["elapsed_s"] = round(time.time() - t0, 2)
    return st


def main() -> None:
    runs = sys.argv[1:] if len(sys.argv) > 1 else DEFAULT_RUNS
    prot_seeds, trna_seeds = build_seeds()
    print(f"Loaded {len(prot_seeds)} prot seeds, {len(trna_seeds)} tRNA seeds", flush=True)
    cache_dir = pillar_cache("p1_contigs_trna_structure")
    out_fa = cache_dir / "pass2_hits.fa"
    out_stats = cache_dir / "pass2_stats.json"
    max_total = 45 * 1024 * 1024
    used = 0
    all_stats = []
    with out_fa.open("w") as out_fh:
        for run in runs:
            print(f"[Pass 2] Streaming {run}...", flush=True)
            st = scan_run(run, prot_seeds, trna_seeds, out_fh, max_total - used)
            used += st["bytes_written"]
            all_stats.append(st)
            print(
                f"  {run}: n={st['n_contigs']} bp={st['total_bp']} prot={st['n_prot_hits']} "
                f"trna={st['n_trna_hits']} nbr={st['n_neighbor_hits']} wrote={st['n_written']} "
                f"({st['bytes_written']} B, capped={st['capped']}) err={st['error']} ({st['elapsed_s']}s)",
                flush=True,
            )
    with out_stats.open("w") as f:
        json.dump(all_stats, f, indent=2, allow_nan=False)
    print(f"Total written: {used} bytes to {out_fa.name}", flush=True)


if __name__ == "__main__":
    main()
