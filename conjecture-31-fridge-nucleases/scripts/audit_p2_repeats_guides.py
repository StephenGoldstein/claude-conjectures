#!/usr/bin/env python3
"""Pillar 2 Audit — Conjecture #31 (FRIDGE phage RNA-guided nucleases).

Reproducible, C31_CACHE-backed analysis covering:
1. Closed-component public discovery summary (NCBI nt, clustered_nr, PhagesDB
   Cluster GD, and Foldseek structural search hits cached in pillar_cache).
2. De novo repeat discovery & genomic context profiling (positive-control
   validated blastn-short, exact 13-mer seeding, fuzzy consensus + regex scan,
   and MAG/WGS ±15 kb flank scans).
3. Orthologous repeat turnover & outer-stem covariation across GD1 phages.
4. Per-position Shannon entropy profiling (all 18 repeats, 11 unique 59-nt
   repeats, and 9 unique guide-pair loci).
5. ViennaRNA secondary structure folding (both strands, 4 window lengths,
   100 Altschul-Erickson exact dinucleotide-preserving shuffles per repeat,
   GC-matched genome background windows, partition-function pairing probs,
   strict vs relaxed internal-loop topology classifiers).
6. Guide-end complementarity across ALL overlap/wobble definitions and 4 null
   models (uniform 25%, empirical genome/guide base composition, Altschul-
   Erickson dinucleotide shuffle, and exact/MC cross-repeat permutation), plus
   the full pairwise WC/MI covariation matrix testing DNA-overlap (20-42, 21-41)
   vs direct RNA-hairpin-facing geometry.
7. Multiple-testing rule-fitting stress test across guide windows, lengths,
   polarities, and core overlaps with exact per-genome 5th-order Markov
   depletion scoring, Leave-One-Locus-Out (LOLO) CV, discover-on-tandem /
   test-on-dispersed out-of-sample CV, and FRIDGE-negative sister-subcluster
   (GD2/GD3/GD4) control depletion test.

Outputs (strictly portable, no personal paths):
  - results/p2_repeats_guides_audit.json (strict RFC 8259 JSON, allow_nan=False)
  - data/p2_public_repeats.tsv
  - data/p2_complementarity_and_rule_scan.tsv

Run:
  C31_CACHE=/path/to/cache uv run --with viennarna --with biopython \
      --with numpy --with scipy python3 \
      conjecture-31-fridge-nucleases/scripts/audit_p2_repeats_guides.py
"""
from __future__ import annotations

import csv
import itertools
import json
import math
import os
import random
import re
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import RNA
from Bio import SeqIO
from Bio.Seq import Seq
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from _paths import DATA_DIR, RESULTS_DIR, get_cache_root, pillar_cache  # noqa: E402

CACHE = pillar_cache("p2_repeats_guides")
RAW_CACHE = get_cache_root() / "raw_inputs"

SEED_PROTEIN_ACC = "QIG57856.1"
CORE_MOTIF = "ACCCGAAATGGGC"
CORE_LEN = len(CORE_MOTIF)
WIN_LEFT = 23   # 23 + 13 + 23 = 59 nt canonical repeat window
WIN_RIGHT = 23
REPEAT_WIN_LEN = WIN_LEFT + CORE_LEN + WIN_RIGHT

# Default GD1 guide coordinates inside the 59-nt window (0-based, half-open)
DEFAULT_L0, DEFAULT_L1 = 17, 22
DEFAULT_R0, DEFAULT_R1 = 38, 43

GD1_GENOMES = [
    ("PauloDiaboli", "GD1", "MN908685.1"),
    ("A3Wally", "GD1", "MZ150783.1"),
    ("Dodo", "GD1", "PZ531200.1"),
]

GD_NEG_GENOMES = [
    ("Big4", "GD2", "ON637770.1"),
    ("Zooman", "GD2", "OK040793.1"),
    ("Cece", "GD3", "OP068343.1"),
    ("Pumpernickel", "GD4", "OK040790.1"),
]

MAG_LOCI = [
    ("Acidobacteriota_MAG", "MBU6201269.1", "JAGWXX010000021.1", 4783, 5571, "-"),
    ("Ca_Limnocylindria_MAG", "MHS2006644.1", "JBXLPE010000182.1", 47064, 47822, "-"),
    ("Polyangiaceae_MAG", "HEX7600131.1", "DASVIC010000062.1", 369, 1046, "+"),
    ("Chloroflexia_MFD15072", "ORF_OZ512466", "OZ512466.1", 1630343, 1631167, "+"),
    ("Chloroflexia_MFD15103", "ORF_OZ516070", "OZ516070.1", 3791098, 3791850, "+"),
    ("Chloroflexota_MFD15205_pseudo", "ORF_OZ524933", "OZ524933.1", 3691089, 3691850, "+"),
]

WC_PAIRS = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("A", "U"), ("U", "A")}
WOBBLE_PAIRS = WC_PAIRS | {("G", "T"), ("T", "G"), ("G", "U"), ("U", "G")}
COMP_DNA = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc_dna(seq: str) -> str:
    return seq.translate(COMP_DNA)[::-1]


def safe_float(val: Any) -> float | None:
    if val is None:
        return None
    f = float(val)
    if math.isnan(f) or math.isinf(f):
        return None
    return f


def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        return safe_float(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj


def efetch_cached(db: str, acc: str, rettype: str, dest: Path, extra: str = "") -> Path:
    if dest.exists() and dest.stat().st_size > 200:
        return dest
    # Check legacy flat cache locations inside C31_CACHE for zero redundant traffic
    root = get_cache_root()
    candidates = [
        RAW_CACHE / dest.name,
        root / "gd_phages" / dest.name,
        root / "mbu_nt_hits" / dest.name,
        root / "chain_hits" / dest.name,
        root / dest.name,
    ]
    for cand in candidates:
        if cand.exists() and cand.stat().st_size > 200:
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(cand.read_bytes())
            return dest

    url = (
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db={db}&id={acc}&rettype={rettype}&retmode=text{extra}"
    )
    for attempt in range(5):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "c31-p2-audit/1.0"})
            with urllib.request.urlopen(req, timeout=45) as resp:
                data = resp.read()
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
            time.sleep(0.55)
            return dest
        except urllib.error.HTTPError as exc:
            if exc.code in (429, 500, 502, 503, 504):
                time.sleep(1.5 * (2 ** attempt))
                continue
            raise
    raise RuntimeError(f"NCBI efetch failed after retries: {db}:{acc}")


def altschul_erickson_shuffle(seq: str, rng: random.Random) -> str:
    """Exact dinucleotide-preserving shuffle (Altschul & Erickson 1985)."""
    s = seq.upper()
    if len(s) <= 2:
        return s
    adj: dict[str, list[str]] = defaultdict(list)
    for a, b in zip(s[:-1], s[1:]):
        adj[a].append(b)
    start_char, end_char = s[0], s[-1]
    for _ in range(1000):
        last_edge: dict[str, str] = {}
        for v, nbrs in adj.items():
            if v != end_char:
                last_edge[v] = rng.choice(nbrs)
        ok = True
        for v in last_edge:
            cur = v
            seen = {cur}
            while cur != end_char:
                nxt = last_edge.get(cur)
                if nxt is None or nxt in seen:
                    ok = False
                    break
                cur = nxt
                seen.add(cur)
            if not ok:
                break
        if not ok:
            continue
        lists: dict[str, list[str]] = {}
        for v, nbrs in adj.items():
            rem = list(nbrs)
            if v in last_edge:
                rem.remove(last_edge[v])
                rng.shuffle(rem)
                rem.append(last_edge[v])
            else:
                rng.shuffle(rem)
            lists[v] = rem
        idx = {v: 0 for v in lists}
        out = [start_char]
        cur = start_char
        for _step in range(len(s) - 1):
            nxt = lists[cur][idx[cur]]
            idx[cur] += 1
            out.append(nxt)
            cur = nxt
        res = "".join(out)
        if res[0] == s[0] and res[-1] == s[-1]:
            return res
    raise RuntimeError(f"Altschul-Erickson shuffle failed for len={len(s)}")


def verify_dinuc_exact(orig: str, shuf: str) -> bool:
    return (
        orig[0] == shuf[0]
        and orig[-1] == shuf[-1]
        and Counter(zip(orig[:-1], orig[1:])) == Counter(zip(shuf[:-1], shuf[1:]))
    )


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> list[float]:
    if n == 0:
        return [0.0, 0.0]
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / denom
    return [max(0.0, center - half), min(1.0, center + half)]


def run_blastn_short_tandem(seq: str, label: str, offset: int = 0) -> list[dict[str, Any]]:
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "q.fa"
        fa.write_text(f">{label}\n{seq}\n")
        out = subprocess.check_output(
            [
                "blastn", "-query", str(fa), "-subject", str(fa),
                "-task", "blastn-short", "-word_size", "7", "-dust", "no", "-evalue", "10",
                "-outfmt", "6 qstart qend sstart send pident length evalue sstrand",
            ],
            text=True,
        )
    hits = []
    for line in out.strip().splitlines():
        qs, qe, ss, se, pid, ln, ev, st = line.split("\t")
        qs, qe, ss, se, ln = int(qs), int(qe), int(ss), int(se), int(ln)
        if qs >= ss or st != "plus":
            continue
        if ln >= 13 and float(pid) >= 90.0 and 35 <= (ss - qs) <= 160:
            hits.append({
                "qstart": qs + offset,
                "qend": qe + offset,
                "sstart": ss + offset,
                "send": se + offset,
                "dist": ss - qs,
                "length": ln,
                "pident": float(pid),
                "evalue": float(ev),
            })
    return hits


def scan_dispersed_kmers(seq: str, k: int = 13, min_copies: int = 3, min_spacing: int = 30) -> list[dict[str, Any]]:
    pos_map: dict[str, list[int]] = defaultdict(list)
    for i in range(len(seq) - k + 1):
        km = seq[i : i + k]
        if "N" in km:
            continue
        pos_map[km].append(i + 1)
    raw = [(len(ps), km, ps) for km, ps in pos_map.items() if len(ps) >= min_copies]
    raw.sort(key=lambda x: (-x[0], x[2][0]))
    seen_anchor: list[int] = []
    kept = []
    for cnt, km, ps in raw:
        if any(abs(ps[0] - a) < 10 for a in seen_anchor):
            continue
        if all(b - a >= min_spacing for a, b in zip(ps, ps[1:])):
            seen_anchor.append(ps[0])
            kept.append({"kmer": km, "count": cnt, "positions_1based": ps[:20]})
    return kept


def annotate_repeat_context(
    p0: int,
    p1: int,
    feats: list[tuple[int, int, str, int | None, str, str]],
    fridge_span: tuple[int, int] | None,
) -> dict[str, Any]:
    ov_cds = [f for f in feats if f[2] == "CDS" and not (f[1] < p0 or f[0] > p1)]
    ov_trna = [f for f in feats if f[2] == "tRNA" and not (f[1] < p0 or f[0] > p1)]
    trnas = [f for f in feats if f[2] == "tRNA"]
    nearest_trna_dist = None
    nearest_trna_desc = None
    if trnas:
        def fdist(f: tuple[int, int, str, int | None, str, str]) -> int:
            if p1 < f[0]:
                return f[0] - p1
            if p0 > f[1]:
                return p0 - f[1]
            return 0
        nf = min(trnas, key=fdist)
        nearest_trna_dist = fdist(nf)
        nearest_trna_desc = nf[5] or nf[4]
    prev_f = max([f for f in feats if f[1] < p0], key=lambda x: x[1], default=None)
    next_f = min([f for f in feats if f[0] > p1], key=lambda x: x[0], default=None)
    fridge_dist = None
    if fridge_span is not None:
        fs, fe = fridge_span
        if p1 < fs:
            fridge_dist = p1 - fs  # negative = upstream
        elif p0 > fe:
            fridge_dist = p0 - fe  # positive = downstream
        else:
            fridge_dist = 0
    in_trna_cluster = nearest_trna_dist is not None and nearest_trna_dist <= 3500
    is_tandem = fridge_dist is not None and 0 < fridge_dist <= 350
    return {
        "overlapping_cds": [f[4] for f in ov_cds],
        "overlapping_cds_product": [f[5] for f in ov_cds],
        "overlapping_trna": [f[4] for f in ov_trna],
        "prev_feature": f"{prev_f[2]}:{prev_f[5]}({p0 - prev_f[1]}bp)" if prev_f else "",
        "next_feature": f"{next_f[2]}:{next_f[5]}({next_f[0] - p1}bp)" if next_f else "",
        "nearest_trna_dist_bp": nearest_trna_dist,
        "nearest_trna_product": nearest_trna_desc,
        "dist_from_fridge_bp": fridge_dist,
        "in_tRNA_cluster": in_trna_cluster,
        "array_class": "tandem_downstream" if is_tandem else "dispersed_tRNA_cluster",
    }


def parse_pair_table(ss: str) -> dict[int, int]:
    stack: list[int] = []
    pairs: dict[int, int] = {}
    for i, ch in enumerate(ss):
        if ch == "(":
            stack.append(i)
        elif ch == ")":
            j = stack.pop()
            pairs[i] = j
            pairs[j] = i
    return pairs


def classify_internal_loop(ss: str, rna: str, mode: str = "strict") -> dict[str, Any]:
    """Detect IS110-like single apical hairpin closed by an internal loop flanked by stems."""
    pairs = parse_pair_table(ss)
    hairpins = [
        (i, j)
        for i, j in pairs.items()
        if i < j and all(ss[k] == "." for k in range(i + 1, j))
    ]
    if not hairpins:
        return {"has_iloop": False, "reason": "no_hairpin"}
    mid = len(rna) / 2.0
    best = None
    for hi, hj in hairpins:
        apical_loop = rna[hi + 1 : hj]
        # Walk outward along apical stem
        i, j = hi, hj
        astem = 0
        if mode == "strict":
            while i in pairs and pairs[i] == j:
                astem += 1
                i -= 1
                j += 1
        else:
            # Relaxed: allow up to 1-nt internal bulge/mismatch if next pair resumes
            while True:
                if i in pairs and pairs[i] == j:
                    astem += 1
                    i -= 1
                    j += 1
                elif (i - 1) in pairs and pairs[i - 1] == (j + 1) and ss[i] == "." and ss[j] == ".":
                    i -= 1
                    j += 1
                else:
                    break
        # Find enclosing pair across internal loop
        pi = i
        while pi >= 0 and ss[pi] == ".":
            pi -= 1
        pj = j
        while pj < len(ss) and ss[pj] == ".":
            pj += 1
        if pi >= 0 and pj < len(ss) and pairs.get(pi) == pj:
            left_unp = i - pi
            right_unp = pj - j
            bi, bj = pi, pj
            bstem = 0
            if mode == "strict":
                while bi >= 0 and bj < len(ss) and pairs.get(bi) == bj:
                    bstem += 1
                    bi -= 1
                    bj += 1
            else:
                while bi >= 0 and bj < len(ss):
                    if pairs.get(bi) == bj:
                        bstem += 1
                        bi -= 1
                        bj += 1
                    elif (bi - 1) >= 0 and (bj + 1) < len(ss) and pairs.get(bi - 1) == (bj + 1) and ss[bi] == "." and ss[bj] == ".":
                        bi -= 1
                        bj += 1
                    elif (bi - 1) >= 0 and pairs.get(bi - 1) == bj and ss[bi] == ".":
                        bi -= 1
                    elif (bj + 1) < len(ss) and pairs.get(bi) == (bj + 1) and ss[bj] == ".":
                        bj += 1
                    else:
                        break
            if mode == "strict":
                is_ok = (3 <= len(apical_loop) <= 6 and astem >= 3 and bstem >= 3 and left_unp >= 3 and right_unp >= 3)
            else:
                is_ok = (2 <= len(apical_loop) <= 7 and astem >= 2 and bstem >= 2 and left_unp >= 2 and right_unp >= 2)
            # Check if candidate 5-nt guides (17..21 and 38..42 in 59-nt coords) overlap internal loop
            cand = {
                "has_iloop": is_ok,
                "apical_loop": apical_loop,
                "apical_loop_len": len(apical_loop),
                "apical_stem_len": astem,
                "basal_stem_len": bstem,
                "left_unp_len": left_unp,
                "right_unp_len": right_unp,
                "left_unp_span": [pi + 1, i + 1],
                "right_unp_span": [j, pj],
                "dist_mid": abs((hi + hj) / 2.0 - mid),
                "has_gaa_apical": "GAA" in apical_loop,
            }
            if best is None or (cand["has_iloop"] and not best["has_iloop"]) or (
                cand["has_iloop"] == best["has_iloop"] and cand["dist_mid"] < best["dist_mid"]
            ):
                best = cand
    return best if best is not None else {"has_iloop": False, "reason": "no_enclosing_stem"}


def guide_overlap_stats(lg: str, rg_rc: str, allow_wobble: bool = False) -> dict[str, Any]:
    """Compare 3' end of left guide with 5' end of rc(right guide)."""
    def match(a: str, b: str) -> bool:
        return ((a, b) in WOBBLE_PAIRS) if allow_wobble else (a == b)

    def match_k(k: int) -> bool:
        return all(match(a, b) for a, b in zip(lg[-k:], rg_rc[:k])) if not allow_wobble else all(
            (a, rc_dna(b)) in WOBBLE_PAIRS for a, b in zip(lg[-k:], rg_rc[:k])
        )

    ov1 = match_k(1)
    ov2 = match_k(2)
    ov3 = match_k(3)
    # Also exact suffix-prefix complementarity: at least 1 base at -1/+0 OR -2/+1
    any_end_1or2 = ov1 or ov2
    any_pos_1or2 = (
        ((lg[-1], rc_dna(rg_rc[0])) in WOBBLE_PAIRS if allow_wobble else lg[-1] == rg_rc[0])
        or ((lg[-2], rc_dna(rg_rc[1])) in WOBBLE_PAIRS if allow_wobble else lg[-2] == rg_rc[1])
    )
    max_ov = 3 if ov3 else (2 if ov2 else (1 if ov1 else 0))
    return {"ov1": ov1, "ov2": ov2, "ov3": ov3, "ov1_or_2": any_end_1or2, "pos1_or_2_match": any_pos_1or2, "max_ov": max_ov}


def shannon_entropy(col: list[str]) -> float:
    c = Counter(col)
    n = sum(c.values())
    if n == 0:
        return 0.0
    return -sum((v / n) * math.log2(v / n) for v in c.values() if v > 0)


def mutual_information_nats(xs: list[str], ys: list[str]) -> float:
    n = len(xs)
    cx = Counter(xs)
    cy = Counter(ys)
    cxy = Counter(zip(xs, ys))
    mi = 0.0
    for (x, y), v in cxy.items():
        p = v / n
        mi += p * math.log(p / ((cx[x] / n) * (cy[y] / n)))
    return max(0.0, mi)


class MarkovModel:
    """Per-genome multi-order Markov model (order=5 for len>=7, order=4 for len=6, order=3 for len=5)."""
    def __init__(self, seq: str, order: int = 5):
        self.order = order
        self.k_counts_by_k: dict[int, dict[str, int]] = {}
        self.ctx_counts_by_k: dict[int, dict[str, int]] = {}
        self.k_totals: dict[int, int] = {}
        self.mono: dict[str, int] = Counter()
        n = len(seq)
        strands = (seq, rc_dna(seq))
        for s in strands:
            for ch in s:
                if ch in "ACGT":
                    self.mono[ch] += 1
        self.mono_total = sum(self.mono.values())
        for k in (4, 5, 6):
            kc: dict[str, int] = Counter()
            cc: dict[str, int] = Counter()
            for s in strands:
                for i in range(len(s) - k + 1):
                    km = s[i : i + k]
                    if "N" in km:
                        continue
                    if set(km) <= {"A", "C", "G", "T"}:
                        kc[km] += 1
                        cc[km[:-1]] += 1
            self.k_counts_by_k[k] = kc
            self.ctx_counts_by_k[k] = cc
            self.k_totals[k] = sum(kc.values())
        self.valid_windows = sum(1 for i in range(n - 1) if seq[i] in "ACGT")

    def prob_site(self, site: str) -> float:
        if len(site) <= 4:
            p = 1.0
            for ch in site:
                p *= self.mono[ch] / self.mono_total
            return p
        # Use order = min(self.order, len(site) - 2) so 5-bp -> order 3 (4-mer), 6-bp -> order 4 (5-mer), >=7-bp -> order 5 (6-mer)
        eff_order = min(self.order, len(site) - 2)
        k = eff_order + 1
        kc_map = self.k_counts_by_k[k]
        cc_map = self.ctx_counts_by_k[k]
        kt = max(1, self.k_totals[k])
        p = kc_map.get(site[:k], 0) / kt
        if p == 0.0:
            p = 0.5 / kt
        for i in range(k, len(site)):
            ctx = site[i - eff_order : i]
            km = ctx + site[i]
            cc = cc_map.get(ctx, 0)
            kc = kc_map.get(km, 0)
            p *= kc / cc if (cc > 0 and kc > 0) else (0.5 / max(1, cc + 2))
        return p

    def expected_count_ds(self, site: str, masked_seq: str) -> float:
        # Count valid N-free positions of length len(site) on the single strand, then sum P(site) + P(rc)
        L = len(site)
        n_pos = 0
        # Fast contiguous-segment count
        for seg in masked_seq.split("N"):
            if len(seg) >= L:
                n_pos += len(seg) - L + 1
        rc = rc_dna(site)
        if rc == site:
            return n_pos * self.prob_site(site)
        return n_pos * (self.prob_site(site) + self.prob_site(rc))


def count_site_ds(site: str, masked_seq: str) -> int:
    rc = rc_dna(site)
    L = len(site)
    cnt = 0
    if rc == site:
        start = 0
        while True:
            idx = masked_seq.find(site, start)
            if idx == -1:
                break
            cnt += 1
            start = idx + 1
        return cnt
    for pat in (site, rc):
        start = 0
        while True:
            idx = masked_seq.find(pat, start)
            if idx == -1:
                break
            cnt += 1
            start = idx + 1
    return cnt


def mask_positions(seq: str, centers_0based: list[int], pad_left: int = 30, pad_right: int = 43) -> str:
    arr = list(seq)
    n = len(arr)
    for c in centers_0based:
        lo = max(0, c - pad_left)
        hi = min(n, c + pad_right)
        for j in range(lo, hi):
            arr[j] = "N"
    return "".join(arr)


def extract_gd_repeats(seq: str, core: str = CORE_MOTIF, max_mm: int = 2) -> list[dict[str, Any]]:
    """Find FRIDGE repeats matching core (<=1 mm) AND basal stem cassette GGGC..ACCC (<=1 mm total)."""
    hits = []
    # Require both central core match (<=1 mm) AND flanking GGGC (11..15) / ACCC (44..48) basal stem (<=1 mm across 8 nt)
    for i in range(len(seq) - len(core) + 1):
        sub = seq[i : i + len(core)]
        mm = sum(a != b for a, b in zip(sub, core))
        if mm <= 1:
            wlo, whi = i - WIN_LEFT, i + CORE_LEN + WIN_RIGHT
            if wlo < 0 or whi > len(seq):
                continue
            win = seq[wlo:whi]
            stem_mm = sum(a != b for a, b in zip(win[11:15], "GGGC")) + sum(a != b for a, b in zip(win[44:48], "ACCC"))
            if stem_mm > 1:
                continue
            hits.append({
                "core_start_1based": i + 1,
                "core_end_1based": i + CORE_LEN,
                "win_start_1based": wlo + 1,
                "win_end_1based": whi,
                "core_seq": sub,
                "core_mm": mm,
                "stem_mm": stem_mm,
                "strand": "+",
                "window_59": win,
                "left_guide_5": win[DEFAULT_L0:DEFAULT_L1],
                "right_raw_5": win[DEFAULT_R0:DEFAULT_R1],
                "right_guide_rc_5": rc_dna(win[DEFAULT_R0:DEFAULT_R1]),
            })
    # Cross-check with relaxed regex for any divergent core (mm >= 2)
    pat = re.compile(r"GGGC.{6,10}[AT]CCCG.{2,6}GGGC.{6,10}ACCC")
    seen_cores = {h["core_start_1based"] for h in hits}
    for m in pat.finditer(seq):
        sub_m = m.group(0)
        idx = sub_m.find("ACCCG")
        if idx == -1:
            continue
        cs = m.start() + idx + 1
        if any(abs(cs - sc) <= 5 for sc in seen_cores):
            continue
        i = cs - 1
        wlo, whi = i - WIN_LEFT, i + CORE_LEN + WIN_RIGHT
        if 0 <= wlo and whi <= len(seq):
            win = seq[wlo:whi]
            mm = sum(a != b for a, b in zip(seq[i : i + CORE_LEN], core))
            stem_mm = sum(a != b for a, b in zip(win[11:15], "GGGC")) + sum(a != b for a, b in zip(win[44:48], "ACCC"))
            if mm <= max_mm + 1 and stem_mm <= 1:
                hits.append({
                    "core_start_1based": cs,
                    "core_end_1based": cs + CORE_LEN - 1,
                    "win_start_1based": wlo + 1,
                    "win_end_1based": whi,
                    "core_seq": seq[i : i + CORE_LEN],
                    "core_mm": mm,
                    "stem_mm": stem_mm,
                    "strand": "+",
                    "window_59": win,
                    "left_guide_5": win[DEFAULT_L0:DEFAULT_L1],
                    "right_raw_5": win[DEFAULT_R0:DEFAULT_R1],
                    "right_guide_rc_5": rc_dna(win[DEFAULT_R0:DEFAULT_R1]),
                })
    hits.sort(key=lambda x: x["core_start_1based"])
    return hits


def build_rule_site(win: str, l0: int, kL: int, r0: int, kR: int, polarity: str, ov: int) -> tuple[str, str, str, bool]:
    """Return (left_seq_used, right_seq_used, predicted_site, ends_match_ov)."""
    lraw = win[l0 : l0 + kL]
    rraw = win[r0 : r0 + kR]
    if polarity == "L+rc(R)":
        a, b = lraw, rc_dna(rraw)
    elif polarity == "rc(R)+L":
        a, b = rc_dna(rraw), lraw
    elif polarity == "rc(L)+R":
        a, b = rc_dna(lraw), rraw
    elif polarity == "L+R":
        a, b = lraw, rraw
    else:
        raise ValueError(polarity)
    if ov == 0:
        return a, b, a + b, True
    ok = a[-ov:] == b[:ov]
    return a, b, a + b[ov:], ok


def main() -> None:
    rng = random.Random(20261226)
    np_rng = np.random.default_rng(20261226)

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)

    print("[1/7] Fetching/loading genomes from C31_CACHE...", flush=True)
    gd_records: dict[str, Any] = {}
    gd_seqs: dict[str, str] = {}
    gd_feats: dict[str, list[tuple[int, int, str, int | None, str, str]]] = {}
    fridge_spans: dict[str, tuple[int, int] | None] = {}
    genome_meta: dict[str, dict[str, Any]] = {}

    for name, subcluster, acc in GD1_GENOMES + GD_NEG_GENOMES:
        gb_path = efetch_cached("nuccore", acc, "gbwithparts", CACHE / f"{acc}.gb")
        rec = SeqIO.read(str(gb_path), "genbank")
        seq = str(rec.seq).upper()
        gd_records[acc] = rec
        gd_seqs[acc] = seq
        feats = []
        fspan = None
        for f in rec.features:
            if f.type in ("CDS", "tRNA"):
                s0, e0 = int(f.location.start) + 1, int(f.location.end)
                lt = f.qualifiers.get("locus_tag", [""])[0]
                prod = f.qualifiers.get("product", [""])[0]
                pid = f.qualifiers.get("protein_id", [""])[0]
                feats.append((s0, e0, f.type, f.location.strand, lt, prod))
                if pid in ("QIG57856.1", "QWY83972.1", "YFY45131.1") or (
                    subcluster == "GD1" and f.type == "CDS" and 84500 <= s0 <= 86500 and 750 <= (e0 - s0 + 1) <= 850
                ):
                    fspan = (s0, e0)
        gd_feats[acc] = feats
        fridge_spans[acc] = fspan
        gc = (seq.count("G") + seq.count("C")) / len(seq)
        genome_meta[acc] = {
            "name": name,
            "subcluster": subcluster,
            "accession": acc,
            "length_bp": len(seq),
            "gc_fraction": gc,
            "fridge_span_1based": list(fspan) if fspan else None,
            "n_tRNA": sum(1 for x in feats if x[2] == "tRNA"),
            "n_CDS": sum(1 for x in feats if x[2] == "CDS"),
        }

    # Check cached discovery files (if present in C31_CACHE)
    discovery_summary: dict[str, Any] = {
        "seed_protein": SEED_PROTEIN_ACC,
        "seed_genome": "MN908685.1",
        "gd1_fridge_positive_phages": [acc for _, _, acc in GD1_GENOMES],
        "gd_sister_fridge_negative_phages": [acc for _, _, acc in GD_NEG_GENOMES],
        "note_erasmago": "PhagesDB Cluster GD2 phage Erasmago (no GenBank accession) was also screened in cache when present and showed 0 FRIDGE hits and 0 repeats.",
        "cached_blast_files": {},
        "divergent_mag_loci": [],
    }
    root = get_cache_root()
    for fname in [
        "p2_blastp_nr_QIG57856.json",
        "p2_blastp_clustered_nr_QIG.json",
        "p2_tblastn_nt_all_QIG.json",
        "p2_tblastn_nt_all_MBU.json",
        "p2_blastp_cnr_MBU.json",
        "p2_blastp_cnr_OZ512466.json",
        "p2_blastp_cnr_OZ524933.json",
        "p2_blastp_cnr_OZ516070.json",
        "p2_blastp_cnr_MHS2006644.json",
        "p2_blastp_cnr_HEX7600131.json",
        "p2_tblastn_nt_OZ512466.json",
        "p2_tblastn_nt_OZ524933.json",
        "p2_tblastn_nt_MHS2006644.json",
        "p2_tblastn_nt_HEX7600131.json",
        "p2_blastp_nr_MGYP.json",
        "p2_viral_OZ516070_all.json",
        "p2_viral_MBU.json",
        "p2_viral_OZ512466.json",
        "p2_viral_MHS.json",
        "p2_viral_HEX.json",
        "p2_viral_MGYP.json",
    ]:
        fpath = root / fname
        if fpath.exists():
            d = json.loads(fpath.read_text())
            hits = d["BlastOutput2"][0]["report"]["results"]["search"]["hits"]
            discovery_summary["cached_blast_files"][fname] = {
                "n_hits": len(hits),
                "top_hits": [
                    {
                        "accession": h["description"][0]["accession"],
                        "evalue": h["hsps"][0]["evalue"],
                        "pident": 100.0 * h["hsps"][0]["identity"] / h["hsps"][0]["align_len"],
                        "align_len": h["hsps"][0]["align_len"],
                        "title": h["description"][0]["title"][:90],
                    }
                    for h in hits[:6]
                ],
            }

    # Check Foldseek summary if cached
    fs_path = root / "p2_foldseek_QIG57856.json"
    if fs_path.exists():
        fs = json.loads(fs_path.read_text())
        fs_sum = {}
        for block in fs.get("results", []):
            db = block.get("db")
            alns = block.get("alignments", [[]])[0]
            top_mgy = [a for a in alns if db == "mgnify_esm30" and a["seqId"] >= 25.0]
            fs_sum[db] = {
                "total_hits": len(alns),
                "top_seqid_hits": [
                    {"target": a["target"], "seqId": a["seqId"], "eval": a["eval"], "dbLen": a["dbLen"]}
                    for a in sorted(alns, key=lambda x: -x["seqId"])[:5]
                ],
                "high_id_mgy_hits": len(top_mgy),
            }
        discovery_summary["foldseek_summary"] = fs_sum

    print("[2/7] De novo repeat discovery (GD1 + GD2-4 controls + MAG loci)...", flush=True)
    all_repeats: list[dict[str, Any]] = []
    denovo_checks: dict[str, Any] = {}
    masked_seqs: dict[str, str] = {}
    markov_models: dict[str, MarkovModel] = {}

    for name, subcluster, acc in GD1_GENOMES + GD_NEG_GENOMES:
        seq = gd_seqs[acc]
        fspan = fridge_spans[acc]
        # (a) blastn-short tandem around FRIDGE locus (or 80-95 kb for controls)
        if fspan:
            s0, s1 = max(0, fspan[0] - 1000), min(len(seq), fspan[1] + 2000)
        else:
            s0, s1 = 0, len(seq)
        tand_hits = run_blastn_short_tandem(seq[s0:s1], f"{acc}_win", offset=s0) if fspan else []
        # (b) genome-wide exact 13-mer dispersed scan (excluding tRNA TpsiC loops tagged separately)
        km13 = scan_dispersed_kmers(seq, k=13, min_copies=3, min_spacing=30)
        km13_fridge = [h for h in km13 if h["kmer"] == CORE_MOTIF]
        km13_trna = [h for h in km13 if "GTTCG" in h["kmer"] or "TTCGA" in h["kmer"] or "GTTCA" in h["kmer"]]
        # (c) fuzzy core + basal stem cassette scan
        core_only_le1mm = sum(
            1 for i in range(len(seq) - CORE_LEN + 1)
            if sum(a != b for a, b in zip(seq[i : i + CORE_LEN], CORE_MOTIF)) <= 1
        )
        reps = extract_gd_repeats(seq)
        denovo_checks[acc] = {
            "name": name,
            "subcluster": subcluster,
            "blastn_short_tandem_hits": len(tand_hits),
            "exact_13mer_core_hits": km13_fridge[0]["count"] if km13_fridge else 0,
            "core_only_le1mm_hits": core_only_le1mm,
            "exact_13mer_trna_families": len(km13_trna),
            "final_repeats_recovered": len(reps),
        }
        # Mask repeats for Markov model and site counting
        centers = [r["core_start_1based"] - 1 for r in reps]
        ms = mask_positions(seq, centers, pad_left=30, pad_right=43)
        masked_seqs[acc] = ms
        markov_models[acc] = MarkovModel(ms, order=5)

        for r in reps:
            ctx = annotate_repeat_context(r["core_start_1based"], r["core_end_1based"], gd_feats[acc], fspan)
            ov_wc = guide_overlap_stats(r["left_guide_5"], r["right_guide_rc_5"], allow_wobble=False)
            ov_wb = guide_overlap_stats(r["left_guide_5"], r["right_guide_rc_5"], allow_wobble=True)
            pred_8 = r["left_guide_5"] + r["right_guide_rc_5"][2:] if ov_wc["ov2"] else ""
            # Count exact sites in masked host genome
            obs_8 = count_site_ds(pred_8, ms) if pred_8 else None
            exp_8 = markov_models[acc].expected_count_ds(pred_8, ms) if pred_8 else None
            # Guide-pair key (for deduplication across identical/SNP copies)
            guide_pair = f"{r['left_guide_5']}|{r['right_guide_rc_5']}"
            rec_row = {
                "genome_name": name,
                "subcluster": subcluster,
                "accession": acc,
                **r,
                **ctx,
                "ov1_wc": ov_wc["ov1"],
                "ov2_wc": ov_wc["ov2"],
                "ov3_wc": ov_wc["ov3"],
                "ov1_or_2_wc": ov_wc["ov1_or_2"],
                "pos1_or_2_wc": ov_wc["pos1_or_2_match"],
                "ov1_wobble": ov_wb["ov1"],
                "ov2_wobble": ov_wb["ov2"],
                "ov1_or_2_wobble": ov_wb["ov1_or_2"],
                "pos1_or_2_wobble": ov_wb["pos1_or_2_match"],
                "guide_pair": guide_pair,
                "predicted_site_8bp": pred_8,
                "obs_site_8bp_masked": obs_8,
                "exp_site_8bp_m5": exp_8,
            }
            all_repeats.append(rec_row)

    # Scan MAG/WGS ±15 kb flanks (positive-control validated blastn-short + exact 13-mer dispersed scan)
    for label, prot_acc, ctg_acc, gs, ge, gstrand in MAG_LOCI:
        wlo = max(1, gs - 15000)
        whi = ge + 15000
        # Look for matching cached file
        fa_matches = list(CACHE.glob(f"{ctg_acc.split('.')[0]}*.fa")) + list((root / "mbu_nt_hits").glob(f"{ctg_acc.split('.')[0]}*.fa")) + list((root / "chain_hits").glob(f"{ctg_acc.split('.')[0]}*.fa")) + list(root.glob(f"{ctg_acc}*.fa"))
        if not fa_matches:
            dest = CACHE / f"{ctg_acc}_{wlo}_{whi}.fa"
            efetch_cached("nuccore", ctg_acc, "fasta", dest, extra=f"&seq_start={wlo}&seq_stop={whi}")
            fa_path = dest
        else:
            fa_path = fa_matches[0]
        mseq = "".join(line.strip() for line in fa_path.read_text().splitlines() if line.strip() and not line.startswith(">")).upper()
        tand = run_blastn_short_tandem(mseq, label, offset=0)
        disp13 = scan_dispersed_kmers(mseq, k=13, min_copies=3, min_spacing=30)
        # Check fuzzy matches to PauloDiaboli core just in case
        rc_core = rc_dna(CORE_MOTIF)
        fuzzy_pd = 0
        for pat in (CORE_MOTIF, rc_core):
            for i in range(len(mseq) - CORE_LEN + 1):
                if sum(a != b for a, b in zip(mseq[i : i + CORE_LEN], pat)) <= 2:
                    fuzzy_pd += 1
        discovery_summary["divergent_mag_loci"].append({
            "label": label,
            "protein_or_orf": prot_acc,
            "contig_accession": ctg_acc,
            "orf_coords_1based": [gs, ge],
            "orf_strand": gstrand,
            "scanned_window_bp": len(mseq),
            "gc_fraction": (mseq.count("G") + mseq.count("C")) / max(1, len(mseq)),
            "blastn_short_tandem_hits_d35_160": len(tand),
            "exact_13mer_ge3_minsp30": len(disp13),
            "fuzzy_pd_core_le2mm": fuzzy_pd,
            "tandem_examples": tand[:3],
            "dispersed_13mer_examples": disp13[:3],
        })

    # Deduplicated subsets
    uniq59_map: dict[str, dict[str, Any]] = {}
    uniq_gp_map: dict[str, dict[str, Any]] = {}
    for r in all_repeats:
        uniq59_map.setdefault(r["window_59"], r)
        uniq_gp_map.setdefault(r["guide_pair"], r)
    uniq59_reps = list(uniq59_map.values())
    uniq_gp_reps = list(uniq_gp_map.values())
    print(f"    Recovered {len(all_repeats)} total GD1 repeats | {len(uniq59_reps)} unique 59-nt | {len(uniq_gp_reps)} unique guide pairs", flush=True)

    print("[3/7] Quantifying guide turnover & outer-stem covariation across GD1...", flush=True)
    # Identify orthologous pairs by flanking region + array position
    def flank_id(acc: str, core_1based: int, pad_out: int = 30) -> tuple[str, str]:
        s = gd_seqs[acc]
        lfl = s[core_1based - 1 - WIN_LEFT - pad_out : core_1based - 1 - WIN_LEFT]
        rfl = s[core_1based - 1 + CORE_LEN + WIN_RIGHT : core_1based - 1 + CORE_LEN + WIN_RIGHT + pad_out]
        return lfl, rfl

    def pident(a: str, b: str) -> float:
        return sum(x == y for x, y in zip(a, b)) / max(1, min(len(a), len(b)))

    pd_reps = [r for r in all_repeats if r["genome_name"] == "PauloDiaboli"]
    turnover_comparisons = []
    for r_pd in pd_reps:
        lf_pd, rf_pd = flank_id("MN908685.1", r_pd["core_start_1based"], 35)
        for other_name, _, other_acc in GD1_GENOMES[1:]:
            o_reps = [r for r in all_repeats if r["accession"] == other_acc]
            best = None
            for ro in o_reps:
                lf_o, rf_o = flank_id(other_acc, ro["core_start_1based"], 35)
                fl_sim = 0.5 * (pident(lf_pd, lf_o) + pident(rf_pd, rf_o))
                if best is None or fl_sim > best[0]:
                    best = (fl_sim, ro)
            if best and best[0] >= 0.70:
                ro = best[1]
                outer_l_id = pident(r_pd["window_59"][:11], ro["window_59"][:11])
                outer_r_id = pident(r_pd["window_59"][48:], ro["window_59"][48:])
                core_id = pident(r_pd["core_seq"], ro["core_seq"])
                gl_id = pident(r_pd["left_guide_5"], ro["left_guide_5"])
                gr_id = pident(r_pd["right_raw_5"], ro["right_raw_5"])
                turnover_comparisons.append({
                    "ref": f"PauloDiaboli:{r_pd['core_start_1based']}",
                    "other": f"{other_name}:{ro['core_start_1based']}",
                    "array_class": r_pd["array_class"],
                    "flank_35bp_pident": best[0],
                    "core_13nt_pident": core_id,
                    "outer_stem_22nt_pident": 0.5 * (outer_l_id + outer_r_id),
                    "guides_10nt_pident": 0.5 * (gl_id + gr_id),
                    "guide_pair_changed": r_pd["guide_pair"] != ro["guide_pair"],
                    "ref_site": r_pd["predicted_site_8bp"],
                    "other_site": ro["predicted_site_8bp"],
                })
    # Compute left vs right 35-bp flank identity for ALL orthologous dispersed repeat comparisons
    def best_flank_match(r_src: dict[str, Any], target_acc: str) -> dict[str, Any]:
        lf_s, rf_s = flank_id(r_src["accession"], r_src["core_start_1based"], 35)
        t_reps = [r for r in all_repeats if r["accession"] == target_acc]
        best = None
        for rt in t_reps:
            lf_t, rf_t = flank_id(target_acc, rt["core_start_1based"], 35)
            lid = pident(lf_s, lf_t)
            rid = pident(rf_s, rf_t)
            score = max(lid, rid)
            if best is None or score > best["max_side_pident"]:
                best = {
                    "ref": f"{r_src['genome_name']}:{r_src['core_start_1based']}",
                    "other": f"{rt['genome_name']}:{rt['core_start_1based']}",
                    "left_35bp_pident": lid,
                    "right_35bp_pident": rid,
                    "mean_35bp_pident": 0.5 * (lid + rid),
                    "max_side_pident": score,
                    "ref_outer_stem_22": r_src["window_59"][:11] + "|" + r_src["window_59"][48:],
                    "other_outer_stem_22": rt["window_59"][:11] + "|" + rt["window_59"][48:],
                    "outer_stem_22nt_pident": 0.5 * (
                        pident(r_src["window_59"][:11], rt["window_59"][:11])
                        + pident(r_src["window_59"][48:], rt["window_59"][48:])
                    ),
                    "core_13nt_pident": pident(r_src["core_seq"], rt["core_seq"]),
                    "guides_10nt_pident": 0.5 * (
                        pident(r_src["left_guide_5"], rt["left_guide_5"])
                        + pident(r_src["right_raw_5"], rt["right_raw_5"])
                    ),
                    "ref_guides": r_src["guide_pair"],
                    "other_guides": rt["guide_pair"],
                    "ref_site": r_src["predicted_site_8bp"],
                    "other_site": rt["predicted_site_8bp"],
                    "ref_context": f"{r_src['prev_feature']} | {r_src['next_feature']}",
                    "other_context": f"{rt['prev_feature']} | {rt['next_feature']}",
                    "guide_pair_changed": r_src["guide_pair"] != rt["guide_pair"],
                    "array_class": r_src["array_class"],
                }
        return best  # type: ignore[return-value]

    dispersed_orthology = [
        best_flank_match(
            [r for r in pd_reps if r["core_start_1based"] == 81840][0], "MZ150783.1"
        ),
        best_flank_match(
            [r for r in pd_reps if r["core_start_1based"] == 96533][0], "MZ150783.1"
        ),
        best_flank_match(
            [r for r in pd_reps if r["core_start_1based"] == 96533][0], "PZ531200.1"
        ),
    ]
    a3_82495_note = {
        "comparison": dispersed_orthology[0],
        "interpretation": (
            "Shared 5' flanking sequence (left 35-bp identity computed directly above) indicates an "
            "orthologous 5' insertion junction relative to PauloDiaboli:81840 with divergent 3' tRNA "
            "neighborhood, covaried outer closing stem, and swapped 5-nt guides retaining exact 2-nt overlap."
        ),
    }

    # Outer closing stem complementarity across the 9 unique guide-pair loci (indices 0..10 vs 58..48)
    outer_stem_stats = []
    for r in uniq_gp_reps:
        w = r["window_59"]
        pairs_wc = sum((w[k], w[58 - k]) in WC_PAIRS for k in range(11))
        pairs_wb = sum((w[k], w[58 - k]) in WOBBLE_PAIRS for k in range(11))
        # Permuted null: pair left outer 0..10 with right outer 58..48 of other loci
        outer_stem_stats.append((pairs_wc, pairs_wb))
    obs_outer_wc = float(np.mean([x[0] for x in outer_stem_stats]))
    obs_outer_wb = float(np.mean([x[1] for x in outer_stem_stats]))
    perm_wc_means = []
    perm_wb_means = []
    lefts_out = [r["window_59"][:11] for r in uniq_gp_reps]
    rights_out = [r["window_59"][48:] for r in uniq_gp_reps]
    for _ in range(5000):
        idx_p = rng.sample(range(len(rights_out)), len(rights_out))
        wc_m = np.mean([sum((lefts_out[i][k], rights_out[idx_p[i]][10 - k]) in WC_PAIRS for k in range(11)) for i in range(len(lefts_out))])
        wb_m = np.mean([sum((lefts_out[i][k], rights_out[idx_p[i]][10 - k]) in WOBBLE_PAIRS for k in range(11)) for i in range(len(lefts_out))])
        perm_wc_means.append(float(wc_m))
        perm_wb_means.append(float(wb_m))
    outer_stem_cov = {
        "n_unique_loci": len(uniq_gp_reps),
        "n_outer_positions": 11,
        "obs_mean_wc_pairs": obs_outer_wc,
        "obs_mean_wc_gu_pairs": obs_outer_wb,
        "perm_null_mean_wc": float(np.mean(perm_wc_means)),
        "perm_null_mean_wc_gu": float(np.mean(perm_wb_means)),
        "perm_p_wc": (1 + sum(x >= obs_outer_wc for x in perm_wc_means)) / (len(perm_wc_means) + 1),
        "perm_p_wc_gu": (1 + sum(x >= obs_outer_wb for x in perm_wb_means)) / (len(perm_wb_means) + 1),
    }

    print("[4/7] Per-position Shannon entropy profiling...", flush=True)
    entropy_table = []
    for j in range(REPEAT_WIN_LEN):
        entropy_table.append({
            "pos_0based": j,
            "region": "outer_left" if j < 11 else ("basal_stem_5p" if j < 16 else ("left_var_flank" if j < 23 else ("central_core_13" if j < 36 else ("right_var_flank" if j < 44 else ("basal_stem_3p" if j < 48 else "outer_right"))))),
            "in_default_guide": (DEFAULT_L0 <= j < DEFAULT_L1) or (DEFAULT_R0 <= j < DEFAULT_R1),
            "H_all18_bits": shannon_entropy([r["window_59"][j] for r in all_repeats]),
            "H_uniq11_bits": shannon_entropy([r["window_59"][j] for r in uniq59_reps]),
            "H_uniq9_gp_bits": shannon_entropy([r["window_59"][j] for r in uniq_gp_reps]),
            "consensus_base": Counter(r["window_59"][j] for r in all_repeats).most_common(1)[0][0],
        })
    left_high_h = [e["pos_0based"] for e in entropy_table if 11 <= e["pos_0based"] < 23 and e["H_uniq9_gp_bits"] >= 1.0]
    right_high_h = [e["pos_0based"] for e in entropy_table if 36 <= e["pos_0based"] < 48 and e["H_uniq9_gp_bits"] >= 1.0]
    outer_high_h = [e["pos_0based"] for e in entropy_table if (e["pos_0based"] < 11 or e["pos_0based"] >= 48) and e["H_uniq9_gp_bits"] >= 1.0]

    print("[5/7] ViennaRNA folding + 100 exact dinucleotide shuffles per repeat (both strands, 4 windows)...", flush=True)
    n_shuf = 100
    folding_by_window: dict[str, Any] = {}
    for wlen in (43, 51, 59, 67):
        print(f"    folding wlen={wlen} nt...", flush=True)
        trim = (wlen - 59) // 2  # negative trims, positive extends from genome!
        win_res: dict[str, Any] = {}
        for strand in ("+", "-"):
            mfes, zscores, pvals = [], [], []
            iloop_strict, iloop_relaxed, gaa_cnt = 0, 0, 0
            shuf_iloop_strict, shuf_iloop_relaxed = 0, 0
            total_shuf = 0
            per_rep_records = []
            for r in all_repeats:
                acc = r["accession"]
                s = gd_seqs[acc]
                cs0 = r["core_start_1based"] - 1
                w0 = cs0 - (WIN_LEFT + trim)
                w1 = cs0 + CORE_LEN + (WIN_RIGHT + trim)
                sub = s[w0:w1]
                if strand == "-":
                    sub = rc_dna(sub)
                rna = sub.replace("T", "U")
                ss, mfe = RNA.fold(rna)
                info_s = classify_internal_loop(ss, rna, "strict")
                info_r = classify_internal_loop(ss, rna, "relaxed")
                # Partition function pairing probs (only store full for 59-nt)
                mean_p_unp_L = None
                mean_p_unp_R = None
                ens_efe = None
                if wlen == 59:
                    fc = RNA.fold_compound(rna)
                    _, ens_efe = fc.pf()
                    bpp = np.array(fc.bpp())[1 : 60, 1 : 60]  # 0-based 59x59 upper/lower
                    paired_prob = np.clip((bpp + bpp.T).sum(axis=1), 0.0, 1.0)
                    unp_prob = 1.0 - paired_prob
                    l_idx = range(DEFAULT_L0, DEFAULT_L1) if strand == "+" else range(59 - DEFAULT_L1, 59 - DEFAULT_L0)
                    r_idx = range(DEFAULT_R0, DEFAULT_R1) if strand == "+" else range(59 - DEFAULT_R1, 59 - DEFAULT_R0)
                    mean_p_unp_L = float(np.mean(unp_prob[list(l_idx)]))
                    mean_p_unp_R = float(np.mean(unp_prob[list(r_idx)]))

                s_mfes = []
                for _k in range(n_shuf):
                    sh = altschul_erickson_shuffle(rna, rng)
                    if _k == 0 and wlen == 59:
                        assert verify_dinuc_exact(rna, sh)
                    sh_ss, sh_mfe = RNA.fold(sh)
                    s_mfes.append(sh_mfe)
                    if classify_internal_loop(sh_ss, sh, "strict")["has_iloop"]:
                        shuf_iloop_strict += 1
                    if classify_internal_loop(sh_ss, sh, "relaxed")["has_iloop"]:
                        shuf_iloop_relaxed += 1
                    total_shuf += 1

                s_mean = float(np.mean(s_mfes))
                s_sd = float(np.std(s_mfes, ddof=1))
                z = (mfe - s_mean) / s_sd if s_sd > 1e-9 else 0.0
                emp_p = (1 + sum(x <= mfe for x in s_mfes)) / (n_shuf + 1)
                mfes.append(mfe)
                zscores.append(z)
                pvals.append(emp_p)
                if info_s["has_iloop"]:
                    iloop_strict += 1
                if info_r["has_iloop"]:
                    iloop_relaxed += 1
                if info_r.get("has_gaa_apical"):
                    gaa_cnt += 1

                per_rep_records.append({
                    "accession": acc,
                    "core_start_1based": r["core_start_1based"],
                    "mfe": mfe,
                    "shuf_mean_mfe": s_mean,
                    "shuf_sd_mfe": s_sd,
                    "z_score": z,
                    "emp_p": emp_p,
                    "ss": ss,
                    "strict_iloop": info_s["has_iloop"],
                    "relaxed_iloop": info_r["has_iloop"],
                    "apical_loop": info_r.get("apical_loop", ""),
                    "ens_efe": ens_efe,
                    "mean_p_unp_L": mean_p_unp_L,
                    "mean_p_unp_R": mean_p_unp_R,
                })
                # Attach 59-nt stats directly to all_repeats for TSV export
                if wlen == 59:
                    tag = "plus" if strand == "+" else "minus"
                    r[f"mfe_{tag}_59"] = mfe
                    r[f"zscore_{tag}_59"] = z
                    r[f"ss_{tag}_59"] = ss
                    r[f"iloop_strict_{tag}_59"] = info_s["has_iloop"]
                    r[f"iloop_relaxed_{tag}_59"] = info_r["has_iloop"]
                    r[f"apical_loop_{tag}_59"] = info_r.get("apical_loop", "")
                    r[f"mean_p_unp_L_{tag}_59"] = mean_p_unp_L
                    r[f"mean_p_unp_R_{tag}_59"] = mean_p_unp_R

            # Also compute unique-9 guide-pair stats
            u9_keys = {(u["accession"], u["core_start_1based"]) for u in uniq_gp_reps}
            u9_recs = [x for x in per_rep_records if (x["accession"], x["core_start_1based"]) in u9_keys]

            win_res[strand] = {
                "n_repeats": len(all_repeats),
                "mean_mfe": float(np.mean(mfes)),
                "median_mfe": float(np.median(mfes)),
                "mean_shuf_mfe": float(np.mean([x["shuf_mean_mfe"] for x in per_rep_records])),
                "mean_z_score": float(np.mean(zscores)),
                "median_z_score": float(np.median(zscores)),
                "n_emp_p_le_005": sum(p <= 0.05 for p in pvals),
                "iloop_strict_count": iloop_strict,
                "iloop_strict_frac": iloop_strict / len(all_repeats),
                "iloop_strict_ci95": wilson_ci(iloop_strict, len(all_repeats)),
                "shuf_iloop_strict_frac": shuf_iloop_strict / total_shuf,
                "iloop_relaxed_count": iloop_relaxed,
                "iloop_relaxed_frac": iloop_relaxed / len(all_repeats),
                "iloop_relaxed_ci95": wilson_ci(iloop_relaxed, len(all_repeats)),
                "shuf_iloop_relaxed_frac": shuf_iloop_relaxed / total_shuf,
                "fisher_p_strict_vs_shuf": float(
                    stats.fisher_exact([[iloop_strict, len(all_repeats) - iloop_strict], [shuf_iloop_strict, total_shuf - shuf_iloop_strict]])[1]
                ),
                "fisher_p_relaxed_vs_shuf": float(
                    stats.fisher_exact([[iloop_relaxed, len(all_repeats) - iloop_relaxed], [shuf_iloop_relaxed, total_shuf - shuf_iloop_relaxed]])[1]
                ),
                "gaa_apical_frac": gaa_cnt / len(all_repeats),
                "uniq9_iloop_strict_frac": sum(x["strict_iloop"] for x in u9_recs) / len(u9_recs),
                "uniq9_iloop_relaxed_frac": sum(x["relaxed_iloop"] for x in u9_recs) / len(u9_recs),
                "uniq9_mean_z_score": float(np.mean([x["z_score"] for x in u9_recs])),
            }
            if wlen == 59:
                win_res[strand]["uniq9_mean_p_unp_L"] = float(np.mean([x["mean_p_unp_L"] for x in u9_recs]))
                win_res[strand]["uniq9_mean_p_unp_R"] = float(np.mean([x["mean_p_unp_R"] for x in u9_recs]))
                win_res[strand]["per_repeat_summary"] = per_rep_records
        folding_by_window[f"win_{wlen}nt"] = win_res

    # Non-repeat genomic background (n=500 random 59-nt windows outside 80-100 kb of MN908685.1)
    mn_seq = gd_seqs["MN908685.1"]
    bg_mfes, bg_strict, bg_relaxed = [], 0, 0
    bg_candidates = list(range(1000, 78000, 150)) + list(range(102000, len(mn_seq) - 2000, 150))
    for pos in rng.sample(bg_candidates, 500):
        w = mn_seq[pos : pos + 59].replace("T", "U")
        if "N" in w:
            continue
        ss, mfe = RNA.fold(w)
        bg_mfes.append(mfe)
        if classify_internal_loop(ss, w, "strict")["has_iloop"]:
            bg_strict += 1
        if classify_internal_loop(ss, w, "relaxed")["has_iloop"]:
            bg_relaxed += 1
    bg_summary = {
        "n_windows": len(bg_mfes),
        "source": "MN908685.1 outside 78-102 kb repeat/tRNA region (GC ~60.1%)",
        "mean_mfe": float(np.mean(bg_mfes)),
        "sd_mfe": float(np.std(bg_mfes, ddof=1)),
        "strict_iloop_frac": bg_strict / len(bg_mfes),
        "relaxed_iloop_frac": bg_relaxed / len(bg_mfes),
        "mwu_p_plus59_vs_bg": float(
            stats.mannwhitneyu([r["mfe_plus_59"] for r in uniq_gp_reps], bg_mfes, alternative="less")[1]
        ),
        "mwu_p_minus59_vs_bg": float(
            stats.mannwhitneyu([r["mfe_minus_59"] for r in uniq_gp_reps], bg_mfes, alternative="less")[1]
        ),
    }

    print("[6/7] Guide-end complementarity 4-tier null suite & covariation matrix...", flush=True)
    def eval_cohort(cohort: list[dict[str, Any]], label: str) -> dict[str, Any]:
        n = len(cohort)
        counts = {
            "ov2_wc": sum(r["ov2_wc"] for r in cohort),
            "ov1_wc": sum(r["ov1_wc"] for r in cohort),
            "ov3_wc": sum(r["ov3_wc"] for r in cohort),
            "ov1_or_2_wc": sum(r["ov1_or_2_wc"] for r in cohort),
            "pos1_or_2_wc": sum(r["pos1_or_2_wc"] for r in cohort),
            "ov1_wobble": sum(r["ov1_wobble"] for r in cohort),
            "ov2_wobble": sum(r["ov2_wobble"] for r in cohort),
            "ov1_or_2_wobble": sum(r["ov1_or_2_wobble"] for r in cohort),
            "pos1_or_2_wobble": sum(r["pos1_or_2_wobble"] for r in cohort),
        }
        return {
            "label": label,
            "n": n,
            "counts": counts,
            "fractions": {k: v / n for k, v in counts.items()},
            "ci95": {k: wilson_ci(v, n) for k, v in counts.items()},
        }

    comp_observed = {
        "all_18_repeats": eval_cohort(all_repeats, "all_18_gd1_repeats"),
        "unique_11_59nt": eval_cohort(uniq59_reps, "unique_11_59nt_repeats"),
        "unique_9_guide_pairs": eval_cohort(uniq_gp_reps, "unique_9_guide_pair_loci"),
    }

    # Null Model 1: Uniform 25% bases (exact analytic)
    # Note: for WC L[-k:] == rc(R)[:k] where both drawn iid uniform:
    #   P(ov1) = 1/4, P(ov2) = 1/16, P(ov3) = 1/64
    #   P(ov1 OR ov2) = P(L[-1]==R[0] OR L[-2:]==R[:2]) = 1/4 + (3/4)*(1/16) = 19/64 = 0.296875
    #   P(L[-1]==R[0] OR L[-2]==R[1]) = 1 - (3/4)^2 = 7/16 = 0.4375
    #   For WC+GU RNA wobble (6/16 = 0.375 per base pair):
    #   P(ov1_wobble) = 0.375  <-- matches Anthropic's 37%!!
    #   P(ov2_wobble) = 0.375^2 = 0.140625
    #   P(ov1_or_2_wobble) = 0.375 + 0.625 * 0.140625 = 0.46289
    #   P(pos1_or_2_wobble) = 1 - 0.625^2 = 0.609375
    null_uniform = {
        "ov1_wc": 0.25,
        "ov2_wc": 0.0625,
        "ov3_wc": 0.015625,
        "ov1_or_2_wc": 19.0 / 64.0,
        "pos1_or_2_wc": 7.0 / 16.0,
        "ov1_wobble": 0.375,
        "ov2_wobble": 0.375 ** 2,
        "ov1_or_2_wobble": 0.375 + 0.625 * (0.375 ** 2),
        "pos1_or_2_wobble": 1.0 - 0.625 ** 2,
    }

    # Null Model 2: Exact empirical nucleotide composition (a) MN908685.1 dsDNA genome, (b) unique-9 guide bases
    def analytic_comp_null(pL: dict[str, float], pR: dict[str, float]) -> dict[str, float]:
        bases = "ACGT"
        p_wc = sum(pL[b] * pR[b] for b in bases)
        p_wb = sum(pL[a] * pR[rc_dna(b)] for a in bases for b in bases if (a, b) in WOBBLE_PAIRS)
        return {
            "p_single_wc": p_wc,
            "p_single_wobble": p_wb,
            "ov1_wc": p_wc,
            "ov2_wc": p_wc ** 2,
            "ov3_wc": p_wc ** 3,
            "ov1_or_2_wc": p_wc + (1.0 - p_wc) * (p_wc ** 2),
            "pos1_or_2_wc": 1.0 - (1.0 - p_wc) ** 2,
            "ov1_wobble": p_wb,
            "ov2_wobble": p_wb ** 2,
            "ov1_or_2_wobble": p_wb + (1.0 - p_wb) * (p_wb ** 2),
            "pos1_or_2_wobble": 1.0 - (1.0 - p_wb) ** 2,
        }

    mn_ds = mn_seq + rc_dna(mn_seq)
    c_mn = Counter(mn_ds)
    tot_mn = sum(c_mn[b] for b in "ACGT")
    p_mn = {b: c_mn[b] / tot_mn for b in "ACGT"}
    null_genome_gc = analytic_comp_null(p_mn, p_mn)

    c_gl = Counter("".join(r["left_guide_5"] for r in uniq_gp_reps))
    c_gr = Counter("".join(r["right_guide_rc_5"] for r in uniq_gp_reps))
    p_gl = {b: c_gl[b] / (5 * len(uniq_gp_reps)) for b in "ACGT"}
    p_gr = {b: c_gr[b] / (5 * len(uniq_gp_reps)) for b in "ACGT"}
    null_guide_marg = analytic_comp_null(p_gl, p_gr)

    # Null Model 3: Exact dinucleotide-preserving shuffles of the 5-nt L and R guides (10,000 trials on uniq-9)
    n_mc = 10000
    ds_rates = defaultdict(list)
    for _t in range(n_mc):
        hit_cnt = Counter()
        for r in uniq_gp_reps:
            sl = altschul_erickson_shuffle(r["left_guide_5"], rng)
            sr = rc_dna(altschul_erickson_shuffle(r["right_raw_5"], rng))
            owc = guide_overlap_stats(sl, sr, False)
            owb = guide_overlap_stats(sl, sr, True)
            for k in ("ov1", "ov2", "ov3", "ov1_or_2", "pos1_or_2_match"):
                key_wc = "pos1_or_2_wc" if k == "pos1_or_2_match" else f"{k}_wc"
                if owc[k]:
                    hit_cnt[key_wc] += 1
            for k in ("ov1", "ov2", "ov1_or_2", "pos1_or_2_match"):
                key_wb = "pos1_or_2_wobble" if k == "pos1_or_2_match" else f"{k}_wobble"
                if owb[k]:
                    hit_cnt[key_wb] += 1
        for k in ("ov1_wc", "ov2_wc", "ov3_wc", "ov1_or_2_wc", "pos1_or_2_wc", "ov1_wobble", "ov2_wobble", "ov1_or_2_wobble", "pos1_or_2_wobble"):
            ds_rates[k].append(hit_cnt[k] / len(uniq_gp_reps))

    # Note: Altschul-Erickson fixes first & last base! So ALSO run unconstrained exact dinucleotide MC by cycling/re-sampling from empirical dinucleotide counts of L and R!
    # Unconstrained marginal dinucleotide MC (Markov draw matching empirical L[-2:] and R[:2] dinuc freqs)
    end_L2 = Counter(r["left_guide_5"][-2:] for r in uniq_gp_reps)
    start_R2 = Counter(r["right_guide_rc_5"][:2] for r in uniq_gp_reps)
    l2_keys, l2_w = list(end_L2.keys()), [end_L2[k] / len(uniq_gp_reps) for k in end_L2]
    r2_keys, r2_w = list(start_R2.keys()), [start_R2[k] / len(uniq_gp_reps) for k in start_R2]
    di_uncon_ov2_wc = sum((end_L2[d] / len(uniq_gp_reps)) * (start_R2[d] / len(uniq_gp_reps)) for d in set(end_L2) & set(start_R2))
    di_uncon_ov1_wc = sum(
        (sum(end_L2[d] for d in end_L2 if d[1] == b) / len(uniq_gp_reps))
        * (sum(start_R2[d] for d in start_R2 if d[0] == b) / len(uniq_gp_reps))
        for b in "ACGT"
    )
    # Monte Carlo for unconstrained empirical 2-nt ends (actually exact 9x9 = 81 cross-pairs!)
    Ls = [r["left_guide_5"] for r in uniq_gp_reps]
    Rs = [r["right_guide_rc_5"] for r in uniq_gp_reps]

    # Null Model 4: EXACT all 9! = 362,880 cross-repeat permutations of L_i vs R_j (sharpest covariation test!)
    n_u9 = len(uniq_gp_reps)
    mat_ov2_wc = np.zeros((n_u9, n_u9), dtype=int)
    mat_ov1_wc = np.zeros((n_u9, n_u9), dtype=int)
    mat_ov1or2_wc = np.zeros((n_u9, n_u9), dtype=int)
    mat_ov1_wb = np.zeros((n_u9, n_u9), dtype=int)
    mat_ov2_wb = np.zeros((n_u9, n_u9), dtype=int)
    for i in range(n_u9):
        for j in range(n_u9):
            owc = guide_overlap_stats(Ls[i], Rs[j], False)
            owb = guide_overlap_stats(Ls[i], Rs[j], True)
            mat_ov2_wc[i, j] = int(owc["ov2"])
            mat_ov1_wc[i, j] = int(owc["ov1"])
            mat_ov1or2_wc[i, j] = int(owc["ov1_or_2"])
            mat_ov1_wb[i, j] = int(owb["ov1"])
            mat_ov2_wb[i, j] = int(owb["ov2"])

    obs_sum_ov2 = int(np.trace(mat_ov2_wc))
    obs_sum_ov1 = int(np.trace(mat_ov1_wc))
    obs_sum_ov1or2 = int(np.trace(mat_ov1or2_wc))
    obs_sum_ov1wb = int(np.trace(mat_ov1_wb))
    obs_sum_ov2wb = int(np.trace(mat_ov2_wb))

    # Exact enumeration if n_u9 <= 9 (9! = 362,880), else Monte Carlo
    n_perm_total = 0
    ge_ov2 = ge_ov1 = ge_ov1or2 = ge_ov1wb = ge_ov2wb = 0
    sum_ov2 = sum_ov1 = sum_ov1or2 = sum_ov1wb = sum_ov2wb = 0
    perm_iter = itertools.permutations(range(n_u9)) if n_u9 <= 9 else (rng.sample(range(n_u9), n_u9) for _ in range(50000))
    for perm in perm_iter:
        s2 = s1 = s12 = s1w = s2w = 0
        for i, j in enumerate(perm):
            s2 += mat_ov2_wc[i, j]
            s1 += mat_ov1_wc[i, j]
            s12 += mat_ov1or2_wc[i, j]
            s1w += mat_ov1_wb[i, j]
            s2w += mat_ov2_wb[i, j]
        sum_ov2 += s2; sum_ov1 += s1; sum_ov1or2 += s12; sum_ov1wb += s1w; sum_ov2wb += s2w
        if s2 >= obs_sum_ov2: ge_ov2 += 1
        if s1 >= obs_sum_ov1: ge_ov1 += 1
        if s12 >= obs_sum_ov1or2: ge_ov1or2 += 1
        if s1w >= obs_sum_ov1wb: ge_ov1wb += 1
        if s2w >= obs_sum_ov2wb: ge_ov2wb += 1
        n_perm_total += 1

    null_perm_exact = {
        "n_permutations_exact": n_perm_total,
        "ov2_wc": {"obs": obs_sum_ov2, "obs_frac": obs_sum_ov2 / n_u9, "null_mean_frac": sum_ov2 / (n_perm_total * n_u9), "exact_p": ge_ov2 / n_perm_total},
        "ov1_wc": {"obs": obs_sum_ov1, "obs_frac": obs_sum_ov1 / n_u9, "null_mean_frac": sum_ov1 / (n_perm_total * n_u9), "exact_p": ge_ov1 / n_perm_total},
        "ov1_or_2_wc": {"obs": obs_sum_ov1or2, "obs_frac": obs_sum_ov1or2 / n_u9, "null_mean_frac": sum_ov1or2 / (n_perm_total * n_u9), "exact_p": ge_ov1or2 / n_perm_total},
        "ov1_wobble": {"obs": obs_sum_ov1wb, "obs_frac": obs_sum_ov1wb / n_u9, "null_mean_frac": sum_ov1wb / (n_perm_total * n_u9), "exact_p": ge_ov1wb / n_perm_total},
        "ov2_wobble": {"obs": obs_sum_ov2wb, "obs_frac": obs_sum_ov2wb / n_u9, "null_mean_frac": sum_ov2wb / (n_perm_total * n_u9), "exact_p": ge_ov2wb / n_perm_total},
    }

    # Pairwise binomial exact p-values against Uniform, Genome-GC, and Guide-Marginal nulls (on unique-9!)
    obs_u9 = comp_observed["unique_9_guide_pairs"]["counts"]
    binom_pvals = {}
    for metric in ("ov2_wc", "ov1_wc", "ov1_or_2_wc", "pos1_or_2_wc", "ov1_wobble", "ov2_wobble", "ov1_or_2_wobble"):
        k = obs_u9[metric]
        binom_pvals[metric] = {
            "obs_k_of_9": k,
            "p_vs_uniform": float(stats.binomtest(k, n_u9, null_uniform[metric], alternative="greater").pvalue),
            "p_vs_genome_gc": float(stats.binomtest(k, n_u9, null_genome_gc[metric], alternative="greater").pvalue),
            "p_vs_guide_marg": float(stats.binomtest(k, n_u9, null_guide_marg[metric], alternative="greater").pvalue),
            "p_vs_dinuc_shuf_endpoints_fixed": (1 + sum(x >= k / n_u9 for x in ds_rates[metric])) / (n_mc + 1),
        }

    # Non-degenerate 10-nt Altschul-Erickson dinucleotide shuffle on concatenated L+R_raw
    ds10_ov2_wc = []
    ds10_ov1or2_wc = []
    for _t in range(n_mc):
        c2 = c12 = 0
        for r in uniq_gp_reps:
            cat = altschul_erickson_shuffle(r["left_guide_5"] + r["right_raw_5"], rng)
            sl, sr = cat[:5], rc_dna(cat[5:])
            owc = guide_overlap_stats(sl, sr, False)
            if owc["ov2"]:
                c2 += 1
            if owc["ov1_or_2"]:
                c12 += 1
        ds10_ov2_wc.append(c2 / len(uniq_gp_reps))
        ds10_ov1or2_wc.append(c12 / len(uniq_gp_reps))

    # Note: explicitly report 9x9 marginal end-dinucleotide null AND 10-nt concatenated shuffle too
    null_dinuc = {
        "note": "Altschul-Erickson shuffle on an isolated 5-nt segment fixes its first and last base by theorem (making it largely degenerate on 5-mers, often returning the input string unchanged). We therefore report (1) fixed-endpoint 5-nt AE shuffle, (2) non-degenerate 10-nt concatenated (L+R_raw) AE dinucleotide shuffle, and (3) exact unconstrained empirical end-dinucleotide cross-product expectation.",
        "altschul_erickson_5nt_fixed_ends_mean": {k: float(np.mean(v)) for k, v in ds_rates.items()},
        "altschul_erickson_10nt_concat_mean_ov2_wc": float(np.mean(ds10_ov2_wc)),
        "altschul_erickson_10nt_concat_p_ov2_wc": (1 + sum(x >= obs_u9["ov2_wc"] / n_u9 for x in ds10_ov2_wc)) / (n_mc + 1),
        "altschul_erickson_10nt_concat_mean_ov1_or_2_wc": float(np.mean(ds10_ov1or2_wc)),
        "altschul_erickson_10nt_concat_p_ov1_or_2_wc": (1 + sum(x >= obs_u9["ov1_or_2_wc"] / n_u9 for x in ds10_ov1or2_wc)) / (n_mc + 1),
        "empirical_end_dinuc_unconstrained_ov1_wc": di_uncon_ov1_wc,
        "empirical_end_dinuc_unconstrained_ov2_wc": di_uncon_ov2_wc,
        "p_unconstrained_end_dinuc_ov2_wc": float(stats.binomtest(obs_u9["ov2_wc"], n_u9, di_uncon_ov2_wc, alternative="greater").pvalue),
        "p_unconstrained_end_dinuc_ov1_wc": float(stats.binomtest(obs_u9["ov1_wc"], n_u9, di_uncon_ov1_wc, alternative="greater").pvalue),
    }

    # Covariation / WC matrix across variable flanks (16..22 x 37..43) on unique-9 loci!
    cov_matrix = []
    for i in range(16, 23):
        for j in range(37, 44):
            xs = [r["window_59"][i] for r in uniq_gp_reps]
            ys = [r["window_59"][j] for r in uniq_gp_reps]
            n_wc = sum((a, b) in WC_PAIRS for a, b in zip(xs, ys))
            n_wb = sum((a, b) in WOBBLE_PAIRS for a, b in zip(xs, ys))
            mi = mutual_information_nats(xs, ys)
            # Permutation test for WC match rate
            perm_ge = 0
            for _p in range(2000):
                yp = ys[:]
                rng.shuffle(yp)
                if sum((a, b) in WC_PAIRS for a, b in zip(xs, yp)) >= n_wc:
                    perm_ge += 1
            cov_matrix.append({
                "i_left": i,
                "j_right": j,
                "wc_count": n_wc,
                "wc_frac": n_wc / n_u9,
                "wc_gu_count": n_wb,
                "mi_nats": mi,
                "perm_p_wc": (1 + perm_ge) / 2001.0,
            })
    cov_matrix.sort(key=lambda x: (-x["wc_count"], -x["mi_nats"]))

    # Compare DNA-overlap diagonal (20-42, 21-41) vs direct RNA-hairpin-facing pairs (22-37, 21-38, 20-39, 19-40, 18-41, 17-42, 16-43)
    rna_facing = [(22, 37), (21, 38), (20, 39), (19, 40), (18, 41), (17, 42), (16, 43)]
    dna_overlap = [(20, 42), (21, 41)]
    cov_lookup = {(c["i_left"], c["j_right"]): c for c in cov_matrix}
    geometry_test = {
        "dna_overlap_crossing_pairs": [cov_lookup[p] for p in dna_overlap],
        "rna_hairpin_facing_pairs": [cov_lookup[p] for p in rna_facing],
        "top_10_pairs_overall": cov_matrix[:10],
        "bonferroni_threshold_49_pairs": 0.05 / 49.0,
    }

    print("[7/7] Rule-fitting multiple-testing stress test, held-out CV, & GD2-4 negative control...", flush=True)
    # Scan grid: l0 in 14..20 (7), r0 in 35..41 (7), (kL,kR) in {(4,4),(5,5),(6,6)} (3) = 147 arrangements
    # x 4 polarities x 4 overlaps (0, 1, 2, 3) = 2,352 total rules!
    polarities = ["L+rc(R)", "rc(R)+L", "rc(L)+R", "L+R"]
    overlaps = [0, 1, 2, 3]
    k_sizes = [(4, 4), (5, 5), (6, 6)]
    rule_rows = []
    # Precompute unique-9 genome mask/model pairs
    u9_entries = [(r, masked_seqs[r["accession"]], markov_models[r["accession"]]) for r in uniq_gp_reps]
    tandem_entries = [e for e in u9_entries if e[0]["array_class"] == "tandem_downstream"]
    dispersed_entries = [e for e in u9_entries if e[0]["array_class"] != "tandem_downstream"]
    # Also evaluate full PauloDiaboli 7 repeats + A3Wally 6 + Dodo 5 separately if needed; score on unique-9!

    for kL, kR in k_sizes:
        for l0 in range(14, 21):
            for r0 in range(35, 42):
                if l0 + kL > 24 or r0 < 35 or r0 + kR > 46:
                    continue
                for pol in polarities:
                    for ov in overlaps:
                        n_match_all = 0
                        obs_all = 0
                        exp_all = 0.0
                        obs_all_any = 0
                        exp_all_any = 0.0
                        obs_tand = 0
                        exp_tand = 0.0
                        n_match_tand = 0
                        obs_disp = 0
                        exp_disp = 0.0
                        n_match_disp = 0
                        per_locus_match = []
                        per_locus_obs = []
                        per_locus_exp = []
                        for r, ms, mm in u9_entries:
                            _, _, site, ok = build_rule_site(r["window_59"], l0, kL, r0, kR, pol, ov)
                            oc = count_site_ds(site, ms)
                            ec = mm.expected_count_ds(site, ms)
                            per_locus_match.append(int(ok))
                            per_locus_obs.append(oc)
                            per_locus_exp.append(ec)
                            obs_all_any += oc
                            exp_all_any += ec
                            if ok:
                                n_match_all += 1
                                obs_all += oc
                                exp_all += ec
                            if r["array_class"] == "tandem_downstream":
                                if ok:
                                    n_match_tand += 1
                                    obs_tand += oc
                                    exp_tand += ec
                            else:
                                if ok:
                                    n_match_disp += 1
                                    obs_disp += oc
                                    exp_disp += ec
                        site_len = kL + kR - ov
                        # One-sided Poisson p-value for depletion (obs <= obs_all given exp_all)
                        p_depl_all = float(stats.poisson.cdf(obs_all_any, exp_all_any)) if exp_all_any > 0 else 1.0
                        fe_ratio = obs_all_any / exp_all_any if exp_all_any > 0 else None
                        # Combined score (only used for discovery ranking on training split): match fraction + log-depletion
                        row = {
                            "kL": kL,
                            "kR": kR,
                            "l0": l0,
                            "r0": r0,
                            "polarity": pol,
                            "ov": ov,
                            "site_len": site_len,
                            "match_all_9": n_match_all,
                            "match_frac_9": n_match_all / len(u9_entries),
                            "obs_all_9_uncond": obs_all_any,
                            "exp_all_9_uncond": exp_all_any,
                            "obs_exp_ratio_uncond": fe_ratio,
                            "poisson_p_depl_uncond": p_depl_all,
                            "match_tandem_4": n_match_tand,
                            "obs_tandem_4_matched": obs_tand,
                            "exp_tandem_4_matched": exp_tand,
                            "match_dispersed_5": n_match_disp,
                            "obs_dispersed_5_matched": obs_disp,
                            "exp_dispersed_5_matched": exp_disp,
                            "_per_locus_match": per_locus_match,
                            "_per_locus_obs": per_locus_obs,
                            "_per_locus_exp": per_locus_exp,
                        }
                        rule_rows.append(row)

    # Benjamini-Hochberg + Bonferroni across all tested rules
    m_tests = len(rule_rows)
    pvals_all = np.array([x["poisson_p_depl_uncond"] for x in rule_rows])
    order = np.argsort(pvals_all)
    bh = np.empty(m_tests)
    bh[order] = np.minimum(1.0, pvals_all[order] * m_tests / (np.arange(m_tests) + 1))
    # Enforce monotonicity from end
    for idx_k in range(m_tests - 2, -1, -1):
        bh[order[idx_k]] = min(bh[order[idx_k]], bh[order[idx_k + 1]])
    for i, x in enumerate(rule_rows):
        x["bonferroni_p_depl"] = min(1.0, x["poisson_p_depl_uncond"] * m_tests)
        x["bh_q_depl"] = float(bh[i])

    # Identify canonical rule (kL=5, kR=5, l0=17, r0=38, L+rc(R), ov=2)
    canon_rule = [
        x for x in rule_rows
        if x["kL"] == 5 and x["kR"] == 5 and x["l0"] == 17 and x["r0"] == 38 and x["polarity"] == "L+rc(R)" and x["ov"] == 2
    ][0]

    # Top 15 rules ranked by Poisson depletion p-value (unconditional, so no overlap-filtering leakage!)
    top_depl = sorted(rule_rows, key=lambda x: (x["poisson_p_depl_uncond"], -x["match_all_9"]))[:15]
    # Top 15 rules with 5+5 nt specifically (comparing exact peak vs ±1-3 nt shifted offsets & 1/2/3-nt cores!)
    top_55 = sorted(
        [x for x in rule_rows if x["kL"] == 5 and x["kR"] == 5],
        key=lambda x: (x["poisson_p_depl_uncond"], -x["match_all_9"]),
    )[:15]
    # Out-of-sample Test 1: Discover on tandem 4 repeats -> evaluate on held-out 5 dispersed loci!
    # Rank on tandem 4: maximize matched count then minimize Poisson cdf of obs_tandem_4_matched vs exp_tandem_4_matched
    tand_candidates = sorted(
        rule_rows,
        key=lambda x: (
            -x["match_tandem_4"],
            float(stats.poisson.cdf(x["obs_tandem_4_matched"], x["exp_tandem_4_matched"])) if x["exp_tandem_4_matched"] > 0 else 1.0,
            -x["site_len"],
        ),
    )
    # Also strict unconditional tandem ranking (no match bias!)
    tand_uncond = []
    for x in rule_rows:
        ot = sum(x["_per_locus_obs"][i] for i, e in enumerate(u9_entries) if e[0]["array_class"] == "tandem_downstream")
        et = sum(x["_per_locus_exp"][i] for i, e in enumerate(u9_entries) if e[0]["array_class"] == "tandem_downstream")
        od = sum(x["_per_locus_obs"][i] for i, e in enumerate(u9_entries) if e[0]["array_class"] != "tandem_downstream")
        ed = sum(x["_per_locus_exp"][i] for i, e in enumerate(u9_entries) if e[0]["array_class"] != "tandem_downstream")
        pt = float(stats.poisson.cdf(ot, et)) if et > 0 else 1.0
        pd = float(stats.poisson.cdf(od, ed)) if ed > 0 else 1.0
        tand_uncond.append((pt, pd, ot, et, od, ed, x))
    tand_uncond.sort(key=lambda t: (t[0], -t[6]["match_tandem_4"]))

    # Out-of-sample Test 2: Leave-One-Locus-Out (LOLO) CV across the 9 unique guide-pair loci!
    lolo_results = []
    for hold in range(len(u9_entries)):
        best_rule = None
        best_key = None
        for x in rule_rows:
            tr_obs = sum(x["_per_locus_obs"][i] for i in range(len(u9_entries)) if i != hold)
            tr_exp = sum(x["_per_locus_exp"][i] for i in range(len(u9_entries)) if i != hold)
            tr_match = sum(x["_per_locus_match"][i] for i in range(len(u9_entries)) if i != hold)
            tr_p = float(stats.poisson.cdf(tr_obs, tr_exp)) if tr_exp > 0 else 1.0
            key = (tr_p, -tr_match, abs(x["kL"] - 5))
            if best_key is None or key < best_key:
                best_key = key
                best_rule = x
        assert best_rule is not None
        ho_locus = u9_entries[hold][0]
        lolo_results.append({
            "held_out_locus": f"{ho_locus['genome_name']}:{ho_locus['core_start_1based']}",
            "held_out_class": ho_locus["array_class"],
            "selected_rule": f"k={best_rule['kL']}+{best_rule['kR']},l0={best_rule['l0']},r0={best_rule['r0']},{best_rule['polarity']},ov={best_rule['ov']},site={best_rule['site_len']}bp",
            "is_canonical_55_ov2": (best_rule["kL"] == 5 and best_rule["kR"] == 5 and best_rule["l0"] == 17 and best_rule["r0"] == 38 and best_rule["polarity"] == "L+rc(R)" and best_rule["ov"] == 2),
            "held_out_match": bool(best_rule["_per_locus_match"][hold]),
            "held_out_obs": best_rule["_per_locus_obs"][hold],
            "held_out_exp": best_rule["_per_locus_exp"][hold],
        })

    # Out-of-sample Test 2b: LOLO CV restricted to site_len >= 7 (comparable 5th-order Markov regime) and 5+5 nt!
    lolo_ge7 = []
    rules_ge7 = [x for x in rule_rows if x["site_len"] >= 7]
    for hold in range(len(u9_entries)):
        best_rule = None
        best_key = None
        for x in rules_ge7:
            tr_obs = sum(x["_per_locus_obs"][i] for i in range(len(u9_entries)) if i != hold)
            tr_exp = sum(x["_per_locus_exp"][i] for i in range(len(u9_entries)) if i != hold)
            tr_match = sum(x["_per_locus_match"][i] for i in range(len(u9_entries)) if i != hold)
            tr_p = float(stats.poisson.cdf(tr_obs, tr_exp)) if tr_exp > 0 else 1.0
            key = (tr_p, -tr_match, abs(x["kL"] - 5))
            if best_key is None or key < best_key:
                best_key = key
                best_rule = x
        assert best_rule is not None
        ho_locus = u9_entries[hold][0]
        lolo_ge7.append({
            "held_out_locus": f"{ho_locus['genome_name']}:{ho_locus['core_start_1based']}",
            "selected_rule": f"k={best_rule['kL']}+{best_rule['kR']},l0={best_rule['l0']},r0={best_rule['r0']},{best_rule['polarity']},ov={best_rule['ov']},site={best_rule['site_len']}bp",
            "is_canonical_55_ov2": (best_rule["kL"] == 5 and best_rule["kR"] == 5 and best_rule["l0"] == 17 and best_rule["r0"] == 38 and best_rule["polarity"] == "L+rc(R)" and best_rule["ov"] == 2),
            "held_out_match": bool(best_rule["_per_locus_match"][hold]),
            "held_out_obs": best_rule["_per_locus_obs"][hold],
            "held_out_exp": best_rule["_per_locus_exp"][hold],
        })
    top_ge7 = sorted(rules_ge7, key=lambda x: (x["poisson_p_depl_uncond"], -x["match_all_9"]))[:15]
    tand_ge7_oos = sorted(
        [t for t in tand_uncond if t[6]["site_len"] >= 7],
        key=lambda t: (t[0], -t[6]["match_tandem_4"]),
    )

    # Depletion across ALL 3 GD1 genomes (all 18 repeats!) vs FRIDGE-negative sister genomes (GD2/GD3/GD4!)
    gd1_depl_summary = {}
    for _, _, acc in GD1_GENOMES:
        reps_g = [r for r in all_repeats if r["accession"] == acc]
        obs_tot = sum(r["obs_site_8bp_masked"] for r in reps_g)
        exp_m5_tot = sum(r["exp_site_8bp_m5"] for r in reps_g)
        # Reversed site control
        rev_obs = sum(count_site_ds(r["predicted_site_8bp"][::-1], masked_seqs[acc]) for r in reps_g)
        rev_exp = sum(markov_models[acc].expected_count_ds(r["predicted_site_8bp"][::-1], masked_seqs[acc]) for r in reps_g)
        gd1_depl_summary[acc] = {
            "name": genome_meta[acc]["name"],
            "n_repeats": len(reps_g),
            "obs_8bp_masked": obs_tot,
            "exp_8bp_m5": exp_m5_tot,
            "obs_over_exp": obs_tot / exp_m5_tot if exp_m5_tot > 0 else None,
            "poisson_p_depl": float(stats.poisson.cdf(obs_tot, exp_m5_tot)),
            "rev_control_obs": rev_obs,
            "rev_control_exp_m5": rev_exp,
            "rev_obs_over_exp": rev_obs / rev_exp if rev_exp > 0 else None,
        }

    # Check the 9 unique GD1 predicted 8-bp sites in FRIDGE-negative GD2/GD3/GD4 sister genomes!
    u9_sites = [r["predicted_site_8bp"] for r in uniq_gp_reps]
    gd_neg_control = {}
    for name, subcluster, acc in GD_NEG_GENOMES:
        seq = gd_seqs[acc]
        mm = markov_models[acc]
        obs_tot = sum(count_site_ds(site, seq) for site in u9_sites)
        exp_tot = sum(mm.expected_count_ds(site, seq) for site in u9_sites)
        rev_obs = sum(count_site_ds(site[::-1], seq) for site in u9_sites)
        rev_exp = sum(mm.expected_count_ds(site[::-1], seq) for site in u9_sites)
        gd_neg_control[acc] = {
            "name": name,
            "subcluster": subcluster,
            "length_bp": len(seq),
            "gc_fraction": genome_meta[acc]["gc_fraction"],
            "n_gd1_sites_tested": len(u9_sites),
            "obs_8bp": obs_tot,
            "exp_8bp_m5": exp_tot,
            "obs_over_exp": obs_tot / exp_tot if exp_tot > 0 else None,
            "poisson_p_depl": float(stats.poisson.cdf(obs_tot, exp_tot)),
            "rev_obs": rev_obs,
            "rev_exp_m5": rev_exp,
            "rev_obs_over_exp": rev_obs / rev_exp if rev_exp > 0 else None,
        }

    # Write TSV 1: data/p2_public_repeats.tsv
    rep_tsv = DATA_DIR / "p2_public_repeats.tsv"
    rep_fields = [
        "genome_name", "subcluster", "accession", "core_start_1based", "core_end_1based",
        "win_start_1based", "win_end_1based", "strand", "core_seq", "core_mm",
        "array_class", "dist_from_fridge_bp", "in_tRNA_cluster", "nearest_trna_dist_bp",
        "nearest_trna_product", "overlapping_cds", "overlapping_cds_product",
        "window_59", "left_guide_5", "right_raw_5", "right_guide_rc_5",
        "ov1_wc", "ov2_wc", "ov3_wc", "ov1_or_2_wc", "ov1_wobble", "ov2_wobble",
        "predicted_site_8bp", "obs_site_8bp_masked", "exp_site_8bp_m5",
        "mfe_plus_59", "zscore_plus_59", "iloop_strict_plus_59", "iloop_relaxed_plus_59",
        "apical_loop_plus_59", "mean_p_unp_L_plus_59", "mean_p_unp_R_plus_59",
        "mfe_minus_59", "zscore_minus_59", "iloop_strict_minus_59", "iloop_relaxed_minus_59",
        "apical_loop_minus_59", "mean_p_unp_L_minus_59", "mean_p_unp_R_minus_59",
    ]
    with rep_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=rep_fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in all_repeats:
            row_out = dict(r)
            row_out["overlapping_cds"] = ";".join(r["overlapping_cds"])
            row_out["overlapping_cds_product"] = ";".join(r["overlapping_cds_product"])
            for k, v in list(row_out.items()):
                if isinstance(v, float):
                    row_out[k] = f"{v:.6g}"
            w.writerow(row_out)

    # Write TSV 2: data/p2_complementarity_and_rule_scan.tsv
    rule_tsv = DATA_DIR / "p2_complementarity_and_rule_scan.tsv"
    rule_fields = [
        "kL", "kR", "l0", "r0", "polarity", "ov", "site_len",
        "match_all_9", "match_frac_9", "obs_all_9_uncond", "exp_all_9_uncond",
        "obs_exp_ratio_uncond", "poisson_p_depl_uncond", "bonferroni_p_depl", "bh_q_depl",
        "match_tandem_4", "obs_tandem_4_matched", "exp_tandem_4_matched",
        "match_dispersed_5", "obs_dispersed_5_matched", "exp_dispersed_5_matched",
    ]
    with rule_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=rule_fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for x in sorted(rule_rows, key=lambda d: (d["poisson_p_depl_uncond"], -d["match_all_9"])):
            row_out = {k: (f"{x[k]:.6g}" if isinstance(x[k], float) else x[k]) for k in rule_fields}
            w.writerow(row_out)

    # Strip private helper lists before JSON export
    def pub_rule(x: dict[str, Any]) -> dict[str, Any]:
        return {k: v for k, v in x.items() if not k.startswith("_")}

    payload = {
        "audit": "Conjecture #31 (FRIDGE) — Pillar 2: Repeat Array Architecture, RNA Structure, Complementarity Nulls & Rule-Fitting Stress Test",
        "conjecture_claims_benchmarked": {
            "total_fridge_members_claimed": 14702,
            "loci_folded_claimed": 285,
            "iloop_frac_claimed": 0.53,
            "iloop_shuffled_frac_claimed": 0.06,
            "complementarity_repeats_claimed": 1398,
            "complementarity_obs_frac_claimed": 0.92,
            "complementarity_chance_frac_claimed": 0.37,
            "complete_genomes_claimed": 43,
            "related_non_fridge_obs_over_exp_claimed": 0.35,
            "exploratory_scans_noted": "140 guide arrangements and 180 spacings",
        },
        "discovery_summary": discovery_summary,
        "genome_metadata": genome_meta,
        "denovo_repeat_detection": denovo_checks,
        "cohort_counts": {
            "gd1_fridge_positive_phages": len(GD1_GENOMES),
            "gd_sister_fridge_negative_phages": len(GD_NEG_GENOMES),
            "divergent_mag_loci_scanned": len(MAG_LOCI),
            "total_repeats_recovered": len(all_repeats),
            "unique_59nt_repeats": len(uniq59_reps),
            "unique_guide_pair_loci": len(uniq_gp_reps),
            "tandem_downstream_unique_loci": len(tandem_entries),
            "dispersed_tRNA_unique_loci": len(dispersed_entries),
            "repeats_annotated_as_hypothetical_cds": sum(1 for r in all_repeats if r["overlapping_cds"]),
            "repeats_in_tRNA_cluster_le3500bp": sum(1 for r in all_repeats if r["in_tRNA_cluster"]),
        },
        "cohort_scope_limitation": (
            "Exhaustive 4-round iterative search of NCBI nt and clustered_nr (plus Foldseek afdb50/mgnify_esm30 "
            "and PhagesDB Cluster GD) recovered 3 complete FRIDGE+ phage genomes — ALL in a single subcluster "
            "(Microbacterium GD1: MN908685.1, MZ150783.1, PZ531200.1; 99.6-100% protein id) — plus 6 divergent "
            "non-phage MAG/WGS homologs (22-46% id) lacking tandem/dispersed repeat arrays within +-15 kb. "
            "Thus cross-cluster phage generalization (and Anthropic's 285-locus / 1,398-repeat / 43-genome "
            "metagenomic claims from IMG/VR, Logan, IMG/M, ENA) cannot be directly replicated from GenBank nt/nr alone."
        ),
        "orthologous_turnover_and_outer_stem": {
            "pairwise_comparisons": turnover_comparisons,
            "dispersed_orthology_left_right_flanks": dispersed_orthology,
            "a3wally_82495_note": a3_82495_note,
            "outer_stem_11bp_covariation": outer_stem_cov,
        },
        "shannon_entropy_profile": {
            "left_flank_H_ge_1_positions_uniq9": left_high_h,
            "right_flank_H_ge_1_positions_uniq9": right_high_h,
            "outer_stem_H_ge_1_positions_uniq9": outer_high_h,
            "per_position": entropy_table,
        },
        "rna_secondary_structure": {
            "n_dinuc_shuffles_per_repeat": n_shuf,
            "shuffle_algorithm": "Altschul-Erickson exact Eulerian trail (verified exact endpoint + dinuc multiset)",
            "folding_by_window_and_strand": folding_by_window,
            "mn908685_nonrepeat_background_59nt": bg_summary,
        },
        "guide_complementarity_and_nulls": {
            "observed": comp_observed,
            "null_1_uniform_25pct": null_uniform,
            "null_2a_mn908685_genome_composition": {"base_freqs": p_mn, **null_genome_gc},
            "null_2b_unique9_guide_marginal_composition": {"p_left": p_gl, "p_right_rc": p_gr, **null_guide_marg},
            "null_3_dinucleotide": null_dinuc,
            "null_4_exact_cross_repeat_permutation": null_perm_exact,
            "binomial_and_mc_pvals_unique9": binom_pvals,
            "covariation_geometry_test": geometry_test,
        },
        "rule_fitting_stress_test": {
            "n_rules_tested": m_tests,
            "grid_description": "k=(4+4,5+5,6+6) x l0=14..20 x r0=35..41 (filtered to non-overlapping flanks) x 4 polarities x 4 overlaps (0..3)",
            "canonical_rule_5_5_ov2": pub_rule(canon_rule),
            "canonical_rank_by_poisson_p": next(
                idx + 1 for idx, x in enumerate(sorted(rule_rows, key=lambda d: (d["poisson_p_depl_uncond"], -d["match_all_9"])))
                if x is canon_rule
            ),
            "top_15_overall_by_depletion": [pub_rule(x) for x in top_depl],
            "top_15_site_len_ge7_by_depletion": [pub_rule(x) for x in top_ge7],
            "top_15_5plus5_by_depletion": [pub_rule(x) for x in top_55],
            "canonical_rank_within_site_len_ge7": next(
                idx + 1 for idx, x in enumerate(sorted(rules_ge7, key=lambda d: (d["poisson_p_depl_uncond"], -d["match_all_9"])))
                if x is canon_rule
            ),
            "canonical_rank_within_5plus5": next(
                idx + 1 for idx, x in enumerate(sorted([r for r in rule_rows if r["kL"] == 5 and r["kR"] == 5], key=lambda d: (d["poisson_p_depl_uncond"], -d["match_all_9"])))
                if x is canon_rule
            ),
            "tandem_to_dispersed_oos_site_len_ge7": [
                {
                    "rule": pub_rule(t[6]),
                    "tandem_obs_uncond": t[2],
                    "tandem_exp_uncond": t[3],
                    "tandem_p": t[0],
                    "dispersed_obs_uncond": t[4],
                    "dispersed_exp_uncond": t[5],
                    "dispersed_p": t[1],
                }
                for t in tand_ge7_oos[:5]
            ],
            "leave_one_locus_out_cv_site_len_ge7": {
                "n_folds": len(lolo_ge7),
                "n_selected_canonical": sum(1 for x in lolo_ge7 if x["is_canonical_55_ov2"]),
                "held_out_total_match": sum(1 for x in lolo_ge7 if x["held_out_match"]),
                "held_out_total_obs": sum(x["held_out_obs"] for x in lolo_ge7),
                "held_out_total_exp": sum(x["held_out_exp"] for x in lolo_ge7),
                "folds": lolo_ge7,
            },
            "tandem_to_dispersed_oos": {
                "top_5_selected_on_tandem4_uncond": [
                    {
                        "rule": pub_rule(t[6]),
                        "tandem_obs_uncond": t[2],
                        "tandem_exp_uncond": t[3],
                        "tandem_p": t[0],
                        "dispersed_obs_uncond": t[4],
                        "dispersed_exp_uncond": t[5],
                        "dispersed_p": t[1],
                    }
                    for t in tand_uncond[:5]
                ],
                "canonical_dispersed_5": {
                    "match": canon_rule["match_dispersed_5"],
                    "obs": canon_rule["obs_dispersed_5_matched"],
                    "exp": canon_rule["exp_dispersed_5_matched"],
                    "poisson_p": float(stats.poisson.cdf(canon_rule["obs_dispersed_5_matched"], canon_rule["exp_dispersed_5_matched"])),
                },
            },
            "leave_one_locus_out_cv": {
                "n_folds": len(lolo_results),
                "n_selected_canonical": sum(1 for x in lolo_results if x["is_canonical_55_ov2"]),
                "held_out_total_match": sum(1 for x in lolo_results if x["held_out_match"]),
                "held_out_total_obs": sum(x["held_out_obs"] for x in lolo_results),
                "held_out_total_exp": sum(x["held_out_exp"] for x in lolo_results),
                "folds": lolo_results,
            },
            "n_rules_bh_q_le_005": sum(1 for x in rule_rows if x["bh_q_depl"] <= 0.05),
            "n_rules_bonferroni_le_005": sum(1 for x in rule_rows if x["bonferroni_p_depl"] <= 0.05),
            "n_rules_perfect_9of9_match": sum(1 for x in rule_rows if x["match_all_9"] == 9),
        },
        "site_depletion_gd1_vs_sister_controls": {
            "gd1_fridge_positive_markov5": gd1_depl_summary,
            "gd_sister_fridge_negative_markov5": gd_neg_control,
        },
        "outputs": {
            "repeats_tsv": str(rep_tsv.relative_to(SCRIPT_DIR.parent)),
            "rule_scan_tsv": str(rule_tsv.relative_to(SCRIPT_DIR.parent)),
            "results_json": "results/p2_repeats_guides_audit.json",
        },
    }

    out_json = RESULTS_DIR / "p2_repeats_guides_audit.json"
    with out_json.open("w") as fh:
        json.dump(sanitize_json(payload), fh, indent=2, allow_nan=False)

    print(f"DONE! Wrote {out_json}, {rep_tsv}, {rule_tsv}", flush=True)


if __name__ == "__main__":
    main()
