#!/usr/bin/env python3
"""Pillar 3 Audit for Conjecture #216: Translation Host-Signal Claims.

Audits Anthropic's ribosome-binding motif (Shine-Dalgarno GGTGA vs AGGAG),
16S rRNA 3'-end anti-Shine-Dalgarno (aSD), codon usage, dinucleotide O/E,
operon/overlap architecture, and genetic-code/stop-codon recoding claims
(Fig. 1c & Fig. 5b).

Tracked outputs (written relative to repo root via _paths.py):
  - data/p3_16s_asd_tails.tsv
  - data/p3_rbs_family_benchmark.tsv
  - data/p3_viral_rbs_and_codons.tsv
  - data/p3_all_durnavirales_rbs.tsv
  - results/p3_translation_host_signals_audit.json

Scratch cache uses C216_CACHE via scripts/_paths.py (pillar_cache("p3")).
Zero hardcoded /Users/ or /home/ paths. Strict RFC 8259 JSON (allow_nan=False).
"""
from __future__ import annotations

import argparse
import collections
import csv
import glob
import json
import math
import os
import random
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
from Bio import SeqIO
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from _paths import CACHE_ROOT, DATA_DIR, RESULTS_DIR, pillar_cache

# ---------------------------------------------------------------------------
# Constants & genetic code tables
# ---------------------------------------------------------------------------
COMP_TABLE = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")
COMP_RNA_TABLE = str.maketrans("ACGTU", "UGCAA")

MOTIFS_ALL = ["GGTGA", "GGTG", "AGGAG", "GGAGG", "GGAG", "GAGGA", "GAGG", "AGGA", "TGAGG", "AGGTGA"]
BACT_2MOT = ("GGAG", "GAGGA")                  # Main text / Fig. 1c wording
BACT_4MOT_A = ("AGGAG", "GGAG", "GAGGA", "GAGG")  # 4 canonical bacterial SD 4-5mers
BACT_4MOT_B = ("AGGAG", "GGAG", "GAGGA", "GGAGG") # alt 4-motif set
START_CODONS_PROK = {"ATG", "GTG", "TTG"}
STOP_CODONS_STD = {"TAA", "TAG", "TGA"}

ALT_CODE_STOPS = {
    "std_table11": {"TAA", "TAG", "TGA"},
    "tga_to_W_table4": {"TAA", "TAG"},
    "tag_to_Q_table15": {"TAA", "TGA"},
    "taa_to_Q": {"TAG", "TGA"},
    "taa_tag_to_Q_table6": {"TGA"},
    "tga_to_G_table25": {"TAA", "TAG"},
}

CODON_TO_AA = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AA_SYN_CODONS: Dict[str, List[str]] = collections.defaultdict(list)
for _c, _aa in CODON_TO_AA.items():
    if _aa != "*":
        AA_SYN_CODONS[_aa].append(_c)
SYN_CODONS_59 = sorted(c for c, aa in CODON_TO_AA.items() if aa not in ("*", "M", "W"))

# Simplified Turner/Freier RNA:RNA nearest-neighbor parameters at 37 C (kcal/mol)
# Keys are (5'->3' strand1 dinuc, 3'->5' strand2 dinuc? Wait: store as (5'->3' top, 5'->3' bottom rev))
# Standard convention: pair (x1 y1) stacked on (x2 y2) where x1-y1 and x2-y2 are base pairs,
# top strand 5'-x1 x2-3' paired with bottom strand 3'-y1 y2-5'.
NN_DG37 = {
    ("AU", "UA"): -0.93, ("AA", "UU"): -0.93, ("UU", "AA"): -0.93,
    ("UA", "AU"): -1.10, ("AU", "AU"): -1.33,
    ("CU", "GA"): -2.08, ("AG", "UC"): -2.08,
    ("CA", "GU"): -2.11, ("UG", "AC"): -2.11,
    ("GU", "CA"): -2.24, ("AC", "UG"): -2.24,
    ("GA", "CU"): -2.35, ("UC", "AG"): -2.35,
    ("CG", "GC"): -2.36,
    ("GG", "CC"): -3.26, ("CC", "GG"): -3.26,
    ("GC", "CG"): -3.42,
    # G:U wobble nearest-neighbor params (Mathews et al. 1999)
    ("AG", "UU"): -0.55, ("UU", "GA"): -0.55,
    ("AU", "UG"): -1.36, ("GU", "UA"): -1.36,
    ("CG", "GU"): -1.41, ("UG", "GC"): -1.41,
    ("CU", "GG"): -2.11, ("GG", "UC"): -2.11,
    ("GA", "UU"): -1.27, ("UU", "AG"): -1.27,
    ("GU", "UG"): -0.50, ("UG", "GU"): -0.50,
    ("GG", "CU"): -1.53, ("UC", "GG"): -1.53,
    ("GC", "UG"): -2.51, ("GU", "CG"): -2.51,
    ("UA", "GU"): -1.00, ("UG", "AU"): -1.00,
    ("UC", "GG"): -1.53,
    ("UG", "CA"): -1.30, ("AC", "GU"): -1.30,
    ("UG", "AU"): -1.00,
    ("GU", "AU"): -1.27,
    ("UA", "UG"): -1.00,
    ("UG", "UA"): -1.00,
    ("AU", "GU"): -1.27,
    ("GA", "CU"): -2.35,
    ("GU", "CU"): -1.41,
    ("CG", "UG"): -1.41,
}
VALID_PAIRS = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}
WC_PAIRS = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}


def clean_num(x, ndigits: int = 6):
    if x is None:
        return None
    if isinstance(x, (np.floating, float)):
        xf = float(x)
        if not math.isfinite(xf):
            return None
        if xf != 0.0 and abs(xf) < 1e-4:
            return float(f"{xf:.6e}")
        return round(xf, ndigits)
    if isinstance(x, (np.integer, int)):
        return int(x)
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    return x


def sanitize_json(obj):
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    return clean_num(obj)


def rc(seq: str) -> str:
    return seq.translate(COMP_TABLE)[::-1]


def rc_rna(seq: str) -> str:
    return seq.upper().replace("T", "U").translate(COMP_RNA_TABLE)[::-1]


def pair_nn_dg(top: str, bot_3to5: str) -> float:
    """Nearest-neighbor deltaG37 (kcal/mol) for an ungapped duplex (top 5'->3', bot 3'->5')."""
    n = len(top)
    if n < 2:
        return 0.0
    dg = 4.09  # intermolecular initiation
    if (top[0], bot_3to5[0]) in {("A", "U"), ("U", "A"), ("G", "U"), ("U", "G")}:
        dg += 0.45
    if (top[-1], bot_3to5[-1]) in {("A", "U"), ("U", "A"), ("G", "U"), ("U", "G")}:
        dg += 0.45
    for i in range(n - 1):
        t = top[i : i + 2]
        b = bot_3to5[i : i + 2]
        if (t, b) in NN_DG37:
            dg += NN_DG37[(t, b)]
        elif (b[::-1], t[::-1]) in NN_DG37:
            dg += NN_DG37[(b[::-1], t[::-1])]
        else:
            # Fallback if a rare G:U stacking permutation is missing
            both_wc = (t[0], b[0]) in WC_PAIRS and (t[1], b[1]) in WC_PAIRS
            dg += -1.8 if both_wc else -1.0
    return dg


def best_asd_duplex(mrna_5to3: str, asd_5to3: str) -> Dict[str, object]:
    """Best ungapped Watson-Crick + G:U wobble hybridization between mRNA and 16S aSD tail."""
    m = mrna_5to3.upper().replace("T", "U")
    a = asd_5to3.upper().replace("T", "U")[::-1]  # now 3'->5'
    best_dg = 0.0
    best_wc_len = 0
    best_pair_len = 0
    best_info = None
    lm, la = len(m), len(a)
    for shift in range(-(la - 3), lm - 2):
        ms = max(0, shift)
        as_ = max(0, -shift)
        L = min(lm - ms, la - as_)
        if L < 3:
            continue
        i = 0
        while i < L:
            if (m[ms + i], a[as_ + i]) in VALID_PAIRS:
                j = i
                wc_run = 0
                cur_wc = 0
                while j < L and (m[ms + j], a[as_ + j]) in VALID_PAIRS:
                    if (m[ms + j], a[as_ + j]) in WC_PAIRS:
                        cur_wc += 1
                        if cur_wc > wc_run:
                            wc_run = cur_wc
                    else:
                        cur_wc = 0
                    j += 1
                sub_len = j - i
                if sub_len >= 3:
                    dg = pair_nn_dg(m[ms + i : ms + j], a[as_ + i : as_ + j])
                    if dg < best_dg:
                        best_dg = dg
                        best_info = (m[ms + i : ms + j], a[as_ + i : as_ + j][::-1], ms + i, sub_len, wc_run)
                if sub_len > best_pair_len:
                    best_pair_len = sub_len
                if wc_run > best_wc_len:
                    best_wc_len = wc_run
                i = j
            else:
                i += 1
    return {
        "best_dg37": round(best_dg, 3) if best_info else 0.0,
        "best_wc_run": best_wc_len,
        "best_pair_run": best_pair_len,
        "mrna_sub": best_info[0] if best_info else "",
        "asd_sub_5to3": best_info[1] if best_info else "",
        "mrna_offset": best_info[2] if best_info else -1,
    }


def motif_vs_asd(motif: str, asd_5to3: str) -> Dict[str, object]:
    """Exact antiparallel alignment of a specific RBS motif against a 16S 3'-end tail."""
    m = motif.upper().replace("T", "U")
    t = asd_5to3.upper().replace("T", "U")
    r = rc_rna(m)
    idx = t.find(r)
    if idx >= 0:
        dg = pair_nn_dg(m, r[::-1])
        return {
            "exact_wc": True,
            "wc_matches": len(m),
            "gu_wobbles": 0,
            "pos_5to3": idx,
            "asd_site": t[idx : idx + len(m)],
            "dg37": round(dg, 3),
        }
    best = (-1.0, 0, 0, -1, "", 0.0)
    for i in range(len(t) - len(m) + 1):
        sub = t[i : i + len(m)]
        rev_sub = sub[::-1]
        wc = sum(1 for x, y in zip(m, rev_sub) if (x, y) in WC_PAIRS)
        gu = sum(1 for x, y in zip(m, rev_sub) if (x, y) in {("G", "U"), ("U", "G")})
        sc = wc + 0.5 * gu
        if sc > best[0]:
            # compute dg only on contiguous valid stretch if any
            if wc + gu == len(m):
                dg = pair_nn_dg(m, rev_sub)
            else:
                dg = 0.0
                # longest valid run
                k = 0
                while k < len(m):
                    if (m[k], rev_sub[k]) in VALID_PAIRS:
                        k2 = k
                        while k2 < len(m) and (m[k2], rev_sub[k2]) in VALID_PAIRS:
                            k2 += 1
                        if k2 - k >= 2:
                            dg = min(dg, pair_nn_dg(m[k:k2], rev_sub[k:k2]))
                        k = k2
                    else:
                        k += 1
            best = (sc, wc, gu, i, sub, dg)
    return {
        "exact_wc": False,
        "wc_matches": best[1],
        "gu_wobbles": best[2],
        "pos_5to3": best[3],
        "asd_site": best[4],
        "dg37": round(best[5], 3),
    }


# ---------------------------------------------------------------------------
# Exact Altschul-Erickson (1985) dinucleotide-preserving shuffle
# ---------------------------------------------------------------------------
_BASE_TO_INT = {"A": 0, "C": 1, "G": 2, "T": 3}
_INT_TO_BASE = ("A", "C", "G", "T")


def dinuc_shuffle_exact(seq: str, rng: random.Random) -> str:
    """Exact uniform Eulerian-trail dinucleotide-preserving shuffle (Altschul & Erickson 1985)."""
    n = len(seq)
    if n <= 3:
        return seq
    rr = rng.random
    seq_i = [_BASE_TO_INT[c] for c in seq]
    adj: List[List[int]] = [[], [], [], []]
    for i in range(n - 1):
        adj[seq_i[i]].append(seq_i[i + 1])
    end_node = seq_i[-1]
    verts = [v for v in (0, 1, 2, 3) if adj[v]]
    if len(verts) <= 1:
        return seq

    # Sample uniform spanning arborescence of last-edges rooted at end_node (<=4 nodes!)
    last_edge = [-1, -1, -1, -1]
    for _ in range(200):
        ok = True
        for v in verts:
            if v == end_node:
                continue
            outs = adj[v]
            last_edge[v] = outs[int(rr() * len(outs))]
        for v in verts:
            if v == end_node:
                continue
            cur = v
            steps = 0
            while cur != end_node:
                cur = last_edge[cur]
                steps += 1
                if cur == -1 or steps > 4:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            break
    else:
        in_tree = {end_node}
        last_edge = [-1, -1, -1, -1]
        for start in verts:
            if start in in_tree:
                continue
            path: Dict[int, int] = {}
            cur = start
            while cur not in in_tree:
                outs = adj[cur]
                nxt = outs[int(rr() * len(outs))]
                path[cur] = nxt
                cur = nxt
            cur = start
            while cur not in in_tree:
                in_tree.add(cur)
                last_edge[cur] = path[cur]
                cur = path[cur]

    lists: List[List[int]] = [[], [], [], []]
    for v in verts:
        rem = adj[v][:]
        if v != end_node:
            rem.remove(last_edge[v])
            rng.shuffle(rem)
            rem.append(last_edge[v])
        else:
            rng.shuffle(rem)
        lists[v] = rem

    pos = [0, 0, 0, 0]
    cur = seq_i[0]
    out_chars = [_INT_TO_BASE[cur]]
    for _ in range(n - 1):
        p = pos[cur]
        nxt = lists[cur][p]
        pos[cur] = p + 1
        out_chars.append(_INT_TO_BASE[nxt])
        cur = nxt
    return "".join(out_chars)


def selftest_dinuc_shuffle():
    rng = random.Random(42)
    for trial in range(100):
        s = "".join(rng.choice("ACGT") for _ in range(rng.randint(10, 30)))
        sh = dinuc_shuffle_exact(s, rng)
        assert len(sh) == len(s)
        assert sh[0] == s[0] and sh[-1] == s[-1]
        assert collections.Counter(sh) == collections.Counter(s)
        d1 = collections.Counter(s[i : i + 2] for i in range(len(s) - 1))
        d2 = collections.Counter(sh[i : i + 2] for i in range(len(sh) - 1))
        assert d1 == d2, f"Dinucleotide mismatch on {s} -> {sh}"


# ---------------------------------------------------------------------------
# Task 1: 16S rRNA 3'-end anti-Shine-Dalgarno (aSD) survey
# ---------------------------------------------------------------------------
def run_nhmmer_batch(fna_paths: List[Tuple[str, str]], hmm_arch: Path, hmm_bact: Path) -> List[Dict]:
    """Scan a batch of (acc, fna_path) genomes against archaeal & bacterial SSU HMMs."""
    hits = []
    seq_map: Dict[str, str] = {}
    with tempfile.NamedTemporaryFile("w", suffix=".fna", delete=False) as tf:
        tmp_fna = tf.name
        for acc, path in fna_paths:
            for rec in SeqIO.parse(path, "fasta"):
                key = f"{acc}__{rec.id}"
                s = str(rec.seq).upper()
                seq_map[key] = s
                tf.write(f">{key}\n{s}\n")
    tbl_a = tmp_fna + ".arch.tbl"
    tbl_b = tmp_fna + ".bact.tbl"
    try:
        subprocess.run(
            ["nhmmer", "--cpu", "4", "--noali", "-E", "1e-10", "--tblout", tbl_a, str(hmm_arch), tmp_fna],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True,
        )
        subprocess.run(
            ["nhmmer", "--cpu", "4", "--noali", "-E", "1e-10", "--tblout", tbl_b, str(hmm_bact), tmp_fna],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True,
        )

        def parse_tbl(path: str) -> Dict[str, Dict]:
            d: Dict[str, Dict] = {}
            with open(path) as f:
                for line in f:
                    if line.startswith("#"):
                        continue
                    p = line.split()
                    if len(p) < 15:
                        continue
                    tname = p[0]
                    rec = {
                        "tname": tname,
                        "hfrom": int(p[4]), "hto": int(p[5]),
                        "afrom": int(p[6]), "ato": int(p[7]),
                        "sqlen": int(p[10]),
                        "strand": p[11],
                        "evalue": float(p[12]),
                        "score": float(p[13]),
                    }
                    prev = d.get(tname)
                    if prev is None or rec["score"] > prev["score"]:
                        d[tname] = rec
            return d

        da = parse_tbl(tbl_a)
        db = parse_tbl(tbl_b)
        for tname in set(da) | set(db):
            ha = da.get(tname)
            hb = db.get(tname)
            asc = ha["score"] if ha else 0.0
            bsc = hb["score"] if hb else 0.0
            best_dom = "Archaea" if asc > bsc else "Bacteria"
            h = ha if asc > bsc else hb
            # Check 3'-end coverage
            hmm_len_thresh = 1460 if best_dom == "Archaea" else 1510
            if h is None or h["hto"] < hmm_len_thresh:
                continue
            seq = seq_map[tname]
            if h["strand"] == "+":
                end_pos = h["ato"]  # 1-based inclusive
                s_start = max(0, end_pos - 55)
                s_end = min(len(seq), end_pos + 30)
                tail_dna = seq[s_start:s_end]
                rel_end = end_pos - s_start
            else:
                end_pos = h["ato"] - 1  # 0-based inclusive
                s_start = max(0, end_pos - 30)
                s_end = min(len(seq), end_pos + 55)
                tail_dna = rc(seq[s_start:s_end])
                rel_end = s_end - end_pos
            core = tail_dna[:rel_end]
            idx = core.rfind("GATCACCTCC")
            anchor_found = "GATCACCTCC"
            if idx == -1:
                idx = core.rfind("ATCACCTCC")
                if idx != -1:
                    idx = max(0, idx - 1)
                    anchor_found = "ATCACCTCC"
            if idx == -1:
                idx = core.rfind("GATCACC")
                if idx != -1:
                    anchor_found = "GATCACC"
            if idx == -1:
                idx = core.rfind("CACCTCC")
                if idx != -1:
                    idx = max(0, idx - 3)
                    anchor_found = "CACCTCC"
            if idx == -1:
                tail_16 = core[-16:] if len(core) >= 16 else core
                tail_25_ext = tail_dna[-25:]
                anchor_found = "NONE"
            else:
                # 5 nt upstream of GATCACCTCC through +15 nt past G (total 25 nt, covering 10-nt core + 10-nt tail/ITS)
                st = max(0, idx - 2)
                tail_16 = tail_dna[idx : idx + 16]
                tail_25_ext = tail_dna[st : idx + 25]
            acc, contig = tname.split("__", 1)
            hits.append({
                "accession": acc,
                "contig": contig,
                "sqlen": h["sqlen"],
                "strand": h["strand"],
                "hmm_domain_call": best_dom,
                "arch_score": round(asc, 1),
                "bact_score": round(bsc, 1),
                "hmm_from": h["hfrom"],
                "hmm_to": h["hto"],
                "anchor": anchor_found,
                "tail_16_rna": tail_16.replace("T", "U"),
                "tail_ext_rna": tail_25_ext.replace("T", "U"),
                "core_3end_to_hmm_end": core[-12:].replace("T", "U"),
            })
    finally:
        for p in (tmp_fna, tbl_a, tbl_b):
            if os.path.exists(p):
                os.remove(p)
    return hits


def run_task1_16s_asd(p3_cache: Path, panel: List[Dict]) -> Tuple[List[Dict], Dict]:
    print("=== TASK 1: Empirical 16S rRNA 3'-end aSD tail survey ===")
    hmm_arch = p3_cache / "rfam" / "RF01959_arch16S.hmm"
    hmm_bact = p3_cache / "rfam" / "RF00177_bact16S.hmm"
    if not (hmm_arch.exists() and hmm_bact.exists()):
        raise FileNotFoundError(f"Missing Rfam HMMs in {p3_cache / 'rfam'}")

    # Meta lookup
    meta: Dict[str, Dict] = {}
    sokp_dir = CACHE_ROOT / "shared" / "sokp01_genomes"
    sokp_files = sorted(sokp_dir.glob("*.fna"))
    for fn in sokp_files:
        acc = fn.stem
        meta[acc] = {"domain": "Archaea", "phylum_label": "Asgardarchaeota/Lokiarchaeia", "family": "f__SOKP01", "organism_name": "f__SOKP01 MAG"}
    ref_dir = p3_cache / "ref_genomes"
    for p in panel:
        meta[p["accession"]] = p

    all_inputs: List[Tuple[str, str]] = [(fn.stem, str(fn)) for fn in sokp_files]
    for p in panel:
        fp = ref_dir / f"{p['accession']}.fna"
        if fp.exists():
            all_inputs.append((p["accession"], str(fp)))

    print(f"Scanning {len(all_inputs)} genomes (196 SOKP01 + {len(all_inputs)-len(sokp_files)} reference)...")
    all_hits: List[Dict] = []
    for i in range(0, len(all_inputs), 25):
        batch = all_inputs[i : i + 25]
        all_hits.extend(run_nhmmer_batch(batch, hmm_arch, hmm_bact))

    # Attach metadata and flag putative MAG contaminants
    rows: List[Dict] = []
    for h in all_hits:
        m = meta.get(h["accession"], {})
        exp_dom = m.get("domain", "Unknown")
        is_concordant = (h["hmm_domain_call"] == exp_dom)
        # Analyze base-pairing on conserved 16S 3'-end: GGAUCACCUCCU + next 4 nt (16 nt total starting at G of GAUCACCTCC -> wait tail_ext_rna starts 2 nt before G -> GG + GAUCACCUCC...)
        asd_rna = h["tail_ext_rna"][:18] if h["anchor"] == "GATCACCTCC" else h["tail_16_rna"]
        m_ggtga = motif_vs_asd("GGTGA", asd_rna)
        m_aggag = motif_vs_asd("AGGAG", asd_rna)
        m_ggag = motif_vs_asd("GGAG", asd_rna)
        m_gagga = motif_vs_asd("GAGGA", asd_rna)
        m_gagg = motif_vs_asd("GAGG", asd_rna)
        m_ggagg = motif_vs_asd("GGAGG", asd_rna)
        rows.append({
            "domain": exp_dom,
            "phylum_label": m.get("phylum_label", ""),
            "family": m.get("family", ""),
            "accession": h["accession"],
            "organism_name": m.get("organism_name", "").replace("\t", " "),
            "contig": h["contig"],
            "sqlen": h["sqlen"],
            "strand": h["strand"],
            "hmm_domain_call": h["hmm_domain_call"],
            "domain_concordant": is_concordant,
            "arch_score": h["arch_score"],
            "bact_score": h["bact_score"],
            "hmm_to": h["hmm_to"],
            "anchor": h["anchor"],
            "tail_16_rna": h["tail_16_rna"],
            "tail_ext_rna": h["tail_ext_rna"],
            "ggtga_exact_wc": m_ggtga["exact_wc"],
            "ggtga_wc_gu": f"{m_ggtga['wc_matches']}/{m_ggtga['gu_wobbles']}",
            "ggtga_dg37": m_ggtga["dg37"],
            "aggag_exact_wc": m_aggag["exact_wc"],
            "aggag_wc_gu": f"{m_aggag['wc_matches']}/{m_aggag['gu_wobbles']}",
            "aggag_dg37": m_aggag["dg37"],
            "ggag_exact_wc": m_ggag["exact_wc"],
            "gagga_exact_wc": m_gagga["exact_wc"],
            "gagga_wc_gu": f"{m_gagga['wc_matches']}/{m_gagga['gu_wobbles']}",
            "gagga_dg37": m_gagga["dg37"],
            "gagg_exact_wc": m_gagg["exact_wc"],
            "ggagg_exact_wc": m_ggagg["exact_wc"],
        })

    # Write tracked TSV
    tsv_path = DATA_DIR / "p3_16s_asd_tails.tsv"
    cols = list(rows[0].keys()) if rows else []
    with open(tsv_path, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(str(r[c]) for c in cols) + "\n")

    # Summarize per family (concordant hits only)
    concordant = [r for r in rows if r["domain_concordant"] and r["anchor"] in ("GATCACCTCC", "ATCACCTCC")]
    by_fam: Dict[str, List[Dict]] = collections.defaultdict(list)
    for r in concordant:
        by_fam[r["family"]].append(r)

    fam_summary = {}
    for fam, items in sorted(by_fam.items()):
        tails = collections.Counter(x["tail_16_rna"][:14] for x in items)
        pos11 = collections.Counter(x["tail_16_rna"][11] for x in items if len(x["tail_16_rna"]) > 11)
        pos12 = collections.Counter(x["tail_16_rna"][12] for x in items if len(x["tail_16_rna"]) > 12)
        pos13 = collections.Counter(x["tail_16_rna"][13] for x in items if len(x["tail_16_rna"]) > 13)
        dom = items[0]["domain"]
        fam_summary[fam] = {
            "domain": dom,
            "phylum_label": items[0]["phylum_label"],
            "n_hits": len(items),
            "n_genomes": len({x["accession"] for x in items}),
            "top_tail_14_rna": tails.most_common(1)[0][0],
            "top_tail_frac": round(tails.most_common(1)[0][1] / len(items), 3),
            "tail_14_counts": dict(tails.most_common(5)),
            "pos11_base_after_CCUCCU": dict(pos11),
            "pos12_base": dict(pos12),
            "pos13_base": dict(pos13),
            "frac_ggtga_exact_wc": round(sum(x["ggtga_exact_wc"] for x in items) / len(items), 3),
            "frac_aggag_exact_wc": round(sum(x["aggag_exact_wc"] for x in items) / len(items), 3),
            "frac_ggagg_exact_wc": round(sum(x["ggagg_exact_wc"] for x in items) / len(items), 3),
            "frac_ggag_exact_wc": round(sum(x["ggag_exact_wc"] for x in items) / len(items), 3),
            "frac_gagga_exact_wc": round(sum(x["gagga_exact_wc"] for x in items) / len(items), 3),
            "frac_gagga_gu_wobble_5bp": round(sum(1 for x in items if x["gagga_wc_gu"] == "4/1") / len(items), 3),
            "median_ggtga_dg37": float(np.median([x["ggtga_dg37"] for x in items])),
            "median_aggag_dg37": float(np.median([x["aggag_dg37"] for x in items])),
            "median_gagga_dg37": float(np.median([x["gagga_dg37"] for x in items])),
        }

    # Global archaeal vs bacterial comparison on pos11 (A vs U right after GAUCACCUCCU)
    arch_conc = [r for r in concordant if r["domain"] == "Archaea" and len(r["tail_16_rna"]) > 11]
    bact_conc = [r for r in concordant if r["domain"] == "Bacteria" and len(r["tail_16_rna"]) > 11]
    arch_pos11 = collections.Counter(r["tail_16_rna"][11] for r in arch_conc)
    bact_pos11 = collections.Counter(r["tail_16_rna"][11] for r in bact_conc)
    contam_hits = [r for r in rows if not r["domain_concordant"]]

    summary = {
        "n_total_hits": len(rows),
        "n_concordant_anchored": len(concordant),
        "n_domain_discordant_flagged": len(contam_hits),
        "discordant_examples": [
            {"family": r["family"], "accession": r["accession"], "contig": r["contig"],
             "expected_domain": r["domain"], "hmm_call": r["hmm_domain_call"],
             "arch_score": r["arch_score"], "bact_score": r["bact_score"], "tail_16_rna": r["tail_16_rna"]}
            for r in contam_hits[:20]
        ],
        "archaea_pos11_after_GAUCACCUCCU": dict(arch_pos11),
        "bacteria_pos11_after_GAUCACCUCCU": dict(bact_pos11),
        "archaea_frac_ggtga_exact": round(sum(r["ggtga_exact_wc"] for r in arch_conc) / max(1, len(arch_conc)), 4),
        "bacteria_frac_ggtga_exact": round(sum(r["ggtga_exact_wc"] for r in bact_conc) / max(1, len(bact_conc)), 4),
        "archaea_frac_aggag_exact": round(sum(r["aggag_exact_wc"] for r in arch_conc) / max(1, len(arch_conc)), 4),
        "bacteria_frac_aggag_exact": round(sum(r["aggag_exact_wc"] for r in bact_conc) / max(1, len(bact_conc)), 4),
        "archaea_frac_gagga_gu_5of5": round(sum(1 for r in arch_conc if r["gagga_wc_gu"] in ("5/0", "4/1")) / max(1, len(arch_conc)), 4),
        "bacteria_frac_gagga_gu_5of5": round(sum(1 for r in bact_conc if r["gagga_wc_gu"] in ("5/0", "4/1")) / max(1, len(bact_conc)), 4),
        "by_family": fam_summary,
    }
    print(f"Task 1 done: {len(concordant)} concordant anchored 16S 3'-ends across {len(fam_summary)} families; {len(contam_hits)} discordant hits flagged.")
    print(f"  Archaea pos11 after GAUCACCUCCU: {dict(arch_pos11)} | Bacteria pos11: {dict(bact_pos11)}")
    return rows, summary


# ---------------------------------------------------------------------------
# Gene / ORF extraction helpers
# ---------------------------------------------------------------------------
def parse_gff_cds(gff_path: Path, seqs: Dict[str, str]) -> List[Dict]:
    """Parse official NCBI PGAP GFF3 CDS features (complete, phase-0, valid start codon)."""
    raw = []
    with open(gff_path) as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            seqid, _, _, s_str, e_str, _, strand, phase, attrs = parts
            if seqid not in seqs:
                continue
            if "pseudo=true" in attrs or "partial=true" in attrs:
                continue
            if phase != "0":
                continue
            s0 = int(s_str) - 1
            e0 = int(e_str)
            if (e0 - s0) < 90 or (e0 - s0) % 3 != 0:
                continue
            raw.append((seqid, s0, e0, strand, attrs))

    # Deduplicate isoforms/identical coords, sort for intergenic distance
    seen = set()
    by_contig: Dict[str, List[Tuple]] = collections.defaultdict(list)
    for item in raw:
        key = item[:4]
        if key not in seen:
            seen.add(key)
            by_contig[item[0]].append(item)

    orfs = []
    for seqid, items in by_contig.items():
        seq = seqs[seqid]
        L = len(seq)
        # Compute intergenic distance on each strand independently (and nearest same-strand upstream gene)
        items.sort(key=lambda x: (x[1], x[2]))
        plus = [x for x in items if x[3] == "+"]
        minus = [x for x in items if x[3] == "-"]

        for idx, (_, s0, e0, strand, attrs) in enumerate(plus):
            start_cod = seq[s0 : s0 + 3]
            if start_cod not in START_CODONS_PROK:
                continue
            if s0 < 20:
                continue
            up = seq[s0 - 20 : s0 - 3]
            if "N" in up or len(up) != 17:
                continue
            up_ext = seq[s0 - 25 : s0 - 3] if s0 >= 25 else ""
            internal = seq[s0 + 39 : s0 + 56] if (e0 - s0) >= 60 and s0 + 56 <= L else ""
            igd = (s0 - plus[idx - 1][2]) if idx > 0 else 9999
            overlap_junc = seq[max(0, s0 - 2) : s0 + 4] if (idx > 0 and -10 <= igd <= 0) else ""
            m_prod = re.search(r"product=([^;]+)", attrs)
            orfs.append({
                "contig": seqid, "start": s0, "end": e0, "strand": "+",
                "cds_seq": seq[s0:e0], "start_codon": start_cod, "stop_codon": seq[e0 - 3 : e0],
                "up_20_4": up, "up_25_4": up_ext if ("N" not in up_ext and len(up_ext) == 22) else "",
                "internal_40_56": internal if ("N" not in internal and len(internal) == 17) else "",
                "igd_same_strand": igd,
                "overlap_junction": overlap_junc,
                "partial_5p": False,
                "product": m_prod.group(1) if m_prod else "",
            })

        minus_rev = sorted(minus, key=lambda x: x[2], reverse=True)
        for idx, (_, s0, e0, strand, attrs) in enumerate(minus_rev):
            start_cod = rc(seq[e0 - 3 : e0])
            if start_cod not in START_CODONS_PROK:
                continue
            if e0 + 20 > L:
                continue
            up = rc(seq[e0 + 3 : e0 + 20])
            if "N" in up or len(up) != 17:
                continue
            up_ext = rc(seq[e0 + 3 : e0 + 25]) if e0 + 25 <= L else ""
            internal = rc(seq[e0 - 56 : e0 - 39]) if (e0 - s0) >= 60 and e0 - 56 >= 0 else ""
            igd = (minus_rev[idx - 1][1] - e0) if idx > 0 else 9999
            overlap_junc = rc(seq[e0 - 4 : min(L, e0 + 2)]) if (idx > 0 and -10 <= igd <= 0) else ""
            m_prod = re.search(r"product=([^;]+)", attrs)
            orfs.append({
                "contig": seqid, "start": s0, "end": e0, "strand": "-",
                "cds_seq": rc(seq[s0:e0]), "start_codon": start_cod, "stop_codon": rc(seq[s0 : s0 + 3]),
                "up_20_4": up, "up_25_4": up_ext if ("N" not in up_ext and len(up_ext) == 22) else "",
                "internal_40_56": internal if ("N" not in internal and len(internal) == 17) else "",
                "igd_same_strand": igd,
                "overlap_junction": overlap_junc,
                "partial_5p": False,
                "product": m_prod.group(1) if m_prod else "",
            })
    return orfs


def call_orfs_sd_free(seqs: Dict[str, str], min_aa: int = 100, start_codons=START_CODONS_PROK, max_overlap_nt: int = 60, allow_partial: bool = False) -> List[Dict]:
    """Transparent, Shine-Dalgarno-free longest-ORF caller (zero RBS bias!).

    Between consecutive in-frame stop codons, selects the most upstream valid start codon.
    Resolves overlapping candidates greedily by descending ORF length (allowing <= max_overlap_nt overlap).
    """
    all_orfs: List[Dict] = []
    for seqid, seq in seqs.items():
        L = len(seq)
        cands = []
        for strand in ("+", "-"):
            s = seq if strand == "+" else rc(seq)
            for frame in (0, 1, 2):
                pos = frame
                seg_start = frame
                # Track whether we have seen an upstream stop codon
                seen_stop = False
                first_start_in_seg = None
                while pos + 3 <= L:
                    cod = s[pos : pos + 3]
                    if cod in STOP_CODONS_STD:
                        if first_start_in_seg is not None:
                            nt_len = (pos + 3) - first_start_in_seg
                            if nt_len >= min_aa * 3:
                                cands.append((nt_len, strand, first_start_in_seg, pos + 3, False, s))
                        elif allow_partial and not seen_stop and (pos + 3 - seg_start) >= min_aa * 3:
                            cands.append((pos + 3 - seg_start, strand, seg_start, pos + 3, True, s))
                        seen_stop = True
                        first_start_in_seg = None
                        seg_start = pos + 3
                    elif cod in start_codons and first_start_in_seg is None:
                        first_start_in_seg = pos
                    pos += 3
                # Contig-end partial ORF
                if allow_partial and first_start_in_seg is not None and (pos - first_start_in_seg) >= min_aa * 3:
                    cands.append((pos - first_start_in_seg, strand, first_start_in_seg, pos, False, s))

        # Convert coords to forward-strand [f0, f1) and filter overlaps greedily by length
        cands.sort(key=lambda x: x[0], reverse=True)
        accepted = []
        for nt_len, strand, a0, a1, part5, s in cands:
            f0, f1 = (a0, a1) if strand == "+" else (L - a1, L - a0)
            ok = True
            for _, _, _, _, _, _, pf0, pf1 in accepted:
                ov = min(f1, pf1) - max(f0, pf0)
                if ov > max_overlap_nt:
                    ok = False
                    break
            if ok:
                accepted.append((nt_len, strand, a0, a1, part5, s, f0, f1))

        # Compute same-strand intergenic distances
        for strand in ("+", "-"):
            st_items = [x for x in accepted if x[1] == strand]
            st_items.sort(key=lambda x: x[2])
            for idx, (nt_len, _, a0, a1, part5, s, f0, f1) in enumerate(st_items):
                up = s[a0 - 20 : a0 - 3] if (not part5 and a0 >= 20) else ""
                if len(up) != 17 or "N" in up:
                    up = ""
                up_ext = s[a0 - 25 : a0 - 3] if (not part5 and a0 >= 25) else ""
                if len(up_ext) != 22 or "N" in up_ext:
                    up_ext = ""
                internal = s[a0 + 39 : a0 + 56] if (a1 - a0) >= 60 and a0 + 56 <= L else ""
                if len(internal) != 17 or "N" in internal:
                    internal = ""
                igd = (a0 - st_items[idx - 1][3]) if idx > 0 else 9999
                ov_junc = s[max(0, a0 - 2) : a0 + 4] if (idx > 0 and -10 <= igd <= 0) else ""
                cds_seq = s[a0:a1]
                all_orfs.append({
                    "contig": seqid, "start": f0, "end": f1, "strand": strand,
                    "cds_seq": cds_seq,
                    "start_codon": cds_seq[:3],
                    "stop_codon": cds_seq[-3:],
                    "up_20_4": up,
                    "up_25_4": up_ext,
                    "internal_40_56": internal,
                    "igd_same_strand": igd,
                    "overlap_junction": ov_junc,
                    "partial_5p": part5,
                    "nt_len": nt_len,
                    "aa_len": nt_len // 3 - (1 if cds_seq[-3:] in STOP_CODONS_STD else 0),
                })
    return all_orfs


def parse_genbank_cds(gb_path: Path) -> Tuple[List[Dict], List[Dict]]:
    """Extract official RefSeq CDS starts (for RBS) + raw records (for ORF checks)."""
    orfs = []
    recs_out = []
    for rec in SeqIO.parse(gb_path, "genbank"):
        seq = str(rec.seq).upper()
        L = len(seq)
        recs_out.append({"id": rec.id, "desc": rec.description, "seq": seq, "len": L})
        cds_list = [f for f in rec.features if f.type == "CDS"]
        cds_list.sort(key=lambda f: (int(f.location.start), int(f.location.end)))
        prev_end = {}
        for feat in cds_list:
            # Skip partial 5' or join/ribosomal frameshift only if start missing
            if "pseudo" in feat.qualifiers:
                continue
            s0 = int(feat.location.start)
            e0 = int(feat.location.end)
            strand = "+" if feat.location.strand != -1 else "-"
            # Skip partial 5'
            if strand == "+" and hasattr(feat.location.start, "__class__") and "Before" in feat.location.start.__class__.__name__:
                continue
            if strand == "-" and "After" in feat.location.end.__class__.__name__:
                continue
            cds_seq = str(feat.extract(rec.seq)).upper()
            if len(cds_seq) < 90:
                continue
            start_cod = cds_seq[:3]
            if strand == "+":
                up = seq[s0 - 20 : s0 - 3] if s0 >= 20 else ""
                up_ext = seq[s0 - 25 : s0 - 3] if s0 >= 25 else ""
                internal = cds_seq[39:56] if len(cds_seq) >= 60 else ""
                igd = (s0 - prev_end["+"]) if "+" in prev_end else 9999
                ov_junc = seq[max(0, s0 - 2) : s0 + 4] if ("+" in prev_end and -10 <= igd <= 0) else ""
                prev_end["+"] = e0
            else:
                up = rc(seq[e0 + 3 : e0 + 20]) if e0 + 20 <= L else ""
                up_ext = rc(seq[e0 + 3 : e0 + 25]) if e0 + 25 <= L else ""
                internal = cds_seq[39:56] if len(cds_seq) >= 60 else ""
                igd = (s0 - prev_end["-"]) if "-" in prev_end else 9999
                ov_junc = ""
                prev_end["-"] = e0
            if len(up) != 17 or "N" in up:
                up = ""
            orfs.append({
                "contig": rec.id, "start": s0, "end": e0, "strand": strand,
                "cds_seq": cds_seq, "start_codon": start_cod, "stop_codon": cds_seq[-3:],
                "up_20_4": up, "up_25_4": up_ext if (len(up_ext) == 22 and "N" not in up_ext) else "",
                "internal_40_56": internal if (len(internal) == 17 and "N" not in internal) else "",
                "igd_same_strand": igd, "overlap_junction": ov_junc,
                "partial_5p": False,
                "product": feat.qualifiers.get("product", [""])[0],
            })
    return orfs, recs_out


# ---------------------------------------------------------------------------
# RBS motif scoring with mirrored, RC, internal, and Altschul-Erickson nulls
# ---------------------------------------------------------------------------
def _motif_hits(window: str) -> Dict[str, bool]:
    return {m: (m in window) for m in MOTIFS_ALL}


def _group_flags(window: str) -> Tuple[bool, bool, bool, bool]:
    ggtga = "GGTGA" in window
    b2 = ("GGAG" in window) or ("GAGGA" in window)
    b4a = any(m in window for m in BACT_4MOT_A)
    b4b = any(m in window for m in BACT_4MOT_B)
    return ggtga, b2, b4a, b4b


def _compute_share(ex_ggtga: float, ex_bact: float) -> Optional[float]:
    g = max(0.0, ex_ggtga)
    b = max(0.0, ex_bact)
    denom = g + b
    if denom <= 0.005:  # suppress noise when neither motif has meaningful excess (<0.5% above chance)
        return None
    return g / denom


def _compute_share_unfiltered(ex_ggtga: float, ex_bact: float) -> Optional[float]:
    g = max(0.0, ex_ggtga)
    b = max(0.0, ex_bact)
    if g + b <= 0:
        return None
    return g / (g + b)


def analyze_rbs_orfs(
    orfs: List[Dict],
    n_shuffles: int = 40,
    max_orfs_for_null: int = 1200,
    seed: int = 216,
    asd_tail_rna: Optional[str] = None,
) -> Dict:
    """Compute exact upstream (-20..-4) RBS metrics + 4 independent null controls."""
    _acgt = set("ACGT")
    valid = [o for o in orfs if not o.get("partial_5p") and len(o.get("up_20_4", "")) == 17 and set(o["up_20_4"]) <= _acgt]
    n_all = len(valid)
    if n_all == 0:
        return {"n_starts": 0}

    rng = random.Random(seed)
    sub = valid if n_all <= max_orfs_for_null else rng.sample(valid, max_orfs_for_null)
    n_sub = len(sub)

    # Observed counts across ALL valid starts
    obs_mot = collections.Counter()
    obs_grp = collections.Counter()  # ggtga, b2, b4a, b4b, any_2mot, any_4motA, any_4motB, aggag
    spacer_ggtga = collections.Counter()
    spacer_b2 = collections.Counter()
    spacer_aggag = collections.Counter()
    spacer_any = collections.Counter()
    start_codons = collections.Counter()
    n_leaderless_lt5 = 0
    n_overlap_le0 = 0
    n_first_op = 0
    n_later_op = 0
    overlap_types = collections.Counter()

    for o in valid:
        w = o["up_20_4"]
        for m in MOTIFS_ALL:
            if m in w:
                obs_mot[m] += 1
        g, b2, b4a, b4b = _group_flags(w)
        obs_grp["ggtga"] += int(g)
        obs_grp["b2"] += int(b2)
        obs_grp["b4a"] += int(b4a)
        obs_grp["b4b"] += int(b4b)
        obs_grp["any_2mot"] += int(g or b2)
        obs_grp["any_4motA"] += int(g or b4a)
        obs_grp["any_4motB"] += int(g or b4b)
        obs_grp["aggag"] += int("AGGAG" in w)
        if g:
            i = w.rfind("GGTGA")
            sp = 15 - i  # spacer nt between 3' end of motif and +1
            spacer_ggtga[sp] += 1
            spacer_any[sp] += 1
        if b2:
            best_i = max(w.rfind("GGAG") + 3 if "GGAG" in w else -1, w.rfind("GAGGA") + 4 if "GAGGA" in w else -1)
            sp = 19 - best_i
            spacer_b2[sp] += 1
            if not g:
                spacer_any[sp] += 1
        if "AGGAG" in w:
            spacer_aggag[15 - w.rfind("AGGAG")] += 1
        start_codons[o.get("start_codon", "UNK")] += 1
        igd = o.get("igd_same_strand", 9999)
        if igd >= 50:
            n_first_op += 1
        else:
            n_later_op += 1
        if igd <= 0:
            n_overlap_le0 += 1
        if 0 <= igd < 5:
            n_leaderless_lt5 += 1
        ovj = o.get("overlap_junction", "")
        if ovj:
            overlap_types[ovj] += 1

    # Subsample observed rates + 4 null controls (rev, rc, internal, dinuc shuffle)
    sub_obs = collections.Counter()
    rev_cnt = collections.Counter()
    rc_cnt = collections.Counter()
    int_cnt = collections.Counter()
    n_int = 0
    din_cnt = collections.Counter()
    din_mot = collections.Counter()

    # Track per-shuffle distribution on viral/small sets for exact empirical p-values
    track_emp = n_sub <= 300 and n_shuffles >= 100
    emp_any2 = [0] * n_shuffles if track_emp else []
    emp_ggtga = [0] * n_shuffles if track_emp else []
    emp_b2 = [0] * n_shuffles if track_emp else []
    emp_b4a = [0] * n_shuffles if track_emp else []

    for o in sub:
        w = o["up_20_4"]
        g, b2, b4a, b4b = _group_flags(w)
        sub_obs["ggtga"] += int(g)
        sub_obs["b2"] += int(b2)
        sub_obs["b4a"] += int(b4a)
        sub_obs["b4b"] += int(b4b)
        sub_obs["any_2mot"] += int(g or b2)
        sub_obs["any_4motA"] += int(g or b4a)
        sub_obs["aggag"] += int("AGGAG" in w)
        for m in MOTIFS_ALL:
            if m in w:
                sub_obs[f"m_{m}"] += 1

        # Null 1: mirrored (reversed) sequence w[::-1]
        wr = w[::-1]
        gr, b2r, b4ar, b4br = _group_flags(wr)
        rev_cnt["ggtga"] += int(gr); rev_cnt["b2"] += int(b2r); rev_cnt["b4a"] += int(b4ar); rev_cnt["b4b"] += int(b4br)
        rev_cnt["any_2mot"] += int(gr or b2r); rev_cnt["any_4motA"] += int(gr or b4ar); rev_cnt["aggag"] += int("AGGAG" in wr)

        # Null 2: reverse-complement rc(w)
        wc = rc(w)
        gc_, b2c, b4ac, b4bc = _group_flags(wc)
        rc_cnt["ggtga"] += int(gc_); rc_cnt["b2"] += int(b2c); rc_cnt["b4a"] += int(b4ac); rc_cnt["b4b"] += int(b4bc)
        rc_cnt["any_2mot"] += int(gc_ or b2c); rc_cnt["any_4motA"] += int(gc_ or b4ac); rc_cnt["aggag"] += int("AGGAG" in wc)

        # Null 3: internal coding window (+40..+56)
        wi = o.get("internal_40_56", "")
        if len(wi) == 17:
            n_int += 1
            gi, b2i, b4ai, b4bi = _group_flags(wi)
            int_cnt["ggtga"] += int(gi); int_cnt["b2"] += int(b2i); int_cnt["b4a"] += int(b4ai); int_cnt["b4b"] += int(b4bi)
            int_cnt["any_2mot"] += int(gi or b2i); int_cnt["any_4motA"] += int(gi or b4ai); int_cnt["aggag"] += int("AGGAG" in wi)

        # Null 4: exact Altschul-Erickson dinucleotide-preserving shuffle
        for s_idx in range(n_shuffles):
            ws = dinuc_shuffle_exact(w, rng)
            gs, b2s, b4as, b4bs = _group_flags(ws)
            din_cnt["ggtga"] += int(gs)
            din_cnt["b2"] += int(b2s)
            din_cnt["b4a"] += int(b4as)
            din_cnt["b4b"] += int(b4bs)
            din_cnt["any_2mot"] += int(gs or b2s)
            din_cnt["any_4motA"] += int(gs or b4as)
            din_cnt["aggag"] += int("AGGAG" in ws)
            if track_emp:
                emp_ggtga[s_idx] += int(gs)
                emp_b2[s_idx] += int(b2s)
                emp_b4a[s_idx] += int(b4as)
                emp_any2[s_idx] += int(gs or b2s)
            for m in MOTIFS_ALL:
                if m in ws:
                    din_mot[m] += 1

    # Convert to rates
    tot_din = n_sub * n_shuffles
    obs_r = {k: sub_obs[k] / n_sub for k in ("ggtga", "b2", "b4a", "b4b", "any_2mot", "any_4motA", "aggag")}
    rev_r = {k: rev_cnt[k] / n_sub for k in obs_r}
    rc_r = {k: rc_cnt[k] / n_sub for k in obs_r}
    int_r = {k: (int_cnt[k] / n_int if n_int else 0.0) for k in obs_r}
    din_r = {k: din_cnt[k] / tot_din for k in obs_r}

    # All-starts raw rates
    all_raw_r = {k: obs_grp[k] / n_all for k in ("ggtga", "b2", "b4a", "b4b", "any_2mot", "any_4motA", "any_4motB", "aggag")}
    all_mot_r = {m: obs_mot[m] / n_all for m in MOTIFS_ALL}
    din_mot_r = {m: din_mot[m] / tot_din for m in MOTIFS_ALL}

    # Excess above each control
    ex_rev = {k: obs_r[k] - rev_r[k] for k in obs_r}
    ex_rc = {k: obs_r[k] - rc_r[k] for k in obs_r}
    ex_int = {k: obs_r[k] - int_r[k] for k in obs_r}
    ex_din = {k: obs_r[k] - din_r[k] for k in obs_r}

    # Additive individual motif excesses (GGTGA vs GGAG + GAGGA)
    ex_din_ggag = (sub_obs["m_GGAG"] / n_sub) - din_mot_r["GGAG"]
    ex_din_gagga = (sub_obs["m_GAGGA"] / n_sub) - din_mot_r["GAGGA"]

    # Optional empirical aSD hybridization energy vs reference tail
    mean_dg37 = None
    frac_strong_asd = None
    if asd_tail_rna:
        dgs = [best_asd_duplex(o["up_20_4"], asd_tail_rna)["best_dg37"] for o in sub[:400]]
        mean_dg37 = float(np.mean(dgs))
        frac_strong_asd = sum(1 for x in dgs if x <= -4.0) / len(dgs)

    # First- vs later-operon split (raw rates & GGTGA share vs dinuc null not repeated; raw share + simple excess)
    up_gc = float(np.mean([sum(1 for ch in o["up_20_4"] if ch in "GC") / 17.0 for o in valid]))
    up_pur = float(np.mean([sum(1 for ch in o["up_20_4"] if ch in "AG") / 17.0 for o in valid]))

    res = {
        "n_starts": n_all,
        "n_starts_null_eval": n_sub,
        "n_shuffles_per_start": n_shuffles,
        "n_internal_ctrl": n_int,
        "upstream_gc": up_gc,
        "upstream_purine_ag": up_pur,
        "start_codon_frac": {k: start_codons[k] / n_all for k in ("ATG", "GTG", "TTG")},
        "n_first_operon": n_first_op,
        "n_later_operon": n_later_op,
        "frac_overlap_le0": n_overlap_le0 / n_all,
        "frac_leaderless_0_to_4nt": n_leaderless_lt5 / n_all,
        "top_overlap_junctions": dict(overlap_types.most_common(6)),
        # Raw rates (all starts)
        "raw_all": all_raw_r,
        "raw_motifs_all": all_mot_r,
        "dinuc_motifs": din_mot_r,
        # Subsample observed + 4 nulls
        "obs_sub": obs_r,
        "null_rev": rev_r,
        "null_rc": rc_r,
        "null_internal": int_r,
        "null_dinuc": din_r,
        # Excesses
        "excess_rev": ex_rev,
        "excess_rc": ex_rc,
        "excess_internal": ex_int,
        "excess_dinuc": ex_din,
        # GGTGA share across definitions & controls
        "ggtga_share_raw_2mot": all_raw_r["ggtga"] / max(1e-12, all_raw_r["ggtga"] + all_raw_r["b2"]),
        "ggtga_share_raw_4motA": all_raw_r["ggtga"] / max(1e-12, all_raw_r["ggtga"] + all_raw_r["b4a"]),
        "ggtga_share_raw_aggag": all_raw_r["ggtga"] / max(1e-12, all_raw_r["ggtga"] + all_raw_r["aggag"]),
        "ggtga_share_rev_2mot": _compute_share(ex_rev["ggtga"], ex_rev["b2"]),
        "ggtga_share_rev_4motA": _compute_share(ex_rev["ggtga"], ex_rev["b4a"]),
        "ggtga_share_rev_4motB": _compute_share(ex_rev["ggtga"], ex_rev["b4b"]),
        "ggtga_share_rc_2mot": _compute_share(ex_rc["ggtga"], ex_rc["b2"]),
        "ggtga_share_rc_4motA": _compute_share(ex_rc["ggtga"], ex_rc["b4a"]),
        "ggtga_share_internal_2mot": _compute_share(ex_int["ggtga"], ex_int["b2"]),
        "ggtga_share_dinuc_2mot": _compute_share(ex_din["ggtga"], ex_din["b2"]),
        "ggtga_share_dinuc_2mot_unfiltered": _compute_share_unfiltered(ex_din["ggtga"], ex_din["b2"]),
        "ggtga_share_dinuc_4motA": _compute_share(ex_din["ggtga"], ex_din["b4a"]),
        "ggtga_share_dinuc_4motB": _compute_share(ex_din["ggtga"], ex_din["b4b"]),
        "ggtga_share_dinuc_aggag": _compute_share(ex_din["ggtga"], ex_din["aggag"]),
        "ggtga_share_dinuc_additive_2mot": _compute_share(ex_din["ggtga"], max(0.0, ex_din_ggag) + max(0.0, ex_din_gagga)),
        # Spacer distribution (3' base of motif to +1 start codon)
        "spacer_ggtga": {str(k): v for k, v in sorted(spacer_ggtga.items())},
        "spacer_b2": {str(k): v for k, v in sorted(spacer_b2.items())},
        "spacer_aggag": {str(k): v for k, v in sorted(spacer_aggag.items())},
        "spacer_any_2mot": {str(k): v for k, v in sorted(spacer_any.items())},
        "frac_ggtga_canonical_5_to_11": (
            sum(v for k, v in spacer_ggtga.items() if 5 <= k <= 11) / max(1, sum(spacer_ggtga.values()))
            if spacer_ggtga else None
        ),
        "frac_ggtga_edge_3_to_4": (
            sum(v for k, v in spacer_ggtga.items() if k <= 4) / max(1, sum(spacer_ggtga.values()))
            if spacer_ggtga else None
        ),
        "mean_asd_dg37": mean_dg37,
        "frac_asd_dg37_le_m4": frac_strong_asd,
    }
    if track_emp:
        res["emp_p_dinuc_ggtga"] = (1 + sum(1 for x in emp_ggtga if x >= sub_obs["ggtga"])) / (n_shuffles + 1)
        res["emp_p_dinuc_b2"] = (1 + sum(1 for x in emp_b2 if x >= sub_obs["b2"])) / (n_shuffles + 1)
        res["emp_p_dinuc_b4a"] = (1 + sum(1 for x in emp_b4a if x >= sub_obs["b4a"])) / (n_shuffles + 1)
        res["emp_p_dinuc_any2"] = (1 + sum(1 for x in emp_any2 if x >= sub_obs["any_2mot"])) / (n_shuffles + 1)
    return res


def analyze_rbs_extended_windows(orfs: List[Dict]) -> Dict:
    """Quick sensitivity check on [-15,-5] tight canonical SD window and [-25,-4] wide window."""
    tight_g = tight_b2 = tight_any = tight_n = 0
    wide_g = wide_b2 = wide_any = wide_n = 0
    tight_rg = tight_rb2 = 0
    wide_rg = wide_rb2 = 0
    for o in orfs:
        if o.get("partial_5p"):
            continue
        w = o.get("up_20_4", "")
        if len(w) == 17 and "N" not in w:
            wt = w[5:16]  # -15..-5 (11 nt)
            tight_n += 1
            g = "GGTGA" in wt
            b = ("GGAG" in wt) or ("GAGGA" in wt)
            tight_g += int(g); tight_b2 += int(b); tight_any += int(g or b)
            wrt = wt[::-1]
            tight_rg += int("GGTGA" in wrt); tight_rb2 += int(("GGAG" in wrt) or ("GAGGA" in wrt))
        ww = o.get("up_25_4", "")
        if len(ww) == 22 and "N" not in ww:
            wide_n += 1
            g = "GGTGA" in ww
            b = ("GGAG" in ww) or ("GAGGA" in ww)
            wide_g += int(g); wide_b2 += int(b); wide_any += int(g or b)
            wrw = ww[::-1]
            wide_rg += int("GGTGA" in wrw); wide_rb2 += int(("GGAG" in wrw) or ("GAGGA" in wrw))
    return {
        "tight_m15_m5": {
            "n": tight_n,
            "raw_ggtga": tight_g / max(1, tight_n),
            "raw_b2": tight_b2 / max(1, tight_n),
            "raw_any2": tight_any / max(1, tight_n),
            "ex_rev_ggtga": (tight_g - tight_rg) / max(1, tight_n),
            "ex_rev_b2": (tight_b2 - tight_rb2) / max(1, tight_n),
            "share_rev": _compute_share((tight_g - tight_rg) / max(1, tight_n), (tight_b2 - tight_rb2) / max(1, tight_n)),
        },
        "wide_m25_m4": {
            "n": wide_n,
            "raw_ggtga": wide_g / max(1, wide_n),
            "raw_b2": wide_b2 / max(1, wide_n),
            "raw_any2": wide_any / max(1, wide_n),
            "ex_rev_ggtga": (wide_g - wide_rg) / max(1, wide_n),
            "ex_rev_b2": (wide_b2 - wide_rb2) / max(1, wide_n),
            "share_rev": _compute_share((wide_g - wide_rg) / max(1, wide_n), (wide_b2 - wide_rb2) / max(1, wide_n)),
        },
    }


# ---------------------------------------------------------------------------
# Task 4: Codon usage, GC3, ENC, CpG/UpA O/E, RSCU, stop-codon recoding
# ---------------------------------------------------------------------------
def compute_codon_metrics(cds_seqs: Sequence[str]) -> Dict:
    codon_counts = collections.Counter()
    stop_counts = collections.Counter()
    pos_gc = [0, 0, 0]
    pos_n = [0, 0, 0]
    mono = collections.Counter()
    dinuc = collections.Counter()
    total_nt = 0
    total_pairs = 0

    for raw in cds_seqs:
        s = raw.upper().replace("U", "T")
        if len(s) < 90:
            continue
        # dinuc / mono over full CDS
        for ch in s:
            if ch in "ACGT":
                mono[ch] += 1
                total_nt += 1
        for i in range(len(s) - 1):
            d = s[i : i + 2]
            if d[0] in "ACGT" and d[1] in "ACGT":
                dinuc[d] += 1
                total_pairs += 1
        # codons
        end_i = (len(s) // 3) * 3
        for i in range(0, end_i, 3):
            cod = s[i : i + 3]
            if any(c not in "ACGT" for c in cod):
                continue
            aa = CODON_TO_AA[cod]
            if aa == "*":
                if i == end_i - 3:
                    stop_counts[cod] += 1
                continue
            codon_counts[cod] += 1
            for p in (0, 1, 2):
                pos_n[p] += 1
                if cod[p] in "GC":
                    pos_gc[p] += 1

    if total_nt == 0 or sum(codon_counts.values()) < 30:
        return {"n_cds": len(cds_seqs), "n_codons": int(sum(codon_counts.values()))}

    gc_all = (mono["G"] + mono["C"]) / total_nt
    gc1 = pos_gc[0] / max(1, pos_n[0])
    gc2 = pos_gc[1] / max(1, pos_n[1])
    gc3 = pos_gc[2] / max(1, pos_n[2])

    fA = mono["A"] / total_nt
    fC = mono["C"] / total_nt
    fG = mono["G"] / total_nt
    fT = mono["T"] / total_nt
    cpg_oe = (dinuc["CG"] / total_pairs) / max(1e-12, fC * fG)
    upa_oe = (dinuc["TA"] / total_pairs) / max(1e-12, fT * fA)
    gpc_oe = (dinuc["GC"] / total_pairs) / max(1e-12, fG * fC)

    # RSCU for 59 synonymous codons
    rscu: Dict[str, float] = {}
    for aa, clist in AA_SYN_CODONS.items():
        if aa in ("M", "W"):
            continue
        tot = sum(codon_counts[c] for c in clist)
        k = len(clist)
        for c in clist:
            rscu[c] = (codon_counts[c] * k / tot) if tot > 0 else 1.0

    # Wright's (1990) Effective Number of Codons (ENC)
    fk_vals: Dict[int, List[float]] = {2: [], 3: [], 4: [], 6: []}
    for aa, clist in AA_SYN_CODONS.items():
        k = len(clist)
        if k == 1:
            continue
        n = sum(codon_counts[c] for c in clist)
        if n <= 1:
            continue
        sum_p2 = sum((codon_counts[c] / n) ** 2 for c in clist)
        f = (n * sum_p2 - 1.0) / (n - 1.0)
        if f > 0:
            fk_vals[k].append(f)
    f2 = float(np.mean(fk_vals[2])) if fk_vals[2] else 0.5
    f4 = float(np.mean(fk_vals[4])) if fk_vals[4] else 0.25
    f6 = float(np.mean(fk_vals[6])) if fk_vals[6] else (1.0 / 6.0)
    f3 = float(np.mean(fk_vals[3])) if fk_vals[3] else (f2 + f4) / 2.0
    enc = 2.0 + 9.0 / max(1e-6, f2) + 1.0 / max(1e-6, f3) + 5.0 / max(1e-6, f4) + 3.0 / max(1e-6, f6)
    enc = max(20.0, min(61.0, enc))
    enc_exp = 2.0 + gc3 + 29.0 / max(1e-6, gc3 ** 2 + (1.0 - gc3) ** 2)

    tot_stops = sum(stop_counts.values())
    return {
        "n_cds": len(cds_seqs),
        "n_codons": int(sum(codon_counts.values())),
        "gc": gc_all,
        "gc1": gc1, "gc2": gc2, "gc3": gc3,
        "cpg_oe": cpg_oe,
        "upa_oe": upa_oe,
        "gpc_oe": gpc_oe,
        "enc": enc,
        "enc_expected_from_gc3": enc_exp,
        "enc_delta": enc - enc_exp,
        "stop_codon_counts": {k: int(stop_counts[k]) for k in ("TAA", "TAG", "TGA")},
        "stop_codon_frac": {k: (stop_counts[k] / tot_stops if tot_stops else 0.0) for k in ("TAA", "TAG", "TGA")},
        "rscu_59": [rscu[c] for c in SYN_CODONS_59],
    }


def partial_rscu_gc3(va: Sequence[float], vb: Sequence[float]) -> float:
    """GC3-controlled partial Pearson correlation between two 59-codon RSCU vectors."""
    a = np.asarray(va, dtype=float)
    b = np.asarray(vb, dtype=float)
    g = np.array([1.0 if c[2] in "GC" else 0.0 for c in SYN_CODONS_59], dtype=float)
    g = g - g.mean()
    da = a - a.mean()
    db = b - b.mean()
    ra = da - (np.dot(da, g) / np.dot(g, g)) * g
    rb = db - (np.dot(db, g) / np.dot(g, g)) * g
    r, _ = stats.pearsonr(ra, rb)
    return float(r)


def call_orfs_5p_complete_plus(contigs: Dict[str, str], min_aa: int = 60, max_overlap_nt: int = 60) -> List[Dict]:
    """Call + strand ORFs that have an intact upstream stop codon (allowing 3'-partial contig ends)."""
    out: List[Dict] = []
    for cid, seq in contigs.items():
        L = len(seq)
        cands = []
        for frame in (0, 1, 2):
            pos = frame
            seen_stop = False
            first_start = None
            while pos + 3 <= L:
                cod = seq[pos : pos + 3]
                if cod in STOP_CODONS_STD:
                    if seen_stop and first_start is not None and (pos + 3 - first_start) >= min_aa * 3:
                        cands.append((pos + 3 - first_start, first_start, pos + 3, False))
                    seen_stop = True
                    first_start = None
                elif seen_stop and cod in START_CODONS_PROK and first_start is None:
                    first_start = pos
                pos += 3
            if seen_stop and first_start is not None and (pos - first_start) >= min_aa * 3:
                cands.append((pos - first_start, first_start, pos, True))
        cands.sort(key=lambda x: x[0], reverse=True)
        acc = []
        for nt, a0, a1, p3 in cands:
            if all(min(a1, pa1) - max(a0, pa0) <= max_overlap_nt for _, pa0, pa1, _ in acc):
                acc.append((nt, a0, a1, p3))
        for nt, a0, a1, p3 in acc:
            up = seq[a0 - 20 : a0 - 3] if a0 >= 20 else ""
            if len(up) != 17 or "N" in up:
                up = ""
            internal = seq[a0 + 39 : a0 + 56] if (a1 - a0) >= 60 and a0 + 56 <= L else ""
            out.append({
                "contig": cid, "start": a0, "end": a1, "strand": "+",
                "cds_seq": seq[a0:a1], "start_codon": seq[a0 : a0 + 3],
                "up_20_4": up, "internal_40_56": internal if (len(internal) == 17 and "N" not in internal) else "",
                "partial_5p": False, "partial_3p": p3, "nt_len": nt,
            })
    return out


def rscu_similarity(a: Sequence[float], b: Sequence[float]) -> Dict[str, float]:
    va = np.asarray(a, dtype=float)
    vb = np.asarray(b, dtype=float)
    r, _ = stats.pearsonr(va, vb)
    rho, _ = stats.spearmanr(va, vb)
    cos = float(np.dot(va, vb) / max(1e-12, np.linalg.norm(va) * np.linalg.norm(vb)))
    rmse = float(np.sqrt(np.mean((va - vb) ** 2)))
    return {"pearson_r": float(r), "spearman_rho": float(rho), "cosine": cos, "rmse": rmse}


def test_stop_codon_recoding(contigs: Dict[str, str], min_cov_aa: int = 100) -> Dict:
    """Compare max ORF length and coding coverage across 6 frames under alternative stop tables."""
    results = {}
    base_max = []
    for code_name, stops in ALT_CODE_STOPS.items():
        max_aas = []
        cov_fracs = []
        for cid, seq in contigs.items():
            s_fwd = seq.upper().replace("U", "T")
            L = len(s_fwd)
            if L < 300:
                continue
            best_aa = 0
            covered = np.zeros(L, dtype=bool)
            for strand, s in (("+", s_fwd), ("-", rc(s_fwd))):
                for frame in (0, 1, 2):
                    pos = frame
                    seg_start = frame
                    while pos + 3 <= L:
                        cod = s[pos : pos + 3]
                        if cod in stops:
                            aa_len = (pos - seg_start) // 3
                            if aa_len > best_aa:
                                best_aa = aa_len
                            if aa_len >= min_cov_aa:
                                if strand == "+":
                                    covered[seg_start : pos + 3] = True
                                else:
                                    covered[L - (pos + 3) : L - seg_start] = True
                            seg_start = pos + 3
                        pos += 3
                    aa_len = (pos - seg_start) // 3
                    if aa_len > best_aa:
                        best_aa = aa_len
                    if aa_len >= min_cov_aa:
                        if strand == "+":
                            covered[seg_start:pos] = True
                        else:
                            covered[L - pos : L - seg_start] = True
            max_aas.append(best_aa)
            cov_fracs.append(float(covered.mean()))
        if code_name == "std_table11":
            base_max = max_aas
            base_cov = cov_fracs
        ext_ratios = [a / max(1, b) for a, b in zip(max_aas, base_max)] if base_max else []
        cov_gain = [c - bc for c, bc in zip(cov_fracs, base_cov)] if base_max else []
        results[code_name] = {
            "n_contigs": len(max_aas),
            "median_max_orf_aa": float(np.median(max_aas)) if max_aas else 0.0,
            "mean_max_orf_aa": float(np.mean(max_aas)) if max_aas else 0.0,
            "mean_coding_cov_ge100aa": float(np.mean(cov_fracs)) if cov_fracs else 0.0,
            "median_ext_ratio_vs_std": float(np.median(ext_ratios)) if ext_ratios else 1.0,
            "mean_ext_ratio_vs_std": float(np.mean(ext_ratios)) if ext_ratios else 1.0,
            "mean_cov_gain_vs_std": float(np.mean(cov_gain)) if cov_gain else 0.0,
            "n_contigs_ext_ge_1p5x": int(sum(1 for r in ext_ratios if r >= 1.5)),
        }
    return results


# ---------------------------------------------------------------------------
# Task 2: Genome-wide RBS benchmark across Archaea, Bacteria, and ref viruses
# ---------------------------------------------------------------------------
def load_fasta_dict(path: Path) -> Dict[str, str]:
    return {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(path, "fasta")}


def run_task2_benchmark(p3_cache: Path, panel: List[Dict], asd_summary: Dict) -> Tuple[List[Dict], Dict, Dict]:
    print("=== TASK 2: Genome-wide RBS benchmark (Archaea, anoxic sediment Bacteria, SOKP01, ref viruses) ===")
    ref_dir = p3_cache / "ref_genomes"
    sokp_fna_dir = CACHE_ROOT / "shared" / "sokp01_genomes"
    sokp_gff_dir = p3_cache / "sokp01_gff"

    fam_asd_tail = {
        fam: info["top_tail_14_rna"]
        for fam, info in asd_summary.get("by_family", {}).items()
    }

    genome_rows: List[Dict] = []
    genome_codons: Dict[str, Dict] = {}  # family -> aggregated codon metrics
    fam_cds_pool: Dict[str, List[str]] = collections.defaultdict(list)
    caller_validation: List[Dict] = []

    # 1. Process ALL PGAP-annotated SOKP01 genomes (sample up to 40 evenly if >40, wait: let's run 35 highest-N50 + also 10 unannotated via SD-free caller to verify!)
    sokp_gffs = sorted(sokp_gff_dir.glob("*.gff"))
    # Rank by file size (proxy for assembly completeness) and run top 40 PGAP-annotated SOKP01 genomes!
    sokp_gffs.sort(key=lambda p: p.stat().st_size, reverse=True)
    sokp_selected = sokp_gffs[:25]
    print(f"Processing {len(sokp_selected)}/{len(sokp_gffs)} largest PGAP-annotated f__SOKP01 genomes...")
    for idx, gff_p in enumerate(sokp_selected):
        acc = gff_p.stem
        fna_p = sokp_fna_dir / f"{acc}.fna"
        if not fna_p.exists():
            continue
        seqs = load_fasta_dict(fna_p)
        orfs = parse_gff_cds(gff_p, seqs)
        if len(orfs) < 150:
            continue
        rb = analyze_rbs_orfs(orfs, n_shuffles=20, max_orfs_for_null=500, seed=1000 + idx,
                              asd_tail_rna=fam_asd_tail.get("f__SOKP01"))
        if rb["n_starts"] < 150:
            continue
        fam_cds_pool["f__SOKP01"].extend([o["cds_seq"] for o in orfs[:150]])
        genome_rows.append({
            "group_type": "f__SOKP01", "domain": "Archaea",
            "phylum_label": "Asgardarchaeota/Lokiarchaeia", "family": "f__SOKP01",
            "accession": acc, "organism_name": "f__SOKP01 MAG",
            "orf_source": "NCBI_PGAP_GFF",
            "rbs": rb,
        })
        # Also validate SD-free caller on first 5 SOKP01 genomes
        if idx < 5:
            orfs_sf = call_orfs_sd_free(seqs, min_aa=100)
            rb_sf = analyze_rbs_orfs(orfs_sf, n_shuffles=20, max_orfs_for_null=700, seed=2000 + idx)
            # Measure exact start-codon coordinate agreement
            pgap_starts = {(o["contig"], o["strand"], o["start"] if o["strand"] == "+" else o["end"]) for o in orfs}
            sf_starts = {(o["contig"], o["strand"], o["start"] if o["strand"] == "+" else o["end"]) for o in orfs_sf}
            pgap_stops = {(o["contig"], o["strand"], o["end"] if o["strand"] == "+" else o["start"]): (o["start"] if o["strand"] == "+" else o["end"]) for o in orfs}
            matched_stop = 0
            exact_start = 0
            for o in orfs_sf:
                st_key = (o["contig"], o["strand"], o["end"] if o["strand"] == "+" else o["start"])
                if st_key in pgap_stops:
                    matched_stop += 1
                    my_s = o["start"] if o["strand"] == "+" else o["end"]
                    if my_s == pgap_stops[st_key]:
                        exact_start += 1
            caller_validation.append({
                "family": "f__SOKP01", "accession": acc,
                "n_pgap": len(orfs), "n_sdfree": len(orfs_sf),
                "matched_stop_orfs": matched_stop,
                "exact_start_agree_frac": exact_start / max(1, matched_stop),
                "pgap_raw_any2": rb["raw_all"]["any_2mot"], "sdfree_raw_any2": rb_sf["raw_all"]["any_2mot"],
                "pgap_share_dinuc_2mot": rb["ggtga_share_dinuc_2mot"], "sdfree_share_dinuc_2mot": rb_sf["ggtga_share_dinuc_2mot"],
                "pgap_share_rev_2mot": rb["ggtga_share_rev_2mot"], "sdfree_share_rev_2mot": rb_sf["ggtga_share_rev_2mot"],
            })

    # 2. Process ALL reference Archaeal and Bacterial genomes
    val_targets = {"GCF_000005845.2", "GCF_000009045.1", "GCF_000023325.1", "GCF_000011905.1", "GCF_008000775.2", "GCF_000025685.1", "GCF_000012285.1"}
    print(f"Processing {len(panel)} reference Archaeal & Bacterial genomes...")
    for idx, p in enumerate(panel):
        acc = p["accession"]
        fna_p = ref_dir / f"{acc}.fna"
        gff_p = ref_dir / f"{acc}.gff"
        if not fna_p.exists():
            continue
        seqs = load_fasta_dict(fna_p)
        orf_source = "NCBI_PGAP_GFF" if gff_p.exists() else "SD_FREE_LONGEST"
        if gff_p.exists():
            orfs = parse_gff_cds(gff_p, seqs)
            if len(orfs) < 150:
                orfs = call_orfs_sd_free(seqs, min_aa=100)
                orf_source = "SD_FREE_LONGEST_FALLBACK"
        else:
            orfs = call_orfs_sd_free(seqs, min_aa=100)
        if len(orfs) < 150:
            continue
        rb = analyze_rbs_orfs(orfs, n_shuffles=20, max_orfs_for_null=500, seed=3000 + idx,
                              asd_tail_rna=fam_asd_tail.get(p["family"]))
        if rb["n_starts"] < 150:
            continue
        fam_cds_pool[p["family"]].extend([o["cds_seq"] for o in orfs[:300]])
        genome_rows.append({
            "group_type": p["domain"],
            "domain": p["domain"],
            "phylum_label": p["phylum_label"],
            "family": p["family"],
            "accession": acc,
            "organism_name": p["organism_name"],
            "orf_source": orf_source,
            "rbs": rb,
        })
        if acc in val_targets and gff_p.exists():
            orfs_sf = call_orfs_sd_free(seqs, min_aa=100)
            rb_sf = analyze_rbs_orfs(orfs_sf, n_shuffles=25, max_orfs_for_null=800, seed=4000 + idx)
            pgap_stops = {(o["contig"], o["strand"], o["end"] if o["strand"] == "+" else o["start"]): (o["start"] if o["strand"] == "+" else o["end"]) for o in orfs}
            matched_stop = exact_start = 0
            for o in orfs_sf:
                st_key = (o["contig"], o["strand"], o["end"] if o["strand"] == "+" else o["start"])
                if st_key in pgap_stops:
                    matched_stop += 1
                    my_s = o["start"] if o["strand"] == "+" else o["end"]
                    if my_s == pgap_stops[st_key]:
                        exact_start += 1
            caller_validation.append({
                "family": p["family"], "accession": acc,
                "n_pgap": len(orfs), "n_sdfree": len(orfs_sf),
                "matched_stop_orfs": matched_stop,
                "exact_start_agree_frac": exact_start / max(1, matched_stop),
                "pgap_raw_any2": rb["raw_all"]["any_2mot"], "sdfree_raw_any2": rb_sf["raw_all"]["any_2mot"],
                "pgap_share_dinuc_2mot": rb["ggtga_share_dinuc_2mot"], "sdfree_share_dinuc_2mot": rb_sf["ggtga_share_dinuc_2mot"],
                "pgap_share_rev_2mot": rb["ggtga_share_rev_2mot"], "sdfree_share_rev_2mot": rb_sf["ggtga_share_rev_2mot"],
            })

    # Compute per-family codon metrics
    for fam, cseqs in sorted(fam_cds_pool.items()):
        genome_codons[fam] = compute_codon_metrics(cseqs)

    # 3. Process Reference Known Prokaryotic RNA Viruses & Eukaryotic Durnavirales Controls
    ref_vdir = p3_cache / "ref_viruses"
    ref_virus_results = {}
    if ref_vdir.exists():
        for gb_p in sorted(ref_vdir.glob("*.gb")):
            vname = gb_p.stem
            orfs_gb, recs = parse_genbank_cds(gb_p)
            # Also handle unannotated ORFs (e.g., some Partitiviridae/Picobirnaviridae) with SD-free caller
            rb_gb = analyze_rbs_orfs(orfs_gb, n_shuffles=200, max_orfs_for_null=500, seed=5000)
            cod_gb = compute_codon_metrics([o["cds_seq"] for o in orfs_gb])
            ref_virus_results[vname] = {
                "n_records": len(recs),
                "n_cds_refseq": len(orfs_gb),
                "rbs": rb_gb,
                "codons": {k: v for k, v in cod_gb.items() if k != "rscu_59"},
                "rscu_59": cod_gb.get("rscu_59"),
            }
            print(f"  Ref virus {vname:22s}: n_starts={rb_gb.get('n_starts',0):3d}, raw_any2={rb_gb.get('raw_all',{}).get('any_2mot',0):.3f}, share_dinuc_2mot={rb_gb.get('ggtga_share_dinuc_2mot')}, share_rev_2mot={rb_gb.get('ggtga_share_rev_2mot')}")

    # 4. Aggregate family-level summary rows + TSV
    by_fam: Dict[str, List[Dict]] = collections.defaultdict(list)
    for gr in genome_rows:
        by_fam[gr["family"]].append(gr)

    def med_or_none(vals):
        vv = [v for v in vals if v is not None]
        return float(np.median(vv)) if vv else None

    tsv_rows = []
    fam_summaries = {}
    for fam, items in sorted(by_fam.items()):
        dom = items[0]["domain"]
        phy = items[0]["phylum_label"]
        cod = genome_codons.get(fam, {})
        row = {
            "domain": dom,
            "phylum_label": phy,
            "family": fam,
            "n_genomes": len(items),
            "orf_sources": ",".join(sorted({x["orf_source"] for x in items})),
            "median_n_starts": int(np.median([x["rbs"]["n_starts"] for x in items])),
            "median_upstream_gc": med_or_none([x["rbs"]["upstream_gc"] for x in items]),
            "median_upstream_purine": med_or_none([x["rbs"]["upstream_purine_ag"] for x in items]),
            "median_atg_frac": med_or_none([x["rbs"]["start_codon_frac"]["ATG"] for x in items]),
            "median_gtg_frac": med_or_none([x["rbs"]["start_codon_frac"]["GTG"] for x in items]),
            "median_ttg_frac": med_or_none([x["rbs"]["start_codon_frac"]["TTG"] for x in items]),
            "median_frac_overlap_le0": med_or_none([x["rbs"]["frac_overlap_le0"] for x in items]),
            "median_raw_ggtga": med_or_none([x["rbs"]["raw_all"]["ggtga"] for x in items]),
            "median_raw_b2": med_or_none([x["rbs"]["raw_all"]["b2"] for x in items]),
            "median_raw_b4a": med_or_none([x["rbs"]["raw_all"]["b4a"] for x in items]),
            "median_raw_aggag": med_or_none([x["rbs"]["raw_all"]["aggag"] for x in items]),
            "median_raw_any2": med_or_none([x["rbs"]["raw_all"]["any_2mot"] for x in items]),
            "median_raw_any4a": med_or_none([x["rbs"]["raw_all"]["any_4motA"] for x in items]),
            "median_ex_rev_ggtga": med_or_none([x["rbs"]["excess_rev"]["ggtga"] for x in items]),
            "median_ex_rev_b2": med_or_none([x["rbs"]["excess_rev"]["b2"] for x in items]),
            "median_ex_rev_any2": med_or_none([x["rbs"]["excess_rev"]["any_2mot"] for x in items]),
            "median_null_rev_b2": med_or_none([x["rbs"]["null_rev"]["b2"] for x in items]),
            "median_null_rc_any2": med_or_none([x["rbs"]["null_rc"]["any_2mot"] for x in items]),
            "median_null_dinuc_any2": med_or_none([x["rbs"]["null_dinuc"]["any_2mot"] for x in items]),
            "median_ex_dinuc_ggtga": med_or_none([x["rbs"]["excess_dinuc"]["ggtga"] for x in items]),
            "median_ex_dinuc_b2": med_or_none([x["rbs"]["excess_dinuc"]["b2"] for x in items]),
            "median_ex_dinuc_b4a": med_or_none([x["rbs"]["excess_dinuc"]["b4a"] for x in items]),
            "median_ex_dinuc_any2": med_or_none([x["rbs"]["excess_dinuc"]["any_2mot"] for x in items]),
            "median_share_raw_2mot": med_or_none([x["rbs"]["ggtga_share_raw_2mot"] for x in items]),
            "median_share_rev_2mot": med_or_none([x["rbs"]["ggtga_share_rev_2mot"] for x in items]),
            "median_share_rc_2mot": med_or_none([x["rbs"]["ggtga_share_rc_2mot"] for x in items]),
            "median_share_internal_2mot": med_or_none([x["rbs"]["ggtga_share_internal_2mot"] for x in items]),
            "median_share_dinuc_2mot": med_or_none([x["rbs"]["ggtga_share_dinuc_2mot"] for x in items]),
            "median_share_dinuc_4motA": med_or_none([x["rbs"]["ggtga_share_dinuc_4motA"] for x in items]),
            "median_share_dinuc_4motB": med_or_none([x["rbs"]["ggtga_share_dinuc_4motB"] for x in items]),
            "median_share_dinuc_aggag": med_or_none([x["rbs"]["ggtga_share_dinuc_aggag"] for x in items]),
            "median_share_rev_4motA": med_or_none([x["rbs"]["ggtga_share_rev_4motA"] for x in items]),
            "median_frac_ggtga_canon_5_11": med_or_none([x["rbs"]["frac_ggtga_canonical_5_to_11"] for x in items]),
            "median_asd_dg37": med_or_none([x["rbs"]["mean_asd_dg37"] for x in items]),
            "cds_gc": cod.get("gc"),
            "cds_gc3": cod.get("gc3"),
            "cds_enc": cod.get("enc"),
            "cds_cpg_oe": cod.get("cpg_oe"),
            "cds_upa_oe": cod.get("upa_oe"),
        }
        tsv_rows.append(row)
        fam_summaries[fam] = row

    # Add reference virus summary rows to TSV too
    for vname, vinfo in sorted(ref_virus_results.items()):
        rb = vinfo["rbs"]
        if rb.get("n_starts", 0) == 0:
            continue
        cod = vinfo["codons"]
        vdom = "Virus_Prok" if any(k in vname for k in ("cysto", "fiers", "steitz", "picobirna")) else "Virus_Euk"
        tsv_rows.append({
            "domain": vdom, "phylum_label": "RefSeq_RNA_virus", "family": f"v__{vname}",
            "n_genomes": vinfo["n_records"], "orf_sources": "NCBI_RefSeq_GB",
            "median_n_starts": rb["n_starts"],
            "median_upstream_gc": rb["upstream_gc"], "median_upstream_purine": rb["upstream_purine_ag"],
            "median_atg_frac": rb["start_codon_frac"]["ATG"], "median_gtg_frac": rb["start_codon_frac"]["GTG"],
            "median_ttg_frac": rb["start_codon_frac"]["TTG"], "median_frac_overlap_le0": rb["frac_overlap_le0"],
            "median_raw_ggtga": rb["raw_all"]["ggtga"], "median_raw_b2": rb["raw_all"]["b2"],
            "median_raw_b4a": rb["raw_all"]["b4a"], "median_raw_aggag": rb["raw_all"]["aggag"],
            "median_raw_any2": rb["raw_all"]["any_2mot"], "median_raw_any4a": rb["raw_all"]["any_4motA"],
            "median_ex_rev_ggtga": rb["excess_rev"]["ggtga"], "median_ex_rev_b2": rb["excess_rev"]["b2"],
            "median_ex_rev_any2": rb["excess_rev"]["any_2mot"],
            "median_null_rev_b2": rb["null_rev"]["b2"], "median_null_rc_any2": rb["null_rc"]["any_2mot"],
            "median_null_dinuc_any2": rb["null_dinuc"]["any_2mot"],
            "median_ex_dinuc_ggtga": rb["excess_dinuc"]["ggtga"], "median_ex_dinuc_b2": rb["excess_dinuc"]["b2"],
            "median_ex_dinuc_b4a": rb["excess_dinuc"]["b4a"], "median_ex_dinuc_any2": rb["excess_dinuc"]["any_2mot"],
            "median_share_raw_2mot": rb["ggtga_share_raw_2mot"],
            "median_share_rev_2mot": rb["ggtga_share_rev_2mot"],
            "median_share_rc_2mot": rb["ggtga_share_rc_2mot"],
            "median_share_internal_2mot": rb["ggtga_share_internal_2mot"],
            "median_share_dinuc_2mot": rb["ggtga_share_dinuc_2mot"],
            "median_share_dinuc_4motA": rb["ggtga_share_dinuc_4motA"],
            "median_share_dinuc_4motB": rb["ggtga_share_dinuc_4motB"],
            "median_share_dinuc_aggag": rb["ggtga_share_dinuc_aggag"],
            "median_share_rev_4motA": rb["ggtga_share_rev_4motA"],
            "median_frac_ggtga_canon_5_11": rb["frac_ggtga_canonical_5_to_11"],
            "median_asd_dg37": None,
            "cds_gc": cod.get("gc"), "cds_gc3": cod.get("gc3"), "cds_enc": cod.get("enc"),
            "cds_cpg_oe": cod.get("cpg_oe"), "cds_upa_oe": cod.get("upa_oe"),
        })

    tsv_path = DATA_DIR / "p3_rbs_family_benchmark.tsv"
    cols = list(tsv_rows[0].keys())
    with open(tsv_path, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in tsv_rows:
            out.write("\t".join("" if r[c] is None else (f"{r[c]:.5f}" if isinstance(r[c], float) else str(r[c])) for c in cols) + "\n")

    # Domain-level separation statistics
    arch_fams = [r for r in fam_summaries.values() if r["domain"] == "Archaea"]
    bact_fams = [r for r in fam_summaries.values() if r["domain"] == "Bacteria"]
    domain_stats = {}
    for metric in (
        "median_share_dinuc_2mot", "median_share_rev_2mot", "median_share_rc_2mot",
        "median_share_internal_2mot", "median_share_raw_2mot",
        "median_share_dinuc_4motA", "median_share_rev_4motA",
        "median_raw_any2", "median_ex_dinuc_any2", "median_raw_ggtga", "median_ex_dinuc_ggtga",
    ):
        av = [r[metric] for r in arch_fams if r[metric] is not None]
        bv = [r[metric] for r in bact_fams if r[metric] is not None]
        if av and bv:
            u, pval = stats.mannwhitneyu(av, bv, alternative="two-sided")
            # AUC (prob archaeon > bacterium)
            auc = u / (len(av) * len(bv))
            # How many bacterial families exceed archaeal 25th percentile / median?
            a_med = float(np.median(av))
            a_q25 = float(np.percentile(av, 25))
            b_ge_amed = [r["family"] for r in bact_fams if r[metric] is not None and r[metric] >= a_med]
            b_ge_aq25 = [r["family"] for r in bact_fams if r[metric] is not None and r[metric] >= a_q25]
            domain_stats[metric] = {
                "n_arch_fam": len(av), "n_bact_fam": len(bv),
                "arch_median": a_med, "arch_iqr": [float(np.percentile(av, 25)), float(np.percentile(av, 75))],
                "bact_median": float(np.median(bv)), "bact_iqr": [float(np.percentile(bv, 25)), float(np.percentile(bv, 75))],
                "mann_whitney_u": float(u), "p_value": float(pval), "roc_auc_arch_vs_bact": float(auc),
                "bact_fams_ge_arch_median": b_ge_amed,
                "bact_fams_ge_arch_q25": b_ge_aq25,
                "n_bact_fams_ge_arch_q25": len(b_ge_aq25),
            }

    # Key focal family snapshot
    focal_list = [
        "f__SOKP01", "f__Promethearchaeaceae", "f__Thorarchaeaceae", "f__Heimdallarchaeaceae",
        "f__Kosmotogaceae", "f__Thermotogaceae", "f__Petrotogaceae",
        "f__Dehalococcoidaceae", "f__AB-539-J10", "f__SG8-24", "f__Anaerolineaceae",
        "f__Desulfobacteraceae", "f__Desulfobulbaceae", "f__Syntrophobacteraceae",
        "f__Bacteroidaceae", "f__Flavobacteriaceae", "f__Clostridiaceae", "f__Bacillaceae",
        "f__Enterobacteriaceae", "f__Pseudomonadaceae", "f__Woeseiaceae", "f__Atribacteraceae",
    ]
    focal = {f: fam_summaries[f] for f in focal_list if f in fam_summaries}

    # GC-confounding test within Bacteria and Archaea
    gc_tests = {}
    for label, sub_fams in [("Archaea", arch_fams), ("Bacteria", bact_fams), ("All_prok", arch_fams + bact_fams)]:
        xs = [(r["median_upstream_gc"], r["median_share_dinuc_2mot"]) for r in sub_fams if r["median_upstream_gc"] is not None and r["median_share_dinuc_2mot"] is not None]
        if len(xs) >= 6:
            rho, pval = stats.spearmanr([a for a, _ in xs], [b for _, b in xs])
            gc_tests[label] = {"n_fam": len(xs), "spearman_gc_vs_share_dinuc_2mot": float(rho), "p_value": float(pval)}

    summary = {
        "n_arch_families": len(arch_fams),
        "n_bact_families": len(bact_fams),
        "n_total_genomes": len(genome_rows),
        "n_sokp01_genomes": sum(1 for g in genome_rows if g["family"] == "f__SOKP01"),
        "domain_separation": domain_stats,
        "gc_confounding_tests": gc_tests,
        "focal_families": focal,
        "all_families": fam_summaries,
        "ref_viruses": {k: {kk: vv for kk, vv in v.items() if kk != "rscu_59"} for k, v in ref_virus_results.items()},
        "orf_caller_validation": caller_validation,
    }
    print(f"Task 2 done: {len(arch_fams)} archaeal families, {len(bact_fams)} bacterial families, {len(genome_rows)} genomes.")
    for k in ("median_share_dinuc_2mot", "median_share_rev_2mot", "median_share_dinuc_4motA", "median_raw_any2"):
        if k in domain_stats:
            ds = domain_stats[k]
            print(f"  {k:28s}: Arch med={ds['arch_median']:.3f} vs Bact med={ds['bact_median']:.3f} (AUC={ds['roc_auc_arch_vs_bact']:.3f}, p={ds['p_value']:.2e}, bact>=archQ25={ds['n_bact_fams_ge_arch_q25']})")
    return genome_rows, genome_codons, summary


# ---------------------------------------------------------------------------
# Tasks 3 & 4: Curated Lineage 1 & Lineage 2 viral ORFs + Codons + Recoding
# ---------------------------------------------------------------------------
def load_viral_contigs_with_lineage() -> Dict[str, Dict[str, str]]:
    """Load curated viral contigs strictly grouped by P2 classification (no mixing!)."""
    shared = CACHE_ROOT / "shared"
    p2_path = shared / "p2_curated_viral_contigs.fasta"
    groups: Dict[str, Dict[str, str]] = {
        "Lineage1": {},
        "Lineage1_complete4ORF": {},
        "Lineage2": {},
        "Sediment_Picobirnaviridae": {},
        "Sediment_Partitiviridae_other": {},
    }
    if not p2_path.exists() or p2_path.stat().st_size == 0:
        return groups
    for rec in SeqIO.parse(p2_path, "fasta"):
        hdr = rec.id
        desc = f"{rec.id} {rec.description}"
        seq = str(rec.seq).upper().replace("U", "T")
        if len(seq) < 300:
            continue
        if hdr.startswith("L1|"):
            groups["Lineage1"][hdr] = seq
            if "type=complete4ORF" in desc:
                groups["Lineage1_complete4ORF"][hdr] = seq
        elif hdr.startswith("L2_cand"):
            groups["Lineage2"][hdr] = seq
        elif "Picobirnaviridae" in hdr:
            groups["Sediment_Picobirnaviridae"][hdr] = seq
        elif any(k in hdr for k in ("Partitiviridae", "Alphapartiti", "Betapartiti", "Deltapartiti")):
            groups["Sediment_Partitiviridae_other"][hdr] = seq
    print(
        "Loaded P2 curated viral contigs: "
        + ", ".join(f"{k}={len(v)}" for k, v in groups.items())
    )
    return groups


def bootstrap_rbs_ci(orfs: List[Dict], dinuc_null_g: float, dinuc_null_b2: float, n_boot: int = 2000, seed: int = 999) -> Dict:
    """Nonparametric bootstrap 95% CIs across gene starts for raw_any2 and GGTGA share (dinuc-controlled)."""
    acgt = set("ACGT")
    flags = []
    for o in orfs:
        w = o.get("up_20_4", "")
        if not o.get("partial_5p") and len(w) == 17 and set(w) <= acgt:
            g = 1 if "GGTGA" in w else 0
            b = 1 if ("GGAG" in w or "GAGGA" in w) else 0
            flags.append((g, b, 1 if (g or b) else 0))
    n = len(flags)
    if n < 3:
        return {"n": n, "raw_any2_ci95": None, "share_dinuc_2mot_ci95": None}
    arr = np.asarray(flags, dtype=float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    g_mean = arr[idx, 0].mean(axis=1)
    b_mean = arr[idx, 1].mean(axis=1)
    a_mean = arr[idx, 2].mean(axis=1)
    ex_g = np.maximum(0.0, g_mean - dinuc_null_g)
    ex_b = np.maximum(0.0, b_mean - dinuc_null_b2)
    denom = ex_g + ex_b
    valid_sh = ex_g[denom > 0.005] / denom[denom > 0.005]
    return {
        "n": n,
        "n_boot": n_boot,
        "raw_any2_ci95": [float(np.percentile(a_mean, 2.5)), float(np.percentile(a_mean, 97.5))],
        "raw_ggtga_ci95": [float(np.percentile(g_mean, 2.5)), float(np.percentile(g_mean, 97.5))],
        "raw_b2_ci95": [float(np.percentile(b_mean, 2.5)), float(np.percentile(b_mean, 97.5))],
        "share_dinuc_2mot_ci95": (
            [float(np.percentile(valid_sh, 2.5)), float(np.percentile(valid_sh, 97.5))]
            if len(valid_sh) >= 100 else None
        ),
        "n_boot_valid_share": int(len(valid_sh)),
    }


def load_euk_codon_refs(p3_cache: Path) -> Dict[str, Dict]:
    edir = p3_cache / "ref_euks"
    out = {}
    if not edir.exists():
        return out
    for fp in sorted(edir.glob("*.cds.fna")):
        name = fp.name.replace(".cds.fna", "")
        seqs = []
        for rec in SeqIO.parse(fp, "fasta"):
            if "[partial=" in rec.description:
                continue
            seqs.append(str(rec.seq).upper())
        out[name] = compute_codon_metrics(seqs)
    return out


def run_tasks3_4_viruses(
    p3_cache: Path,
    fam_summaries: Dict,
    genome_codons: Dict[str, Dict],
    asd_summary: Dict,
    ref_virus_results: Dict,
) -> Dict:
    print("=== TASKS 3 & 4: Curated Lineage 1 & Lineage 2 viral ORFs, RBS, codons, recoding ===")
    groups = load_viral_contigs_with_lineage()
    if not groups["Lineage1"] and not groups["Lineage2"]:
        print("WARN: No curated viral contigs found yet in shared cache; writing placeholder status.")
        return {"status": "awaiting_viral_contigs", "Lineage1": None, "Lineage2": None}

    euk_codons = load_euk_codon_refs(p3_cache)
    sokp_asd = asd_summary.get("by_family", {}).get("f__SOKP01", {}).get("top_tail_14_rna")
    ksm_asd = asd_summary.get("by_family", {}).get("f__Kosmotogaceae", {}).get("top_tail_14_rna")

    out: Dict[str, Dict] = {}
    tsv_rows = []

    for lin in ("Lineage1", "Lineage1_complete4ORF", "Lineage2", "Sediment_Picobirnaviridae", "Sediment_Partitiviridae_other"):
        contigs = groups[lin]
        if not contigs:
            out[lin] = {"n_contigs": 0}
            continue
        # Call ORFs (SD-free, min 60 aa, both ATG/GTG/TTG and ATG-only sensitivity)
        orfs_all = call_orfs_sd_free(contigs, min_aa=60, start_codons=START_CODONS_PROK, max_overlap_nt=60, allow_partial=False)
        orfs_atg = call_orfs_sd_free(contigs, min_aa=60, start_codons={"ATG"}, max_overlap_nt=60, allow_partial=False)
        orfs_100 = call_orfs_sd_free(contigs, min_aa=100, start_codons=START_CODONS_PROK, max_overlap_nt=60, allow_partial=False)
        # Also orient check: per-contig ORF count and strand structure (polycistronic same-strand vs bidirectional vs monocistronic)
        by_c: Dict[str, List[Dict]] = collections.defaultdict(list)
        for o in orfs_all:
            by_c[o["contig"]].append(o)
        n_mono = sum(1 for c in contigs if len(by_c[c]) <= 1)
        n_multi = sum(1 for c in contigs if len(by_c[c]) >= 2)
        n_same_strand_multi = sum(1 for c in contigs if len(by_c[c]) >= 2 and len({o["strand"] for o in by_c[c]}) == 1)
        n_mixed_strand_multi = n_multi - n_same_strand_multi

        rbs_all = analyze_rbs_orfs(orfs_all, n_shuffles=1000, max_orfs_for_null=1500, seed=7000 + len(lin), asd_tail_rna=sokp_asd)
        rbs_atg = analyze_rbs_orfs(orfs_atg, n_shuffles=200, max_orfs_for_null=1500, seed=7100 + len(lin))
        rbs_100 = analyze_rbs_orfs(orfs_100, n_shuffles=200, max_orfs_for_null=1500, seed=7200 + len(lin))
        boot_ci = (
            bootstrap_rbs_ci(orfs_all, rbs_all["null_dinuc"]["ggtga"], rbs_all["null_dinuc"]["b2"], n_boot=2000, seed=8000 + len(lin))
            if rbs_all.get("n_starts", 0) >= 3 else None
        )
        # Also compute sense-strand (+) ORFs only since p2 oriented contigs + to RdRp!
        orfs_plus = [o for o in orfs_all if o["strand"] == "+"]
        rbs_plus = analyze_rbs_orfs(orfs_plus, n_shuffles=500, max_orfs_for_null=1500, seed=7300 + len(lin), asd_tail_rna=sokp_asd)
        # Also include 5'-complete, 3'-partial + strand ORFs (critical for short fragmented L2 RdRp contigs!)
        orfs_5c = call_orfs_5p_complete_plus(contigs, min_aa=60, max_overlap_nt=60)
        rbs_5c = analyze_rbs_orfs(orfs_5c, n_shuffles=500, max_orfs_for_null=1500, seed=7400 + len(lin), asd_tail_rna=sokp_asd)
        ext_win = analyze_rbs_extended_windows(orfs_all)

        # Operon junctions across multi-ORF contigs
        ov_counts = collections.Counter()
        igd_vals = []
        for c, items in by_c.items():
            for st in ("+", "-"):
                si = sorted([o for o in items if o["strand"] == st], key=lambda x: x["start"] if st == "+" else -x["end"])
                for i in range(1, len(si)):
                    igd = (si[i]["start"] - si[i - 1]["end"]) if st == "+" else (si[i - 1]["start"] - si[i]["end"])
                    igd_vals.append(igd)
                    if -10 <= igd <= 0 and si[i]["overlap_junction"]:
                        ov_counts[si[i]["overlap_junction"]] += 1

        # Codon usage & composition
        cod = compute_codon_metrics([o["cds_seq"] for o in orfs_all])
        recoding = test_stop_codon_recoding(contigs)

        # Compare viral GGTGA share & total SD rate to EVERY prokaryotic family
        v_share_dinuc = rbs_all.get("ggtga_share_dinuc_2mot")
        v_share_rev = rbs_all.get("ggtga_share_rev_2mot")
        v_raw_any2 = rbs_all.get("raw_all", {}).get("any_2mot")
        v_ex_dinuc_any2 = rbs_all.get("excess_dinuc", {}).get("any_2mot")
        rankings_dinuc = []
        rankings_rev = []
        rankings_rscu = []
        if v_share_dinuc is not None and v_raw_any2 is not None:
            for fam, fr in fam_summaries.items():
                fs = fr.get("median_share_dinuc_2mot")
                fa = fr.get("median_raw_any2")
                if fs is not None and fa is not None:
                    d_share = abs(fs - v_share_dinuc)
                    d_euclid = math.sqrt((fs - v_share_dinuc) ** 2 + (fa - v_raw_any2) ** 2)
                    rankings_dinuc.append((d_euclid, d_share, fam, fr["domain"], fs, fa))
            rankings_dinuc.sort()
        if v_share_rev is not None and v_raw_any2 is not None:
            for fam, fr in fam_summaries.items():
                fs = fr.get("median_share_rev_2mot")
                fa = fr.get("median_raw_any2")
                if fs is not None and fa is not None:
                    d_share = abs(fs - v_share_rev)
                    d_euclid = math.sqrt((fs - v_share_rev) ** 2 + (fa - v_raw_any2) ** 2)
                    rankings_rev.append((d_euclid, d_share, fam, fr["domain"], fs, fa))
            rankings_rev.sort()

        rankings_rscu_pgc3 = []
        if "rscu_59" in cod:
            # Compare against all prok families + eukaryotes + ref viruses
            for fam, fcod in genome_codons.items():
                if "rscu_59" in fcod:
                    sim = rscu_similarity(cod["rscu_59"], fcod["rscu_59"])
                    pr = partial_rscu_gc3(cod["rscu_59"], fcod["rscu_59"])
                    dom = fam_summaries.get(fam, {}).get("domain", "Prok")
                    rankings_rscu.append((sim["pearson_r"], sim["cosine"], sim["rmse"], fam, dom, fcod["gc3"], fcod["cpg_oe"], fcod["upa_oe"], fcod["enc"]))
                    rankings_rscu_pgc3.append((pr, sim["pearson_r"], fam, dom, fcod["gc3"], fcod["cpg_oe"], fcod["upa_oe"], fcod["enc"]))
            for ename, ecod in euk_codons.items():
                if "rscu_59" in ecod:
                    sim = rscu_similarity(cod["rscu_59"], ecod["rscu_59"])
                    pr = partial_rscu_gc3(cod["rscu_59"], ecod["rscu_59"])
                    rankings_rscu.append((sim["pearson_r"], sim["cosine"], sim["rmse"], f"euk__{ename}", "Eukaryota", ecod["gc3"], ecod["cpg_oe"], ecod["upa_oe"], ecod["enc"]))
                    rankings_rscu_pgc3.append((pr, sim["pearson_r"], f"euk__{ename}", "Eukaryota", ecod["gc3"], ecod["cpg_oe"], ecod["upa_oe"], ecod["enc"]))
            for vname, vinfo in ref_virus_results.items():
                if vinfo.get("rscu_59"):
                    sim = rscu_similarity(cod["rscu_59"], vinfo["rscu_59"])
                    pr = partial_rscu_gc3(cod["rscu_59"], vinfo["rscu_59"])
                    vdom = "Virus_Prok" if any(k in vname for k in ("cysto", "fiers", "steitz", "picobirna")) else "Virus_Euk"
                    rankings_rscu.append((sim["pearson_r"], sim["cosine"], sim["rmse"], f"v__{vname}", vdom, vinfo["codons"]["gc3"], vinfo["codons"]["cpg_oe"], vinfo["codons"]["upa_oe"], vinfo["codons"]["enc"]))
                    rankings_rscu_pgc3.append((pr, sim["pearson_r"], f"v__{vname}", vdom, vinfo["codons"]["gc3"], vinfo["codons"]["cpg_oe"], vinfo["codons"]["upa_oe"], vinfo["codons"]["enc"]))
            rankings_rscu.sort(reverse=True)
            rankings_rscu_pgc3.sort(reverse=True)

        # Find SOKP01 rank in each ranking
        def find_rank(lst, fam_name, idx_name=2):
            for i, item in enumerate(lst, 1):
                if item[idx_name] == fam_name:
                    return i, len(lst), item
            return None, len(lst), None

        sokp_rank_dinuc, n_rk_dinuc, _ = find_rank(rankings_dinuc, "f__SOKP01", 2)
        ksm_rank_dinuc, _, _ = find_rank(rankings_dinuc, "f__Kosmotogaceae", 2)
        sokp_rank_rev, n_rk_rev, _ = find_rank(rankings_rev, "f__SOKP01", 2)
        sokp_rank_rscu, n_rk_rscu, sokp_rscu_item = find_rank(rankings_rscu, "f__SOKP01", 3)
        sokp_rank_pgc3, n_rk_pgc3, sokp_pgc3_item = find_rank(rankings_rscu_pgc3, "f__SOKP01", 2)

        # Per-ORF TSV rows
        for o in orfs_all:
            w = o.get("up_20_4", "")
            g_hit = ("GGTGA" in w) if len(w) == 17 else False
            b2_hit = (("GGAG" in w) or ("GAGGA" in w)) if len(w) == 17 else False
            agg_hit = ("AGGAG" in w) if len(w) == 17 else False
            dg_sokp = best_asd_duplex(w, sokp_asd)["best_dg37"] if (sokp_asd and len(w) == 17) else None
            dg_ksm = best_asd_duplex(w, ksm_asd)["best_dg37"] if (ksm_asd and len(w) == 17) else None
            tsv_rows.append({
                "lineage": lin, "contig": o["contig"], "contig_len": len(contigs[o["contig"]]),
                "strand": o["strand"], "start": o["start"], "end": o["end"],
                "aa_len": o["aa_len"], "start_codon": o["start_codon"], "stop_codon": o["stop_codon"],
                "igd_same_strand": o["igd_same_strand"], "overlap_junction": o["overlap_junction"],
                "up_20_4": w, "has_GGTGA": int(g_hit), "has_GGAG_or_GAGGA": int(b2_hit), "has_AGGAG": int(agg_hit),
                "best_dg37_sokp01_asd": dg_sokp, "best_dg37_kosmotoga_asd": dg_ksm,
            })

        # Separate non-overlapping vs overlapping same-strand ORF counts
        out[lin] = {
            "n_contigs": len(contigs),
            "total_bp": sum(len(s) for s in contigs.values()),
            "median_contig_len": float(np.median([len(s) for s in contigs.values()])),
            "architecture": {
                "n_orfs_ge60aa": len(orfs_all),
                "n_orfs_ge100aa": len(orfs_100),
                "n_contigs_0_or_1_orf": n_mono,
                "n_contigs_ge2_orfs": n_multi,
                "n_multi_same_strand": n_same_strand_multi,
                "n_multi_mixed_strand": n_mixed_strand_multi,
                "n_same_strand_pairs": len(igd_vals),
                "n_overlapping_pairs_le0": sum(1 for x in igd_vals if x <= 0),
                "n_tight_pairs_1_to_20nt": sum(1 for x in igd_vals if 1 <= x <= 20),
                "median_same_strand_igd": float(np.median(igd_vals)) if igd_vals else None,
                "overlap_junction_counts": dict(ov_counts.most_common(10)),
            },
            "rbs_ge60aa_ATG_GTG_TTG": rbs_all,
            "rbs_ge60aa_plus_strand_only": rbs_plus,
            "rbs_ge60aa_5p_complete_plus_incl_3partial": rbs_5c,
            "rbs_bootstrap_95ci": boot_ci,
            "rbs_ge60aa_ATG_only": rbs_atg,
            "rbs_ge100aa_ATG_GTG_TTG": rbs_100,
            "rbs_window_sensitivity": ext_win,
            "total_sd_gap_vs_key_hosts": (
                {
                    "sokp01_raw_any2": fam_summaries["f__SOKP01"]["median_raw_any2"],
                    "virus_minus_sokp01": (v_raw_any2 - fam_summaries["f__SOKP01"]["median_raw_any2"]),
                    "kosmotogaceae_raw_any2": fam_summaries["f__Kosmotogaceae"]["median_raw_any2"],
                    "virus_minus_kosmotogaceae": (v_raw_any2 - fam_summaries["f__Kosmotogaceae"]["median_raw_any2"]),
                    "dehalococcoidaceae_raw_any2": fam_summaries["f__Dehalococcoidaceae"]["median_raw_any2"],
                    "virus_minus_dehalococcoidaceae": (v_raw_any2 - fam_summaries["f__Dehalococcoidaceae"]["median_raw_any2"]),
                    "thermotogaceae_raw_any2": fam_summaries["f__Thermotogaceae"]["median_raw_any2"],
                    "virus_minus_thermotogaceae": (v_raw_any2 - fam_summaries["f__Thermotogaceae"]["median_raw_any2"]),
                } if v_raw_any2 is not None and "f__SOKP01" in fam_summaries else None
            ),
            "codons": {k: v for k, v in cod.items() if k != "rscu_59"},
            "stop_codon_recoding": recoding,
            "host_fit_rankings": {
                "dinuc_euclid_sokp01_rank": [sokp_rank_dinuc, n_rk_dinuc],
                "dinuc_euclid_kosmotogaceae_rank": [ksm_rank_dinuc, n_rk_dinuc],
                "rev_euclid_sokp01_rank": [sokp_rank_rev, n_rk_rev],
                "top10_dinuc_euclid": [
                    {"rank": i + 1, "family": x[2], "domain": x[3], "euclid_dist": x[0], "share_diff": x[1], "fam_share_dinuc": x[4], "fam_raw_any2": x[5]}
                    for i, x in enumerate(rankings_dinuc[:10])
                ],
                "top10_rev_euclid": [
                    {"rank": i + 1, "family": x[2], "domain": x[3], "euclid_dist": x[0], "share_diff": x[1], "fam_share_rev": x[4], "fam_raw_any2": x[5]}
                    for i, x in enumerate(rankings_rev[:10])
                ],
                "rscu_sokp01_rank": [sokp_rank_rscu, n_rk_rscu],
                "rscu_sokp01_pearson_r": sokp_rscu_item[0] if sokp_rscu_item else None,
                "rscu_gc3_controlled_sokp01_rank": [sokp_rank_pgc3, n_rk_pgc3],
                "rscu_gc3_controlled_sokp01_partial_r": sokp_pgc3_item[0] if sokp_pgc3_item else None,
                "top12_rscu_gc3_controlled": [
                    {"rank": i + 1, "taxon": x[2], "domain": x[3], "partial_r_gc3": x[0], "raw_pearson_r": x[1], "gc3": x[4], "cpg_oe": x[5], "upa_oe": x[6], "enc": x[7]}
                    for i, x in enumerate(rankings_rscu_pgc3[:12])
                ],
                "top12_rscu_matches": [
                    {"rank": i + 1, "taxon": x[3], "domain": x[4], "pearson_r": x[0], "cosine": x[1], "rmse": x[2], "gc3": x[5], "cpg_oe": x[6], "upa_oe": x[7], "enc": x[8]}
                    for i, x in enumerate(rankings_rscu[:12])
                ],
                "eukaryote_rscu_matches": [
                    {"taxon": x[3], "pearson_r": x[0], "cosine": x[1], "gc3": x[5], "cpg_oe": x[6], "upa_oe": x[7], "enc": x[8]}
                    for x in rankings_rscu if x[4] == "Eukaryota"
                ],
            },
        }
        print(f"  {lin}: {len(contigs)} contigs, {len(orfs_all)} ORFs (>=60aa), raw_any2={rbs_all.get('raw_all',{}).get('any_2mot')}, share_dinuc_2mot={v_share_dinuc}, share_rev_2mot={v_share_rev}, SOKP01 rank(dinuc)={sokp_rank_dinuc}/{n_rk_dinuc}, GC3={cod.get('gc3')}, CpG_OE={cod.get('cpg_oe')}, UpA_OE={cod.get('upa_oe')}, ENC={cod.get('enc')}")

    # Include eukaryote reference composition table
    out["eukaryote_reference_codons"] = {k: {kk: vv for kk, vv in v.items() if kk != "rscu_59"} for k, v in euk_codons.items()}

    # Write tracked viral ORF TSV
    if tsv_rows:
        tsv_path = DATA_DIR / "p3_viral_rbs_and_codons.tsv"
        cols = list(tsv_rows[0].keys())
        with open(tsv_path, "w") as f:
            f.write("\t".join(cols) + "\n")
            for r in tsv_rows:
                f.write("\t".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")
    return out


# ---------------------------------------------------------------------------
# Exhaustive 621-contig RdRP_4 + Durnavirales RBS audit (all 19 pinned runs)
# ---------------------------------------------------------------------------
_DURNA_CLADE_PREFIXES = (
    "Picobirnaviridae",
    "Partitiviridae_",
    "Amalgaviridae",
    "Curvulaviridae",
    "L2_cand_Aarhus6",
)


def call_orfs_5p_no_upstream_stop_prok(
    contigs: Dict[str, str],
    min_aa: int = 100,
    start_codons=START_CODONS_PROK,
    max_overlap_nt: int = 60,
    require_first_ge20: bool = True,
) -> List[Dict]:
    """Call + strand ORFs (>=min_aa, ATG/GTG/TTG) WITHOUT requiring an in-frame upstream stop codon,
    requiring at least 20 nt of 5' UTR before the start codon (closing the monocistronic 5'-UTR seen_stop blind spot).
    """
    acgt = set("ACGT")
    out: List[Dict] = []
    for cid, seq in contigs.items():
        L = len(seq)
        cands = []
        for frame in (0, 1, 2):
            pos = frame
            first_start = None
            while pos + 3 <= L:
                cod = seq[pos : pos + 3]
                if cod in STOP_CODONS_STD:
                    if first_start is not None and (pos + 3 - first_start) >= min_aa * 3:
                        if (not require_first_ge20) or first_start >= 20:
                            cands.append((pos + 3 - first_start, first_start, pos + 3, False))
                    first_start = None
                elif cod in start_codons and first_start is None:
                    if require_first_ge20 or pos >= 20:
                        first_start = pos
                pos += 3
            if first_start is not None and (pos - first_start) >= min_aa * 3:
                if (not require_first_ge20) or first_start >= 20:
                    cands.append((pos - first_start, first_start, pos, True))
        cands.sort(key=lambda x: x[0], reverse=True)
        acc = []
        for nt, a0, a1, p3 in cands:
            if all(min(a1, pa1) - max(a0, pa0) <= max_overlap_nt for _, pa0, pa1, _ in acc):
                acc.append((nt, a0, a1, p3))
        for nt, a0, a1, p3 in acc:
            if a0 < 20:
                continue
            up = seq[a0 - 20 : a0 - 3]
            if len(up) != 17 or not (set(up) <= acgt):
                continue
            internal = seq[a0 + 39 : a0 + 56] if (a1 - a0) >= 60 and a0 + 56 <= L else ""
            out.append({
                "contig": cid, "start": a0, "end": a1, "strand": "+",
                "cds_seq": seq[a0:a1], "start_codon": seq[a0 : a0 + 3],
                "up_20_4": up, "internal_40_56": internal if (len(internal) == 17 and set(internal) <= acgt) else "",
                "partial_5p": False, "partial_3p": p3, "nt_len": nt,
            })
    return out


def call_orfs_single_strand_complete(
    contigs: Dict[str, str],
    min_aa: int = 60,
    start_codons=START_CODONS_PROK,
    max_overlap_nt: int = 60,
) -> List[Dict]:
    """Call complete stop-terminated ORFs on a single strand without cross-strand suppression."""
    acgt = set("ACGT")
    out: List[Dict] = []
    for cid, seq in contigs.items():
        L = len(seq)
        cands = []
        for frame in (0, 1, 2):
            pos = frame
            first_start = None
            while pos + 3 <= L:
                cod = seq[pos : pos + 3]
                if cod in STOP_CODONS_STD:
                    if first_start is not None and (pos + 3 - first_start) >= min_aa * 3:
                        cands.append((pos + 3 - first_start, first_start, pos + 3))
                    first_start = None
                elif cod in start_codons and first_start is None:
                    first_start = pos
                pos += 3
        cands.sort(key=lambda x: x[0], reverse=True)
        acc = []
        for nt, a0, a1 in cands:
            if all(min(a1, pa1) - max(a0, pa0) <= max_overlap_nt for _, pa0, pa1 in acc):
                acc.append((nt, a0, a1))
        for nt, a0, a1 in acc:
            up = seq[a0 - 20 : a0 - 3] if a0 >= 20 else ""
            if len(up) != 17 or not (set(up) <= acgt):
                up = ""
            out.append({
                "contig": cid, "start": a0, "end": a1, "strand": "+",
                "cds_seq": seq[a0:a1], "start_codon": seq[a0 : a0 + 3],
                "up_20_4": up, "partial_5p": False, "nt_len": nt,
            })
    return out


def _call_5c_atg_plus(cid: str, seq: str, min_aa: int = 60, max_overlap_nt: int = 60) -> List[Dict]:
    """Call + strand ATG-only ORFs with an intact upstream stop codon (allowing 3'-partial ends)."""
    L = len(seq)
    acgt = set("ACGT")
    cands = []
    for frame in (0, 1, 2):
        pos = frame
        seen_stop = False
        first_s = None
        while pos + 3 <= L:
            cod = seq[pos : pos + 3]
            if cod in STOP_CODONS_STD:
                if seen_stop and first_s is not None and (pos + 3 - first_s) >= min_aa * 3:
                    cands.append((pos + 3 - first_s, first_s, pos + 3, False))
                seen_stop = True
                first_s = None
            elif seen_stop and cod == "ATG" and first_s is None:
                first_s = pos
            pos += 3
        if seen_stop and first_s is not None and (pos - first_s) >= min_aa * 3:
            cands.append((pos - first_s, first_s, pos, True))
    cands.sort(key=lambda x: x[0], reverse=True)
    acc = []
    for nt, a0, a1, p3f in cands:
        if all(min(a1, pa1) - max(a0, pa0) <= max_overlap_nt for _, pa0, pa1, _ in acc):
            acc.append((nt, a0, a1, p3f))
    out = []
    for nt, a0, a1, p3f in acc:
        up = seq[a0 - 20 : a0 - 3] if a0 >= 20 else ""
        if len(up) == 17 and set(up) <= acgt:
            internal = seq[a0 + 39 : a0 + 56] if (a1 - a0) >= 60 and a0 + 56 <= L else ""
            out.append({
                "contig": cid, "start": a0, "end": a1, "strand": "+", "start_codon": "ATG",
                "up_20_4": up, "internal_40_56": internal if (len(internal) == 17 and "N" not in internal) else "",
                "partial_5p": False, "partial_3p": p3f, "nt_len": nt,
            })
    return out


def run_rdrp1_filter_edge_audit() -> Dict:
    """Test RdRP_1 (PF00680, E<=1e-4) contigs >=1,000 nt across the 19 pinned runs that failed
    P2's Durnavirales BLASTP E<=1e-5 cutoff (closing the P2 filter-edge blind spot).
    """
    p3_c = pillar_cache("p3")
    p2_c = CACHE_ROOT / "p2"
    fa_p = p3_c / "logan_19runs_all_pfam_rdrp_oriented.fasta"
    tsv_p = p3_c / "logan_19runs_all_pfam_rdrp_hits.tsv"
    if not (fa_p.exists() and tsv_p.exists()):
        fa_p = p2_c / "logan_19runs_all_pfam_rdrp_oriented.fasta"
        tsv_p = p2_c / "logan_19runs_all_pfam_rdrp_hits.tsv"
    if not (fa_p.exists() and tsv_p.exists()):
        return {"status": "not_cached"}

    with open(tsv_p) as f:
        pf_rows = list(csv.DictReader(f, delimiter="\t"))
    pf_seqs = {rec.id: str(rec.seq).upper().replace("U", "T") for rec in SeqIO.parse(fa_p, "fasta")}
    acgt = set("ACGT")

    excl_rdrp1 = [r for r in pf_rows if int(r["in_rdrp1_e1e4"]) == 1 and int(r["in_621_durna_rdrp4"]) == 0]
    all_rdrp1 = [r for r in pf_rows if int(r["in_rdrp1_e1e4"]) == 1]
    excl_non_rdrp4 = [r for r in pf_rows if int(r["in_rdrp4_e1e4"]) == 0 and int(r["in_621_durna_rdrp4"]) == 0]

    def _eval_subset(label: str, cids: List[str], orfs: List[Dict], seed: int) -> Dict:
        valid = [o for o in orfs if len(o.get("up_20_4", "")) == 17 and set(o["up_20_4"]) <= acgt]
        if not valid:
            return {"label": label, "n_contigs": len(cids), "n_starts": 0}
        res = analyze_rbs_orfs(valid, n_shuffles=300, max_orfs_for_null=1500, seed=seed)
        n = res["n_starts"]
        ng = round(res["raw_all"]["ggtga"] * n)
        nb2 = round(res["raw_all"]["b2"] * n)
        nany = round(res["raw_all"]["any_2mot"] * n)
        bp_g = float(stats.binomtest(ng, n, max(1e-6, res["null_dinuc"]["ggtga"]), alternative="greater").pvalue)
        bp_b2 = float(stats.binomtest(nb2, n, max(1e-6, res["null_dinuc"]["b2"]), alternative="greater").pvalue)
        return {
            "label": label,
            "n_contigs": len(cids),
            "n_starts": n,
            "n_ggtga": ng,
            "n_b2": nb2,
            "n_any2": nany,
            "raw_ggtga": res["raw_all"]["ggtga"],
            "raw_b2": res["raw_all"]["b2"],
            "raw_any2": res["raw_all"]["any_2mot"],
            "dinuc_ggtga": res["null_dinuc"]["ggtga"],
            "dinuc_b2": res["null_dinuc"]["b2"],
            "ex_dinuc_ggtga": res["excess_dinuc"]["ggtga"],
            "ex_dinuc_b2": res["excess_dinuc"]["b2"],
            "share_dinuc_2mot": res["ggtga_share_dinuc_2mot"],
            "share_dinuc_4motA": res["ggtga_share_dinuc_4motA"],
            "share_rc_2mot": res["ggtga_share_rc_2mot"],
            "emp_p_ggtga": res.get("emp_p_dinuc_ggtga"),
            "binom_p_ggtga": bp_g,
            "binom_p_b2": bp_b2,
        }

    pooled_out: Dict[str, List[Dict]] = {}
    for mname, fn in [
        ("5c_plus_prok", lambda d: call_orfs_5p_complete_plus(d, min_aa=60)),
        ("5p_no_upstream_stop_prok", lambda d: call_orfs_5p_no_upstream_stop_prok(d, min_aa=100, require_first_ge20=True)),
        ("6frame_complete", lambda d: call_orfs_sd_free(d, min_aa=60)),
    ]:
        rows_m = []
        for idx_s, (lbl, rlist) in enumerate([
            ("EXCLUDED_RdRP1_failed_Durna_E1e5", excl_rdrp1),
            ("ALL_RdRP1_E1e4", all_rdrp1),
            ("EXCLUDED_nonRdRP4_failed_Durna_E1e5", excl_non_rdrp4),
        ]):
            cids = [r["contig_id"] for r in rlist]
            sub_d = {c: pf_seqs[c] for c in cids}
            rows_m.append(_eval_subset(lbl, cids, fn(sub_d), seed=810 + idx_s))
        pooled_out[mname] = rows_m

    by_rclu: Dict[str, List[str]] = collections.defaultdict(list)
    for r in excl_rdrp1:
        by_rclu[r["all_pfam_clu20_id"]].append(r["contig_id"])

    clu_rows_5c = []
    clu_rows_nostop = []
    max_ggtga_hits_any_clu = 0
    n_clu_reproducing_l2 = 0
    for idx_c, (clu, cs) in enumerate(sorted(by_rclu.items(), key=lambda x: -len(x[1]))):
        sub_d = {c: pf_seqs[c] for c in cs}
        e5 = _eval_subset(clu, cs, call_orfs_5p_complete_plus(sub_d, min_aa=60), seed=900 + idx_c)
        en = _eval_subset(clu, cs, call_orfs_5p_no_upstream_stop_prok(sub_d, min_aa=100, require_first_ge20=True), seed=1200 + idx_c)
        max_ggtga_hits_any_clu = max(max_ggtga_hits_any_clu, e5.get("n_ggtga", 0), en.get("n_ggtga", 0))
        for er in (e5, en):
            sh = er.get("share_dinuc_2mot")
            if (
                er.get("n_starts", 0) >= 10
                and er.get("n_ggtga", 0) >= 4
                and er.get("raw_any2", 0.0) >= 0.20
                and sh is not None
                and sh >= 0.50
            ):
                n_clu_reproducing_l2 += 1
        if len(cs) >= 5:
            clu_rows_5c.append(e5)
            clu_rows_nostop.append(en)

    return {
        "n_all_pfam_rdrp_contigs_19runs": len(pf_rows),
        "n_all_rdrp1_e1e4_contigs": len(all_rdrp1),
        "n_excluded_rdrp1_contigs": len(excl_rdrp1),
        "n_excluded_non_rdrp4_contigs": len(excl_non_rdrp4),
        "n_excluded_rdrp1_mmseqs_clu20_clusters": len(by_rclu),
        "max_ggtga_hits_in_any_excluded_rdrp1_cluster": max_ggtga_hits_any_clu,
        "n_excluded_rdrp1_clusters_reproducing_72pct_ggtga_sd": n_clu_reproducing_l2,
        "pooled_by_mode": pooled_out,
        "excluded_rdrp1_clu20_ge5_contigs": {
            "5c_plus_prok": clu_rows_5c,
            "5p_no_upstream_stop_prok": clu_rows_nostop,
        },
    }


def run_mirrored_control_sensitivity() -> Dict:
    """Evaluate all 3 literal interpretations of Anthropic's 'mirrored reading frames' / 'mirrored control frames':
      (a) downstream [+4, +20] forward (s[a0+3:a0+20]) & spatially reflected [+4, +20][::-1] across start codons,
      (b) opposite-strand (-) ORFs starting with ATG/GTG/TTG vs. + strand viral ORFs,
      (c) de novo ORFs called on 5'->3' reversed contigs seq[::-1],
    across L1 (56), Durna_35 (35), L1_plus_Durna_35 (91), L2a8 (8), L2_cand_Aarhus6 (6),
    ALL_Durnavirales_391 (391), Picobirnaviridae_188 (188), Durna_nonPicobirna_203 (203), and ALL_621 (621).
    """
    shared = CACHE_ROOT / "shared"
    acgt = set("ACGT")
    ab6_ids = {
        "SRR26215707_101118", "SRR26215707_164829", "SRR26215707_345397",
        "SRR26215707_168543", "SRR26215707_40388", "SRR26215706_185952",
    }
    l2a8_ids = ab6_ids | {"SRR7286715_95695", "SRR11829101_63016"}

    groups_dict: Dict[str, Dict[str, str]] = {}
    cur_fa = shared / "p2_curated_viral_contigs.fasta"
    if cur_fa.exists() and cur_fa.stat().st_size > 0:
        l1_d, d35_d, l2a8_d, ab6_d = {}, {}, {}, {}
        for rec in SeqIO.parse(cur_fa, "fasta"):
            parts = rec.id.split("|")
            cls = parts[0]
            cid = parts[1] if len(parts) > 1 else parts[0]
            seq = str(rec.seq).upper().replace("U", "T")
            if cls == "L1":
                l1_d[cid] = seq
            else:
                d35_d[cid] = seq
                if cid in l2a8_ids:
                    l2a8_d[cid] = seq
                if cid in ab6_ids:
                    ab6_d[cid] = seq
        groups_dict["L1"] = l1_d
        groups_dict["Durna_35"] = d35_d
        groups_dict["L1_plus_Durna_35"] = {**l1_d, **d35_d}
        groups_dict["L2a8"] = l2a8_d
        groups_dict["L2_cand_Aarhus6"] = ab6_d

    fa_621 = shared / "p2_all_durnavirales_19runs.fasta"
    tsv_621 = shared / "p2_all_durnavirales_clusters.tsv"
    if not tsv_621.exists():
        tsv_621 = DATA_DIR / "p2_all_durnavirales_clusters.tsv"
    if fa_621.exists() and tsv_621.exists():
        with open(tsv_621) as f:
            meta621 = {r["contig_id"]: r for r in csv.DictReader(f, delimiter="\t")}
        seqs621 = {rec.id.split("|")[0]: str(rec.seq).upper().replace("U", "T") for rec in SeqIO.parse(fa_621, "fasta")}
        groups_dict["ALL_Durnavirales_391"] = {
            c: seqs621[c] for c, m in meta621.items() if m["clade"].startswith(_DURNA_CLADE_PREFIXES)
        }
        groups_dict["Picobirnaviridae_188"] = {
            c: seqs621[c] for c, m in meta621.items() if m["clade"] == "Picobirnaviridae"
        }
        groups_dict["Durna_nonPicobirna_203"] = {
            c: seqs621[c] for c, m in meta621.items()
            if m["clade"].startswith(_DURNA_CLADE_PREFIXES) and m["clade"] != "Picobirnaviridae"
        }
        groups_dict["ALL_621"] = seqs621

    def _window_rates(windows: List[str]) -> Dict:
        ws = [w for w in windows if len(w) == 17 and set(w) <= acgt]
        n = len(ws)
        if n == 0:
            return {"n": 0}
        cnt = collections.Counter()
        for w in ws:
            g, b2, b4a, _ = _group_flags(w)
            cnt["ggtga"] += int(g)
            cnt["b2"] += int(b2)
            cnt["b4a"] += int(b4a)
            cnt["any_2mot"] += int(g or b2)
            cnt["any_4motA"] += int(g or b4a)
        return {
            "n": n,
            "n_ggtga": cnt["ggtga"],
            "n_b2": cnt["b2"],
            "n_any2": cnt["any_2mot"],
            "n_any4a": cnt["any_4motA"],
            **{k: cnt[k] / n for k in ("ggtga", "b2", "b4a", "any_2mot", "any_4motA")},
        }

    def _compare(obs_ws: List[str], ctrl_ws: List[str]) -> Dict:
        o = _window_rates(obs_ws)
        c = _window_rates(ctrl_ws)
        if o["n"] == 0 or c["n"] == 0:
            return {"obs_n": o["n"], "ctrl_n": c["n"], "ggtga_share_2mot": None, "ggtga_share_4motA": None}
        ex_g = o["ggtga"] - c["ggtga"]
        ex_b2 = o["b2"] - c["b2"]
        ex_b4a = o["b4a"] - c["b4a"]
        return {
            "obs_n": o["n"],
            "ctrl_n": c["n"],
            "obs_n_ggtga": o["n_ggtga"],
            "obs_n_b2": o["n_b2"],
            "obs_n_any2": o["n_any2"],
            "ctrl_n_ggtga": c["n_ggtga"],
            "ctrl_n_b2": c["n_b2"],
            "ctrl_n_any2": c["n_any2"],
            "obs_ggtga": o["ggtga"],
            "obs_b2": o["b2"],
            "obs_b4a": o["b4a"],
            "obs_any2": o["any_2mot"],
            "obs_any4a": o["any_4motA"],
            "ctrl_ggtga": c["ggtga"],
            "ctrl_b2": c["b2"],
            "ctrl_b4a": c["b4a"],
            "ctrl_any2": c["any_2mot"],
            "ctrl_any4a": c["any_4motA"],
            "excess_ggtga": ex_g,
            "excess_b2": ex_b2,
            "excess_b4a": ex_b4a,
            "ggtga_share_2mot": _compute_share(ex_g, ex_b2),
            "ggtga_share_4motA": _compute_share(ex_g, ex_b4a),
        }

    out_groups: Dict[str, Dict] = {}
    for gname, gseqs in groups_dict.items():
        if not gseqs:
            continue
        # (a) Downstream [+4, +20] forward & spatially reflected [+4, +20][::-1]
        ds_res = {}
        for mlbl, orfs in [
            ("6frame_complete_ge60aa", call_orfs_sd_free(gseqs, min_aa=60)),
            ("5c_plus_prok_ge60aa", call_orfs_5p_complete_plus(gseqs, min_aa=60)),
            ("5p_no_upstream_stop_prok_ge100aa", call_orfs_5p_no_upstream_stop_prok(gseqs, min_aa=100, require_first_ge20=True)),
        ]:
            obs_w, dw_fwd, dw_refl = [], [], []
            for o in orfs:
                if o.get("partial_5p") or len(o.get("up_20_4", "")) != 17 or not (set(o["up_20_4"]) <= acgt):
                    continue
                s = gseqs[o["contig"]] if o["strand"] == "+" else rc(gseqs[o["contig"]])
                a0 = o["start"] if o["strand"] == "+" else (len(s) - o["end"])
                if a0 + 20 <= len(s):
                    dw = s[a0 + 3 : a0 + 20]
                    if len(dw) == 17 and set(dw) <= acgt:
                        obs_w.append(o["up_20_4"])
                        dw_fwd.append(dw)
                        dw_refl.append(dw[::-1])
            ds_res[mlbl] = {
                "forward_plus4_to_plus20": _compare(obs_w, dw_fwd),
                "spatially_reflected_plus4_to_plus20_rev": _compare(obs_w, dw_refl),
            }

        # (b) Opposite-strand (-) ORFs starting with ATG/GTG/TTG vs + strand ORFs
        rc_gseqs = {c: rc(s) for c, s in gseqs.items()}
        opp_res = {
            "5c_plus_vs_5c_minus_ge60aa": _compare(
                [o["up_20_4"] for o in call_orfs_5p_complete_plus(gseqs, min_aa=60)],
                [o["up_20_4"] for o in call_orfs_5p_complete_plus(rc_gseqs, min_aa=60)],
            ),
            "single_strand_complete_plus_vs_minus_ge60aa": _compare(
                [o["up_20_4"] for o in call_orfs_single_strand_complete(gseqs, min_aa=60)],
                [o["up_20_4"] for o in call_orfs_single_strand_complete(rc_gseqs, min_aa=60)],
            ),
            "5p_no_upstream_stop_plus_vs_minus_ge100aa": _compare(
                [o["up_20_4"] for o in call_orfs_5p_no_upstream_stop_prok(gseqs, min_aa=100, require_first_ge20=True)],
                [o["up_20_4"] for o in call_orfs_5p_no_upstream_stop_prok(rc_gseqs, min_aa=100, require_first_ge20=True)],
            ),
        }

        # (c) De novo ORFs called on 5'->3' reversed contigs seq[::-1]
        rev_gseqs = {c: s[::-1] for c, s in gseqs.items()}
        rev_ctg_res = {
            "6frame_complete_ge60aa": _compare(
                [o["up_20_4"] for o in call_orfs_sd_free(gseqs, min_aa=60)],
                [o["up_20_4"] for o in call_orfs_sd_free(rev_gseqs, min_aa=60)],
            ),
            "5c_plus_prok_ge60aa": _compare(
                [o["up_20_4"] for o in call_orfs_5p_complete_plus(gseqs, min_aa=60)],
                [o["up_20_4"] for o in call_orfs_5p_complete_plus(rev_gseqs, min_aa=60)],
            ),
            "5p_no_upstream_stop_prok_ge100aa": _compare(
                [o["up_20_4"] for o in call_orfs_5p_no_upstream_stop_prok(gseqs, min_aa=100, require_first_ge20=True)],
                [o["up_20_4"] for o in call_orfs_5p_no_upstream_stop_prok(rev_gseqs, min_aa=100, require_first_ge20=True)],
            ),
        }

        out_groups[gname] = {
            "n_contigs": len(gseqs),
            "a_downstream_plus4_to_plus20": ds_res,
            "b_opposite_strand_minus_orfs": opp_res,
            "c_reversed_contig_5to3_orfs": rev_ctg_res,
        }

    return {
        "controls_tested": [
            "a_downstream_plus4_to_plus20: forward s[a0+3:a0+20] and spatially reflected s[a0+3:a0+20][::-1] across start codons",
            "b_opposite_strand_minus_orfs: opposite-strand (-) ORFs starting with ATG/GTG/TTG vs. + strand viral ORFs",
            "c_reversed_contig_5to3_orfs: de novo ORFs called on 5'->3' reversed contigs seq[::-1]",
        ],
        "groups": out_groups,
    }


def run_exhaustive_durnavirales_rbs() -> Dict:
    """Scan RBS GGTGA vs AGGAG/GGAG/GAGGA across all 621 oriented RdRP_4 + Durnavirales contigs."""
    shared = CACHE_ROOT / "shared"
    fa_path = shared / "p2_all_durnavirales_19runs.fasta"
    tsv_path_in = shared / "p2_all_durnavirales_clusters.tsv"
    if not tsv_path_in.exists():
        tsv_path_in = DATA_DIR / "p2_all_durnavirales_clusters.tsv"
    if not (fa_path.exists() and tsv_path_in.exists()):
        return {"status": "missing_shared_p2_all_durnavirales_inputs"}

    with open(tsv_path_in) as f:
        meta = {r["contig_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    seqs = {rec.id.split("|")[0]: str(rec.seq).upper().replace("U", "T") for rec in SeqIO.parse(fa_path, "fasta")}
    acgt = set("ACGT")

    orfs_5c: Dict[str, List[Dict]] = {}
    orfs_5c_atg: Dict[str, List[Dict]] = {}
    orfs_6f: Dict[str, List[Dict]] = {}
    orfs_rdrp: Dict[str, List[Dict]] = {}
    orfs_5p_nostop: Dict[str, List[Dict]] = {}
    orfs_5p_nostop_edgeskip: Dict[str, List[Dict]] = {}
    for cid, seq in seqs.items():
        orfs_5c[cid] = [
            o for o in call_orfs_5p_complete_plus({cid: seq}, min_aa=60, max_overlap_nt=60)
            if len(o["up_20_4"]) == 17 and set(o["up_20_4"]) <= acgt
        ]
        orfs_5c_atg[cid] = _call_5c_atg_plus(cid, seq, min_aa=60, max_overlap_nt=60)
        orfs_6f[cid] = [
            o for o in call_orfs_sd_free({cid: seq}, min_aa=60, max_overlap_nt=60, allow_partial=False)
            if len(o["up_20_4"]) == 17 and set(o["up_20_4"]) <= acgt
        ]
        orfs_5p_nostop[cid] = call_orfs_5p_no_upstream_stop_prok(
            {cid: seq}, min_aa=100, max_overlap_nt=60, require_first_ge20=True
        )
        orfs_5p_nostop_edgeskip[cid] = call_orfs_5p_no_upstream_stop_prok(
            {cid: seq}, min_aa=100, max_overlap_nt=60, require_first_ge20=False
        )
        m = meta[cid]
        fm = m.get("first_M_offset_aa", "")
        orfs_rdrp[cid] = []
        if fm not in ("", "NA", "None", "-1"):
            a0 = int(m["rdrp_nt_start_oriented"]) + int(fm) * 3
            if a0 >= 20 and a0 + 3 <= len(seq) and seq[a0 : a0 + 3] == "ATG":
                up = seq[a0 - 20 : a0 - 3]
                if len(up) == 17 and set(up) <= acgt:
                    internal = seq[a0 + 39 : a0 + 56] if a0 + 56 <= len(seq) else ""
                    orfs_rdrp[cid] = [{
                        "contig": cid, "start": a0, "end": len(seq), "strand": "+", "start_codon": "ATG",
                        "up_20_4": up, "internal_40_56": internal if (len(internal) == 17 and "N" not in internal) else "",
                        "partial_5p": False, "nt_len": len(seq) - a0,
                    }]

    def _eval(group_type: str, label: str, cids: List[str], odict: Dict[str, List[Dict]], n_shuf: int, seed: int) -> Optional[Dict]:
        orfs = [o for c in cids for o in odict[c]]
        if not orfs:
            return None
        r = analyze_rbs_orfs(orfs, n_shuffles=n_shuf, max_orfs_for_null=1500, seed=seed)
        n = r["n_starts"]
        ng = round(r["raw_all"]["ggtga"] * n)
        nb2 = round(r["raw_all"]["b2"] * n)
        nany = round(r["raw_all"]["any_2mot"] * n)
        binom_p_g = float(stats.binomtest(ng, n, max(1e-6, r["null_dinuc"]["ggtga"]), alternative="greater").pvalue)
        binom_p_b2 = float(stats.binomtest(nb2, n, max(1e-6, r["null_dinuc"]["b2"]), alternative="greater").pvalue)
        return {
            "group_type": group_type, "label": label, "n_contigs": len(cids), "n_starts": n,
            "n_ggtga": ng, "n_b2": nb2, "n_any2": nany,
            "raw_ggtga": r["raw_all"]["ggtga"], "raw_b2": r["raw_all"]["b2"], "raw_any2": r["raw_all"]["any_2mot"],
            "dinuc_ggtga": r["null_dinuc"]["ggtga"], "dinuc_b2": r["null_dinuc"]["b2"],
            "ex_dinuc_ggtga": r["excess_dinuc"]["ggtga"], "ex_dinuc_b2": r["excess_dinuc"]["b2"],
            "rev_b2": r["null_rev"]["b2"],
            "share_dinuc_2mot": r["ggtga_share_dinuc_2mot"],
            "share_dinuc_4motA": r["ggtga_share_dinuc_4motA"],
            "share_rev_2mot": r["ggtga_share_rev_2mot"],
            "share_rev_4motA": r["ggtga_share_rev_4motA"],
            "share_rc_2mot": r["ggtga_share_rc_2mot"],
            "emp_p_ggtga": r.get("emp_p_dinuc_ggtga"),
            "emp_p_b2": r.get("emp_p_dinuc_b2"),
            "binom_p_ggtga": binom_p_g,
            "binom_p_b2": binom_p_b2,
        }

    def _is_durna(clade: str) -> bool:
        return clade.startswith(_DURNA_CLADE_PREFIXES)

    all_cids = list(meta.keys())
    durna_cids = [c for c, m in meta.items() if _is_durna(m["clade"])]
    durna_nonpico = [c for c, m in meta.items() if _is_durna(m["clade"]) and m["clade"] != "Picobirnaviridae"]
    partiti_all = [c for c, m in meta.items() if m["clade"].startswith("Partitiviridae_") or m["clade"] == "L2_cand_Aarhus6"]
    rdrp4_other = [c for c, m in meta.items() if not _is_durna(m["clade"])]

    by_clade: Dict[str, List[str]] = collections.defaultdict(list)
    by_c20: Dict[str, List[str]] = collections.defaultdict(list)
    for c, m in meta.items():
        by_clade[m["clade"]].append(c)
        by_c20[m["clu20_id"]].append(c)

    pooled_defs = [
        ("ALL_621", all_cids),
        ("ALL_Durnavirales_391", durna_cids),
        ("Durna_nonPicobirna_203", durna_nonpico),
        ("Partitiviridae_plus_L2_149", partiti_all),
        ("RdRP4_other_230", rdrp4_other),
    ]
    modes = [
        ("5c_plus_prok", orfs_5c, 400, 101),
        ("5c_plus_ATG", orfs_5c_atg, 400, 202),
        ("6frame_complete", orfs_6f, 400, 303),
        ("rdrp_firstATG", orfs_rdrp, 400, 404),
        ("5p_no_upstream_stop_prok", orfs_5p_nostop, 400, 505),
    ]

    block: Dict[str, object] = {
        "n_total_contigs": len(seqs),
        "n_durnavirales_contigs": len(durna_cids),
        "n_durna_non_picobirna_contigs": len(durna_nonpico),
        "n_rdrp4_other_contigs": len(rdrp4_other),
        "n_mmseqs_clu20_clusters": len(by_c20),
        "orf_totals": {
            "5c_plus_prok": sum(len(v) for v in orfs_5c.values()),
            "5c_plus_ATG": sum(len(v) for v in orfs_5c_atg.values()),
            "6frame_complete": sum(len(v) for v in orfs_6f.values()),
            "rdrp_firstATG": sum(len(v) for v in orfs_rdrp.values()),
            "5p_no_upstream_stop_prok": sum(len(v) for v in orfs_5p_nostop.values()),
        },
        "by_mode": {},
        "clu20_summary": {},
        "no_upstream_stop_edge_skip_sensitivity": [
            r for lb, cs in [
                ("ALL_621", all_cids),
                ("ALL_Durnavirales_391", durna_cids),
                ("Durna_nonPicobirna_203", durna_nonpico),
                ("Picobirnaviridae", by_clade.get("Picobirnaviridae", [])),
                ("L2_cand_Aarhus6", by_clade.get("L2_cand_Aarhus6", [])),
            ]
            if (r := _eval("sensitivity", lb, cs, orfs_5p_nostop_edgeskip, 400, 606))
        ],
        "c006_ggtga_hit_audit": [],
    }
    tsv_rows: List[Dict] = []

    for mname, odict, nshuf, seed in modes:
        p_rows = [r for lb, cs in pooled_defs if (r := _eval("pooled", lb, cs, odict, nshuf, seed))]
        c_rows = [r for cl, cs in sorted(by_clade.items(), key=lambda x: -len(x[1])) if (r := _eval("clade", cl, cs, odict, nshuf, seed + 17))]
        block["by_mode"][mname] = {"pooled": p_rows, "by_clade": c_rows}
        for r in p_rows + c_rows:
            tsv_rows.append({"orf_mode": mname, **r})

    for mname, odict, nshuf, seed in [modes[0], modes[1], modes[2], modes[4]]:
        clu_rows = []
        for clu, cs in sorted(by_c20.items(), key=lambda x: -len(x[1])):
            mix = dict(collections.Counter(meta[c]["clade"] for c in cs).most_common(4))
            top_cl = next(iter(mix))
            r = _eval("clu20", f"{clu}:{top_cl}({mix[top_cl]})", cs, odict, 300, seed + 99)
            if r:
                r["clu20_id"] = clu
                r["clade_mix"] = mix
                clu_rows.append(r)
                if r["n_contigs"] >= 5:
                    tsv_rows.append({"orf_mode": mname, **{k: v for k, v in r.items() if k not in ("clu20_id", "clade_mix")}})
        block["clu20_summary"][mname] = clu_rows

    block["rdrp1_blastp_filter_edge_audit"] = run_rdrp1_filter_edge_audit()

    # Audit the 3 heterogeneous GGTGA hits driving C006's 5c+ prok spike
    for cid, m in sorted(meta.items()):
        if m["clu20_id"] != "C006":
            continue
        for o in orfs_5c[cid]:
            if "GGTGA" in o["up_20_4"]:
                block["c006_ggtga_hit_audit"].append({
                    "contig_id": cid, "clade": m["clade"], "top_ref_acc": m["top_ref_acc"],
                    "top_ref_pident": m["top_ref_pident"], "start_codon": o["start_codon"],
                    "spacer_nt": 15 - o["up_20_4"].rfind("GGTGA"), "up_20_4": o["up_20_4"],
                })

    tsv_out = DATA_DIR / "p3_all_durnavirales_rbs.tsv"
    cols = list(tsv_rows[0].keys())
    with open(tsv_out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in tsv_rows:
            out.write("\t".join(
                "" if r[c] is None else (f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]))
                for c in cols
            ) + "\n")
    print(f"Exhaustive 621-contig Durnavirales RBS done: {len(tsv_rows)} summary rows -> {tsv_out.name}")
    return block


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["benchmarks", "viruses", "durnavirales", "all"], default="all")
    args = parser.parse_args()

    selftest_dinuc_shuffle()
    p3_cache = pillar_cache("p3")
    out_json = RESULTS_DIR / "p3_translation_host_signals_audit.json"
    state_cache = p3_cache / "_benchmark_state.json"

    if args.mode == "durnavirales":
        if not out_json.exists():
            raise FileNotFoundError(f"Missing {out_json}; run --mode all first.")
        with open(out_json) as f:
            payload = json.load(f)
        # Ensure all 91 curated contigs (including 4th Sediment_Partitiviridae_other Alphapartiti) are in p3_viral_rbs_and_codons.tsv
        groups_cur = load_viral_contigs_with_lineage()
        if groups_cur.get("Sediment_Partitiviridae_other"):
            sokp_asd = payload.get("task1_16s_asd_survey", {}).get("by_family", {}).get("f__SOKP01", {}).get("top_tail_14_rna")
            ksm_asd = payload.get("task1_16s_asd_survey", {}).get("by_family", {}).get("f__Kosmotogaceae", {}).get("top_tail_14_rna")
            tsv_rows_v = []
            for lin_k in ("Lineage1", "Lineage1_complete4ORF", "Lineage2", "Sediment_Picobirnaviridae", "Sediment_Partitiviridae_other"):
                ctgs_k = groups_cur.get(lin_k, {})
                for o in call_orfs_sd_free(ctgs_k, min_aa=60, start_codons=START_CODONS_PROK, max_overlap_nt=60, allow_partial=False):
                    w = o.get("up_20_4", "")
                    g_hit = ("GGTGA" in w) if len(w) == 17 else False
                    b2_hit = (("GGAG" in w) or ("GAGGA" in w)) if len(w) == 17 else False
                    agg_hit = ("AGGAG" in w) if len(w) == 17 else False
                    dg_sokp = best_asd_duplex(w, sokp_asd)["best_dg37"] if (sokp_asd and len(w) == 17) else None
                    dg_ksm = best_asd_duplex(w, ksm_asd)["best_dg37"] if (ksm_asd and len(w) == 17) else None
                    tsv_rows_v.append({
                        "lineage": lin_k, "contig": o["contig"], "contig_len": len(ctgs_k[o["contig"]]),
                        "strand": o["strand"], "start": o["start"], "end": o["end"],
                        "aa_len": o["aa_len"], "start_codon": o["start_codon"], "stop_codon": o["stop_codon"],
                        "igd_same_strand": o["igd_same_strand"], "overlap_junction": o["overlap_junction"],
                        "up_20_4": w, "has_GGTGA": int(g_hit), "has_GGAG_or_GAGGA": int(b2_hit), "has_AGGAG": int(agg_hit),
                        "best_dg37_sokp01_asd": dg_sokp, "best_dg37_kosmotoga_asd": dg_ksm,
                    })
            if tsv_rows_v:
                v_tsv_path = DATA_DIR / "p3_viral_rbs_and_codons.tsv"
                v_cols = list(tsv_rows_v[0].keys())
                with open(v_tsv_path, "w") as vf:
                    vf.write("\t".join(v_cols) + "\n")
                    for r in tsv_rows_v:
                        vf.write("\t".join("" if r[c] is None else str(r[c]) for c in v_cols) + "\n")
            # Update Sediment_Partitiviridae_other n_contigs=4 RBS/codon metrics in payload
            part_ctgs = groups_cur["Sediment_Partitiviridae_other"]
            if len(part_ctgs) == 4 and "tasks3_4_viral_rbs_and_codons" in payload:
                lin_p = "Sediment_Partitiviridae_other"
                orfs_p = call_orfs_sd_free(part_ctgs, min_aa=60, start_codons=START_CODONS_PROK, max_overlap_nt=60, allow_partial=False)
                orfs_p_atg = call_orfs_sd_free(part_ctgs, min_aa=60, start_codons={"ATG"}, max_overlap_nt=60, allow_partial=False)
                orfs_p_100 = call_orfs_sd_free(part_ctgs, min_aa=100, start_codons=START_CODONS_PROK, max_overlap_nt=60, allow_partial=False)
                orfs_p_5c = call_orfs_5p_complete_plus(part_ctgs, min_aa=60, max_overlap_nt=60)
                cod_p = compute_codon_metrics([o["cds_seq"] for o in orfs_p])
                prev_p = payload["tasks3_4_viral_rbs_and_codons"].get(lin_p, {})
                prev_p.update(sanitize_json({
                    "n_contigs": len(part_ctgs),
                    "total_bp": sum(len(s) for s in part_ctgs.values()),
                    "median_contig_len": float(np.median([len(s) for s in part_ctgs.values()])),
                    "rbs_ge60aa_ATG_GTG_TTG": analyze_rbs_orfs(orfs_p, n_shuffles=1000, seed=7000 + len(lin_p), asd_tail_rna=sokp_asd),
                    "rbs_ge60aa_plus_strand_only": analyze_rbs_orfs([o for o in orfs_p if o["strand"] == "+"], n_shuffles=500, seed=7300 + len(lin_p), asd_tail_rna=sokp_asd),
                    "rbs_ge60aa_5p_complete_plus_incl_3partial": analyze_rbs_orfs(orfs_p_5c, n_shuffles=500, seed=7400 + len(lin_p), asd_tail_rna=sokp_asd),
                    "rbs_ge60aa_ATG_only": analyze_rbs_orfs(orfs_p_atg, n_shuffles=200, seed=7100 + len(lin_p)),
                    "rbs_ge100aa_ATG_GTG_TTG": analyze_rbs_orfs(orfs_p_100, n_shuffles=200, seed=7200 + len(lin_p)),
                    "codons": {k: v for k, v in cod_p.items() if k != "rscu_59"},
                    "stop_codon_recoding": test_stop_codon_recoding(part_ctgs),
                }))
                payload["tasks3_4_viral_rbs_and_codons"][lin_p] = prev_p

        payload["exhaustive_durnavirales_rbs_19runs"] = sanitize_json(run_exhaustive_durnavirales_rbs())
        payload["mirrored_control_sensitivity"] = sanitize_json(run_mirrored_control_sensitivity())
        text = json.dumps(payload, indent=2, allow_nan=False)
        json.loads(text, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant: {x}")))
        assert "/Users/" not in text and "/home/" not in text, "Forbidden absolute home path in JSON!"
        with open(out_json, "w") as f:
            f.write(text + "\n")
        print(f"Updated strict RFC 8259 JSON with exhaustive_durnavirales_rbs_19runs & mirrored_control_sensitivity: {out_json.name} ({len(text)/1024:.1f} KB)")
        return

    panel_path = p3_cache / "ref_panel.json"
    if not panel_path.exists():
        raise FileNotFoundError(f"Missing {panel_path}. Fetch reference panel first.")
    with open(panel_path) as f:
        panel = json.load(f)

    if args.mode in ("benchmarks", "all"):
        _, asd_summary = run_task1_16s_asd(p3_cache, panel)
        _, genome_codons, rbs_summary = run_task2_benchmark(p3_cache, panel, asd_summary)
        # Save intermediate state so --mode viruses can re-run fast without redoing nhmmer/shuffles
        with open(state_cache, "w") as f:
            json.dump(sanitize_json({
                "asd_summary": asd_summary,
                "rbs_summary": rbs_summary,
                "genome_codons": genome_codons,
            }), f, allow_nan=False)
    else:
        with open(state_cache) as f:
            st = json.load(f)
        asd_summary = st["asd_summary"]
        rbs_summary = st["rbs_summary"]
        genome_codons = st["genome_codons"]

    if args.mode in ("viruses", "all"):
        # Reconstruct ref_virus rscu_59 from ref_viruses/*.gb if running standalone
        ref_virus_full = {}
        ref_vdir = p3_cache / "ref_viruses"
        if ref_vdir.exists():
            for gb_p in sorted(ref_vdir.glob("*.gb")):
                orfs_gb, _ = parse_genbank_cds(gb_p)
                cod_gb = compute_codon_metrics([o["cds_seq"] for o in orfs_gb])
                ref_virus_full[gb_p.stem] = {
                    "codons": {k: v for k, v in cod_gb.items() if k != "rscu_59"},
                    "rscu_59": cod_gb.get("rscu_59"),
                }
        virus_summary = run_tasks3_4_viruses(
            p3_cache, rbs_summary["all_families"], genome_codons, asd_summary, ref_virus_full
        )
    else:
        virus_summary = {"status": "benchmarks_only_run"}

    payload = sanitize_json({
        "pillar": "P3_translation_host_signals",
        "conjecture": "216_asgard_rna_viruses",
        "snapshot_claims_audited": {
            "lineage1_ggtga_share_fig1c_5b": 0.38,
            "lineage2_ggtga_share_fig1c_5b": 0.72,
            "archaea_median_ggtga_share": 0.50,
            "bacteria_median_ggtga_share": 0.05,
            "viral_sd_rate_claimed": "48/129 (>33%) vs 8% mirrored control",
            "lineage1_n_starts": 1008,
            "lineage2_n_starts": 68,
            "sokp01_caveat": "fell short of expected top 5%; Lineage 1 SD rate exceeded SOKP01 by more than any of 18 archaeal virus-host pairs",
        },
        "methods": {
            "window": "[-20, -4] nt inclusive relative to +1 of start codon (17 nt)",
            "null_controls": [
                "reversed_sequence_w[::-1] (preserves exact base composition & purine richness)",
                "reverse_complement_rc(w) (antisense strand; flips purine/pyrimidine skew)",
                "internal_coding_window_[+40,+56] (in-frame same-strand coding background)",
                "altschul_erickson_1985_exact_dinucleotide_shuffle (uniform Eulerian trail preserving s[0], s[-1], mononucleotides, and all 16 dinucleotides)",
            ],
            "motif_sets": {
                "GGTGA": ["GGTGA"],
                "AGGAG_like_2mot_fig1c": list(BACT_2MOT),
                "bact_4mot_A": list(BACT_4MOT_A),
                "bact_4mot_B": list(BACT_4MOT_B),
            },
            "orf_calling": "Official NCBI PGAP GFF3 CDS starts for reference genomes and 40 largest annotated f__SOKP01 MAGs; transparent SD-free longest-ORF caller for unannotated MAGs and viral contigs (cross-validated against PGAP).",
            "rfam_16s_hmms": ["RF01959 (SSU_rRNA_archaea)", "RF00177 (SSU_rRNA_bacteria)"],
        },
        "task1_16s_asd_survey": asd_summary,
        "task2_rbs_family_benchmark": rbs_summary,
        "tasks3_4_viral_rbs_and_codons": virus_summary,
        "exhaustive_durnavirales_rbs_19runs": (
            run_exhaustive_durnavirales_rbs() if args.mode == "all" else None
        ),
        "mirrored_control_sensitivity": (
            run_mirrored_control_sensitivity() if args.mode == "all" else None
        ),
    })

    # Write strict RFC 8259 JSON and verify zero /Users/ or /home/ paths
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, allow_nan=False)
    # Re-parse with strict constant trap
    def _reject_const(x):
        raise ValueError(f"Non-RFC8259 constant: {x}")
    json.loads(text, parse_constant=_reject_const)
    assert "/Users/" not in text and "/home/" not in text, "Forbidden absolute home path in JSON!"
    with open(out_json, "w") as f:
        f.write(text + "\n")
    print(f"Wrote strict RFC 8259 JSON: {out_json} ({len(text)/1024:.1f} KB)")


if __name__ == "__main__":
    main()
