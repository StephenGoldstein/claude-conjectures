#!/usr/bin/env python3
"""Pillar 3 Independent Audit (v2, full 18-repeat GD1 set) for Conjecture #31 (FRIDGE).

Reproducible, self-contained computational audit covering:
1. Public benchmark discovery & caching via C31_CACHE (`scripts/_paths.py`):
   - FRIDGE+ complete phages (Cluster GD1 — the only complete phage genomes
     matching QIG57856.1 in NCBI nt/nr and Foldseek bfvd_v3):
       * PauloDiaboli (MN908685.1): 7 repeats (4 arrayed + 3 dispersed)
       * A3Wally      (MZ150783.1): 6 repeats (4 arrayed + 2 dispersed)
       * Dodo         (PZ531200.1): 5 repeats (4 arrayed + 1 dispersed)
     Total: 18 repeats spanning 9 unique predicted 8-bp sites (100% 2-nt overlap).
   - FRIDGE- sister phages in Cluster GD:
       * GD2: Big4 (ON637770.1), Zooman (OK040793.1), Erasmago (PhagesDB FASTA)
       * GD3: Cece (OP068343.1)
       * GD4: Pumpernickel (OK040790.1)
   - Distant Caudoviricetes relatives (via blastn): OR222099.1 (260 kb), OQ999401.1 (129 kb).
   - 25 unrelated complete Microbacterium phages across genome sizes (verified FRIDGE-).
   - 4 complete Microbacterium host chromosomes (incl. isolation host M. foliorum NZ_CP031425.1).
   - 2 public Illumina WGS datasets: A3Wally (SRR25641502, MiSeq) & Dodo (SRR39864441, NextSeq 1000).
2. Exact genome-wide FRIDGE repeat discovery (main array + dispersed orphan repeats),
   exact masking (±60 bp per repeat, asserted <= 1000 bp/genome), TREP deduplication,
   and strand-symmetrized Markov models of order 0..5 with exact 0.00 RC symmetry check.
3. Controls: reversed sites, complement-only sites, Eulerian dinucleotide-shuffled
   controls (200 reps), position-resolved 1-mismatch controls (positions 1..8) for
   both the 4-repeat array and all 18 repeats, 6/7/8/9-bp length sensitivity,
   GC/palindrome/dinucleotide composition, and Bio.Restriction REBASE sub-motif checks.
4. Solving the FRIDGE- sister-phage paradox & phylogenetic purging test:
   - Cross-phage 9x10 matrix for ALL 9 unique sites (4 arrayed + 5 dispersed).
   - Dispersed-5 owner (0-count) vs non-owner 98%-ANI sibling O/E comparison.
   - Real-pair (13 pairs, 76.3%–98.3% ANI, 7%–96% cov) & synthetic-ANI (70%–99%)
     null curves for random 0-count 8-mers (unconditioned & GC=3,4 matched), plus
     aligned-vs-unaligned block decomposition and theoretical IBD curve `1 - cov*ANI^8`.
   - Exact orthologous locus analysis (with GD2/GD3/GD4 outgroups + SYN/NS codon class)
     for ALL 3 sibling-specific dispersed swaps (GATGATTA, ATTGATTC, CCCTAGTC),
     plus genome-wide outgroup-polarized GD1-loss vs GD2-gain test benchmarked
     against all GC=3/4 PauloDiaboli-absent 8-mers and genome-wide SYN/(SYN+NS) rates.
5. Follow-up #1 quantitative test (uniform 75 kb theory + real-genome 32,896 canonical
   8-mer fractions in phage/host/25 rivals + enrichment of R1..R4, DISP5, and ALL9
   vs 2,000 GC-matched random 0-count 8-mer sets).
6. Single-pass Illumina WGS minor-allele completion test (Q>=20/30/35, Ti/Tv, strand
   concordance, loci>=2) across ALL owner target sites (7 in A3Wally? 6 in A3Wally,
   5 in Dodo) plus direct inspection of A3Wally's purged ATTGATTA ortholog (pos0=79494).

Outputs:
- results/p3_depletion_evolution_audit.json (strict RFC 8259, allow_nan=False)
- data/p3_genome_depletion.tsv
- data/p3_sister_ortholog_purging.tsv
"""
from __future__ import annotations

import csv
import json
import math
import random
import re
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from Bio import Restriction, SeqIO
from Bio.Seq import Seq
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
from _paths import DATA_DIR, RESULTS_DIR, pillar_cache  # noqa: E402

CACHE = pillar_cache("p3_depletion_evolution")
RAW_CACHE = CACHE.parent / "raw_inputs"
GD_DIR = CACHE / "cluster_gd"
UNREL_DIR = CACHE / "unrelated_microb_phages"
HOST_DIR = CACHE / "hosts"
SRA_DIR = CACHE / "sra"

NCBI_DELAY = 0.45
USER_AGENT = "c31-fridge-audit/2.0"

CLUSTER_GD_PHAGES = [
    "PauloDiaboli", "A3Wally", "Dodo",
    "Big4", "Erasmago", "Zooman", "Cece", "Pumpernickel",
]
GD1_FRIDGE_PLUS = ["PauloDiaboli", "A3Wally", "Dodo"]
GD2_SISTERS = ["Big4", "Erasmago", "Zooman"]
GD_OUTGROUPS = ["Cece", "Pumpernickel"]
DISTANT_RELATIVES = ["OR222099.1", "OQ999401.1"]

HOST_SPECS = [
    ("M_foliorum_NRRL_B24224", "NZ_CP031425.1", "M_foliorum_NRRL_B24224.fasta"),
    ("M_paraoxydans", "NZ_CP064873.1", "Microbacterium_paraoxydans_NZ_CP064873.1.fasta"),
    ("M_oxydans", "NZ_CP162522.1", "Microbacterium_oxydans_NZ_CP162522.1.fasta"),
    ("M_testaceum", "NZ_CP103793.1", "Microbacterium_testaceum_NZ_CP103793.1.fasta"),
]

SRA_RUNS = {
    "A3Wally": (
        "SRR25641502",
        "SRR25641502_A3Wally.fastq.gz",
        "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR256/002/SRR25641502/SRR25641502.fastq.gz",
        "Illumina MiSeq",
    ),
    "Dodo": (
        "SRR39864441",
        "SRR39864441_Dodo.fastq.gz",
        "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR398/041/SRR39864441/SRR39864441.fastq.gz",
        "NextSeq 1000",
    ),
}

ARRAY_SITES_8 = {
    "R1_ALL3": "ATGGCAAT",
    "R2_ALL3": "TAACGTCC",
    "R3_ALL3": "CAAGAGTA",
    "R4_ALL3": "TGGAGCTA",
}
DISPERSED_SITES_8 = {
    "D1_PD_ONLY": "GATGATTA",
    "D1_AW_ONLY": "ATTGATTC",
    "D2_PD_ONLY": "TATGATGT",
    "D3_PD_AW":   "CGTTGGTT",
    "D3_DO_ONLY": "CCCTAGTC",
}
ALL9_SITES_8 = {**ARRAY_SITES_8, **DISPERSED_SITES_8}
ARRAY_LIST = list(ARRAY_SITES_8.values())
DISP_LIST = list(DISPERSED_SITES_8.values())
ALL9_LIST = list(ALL9_SITES_8.values())

QIG57856_FALLBACK_SEQ = (
    "MKQITFDWAAGKLTVLIGNSDAPVYYPSTEALIESLSEPHRIVCEATFESFNIEQRKRVIELAAAGGHEF"
    "LTLPNRQTGRYRRYLGYEDKTDEIDVAVLREQSLAKPERLKVPNVRELDDERVTDLKAANHELMILRRTL"
    "NIVPNKSKLGFKTVSAKDYYADDIIRLLPEFKTLTPTQQLALGSAGKYSKTLVAAAAKATKFSESRGDFE"
    "HYAGLFAHGYPSQIRSDFMHWRFRFAAKHGVTLSDFRRECRWLYHQLKSHKASL"
)

RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")
COMP_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")
BASE_TO_INT = np.full(256, -1, dtype=np.int16)
BASE_TO_INT[ord("A")] = 0
BASE_TO_INT[ord("C")] = 1
BASE_TO_INT[ord("G")] = 2
BASE_TO_INT[ord("T")] = 3
INT_TO_BASE = "ACGT"


def rc(seq: str) -> str:
    return seq.translate(RC_TRANS)[::-1]


def comp_only(seq: str) -> str:
    return seq.translate(COMP_TRANS)


def canon(kmer: str) -> str:
    r = rc(kmer)
    return kmer if kmer <= r else r


def is_palindrome(seq: str) -> bool:
    return seq == rc(seq)


def kmer_to_idx(kmer: str) -> int:
    v = 0
    for ch in kmer:
        v = (v << 2) | int(BASE_TO_INT[ord(ch)])
    return v


def idx_to_kmer(idx: int, k: int) -> str:
    out = []
    for _ in range(k):
        out.append(INT_TO_BASE[idx & 3])
        idx >>= 2
    return "".join(reversed(out))


def build_canon_maps(k: int = 8):
    n = 1 << (2 * k)
    rc_idx = np.zeros(n, dtype=np.int32)
    for i in range(n):
        r = 0
        x = i
        for _ in range(k):
            r = (r << 2) | (3 - (x & 3))
            x >>= 2
        rc_idx[i] = r
    canon_ids = np.where(np.arange(n, dtype=np.int32) <= rc_idx)[0]
    canon_kmers = [idx_to_kmer(int(i), k) for i in canon_ids]
    gc_counts = np.array([km.count("G") + km.count("C") for km in canon_kmers], dtype=np.int8)
    return rc_idx, canon_ids, canon_kmers, gc_counts


RC8_IDX, CANON8_IDS, CANON8_KMERS, CANON8_GC = build_canon_maps(8)
CANON8_POS = {km: i for i, km in enumerate(CANON8_KMERS)}
IS_PAL8 = CANON8_IDS == RC8_IDX[CANON8_IDS]


def count_all_kmers_fast(seq: str, k: int) -> np.ndarray:
    n_k = 1 << (2 * k)
    counts = np.zeros(n_k, dtype=np.int64)
    arr = BASE_TO_INT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    valid = arr >= 0
    padded = np.concatenate(([False], valid, [False]))
    diff = np.diff(padded.astype(np.int8))
    starts = np.where(diff == 1)[0]
    ends = np.where(diff == -1)[0]
    weights = 4 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    for s0, e0 in zip(starts, ends):
        if (e0 - s0) < k:
            continue
        win = np.lib.stride_tricks.sliding_window_view(arr[s0:e0].astype(np.int64), k)
        for i in range(0, win.shape[0], 200_000):
            counts += np.bincount(win[i : i + 200_000] @ weights, minlength=n_k)
    return counts


def valid_window_count(seq: str, k: int) -> int:
    arr = BASE_TO_INT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    valid = arr >= 0
    padded = np.concatenate(([False], valid, [False]))
    diff = np.diff(padded.astype(np.int8))
    starts = np.where(diff == 1)[0]
    ends = np.where(diff == -1)[0]
    return int(sum(max(0, int(e - s) - k + 1) for s, e in zip(starts, ends)))


def count_both_strands_exact(seq: str, site: str) -> int:
    def count_ov(hay: str, needle: str) -> int:
        c = 0
        start = 0
        while True:
            i = hay.find(needle, start)
            if i == -1:
                return c
            c += 1
            start = i + 1
    rs = rc(site)
    return count_ov(seq, site) + (0 if rs == site else count_ov(seq, rs))


def canon8_counts_from_fwd(fwd8: np.ndarray) -> np.ndarray:
    folded = fwd8 + fwd8[RC8_IDX]
    out = folded[CANON8_IDS].copy()
    out[IS_PAL8] //= 2
    return out


class FastMarkov:
    def __init__(self, seq: str, order: int):
        self.order = order
        self._seq = seq
        self._vp_cache: Dict[int, int] = {}
        if order == 0:
            c1 = count_all_kmers_fast(seq, 1)
            c1_sym = c1 + c1[np.array([3, 2, 1, 0])]
            self.p0 = c1_sym / max(1, c1_sym.sum())
        else:
            fwd_k1 = count_all_kmers_fast(seq, order + 1)
            rc_k1_map = np.zeros(len(fwd_k1), dtype=np.int32)
            for i in range(len(fwd_k1)):
                r = 0
                x = i
                for _ in range(order + 1):
                    r = (r << 2) | (3 - (x & 3))
                    x >>= 2
                rc_k1_map[i] = r
            self.ck1 = fwd_k1 + fwd_k1[rc_k1_map]
            self.ck = self.ck1.reshape(-1, 4).sum(axis=1)
            self.p_init = self.ck / max(1, int(self.ck.sum()))
            denom = np.maximum(self.ck[:, None], 1)
            self.trans = self.ck1.reshape(-1, 4) / denom
            self.trans[self.ck == 0] = 0.0

    def valid_pos(self, L: int) -> int:
        if L not in self._vp_cache:
            self._vp_cache[L] = valid_window_count(self._seq, L)
        return self._vp_cache[L]

    def _prob_one(self, site: str) -> float:
        L = len(site)
        if self.order == 0:
            p = 1.0
            for ch in site:
                p *= float(self.p0[BASE_TO_INT[ord(ch)]])
            return p
        assert L > self.order
        ctx = kmer_to_idx(site[: self.order])
        p = float(self.p_init[ctx])
        mask = (1 << (2 * self.order)) - 1
        for i in range(self.order, L):
            b = int(BASE_TO_INT[ord(site[i])])
            p *= float(self.trans[ctx, b])
            ctx = ((ctx << 2) | b) & mask
        return p

    def expected_both(self, site: str) -> Tuple[float, float]:
        vp = self.valid_pos(len(site))
        p_f = self._prob_one(site)
        rs = rc(site)
        p_r = self._prob_one(rs)
        p_sym = 0.5 * (p_f + p_r)
        exp = vp * p_sym if rs == site else 2.0 * vp * p_sym
        return float(exp), float(abs(p_f - p_r))

    def expected_all_canon8(self) -> np.ndarray:
        vp = self.valid_pos(8)
        n8 = 1 << 16
        idx = np.arange(n8, dtype=np.int32)
        if self.order == 0:
            p = np.ones(n8, dtype=np.float64)
            for shift in range(14, -2, -2):
                p *= self.p0[(idx >> shift) & 3]
        else:
            o = self.order
            ctx = idx >> (2 * (8 - o))
            p = self.p_init[ctx].copy()
            mask = (1 << (2 * o)) - 1
            for pos in range(o, 8):
                b = (idx >> (2 * (7 - pos))) & 3
                p *= self.trans[ctx, b]
                ctx = ((ctx << 2) | b) & mask
        p_sym = 0.5 * (p + p[RC8_IDX])
        exp_c = 2.0 * vp * p_sym[CANON8_IDS]
        exp_c[IS_PAL8] *= 0.5
        return exp_c


def garwood_poisson_ci(k: int, alpha: float = 0.05) -> Tuple[float, float]:
    lo = 0.0 if k == 0 else 0.5 * float(stats.chi2.ppf(alpha / 2.0, 2 * k))
    hi = 0.5 * float(stats.chi2.ppf(1.0 - alpha / 2.0, 2 * (k + 1)))
    return lo, hi


def poisson_p_le(k: int, mu: float) -> float:
    return float(stats.poisson.cdf(k, mu)) if mu > 0 else (1.0 if k >= 0 else 0.0)


def poisson_p_ge(k: int, mu: float) -> float:
    if k <= 0:
        return 1.0
    return float(stats.poisson.sf(k - 1, mu)) if mu > 0 else 0.0


def dinuc_shuffle(seq: str, rng: random.Random) -> str:
    if len(seq) <= 2:
        return seq
    edges: Dict[str, List[str]] = defaultdict(list)
    for i in range(len(seq) - 1):
        edges[seq[i]].append(seq[i + 1])
    last = seq[-1]
    for _ in range(200):
        nodes = [b for b in edges if edges[b]]
        last_edge = {}
        ok = True
        for b in nodes:
            if b == last:
                continue
            last_edge[b] = rng.choice(list(set(edges[b])))
        for b in last_edge:
            cur = b
            seen = set()
            while cur != last:
                if cur in seen or cur not in last_edge:
                    ok = False
                    break
                seen.add(cur)
                cur = last_edge[cur]
            if not ok:
                break
        if not ok:
            continue
        adj: Dict[str, List[str]] = {}
        for b, outs in edges.items():
            rem = list(outs)
            if b in last_edge:
                rem.remove(last_edge[b])
                rng.shuffle(rem)
                rem.append(last_edge[b])
            else:
                rng.shuffle(rem)
            adj[b] = rem
        cur = seq[0]
        res = [cur]
        while adj.get(cur):
            nxt = adj[cur].pop(0)
            res.append(nxt)
            cur = nxt
        if len(res) == len(seq):
            return "".join(res)
    return seq


def http_get_text(url: str, timeout: int = 60) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    return urllib.request.urlopen(req, timeout=timeout).read().decode("utf-8", errors="replace")


def ensure_inputs() -> Path:
    for d in (GD_DIR, UNREL_DIR, HOST_DIR, SRA_DIR):
        d.mkdir(parents=True, exist_ok=True)
    q_faa = CACHE / "QIG57856.1.faa"
    raw_q = RAW_CACHE / "QIG57856.1.faa"
    if not q_faa.exists():
        q_faa.write_text(raw_q.read_text() if raw_q.exists() else f">QIG57856.1\n{QIG57856_FALLBACK_SEQ}\n")

    meta_path = GD_DIR / "cluster_gd_meta.json"
    if not meta_path.exists():
        meta = {}
        for p in CLUSTER_GD_PHAGES:
            d = json.loads(http_get_text(f"https://phagesdb.org/api/phages/{p}/", timeout=30))
            meta[p] = {
                "subcluster": (d.get("psubcluster") or {}).get("subcluster"),
                "genbank_accession": d.get("genbank_accession"),
                "genome_length": d.get("genome_length"),
                "gcpercent": d.get("gcpercent"),
                "end_type": d.get("end_type"),
                "repeat_length": d.get("repeat_length"),
                "host_genus": (d.get("isolation_host") or {}).get("genus"),
                "host_species": (d.get("isolation_host") or {}).get("species"),
                "host_strain": (d.get("isolation_host") or {}).get("strain_name"),
                "host_acc": (d.get("isolation_host") or {}).get("genbank_accession"),
                "fasta_file": d.get("fasta_file"),
                "coverage": d.get("coverage"),
                "seq_method": (d.get("seq_method") or {}).get("short_name"),
            }
            time.sleep(NCBI_DELAY)
        meta_path.write_text(json.dumps(meta, indent=2))
    meta = json.loads(meta_path.read_text())

    for name, info in meta.items():
        acc = info.get("genbank_accession")
        out_gb = GD_DIR / f"{name}.gb"
        out_fa = GD_DIR / f"{name}.fasta"
        if acc and not out_gb.exists():
            out_gb.write_text(http_get_text(
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=gb&retmode=text"
            ))
            time.sleep(NCBI_DELAY)
        if not out_gb.exists() and not out_fa.exists() and info.get("fasta_file"):
            out_fa.write_text(http_get_text(info["fasta_file"]))
            time.sleep(NCBI_DELAY)

    for acc in DISTANT_RELATIVES:
        out_gb = GD_DIR / f"{acc}.gb"
        if not out_gb.exists():
            out_gb.write_text(http_get_text(
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=gb&retmode=text"
            ))
            time.sleep(NCBI_DELAY)

    for _, hacc, fname in HOST_SPECS:
        out_h = HOST_DIR / fname
        if not out_h.exists():
            out_h.write_text(http_get_text(
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={hacc}&rettype=fasta&retmode=text",
                timeout=120,
            ))
            time.sleep(NCBI_DELAY)

    unrel_manifest = UNREL_DIR / "manifest.json"
    if not unrel_manifest.exists():
        term = urllib.parse.quote('"Microbacterium phage"[Title] AND "complete genome"[Title] AND 15000:250000[SLEN]')
        r = json.loads(http_get_text(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&term={term}&retmax=100&retmode=json"))
        ids = r["esearchresult"]["idlist"]
        time.sleep(NCBI_DELAY)
        sd = json.loads(http_get_text(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&id={','.join(ids)}&retmode=json"))["result"]
        skip = {s.lower() for s in CLUSTER_GD_PHAGES}
        cands = []
        for i in ids:
            rec = sd.get(i, {})
            t = rec.get("title", "")
            if not any(s in t.lower() for s in skip):
                cands.append((rec.get("accessionversion"), rec.get("slen"), t))
        cands.sort(key=lambda x: x[1])
        step = max(1, len(cands) // 24)
        picked = cands[::step][:24]
        unrel_manifest.write_text(json.dumps(picked, indent=2))
    for acc, _, _ in json.loads(unrel_manifest.read_text()):
        out = UNREL_DIR / f"{acc}.fasta"
        if not out.exists():
            out.write_text(http_get_text(
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
            ))
            time.sleep(NCBI_DELAY)

    for phage, (_, fname, url, _) in SRA_RUNS.items():
        out = SRA_DIR / fname
        if not out.exists():
            urllib.request.urlretrieve(url, out)
    return q_faa


def deduplicate_trep(seq: str) -> Tuple[str, int]:
    idx = seq.find(seq[:50], len(seq) // 2)
    if idx > 0:
        return seq[:idx], len(seq) - idx
    return seq, 0


def find_all_fridge_repeats(seq: str, max_mm: int = 2) -> List[Dict]:
    """Genome-wide discovery of both arrayed and dispersed FRIDGE repeats (both strands)."""
    motif = "CCCGAAATGGGC"
    L = len(seq)
    hits = []
    for strand, s in [("+", seq), ("-", rc(seq))]:
        for m in re.finditer(r"(?=(.{12}))", s):
            sub = m.group(1)
            mm = sum(a != b for a, b in zip(sub, motif))
            if mm <= max_mm:
                p = m.start()
                l12 = s[max(0, p - 12) : p]
                r12 = s[p + 12 : p + 24]
                if len(l12) == 12 and len(r12) == 12 and ("GGC" in l12[:6] and "CCC" in r12[6:]):
                    p_fwd = p if strand == "+" else (L - (p + 12))
                    gL = l12[5:10]
                    gR = r12[2:7]
                    ov = gL[3:5] == rc(gR[3:5])
                    site = gL + rc(gR[:3])
                    hits.append({
                        "core_pos0_fwd": p_fwd,
                        "strand": strand,
                        "core_mismatches": mm,
                        "left_12": l12,
                        "core_12": sub,
                        "right_12": r12,
                        "gL_5nt": gL,
                        "gR_5nt": gR,
                        "overlap_2nt_match": ov,
                        "predicted_site_8bp": site,
                    })
    hits.sort(key=lambda x: x["core_pos0_fwd"])
    return hits


def locate_fridge_and_mask_all(name: str, seq: str, q_faa: Path, buffer_bp: int = 60) -> Dict:
    with tempfile.TemporaryDirectory() as td:
        sfa = Path(td) / f"{name}.fa"
        sfa.write_text(f">{name}\n{seq}\n")
        r = subprocess.run(
            ["tblastn", "-query", str(q_faa), "-subject", str(sfa), "-evalue", "1e-10",
             "-outfmt", "6 pident length qstart qend sstart send evalue bitscore"],
            capture_output=True, text=True, check=True,
        )
        lines = [ln for ln in r.stdout.strip().splitlines() if ln]
    repeats = find_all_fridge_repeats(seq, max_mm=2)
    if not lines:
        assert len(repeats) == 0, f"Unexpected repeats in FRIDGE- phage {name}: {repeats}"
        return {
            "fridge_present": False, "gene_start": None, "gene_end": None,
            "gene_pident": None, "gene_alen": None, "n_repeats": 0,
            "repeats": [], "mask_intervals": [], "mask_len": 0, "masked_seq": seq,
        }
    pid, alen, _, _, ss, se, ev, _ = lines[0].split("\t")
    lo_g, hi_g = min(int(ss), int(se)) - 1, max(int(ss), int(se))
    # Build merged mask intervals (±buffer_bp around every 36-nt repeat core+flanks)
    raw_iv = sorted((max(0, rep["core_pos0_fwd"] - buffer_bp), min(len(seq), rep["core_pos0_fwd"] + 12 + buffer_bp)) for rep in repeats)
    merged: List[Tuple[int, int]] = []
    for a, b in raw_iv:
        if not merged or a > merged[-1][1]:
            merged.append((a, b))
        else:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
    arr = list(seq)
    for a, b in merged:
        for j in range(a, b):
            arr[j] = "N"
    mask_len = sum(b - a for a, b in merged)
    assert mask_len <= 1000, f"Mask too large ({mask_len} bp) in {name}"
    for i, rep in enumerate(repeats, 1):
        rep["repeat_idx"] = i
        rep["in_main_array"] = (hi_g <= rep["core_pos0_fwd"] <= hi_g + 400)
        assert rep["overlap_2nt_match"], f"2-nt overlap failed in {name}: {rep}"
    return {
        "fridge_present": True,
        "gene_start": lo_g,
        "gene_end": hi_g,
        "gene_pident": float(pid),
        "gene_alen": int(alen),
        "gene_evalue": float(ev),
        "n_repeats": len(repeats),
        "n_array_repeats": sum(1 for x in repeats if x["in_main_array"]),
        "n_dispersed_repeats": sum(1 for x in repeats if not x["in_main_array"]),
        "repeats": repeats,
        "mask_intervals": [list(iv) for iv in merged],
        "mask_len": mask_len,
        "masked_seq": "".join(arr),
    }


def blastn_pairwise_stats(seq_a: str, seq_b: str, name_a: str, name_b: str) -> Dict:
    with tempfile.TemporaryDirectory() as td:
        fa_a = Path(td) / f"{name_a}.fa"
        fa_b = Path(td) / f"{name_b}.fa"
        fa_a.write_text(f">{name_a}\n{seq_a}\n")
        fa_b.write_text(f">{name_b}\n{seq_b}\n")
        r = subprocess.run(
            ["blastn", "-query", str(fa_a), "-subject", str(fa_b), "-task", "blastn",
             "-evalue", "1e-10", "-outfmt", "6 qstart qend sstart send pident length bitscore qseq sseq"],
            capture_output=True, text=True, check=True,
        )
    segs_a, segs_b = [], []
    num = 0.0
    den = 0
    la, lb = len(seq_a), len(seq_b)
    mapped_a = [""] * la
    score_a = np.zeros(la, dtype=np.float32)
    aln_mask_b = np.zeros(lb, dtype=bool)
    n_hsps = 0
    for line in r.stdout.splitlines():
        if not line.strip():
            continue
        qs, qe, ss, se, pid, ln, bs, qseq, sseq = line.split("\t")
        qs1, qe1 = int(qs) - 1, int(qe)
        b_lo, b_hi = (int(ss) - 1, int(se)) if int(ss) < int(se) else (int(se) - 1, int(ss))
        segs_a.append((min(qs1, qe1), max(qs1, qe1)))
        segs_b.append((b_lo, b_hi))
        aln_mask_b[b_lo:b_hi] = True
        num += float(pid) * int(ln)
        den += int(ln)
        n_hsps += 1
        s_dir = 1 if int(ss) < int(se) else -1
        qi = qs1
        bs_f = float(bs)
        for qc, sc in zip(qseq, sseq):
            if qc != "-":
                if bs_f > score_a[qi] and sc in "ACGT":
                    mapped_a[qi] = sc if s_dir == 1 else rc(sc)
                    score_a[qi] = bs_f
                qi += 1

    def merged_len(segs: List[Tuple[int, int]]) -> int:
        if not segs:
            return 0
        segs = sorted(segs)
        tot = 0
        cs, ce = segs[0]
        for s, e in segs[1:]:
            if s > ce:
                tot += ce - cs
                cs, ce = s, e
            else:
                ce = max(ce, e)
        return tot + (ce - cs)

    return {
        "n_hsps": n_hsps,
        "cov_a_pct": merged_len(segs_a) / max(1, la) * 100.0,
        "cov_b_pct": merged_len(segs_b) / max(1, lb) * 100.0,
        "weighted_ani_pct": num / den if den else 0.0,
        "mapped_a": "".join(c if c else "-" for c in mapped_a),
        "aln_mask_b": aln_mask_b,
    }


def extract_subseq_masked(seq: str, mask: np.ndarray, want_true: bool) -> str:
    b = np.frombuffer(seq.encode("ascii"), dtype=np.uint8).copy()
    b[(~mask) if want_true else mask] = ord("N")
    return b.tobytes().decode("ascii")


def build_cds_lookup(rec, max_len: int):
    arr: List[Optional[Tuple[int, int, int, str, str]]] = [None] * max_len
    for f in rec.features:
        if f.type == "CDS":
            s0, e0, st = int(f.location.start), int(f.location.end), f.location.strand
            lt = f.qualifiers.get("locus_tag", [""])[0]
            prod = f.qualifiers.get("product", [""])[0]
            for p in range(max(0, s0), min(max_len, e0)):
                arr[p] = (s0, e0, st, lt, prod)
    return arr


def classify_sub(seq: str, cds_lookup, pos0: int, alt_fwd: str) -> Dict:
    info = cds_lookup[pos0]
    if info is None:
        return {"region": "IGR", "locus_tag": "", "class": "IGR", "aa_ref": "", "aa_alt": ""}
    s0, e0, st, lt, _ = info
    if st == 1:
        off = pos0 - s0
        c0 = s0 + (off // 3) * 3
        cpos = off % 3
        if c0 + 3 > len(seq):
            return {"region": "PARTIAL", "locus_tag": lt, "class": "OTHER", "aa_ref": "", "aa_alt": ""}
        cod = seq[c0 : c0 + 3]
        alt_cod = cod[:cpos] + alt_fwd + cod[cpos + 1 :]
    else:
        off = (e0 - 1) - pos0
        c0 = (e0 - 1) - (off // 3) * 3 - 2
        cpos = off % 3
        if c0 < 0 or c0 + 3 > len(seq):
            return {"region": "PARTIAL", "locus_tag": lt, "class": "OTHER", "aa_ref": "", "aa_alt": ""}
        cod = rc(seq[c0 : c0 + 3])
        alt_cod = cod[:cpos] + rc(alt_fwd) + cod[cpos + 1 :]
    if "N" in cod or "N" in alt_cod:
        return {"region": "CDS", "locus_tag": lt, "class": "AMB", "aa_ref": "", "aa_alt": ""}
    aa_r = str(Seq(cod).translate(table=11))
    aa_a = str(Seq(alt_cod).translate(table=11))
    return {"region": "CDS", "locus_tag": lt, "class": "SYN" if aa_r == aa_a else "NS", "aa_ref": aa_r, "aa_alt": aa_a}


def codon_syn_ns_baseline(pd_rec, pd_seq: str, mapped_str: str) -> Dict:
    L = len(pd_seq)
    syn = ns = 0
    for f in pd_rec.features:
        if f.type != "CDS":
            continue
        s0, e0 = int(f.location.start), int(f.location.end)
        if e0 > L:
            continue
        st = f.location.strand
        for c0 in range(s0, e0 - 2, 3):
            cp = pd_seq[c0 : c0 + 3]
            cs = mapped_str[c0 : c0 + 3]
            if "-" in cs or "N" in cp or cp == cs:
                continue
            ap = str(Seq(rc(cp) if st == -1 else cp).translate(table=11))
            as_ = str(Seq(rc(cs) if st == -1 else cs).translate(table=11))
            if ap == as_:
                syn += 1
            else:
                ns += 1
    tot = syn + ns
    return {"syn": syn, "ns": ns, "total": tot, "syn_pct": round(100.0 * syn / tot, 2) if tot else 0.0}


def inspect_dispersed_swap_orthologs(gd_recs: Dict, gd_dedup: Dict[str, str]) -> List[Dict]:
    """Trace all 3 sibling-specific dispersed repeat targets across Cluster GD."""
    cases = [
        ("D1_PD_ONLY", "GATGATTA", "PauloDiaboli", "Dodo", 82208, "-"),
        ("D1_AW_ONLY", "ATTGATTC", "A3Wally", "PauloDiaboli", 78839, "-"),
        ("D3_DO_ONLY", "CCCTAGTC", "Dodo", "PauloDiaboli", 96849, "-"),
    ]
    out = []
    with tempfile.TemporaryDirectory() as td:
        for nm, s in gd_dedup.items():
            if nm in CLUSTER_GD_PHAGES:
                (Path(td) / f"{nm}.fa").write_text(f">{nm}\n{s}\n")
        for sid, motif, owner, anchor_nm, pos0, strand in cases:
            aseq = gd_dedup[anchor_nm]
            anchor_fwd = rc(motif) if strand == "-" else motif
            assert aseq[pos0 : pos0 + 8] == anchor_fwd, f"Anchor mismatch {sid}"
            cds_lk = build_cds_lookup(gd_recs[anchor_nm], len(aseq))
            fl = aseq[pos0 - 150 : pos0 + 158]
            qf = Path(td) / "q.fa"
            qf.write_text(f">q\n{fl}\n")
            states = {}
            for nm in CLUSTER_GD_PHAGES:
                r = subprocess.run(
                    ["blastn", "-query", str(qf), "-subject", str(Path(td) / f"{nm}.fa"),
                     "-task", "blastn", "-outfmt", "6 qstart qend sstart send pident length qseq sseq"],
                    capture_output=True, text=True, check=True,
                )
                hit = None
                for ln in r.stdout.splitlines():
                    qs, qe, ss, se, pid, ln2, qsq, ssq = ln.split("\t")
                    qs1, qe1 = int(qs) - 1, int(qe)
                    if qs1 <= 150 and 158 <= qe1 and int(ln2) >= 20:
                        qi = qs1
                        o8 = []
                        for qc, sc in zip(qsq, ssq):
                            if qc != "-":
                                if 150 <= qi < 158:
                                    o8.append(sc)
                                qi += 1
                        o8s = "".join(o8)
                        o8_disp = rc(o8s.replace("-", "")) if strand == "-" else o8s
                        diffs = []
                        for j in range(8):
                            if j < len(o8s) and o8s[j] != anchor_fwd[j] and o8s[j] in "ACGT":
                                diffs.append({"offset": j + 1, "anchor_pos0": pos0 + j, "anchor_base": anchor_fwd[j], "ortho_base": o8s[j], **classify_sub(aseq, cds_lk, pos0 + j, o8s[j])})
                        hit = {
                            "ortho_8mer": o8_disp,
                            "matches_target": (o8_disp == motif),
                            "flank_pident": round(float(pid), 2),
                            "flank_aln_len": int(ln2),
                            "subject_range": [int(ss), int(se)],
                            "n_diffs_vs_anchor": len(diffs),
                            "diffs_vs_anchor": diffs,
                        }
                        break
                states[nm] = hit
            out.append({
                "site_id": sid,
                "target_8mer": motif,
                "owner_phage": owner,
                "anchor_phage": anchor_nm,
                "anchor_pos0": pos0,
                "anchor_strand": strand,
                "cluster_gd_states": states,
            })
    return out


def analyze_sra_single_pass(
    phage: str,
    ref_seq: str,
    mask_intervals: List[List[int]],
    owner_sites: List[str],
    fq_path: Path,
    platform: str,
    rand0_sites: List[str],
    extra_check_pos0: Optional[int] = None,
) -> Dict:
    ref_fa = SRA_DIR / f"{phage}.fa"
    if not ref_fa.exists():
        ref_fa.write_text(f">{phage}\n{ref_seq}\n")
    bam = SRA_DIR / f"{phage}.sorted.bam"
    if not bam.exists():
        p1 = subprocess.run(["minimap2", "-ax", "sr", "-t", "4", str(ref_fa), str(fq_path)], capture_output=True, check=True)
        sam = SRA_DIR / f"{phage}.sam"
        sam.write_bytes(p1.stdout)
        subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
        subprocess.run(["samtools", "index", str(bam)], check=True)
        sam.unlink()
    fs = subprocess.run(["samtools", "flagstat", str(bam)], capture_output=True, text=True, check=True).stdout.splitlines()

    def in_mask(idx: int) -> bool:
        return any(idx < hi and (idx + 8) > lo for lo, hi in mask_intervals)

    def find_1mm(site: str):
        loci = []
        for st, pat in [("+", site), ("-", rc(site))]:
            for pos in range(8):
                for b in "ACGT":
                    if b == pat[pos]:
                        continue
                    m = pat[:pos] + b + pat[pos + 1 :]
                    start = 0
                    while True:
                        idx = ref_seq.find(m, start)
                        if idx == -1:
                            break
                        if not in_mask(idx):
                            loci.append((idx + pos, st, pat[pos], b, idx, m))
                        start = idx + 1
        return loci

    sets = {
        "TARGET_OWNER_ALL": owner_sites,
        "TARGET_ARRAY_R1_R4": ARRAY_LIST,
        "REVERSED_OWNER_ALL": [s[::-1] for s in owner_sites],
        "RAND0_GC34_n50": rand0_sites,
    }
    set_loci = {lbl: [x for s in sl for x in find_1mm(s)] for lbl, sl in sets.items()}
    all_pos = sorted({x[0] for ll in set_loci.values() for x in ll} | ({extra_check_pos0} if extra_check_pos0 is not None else set()))
    bed = SRA_DIR / f"{phage}_1mm_v2.bed"
    with open(bed, "w") as out:
        for p in all_pos:
            out.write(f"{phage}\t{p}\t{p+1}\n")

    needed_pos = set(all_pos)
    # SINGLE sequential samtools mpileup pass over tiny 192 kb genome (100x faster than -l bed!)
    mp = subprocess.run(
        ["samtools", "mpileup", "-q", "20", "-Q", "20", "-d", "10000", "-f", str(ref_fa), str(bam)],
        capture_output=True, text=True, check=True,
    )
    parsed: Dict[int, Tuple[str, List[Tuple[str, bool, int]]]] = {}
    for line in mp.stdout.splitlines():
        cols = line.split("\t")
        p0 = int(cols[1]) - 1
        if p0 not in needed_pos:
            continue
        _, pos1, rbase, dp, bases, quals = cols
        if int(dp) == 0:
            continue
        rb = rbase.upper()
        obs_list = []
        i = 0
        qi = 0
        n = len(bases)
        while i < n:
            c = bases[i]
            if c == "^":
                i += 2
                continue
            if c == "$":
                i += 1
                continue
            if c in "+-":
                i += 1
                num = ""
                while i < n and bases[i].isdigit():
                    num += bases[i]
                    i += 1
                i += int(num)
                continue
            if c == "*":
                i += 1
                qi += 1
                continue
            q = ord(quals[qi]) - 33 if qi < len(quals) else 0
            qi += 1
            if c == ".":
                obs_list.append((rb, True, q))
            elif c == ",":
                obs_list.append((rb, False, q))
            elif c in "ACGT":
                obs_list.append((c, True, q))
            elif c in "acgt":
                obs_list.append((c.upper(), False, q))
            i += 1
        parsed[int(pos1) - 1] = (rb, obs_list)

    def is_ti(a: str, b: str) -> bool:
        return {a, b} in ({"A", "G"}, {"C", "T"})

    by_q = {}
    for qcut in (20, 30, 35):
        qres = {}
        for lbl, ll in set_loci.items():
            tot_dp = comp_alt = other_alt = 0
            ti_dp = ti_alt = tv_dp = tv_alt = 0
            n_loci = n_ge1 = n_ge2 = n_both = 0
            ge2_details = []
            for p, st, tb, rb, idx, m in ll:
                if p not in parsed:
                    continue
                _, obs_list = parsed[p]
                fw: Counter = Counter()
                rv: Counter = Counter()
                for base, is_f, q in obs_list:
                    if q >= qcut:
                        if is_f:
                            fw[base] += 1
                        else:
                            rv[base] += 1
                dp = sum(fw.values()) + sum(rv.values())
                if dp < 50:
                    continue
                cf = fw.get(tb, 0)
                cr = rv.get(tb, 0)
                c = cf + cr
                co = sum(v for b, v in (fw + rv).items() if b != rb and b != tb)
                tot_dp += dp
                comp_alt += c
                other_alt += co
                n_loci += 1
                if c >= 1:
                    n_ge1 += 1
                if c >= 2:
                    n_ge2 += 1
                    if cf >= 1 and cr >= 1:
                        n_both += 1
                    if lbl == "TARGET_OWNER_ALL":
                        ge2_details.append({
                            "pos0": p, "ref": rb, "alt_completing": tb,
                            "alt_fwd": cf, "alt_rev": cr, "depth": dp,
                            "freq_per_10k": round(1e4 * c / dp, 3),
                            "is_transition": is_ti(rb, tb), "motif_1mm": m,
                        })
                if is_ti(rb, tb):
                    ti_dp += dp
                    ti_alt += c
                else:
                    tv_dp += dp
                    tv_alt += c
            rc_10k = 1e4 * comp_alt / max(1, tot_dp)
            ro_10k = 1e4 * (other_alt / 2.0) / max(1, tot_dp)
            lo, hi = garwood_poisson_ci(comp_alt)
            qres[lbl] = {
                "n_loci": n_loci,
                "mean_depth": round(tot_dp / max(1, n_loci), 2),
                "total_bases": tot_dp,
                "comp_alt_reads": comp_alt,
                "comp_alt_per_10k": round(rc_10k, 4),
                "comp_alt_per_10k_ci95": [round(1e4 * lo / max(1, tot_dp), 4), round(1e4 * hi / max(1, tot_dp), 4)],
                "other_alt_per_base_per_10k": round(ro_10k, 4),
                "ratio_comp_vs_other": round(rc_10k / ro_10k, 4) if ro_10k > 0 else None,
                "ti_alt": ti_alt, "ti_bases": ti_dp, "ti_per_10k": round(1e4 * ti_alt / max(1, ti_dp), 4),
                "tv_alt": tv_alt, "tv_bases": tv_dp, "tv_per_10k": round(1e4 * tv_alt / max(1, tv_dp), 4),
                "loci_ge1": n_ge1, "loci_ge2": n_ge2, "loci_ge2_both_strands": n_both,
                "target_ge2_details": ge2_details,
            }
        r0 = qres["RAND0_GC34_n50"]
        rv_ = qres["REVERSED_OWNER_ALL"]
        for tk in ("TARGET_OWNER_ALL", "TARGET_ARRAY_R1_R4"):
            t = qres[tk]
            exp_r0 = t["total_bases"] * (r0["comp_alt_reads"] / max(1, r0["total_bases"]))
            exp_rev = t["total_bases"] * (rv_["comp_alt_reads"] / max(1, rv_["total_bases"]))
            exp_titv = (
                t["ti_bases"] * (r0["ti_alt"] / max(1, r0["ti_bases"]))
                + t["tv_bases"] * (r0["tv_alt"] / max(1, r0["tv_bases"]))
            )
            t["exp_from_rand0_raw"] = round(exp_r0, 3)
            t["ratio_vs_rand0_raw"] = round(t["comp_alt_reads"] / exp_r0, 4) if exp_r0 > 0 else None
            t["exp_from_rand0_titv"] = round(exp_titv, 3)
            t["ratio_vs_rand0_titv"] = round(t["comp_alt_reads"] / exp_titv, 4) if exp_titv > 0 else None
            t["exp_from_reversed"] = round(exp_rev, 3)
            t["ratio_vs_reversed"] = round(t["comp_alt_reads"] / exp_rev, 4) if exp_rev > 0 else None
            t["poisson_p_le_rand0_titv"] = round(poisson_p_le(t["comp_alt_reads"], exp_titv), 5)
            t["poisson_p_ge_rand0_titv"] = round(poisson_p_ge(t["comp_alt_reads"], exp_titv), 5)
        by_q[f"Q>={qcut}"] = qres

    extra_info = None
    if extra_check_pos0 is not None and extra_check_pos0 in parsed:
        rb, obs = parsed[extra_check_pos0]
        cnt = Counter(b for b, _, q in obs if q >= 20)
        extra_info = {"pos0": extra_check_pos0, "ref": rb, "Q20_depth": sum(cnt.values()), "Q20_counts": dict(cnt)}

    return {
        "srr": SRA_RUNS[phage][0],
        "platform": platform,
        "mask_intervals": mask_intervals,
        "flagstat_head": fs[:6],
        "stratified": by_q,
        "extra_purged_ortholog_check": extra_info,
    }


def sanitize_json(obj):
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(x) for x in obj]
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, float):
        return None if (math.isnan(obj) or math.isinf(obj)) else obj
    if isinstance(obj, np.bool_):
        return bool(obj)
    return obj


def main() -> None:
    t0 = time.time()
    q_faa = ensure_inputs()
    gd_meta = json.loads((GD_DIR / "cluster_gd_meta.json").read_text())

    # 1. Load & annotate Cluster GD + distant relatives + unrelated phages + hosts
    gd_recs = {}
    gd_full, gd_dedup, gd_trep_len = {}, {}, {}
    gd_mask_info, gd_masked_dedup, gd_masked_full = {}, {}, {}
    for nm in CLUSTER_GD_PHAGES + DISTANT_RELATIVES:
        gb = GD_DIR / f"{nm}.gb"
        fa = GD_DIR / f"{nm}.fasta"
        rec = SeqIO.read(str(gb), "genbank") if gb.exists() else SeqIO.read(str(fa), "fasta")
        gd_recs[nm] = rec
        fs = str(rec.seq).upper()
        ds, tl = deduplicate_trep(fs)
        gd_full[nm], gd_dedup[nm], gd_trep_len[nm] = fs, ds, tl
        mi_d = locate_fridge_and_mask_all(nm, ds, q_faa, buffer_bp=60)
        mi_f = locate_fridge_and_mask_all(nm, fs, q_faa, buffer_bp=60)
        gd_mask_info[nm] = mi_d
        gd_masked_dedup[nm] = mi_d["masked_seq"]
        gd_masked_full[nm] = mi_f["masked_seq"]
        gd_mask_info[f"{nm}_full"] = mi_f

    # Assert exact GD1 repeat inventory: 7 + 6 + 5 = 18 repeats!
    owner_sites_map = {
        nm: [r["predicted_site_8bp"] for r in gd_mask_info[nm]["repeats"]]
        for nm in GD1_FRIDGE_PLUS
    }
    assert len(owner_sites_map["PauloDiaboli"]) == 7
    assert len(owner_sites_map["A3Wally"]) == 6
    assert len(owner_sites_map["Dodo"]) == 5
    assert set(s for v in owner_sites_map.values() for s in v) == set(ALL9_LIST)

    unrel_manifest = json.loads((UNREL_DIR / "manifest.json").read_text())
    unrel_seqs, unrel_titles = {}, {}
    for acc, _, title in unrel_manifest:
        s = str(SeqIO.read(str(UNREL_DIR / f"{acc}.fasta"), "fasta").seq).upper()
        sd, _ = deduplicate_trep(s)
        unrel_seqs[acc] = sd
        unrel_titles[acc] = title

    with tempfile.TemporaryDirectory() as td:
        uf = Path(td) / "unrel.fa"
        uf.write_text("".join(f">{a}\n{s}\n" for a, s in unrel_seqs.items()))
        r = subprocess.run(
            ["tblastn", "-query", str(q_faa), "-subject", str(uf), "-evalue", "1.0", "-outfmt", "6 sseqid pident length evalue"],
            capture_output=True, text=True, check=True,
        )
        unrel_fridge_hits = [ln for ln in r.stdout.strip().splitlines() if ln]

    hosts = {hn: str(SeqIO.read(str(HOST_DIR / fn), "fasta").seq).upper() for hn, _, fn in HOST_SPECS}
    host_accs = {hn: ha for hn, ha, _ in HOST_SPECS}

    # 2. Markov-5 evaluation across ALL genomes for ALL9, ARRAY4, DISP5 (exact RC symmetry check!)
    tsv_rows = []
    genome_results = {}
    max_sym_disc = 0.0
    max_raw_asym = 0.0

    def eval_genome(label: str, group: str, acc: str, seq_m: str, owner_list: Optional[List[str]] = None) -> Dict:
        nonlocal max_sym_disc, max_raw_asym
        n_valid = int((BASE_TO_INT[np.frombuffer(seq_m.encode("ascii"), dtype=np.uint8)] >= 0).sum())
        gc_pct = 100.0 * (seq_m.count("G") + seq_m.count("C")) / max(1, n_valid)
        m5 = FastMarkov(seq_m, 5)
        per_site = {}
        for sid, s in ALL9_SITES_8.items():
            o = count_both_strands_exact(seq_m, s)
            e, asym = m5.expected_both(s)
            e_rc, _ = m5.expected_both(rc(s))
            disc = abs(e - e_rc)
            max_sym_disc = max(max_sym_disc, disc)
            max_raw_asym = max(max_raw_asym, asym)
            assert disc == 0.0, f"RC symmetry violation {disc} on {label} {s}"
            sr = s[::-1]
            sc = comp_only(s)
            o_r = count_both_strands_exact(seq_m, sr)
            e_r, _ = m5.expected_both(sr)
            o_c = count_both_strands_exact(seq_m, sc)
            e_c, _ = m5.expected_both(sc)
            is_own = (owner_list is not None and s in owner_list)
            lo, hi = garwood_poisson_ci(o)
            per_site[sid] = {
                "site": s, "is_owner_repeat": is_own,
                "is_array": (s in ARRAY_LIST),
                "gc_pct": round(100.0 * (s.count("G") + s.count("C")) / 8.0, 2),
                "obs": o, "exp_m5": round(e, 4),
                "oe_m5": round(o / e, 4) if e > 0 else None,
                "oe_ci95": [round(lo / e, 4), round(hi / e, 4)] if e > 0 else None,
                "poisson_p_le": round(poisson_p_le(o, e), 6),
                "rev_obs": o_r, "rev_exp_m5": round(e_r, 4),
                "comp_obs": o_c, "comp_exp_m5": round(e_c, 4),
            }
            tsv_rows.append({
                "genome": label, "group": group, "accession": acc,
                "length_analyzed": len(seq_m), "valid_bp": n_valid, "gc_pct": round(gc_pct, 2),
                "site_id": sid, "site_seq": s,
                "site_class": "ARRAY" if s in ARRAY_LIST else "DISPERSED",
                "is_owner_repeat": int(is_own),
                "obs": o, "exp_m5": round(e, 4),
                "oe_m5": round(o / e, 4) if e > 0 else "",
                "oe_ci95_lo": round(lo / e, 4) if e > 0 else "",
                "oe_ci95_hi": round(hi / e, 4) if e > 0 else "",
                "poisson_p_le": round(poisson_p_le(o, e), 6),
                "rev_obs": o_r, "rev_exp_m5": round(e_r, 4),
                "comp_obs": o_c, "comp_exp_m5": round(e_c, 4),
            })

        def agg(site_ids: List[str], tag: str):
            o = sum(per_site[k]["obs"] for k in site_ids)
            e = sum(per_site[k]["exp_m5"] for k in site_ids)
            ro = sum(per_site[k]["rev_obs"] for k in site_ids)
            re_ = sum(per_site[k]["rev_exp_m5"] for k in site_ids)
            co = sum(per_site[k]["comp_obs"] for k in site_ids)
            ce = sum(per_site[k]["comp_exp_m5"] for k in site_ids)
            lo, hi = garwood_poisson_ci(o)
            rlo, rhi = garwood_poisson_ci(ro)
            clo, chi = garwood_poisson_ci(co)
            tsv_rows.append({
                "genome": label, "group": group, "accession": acc,
                "length_analyzed": len(seq_m), "valid_bp": n_valid, "gc_pct": round(gc_pct, 2),
                "site_id": tag, "site_seq": f"{len(site_ids)}_sites",
                "site_class": tag, "is_owner_repeat": -1,
                "obs": o, "exp_m5": round(e, 4),
                "oe_m5": round(o / e, 4) if e > 0 else "",
                "oe_ci95_lo": round(lo / e, 4) if e > 0 else "",
                "oe_ci95_hi": round(hi / e, 4) if e > 0 else "",
                "poisson_p_le": round(poisson_p_le(o, e), 8),
                "rev_obs": ro, "rev_exp_m5": round(re_, 4),
                "comp_obs": co, "comp_exp_m5": round(ce, 4),
            })
            return {
                "obs": o, "exp_m5": round(e, 4),
                "oe_m5": round(o / e, 4) if e > 0 else None,
                "oe_ci95": [round(lo / e, 4), round(hi / e, 4)] if e > 0 else None,
                "poisson_p_le": round(poisson_p_le(o, e), 10),
                "poisson_p_ge": round(poisson_p_ge(o, e), 6),
                "rev_obs": ro, "rev_exp_m5": round(re_, 4),
                "rev_oe_m5": round(ro / re_, 4) if re_ > 0 else None,
                "rev_oe_ci95": [round(rlo / re_, 4), round(rhi / re_, 4)] if re_ > 0 else None,
                "comp_obs": co, "comp_exp_m5": round(ce, 4),
                "comp_oe_m5": round(co / ce, 4) if ce > 0 else None,
                "comp_oe_ci95": [round(clo / ce, 4), round(chi / ce, 4)] if ce > 0 else None,
            }

        sub = {
            "ARRAY_R1_R4": agg(list(ARRAY_SITES_8.keys()), "TOTAL_ARRAY4"),
            "DISP_5": agg(list(DISPERSED_SITES_8.keys()), "TOTAL_DISP5"),
            "ALL_9": agg(list(ALL9_SITES_8.keys()), "TOTAL_ALL9"),
        }
        if owner_list is not None:
            own_ids = [k for k, v in ALL9_SITES_8.items() if v in owner_list]
            non_own_ids = [k for k, v in ALL9_SITES_8.items() if v not in owner_list]
            sub["OWNER_ALL"] = agg(own_ids, "TOTAL_OWNER")
            sub["NON_OWNER_DISP"] = agg(non_own_ids, "TOTAL_NON_OWNER_DISP")
        return {
            "group": group, "accession": acc, "length_analyzed": len(seq_m),
            "valid_bp": n_valid, "gc_pct": round(gc_pct, 2),
            "subtotals": sub, "per_site": per_site,
        }

    for nm in GD1_FRIDGE_PLUS:
        genome_results[nm] = eval_genome(nm, "GD1_FRIDGE_plus_dedup", gd_recs[nm].id, gd_masked_dedup[nm], owner_sites_map[nm])
        genome_results[f"{nm}_full"] = eval_genome(f"{nm}_full", "GD1_FRIDGE_plus_full", gd_recs[nm].id, gd_masked_full[nm], owner_sites_map[nm])
    for nm in GD2_SISTERS:
        genome_results[nm] = eval_genome(nm, "GD2_FRIDGE_minus_sister", gd_meta[nm]["genbank_accession"] or "PhagesDB_unsubmitted", gd_masked_dedup[nm])
    for nm in GD_OUTGROUPS:
        genome_results[nm] = eval_genome(nm, "GD3_GD4_FRIDGE_minus_sister", gd_recs[nm].id, gd_masked_dedup[nm])
    for nm in DISTANT_RELATIVES:
        genome_results[nm] = eval_genome(nm, "Distant_relative_FRIDGE_minus", gd_recs[nm].id, gd_masked_dedup[nm])
    for acc, s in unrel_seqs.items():
        genome_results[acc] = eval_genome(acc, "Unrelated_Microbacterium_phage", acc, s)
    for hn, hs in hosts.items():
        genome_results[hn] = eval_genome(hn, "Microbacterium_host", host_accs[hn], hs)

    def pool(keys: List[str], subkey: str) -> Dict:
        o = sum(genome_results[k]["subtotals"][subkey]["obs"] for k in keys)
        e = sum(genome_results[k]["subtotals"][subkey]["exp_m5"] for k in keys)
        ro = sum(genome_results[k]["subtotals"][subkey]["rev_obs"] for k in keys)
        re_ = sum(genome_results[k]["subtotals"][subkey]["rev_exp_m5"] for k in keys)
        co = sum(genome_results[k]["subtotals"][subkey]["comp_obs"] for k in keys)
        ce = sum(genome_results[k]["subtotals"][subkey]["comp_exp_m5"] for k in keys)
        lo, hi = garwood_poisson_ci(o)
        rlo, rhi = garwood_poisson_ci(ro)
        clo, chi = garwood_poisson_ci(co)
        return {
            "n_genomes": len(keys), "obs": o, "exp_m5": round(e, 4),
            "oe_m5": round(o / e, 4) if e > 0 else None,
            "oe_ci95": [round(lo / e, 4), round(hi / e, 4)] if e > 0 else None,
            "poisson_p_le": float(f"{poisson_p_le(o, e):.4e}"),
            "poisson_p_ge": round(poisson_p_ge(o, e), 6),
            "rev_obs": ro, "rev_exp_m5": round(re_, 4),
            "rev_oe_m5": round(ro / re_, 4) if re_ > 0 else None,
            "rev_oe_ci95": [round(rlo / re_, 4), round(rhi / re_, 4)] if re_ > 0 else None,
            "comp_obs": co, "comp_exp_m5": round(ce, 4),
            "comp_oe_m5": round(co / ce, 4) if ce > 0 else None,
            "comp_oe_ci95": [round(clo / ce, 4), round(chi / ce, 4)] if ce > 0 else None,
        }

    # Exact DISPERSED-5 owner vs non-owner GD1 sibling pool!
    disp_own_o = disp_own_e = disp_sib_o = disp_sib_e = 0.0
    disp_own_ro = disp_own_re = disp_sib_ro = disp_sib_re = 0.0
    for sid, st in DISPERSED_SITES_8.items():
        for nm in GD1_FRIDGE_PLUS:
            ps = genome_results[nm]["per_site"][sid]
            if ps["is_owner_repeat"]:
                disp_own_o += ps["obs"]; disp_own_e += ps["exp_m5"]
                disp_own_ro += ps["rev_obs"]; disp_own_re += ps["rev_exp_m5"]
            else:
                disp_sib_o += ps["obs"]; disp_sib_e += ps["exp_m5"]
                disp_sib_ro += ps["rev_obs"]; disp_sib_re += ps["rev_exp_m5"]
    do_lo, do_hi = garwood_poisson_ci(int(disp_own_o))
    ds_lo, ds_hi = garwood_poisson_ci(int(disp_sib_o))

    group_summaries = {
        "GD1_ALL18_OWNER_REPEATS_dedup": pool(GD1_FRIDGE_PLUS, "OWNER_ALL"),
        "GD1_ALL18_OWNER_REPEATS_full": pool([f"{x}_full" for x in GD1_FRIDGE_PLUS], "OWNER_ALL"),
        "GD1_ARRAY4_dedup": pool(GD1_FRIDGE_PLUS, "ARRAY_R1_R4"),
        "GD1_DISP5_OWNER": {
            "obs": int(disp_own_o), "exp_m5": round(disp_own_e, 4),
            "oe_m5": round(disp_own_o / disp_own_e, 4),
            "oe_ci95": [round(do_lo / disp_own_e, 4), round(do_hi / disp_own_e, 4)],
            "poisson_p_le": float(f"{poisson_p_le(int(disp_own_o), disp_own_e):.4e}"),
            "rev_obs": int(disp_own_ro), "rev_exp_m5": round(disp_own_re, 4),
            "rev_oe_m5": round(disp_own_ro / disp_own_re, 4),
        },
        "GD1_DISP5_NON_OWNER_SIBLINGS_98ANI": {
            "obs": int(disp_sib_o), "exp_m5": round(disp_sib_e, 4),
            "oe_m5": round(disp_sib_o / disp_sib_e, 4),
            "oe_ci95": [round(ds_lo / disp_sib_e, 4), round(ds_hi / disp_sib_e, 4)],
            "poisson_p_le": float(f"{poisson_p_le(int(disp_sib_o), disp_sib_e):.4e}"),
            "rev_obs": int(disp_sib_ro), "rev_exp_m5": round(disp_sib_re, 4),
            "rev_oe_m5": round(disp_sib_ro / disp_sib_re, 4),
        },
        "GD2_FRIDGE_minus_ARRAY4": pool(GD2_SISTERS, "ARRAY_R1_R4"),
        "GD2_FRIDGE_minus_DISP5": pool(GD2_SISTERS, "DISP_5"),
        "GD2_FRIDGE_minus_ALL9": pool(GD2_SISTERS, "ALL_9"),
        "GD3_GD4_FRIDGE_minus_ALL9": pool(GD_OUTGROUPS, "ALL_9"),
        "All_GD2_GD4_FRIDGE_minus_ALL9": pool(GD2_SISTERS + GD_OUTGROUPS, "ALL_9"),
        "All_GD2_GD4_FRIDGE_minus_ARRAY4": pool(GD2_SISTERS + GD_OUTGROUPS, "ARRAY_R1_R4"),
        "Distant_relatives_ALL9": pool(DISTANT_RELATIVES, "ALL_9"),
        "Unrelated_25_Microb_phages_ALL9": pool(list(unrel_seqs.keys()), "ALL_9"),
        "Hosts_4_Microb_ARRAY4": pool(list(hosts.keys()), "ARRAY_R1_R4"),
        "Hosts_4_Microb_DISP5": pool(list(hosts.keys()), "DISP_5"),
        "Hosts_4_Microb_ALL9": pool(list(hosts.keys()), "ALL_9"),
    }

    # 3. Markov orders 0..5 (PD 7 owner repeats, GD2 ALL9, M. foliorum ARRAY4 & ALL9)
    pd_m = gd_masked_dedup["PauloDiaboli"]
    pd_own = owner_sites_map["PauloDiaboli"]
    markov_orders_pd = {}
    markov_orders_gd2 = {}
    markov_orders_mfol = {}
    hf_seq = hosts["M_foliorum_NRRL_B24224"]
    for ord_ in range(6):
        mpd = FastMarkov(pd_m, ord_)
        o = sum(count_both_strands_exact(pd_m, s) for s in pd_own)
        e = sum(mpd.expected_both(s)[0] for s in pd_own)
        ro = sum(count_both_strands_exact(pd_m, s[::-1]) for s in pd_own)
        re_ = sum(mpd.expected_both(s[::-1])[0] for s in pd_own)
        co = sum(count_both_strands_exact(pd_m, comp_only(s)) for s in pd_own)
        ce = sum(mpd.expected_both(comp_only(s))[0] for s in pd_own)
        markov_orders_pd[f"order_{ord_}"] = {
            "target_obs": o, "target_exp": round(e, 4), "target_oe": round(o / e, 4),
            "target_poisson_p_le": float(f"{poisson_p_le(o, e):.4e}"),
            "rev_obs": ro, "rev_exp": round(re_, 4), "rev_oe": round(ro / re_, 4),
            "comp_obs": co, "comp_exp": round(ce, 4), "comp_oe": round(co / ce, 4),
        }
        g2_o = sum(count_both_strands_exact(gd_masked_dedup[nm], s) for nm in GD2_SISTERS for s in ALL9_LIST)
        g2_e = sum(FastMarkov(gd_masked_dedup[nm], ord_).expected_both(s)[0] for nm in GD2_SISTERS for s in ALL9_LIST)
        markov_orders_gd2[f"order_{ord_}"] = {"target_obs": g2_o, "target_exp": round(g2_e, 4), "target_oe": round(g2_o / g2_e, 4)}
        hm = FastMarkov(hf_seq, ord_)
        h4_o = sum(count_both_strands_exact(hf_seq, s) for s in ARRAY_LIST)
        h4_e = sum(hm.expected_both(s)[0] for s in ARRAY_LIST)
        h9_o = sum(count_both_strands_exact(hf_seq, s) for s in ALL9_LIST)
        h9_e = sum(hm.expected_both(s)[0] for s in ALL9_LIST)
        markov_orders_mfol[f"order_{ord_}"] = {
            "array4_obs": h4_o, "array4_exp": round(h4_e, 4), "array4_oe": round(h4_o / h4_e, 4),
            "array4_p_ge": round(poisson_p_ge(h4_o, h4_e), 6),
            "all9_obs": h9_o, "all9_exp": round(h9_e, 4), "all9_oe": round(h9_o / h9_e, 4),
            "all9_p_ge": round(poisson_p_ge(h9_o, h9_e), 6),
        }

    # 4. Position-resolved 1-mismatch controls (pos 1..8) on PD (7 owner) & GD1 (all 18 owner)!
    gd1_m5 = {nm: FastMarkov(gd_masked_dedup[nm], 5) for nm in GD1_FRIDGE_PLUS}
    mm1_pd7 = {}
    mm1_gd1_18 = {}
    for pos in range(8):
        po = pe = go = ge = 0.0
        for nm in GD1_FRIDGE_PLUS:
            seq_m = gd_masked_dedup[nm]
            m5 = gd1_m5[nm]
            for s in owner_sites_map[nm]:
                for b in "ACGT":
                    if b == s[pos]:
                        continue
                    msite = s[:pos] + b + s[pos + 1 :]
                    cnt = count_both_strands_exact(seq_m, msite)
                    ex = m5.expected_both(msite)[0]
                    go += cnt; ge += ex
                    if nm == "PauloDiaboli":
                        po += cnt; pe += ex
        plo, phi = garwood_poisson_ci(int(po))
        glo, ghi = garwood_poisson_ci(int(go))
        mm1_pd7[f"pos_{pos+1}"] = {"obs": int(po), "exp_m5": round(pe, 3), "oe_m5": round(po / pe, 4), "oe_ci95": [round(plo / pe, 4), round(phi / pe, 4)]}
        mm1_gd1_18[f"pos_{pos+1}"] = {"obs": int(go), "exp_m5": round(ge, 3), "oe_m5": round(go / ge, 4), "oe_ci95": [round(glo / ge, 4), round(ghi / ge, 4)]}

    # Length sensitivity (6/7/8/9-bp) on PD 7 owner repeats!
    pd_m5 = gd1_m5["PauloDiaboli"]
    klen_tests = {}
    for tag, fn in [
        ("6mer_1_6", lambda s: [s[:6]]),
        ("6mer_2_7", lambda s: [s[1:7]]),
        ("6mer_3_8", lambda s: [s[2:]]),
        ("7mer_1_7", lambda s: [s[:7]]),
        ("7mer_2_8", lambda s: [s[1:]]),
        ("8mer_1_8", lambda s: [s]),
        ("9mer_L_8", lambda s: [b + s for b in "ACGT"]),
        ("9mer_8_R", lambda s: [s + b for b in "ACGT"]),
    ]:
        o = sum(count_both_strands_exact(pd_m, x) for s in pd_own for x in fn(s))
        e = sum(pd_m5.expected_both(x)[0] for s in pd_own for x in fn(s))
        lo, hi = garwood_poisson_ci(o)
        klen_tests[tag] = {"obs": o, "exp_m5": round(e, 3), "oe_m5": round(o / e, 4), "oe_ci95": [round(lo / e, 4), round(hi / e, 4)]}

    # Dinucleotide-shuffled controls (200 replicates across PD 7 owner repeats)
    rng_sh = random.Random(20261225)
    sh_oes, sh_obs = [], []
    for _ in range(200):
        so = se = 0.0
        for s in pd_own:
            sh = dinuc_shuffle(s, rng_sh)
            so += count_both_strands_exact(pd_m, sh)
            se += pd_m5.expected_both(sh)[0]
        sh_obs.append(so)
        sh_oes.append(so / se if se > 0 else 0.0)
    shuf_summary = {
        "n_replicates": 200, "sites": "PD_7_owner_repeats",
        "mean_obs": round(float(np.mean(sh_obs)), 3),
        "mean_oe": round(float(np.mean(sh_oes)), 4),
        "median_oe": round(float(np.median(sh_oes)), 4),
        "iqr_oe": [round(float(np.percentile(sh_oes, 25)), 4), round(float(np.percentile(sh_oes, 75)), 4)],
        "frac_zero": round(float(np.mean(np.array(sh_obs) == 0)), 4),
    }

    # Site composition & REBASE Type II restriction motif check (all 9 sites!)
    site_composition = {}
    for k, s in ALL9_SITES_8.items():
        sq = Seq(s)
        rh = sorted({f"{e}({e.site})" for e in Restriction.AllEnzymes if len(e.site) >= 4 and (e.search(sq) or e.search(sq.reverse_complement()))})
        site_composition[k] = {
            "site": s, "rc": rc(s), "reversed": s[::-1], "complement_only": comp_only(s),
            "gc_pct": round(100.0 * (s.count("G") + s.count("C")) / 8.0, 2),
            "is_palindrome": is_palindrome(s),
            "cpg": s.count("CG"), "gpc": s.count("GC"), "tpa": s.count("TA"), "apt": s.count("AT"),
            "rebase_hits_len_ge4": rh,
            "rebase_hits_len_ge6": [h for h in rh if len(h.split("(")[1].rstrip(")")) >= 6],
        }

    # 5. Vectorized canonical 8-mer space & 2,000 GC-matched random 0-count nulls!
    c8_map = {nm: canon8_counts_from_fwd(count_all_kmers_fast(gd_masked_dedup[nm], 8)) for nm in CLUSTER_GD_PHAGES + DISTANT_RELATIVES}
    c8_pd = c8_map["PauloDiaboli"]
    pd_abs_mask = c8_pd == 0
    pd_abs_gc34_mask = pd_abs_mask & ((CANON8_GC == 3) | (CANON8_GC == 4))
    arr_c_idx = np.array([CANON8_POS[canon(s)] for s in ARRAY_LIST], dtype=np.int32)
    pd7_c_idx = np.array([CANON8_POS[canon(s)] for s in pd_own], dtype=np.int32)
    all9_c_idx = np.array([CANON8_POS[canon(s)] for s in ALL9_LIST], dtype=np.int32)
    assert np.all(c8_pd[pd7_c_idx] == 0)

    pd_absence_by_gc = {
        f"gc_{gc}_of_8": {
            "total": int((CANON8_GC == gc).sum()),
            "absent": int(((CANON8_GC == gc) & pd_abs_mask).sum()),
            "absent_pct": round(100.0 * float(((CANON8_GC == gc) & pd_abs_mask).sum()) / int((CANON8_GC == gc).sum()), 2),
        }
        for gc in range(9)
    }

    # Match GC counts of PD's 7 owner repeats!
    pd_own_gcs = Counter(s.count("G") + s.count("C") for s in pd_own)
    abs_by_gc = {gc: np.where(pd_abs_mask & (CANON8_GC == gc))[0].tolist() for gc in pd_own_gcs}
    rng_null = random.Random(2026)
    null_pd7 = np.array(
        [sum((rng_null.sample(abs_by_gc[gc], cnt) for gc, cnt in sorted(pd_own_gcs.items())), []) for _ in range(2000)],
        dtype=np.int32,
    )
    abs_gc3 = np.where(pd_abs_mask & (CANON8_GC == 3))[0].tolist()
    abs_gc4 = np.where(pd_abs_mask & (CANON8_GC == 4))[0].tolist()
    null_arr4 = np.array([rng_null.sample(abs_gc3, 2) + rng_null.sample(abs_gc4, 2) for _ in range(2000)], dtype=np.int32)

    def eval_null(c8_vec: np.ndarray, tgt_idx: np.ndarray, null_mat: np.ndarray) -> Dict:
        t_tot = int(c8_vec[tgt_idx].sum())
        n_tots = c8_vec[null_mat].sum(axis=1)
        return {
            "target_obs": t_tot,
            "null_mean": round(float(n_tots.mean()), 3),
            "null_median": round(float(np.median(n_tots)), 2),
            "null_iqr": [round(float(np.percentile(n_tots, 25)), 2), round(float(np.percentile(n_tots, 75)), 2)],
            "ratio_to_null_mean": round(t_tot / float(n_tots.mean()), 4) if n_tots.mean() > 0 else None,
            "perm_p_high": round(float((np.sum(n_tots >= t_tot) + 1) / (len(n_tots) + 1)), 5),
            "perm_p_low": round(float((np.sum(n_tots <= t_tot) + 1) / (len(n_tots) + 1)), 5),
        }

    c8_unrel_list = [(a, s, canon8_counts_from_fwd(count_all_kmers_fast(s, 8))) for a, s in unrel_seqs.items()]
    c8_unrel_sum = sum(x[2] for x in c8_unrel_list)
    c8_hosts = {hn: canon8_counts_from_fwd(count_all_kmers_fast(hs, 8)) for hn, hs in hosts.items()}
    c8_hosts_sum = sum(c8_hosts.values())

    null_comparisons_pd7 = {
        nm: eval_null(c8_map[nm], pd7_c_idx, null_pd7) for nm in CLUSTER_GD_PHAGES[1:] + DISTANT_RELATIVES
    }
    null_comparisons_pd7["GD2_pooled"] = eval_null(sum(c8_map[nm] for nm in GD2_SISTERS), pd7_c_idx, null_pd7)
    null_comparisons_pd7["Unrelated_25_pooled"] = eval_null(c8_unrel_sum, pd7_c_idx, null_pd7)
    for hn, cv in c8_hosts.items():
        null_comparisons_pd7[f"Host_{hn}"] = eval_null(cv, pd7_c_idx, null_pd7)
    null_comparisons_pd7["Hosts_4_pooled"] = eval_null(c8_hosts_sum, pd7_c_idx, null_pd7)

    null_comparisons_arr4 = {
        "M_foliorum": eval_null(c8_hosts["M_foliorum_NRRL_B24224"], arr_c_idx, null_arr4),
        "Hosts_4_pooled": eval_null(c8_hosts_sum, arr_c_idx, null_arr4),
        "GD2_pooled": eval_null(sum(c8_map[nm] for nm in GD2_SISTERS), arr_c_idx, null_arr4),
        "Unrelated_25_pooled": eval_null(c8_unrel_sum, arr_c_idx, null_arr4),
    }

    # 6. Real-pair & synthetic ANI null curves for random 0-count 8-mers!
    real_pairs = [
        ("PauloDiaboli", "A3Wally", "FRIDGE+ vs FRIDGE+ (GD1)"),
        ("PauloDiaboli", "Dodo", "FRIDGE+ vs FRIDGE+ (GD1)"),
        ("A3Wally", "Dodo", "FRIDGE+ vs FRIDGE+ (GD1)"),
        ("Big4", "Zooman", "FRIDGE- vs FRIDGE- (GD2)"),
        ("Big4", "Erasmago", "FRIDGE- vs FRIDGE- (GD2)"),
        ("Zooman", "Erasmago", "FRIDGE- vs FRIDGE- (GD2)"),
        ("PauloDiaboli", "Big4", "FRIDGE+ (GD1) vs FRIDGE- (GD2)"),
        ("PauloDiaboli", "Erasmago", "FRIDGE+ (GD1) vs FRIDGE- (GD2)"),
        ("PauloDiaboli", "Zooman", "FRIDGE+ (GD1) vs FRIDGE- (GD2)"),
        ("PauloDiaboli", "Cece", "FRIDGE+ (GD1) vs FRIDGE- (GD3)"),
        ("PauloDiaboli", "Pumpernickel", "FRIDGE+ (GD1) vs FRIDGE- (GD4)"),
        ("Big4", "Cece", "FRIDGE- (GD2) vs FRIDGE- (GD3)"),
        ("Big4", "Pumpernickel", "FRIDGE- (GD2) vs FRIDGE- (GD4)"),
    ]
    exp_m5_cache = {nm: FastMarkov(gd_masked_dedup[nm], 5).expected_all_canon8() for nm in CLUSTER_GD_PHAGES}
    pd_maps = {}
    real_pair_results = []
    purging_tsv_rows = []
    for a, b, ptype in real_pairs:
        aln = blastn_pairwise_stats(gd_masked_dedup[a], gd_masked_dedup[b], a, b)
        if a == "PauloDiaboli":
            pd_maps[b] = aln["mapped_a"]
        ca, cb, eb = c8_map[a], c8_map[b], exp_m5_cache[b]
        abs_all = ca == 0
        abs_34 = abs_all & ((CANON8_GC == 3) | (CANON8_GC == 4))
        sb_aln = extract_subseq_masked(gd_masked_dedup[b], aln["aln_mask_b"], True)
        sb_unaln = extract_subseq_masked(gd_masked_dedup[b], aln["aln_mask_b"], False)
        cb_aln = canon8_counts_from_fwd(count_all_kmers_fast(sb_aln, 8))
        cb_unaln = canon8_counts_from_fwd(count_all_kmers_fast(sb_unaln, 8))
        eb_aln = FastMarkov(sb_aln, 5).expected_all_canon8() if valid_window_count(sb_aln, 8) > 1000 else np.zeros_like(eb)
        eb_unaln = FastMarkov(sb_unaln, 5).expected_all_canon8() if valid_window_count(sb_unaln, 8) > 1000 else np.zeros_like(eb)
        cov_f = aln["cov_b_pct"] / 100.0
        ani_f = aln["weighted_ani_pct"] / 100.0
        pred_ibd = 1.0 - cov_f * (ani_f ** 8)
        ent = {
            "genome_a": a, "genome_b": b, "pair_type": ptype,
            "cov_a_pct": round(aln["cov_a_pct"], 2), "cov_b_pct": round(aln["cov_b_pct"], 2),
            "weighted_ani_pct": round(aln["weighted_ani_pct"], 2), "n_hsps": aln["n_hsps"],
            "theory_ibd_oe_1_minus_cov_ani8": round(pred_ibd, 4),
            "abs_all_oe_whole": round(float(cb[abs_all].sum() / eb[abs_all].sum()), 4),
            "abs_gc34_oe_whole": round(float(cb[abs_34].sum() / eb[abs_34].sum()), 4),
            "abs_gc34_oe_aligned": round(float(cb_aln[abs_34].sum() / eb_aln[abs_34].sum()), 4) if eb_aln[abs_34].sum() > 0 else None,
            "abs_gc34_oe_unaligned": round(float(cb_unaln[abs_34].sum() / eb_unaln[abs_34].sum()), 4) if eb_unaln[abs_34].sum() > 0 else None,
            "all9_obs_whole": int(cb[all9_c_idx].sum()), "all9_exp_whole": round(float(eb[all9_c_idx].sum()), 3),
            "all9_obs_aligned": int(cb_aln[all9_c_idx].sum()), "all9_exp_aligned": round(float(eb_aln[all9_c_idx].sum()), 3),
            "all9_obs_unaligned": int(cb_unaln[all9_c_idx].sum()), "all9_exp_unaligned": round(float(eb_unaln[all9_c_idx].sum()), 3),
        }
        real_pair_results.append(ent)
        purging_tsv_rows.append({
            "record_type": "real_pair_ani_null", "genome_a": a, "genome_b": b, "pair_type": ptype,
            "cov_a_pct": ent["cov_a_pct"], "cov_b_pct": ent["cov_b_pct"], "weighted_ani_pct": ent["weighted_ani_pct"],
            "theory_ibd_oe": ent["theory_ibd_oe_1_minus_cov_ani8"],
            "abs_all_oe_whole": ent["abs_all_oe_whole"], "abs_gc34_oe_whole": ent["abs_gc34_oe_whole"],
            "abs_gc34_oe_aligned": ent["abs_gc34_oe_aligned"] if ent["abs_gc34_oe_aligned"] is not None else "",
            "abs_gc34_oe_unaligned": ent["abs_gc34_oe_unaligned"] if ent["abs_gc34_oe_unaligned"] is not None else "",
            "sites_obs_whole": ent["all9_obs_whole"], "sites_exp_whole": ent["all9_exp_whole"],
            "detail": f"aln={ent['all9_obs_aligned']}/{ent['all9_exp_aligned']}; unaln={ent['all9_obs_unaligned']}/{ent['all9_exp_unaligned']}",
        })

    # Synthetic ANI ladder (5 reps per ANI, preserving exact base freqs of dedup PD)
    pd_bytes = np.frombuffer(pd_m.encode("ascii"), dtype=np.uint8)
    valid_pd = pd_bytes != ord("N")
    b_ords = np.array([ord(b) for b in "ACGT"], dtype=np.uint8)
    b_probs = np.array([(pd_bytes == o).sum() for o in b_ords], dtype=np.float64)
    b_probs /= b_probs.sum()
    synth_ani_curve = []
    for ani_pct in [99, 98, 97, 95, 92, 90, 85, 80, 75, 70]:
        ani = ani_pct / 100.0
        oa, o34, o7 = [], [], []
        for rep in range(5):
            rng_np = np.random.default_rng(ani_pct * 100 + rep)
            mut = (rng_np.random(len(pd_bytes)) > ani) & valid_pd
            cur_b = pd_bytes[mut]
            rep_b = rng_np.choice(b_ords, size=int(mut.sum()), p=b_probs)
            same = rep_b == cur_b
            while np.any(same):
                rep_b[same] = rng_np.choice(b_ords, size=int(same.sum()), p=b_probs)
                same = rep_b == cur_b
            sim = pd_bytes.copy()
            sim[mut] = rep_b
            sim_s = sim.tobytes().decode("ascii")
            cs = canon8_counts_from_fwd(count_all_kmers_fast(sim_s, 8))
            es = FastMarkov(sim_s, 5).expected_all_canon8()
            oa.append(float(cs[pd_abs_mask].sum() / es[pd_abs_mask].sum()))
            o34.append(float(cs[pd_abs_gc34_mask].sum() / es[pd_abs_gc34_mask].sum()))
            o7.append(float(cs[pd7_c_idx].sum() / es[pd7_c_idx].sum()))
        synth_ani_curve.append({
            "ani_pct": ani_pct,
            "theory_1_minus_ani8": round(1.0 - ani ** 8, 4),
            "abs_all_oe_mean": round(float(np.mean(oa)), 4), "abs_all_oe_sd": round(float(np.std(oa, ddof=1)), 4),
            "abs_gc34_oe_mean": round(float(np.mean(o34)), 4), "abs_gc34_oe_sd": round(float(np.std(o34, ddof=1)), 4),
            "pd7_oe_mean": round(float(np.mean(o7)), 4), "pd7_oe_sd": round(float(np.std(o7, ddof=1)), 4),
        })

    # 7. Exact dispersed-swap ortholog tracing + genome-wide outgroup-polarized GD1-loss vs GD2-gain!
    dispersed_swap_orthologs = inspect_dispersed_swap_orthologs(gd_recs, gd_dedup)
    for ev in dispersed_swap_orthologs:
        st_str = "; ".join(
            f"{nm}:{d['ortho_8mer']}({d['flank_pident']}%)" if d else f"{nm}:NO_ALN"
            for nm, d in ev["cluster_gd_states"].items()
        )
        purging_tsv_rows.append({
            "record_type": "dispersed_swap_ortholog", "genome_a": ev["owner_phage"], "genome_b": ev["anchor_phage"],
            "pair_type": ev["site_id"], "cov_a_pct": "", "cov_b_pct": "", "weighted_ani_pct": "", "theory_ibd_oe": "",
            "abs_all_oe_whole": "", "abs_gc34_oe_whole": "", "abs_gc34_oe_aligned": "", "abs_gc34_oe_unaligned": "",
            "sites_obs_whole": 0, "sites_exp_whole": "", "detail": f"{ev['target_8mer']}@{ev['anchor_phage']}:{ev['anchor_pos0']} | {st_str}",
        })

    pd_rec = gd_recs["PauloDiaboli"]
    cds_lk_pd = build_cds_lookup(pd_rec, len(pd_m))
    syn_ns_baselines = {nm: codon_syn_ns_baseline(pd_rec, pd_m, pd_maps[nm]) for nm in ["A3Wally", "Dodo"] + GD2_SISTERS + GD_OUTGROUPS}
    pd_present_set = {CANON8_KMERS[i] for i in np.where(~pd_abs_mask)[0]}
    pd7_c_set = {canon(s) for s in pd_own}
    gd2_hits_c, gd2_anc_c, gd2_gain_c = Counter(), Counter(), Counter()
    bg_mut_cls, tgt_mut_cls = Counter(), Counter()
    tgt_gd2_events = []
    for i in range(len(pd_m) - 7):
        p8 = pd_m[i : i + 8]
        if "N" in p8:
            continue
        m_gd2 = g8_m = cg_m = None
        for gnm in GD2_SISTERS:
            g8 = pd_maps[gnm][i : i + 8]
            if "-" in g8:
                continue
            cg = canon(g8)
            if (cg.count("G") + cg.count("C")) in (3, 4) and cg not in pd_present_set:
                m_gd2, g8_m, cg_m = gnm, g8, cg
                break
        if m_gd2 is None:
            continue
        gd2_hits_c[cg_m] += 1
        out_alns = [(onm, pd_maps[onm][i : i + 8]) for onm in GD_OUTGROUPS if "-" not in pd_maps[onm][i : i + 8]]
        pol = "UNPOLARIZED"
        if out_alns:
            if any(canon(o8) == cg_m for _, o8 in out_alns):
                pol = "ANCESTRAL_LOSS_IN_GD1"
                gd2_anc_c[cg_m] += 1
            else:
                pol = "GD2_ONLY_OR_UNCERTAIN"
                gd2_gain_c[cg_m] += 1
        diffs = []
        for j in range(8):
            if g8_m[j] != p8[j]:
                cl = classify_sub(pd_m, cds_lk_pd, i + j, g8_m[j])
                diffs.append({"offset": j + 1, "pd_pos0": i + j, "sis_base": g8_m[j], "pd_base": p8[j], **cl})
                (tgt_mut_cls if cg_m in pd7_c_set else bg_mut_cls)[cl["class"]] += 1
        if cg_m in pd7_c_set:
            sid = next(k for k, v in ALL9_SITES_8.items() if canon(v) == cg_m)
            tgt_gd2_events.append({
                "site_id": sid, "pd_pos0": i, "gd2_phage": m_gd2, "gd2_8mer": g8_m,
                "pd_8mer": p8, "outgroup_8mers": dict(out_alns), "polarization": pol, "diffs": diffs,
            })

    bg_gc34_kmers = [CANON8_KMERS[i] for i in np.where(pd_abs_gc34_mask)[0] if CANON8_KMERS[i] not in pd7_c_set]
    n_pd7_gc34 = len([x for x in pd7_c_set if (x.count("G") + x.count("C")) in (3, 4)])
    n_bg = len(bg_gc34_kmers)
    t_hits = sum(gd2_hits_c[x] for x in pd7_c_set if (x.count("G") + x.count("C")) in (3, 4))
    t_anc = sum(gd2_anc_c[x] for x in pd7_c_set if (x.count("G") + x.count("C")) in (3, 4))
    bg_hits = sum(gd2_hits_c[x] for x in bg_gc34_kmers)
    bg_anc = sum(gd2_anc_c[x] for x in bg_gc34_kmers)
    exp_hits = n_pd7_gc34 * bg_hits / n_bg
    exp_anc = n_pd7_gc34 * bg_anc / n_bg
    polarization_summary = {
        "n_pd7_gc34_sites": n_pd7_gc34,
        "n_bg_absent_gc34_8mers": n_bg,
        "target_gd2_aligned_hits": t_hits,
        "bg_expected_gd2_aligned_hits": round(exp_hits, 3),
        "poisson_p_ge_hits": round(poisson_p_ge(t_hits, exp_hits), 5),
        "target_ancestral_loss_in_gd1": t_anc,
        "bg_expected_ancestral_loss_in_gd1": round(exp_anc, 4),
        "poisson_p_ge_ancestral": round(poisson_p_ge(t_anc, exp_anc), 5),
        "target_mutation_classes": dict(tgt_mut_cls),
        "bg_mutation_classes": dict(bg_mut_cls),
        "target_syn_pct": round(100.0 * tgt_mut_cls["SYN"] / max(1, tgt_mut_cls["SYN"] + tgt_mut_cls["NS"]), 2),
        "bg_syn_pct": round(100.0 * bg_mut_cls["SYN"] / max(1, bg_mut_cls["SYN"] + bg_mut_cls["NS"]), 2),
        "syn_ns_genome_baselines": syn_ns_baselines,
        "target_gd2_events": tgt_gd2_events,
    }

    # 8. Follow-up #1 quantitative test
    hf_present = c8_hosts["M_foliorum_NRRL_B24224"] > 0
    rival_pres = sum((cv > 0).astype(np.int32) for _, _, cv in c8_unrel_list)

    def emp_fu1(name: str, cv: np.ndarray, ln: int) -> Dict:
        ap = cv == 0
        ah = ap & hf_present
        return {
            "phage": name, "length_bp": ln,
            "frac_absent_phage": round(float(ap.mean()), 4),
            "frac_absent_phage_present_host": round(float(ah.mean()), 4),
            "frac_abs_host_ge1_of_25_rivals": round(float((ah & (rival_pres >= 1)).mean()), 4),
            "frac_abs_host_ge5_of_25_rivals": round(float((ah & (rival_pres >= 5)).mean()), 4),
            "frac_abs_host_ge10_of_25_rivals": round(float((ah & (rival_pres >= 10)).mean()), 4),
        }

    unrel_fu1 = [emp_fu1(a, cv, len(s)) for a, s, cv in c8_unrel_list]
    unrel_75k = sorted(c8_unrel_list, key=lambda x: abs(len(x[1]) - 75_000))[:3]
    r_pres = {
        sid: {
            "site": s, "is_array": s in ARRAY_LIST,
            "present_in_hosts_of_4": int(sum(1 for cv in c8_hosts.values() if cv[CANON8_POS[canon(s)]] > 0)),
            "m_foliorum_copies": int(c8_hosts["M_foliorum_NRRL_B24224"][CANON8_POS[canon(s)]]),
            "present_in_unrel_of_25": int(rival_pres[CANON8_POS[canon(s)]]),
            "total_unrel_copies": int(c8_unrel_sum[CANON8_POS[canon(s)]]),
        }
        for sid, s in ALL9_SITES_8.items()
    }
    followup1 = {
        "uniform_theory": {
            "p_absent_75kb_uniform": round(math.exp(-2.0 * 75_000 / 65_536), 4),
            "p_absent_177kb_uniform": round(math.exp(-2.0 * len(pd_m) / 65_536), 4),
            "p_present_3p6mb_host_uniform": round(1.0 - math.exp(-2.0 * len(hf_seq) / 65_536), 8),
            "p_abs_75kb_host_ge1_of_5_rivals": round(
                math.exp(-2.0 * 75_000 / 65_536) * (1.0 - math.exp(-2.0 * len(hf_seq) / 65_536)) * (1.0 - math.exp(-2.0 * 75_000 / 65_536) ** 5), 4
            ),
            "p_abs_75kb_host_all_5_rivals": round(
                math.exp(-2.0 * 75_000 / 65_536) * (1.0 - math.exp(-2.0 * len(hf_seq) / 65_536)) * ((1.0 - math.exp(-2.0 * 75_000 / 65_536)) ** 5), 4
            ),
        },
        "m_foliorum_frac_canon8_present": round(float(hf_present.mean()), 4),
        "paulo_diaboli_empirical": emp_fu1("PauloDiaboli_dedup", c8_pd, len(pd_m)),
        "nearest_75kb_unrel_empirical": [emp_fu1(a, cv, len(s)) for a, s, cv in unrel_75k],
        "unrel_25_all": unrel_fu1,
        "all9_host_and_rival_presence": r_pres,
    }

    # 9. Single-pass Illumina WGS minor-allele completion test on A3Wally & Dodo (ALL owner repeats!)
    rng_wgs = random.Random(42)
    sra_results = {}
    for phage, (_, fname, _, platform) in SRA_RUNS.items():
        mi_f = gd_mask_info[f"{phage}_full"]
        full_s = gd_full[phage]
        own_s = owner_sites_map[phage]
        cf = canon8_counts_from_fwd(count_all_kmers_fast(mi_f["masked_seq"], 8))
        cand_km = [CANON8_KMERS[i] for i in np.where((cf == 0) & ((CANON8_GC == 3) | (CANON8_GC == 4)))[0] if CANON8_KMERS[i] not in {canon(x) for x in own_s}]
        rand0_50 = rng_wgs.sample(cand_km, 50)
        extra_pos = full_s.find(rc("ATTGATTA"), 79000) if phage == "A3Wally" else None
        sra_results[phage] = analyze_sra_single_pass(
            phage, full_s, mi_f["mask_intervals"], own_s, SRA_DIR / fname, platform, rand0_50, extra_pos
        )

    # Write TSVs
    dep_tsv = DATA_DIR / "p3_genome_depletion.tsv"
    with open(dep_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(tsv_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(tsv_rows)

    purg_tsv = DATA_DIR / "p3_sister_ortholog_purging.tsv"
    with open(purg_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(purging_tsv_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(purging_tsv_rows)

    out_obj = sanitize_json({
        "conjecture": "Anthropic Claude Conjecture #31 (FRIDGE)",
        "pillar": "Pillar 3 (v2): Full 18-repeat GD1 self-target depletion, FRIDGE- sister paradox, dispersed-swap purging, host R-M confounders, Follow-up #1 & WGS minor alleles",
        "runtime_seconds": round(time.time() - t0, 2),
        "benchmark_scope_note": (
            "Across public NCBI nt/nr and Foldseek bfvd_v3, QIG57856.1 hits only 3 complete phage genomes, "
            "all in PhagesDB Cluster GD1: PauloDiaboli (MN908685.1, 7 repeats = 4 arrayed + 3 dispersed), "
            "A3Wally (MZ150783.1, 6 repeats = 4 arrayed + 2 dispersed), and Dodo (PZ531200.1, 5 repeats = 4 arrayed + 1 dispersed). "
            "Anthropic's 43 complete genomes largely draw from IMG/VR, IMG/M, ENA, and Logan metagenomic sets "
            "whose accessions are not listed on the conjecture page."
        ),
        "unrelated_phages_fridge_tblastn_hits_e1": unrel_fridge_hits,
        "sites_catalog": {"array_4": ARRAY_SITES_8, "dispersed_5": DISPERSED_SITES_8, "owner_sites_by_phage": owner_sites_map},
        "gd1_repeat_inventory": {
            nm: {
                "accession": gd_recs[nm].id, "full_len": len(gd_full[nm]), "dedup_len": len(gd_dedup[nm]),
                "trep_len": gd_trep_len[nm], "gene_coords_0based": [gd_mask_info[nm]["gene_start"], gd_mask_info[nm]["gene_end"]],
                "gene_pident_vs_QIG57856": gd_mask_info[nm]["gene_pident"],
                "n_repeats": gd_mask_info[nm]["n_repeats"],
                "n_array_repeats": gd_mask_info[nm]["n_array_repeats"],
                "n_dispersed_repeats": gd_mask_info[nm]["n_dispersed_repeats"],
                "mask_intervals": gd_mask_info[nm]["mask_intervals"],
                "mask_len_bp": gd_mask_info[nm]["mask_len"],
                "repeats": gd_mask_info[nm]["repeats"],
            }
            for nm in GD1_FRIDGE_PLUS
        },
        "symmetry_verification": {
            "max_symmetrized_rc_discrepancy": max_sym_disc,
            "max_raw_boundary_p_asymmetry": max_raw_asym,
            "exact_zero_pass": (max_sym_disc == 0.0),
        },
        "group_summaries": group_summaries,
        "per_genome_m5": genome_results,
        "markov_orders_0_to_5": {
            "PauloDiaboli_7_owner_repeats": markov_orders_pd,
            "GD2_FRIDGE_minus_ALL9": markov_orders_gd2,
            "Host_M_foliorum": markov_orders_mfol,
        },
        "one_mismatch_controls": {"PauloDiaboli_7_owner": mm1_pd7, "GD1_18_owner_pooled": mm1_gd1_18},
        "length_sensitivity_pd7": klen_tests,
        "dinucleotide_shuffled_pd7": shuf_summary,
        "site_composition_and_rebase": site_composition,
        "pd_absent_canon8_total": {
            "total": len(CANON8_KMERS), "absent": int(pd_abs_mask.sum()),
            "absent_pct": round(100.0 * float(pd_abs_mask.mean()), 2),
        },
        "pd_absent_canon8_by_gc": pd_absence_by_gc,
        "null_gc_matched_0count_2000": {"pd7_matched": null_comparisons_pd7, "array4_matched": null_comparisons_arr4},
        "real_pair_ani_null_curve": real_pair_results,
        "synthetic_ani_null_curve": synth_ani_curve,
        "dispersed_swap_orthologs": dispersed_swap_orthologs,
        "outgroup_polarized_gd2_test": polarization_summary,
        "followup_1_random_guide_math": followup1,
        "wgs_minor_allele_test": sra_results,
    })

    out_json = RESULTS_DIR / "p3_depletion_evolution_audit.json"
    out_json.write_text(json.dumps(out_obj, indent=2, allow_nan=False) + "\n")
    print(f"DONE in {time.time() - t0:.2f}s | sym_disc={max_sym_disc}")
    print("\n=== GROUP SUMMARIES ===")
    for k, v in group_summaries.items():
        print(f"  {k:36s} obs={v['obs']:3d} exp={v['exp_m5']:7.2f} O/E={v['oe_m5']:.3f} CI={v['oe_ci95']} p_le={v['poisson_p_le']} | rev={v['rev_obs']}/{v['rev_exp_m5']:.1f} ({v['rev_oe_m5']})")
    print("\n=== REAL PAIR ANI NULL ===")
    for e in real_pair_results:
        print(f"  {e['genome_a']:12s}->{e['genome_b']:12s} covB={e['cov_b_pct']:5.1f}% ANI={e['weighted_ani_pct']:5.1f}% | th={e['theory_ibd_oe_1_minus_cov_ani8']:.3f} | absALL={e['abs_all_oe_whole']:.3f} absGC34={e['abs_gc34_oe_whole']:.3f} (aln={e['abs_gc34_oe_aligned']}, unaln={e['abs_gc34_oe_unaligned']})")
    print("\n=== WGS MINOR ALLELE ===")
    for ph, sr in sra_results.items():
        for qk, qd in sr["stratified"].items():
            t = qd["TARGET_OWNER_ALL"]
            r0 = qd["RAND0_GC34_n50"]
            rv = qd["REVERSED_OWNER_ALL"]
            print(f"  {ph:7s} {qk}: TGT={t['comp_alt_reads']:2d}/{t['total_bases']:6d} ({t['comp_alt_per_10k']:.2f}/10k, ge2={t['loci_ge2']}, vs_r0_titv={t['ratio_vs_rand0_titv']}, vs_rev={t['ratio_vs_reversed']}) | R0={r0['comp_alt_reads']:3d}/{r0['total_bases']:7d} ({r0['comp_alt_per_10k']:.2f}/10k) | REV={rv['comp_alt_reads']:2d}/{rv['total_bases']:6d} ({rv['comp_alt_per_10k']:.2f}/10k)")
        print(f"  {ph} extra purged check: {sr['extra_purged_ortholog_check']}")


if __name__ == "__main__":
    main()
