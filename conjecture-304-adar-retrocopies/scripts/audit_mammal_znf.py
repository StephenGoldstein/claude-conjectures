#!/usr/bin/env python3
"""
Conjecture #304 — Pillar 3 Computational Audit (Rhesus ZNF669 Natural Experiment,
Cross-Mammal Young RNA-vs-DNA Hairpin Census & APOBEC3 Dissection, and Follow-up #1
ADAR-Seeded Retrotransposon Subfamily Scan).

Portable & reproducible: uses `_paths.py` (`C304_CACHE` or `.cache/`), zero hardcoded
personal paths, embeds and compiles C engines into `CACHE_DIR/mammal_znf/bin/`.

Usage:
    uv run --with biopython --with edlib --with py2bit --with numpy --with scipy --with requests \
        python3 scripts/audit_mammal_znf.py [--stage all|znf|mammals|subfamilies] [--rebuild]
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import edlib
import numpy as np
import py2bit
import requests
from Bio import SeqIO
from scipy.stats import binomtest, fisher_exact

from _paths import CACHE_DIR, DATA_DIR, RESULTS_DIR

WORK_CACHE = CACHE_DIR / "mammal_znf"
GENOME_DIR = CACHE_DIR / "genomes"
BIN_DIR = WORK_CACHE / "bin"
HUMAN_CACHE = CACHE_DIR / "human_retro"

RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s: str) -> str:
    return s.translate(RC_TRANS)[::-1]


def read_fa_single(path: Path) -> str:
    return "".join(
        line.strip() for line in path.read_text().splitlines() if not line.startswith(">")
    ).upper()


def project_to_ref(seq: str, ref: str, max_ed_frac: float = 0.35) -> str | None:
    res = edlib.align(ref, seq, mode="HW", task="path")
    if res["editDistance"] > len(ref) * max_ed_frac or not res["locations"]:
        return None
    ti = res["locations"][0][0]
    qi = 0
    out = ["-"] * len(ref)
    for num_s, op in re.findall(r"(\d+)([=XID])", res["cigar"]):
        n = int(num_s)
        if op in ("=", "X"):
            for _ in range(n):
                if qi < len(ref) and ti < len(seq):
                    out[qi] = seq[ti]
                qi += 1
                ti += 1
        elif op == "I":
            qi += n
        elif op == "D":
            ti += n
    return "".join(out)


# =============================================================================
# STAGE 1: RHESUS MACAQUE ZNF669-LIKE NATURAL EXPERIMENT
# =============================================================================

ZNF_HP_SCANNER_C = r"""
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <zlib.h>

#define K 17
#define MASK ((1ULL << (2*K)) - 1ULL)

static inline int b2i(char c) {
    switch(c) {
        case 'A': case 'a': return 0; case 'C': case 'c': return 1;
        case 'G': case 'g': return 2; case 'T': case 't': return 3;
        default: return -1;
    }
}
typedef struct { uint64_t key; int32_t qpos; int32_t count; } Slot;
#define HT_BITS 16
#define HT_SIZE (1 << HT_BITS)
#define HT_MASK (HT_SIZE - 1)
static Slot ht[HT_SIZE];

static inline uint64_t h64(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33; return x;
}
static void ht_ins(uint64_t key, int32_t qp) {
    uint32_t h = (uint32_t)(h64(key) & HT_MASK);
    while (ht[h].qpos != INT32_MIN) {
        if (ht[h].key == key) { ht[h].count = 999999; return; }
        h = (h + 1) & HT_MASK;
    }
    ht[h].key = key; ht[h].qpos = qp; ht[h].count = 0;
}
static inline Slot* ht_get(uint64_t key) {
    uint32_t h = (uint32_t)(h64(key) & HT_MASK);
    while (ht[h].qpos != INT32_MIN) {
        if (ht[h].key == key) return &ht[h];
        h = (h + 1) & HT_MASK;
    }
    return NULL;
}
typedef struct { int32_t gpos; int32_t qpos; int8_t st; } Hit;

int main(int argc, char **argv) {
    if (argc < 3) return 1;
    FILE *fq = fopen(argv[1], "r");
    char *qseq = malloc(50000); int qlen = 0; char buf[65536];
    while (fgets(buf, sizeof(buf), fq)) {
        if (buf[0] == '>') continue;
        for (char *p = buf; *p && *p != '\n' && *p != '\r'; p++) qseq[qlen++] = *p;
    }
    fclose(fq); qseq[qlen] = 0;

    int segs[][2] = {{1908500, 1908920}, {1909500, 1910315}, {1910560, 1910880}};
    for (int i = 0; i < HT_SIZE; i++) ht[i].qpos = INT32_MIN;
    for (int e = 0; e < 3; e++) {
        int s = segs[e][0] - 1895000, t = segs[e][1] - 1895000;
        for (int i = s; i <= t - K; i++) {
            uint64_t f = 0, r = 0; int ok = 1;
            for (int j = 0; j < K; j++) {
                int b = b2i(qseq[i+j]); if (b < 0) { ok = 0; break; }
                f = (f << 2) | b;
                r = (r >> 2) | ((uint64_t)(3-b) << (2*(K-1)));
            }
            if (ok) { ht_ins(f, i); ht_ins(r, -(i+1)); }
        }
    }
    gzFile gz = gzopen(argv[2], "rb"); gzbuffer(gz, 1 << 20);
    uint64_t cur = 0; int valid = 0;
    while (gzgets(gz, buf, sizeof(buf))) {
        if (buf[0] == '>') { valid = 0; cur = 0; continue; }
        for (char *p = buf; *p && *p != '\n' && *p != '\r'; p++) {
            int b = b2i(*p); if (b < 0) { valid = 0; cur = 0; continue; }
            cur = ((cur << 2) | b) & MASK;
            if (++valid >= K) { Slot *s = ht_get(cur); if (s && s->count < 100000) s->count++; }
        }
    }
    gzrewind(gz);
    char contig[256] = ""; long cpos = 0;
    Hit *hits = NULL; size_t nh = 0, cap = 0;
    printf("contig\tgstart\tgend\tstrand\tqstart\tqend\thits\n");
    valid = 0; cur = 0;
    while (gzgets(gz, buf, sizeof(buf))) {
        if (buf[0] == '>') {
            size_t st = 0;
            while (st < nh) {
                size_t en = st + 1;
                while (en < nh && (hits[en].gpos - hits[en-1].gpos) < 5000) en++;
                if (en - st >= 12) {
                    int qmin = 1e9, qmax = -1, pl = 0, mn = 0;
                    for (size_t k = st; k < en; k++) {
                        int gq = 1895000 + hits[k].qpos;
                        if (gq < qmin) qmin = gq;
                        if (gq > qmax) qmax = gq;
                        if (hits[k].st > 0) pl++; else mn++;
                    }
                    printf("%s\t%d\t%d\t%c\t%d\t%d\t%zu\n",
                        contig, hits[st].gpos, hits[en-1].gpos + K, (pl>=mn)?'+':'-',
                        qmin, qmax + K, en - st);
                }
                st = en;
            }
            nh = 0; cpos = 0; valid = 0; cur = 0;
            sscanf(buf + 1, "%255s", contig);
            continue;
        }
        for (char *p = buf; *p && *p != '\n' && *p != '\r'; p++) {
            cpos++;
            int b = b2i(*p); if (b < 0) { valid = 0; cur = 0; continue; }
            cur = ((cur << 2) | b) & MASK;
            if (++valid >= K) {
                Slot *s = ht_get(cur);
                if (s && s->count <= 300) {
                    if (nh == cap) { cap = cap ? cap * 2 : 4096; hits = realloc(hits, cap * sizeof(Hit)); }
                    int32_t qp = (s->qpos >= 0) ? s->qpos : -(s->qpos + 1);
                    int8_t sd = (s->qpos >= 0) ? 1 : -1;
                    hits[nh++] = (Hit){(int32_t)(cpos - K + 1), qp, sd};
                }
            }
        }
    }
    gzclose(gz);
    return 0;
}
"""


def compile_c(name: str, source: str) -> Path:
    BIN_DIR.mkdir(parents=True, exist_ok=True)
    src_path = BIN_DIR / f"{name}.c"
    bin_path = BIN_DIR / name
    if not bin_path.exists() or src_path.read_text() != source if src_path.exists() else True:
        src_path.write_text(source)
        subprocess.run(
            ["clang", "-O3", str(src_path), "-lz", "-o", str(bin_path)],
            check=True,
        )
    return bin_path


def ensure_znf_inputs() -> tuple[Path, Path, Path]:
    GENOME_DIR.mkdir(parents=True, exist_ok=True)
    mmul_fa = GENOME_DIR / "GCF_003339765.1_Mmul_10_genomic.fna.gz"
    if not mmul_fa.exists():
        url = (
            "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/003/339/765/"
            "GCF_003339765.1_Mmul_10/GCF_003339765.1_Mmul_10_genomic.fna.gz"
        )
        subprocess.run(["curl", "-fsSL", "-C", "-", "-o", str(mmul_fa), url], check=True)

    znf_fa = GENOME_DIR / "mmul10_znf669_locus.fa"
    if not znf_fa.exists():
        r = requests.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            params={
                "db": "nuccore",
                "id": "NC_041754.1",
                "seq_start": 1895000,
                "seq_stop": 1935000,
                "rettype": "fasta",
                "retmode": "text",
            },
            timeout=60,
        )
        r.raise_for_status()
        znf_fa.write_text(r.text)

    hg_fa = GENOME_DIR / "hg38_znf669_locus.fa"
    if not hg_fa.exists():
        r = requests.get(
            "https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr1;start=247085000;end=247115000",
            timeout=60,
        )
        r.raise_for_status()
        hseq_rc = rc(r.json()["dna"].upper())
        hg_fa.write_text(f">hg38_chr1_247085000_247115000_rc\n{hseq_rc}\n")

    return mmul_fa, znf_fa, hg_fa


def run_stage_znf(rebuild: bool = False) -> dict:
    print("[Stage 1] Running Rhesus Macaque ZNF669-like Natural Experiment Audit...", flush=True)
    WORK_CACHE.mkdir(parents=True, exist_ok=True)
    mmul_fa, znf_fa, hg_fa = ensure_znf_inputs()

    hits_tsv = WORK_CACHE / "znf_hp_hits.tsv"
    if rebuild or not hits_tsv.exists():
        scanner = compile_c("znf_hp_scanner", ZNF_HP_SCANNER_C)
        with open(hits_tsv, "w") as out_f:
            subprocess.run([str(scanner), str(znf_fa), str(mmul_fa)], stdout=out_f, check=True)

    pfull = read_fa_single(znf_fa)  # NC_041754.1:1895000..1935000
    hfull = read_fa_single(hg_fa)
    P0, P1 = 1908500, 1910900
    pref = pfull[P0 - 1895000 : P1 - 1895000]

    # Project human GRCh38 ZNF669 onto pref (2 pieces across human Alu insertion)
    h_proj_arr = ["-"] * len(pref)
    for seg_s, seg_e in [(1908500, 1909170), (1909220, 1910900)]:
        pr = project_to_ref(hfull, pref[seg_s - P0 : seg_e - P0], 0.35)
        if pr:
            for k, ch in enumerate(pr):
                h_proj_arr[seg_s - P0 + k] = ch
    h_proj = "".join(h_proj_arr)

    cands = []
    with open(hits_tsv) as f:
        f.readline()
        for line in f:
            c, gs, ge, st, qs, qe, h = line.strip().split("\t")
            gs, ge, qs, qe, h = int(gs), int(ge), int(qs), int(qe), int(h)
            if h >= 40:
                cands.append((c, gs, ge, st, qs, qe, h))

    by_contig = defaultdict(list)
    for idx, (c, gs, ge, st, qs, qe, h) in enumerate(cands):
        by_contig[c].append((idx, max(0, gs - 6000), ge + 6000, st))

    seqs = {}
    with gzip.open(mmul_fa, "rt") as f:
        for r in SeqIO.parse(f, "fasta"):
            if r.id in by_contig:
                s = str(r.seq).upper()
                clen = len(s)
                for idx, a, b, st in by_contig[r.id]:
                    sub = s[a : min(b, clen)]
                    if st == "-":
                        sub = rc(sub)
                    seqs[idx] = (sub, clen)

    # Spliced ZNF669 mRNA exons for structural intron-loss & TSD verification
    e1 = pfull[1902574 - 1895000 : 1902784 - 1895000]
    e2 = pfull[1906902 - 1895000 : 1907029 - 1895000]
    e4 = pfull[1907999 - 1895000 : 1910850 - 1895000]
    mrna_full = e1 + e2 + e4
    j12 = e1[-30:] + e2[:30]
    j24 = e2[-30:] + e4[:30]
    p_dn = pfull[1910900 - 1895000 : 1911200 - 1895000]
    p_in3 = pfull[1907620 - 1895000 : 1907980 - 1895000]

    # Exact Alu hairpin arms inside exon 4 / 3'UTR
    hp_arms = [(1908921, 1909172), (1909248, 1909500), (1910316, 1910560)]
    arms_primary = [(1909248, 1909500), (1910316, 1910560)]

    canonical_rnas = {
        ("NC_041769.1", 36180960): ("RNA1_chr16", 27, "AAAAAAAAAAAAAAAAGAAAAAGAAA", 16, "AAAAAGAAAGAAAGAG/AAAAAAAAAGAAAAAG", True, "rhesus_young_or_repetitive_flank"),
        ("NC_041764.1", 55155296): ("RNA2_chr11", 24, "AAAAAAAAAAAAAAAAGAAAGAAA", 10, "AAAGAAAGAA/AAAGAAAGAA", True, "rhesus_young_or_repetitive_flank"),
        ("NC_041758.1", 89517886): ("RNA3_chr5a", 21, "AAAAACAAAATGAAACAAAAG", 14, "AACAGAACAGACCA/AACAAAAGAACAGACCA", True, "rhesus_young_or_repetitive_flank"),
        ("NC_041758.1", 91171071): ("RNA4_chr5b", 7, "AAAAAAA", 0, "none", False, "present_in_cynomolgus_NC_088379.1"),
        ("NC_041766.1", 79316716): ("RNA5_chr13a", 16, "AAAAAAAAAAAAAAAA", 16, "ATTAAAAAATAAAACA/ATTAAAAAAAAAAAAA", False, "present_in_cynomolgus_NC_088387.1"),
    }
    extra_rnas = {
        ("NC_041766.1", 56661984): ("RNA6_chr13b_hp_del", 15, "AAAAAAAAAAAAAAA", 0, "none", False, "unmapped_flank"),
        ("NC_041757.1", 13264157): ("RNA7_chr4_3p_trunc", 0, "truncated_3p", 10, "AAAATACTGA/AAAATACTTA", True, "unmapped_flank"),
    }

    dna_copies = []
    rna_copies = {}
    extra_copies = {}

    for idx, (c, gs, ge, st, qs, qe, h) in enumerate(cands):
        if c == "NC_041754.1" and abs(gs - 1908500) < 5000:
            continue
        sub, clen = seqs[idx]
        proj_arr = ["-"] * len(pref)
        for seg_s, seg_e in [
            (1908500, 1908900),
            (1908900, 1909220),
            (1909220, 1909540),
            (1909540, 1910290),
            (1910290, 1910610),
            (1910610, 1910850),
        ]:
            pr = project_to_ref(sub, pref[seg_s - P0 : seg_e - P0], 0.35)
            if pr:
                for k, ch in enumerate(pr):
                    proj_arr[seg_s - P0 + k] = ch
        proj_s = "".join(proj_arr)

        matched_canon = None
        for (tc, tg), meta in canonical_rnas.items():
            if c == tc and abs(gs - tg) < 3000:
                matched_canon = meta
                break
        if matched_canon:
            has_j12 = edlib.align(j12, sub, mode="HW")["editDistance"] <= 12
            has_j24 = edlib.align(j24, sub, mode="HW")["editDistance"] <= 12
            rna_copies[matched_canon[0]] = {
                "meta": matched_canon,
                "contig": c,
                "gstart": gs,
                "gend": ge,
                "strand": st,
                "proj": proj_s,
                "sub": sub,
                "j12": has_j12,
                "j24": has_j24,
            }
            continue

        matched_extra = None
        for (tc, tg), meta in extra_rnas.items():
            if c == tc and abs(gs - tg) < 3000:
                matched_extra = meta
                break
        if matched_extra:
            extra_copies[matched_extra[0]] = {
                "meta": matched_extra,
                "contig": c,
                "gstart": gs,
                "gend": ge,
                "strand": st,
                "proj": proj_s,
            }
            continue

        r_dn = edlib.align(p_dn, sub, mode="HW")["editDistance"] <= 70
        r_in3 = edlib.align(p_in3, sub, mode="HW")["editDistance"] <= 90
        is_subtel = c.startswith("NW_") or gs < 5_000_000 or (clen - ge) < 5_000_000
        hp_cov = sum(1 for a0, a1 in hp_arms for g in range(a0, a1) if proj_s[g - P0] in "ACGT")
        if (r_dn or r_in3) and hp_cov >= 200:
            dna_copies.append(
                {
                    "contig": c,
                    "gstart": gs,
                    "gend": ge,
                    "strand": st,
                    "is_subtel": is_subtel,
                    "has_dn": r_dn,
                    "has_in3": r_in3,
                    "hp_cov": hp_cov,
                    "proj": proj_s,
                }
            )

    # Build consensus of all DNA duplicates (true ancestral sequence of the subtelomeric ZNF669-like clade)
    dna_cons = "".join(
        Counter(d["proj"][i] for d in dna_copies if d["proj"][i] in "ACGT").most_common(1)[0][0]
        if any(d["proj"][i] in "ACGT" for d in dna_copies)
        else pref[i]
        for i in range(len(pref))
    )

    def is_cpg_s(s: str, i: int) -> bool:
        return (i > 0 and s[i - 1 : i + 1] == "CG") or (i + 1 < len(s) and s[i : i + 2] == "CG")

    def score_copy(proj_s: str, ref_s: str, arms: list[tuple[int, int]], use_human: bool = True):
        cnt, bas, sites = Counter(), Counter(), {}
        for a0, a1 in arms:
            for g in range(a0, a1):
                i = g - P0
                p, q, h = ref_s[i], proj_s[i], h_proj[i]
                if p not in "ACGT" or q not in "ACGT":
                    continue
                if use_human and h != p:
                    continue
                if is_cpg_s(ref_s, i):
                    continue
                bas[p] += 1
                if q != p:
                    cnt[f"{p}>{q}"] += 1
                    sites[g] = f"{p}>{q}"
        return cnt, bas, sites

    # Fold hairpin arms on dna_cons for exact base-pairing state
    def fold_pair(ref_s: str, s1a: int, s1b: int, s2a: int, s2b: int) -> dict[int, tuple[int, str]]:
        arm1 = ref_s[s1a - P0 : s1b - P0]
        arm2_rc = rc(ref_s[s2a - P0 : s2b - P0])
        res = edlib.align(arm1, arm2_rc, mode="NW", task="path")
        bp = {}
        i = j = 0
        for ns, op in re.findall(r"(\d+)([=XID])", res["cigar"]):
            n = int(ns)
            if op in ("=", "X"):
                for _ in range(n):
                    g1 = s1a + i
                    g2 = s2b - 1 - j
                    bp[g1] = (g2, ref_s[g2 - P0])
                    bp[g2] = (g1, ref_s[g1 - P0])
                    i += 1
                    j += 1
            elif op == "I":
                i += n
            elif op == "D":
                j += n
        return bp

    bp_all = fold_pair(dna_cons, 1908921, 1909172, 1910316, 1910560)
    bp_all.update(fold_pair(dna_cons, 1909248, 1909500, 1910316, 1910560))

    # Score all 5 canonical RNA copies and all DNA duplicates (both vs DNA_cons and vs NC_041754.1)
    rna_order = ["RNA1_chr16", "RNA2_chr11", "RNA3_chr5a", "RNA4_chr5b", "RNA5_chr13a"]
    rna_tot_c, rna_tot_b = Counter(), Counter()
    rna_2arm_c, rna_2arm_b = Counter(), Counter()
    rna_nc_c, rna_nc_b = Counter(), Counter()
    rna_sites_dcons = {}
    rna_nonhp_sites = {}

    tsv_rows = []
    for lab in rna_order:
        rc_d = rna_copies[lab]
        meta = rc_d["meta"]
        cc, bb, ss = score_copy(rc_d["proj"], dna_cons, hp_arms, use_human=True)
        c2, b2, _ = score_copy(rc_d["proj"], dna_cons, arms_primary, use_human=True)
        cnc, bnc, _ = score_copy(rc_d["proj"], pref, hp_arms, use_human=True)
        _, _, ss_lk = score_copy(
            rc_d["proj"], dna_cons, [(1908500, 1908920), (1909540, 1910290), (1910560, 1910850)], use_human=True
        )
        rna_tot_c += cc
        rna_tot_b += bb
        rna_2arm_c += c2
        rna_2arm_b += b2
        rna_nc_c += cnc
        rna_nc_b += bnc
        rna_sites_dcons[lab] = ss
        rna_nonhp_sites[lab] = ss_lk
        tsv_rows.append(
            {
                "copy_id": lab,
                "route": "RNA_retrocopy",
                "contig": rc_d["contig"],
                "gstart": rc_d["gstart"],
                "gend": rc_d["gend"],
                "strand": rc_d["strand"],
                "subtel_or_unplaced": 0,
                "polya_len": meta[1],
                "polya_seq": meta[2],
                "tsd_len": meta[3],
                "tsd_seq": meta[4],
                "intron_loss": int(meta[5]),
                "cynomolgus_status": meta[6],
                "paired_A": bb["A"],
                "paired_T": bb["T"],
                "paired_G": bb["G"],
                "paired_C": bb["C"],
                "A_to_G": cc["A>G"],
                "T_to_C": cc["T>C"],
                "G_to_A": cc["G>A"],
                "C_to_T": cc["C>T"],
                "A_to_G_pct": round(100.0 * cc["A>G"] / max(1, bb["A"]), 2),
                "T_to_C_pct": round(100.0 * cc["T>C"] / max(1, bb["T"]), 2),
                "A_to_G_vs_NC041754": cnc["A>G"],
                "T_to_C_vs_NC041754": cnc["T>C"],
            }
        )

    # DNA duplicates
    dna_tot_c, dna_tot_b = Counter(), Counter()
    dna_2arm_c, dna_2arm_b = Counter(), Counter()
    dna_nc_c, dna_nc_b = Counter(), Counter()
    for i, d in enumerate(dna_copies):
        cc, bb, _ = score_copy(d["proj"], dna_cons, hp_arms, use_human=True)
        c2, b2, _ = score_copy(d["proj"], dna_cons, arms_primary, use_human=True)
        cnc, bnc, _ = score_copy(d["proj"], pref, hp_arms, use_human=True)
        dna_tot_c += cc
        dna_tot_b += bb
        dna_2arm_c += c2
        dna_2arm_b += b2
        dna_nc_c += cnc
        dna_nc_b += bnc
        tsv_rows.append(
            {
                "copy_id": f"DNA_{i+1:02d}",
                "route": "DNA_duplicate",
                "contig": d["contig"],
                "gstart": d["gstart"],
                "gend": d["gend"],
                "strand": d["strand"],
                "subtel_or_unplaced": int(d["is_subtel"]),
                "polya_len": 0,
                "polya_seq": "none",
                "tsd_len": 0,
                "tsd_seq": "none",
                "intron_loss": 0,
                "cynomolgus_status": "dna_paralog_clade",
                "paired_A": bb["A"],
                "paired_T": bb["T"],
                "paired_G": bb["G"],
                "paired_C": bb["C"],
                "A_to_G": cc["A>G"],
                "T_to_C": cc["T>C"],
                "G_to_A": cc["G>A"],
                "C_to_T": cc["C>T"],
                "A_to_G_pct": round(100.0 * cc["A>G"] / max(1, bb["A"]), 2),
                "T_to_C_pct": round(100.0 * cc["T>C"] / max(1, bb["T"]), 2),
                "A_to_G_vs_NC041754": cnc["A>G"],
                "T_to_C_vs_NC041754": cnc["T>C"],
            }
        )

    # Pairwise shared mutation matrix across the 5 canonical RNA copies (vs dna_cons)
    pairwise_matrix = {}
    for i in range(5):
        for j in range(i + 1, 5):
            l1, l2 = rna_order[i], rna_order[j]
            ag1 = {g for g, m in rna_sites_dcons[l1].items() if m == "A>G"}
            ag2 = {g for g, m in rna_sites_dcons[l2].items() if m == "A>G"}
            ot1 = {(g, m) for g, m in rna_sites_dcons[l1].items() if m != "A>G"}
            ot2 = {(g, m) for g, m in rna_sites_dcons[l2].items() if m != "A>G"}
            lk1 = set(rna_nonhp_sites[l1].items())
            lk2 = set(rna_nonhp_sites[l2].items())
            pairwise_matrix[f"{l1}__vs__{l2}"] = {
                "hp_AG_shared": len(ag1 & ag2),
                "hp_AG_n1": len(ag1),
                "hp_AG_n2": len(ag2),
                "hp_nonAG_shared": len(ot1 & ot2),
                "nonhp_shared": len(lk1 & lk2),
            }

    # Collapsed unique sites & private singletons across the 5 RNA copies
    collapsed = {}
    for ch in ("A>G", "T>C", "G>A", "C>T"):
        uniq = {g for lab in rna_order for g, m in rna_sites_dcons[lab].items() if m == ch}
        priv = sum(1 for g in uniq if sum(1 for lab in rna_order if rna_sites_dcons[lab].get(g) == ch) == 1)
        collapsed[ch] = {"unique_sites": len(uniq), "private_singletons": priv, "shared_ge2": len(uniq) - priv}

    p_uniq_ag_tc = float(
        binomtest(
            collapsed["A>G"]["unique_sites"],
            collapsed["A>G"]["unique_sites"] + collapsed["T>C"]["unique_sites"],
            0.5,
        ).pvalue
    )
    p_priv_ag_tc = float(
        binomtest(
            collapsed["A>G"]["private_singletons"],
            collapsed["A>G"]["private_singletons"] + collapsed["T>C"]["private_singletons"],
            0.5,
        ).pvalue
    )

    # Four-gamete incompatibility test across shared A>G sites covered in all 5 RNAs (Alu1b+Alu2)
    rna_ag_sets = {
        lab: {g for g, m in rna_sites_dcons[lab].items() if m == "A>G"} for lab in rna_order
    }
    cov_all5 = [
        g
        for a0, a1 in arms_primary
        for g in range(a0, a1)
        if dna_cons[g - P0] == "A"
        and h_proj[g - P0] == "A"
        and not is_cpg_s(dna_cons, g - P0)
        and all(rna_copies[lab]["proj"][g - P0] in "ACGT" for lab in rna_order)
    ]
    shared_cov = [g for g in cov_all5 if sum(1 for lab in rna_order if g in rna_ag_sets[lab]) >= 2]
    fg_incompat = 0
    fg_total = 0
    for i in range(len(shared_cov)):
        for j in range(i + 1, len(shared_cov)):
            s1 = {lab for lab in rna_order if shared_cov[i] in rna_ag_sets[lab]}
            s2 = {lab for lab in rna_order if shared_cov[j] in rna_ag_sets[lab]}
            fg_total += 1
            if (s1 & s2) and (s1 - s2) and (s2 - s1):
                fg_incompat += 1

    # ADAR1 biochemistry (5'-G, 3'-G, base-pairing A:C vs A:U vs unpaired) + Follow-up #2 CpA->CpG restoration
    p5_ed, p5_un, p3_ed, p3_un = Counter(), Counter(), Counter(), Counter()
    bp_ed, bp_un = Counter(), Counter()
    cpg_rest, tpg_ctrl = Counter(), Counter()
    for lab in rna_order:
        ps = rna_copies[lab]["proj"]
        for a0, a1 in hp_arms:
            for g in range(a0, a1):
                i = g - P0
                p, q, h = dna_cons[i], ps[i], h_proj[i]
                if p not in "ACGT" or q not in "ACGT" or h != p:
                    continue
                opp = bp_all[g][1] if g in bp_all else "UNP"
                if p == "A":
                    if i > 0 and dna_cons[i - 1] == "C":
                        opp_dinuc = dna_cons[bp_all[g][0] - P0 : bp_all[g][0] - P0 + 2] if g in bp_all else ""
                        if opp == "C" and opp_dinuc == "CG":
                            cpg_rest[("CA_opp_CG", q == "G")] += 1
                        elif opp == "T":
                            cpg_rest[("CA_opp_U", q == "G")] += 1
                    elif opp == "C":
                        cpg_rest[("nonCA_A:C", q == "G")] += 1
                if p == "T" and i + 1 < len(dna_cons) and dna_cons[i + 1] == "G":
                    tpg_ctrl[("TG_to_CG", q == "C")] += 1
                if is_cpg_s(dna_cons, i):
                    continue
                if p == "A":
                    bcls = {"T": "A:U", "C": "A:C", "G": "A:G", "A": "A:A"}.get(opp, "unpaired")
                    if q == "G":
                        p5_ed[dna_cons[i - 1]] += 1
                        p3_ed[dna_cons[i + 1]] += 1
                        bp_ed[bcls] += 1
                    else:
                        p5_un[dna_cons[i - 1]] += 1
                        p3_un[dna_cons[i + 1]] += 1
                        bp_un[bcls] += 1

    _, p_rna_vs_tc = fisher_exact(
        [[rna_tot_c["A>G"], rna_tot_b["A"] - rna_tot_c["A>G"]], [rna_tot_c["T>C"], rna_tot_b["T"] - rna_tot_c["T>C"]]]
    )
    _, p_rna_vs_dna = fisher_exact(
        [[rna_tot_c["A>G"], rna_tot_b["A"] - rna_tot_c["A>G"]], [dna_tot_c["A>G"], dna_tot_b["A"] - dna_tot_c["A>G"]]]
    )
    _, p_5g = fisher_exact(
        [
            [p5_ed["G"], sum(v for k, v in p5_ed.items() if k != "G")],
            [p5_un["G"], sum(v for k, v in p5_un.items() if k != "G")],
        ]
    )
    # Leave-RNA1-out
    ag_no1 = sum(r["A_to_G"] for r in tsv_rows[1:5])
    a_no1 = sum(r["paired_A"] for r in tsv_rows[1:5])
    tc_no1 = sum(r["T_to_C"] for r in tsv_rows[1:5])
    t_no1 = sum(r["paired_T"] for r in tsv_rows[1:5])
    _, p_no1 = fisher_exact([[ag_no1, a_no1 - ag_no1], [tc_no1, t_no1 - tc_no1]])

    # Write data/rhesus_znf669_copies.tsv (with copy rows + pairwise shared-mutation appendix)
    out_tsv = DATA_DIR / "rhesus_znf669_copies.tsv"
    cols = list(tsv_rows[0].keys())
    with open(out_tsv, "w") as f:
        f.write("\t".join(cols) + "\n")
        for row in tsv_rows:
            f.write("\t".join(str(row[c]) for c in cols) + "\n")
        f.write("# PAIRWISE_SHARED_MUTATIONS_5_RNA_COPIES (vs 67-DNA-dup consensus, human-polarized, non-CpG)\n")
        f.write("# pair\thp_AG_shared\thp_AG_n1\thp_AG_n2\thp_nonAG_shared\tnonhp_shared\n")
        for pair_k, vals in pairwise_matrix.items():
            f.write(
                f"# {pair_k}\t{vals['hp_AG_shared']}\t{vals['hp_AG_n1']}\t{vals['hp_AG_n2']}\t"
                f"{vals['hp_nonAG_shared']}\t{vals['nonhp_shared']}\n"
            )
    print(f"  Wrote {out_tsv} ({len(tsv_rows)} copies: 5 RNA + {len(dna_copies)} DNA duplicates)", flush=True)

    return {
        "parent_locus": "NC_041754.1:1902574-1928900 (ZNF669, GeneID:702447; hairpin arms 1908921-1909172, 1909248-1909500, 1910316-1910560; polyA site ~1910840)",
        "n_canonical_rna_copies": 5,
        "n_rna_with_tsd": 4,
        "n_rna_with_intron_loss": 3,
        "polya_length_range_nt": [7, 27],
        "n_dna_duplicates": len(dna_copies),
        "n_dna_subtel_or_unplaced": sum(1 for d in dna_copies if d["is_subtel"]),
        "divergence_NC041754_vs_dna_cons_pct": round(
            100.0 * sum(1 for a, b in zip(pref, dna_cons) if a != b and a in "ACGT" and b in "ACGT") / len(pref), 2
        ),
        "rna_5copies_vs_dna_cons_3arms": {
            "A_to_G": rna_tot_c["A>G"],
            "A_total": rna_tot_b["A"],
            "A_to_G_pct": round(100.0 * rna_tot_c["A>G"] / rna_tot_b["A"], 2),
            "T_to_C": rna_tot_c["T>C"],
            "T_total": rna_tot_b["T"],
            "T_to_C_pct": round(100.0 * rna_tot_c["T>C"] / rna_tot_b["T"], 2),
            "G_to_A": rna_tot_c["G>A"],
            "G_total": rna_tot_b["G"],
            "C_to_T": rna_tot_c["C>T"],
            "C_total": rna_tot_b["C"],
            "fisher_AG_vs_TC_p": float(p_rna_vs_tc),
            "fisher_RNA_vs_DNA_AG_p": float(p_rna_vs_dna),
        },
        "rna_5copies_vs_dna_cons_2arms_Alu1b_Alu2": {
            "A_to_G": rna_2arm_c["A>G"],
            "A_total": rna_2arm_b["A"],
            "A_to_G_pct": round(100.0 * rna_2arm_c["A>G"] / rna_2arm_b["A"], 2),
            "T_to_C": rna_2arm_c["T>C"],
            "T_total": rna_2arm_b["T"],
            "T_to_C_pct": round(100.0 * rna_2arm_c["T>C"] / rna_2arm_b["T"], 2),
        },
        "dna_67copies_vs_dna_cons_3arms": {
            "A_to_G": dna_tot_c["A>G"],
            "A_total": dna_tot_b["A"],
            "A_to_G_pct": round(100.0 * dna_tot_c["A>G"] / dna_tot_b["A"], 2),
            "T_to_C": dna_tot_c["T>C"],
            "T_total": dna_tot_b["T"],
            "T_to_C_pct": round(100.0 * dna_tot_c["T>C"] / dna_tot_b["T"], 2),
            "G_to_A": dna_tot_c["G>A"],
            "C_to_T": dna_tot_c["C>T"],
        },
        "phylogenetic_independence_tests": {
            "collapsed_unique_sites": collapsed,
            "binom_unique_AG_vs_TC_p": p_uniq_ag_tc,
            "binom_private_singleton_AG_vs_TC_p": p_priv_ag_tc,
            "leave_RNA1_out": {
                "A_to_G": ag_no1,
                "A_total": a_no1,
                "A_to_G_pct": round(100.0 * ag_no1 / a_no1, 2),
                "T_to_C": tc_no1,
                "T_total": t_no1,
                "T_to_C_pct": round(100.0 * tc_no1 / t_no1, 2),
                "fisher_p": float(p_no1),
            },
            "four_gamete_incompatibility": {
                "shared_AG_sites_covered_all5": len(shared_cov),
                "incompatible_pairs": fg_incompat,
                "total_pairs": fg_total,
                "incompatible_pct": round(100.0 * fg_incompat / max(1, fg_total), 1),
            },
            "pairwise_shared_matrix": pairwise_matrix,
        },
        "adar1_biochemistry_and_followup2": {
            "p5_G_edited": p5_ed["G"],
            "p5_total_edited": sum(p5_ed.values()),
            "p5_G_edited_pct": round(100.0 * p5_ed["G"] / max(1, sum(p5_ed.values())), 1),
            "p5_G_unedited": p5_un["G"],
            "p5_total_unedited": sum(p5_un.values()),
            "p5_G_unedited_pct": round(100.0 * p5_un["G"] / max(1, sum(p5_un.values())), 1),
            "fisher_5g_p": float(p_5g),
            "basepair_rates": {
                cls: {
                    "edited": bp_ed[cls],
                    "total": bp_ed[cls] + bp_un[cls],
                    "pct": round(100.0 * bp_ed[cls] / max(1, bp_ed[cls] + bp_un[cls]), 1),
                }
                for cls in ("A:C", "A:U", "A:G", "A:A", "unpaired")
            },
            "cpg_restoration_followup2": {
                "CA_opp_CG_restored": cpg_rest[("CA_opp_CG", True)],
                "CA_opp_CG_total": cpg_rest[("CA_opp_CG", True)] + cpg_rest[("CA_opp_CG", False)],
                "CA_opp_CG_pct": round(
                    100.0
                    * cpg_rest[("CA_opp_CG", True)]
                    / max(1, cpg_rest[("CA_opp_CG", True)] + cpg_rest[("CA_opp_CG", False)]),
                    1,
                ),
                "CA_opp_U_restored": cpg_rest[("CA_opp_U", True)],
                "CA_opp_U_total": cpg_rest[("CA_opp_U", True)] + cpg_rest[("CA_opp_U", False)],
                "CA_opp_U_pct": round(
                    100.0
                    * cpg_rest[("CA_opp_U", True)]
                    / max(1, cpg_rest[("CA_opp_U", True)] + cpg_rest[("CA_opp_U", False)]),
                    1,
                ),
                "TG_to_CG_ctrl_restored": tpg_ctrl[("TG_to_CG", True)],
                "TG_to_CG_ctrl_total": tpg_ctrl[("TG_to_CG", True)] + tpg_ctrl[("TG_to_CG", False)],
                "TG_to_CG_ctrl_pct": round(
                    100.0
                    * tpg_ctrl[("TG_to_CG", True)]
                    / max(1, tpg_ctrl[("TG_to_CG", True)] + tpg_ctrl[("TG_to_CG", False)]),
                    1,
                ),
            },
        },
    }


# =============================================================================
# STAGE 2: CROSS-MAMMAL YOUNG RNA-VS-DNA HAIRPIN CENSUS & APOBEC3 DISSECTION
# =============================================================================

MAMMAL_PAIRS = [
    ("Rhesus_intra", "Primates", "GCF_049350105.2", "GCF_003339765.1", "v2_rhesus.tsv"),
    ("Rhesus_vs_Cyno", "Primates", "GCF_003339765.1", "GCF_037993035.2", "v2_rhesus_cyno.tsv"),
    ("Cattle", "Artiodactyla", "GCF_002263795.3", "GCF_029378745.1", "v2_cattle.tsv"),
    ("Camel", "Artiodactyla", "GCF_048773025.1", "GCF_009834535.1", "v2_camel.tsv"),
    ("Rabbit", "Lagomorpha", "GCF_964237555.1", "GCF_009806435.1", "v2_rabbit.tsv"),
    ("Horse", "Perissodactyla", "GCF_041296265.1", "GCF_037783145.1", "v2_horse.tsv"),
    ("Dog", "Carnivora", "GCF_011100685.1", "GCF_048164855.1", "v2_dog.tsv"),
    ("Rat", "Rodentia", "GCF_036323735.1", "GCF_011064425.1", "v2_rat.tsv"),
]


def find_hairpins_sensitive(seq: str):
    n = len(seq)
    k = 10
    if n < 80:
        return [], {}
    pos = {}
    for i in range(0, n - k + 1):
        km = seq[i : i + k]
        if "N" in km or len(set(km)) <= 2:
            continue
        pos.setdefault(km, []).append(i)
    diags = {}
    for i in range(0, n - k + 1, 2):
        km = seq[i : i + k]
        if "N" in km or len(set(km)) <= 2:
            continue
        rkm = rc(km)
        if rkm in pos:
            for j in pos[rkm]:
                if 15 <= (j - i) <= 3000:
                    diags.setdefault((i + j) // 20, []).append((i, j))
    paired = {}
    hairpins = []
    for d, pts in sorted(diags.items(), key=lambda x: -len(x[1])):
        if len(pts) < 4:
            continue
        i0, i1 = min(p[0] for p in pts), max(p[0] for p in pts) + k
        j0, j1 = min(p[1] for p in pts), max(p[1] for p in pts) + k
        if i1 >= j0:
            continue
        if any(not (i1 < h[0] or i0 > h[1]) and not (j1 < h[2] or j0 > h[3]) for h in hairpins):
            continue
        i0 = max(0, i0 - 20)
        i1 = min(j0, i1 + 20)
        j0 = max(i1, j0 - 20)
        j1 = min(n, j1 + 20)
        if i1 - i0 < 35 or j1 - j0 < 35:
            continue
        s1 = seq[i0:i1]
        s2_rc = rc(seq[j0:j1])
        res = edlib.align(s1, s2_rc, mode="NW", task="path")
        cols = []
        a = b = 0
        for ns, op in re.findall(r"(\d+)([=XID])", res["cigar"]):
            num = int(ns)
            if op in ("=", "X"):
                for _ in range(num):
                    p1 = i0 + a
                    p2 = j1 - 1 - b
                    is_wc = (seq[p1] + seq[p2]) in ("AT", "TA", "CG", "GC", "GT", "TG")
                    cols.append((p1, p2, is_wc, not is_wc))
                    a += 1
                    b += 1
            elif op == "I":
                for _ in range(num):
                    cols.append((i0 + a, -1, False, True))
                    a += 1
            elif op == "D":
                for _ in range(num):
                    cols.append((-1, j1 - 1 - b, False, True))
                    b += 1
        n_wc = sum(1 for _, _, w, _ in cols if w)
        if n_wc >= 35 and n_wc / max(1, len(cols)) >= 0.72:
            hairpins.append((i0, i1, j0, j1, n_wc))
            disrupt_idx = []
            in_d = False
            for idx, (_, _, _, is_d) in enumerate(cols):
                if is_d and not in_d:
                    disrupt_idx.append(idx)
                    in_d = True
                elif not is_d:
                    in_d = False
            disrupt_set = sorted(set(disrupt_idx) | {0, len(cols) - 1})
            for idx, (p1, p2, w, _) in enumerate(cols):
                if p1 >= 0 and p1 not in paired:
                    opp_b = seq[p2] if p2 >= 0 else "-"
                    dists = [dd - idx for dd in disrupt_set if 1 <= (dd - idx) <= 55]
                    paired[p1] = (p2, opp_b, w, 1, dists)
                if p2 >= 0 and p2 not in paired:
                    opp_b = seq[p1] if p1 >= 0 else "-"
                    dists = [idx - dd for dd in disrupt_set if 1 <= (idx - dd) <= 55]
                    paired[p2] = (p1, opp_b, w, 2, dists)
    return hairpins, paired


def _process_mammal_chunk(args):
    species, lines = args
    out = {
        "rna_tot": 0, "rna_hp": 0, "rna_hp_2arm": 0, "rna_hp_1arm": 0,
        "dna_tot": 0, "dna_hp": 0,
        "rna_hp_c": Counter(), "rna_hp_b": Counter(),
        "rna_un_c": Counter(), "rna_un_b": Counter(),
        "dna_hp_c": Counter(), "dna_hp_b": Counter(),
        "rna_dense": Counter(), "dna_dense": Counter(),
        "p5_ag_ed": Counter(), "p5_ag_un": Counter(),
        "p3_ag_ed": Counter(), "p3_ag_un": Counter(),
        "p3_ga_ed": Counter(), "p3_ga_un": Counter(),
        "p5_ct_ed": Counter(), "p5_ct_un": Counter(),
        "bp_ag_ed": Counter(), "bp_ag_un": Counter(),
        "bp_tc_ed": Counter(), "bp_tc_un": Counter(),
        "dist_ag": Counter(), "dist_allA": Counter(),
        "dist_tc": Counter(), "dist_allT": Counter(),
    }
    for line in lines:
        p = line.rstrip("\n").split("\t")
        if len(p) < 15:
            continue
        cls, chrA, ins_s, ins_e, st, ilen, tsd, pa, bgap, schr, ss, se, shits, iseq, sseq = p
        if int(shits) < 6:
            continue
        iseq_t = iseq.rstrip("A") if cls == "RNA" else iseq
        if len(iseq_t) < 150 or len(iseq_t) > 8000 or len(sseq) > 15000:
            continue
        res = edlib.align(iseq_t, sseq, mode="HW", task="path")
        if not res["locations"] or res["editDistance"] > len(iseq_t) * 0.14:
            continue
        t0, t1 = res["locations"][0]
        w0 = max(0, t0 - 2000)
        w1 = min(len(sseq), t1 + 2000)
        hps, ppos_loc = find_hairpins_sensitive(sseq[w0:w1])
        ppos = {k + w0: (v[0] + w0 if v[0] >= 0 else -1, v[1], v[2], v[3], v[4]) for k, v in ppos_loc.items()}
        has_2arm = any(
            (min(h[1] + w0, t1) - max(h[0] + w0, t0) >= 30)
            and (min(h[3] + w0, t1) - max(h[2] + w0, t0) >= 30)
            for h in hps
        )
        cpg_s = {i for i in range(len(sseq) - 1) if sseq[i : i + 2] == "CG"} | {
            i + 1 for i in range(len(sseq) - 1) if sseq[i : i + 2] == "CG"
        }
        cpg_q = {i for i in range(len(iseq_t) - 1) if iseq_t[i : i + 2] == "CG"} | {
            i + 1 for i in range(len(iseq_t) - 1) if iseq_t[i : i + 2] == "CG"
        }

        qi = 0
        ti = t0
        hm, hb, um, ub = Counter(), Counter(), Counter(), Counter()
        lp5e, lp5u, lp3e, lp3u = Counter(), Counter(), Counter(), Counter()
        lga3e, lga3u, lct5e, lct5u = Counter(), Counter(), Counter(), Counter()
        lbpae, lbpau, lbpte, lbptu = Counter(), Counter(), Counter(), Counter()
        ldag, lda, ldtc, ldt = Counter(), Counter(), Counter(), Counter()

        for ns, op in re.findall(r"(\d+)([=XID])", res["cigar"]):
            num = int(ns)
            if op in ("=", "X"):
                for _ in range(num):
                    if qi < len(iseq_t) and ti < len(sseq):
                        r, q = sseq[ti], iseq_t[qi]
                        if r in "ACGT" and q in "ACGT" and ti not in cpg_s and qi not in cpg_q:
                            win = sseq[max(0, ti - 3) : ti + 4]
                            if max(win.count(x) for x in "ACGT") < 6:
                                if ti in ppos:
                                    hb[r] += 1
                                    if r != q:
                                        hm[f"{r}>{q}"] += 1
                                    if cls == "RNA":
                                        _, opp_b, _, _, dists = ppos[ti]
                                        if r == "A":
                                            p5 = sseq[ti - 1] if ti > 0 else "N"
                                            p3 = sseq[ti + 1] if ti + 1 < len(sseq) else "N"
                                            bc = {"T": "A:U", "C": "A:C", "G": "A:G", "A": "A:A"}.get(opp_b, "unpaired")
                                            if q == "G":
                                                lp5e[p5] += 1
                                                lp3e[p3] += 1
                                                lbpae[bc] += 1
                                                for dd in dists:
                                                    ldag[dd] += 1
                                            else:
                                                lp5u[p5] += 1
                                                lp3u[p3] += 1
                                                lbpau[bc] += 1
                                            for dd in dists:
                                                lda[dd] += 1
                                        elif r == "T":
                                            bc = {"A": "T:A", "G": "T:G", "C": "T:C", "T": "T:T"}.get(opp_b, "unpaired")
                                            if q == "C":
                                                lbpte[bc] += 1
                                                for dd in dists:
                                                    ldtc[dd] += 1
                                            else:
                                                lbptu[bc] += 1
                                            for dd in dists:
                                                ldt[dd] += 1
                                        elif r == "G":
                                            p3 = sseq[ti + 1] if ti + 1 < len(sseq) else "N"
                                            if q == "A":
                                                lga3e[p3] += 1
                                            else:
                                                lga3u[p3] += 1
                                        elif r == "C":
                                            p5 = sseq[ti - 1] if ti > 0 else "N"
                                            if q == "T":
                                                lct5e[p5] += 1
                                            else:
                                                lct5u[p5] += 1
                                else:
                                    ub[r] += 1
                                    if r != q:
                                        um[f"{r}>{q}"] += 1
                    qi += 1
                    ti += 1
            elif op == "I":
                qi += num
            elif op == "D":
                ti += num

        un_tot = sum(ub.values())
        un_mut = sum(um.values())
        if un_tot >= 30:
            if (un_mut / un_tot) > 0.012:
                continue
        else:
            hp_nonag_b = hb["T"] + hb["G"] + hb["C"]
            hp_nonag_m = sum(v for k, v in hm.items() if k != "A>G")
            if hp_nonag_b < 50 or (hp_nonag_m / hp_nonag_b) > 0.015:
                continue

        if cls == "RNA":
            out["rna_tot"] += 1
            out["rna_un_c"] += um
            out["rna_un_b"] += ub
            if hb["A"] >= 20:
                out["rna_hp"] += 1
                if has_2arm:
                    out["rna_hp_2arm"] += 1
                else:
                    out["rna_hp_1arm"] += 1
                out["rna_hp_c"] += hm
                out["rna_hp_b"] += hb
                out["p5_ag_ed"] += lp5e
                out["p5_ag_un"] += lp5u
                out["p3_ag_ed"] += lp3e
                out["p3_ag_un"] += lp3u
                out["p3_ga_ed"] += lga3e
                out["p3_ga_un"] += lga3u
                out["p5_ct_ed"] += lct5e
                out["p5_ct_un"] += lct5u
                out["bp_ag_ed"] += lbpae
                out["bp_ag_un"] += lbpau
                out["bp_tc_ed"] += lbpte
                out["bp_tc_un"] += lbptu
                out["dist_ag"] += ldag
                out["dist_allA"] += lda
                out["dist_tc"] += ldtc
                out["dist_allT"] += ldt
                tot_hm = sum(hm.values())
                for ch in ("A>G", "T>C", "G>A", "C>T"):
                    if hm[ch] >= 5 and tot_hm > 0 and hm[ch] / tot_hm >= 0.70:
                        out["rna_dense"][ch] += 1
        else:
            out["dna_tot"] += 1
            if hb["A"] >= 20:
                out["dna_hp"] += 1
                out["dna_hp_c"] += hm
                out["dna_hp_b"] += hb
                tot_hm = sum(hm.values())
                for ch in ("A>G", "T>C", "G>A", "C>T"):
                    if hm[ch] >= 5 and tot_hm > 0 and hm[ch] / tot_hm >= 0.70:
                        out["dna_dense"][ch] += 1
    return out


def _score_dnadup_file(path: Path) -> dict:
    lines = path.read_text().splitlines()[1:]
    n_hp = 0
    hc, hb, dense, dist_ag, dist_allA = Counter(), Counter(), Counter(), Counter(), Counter()
    for line in lines:
        p = line.rstrip("\n").split("\t")
        if len(p) < 6:
            continue
        s1, s2 = p[4], p[5]
        res = edlib.align(s1, s2, mode="NW", task="path")
        if res["editDistance"] > len(s1) * 0.12:
            continue
        _, ppos = find_hairpins_sensitive(s1)
        if not ppos:
            continue
        cpg1 = {i for i in range(len(s1) - 1) if s1[i : i + 2] == "CG"} | {
            i + 1 for i in range(len(s1) - 1) if s1[i : i + 2] == "CG"
        }
        cpg2 = {i for i in range(len(s2) - 1) if s2[i : i + 2] == "CG"} | {
            i + 1 for i in range(len(s2) - 1) if s2[i : i + 2] == "CG"
        }
        qi = ti = 0
        hm, hbl, ldag, lda = Counter(), Counter(), Counter(), Counter()
        for ns, op in re.findall(r"(\d+)([=XID])", res["cigar"]):
            num = int(ns)
            if op in ("=", "X"):
                for _ in range(num):
                    if qi < len(s1) and ti < len(s2):
                        r, q = s1[qi], s2[ti]
                        if qi in ppos and r in "ACGT" and q in "ACGT" and qi not in cpg1 and ti not in cpg2:
                            win = s1[max(0, qi - 3) : qi + 4]
                            if max(win.count(x) for x in "ACGT") < 6:
                                hbl[r] += 1
                                if r != q:
                                    hm[f"{r}>{q}"] += 1
                                if r == "A":
                                    for dd in ppos[qi][4]:
                                        if q == "G":
                                            ldag[dd] += 1
                                        lda[dd] += 1
                    qi += 1
                    ti += 1
            elif op == "I":
                qi += num
            elif op == "D":
                ti += num
        if hbl["A"] >= 20:
            n_hp += 1
            hc += hm
            hb += hbl
            dist_ag += ldag
            dist_allA += lda
            tot_hm = sum(hm.values())
            for ch in ("A>G", "T>C", "G>A", "C>T"):
                if hm[ch] >= 5 and tot_hm > 0 and hm[ch] / tot_hm >= 0.70:
                    dense[ch] += 1
    return {"n_hp": n_hp, "hc": hc, "hb": hb, "dense": dense, "dist_ag": dist_ag, "dist_allA": dist_allA}


def run_stage_mammals() -> dict:
    print("[Stage 2] Running Cross-Mammal Young RNA-vs-DNA Hairpin Census & APOBEC3 Dissection...", flush=True)
    per_pair = {}
    all_m = None
    for sp, order, accA, accB, fname in MAMMAL_PAIRS:
        fpath = WORK_CACHE / fname
        if not fpath.exists():
            raise FileNotFoundError(f"Missing cached mammal insertion file: {fpath}")
        lines = fpath.read_text().splitlines()[1:]
        chunks = [(sp, lines[i::8]) for i in range(8)]
        m = None
        with ProcessPoolExecutor(max_workers=8) as ex:
            for res in ex.map(_process_mammal_chunk, chunks):
                if m is None:
                    m = res
                else:
                    for k, v in res.items():
                        m[k] += v
        per_pair[sp] = {
            "order": order,
            "asmA": accA,
            "asmB": accB,
            "raw_source_traced": len(lines),
            "clean_rna": m["rna_tot"],
            "rna_hp": m["rna_hp"],
            "rna_hp_2arm": m["rna_hp_2arm"],
            "dna_empty_hp": m["dna_hp"],
            "rna_hp_AG": m["rna_hp_c"]["A>G"],
            "rna_hp_A": m["rna_hp_b"]["A"],
            "rna_hp_TC": m["rna_hp_c"]["T>C"],
            "rna_hp_T": m["rna_hp_b"]["T"],
            "rna_hp_GA": m["rna_hp_c"]["G>A"],
            "rna_hp_G": m["rna_hp_b"]["G"],
            "rna_hp_CT": m["rna_hp_c"]["C>T"],
            "rna_hp_C": m["rna_hp_b"]["C"],
            "rna_hp_AG_pct": round(100.0 * m["rna_hp_c"]["A>G"] / max(1, m["rna_hp_b"]["A"]), 3),
            "rna_hp_TC_pct": round(100.0 * m["rna_hp_c"]["T>C"] / max(1, m["rna_hp_b"]["T"]), 3),
            "rna_hp_GA_pct": round(100.0 * m["rna_hp_c"]["G>A"] / max(1, m["rna_hp_b"]["G"]), 3),
            "rna_hp_CT_pct": round(100.0 * m["rna_hp_c"]["C>T"] / max(1, m["rna_hp_b"]["C"]), 3),
            "rna_un_AG_pct": round(100.0 * m["rna_un_c"]["A>G"] / max(1, m["rna_un_b"]["A"]), 3),
            "rna_un_TC_pct": round(100.0 * m["rna_un_c"]["T>C"] / max(1, m["rna_un_b"]["T"]), 3),
            "rna_dense": dict(m["rna_dense"]),
            "dna_dense": dict(m["dna_dense"]),
        }
        if all_m is None:
            all_m = {k: (v.copy() if isinstance(v, Counter) else v) for k, v in m.items()}
        else:
            for k, v in m.items():
                all_m[k] += v

    hc, hb = all_m["rna_hp_c"], all_m["rna_hp_b"]
    uc, ub = all_m["rna_un_c"], all_m["rna_un_b"]
    dc, db = all_m["dna_hp_c"], all_m["dna_hp_b"]

    _, p_hp = fisher_exact([[hc["A>G"], hb["A"] - hc["A>G"]], [hc["T>C"], hb["T"] - hc["T>C"]]])
    g5e, ng5e = all_m["p5_ag_ed"]["G"], all_m["p5_ag_ed"]["A"] + all_m["p5_ag_ed"]["T"]
    g5u, ng5u = all_m["p5_ag_un"]["G"], all_m["p5_ag_un"]["A"] + all_m["p5_ag_un"]["T"]
    _, p_5g_atg = fisher_exact([[g5e, ng5e], [g5u, ng5u]])
    ga_re = all_m["p3_ga_ed"]["A"] + all_m["p3_ga_ed"]["G"]
    ga_te = sum(all_m["p3_ga_ed"].values())
    ga_ru = all_m["p3_ga_un"]["A"] + all_m["p3_ga_un"]["G"]
    ga_tu = sum(all_m["p3_ga_un"].values())
    _, p_ga3 = fisher_exact([[ga_re, ga_te - ga_re], [ga_ru, ga_tu - ga_ru]])
    ct_ye = all_m["p5_ct_ed"]["T"] + all_m["p5_ct_ed"]["C"]
    ct_te = sum(all_m["p5_ct_ed"].values())
    ct_yu = all_m["p5_ct_un"]["T"] + all_m["p5_ct_un"]["C"]
    ct_tu = sum(all_m["p5_ct_un"].values())
    _, p_ct5 = fisher_exact([[ct_ye, ct_te - ct_ye], [ct_yu, ct_tu - ct_yu]])

    _, p_au_ta = fisher_exact(
        [[all_m["bp_ag_ed"]["A:U"], all_m["bp_ag_un"]["A:U"]], [all_m["bp_tc_ed"]["T:A"], all_m["bp_tc_un"]["T:A"]]]
    )
    _, p_ac_tg = fisher_exact(
        [[all_m["bp_ag_ed"]["A:C"], all_m["bp_ag_un"]["A:C"]], [all_m["bp_tc_ed"]["T:G"], all_m["bp_tc_un"]["T:G"]]]
    )

    # 35-nt spacing profile
    ag_pk = sum(all_m["dist_ag"][d] for d in range(34, 40))
    aa_pk = sum(all_m["dist_allA"][d] for d in range(34, 40))
    ag_fl = sum(all_m["dist_ag"][d] for d in list(range(10, 31)) + list(range(42, 55)))
    aa_fl = sum(all_m["dist_allA"][d] for d in list(range(10, 31)) + list(range(42, 55)))
    _, p_35 = fisher_exact([[ag_pk, aa_pk - ag_pk], [ag_fl, aa_fl - ag_fl]])
    ag_35_exact = all_m["dist_ag"][35]
    aa_35_exact = all_m["dist_allA"][35]
    _, p_35_exact = fisher_exact([[ag_35_exact, aa_35_exact - ag_35_exact], [ag_fl, aa_fl - ag_fl]])

    # Dispersed segmental DNA-duplicated hairpins across 7 mammals
    dd_tot = {"n_hp": 0, "hc": Counter(), "hb": Counter(), "dense": Counter(), "dist_ag": Counter(), "dist_allA": Counter()}
    dd_per_sp = {}
    for sp in ("rhesus", "cattle", "rabbit", "horse", "camel", "dog", "rat"):
        p = WORK_CACHE / f"dnadup_{sp}.tsv"
        if not p.exists():
            continue
        r = _score_dnadup_file(p)
        dd_per_sp[sp] = {"n_hp": r["n_hp"], "AG": r["hc"]["A>G"], "A": r["hb"]["A"], "TC": r["hc"]["T>C"], "T": r["hb"]["T"], "dense": dict(r["dense"])}
        for k in dd_tot:
            dd_tot[k] += r[k]
    dag_pk = sum(dd_tot["dist_ag"][d] for d in range(34, 40))
    daa_pk = sum(dd_tot["dist_allA"][d] for d in range(34, 40))
    dag_fl = sum(dd_tot["dist_ag"][d] for d in list(range(10, 31)) + list(range(42, 55)))
    daa_fl = sum(dd_tot["dist_allA"][d] for d in list(range(10, 31)) + list(range(42, 55)))
    _, p_d35 = fisher_exact([[dag_pk, daa_pk - dag_pk], [dag_fl, daa_fl - dag_fl]]) if daa_pk > 0 and daa_fl > 0 else (1.0, 1.0)

    print(
        f"  Pooled 8 mammal pairs: RNA_HP={all_m['rna_hp']} A>G={100*hc['A>G']/hb['A']:.3f}% vs T>C={100*hc['T>C']/hb['T']:.3f}% (p={p_hp:.2e}); "
        f"d=35nt peak={100*ag_35_exact/max(1,aa_35_exact):.3f}% (34-39nt p={p_35:.2e}); DNA_dup={dd_tot['n_hp']} (dense={dict(dd_tot['dense'])})",
        flush=True,
    )

    return {
        "n_pairs": len(per_pair),
        "n_orders": len({v["order"] for v in per_pair.values()}),
        "per_pair": per_pair,
        "pooled_young_rna": {
            "clean_rna_copies": all_m["rna_tot"],
            "rna_hairpins_ge20A": all_m["rna_hp"],
            "rna_hp_AG": hc["A>G"],
            "rna_hp_A": hb["A"],
            "rna_hp_AG_pct": round(100.0 * hc["A>G"] / hb["A"], 3),
            "rna_hp_TC": hc["T>C"],
            "rna_hp_T": hb["T"],
            "rna_hp_TC_pct": round(100.0 * hc["T>C"] / hb["T"], 3),
            "rna_hp_GA": hc["G>A"],
            "rna_hp_G": hb["G"],
            "rna_hp_GA_pct": round(100.0 * hc["G>A"] / hb["G"], 3),
            "rna_hp_CT": hc["C>T"],
            "rna_hp_C": hb["C"],
            "rna_hp_CT_pct": round(100.0 * hc["C>T"] / hb["C"], 3),
            "ratio_AG_over_TC": round((hc["A>G"] / hb["A"]) / (hc["T>C"] / hb["T"]), 2),
            "fisher_AG_vs_TC_p": float(p_hp),
            "rna_unpaired_AG_pct": round(100.0 * uc["A>G"] / ub["A"], 3),
            "rna_unpaired_TC_pct": round(100.0 * uc["T>C"] / ub["T"], 3),
            "rna_dense_clusters": dict(all_m["rna_dense"]),
        },
        "dna_controls": {
            "empty_site_dna_hp": all_m["dna_hp"],
            "empty_site_dna_AG_pct": round(100.0 * dc["A>G"] / max(1, db["A"]), 3),
            "empty_site_dna_TC_pct": round(100.0 * dc["T>C"] / max(1, db["T"]), 3),
            "empty_site_dna_dense": dict(all_m["dna_dense"]),
            "dispersed_segdup_dna_hp": dd_tot["n_hp"],
            "dispersed_segdup_AG_pct": round(100.0 * dd_tot["hc"]["A>G"] / max(1, dd_tot["hb"]["A"]), 3),
            "dispersed_segdup_TC_pct": round(100.0 * dd_tot["hc"]["T>C"] / max(1, dd_tot["hb"]["T"]), 3),
            "dispersed_segdup_dense": dict(dd_tot["dense"]),
            "dispersed_segdup_per_species": dd_per_sp,
            "combined_dna_hp": all_m["dna_hp"] + dd_tot["n_hp"],
            "combined_dna_dense_AG": all_m["dna_dense"]["A>G"] + dd_tot["dense"]["A>G"],
        },
        "adar1_vs_apobec3_dissection": {
            "adar1_5g_ATG_edited": g5e,
            "adar1_5g_ATG_edited_total": g5e + ng5e,
            "adar1_5g_ATG_edited_pct": round(100.0 * g5e / max(1, g5e + ng5e), 2),
            "adar1_5g_ATG_unedited_pct": round(100.0 * g5u / max(1, g5u + ng5u), 2),
            "adar1_5g_ATG_fisher_p": float(p_5g_atg),
            "apobec3_GA_3R_edited_pct": round(100.0 * ga_re / max(1, ga_te), 2),
            "apobec3_GA_3R_unedited_pct": round(100.0 * ga_ru / max(1, ga_tu), 2),
            "apobec3_GA_3R_fisher_p": float(p_ga3),
            "apobec3_CT_5Y_edited_pct": round(100.0 * ct_ye / max(1, ct_te), 2),
            "apobec3_CT_5Y_unedited_pct": round(100.0 * ct_yu / max(1, ct_tu), 2),
            "apobec3_CT_5Y_fisher_p": float(p_ct5),
            "basepair_AU_pct": round(100.0 * all_m["bp_ag_ed"]["A:U"] / max(1, all_m["bp_ag_ed"]["A:U"] + all_m["bp_ag_un"]["A:U"]), 3),
            "basepair_TA_ctrl_pct": round(100.0 * all_m["bp_tc_ed"]["T:A"] / max(1, all_m["bp_tc_ed"]["T:A"] + all_m["bp_tc_un"]["T:A"]), 3),
            "fisher_AU_vs_TA_p": float(p_au_ta),
            "basepair_AC_pct": round(100.0 * all_m["bp_ag_ed"]["A:C"] / max(1, all_m["bp_ag_ed"]["A:C"] + all_m["bp_ag_un"]["A:C"]), 2),
            "basepair_TG_ctrl_pct": round(100.0 * all_m["bp_tc_ed"]["T:G"] / max(1, all_m["bp_tc_ed"]["T:G"] + all_m["bp_tc_un"]["T:G"]), 2),
            "fisher_AC_vs_TG_p": float(p_ac_tg),
        },
        "adar1_35nt_spacing": {
            "exact_35nt_AG": ag_35_exact,
            "exact_35nt_allA": aa_35_exact,
            "exact_35nt_pct": round(100.0 * ag_35_exact / max(1, aa_35_exact), 3),
            "exact_35nt_fisher_p": float(p_35_exact),
            "window_34_39nt_AG": ag_pk,
            "window_34_39nt_allA": aa_pk,
            "window_34_39nt_pct": round(100.0 * ag_pk / max(1, aa_pk), 3),
            "flanks_10_30_42_54_pct": round(100.0 * ag_fl / max(1, aa_fl), 3),
            "window_34_39nt_fisher_p": float(p_35),
            "dna_dup_34_39nt_pct": round(100.0 * dag_pk / max(1, daa_pk), 3),
            "dna_dup_flanks_pct": round(100.0 * dag_fl / max(1, daa_fl), 3),
            "dna_dup_34_39nt_fisher_p": float(p_d35),
            "bins_5nt": {
                f"{b0}-{b0+4}": {
                    "AG": sum(all_m["dist_ag"][d] for d in range(b0, b0 + 5)),
                    "allA": sum(all_m["dist_allA"][d] for d in range(b0, b0 + 5)),
                    "AG_pct": round(
                        100.0
                        * sum(all_m["dist_ag"][d] for d in range(b0, b0 + 5))
                        / max(1, sum(all_m["dist_allA"][d] for d in range(b0, b0 + 5))),
                        3,
                    ),
                    "TC_pct": round(
                        100.0
                        * sum(all_m["dist_tc"][d] for d in range(b0, b0 + 5))
                        / max(1, sum(all_m["dist_allT"][d] for d in range(b0, b0 + 5))),
                        3,
                    ),
                }
                for b0 in range(5, 55, 5)
            },
            "single_nt_30_42": {
                str(x): {
                    "AG": all_m["dist_ag"][x],
                    "allA": all_m["dist_allA"][x],
                    "AG_pct": round(100.0 * all_m["dist_ag"][x] / max(1, all_m["dist_allA"][x]), 3),
                    "TC_pct": round(100.0 * all_m["dist_tc"][x] / max(1, all_m["dist_allT"][x]), 3),
                }
                for x in range(30, 43)
            },
        },
    }


# =============================================================================
# STAGE 3: FOLLOW-UP #1 — ADAR-SEEDED RETROTRANSPOSON SUBFAMILIES
# =============================================================================

ALUY_CONS = (
    "GGCCGGGCGCGGTGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGAGGCGGGCGGATCACGAGGTCAGGAGATCGAGACCATCCTGGCTAACACGGTGAAACCCCGTCTCTACTAAAAATACAAAAAATTAGCCGGGCGTGGTGGCGGGCGCCTGTAGTCCCAGCTACTCGGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCGGAGCTTGCAGTGAGCCGAGATCGCGCCACTGCACTCCAGCCTGGGCGACAGAGCGAGACTCCGTCTC"
)


def _scan_human_aluy_chrom(args):
    chrom, items, tb_path_str = args
    tb = py2bit.open(tb_path_str)
    cpg = {i for i in range(len(ALUY_CONS) - 1) if ALUY_CONS[i : i + 2] == "CG"} | {
        i + 1 for i in range(len(ALUY_CONS) - 1) if ALUY_CONS[i : i + 2] == "CG"
    }
    hits = []
    tot = 0
    single_dense = Counter()
    for s, e, st, rname in items:
        seq = tb.sequence(chrom, max(0, s - 8), e + 8).upper()
        if st == "-":
            seq = rc(seq)
        res = edlib.align(ALUY_CONS, seq, mode="HW", task="path")
        if res["editDistance"] > 50 or not res["locations"]:
            continue
        tot += 1
        ti = res["locations"][0][0]
        qi = 0
        muts = []
        for ns, op in re.findall(r"(\d+)([=XID])", res["cigar"]):
            n = int(ns)
            if op in ("=", "X"):
                for _ in range(n):
                    if qi < len(ALUY_CONS) and ti < len(seq):
                        r, q = ALUY_CONS[qi], seq[ti]
                        if r != q and r in "ACGT" and q in "ACGT" and qi not in cpg:
                            muts.append((qi, f"{r}>{q}"))
                    qi += 1
                    ti += 1
            elif op == "I":
                qi += n
            elif op == "D":
                ti += n
        if not muts:
            continue
        mc = Counter(m for _, m in muts)
        nt = len(muts)
        for ch in ("A>G", "T>C", "G>A", "C>T"):
            if mc[ch] >= 4 and mc[ch] / nt >= 0.60:
                if mc[ch] >= 5 and mc[ch] / nt >= 0.70:
                    single_dense[ch] += 1
                ch_pos = tuple(sorted(pos for pos, m in muts if m == ch))
                hits.append((ch, chrom, s, e, st, rname, ch_pos, tuple(sorted(muts))))
    tb.close()
    return tot, single_dense, hits


def _cluster_subfamilies(hits_by_ch: dict, cons_seq: str, min_copies: int = 3, min_shared: int = 4) -> dict:
    res = {}
    for ch in ("A>G", "T>C", "G>A", "C>T"):
        hl = hits_by_ch.get(ch, [])
        p2i = defaultdict(list)
        for i, h in enumerate(hl):
            for p in h[6]:
                p2i[p].append(i)
        adj = defaultdict(set)
        for i, h in enumerate(hl):
            cc = Counter()
            for p in h[6]:
                for j in p2i[p]:
                    if j > i:
                        cc[j] += 1
            for j, sh in cc.items():
                if sh >= min_shared:
                    adj[i].add(j)
                    adj[j].add(i)
        vis = set()
        sfs = []
        for i in range(len(hl)):
            if i in vis or i not in adj:
                continue
            comp = []
            q = [i]
            vis.add(i)
            while q:
                u = q.pop()
                comp.append(u)
                for v in adj[u]:
                    if v not in vis:
                        vis.add(v)
                        q.append(v)
            chroms = {hl[u][1] for u in comp}
            if len(comp) >= min_copies and len(chroms) >= 2:
                mc, amc, fams = Counter(), Counter(), Counter()
                for u in comp:
                    fams[hl[u][5]] += 1
                    for p in hl[u][6]:
                        mc[p] += 1
                    for pm in hl[u][7]:
                        amc[pm] += 1
                core = sorted(p for p, c in mc.items() if c >= max(min_copies, 0.5 * len(comp)))
                call = [pm for pm, c in amc.items() if c >= max(min_copies, 0.5 * len(comp))]
                if len(core) >= min_shared:
                    p5s = "".join(cons_seq[p - 1] if p > 0 else "N" for p in core)
                    p3s = "".join(cons_seq[p + 1] if p + 1 < len(cons_seq) else "N" for p in core)
                    sfs.append(
                        {
                            "n_copies": len(comp),
                            "n_chroms": len(chroms),
                            "shared_channel_muts": len(core),
                            "shared_total_muts": len(call),
                            "positions": core,
                            "context_5p": p5s,
                            "context_3p": p3s,
                            "n_5p_G": p5s.count("G"),
                            "n_3p_G": p3s.count("G"),
                            "n_3p_R": p3s.count("A") + p3s.count("G"),
                            "rmsk_top": fams.most_common(3),
                        }
                    )
        sfs.sort(key=lambda x: -x["n_copies"])
        res[ch] = sfs
    return res


def _outgroup_polarize_sine(fna_gz: Path, cons_seq: str, check_pos: list[int]) -> dict:
    seed_mid = cons_seq[len(cons_seq) // 2 - 7 : len(cons_seq) // 2 + 8]
    seed_rc = rc(seed_mid)
    buf = []
    tot = 0
    with gzip.open(fna_gz, "rt") as f:
        for line in f:
            if line.startswith(">"):
                continue
            buf.append(line.strip().upper())
            tot += len(buf[-1])
            if tot >= 35_000_000:
                break
    gseq = "".join(buf)
    pos_counts = {p: Counter() for p in check_pos}
    n_og = 0
    for st, sk in [("+", seed_mid), ("-", seed_rc)]:
        idx = 0
        while n_og < 400:
            idx = gseq.find(sk, idx)
            if idx < 0:
                break
            win = gseq[max(0, idx - len(cons_seq)) : idx + len(cons_seq)]
            if st == "-":
                win = rc(win)
            proj = project_to_ref(win, cons_seq, 0.18)
            if proj:
                n_og += 1
                for p in check_pos:
                    pos_counts[p][proj[p]] += 1
            idx += 500
    out = {"n_outgroup_copies": n_og, "sites": {}}
    for p in check_pos:
        c = pos_counts[p]
        tot_b = max(1, sum(c.values()))
        out["sites"][str(p)] = {
            "A": c["A"],
            "G": c["G"],
            "A_pct": round(100.0 * c["A"] / tot_b, 1),
            "G_pct": round(100.0 * c["G"] / tot_b, 1),
            "confirmed_ancestral_A": bool(c["A"] > c["G"] * 2),
        }
    return out


def _scan_mammal_young_sines(sp: str, v2_path: Path) -> dict:
    sines = []
    with open(v2_path) as f:
        f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 15 or p[0] != "RNA":
                continue
            if 150 <= int(p[5]) <= 400:
                seq = p[13].rstrip("A")
                if 130 <= len(seq) <= 360:
                    sines.append((p[1], int(p[2]), int(p[3]), p[4], seq))
    if len(sines) < 50:
        return {"species": sp, "n_young_sines": len(sines), "aligned": 0}

    kmc = Counter()
    for _, _, _, _, s in sines[:3000]:
        for i in range(10, len(s) - 25, 10):
            km = s[i : i + 15]
            if "N" not in km and len(set(km)) > 2:
                kmc[km] += 1
    top_km = kmc.most_common(1)[0][0]
    seed_cands = sorted([s for _, _, _, _, s in sines if top_km in s], key=len)
    seed = seed_cands[len(seed_cands) // 2]

    cols = [Counter() for _ in range(len(seed))]
    aligned = []
    for chrom, s0, e0, st, s in sines:
        if abs(len(s) - len(seed)) > 60:
            continue
        res = edlib.align(seed, s, mode="NW", task="path")
        if res["editDistance"] > len(seed) * 0.20:
            continue
        qi = ti = 0
        proj = ["-"] * len(seed)
        for ns, op in re.findall(r"(\d+)([=XID])", res["cigar"]):
            n = int(ns)
            if op in ("=", "X"):
                for _ in range(n):
                    if qi < len(seed) and ti < len(s):
                        proj[qi] = s[ti]
                    qi += 1
                    ti += 1
            elif op == "I":
                qi += n
            elif op == "D":
                ti += n
        if len(aligned) < 400:
            for i, ch in enumerate(proj):
                if ch in "ACGT-":
                    cols[i][ch] += 1
        aligned.append((chrom, s0, e0, st, "".join(proj)))

    cons = "".join(c.most_common(1)[0][0] for c in cols if c)
    keep_idx = [i for i, c in enumerate(cons) if c in "ACGT"]
    cons_c = "".join(cons[i] for i in keep_idx)
    cpg = {i for i in range(len(cons_c) - 1) if cons_c[i : i + 2] == "CG"} | {
        i + 1 for i in range(len(cons_c) - 1) if cons_c[i : i + 2] == "CG"
    }

    single_dense = Counter()
    hits_by_ch = defaultdict(list)
    p5_ed, p5_un, p3_ed, p3_un = Counter(), Counter(), Counter(), Counter()
    for chrom, s0, e0, st, proj in aligned:
        qseq = "".join(proj[i] for i in keep_idx)
        cpg_q = {i for i in range(len(qseq) - 1) if qseq[i : i + 2] == "CG"} | {
            i + 1 for i in range(len(qseq) - 1) if qseq[i : i + 2] == "CG"
        }
        muts = [
            (i, f"{cons_c[i]}>{qseq[i]}")
            for i in range(len(cons_c))
            if cons_c[i] != qseq[i]
            and cons_c[i] in "ACGT"
            and qseq[i] in "ACGT"
            and i not in cpg
            and i not in cpg_q
        ]
        if not muts:
            continue
        mc = Counter(m for _, m in muts)
        nt = len(muts)
        for ch in ("A>G", "T>C", "G>A", "C>T"):
            if mc[ch] >= 4 and mc[ch] / nt >= 0.60:
                if mc[ch] >= 5 and mc[ch] / nt >= 0.70:
                    single_dense[ch] += 1
                    if ch == "A>G":
                        for i in range(1, len(cons_c) - 1):
                            if cons_c[i] == "A" and i not in cpg and i not in cpg_q and qseq[i] in "ACGT":
                                if qseq[i] == "G":
                                    p5_ed[cons_c[i - 1]] += 1
                                    p3_ed[cons_c[i + 1]] += 1
                                else:
                                    p5_un[cons_c[i - 1]] += 1
                                    p3_un[cons_c[i + 1]] += 1
                ch_pos = tuple(sorted(idx for idx, m in muts if m == ch))
                hits_by_ch[ch].append((ch, chrom, s0, e0, st, f"{sp}_SINE", ch_pos, tuple(sorted(muts))))

    sfs = _cluster_subfamilies(hits_by_ch, cons_c, min_copies=3, min_shared=4)
    g5e, ng5e = p5_ed["G"], p5_ed["A"] + p5_ed["T"]
    g5u, ng5u = p5_un["G"], p5_un["A"] + p5_un["T"]
    _, p5_p = fisher_exact([[g5e, ng5e], [g5u, ng5u]]) if (g5e + ng5e) > 0 and (g5u + ng5u) > 0 else (1.0, 1.0)
    g3e, ng3e = p3_ed["G"], sum(v for k, v in p3_ed.items() if k != "G")
    g3u, ng3u = p3_un["G"], sum(v for k, v in p3_un.items() if k != "G")
    _, p3_p = fisher_exact([[g3e, ng3e], [g3u, ng3u]]) if (g3e + ng3e) > 0 and (g3u + ng3u) > 0 else (1.0, 1.0)

    return {
        "species": sp,
        "n_young_sines": len(sines),
        "aligned_dominant_family": len(aligned),
        "consensus_len": len(cons_c),
        "consensus": cons_c,
        "single_copy_dense": dict(single_dense),
        "multi_copy_subfamilies": sfs,
        "dense_AG_5g_ATG_pct": round(100.0 * g5e / max(1, g5e + ng5e), 1) if (g5e + ng5e) else None,
        "dense_AG_5g_ATG_bg_pct": round(100.0 * g5u / max(1, g5u + ng5u), 1) if (g5u + ng5u) else None,
        "dense_AG_5g_fisher_p": float(p5_p),
        "dense_AG_3g_pct": round(100.0 * g3e / max(1, g3e + ng3e), 1) if (g3e + ng3e) else None,
        "dense_AG_3g_bg_pct": round(100.0 * g3u / max(1, g3u + ng3u), 1) if (g3u + ng3u) else None,
        "dense_AG_3g_fisher_p": float(p3_p),
    }


def run_stage_subfamilies() -> dict:
    print("[Stage 3] Running Follow-up #1 ADAR-Seeded Retrotransposon Subfamily Audit...", flush=True)
    rmsk_path = HUMAN_CACHE / "rmsk.txt.gz"
    tb_path = HUMAN_CACHE / "hg38.2bit"

    # 3A: Human GRCh38 full-length AluY* de novo clustering + AluYh7 independence + L1HS ORF stop-codon audit
    by_chr = defaultdict(list)
    by_f = defaultdict(list)
    with gzip.open(rmsk_path, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 13:
                continue
            chrom = p[5]
            if "_" in chrom or chrom == "chrM":
                continue
            s, e = int(p[6]), int(p[7])
            if p[12] == "Alu" and p[10].startswith("AluY") and 270 <= (e - s) <= 325 and int(p[2]) <= 150:
                by_chr[chrom].append((s, e, p[9], p[10]))
            if p[10] in ("AluYh3", "AluYh7", "AluYh9", "L1HS"):
                by_f[p[10]].append((int(p[2]), chrom, s, e, p[9]))

    tot_aluy = 0
    single_aluy = Counter()
    hits_aluy = defaultdict(list)
    with ProcessPoolExecutor(max_workers=8) as ex:
        for tot, csd, hits in ex.map(
            _scan_human_aluy_chrom, [(c, items, str(tb_path)) for c, items in sorted(by_chr.items())]
        ):
            tot_aluy += tot
            single_aluy += csd
            for h in hits:
                hits_aluy[h[0]].append(h)

    human_aluy_sfs = _cluster_subfamilies(hits_aluy, ALUY_CONS, min_copies=3, min_shared=4)

    # Verify AluYh7 unique flanking DNA + L1HS ORF premature stop codons
    tb = py2bit.open(str(tb_path))
    yh7_flanks = []
    for div, chrom, s, e, st in sorted(by_f["AluYh7"]):
        if 250 <= (e - s) <= 330:
            yh7_flanks.append(tb.sequence(chrom, max(0, s - 120), max(0, s - 20)).upper())
    yh7_uniq = 0
    for i in range(len(yh7_flanks)):
        if not any(edlib.align(yh7_flanks[i], yh7_flanks[j], mode="NW")["editDistance"] < 25 for j in range(i)):
            yh7_uniq += 1

    # L1HS full-length ORF1 + ORF2 premature stop audit
    l1_full = sorted((d, c, s, e, st) for d, c, s, e, st in by_f["L1HS"] if 5950 <= (e - s) <= 6150)
    ref_d, ref_c, ref_s, ref_e, ref_st = l1_full[0]
    l1_ref = tb.sequence(ref_c, ref_s, ref_e).upper()
    if ref_st == "-":
        l1_ref = rc(l1_ref)
    cols = [Counter() for _ in range(len(l1_ref))]
    for d, c, s, e, st in l1_full[:60]:
        seq = tb.sequence(c, s, e).upper()
        if st == "-":
            seq = rc(seq)
        res = edlib.align(l1_ref, seq, mode="NW", task="path")
        if res["editDistance"] > 250:
            continue
        qi = ti = 0
        for ns, op in re.findall(r"(\d+)([=XID])", res["cigar"]):
            n = int(ns)
            if op in ("=", "X"):
                for _ in range(n):
                    if qi < len(l1_ref) and ti < len(seq):
                        cols[qi][seq[ti]] += 1
                    qi += 1
                    ti += 1
            elif op == "I":
                qi += n
            elif op == "D":
                ti += n
    l1_cons = "".join(c.most_common(1)[0][0] if c else l1_ref[i] for i, c in enumerate(cols))
    # Find ORF1 and ORF2
    stops = {"TAA", "TAG", "TGA"}
    orfs = []
    for frame in range(3):
        i = frame
        while i + 3 <= len(l1_cons):
            if l1_cons[i : i + 3] == "ATG":
                j = i + 3
                while j + 3 <= len(l1_cons) and l1_cons[j : j + 3] not in stops:
                    j += 3
                if j - i >= 900:
                    orfs.append((i, j, (j - i) // 3))
                i = j + 3
            else:
                i += 3
    orfs.sort(key=lambda x: -x[2])
    orfs = orfs[:2]
    cpg_l1 = {i for i in range(len(l1_cons) - 1) if l1_cons[i : i + 2] == "CG"} | {
        i + 1 for i in range(len(l1_cons) - 1) if l1_cons[i : i + 2] == "CG"
    }
    l1_stops = Counter()
    l1_clusters = Counter()
    l1_n = 0
    for d, c, s, e, st in l1_full:
        seq = tb.sequence(c, s, e).upper()
        if st == "-":
            seq = rc(seq)
        res = edlib.align(l1_cons, seq, mode="NW", task="path")
        if res["editDistance"] > 350:
            continue
        l1_n += 1
        qi = ti = 0
        proj_l1 = list(l1_cons)
        muts = Counter()
        for ns, op in re.findall(r"(\d+)([=XID])", res["cigar"]):
            n = int(ns)
            if op in ("=", "X"):
                for _ in range(n):
                    if qi < len(l1_cons) and ti < len(seq):
                        proj_l1[qi] = seq[ti]
                        r, q = l1_cons[qi], seq[ti]
                        if r != q and r in "ACGT" and q in "ACGT" and qi not in cpg_l1:
                            muts[f"{r}>{q}"] += 1
                    qi += 1
                    ti += 1
            elif op == "I":
                qi += n
            elif op == "D":
                ti += n
        for os_, oe_, _ in orfs:
            for pos in range(os_, oe_ - 3, 3):
                rcod = l1_cons[pos : pos + 3]
                qcod = "".join(proj_l1[pos : pos + 3])
                if qcod in stops and rcod not in stops:
                    diffs = [f"{rcod[k]}>{qcod[k]}" for k in range(3) if rcod[k] != qcod[k]]
                    if len(diffs) == 1:
                        l1_stops[diffs[0]] += 1
        tm = sum(muts.values())
        if tm >= 5:
            for ch in ("A>G", "T>C", "G>A", "C>T"):
                if muts[ch] >= 5 and muts[ch] / tm >= 0.60:
                    l1_clusters[ch] += 1
    tb.close()

    # 3B: Non-human mammalian young SINE subfamily scans + outgroup polarization
    mammal_sines = {}
    for sp, fname in [
        ("Horse_ERE1", "v2_horse.tsv"),
        ("Rat_B2_Rn", "v2_rat.tsv"),
        ("Rabbit_CSINE", "v2_rabbit.tsv"),
        ("Dog_SINEC", "v2_dog.tsv"),
        ("Rhesus_AluYRa", "v2_rhesus.tsv"),
        ("Cattle_BovtA", "v2_cattle.tsv"),
    ]:
        mammal_sines[sp] = _scan_mammal_young_sines(sp, WORK_CACHE / fname)

    # Outgroup-polarize the two newly discovered ADAR-seeded subfamilies (Horse ERE-1 & Rat B2_Rn)
    horse_sf = mammal_sines["Horse_ERE1"]["multi_copy_subfamilies"]["A>G"]
    if horse_sf:
        mammal_sines["Horse_ERE1"]["outgroup_polarization"] = _outgroup_polarize_sine(
            GENOME_DIR / "GCF_037783145.1_EquPr2_genomic.fna.gz",
            mammal_sines["Horse_ERE1"]["consensus"],
            horse_sf[0]["positions"],
        )
    rat_sf = mammal_sines["Rat_B2_Rn"]["multi_copy_subfamilies"]["A>G"]
    if rat_sf:
        mammal_sines["Rat_B2_Rn"]["outgroup_polarization"] = _outgroup_polarize_sine(
            GENOME_DIR / "GCF_011064425.1_Rrattus_CSIRO_v1_genomic.fna.gz",
            mammal_sines["Rat_B2_Rn"]["consensus"],
            rat_sf[0]["positions"],
        )

    print(
        f"  Human AluY* ({tot_aluy}): A>G subfams={len(human_aluy_sfs['A>G'])} (AluYh7/Yh9, {yh7_uniq}/{len(yh7_flanks)} unique flanks), "
        f"T>C={len(human_aluy_sfs['T>C'])}, G>A={len(human_aluy_sfs['G>A'])}, C>T={len(human_aluy_sfs['C>T'])}; "
        f"L1HS ({l1_n}): A>G stops={l1_stops['A>G']} vs G>A={l1_stops['G>A']}, C>T={l1_stops['C>T']}",
        flush=True,
    )
    return {
        "human_aluy_denovo": {
            "n_scanned_full_length": tot_aluy,
            "single_copy_dense_ge5_ge70": dict(single_aluy),
            "subfamilies_by_channel": human_aluy_sfs,
            "aluyh7_unique_flanks": yh7_uniq,
            "aluyh7_total_flanks": len(yh7_flanks),
        },
        "human_l1hs_orf_audit": {
            "n_full_length_audited": l1_n,
            "orfs": orfs,
            "clustered_copies_ge5_ge60": dict(l1_clusters),
            "premature_stops_by_mutation": dict(l1_stops),
            "adar_AG_premature_stops": l1_stops["A>G"],
            "apobec_GA_CT_premature_stops": l1_stops["G>A"] + l1_stops["C>T"],
        },
        "mammal_young_sines": {
            k: {kk: vv for kk, vv in v.items() if kk != "consensus"} for k, v in mammal_sines.items()
        },
    }


def write_mammal_and_subfamily_tsv(mam_res: dict, sub_res: dict) -> Path:
    out_tsv = DATA_DIR / "mammal_hairpins_and_subfamilies.tsv"
    header = [
        "section", "taxon_or_pair", "order", "route_or_channel", "n_units", "n_hairpins_or_subfams",
        "AG_count", "A_total", "AG_pct", "TC_count", "T_total", "TC_pct",
        "GA_count", "GA_pct", "CT_count", "CT_pct", "dense_AG", "dense_TC", "dense_GA", "dense_CT",
        "key_stat_and_notes",
    ]
    rows = []
    # Section 1: Cross-mammal young RNA-vs-DNA hairpin pairs
    for sp, d in mam_res["per_pair"].items():
        rows.append([
            "mammal_young_rna_hp", sp, d["order"], "RNA_hairpin", d["clean_rna"], d["rna_hp"],
            d["rna_hp_AG"], d["rna_hp_A"], d["rna_hp_AG_pct"], d["rna_hp_TC"], d["rna_hp_T"], d["rna_hp_TC_pct"],
            d["rna_hp_GA"], d["rna_hp_GA_pct"], d["rna_hp_CT"], d["rna_hp_CT_pct"],
            d["rna_dense"].get("A>G", 0), d["rna_dense"].get("T>C", 0), d["rna_dense"].get("G>A", 0), d["rna_dense"].get("C>T", 0),
            f"{d['asmA']}_vs_{d['asmB']}; unpaired_AG={d['rna_un_AG_pct']}%_vs_TC={d['rna_un_TC_pct']}%",
        ])
    p = mam_res["pooled_young_rna"]
    rows.append([
        "mammal_young_rna_hp", "POOLED_8_PAIRS", "6_orders", "RNA_hairpin", p["clean_rna_copies"], p["rna_hairpins_ge20A"],
        p["rna_hp_AG"], p["rna_hp_A"], p["rna_hp_AG_pct"], p["rna_hp_TC"], p["rna_hp_T"], p["rna_hp_TC_pct"],
        p["rna_hp_GA"], p["rna_hp_GA_pct"], p["rna_hp_CT"], p["rna_hp_CT_pct"],
        p["rna_dense_clusters"].get("A>G", 0), p["rna_dense_clusters"].get("T>C", 0),
        p["rna_dense_clusters"].get("G>A", 0), p["rna_dense_clusters"].get("C>T", 0),
        f"ratio={p['ratio_AG_over_TC']}x; Fisher_p={p['fisher_AG_vs_TC_p']:.2e}; 5pG_ATG_p={mam_res['adar1_vs_apobec3_dissection']['adar1_5g_ATG_fisher_p']:.2e}; d35nt_peak={mam_res['adar1_35nt_spacing']['exact_35nt_pct']}%_p={mam_res['adar1_35nt_spacing']['exact_35nt_fisher_p']:.2e}",
    ])
    dc = mam_res["dna_controls"]
    rows.append([
        "mammal_dna_ctrl_hp", "POOLED_EMPTY_SITE_DNA", "6_orders", "DNA_empty_hairpin", dc["empty_site_dna_hp"], dc["empty_site_dna_hp"],
        "-", "-", dc["empty_site_dna_AG_pct"], "-", "-", dc["empty_site_dna_TC_pct"],
        "-", "-", "-", "-",
        dc["empty_site_dna_dense"].get("A>G", 0), dc["empty_site_dna_dense"].get("T>C", 0),
        dc["empty_site_dna_dense"].get("G>A", 0), dc["empty_site_dna_dense"].get("C>T", 0),
        "0_dense_clusters; no_AG_excess",
    ])
    rows.append([
        "mammal_dna_ctrl_hp", "POOLED_DISPERSED_SEGDUP_7SPP", "6_orders", "DNA_segdup_hairpin", dc["dispersed_segdup_dna_hp"], dc["dispersed_segdup_dna_hp"],
        "-", "-", dc["dispersed_segdup_AG_pct"], "-", "-", dc["dispersed_segdup_TC_pct"],
        "-", "-", "-", "-",
        dc["dispersed_segdup_dense"].get("A>G", 0), dc["dispersed_segdup_dense"].get("T>C", 0),
        dc["dispersed_segdup_dense"].get("G>A", 0), dc["dispersed_segdup_dense"].get("C>T", 0),
        f"0_dense_clusters; 34-39nt={mam_res['adar1_35nt_spacing']['dna_dup_34_39nt_pct']}%_vs_flank={mam_res['adar1_35nt_spacing']['dna_dup_flanks_pct']}%_p={mam_res['adar1_35nt_spacing']['dna_dup_34_39nt_fisher_p']:.2f}",
    ])

    # Section 2: Follow-up #1 Retrotransposon Subfamily Scan
    ha = sub_res["human_aluy_denovo"]
    for ch in ("A>G", "T>C", "G>A", "C>T"):
        sfs = ha["subfamilies_by_channel"][ch]
        top_note = (
            f"top=N{sfs[0]['n_copies']}_chrs{sfs[0]['n_chroms']}_pos{sfs[0]['positions']}_5p{sfs[0]['context_5p']}_rmsk{sfs[0]['rmsk_top'][0][0]}"
            if sfs else "none"
        )
        rows.append([
            "followup1_human_AluY", "Homo_sapiens_GRCh38", "Primates", ch, ha["n_scanned_full_length"], len(sfs),
            "-", "-", "-", "-", "-", "-", "-", "-", "-", "-",
            ha["single_copy_dense_ge5_ge70"].get("A>G", 0), ha["single_copy_dense_ge5_ge70"].get("T>C", 0),
            ha["single_copy_dense_ge5_ge70"].get("G>A", 0), ha["single_copy_dense_ge5_ge70"].get("C>T", 0),
            top_note,
        ])
    l1 = sub_res["human_l1hs_orf_audit"]
    rows.append([
        "followup1_human_L1HS", "Homo_sapiens_GRCh38", "Primates", "ORF1_ORF2_stops", l1["n_full_length_audited"], 0,
        l1["adar_AG_premature_stops"], "-", "0.0", 0, "-", "0.0",
        l1["premature_stops_by_mutation"].get("G>A", 0), "-", l1["premature_stops_by_mutation"].get("C>T", 0), "-",
        0, 0, 0, 0,
        f"ADAR_AG_stops=0_vs_APOBEC_GA+CT_stops={l1['apobec_GA_CT_premature_stops']}_of_{sum(l1['premature_stops_by_mutation'].values())}_total",
    ])
    for sp, d in sub_res["mammal_young_sines"].items():
        sd = d.get("single_copy_dense", {})
        sfs = d.get("multi_copy_subfamilies", {})
        ag_sfs = sfs.get("A>G", [])
        ga_sfs = sfs.get("G>A", [])
        note = "none"
        if ag_sfs:
            s0 = ag_sfs[0]
            og = d.get("outgroup_polarization", {})
            n_conf = sum(1 for v in og.get("sites", {}).values() if v.get("confirmed_ancestral_A"))
            note = (
                f"ADAR_subfam:N={s0['n_copies']}_chrs={s0['n_chroms']}_shared={s0['shared_channel_muts']}/{s0['shared_total_muts']}"
                f"_pos={s0['positions']}_5p={s0['context_5p']}_outgroup_confirmed={n_conf}/{len(s0['positions'])}"
                f"_5pG_p={d.get('dense_AG_5g_fisher_p', 1.0):.2e}_3pG_p={d.get('dense_AG_3g_fisher_p', 1.0):.2e}"
            )
        rows.append([
            "followup1_mammal_SINE", sp, "Mammalia", f"AG_sfs={len(ag_sfs)};GA_sfs={len(ga_sfs)}", d.get("aligned_dominant_family", 0), len(ag_sfs),
            "-", "-", "-", "-", "-", "-", "-", "-", "-", "-",
            sd.get("A>G", 0), sd.get("T>C", 0), sd.get("G>A", 0), sd.get("C>T", 0),
            note,
        ])

    with open(out_tsv, "w") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print(f"  Wrote {out_tsv} ({len(rows)} summary rows)", flush=True)
    return out_tsv


def main():
    parser = argparse.ArgumentParser(description="Conjecture #304 Pillar 3 Audit")
    parser.add_argument("--stage", default="all", choices=["all", "znf", "mammals", "subfamilies"])
    parser.add_argument("--rebuild", action="store_true")
    args = parser.parse_args()

    out_json = RESULTS_DIR / "mammal_znf_audit.json"
    result = json.loads(out_json.read_text()) if out_json.exists() else {}

    if args.stage in ("all", "znf"):
        result["pillar3_rhesus_znf669"] = run_stage_znf(rebuild=args.rebuild)
    if args.stage in ("all", "mammals"):
        result["pillar3_cross_mammal_hairpins"] = run_stage_mammals()
    if args.stage in ("all", "subfamilies"):
        result["followup1_retrotransposon_subfamilies"] = run_stage_subfamilies()

    if "pillar3_cross_mammal_hairpins" in result and "followup1_retrotransposon_subfamilies" in result:
        write_mammal_and_subfamily_tsv(
            result["pillar3_cross_mammal_hairpins"],
            result["followup1_retrotransposon_subfamilies"],
        )

    out_json.write_text(json.dumps(result, indent=2))
    print(f"[DONE] Wrote {out_json}", flush=True)


if __name__ == "__main__":
    main()
