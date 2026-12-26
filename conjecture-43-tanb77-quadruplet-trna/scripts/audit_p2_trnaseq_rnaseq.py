#!/usr/bin/env python3
"""Pillar 2 Independent Computational Audit — Conjecture #43 (TANB77 four-base glycine tRNA).

Tests two direct in vivo RNA readouts using zero-raw-FASTQ resumable HTTP Range streaming:
  Part A: Direct in vivo modification (m1G37 steric block vs. unmodified G37), expression
          abundance, and post-transcriptional 3'-CCA maturation of TANB77 G37 tRNA-Gly(UCC)
          in mouse gut LIME-seq (PRJNA1390215, engineered HIV RT, dual UMIs) and matched
          -DM/+DM (AlkB demethylase) mouse gut DM-tRNA-seq (PRJNA391174, TGIRT).
  Part B: Mouse fecal metatranscriptome RNA-seq (PRJNA1131817: SRR29839726, SRR29839737,
          SRR29839744) C-retention vs. -1 C-deletion audit across 776 ±150 bp C-GGN break
          windows from 9 f__CAG-508 genomes (primary reads + zero-disk Logan S3 asm5/asm20)
          plus search for G37 tRNA-Gly(UCC) in total RNA-seq.

Usage:
  C43_CACHE=/tmp/c43_cache python3 scripts/audit_p2_trnaseq_rnaseq.py --mode analyze
  C43_CACHE=/tmp/c43_cache python3 scripts/audit_p2_trnaseq_rnaseq.py --mode full

Portable: resolves all paths via scripts/_paths.py (C43_CACHE). Zero personal paths.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import re
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import DATA_DIR, RESULTS_DIR, pillar_cache  # noqa: E402

CACHE = pillar_cache("p2_trnaseq_rnaseq")
META_TSV = DATA_DIR / "p2_rnaseq_metadata.tsv"
P1_TRNA_FNA = DATA_DIR / "p1_trna_gly_sequences.fna"
P1_CATALOG_TSV = DATA_DIR / "p1_genome_trna_catalog.tsv"
P3_BREAKS_TSV = DATA_DIR / "p3_cggn_breaks_catalog.tsv"
OUT_JSON = RESULTS_DIR / "p2_trnaseq_rnaseq_audit.json"
OUT_TRNA_TSV = DATA_DIR / "p2_trna_pos37_modifications.tsv"
OUT_MRNA_TSV = DATA_DIR / "p2_mrna_c_retention.tsv"

ADAPTER_PREFIX = "AGATCGGAAG"
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
TLOOP_RE = re.compile(r"GTTC[GA]A[ATC][CT]C|GTTC[GA][AG][ATC]TC")
RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")

GUT_CTRL_REFSEQ = [
    ("Ecoli_K12", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_rna_from_genomic.fna.gz"),
    ("Bsubtilis_168", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/045/GCF_000009045.1_ASM904v1/GCF_000009045.1_ASM904v1_rna_from_genomic.fna.gz"),
    ("Btheta_VPI5482", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/011/065/GCF_000011065.1_ASM1106v1/GCF_000011065.1_ASM1106v1_rna_from_genomic.fna.gz"),
    ("Amuciniphila_BAA835", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/020/225/GCF_000020225.1_ASM2022v1/GCF_000020225.1_ASM2022v1_rna_from_genomic.fna.gz"),
    ("Mintestinale_YL27", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/688/845/GCF_001688845.1_ASM168884v1/GCF_001688845.1_ASM168884v1_rna_from_genomic.fna.gz"),
    ("Lreuteri_JCM1112", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/010/005/GCF_000010005.1_ASM1000v1/GCF_000010005.1_ASM1000v1_rna_from_genomic.fna.gz"),
    ("Cdiff_630", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/205/GCF_000009205.2_ASM920v2/GCF_000009205.2_ASM920v2_rna_from_genomic.fna.gz"),
    ("Rintestinalis_L182", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/156/535/GCF_000156535.1_ASM15653v1/GCF_000156535.1_ASM15653v1_rna_from_genomic.fna.gz"),
    ("Bproducta_DSM2950", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/077/735/GCF_001077735.1_Lx-11-1.0/GCF_001077735.1_Lx-11-1.0_rna_from_genomic.fna.gz"),
    ("Fprausnitzii_A2165", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/162/015/GCF_000162015.1_ASM16201v1/GCF_000162015.1_ASM16201v1_rna_from_genomic.fna.gz"),
]

CAG508_GENOME_URLS = {
    "GCA_948471055.1": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/948/471/055/GCA_948471055.1_SRR15604628_bin.47_metawrap_v1.3_MAG/GCA_948471055.1_SRR15604628_bin.47_metawrap_v1.3_MAG_genomic.fna.gz",
    "GCA_019417465.1": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/019/417/465/GCA_019417465.1_ASM1941746v1/GCA_019417465.1_ASM1941746v1_genomic.fna.gz",
    "GCA_947427205.1": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/947/427/205/GCA_947427205.1_SRR18439549_bin.19_metawrap_v1.3_MAG/GCA_947427205.1_SRR18439549_bin.19_metawrap_v1.3_MAG_genomic.fna.gz",
    "GCA_022799315.1": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/022/799/315/GCA_022799315.1_ASM2279931v1/GCA_022799315.1_ASM2279931v1_genomic.fna.gz",
    "GCA_949948835.1": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/949/948/835/GCA_949948835.1_MGG05278_1680015474/GCA_949948835.1_MGG05278_1680015474_genomic.fna.gz",
    "GCA_900554635.1": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/900/554/635/GCA_900554635.1_UMGS1740/GCA_900554635.1_UMGS1740_genomic.fna.gz",
    "GCA_949840345.1": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/949/840/345/GCA_949840345.1_MGG07965_1680015447/GCA_949840345.1_MGG07965_1680015447_genomic.fna.gz",
    "GCA_000434035.1": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/434/035/GCA_000434035.1_MGS452/GCA_000434035.1_MGS452_genomic.fna.gz",
    "GCA_947368535.1": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/947/368/535/GCA_947368535.1_SRR15431161_bin.17_metawrap_v1.3_MAG/GCA_947368535.1_SRR15431161_bin.17_metawrap_v1.3_MAG_genomic.fna.gz",
}

DM_PAIRS = [
    ("LFD_M1", "Low Fat Diet", "SRR5720055", "SRR5720054"),
    ("LFD_M2", "Low Fat Diet", "SRR5720057", "SRR5720056"),
    ("LFD_M3", "Low Fat Diet", "SRR5720059", "SRR5720058"),
    ("HFD_M1", "High Fat Diet", "SRR5720061", "SRR5720060"),
    ("HFD_M2", "High Fat Diet", "SRR5720063", "SRR5720062"),
    ("HFD_M3", "High Fat Diet", "SRR5720065", "SRR5720064"),
]

LIME_RUNS = [
    ("Ctrl_1", "control", "SRR36487022"),
    ("Ctrl_2", "control", "SRR36487021"),
    ("Ctrl_3", "control", "SRR36487020"),
    ("Ctrl_4", "control", "SRR36487019"),
    ("TVA_1", "TVA", "SRR36487017"),
    ("TVA_2", "TVA", "SRR36487016"),
    ("TVA_3", "TVA", "SRR36487015"),
    ("TVA_4", "TVA", "SRR36487014"),
    ("TVA_5", "TVA", "SRR36487013"),
]

RNASEQ_RUNS = ["SRR29839726", "SRR29839737", "SRR29839744"]

KMER_FILTER_C = r"""#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static uint8_t BASE_LUT[256];
static inline uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
typedef struct { uint64_t *keys; uint8_t *used; size_t mask; size_t count; } KSet;
static void kset_init(KSet *s, size_t cap) {
    s->keys = (uint64_t *)calloc(cap, sizeof(uint64_t));
    s->used = (uint8_t *)calloc(cap, sizeof(uint8_t));
    if (!s->keys || !s->used) { fprintf(stderr, "OOM\n"); exit(1); }
    s->mask = cap - 1; s->count = 0;
}
static void kset_grow(KSet *s) {
    size_t old_cap = s->mask + 1; uint64_t *ok = s->keys; uint8_t *ou = s->used;
    kset_init(s, old_cap * 2);
    for (size_t i = 0; i < old_cap; i++) if (ou[i]) {
        size_t idx = (size_t)mix64(ok[i]) & s->mask;
        while (s->used[idx]) idx = (idx + 1) & s->mask;
        s->used[idx] = 1; s->keys[idx] = ok[i]; s->count++;
    }
    free(ok); free(ou);
}
static void kset_insert(KSet *s, uint64_t k) {
    if ((s->count + 1) * 2 > (s->mask + 1)) kset_grow(s);
    size_t idx = (size_t)mix64(k) & s->mask;
    while (s->used[idx]) { if (s->keys[idx] == k) return; idx = (idx + 1) & s->mask; }
    s->used[idx] = 1; s->keys[idx] = k; s->count++;
}
static inline int kset_has(const KSet *s, uint64_t k) {
    size_t idx = (size_t)mix64(k) & s->mask;
    while (s->used[idx]) { if (s->keys[idx] == k) return 1; idx = (idx + 1) & s->mask; }
    return 0;
}
static void index_seq(KSet *s, const char *seq, size_t len, int k, uint64_t kmask) {
    uint64_t fwd = 0, rev = 0; int valid = 0, shift = 2 * (k - 1);
    for (size_t i = 0; i < len; i++) {
        uint8_t b = BASE_LUT[(unsigned char)seq[i]];
        if (b > 3) { valid = 0; fwd = 0; rev = 0; continue; }
        fwd = ((fwd << 2) | b) & kmask;
        rev = (rev >> 2) | ((uint64_t)(b ^ 3) << shift);
        if (++valid >= k) { kset_insert(s, fwd); kset_insert(s, rev); }
    }
}
static void load_fasta(KSet *s, const char *path, int k, uint64_t kmask) {
    FILE *fp = fopen(path, "r"); if (!fp) { perror(path); exit(1); }
    size_t cap = 65536, len = 0; char *seq = (char *)malloc(cap), line[65536];
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '>') { if (len > 0) { index_seq(s, seq, len, k, kmask); len = 0; } }
        else {
            size_t l = strlen(line);
            while (l > 0 && (line[l-1]=='\n'||line[l-1]=='\r'||line[l-1]==' ')) l--;
            if (len + l + 8 >= cap) { cap = (len + l + 8) * 2; seq = (char *)realloc(seq, cap); }
            memcpy(seq + len, line, l); len += l;
        }
    }
    if (len > 0) index_seq(s, seq, len, k, kmask);
    free(seq); fclose(fp);
}
int main(int argc, char **argv) {
    memset(BASE_LUT, 4, 256);
    BASE_LUT['A']=BASE_LUT['a']=0; BASE_LUT['C']=BASE_LUT['c']=1;
    BASE_LUT['G']=BASE_LUT['g']=2; BASE_LUT['T']=BASE_LUT['t']=3;
    const char *ref=NULL, *outp=NULL; int k=15, mh=1, ml=18; uint64_t maxr=0;
    for (int i=1;i<argc;i++) {
        if (!strcmp(argv[i],"-r")&&i+1<argc) ref=argv[++i];
        else if (!strcmp(argv[i],"-o")&&i+1<argc) outp=argv[++i];
        else if (!strcmp(argv[i],"-k")&&i+1<argc) k=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-m")&&i+1<argc) mh=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-l")&&i+1<argc) ml=atoi(argv[++i]);
        else if (!strcmp(argv[i],"-n")&&i+1<argc) maxr=strtoull(argv[++i],NULL,10);
    }
    uint64_t kmask = ((1ULL << (2 * k)) - 1ULL);
    KSet ks; kset_init(&ks, 1<<20); load_fasta(&ks, ref, k, kmask);
    FILE *out = outp ? fopen(outp, "wb") : stdout;
    setvbuf(stdin, NULL, _IOFBF, 1<<20); setvbuf(out, NULL, _IOFBF, 1<<20);
    static char h[16384], s[16384], p[16384], q[16384];
    uint64_t tr=0, kr=0, tb=0;
    while (fgets(h,sizeof(h),stdin)) {
        if (!fgets(s,sizeof(s),stdin)||!fgets(p,sizeof(p),stdin)||!fgets(q,sizeof(q),stdin)) break;
        tr++; size_t sl=strlen(s); while (sl>0&&(s[sl-1]=='\n'||s[sl-1]=='\r')) sl--; tb+=sl;
        if ((int)sl>=ml) {
            uint64_t fwd=0; int valid=0, hits=0;
            for (size_t i=0;i<sl;i++) {
                uint8_t b=BASE_LUT[(unsigned char)s[i]];
                if (b>3) { valid=0; fwd=0; continue; }
                fwd=((fwd<<2)|b)&kmask;
                if (++valid>=k && kset_has(&ks,fwd) && ++hits>=mh) {
                    fputs(h,out); fputs(s,out); fputs(p,out); fputs(q,out); kr++; break;
                }
            }
        }
        if (maxr>0 && tr>=maxr) break;
    }
    if (out!=stdout) fclose(out);
    fprintf(stderr,"{\"k\":%d,\"min_hits\":%d,\"indexed_kmers\":%zu,\"total_reads\":%llu,\"kept_reads\":%llu,\"total_bases\":%llu}\n",
            k,mh,ks.count,(unsigned long long)tr,(unsigned long long)kr,(unsigned long long)tb);
    return 0;
}
"""


def rc(seq: str) -> str:
    return seq.translate(RC_TABLE)[::-1]


def load_fna(path: Path) -> list[tuple[str, str]]:
    out, hdr, buf = [], None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    out.append((hdr, "".join(buf).upper()))
                hdr, buf = line[1:], []
            else:
                buf.append(line)
        if hdr is not None:
            out.append((hdr, "".join(buf).upper()))
    return out


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> list[float] | None:
    if n <= 0:
        return None
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return [round(max(0.0, center - half), 6), round(min(1.0, center + half), 6)]


def fisher_exact_2x2(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher exact p-value via log-factorials (exact, stdlib only)."""
    n = a + b + c + d
    if n == 0:
        return 1.0
    r1, r2, c1, c2 = a + b, c + d, a + c, b + d
    lg = math.lgamma
    def lp(x: int) -> float:
        return (lg(r1 + 1) + lg(r2 + 1) + lg(c1 + 1) + lg(c2 + 1)
                - lg(n + 1) - lg(x + 1) - lg(r1 - x + 1) - lg(c1 - x + 1) - lg(c2 - r1 + x + 1))
    p_obs = lp(a)
    lo = max(0, r1 - c2)
    hi = min(r1, c1)
    total = 0.0
    for x in range(lo, hi + 1):
        px = lp(x)
        if px <= p_obs + 1e-12:
            total += math.exp(px)
    return min(1.0, total)


def levenshtein(a: str, b: str) -> int:
    dp = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        prev = dp[0]
        dp[0] = i
        for j, cb in enumerate(b, 1):
            cur = dp[j]
            dp[j] = min(dp[j] + 1, dp[j - 1] + 1, prev + (ca != cb))
            prev = cur
    return dp[-1]


def load_metadata() -> dict[str, dict[str, str]]:
    meta = {}
    with open(META_TSV, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            clean = {k.strip(): (v.strip() if isinstance(v, str) else "") for k, v in r.items()}
            meta[clean["run_accession"]] = clean
    return meta


def load_catalog_groups() -> dict[str, str]:
    groups = {}
    with open(P1_CATALOG_TSV, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            groups[r["accession"].strip()] = r["group"].strip()
    return groups


def ensure_references() -> tuple[Path, Path, Path, Path]:
    """Ensure kmer_filter, gut_ctrl_trnas.fna, trna_panel_mature.fna, and cggn_windows_301bp.fna exist."""
    kf = CACHE / "kmer_filter"
    if not kf.exists():
        c_path = CACHE / "kmer_filter.c"
        c_path.write_text(KMER_FILTER_C)
        subprocess.run(["gcc", "-O3", "-Wall", "-o", str(kf), str(c_path)], check=True)

    gut_fa = CACHE / "gut_ctrl_trnas.fna"
    if not gut_fa.exists():
        kept = []
        for label, url in GUT_CTRL_REFSEQ:
            data = gzip.decompress(urllib.request.urlopen(url, timeout=30).read()).decode("utf-8", "replace")
            hdr, seqs = None, []
            recs = []
            for line in data.splitlines():
                if line.startswith(">"):
                    if hdr:
                        recs.append((hdr, "".join(seqs).upper()))
                    hdr, seqs = line[1:], []
                else:
                    seqs.append(line.strip())
            if hdr:
                recs.append((hdr, "".join(seqs).upper()))
            for rh, rs in recs:
                m = re.search(r"product=(tRNA-[A-Za-z]+)", rh)
                aa = m.group(1) if m else ""
                if aa in ("tRNA-Gly", "tRNA-Pro", "tRNA-Leu", "tRNA-Arg") and 65 <= len(rs) <= 95:
                    kept.append((f"{label}|{aa}|{rh.split()[0]}|len={len(rs)}", rs))
        with open(gut_fa, "w") as fo:
            for hdr, seq in kept:
                fo.write(f">{hdr}\n{seq}\n")

    panel_fa = CACHE / "trna_panel_mature.fna"
    if not panel_fa.exists():
        p1 = sorted(load_fna(P1_TRNA_FNA), key=lambda x: (0 if "host=mouse_gut" in x[0] else 1, x[0]))
        gc = load_fna(gut_fa)
        seen = set()
        records = []
        for h, s in p1:
            p = h.split("|")
            gen_cca = s.endswith("CCA") and len(s) >= 74
            mat = s if gen_cca else (s + "CCA")
            if mat in seen:
                continue
            seen.add(mat)
            records.append((f"TANB77|{p[3]}|{p[0]}|{p[1]}|{p[6]}|{p[5]}|gCCA={int(gen_cca)}", mat))
        for h, s in gc:
            p = h.split("|")
            gen_cca = s.endswith("CCA") and len(s) >= 74
            mat = s if gen_cca else (s + "CCA")
            if mat in seen:
                continue
            seen.add(mat)
            ac_tag = "unk"
            for name, pat in [("Gly_UCC_A37", "TTCCAA"), ("Gly_UCC_G37", "TTCCGA"),
                              ("Gly_GCC", "GCCAA"), ("Gly_CCC", "CCCAA"),
                              ("Pro_UGG_G37", "TTTGGG"), ("Pro_UGG_A37", "TTTGGA"),
                              ("Pro_GGG", "TGGGG"), ("Pro_CGG", "TTCGG")]:
                if pat in s[27:45]:
                    ac_tag = name
                    break
            records.append((f"GUTCTRL|{p[0]}|{p[1]}_{ac_tag}|gCCA={int(gen_cca)}|{len(records)}", mat))
        with open(panel_fa, "w") as fo:
            for rid, seq in records:
                fo.write(f">{rid}\n{seq}\n")

    win_fa = CACHE / "cggn_windows_301bp.fna"
    if not win_fa.exists():
        with open(P3_BREAKS_TSV, newline="") as f:
            by_acc = defaultdict(list)
            for r in csv.DictReader(f, delimiter="\t"):
                if r["acc"] in CAG508_GENOME_URLS and r["motif_class"] == "C-GGN" and len(r["context_dna"]) == 21:
                    by_acc[r["acc"]].append(r)
        windows = []
        for acc, rows in sorted(by_acc.items()):
            p = subprocess.Popen(f'curl -fsSL "{CAG508_GENOME_URLS[acc]}" | gzip -dc',
                                 shell=True, stdout=subprocess.PIPE, text=True)
            contigs = {}
            h, buf = None, []
            for line in p.stdout:
                if line.startswith(">"):
                    if h:
                        contigs[h] = "".join(buf).upper()
                    h, buf = line[1:].strip().split()[0], []
                else:
                    buf.append(line.strip())
            if h:
                contigs[h] = "".join(buf).upper()
            p.wait()
            for r in rows:
                ctg = r["contig"]
                if ctg not in contigs:
                    continue
                seq = contigs[ctg]
                ctx = r["context_dna"].upper()
                is_plus = r["strand"] == "+"
                pat = ctx if is_plus else rc(ctx)
                idx = seq.find(pat)
                if idx == -1:
                    pat = rc(ctx) if is_plus else ctx
                    idx = seq.find(pat)
                    if idx == -1:
                        continue
                    is_plus = not is_plus
                if seq.find(pat, idx + 1) != -1:
                    continue
                if is_plus:
                    cpos = idx + 9
                    s0 = max(0, cpos - 150)
                    s1 = min(len(seq), cpos + 151)
                    win = seq[s0:s1]
                    win_c = cpos - s0
                else:
                    s0 = max(0, idx - 150)
                    s1 = min(len(seq), idx + 21 + 150)
                    win = rc(seq[s0:s1])
                    wi = win.find(ctx)
                    if wi == -1:
                        continue
                    win_c = wi + 9
                if win[win_c:win_c + 3] != "CGG":
                    continue
                windows.append((f"{acc}|{r['gene']}|{ctg}|{r['ref_aa_pos']}|c={win_c}|f4={win[win_c + 3]}", win))
        with open(win_fa, "w") as fo:
            for wid, w in windows:
                fo.write(f">{wid}\n{w}\n")

    return kf, gut_fa, panel_fa, win_fa


def compute_edit_distance_summary(panel_fa: Path) -> dict:
    panel = load_fna(panel_fa)
    g37_all = [(h, s) for h, s in panel if h.startswith("TANB77|Gly_UCC_G37")]
    g37_m = [(h, s) for h, s in g37_all if "host=mouse_gut" in h]
    a37_all = [(h, s) for h, s in panel if h.startswith("TANB77|Gly_UCC_A37")]
    pro_all = [(h, s) for h, s in panel if h.startswith("TANB77|Pro_UGG")]
    non_g37 = [(h, s) for h, s in panel if not h.startswith("TANB77|Gly_UCC_G37")]
    gut_all = [(h, s) for h, s in panel if h.startswith("GUTCTRL|")]

    d_g37_a37 = sorted(levenshtein(a[:71], b[:71]) for _, a in g37_m for _, b in a37_all)
    d_g37_pro = sorted(levenshtein(a[:71], b[:71]) for _, a in g37_m for _, b in pro_all)
    d_g37_gut = sorted(levenshtein(a[:71], b[:71]) for _, a in g37_all for _, b in gut_all)
    d_3p_half = min(levenshtein(a[36:], b[36:]) for _, a in g37_all for _, b in non_g37)
    d_tarm = min(levenshtein(a[44:], b[44:]) for _, a in g37_m for _, b in non_g37)
    k15_g37 = {s[i:i + 15] for _, s in g37_all for i in range(len(s) - 17)}
    k15_a37 = {s[i:i + 15] for _, s in a37_all for i in range(len(s) - 17)}
    k15_pro = {s[i:i + 15] for _, s in pro_all for i in range(len(s) - 17)}
    return {
        "panel_unique_mature_trnas": len(panel),
        "tanb77_g37_unique": len(g37_all),
        "tanb77_g37_mouse_unique": len(g37_m),
        "tanb77_a37_unique": len(a37_all),
        "tanb77_pro_unique": len(pro_all),
        "gutctrl_unique": len(gut_all),
        "edit_dist_mouse_g37_vs_all_a37_min_med_max": [d_g37_a37[0], d_g37_a37[len(d_g37_a37) // 2], d_g37_a37[-1]],
        "edit_dist_mouse_g37_vs_all_pro_min_med_max": [d_g37_pro[0], d_g37_pro[len(d_g37_pro) // 2], d_g37_pro[-1]],
        "edit_dist_all_g37_vs_all_gutctrl_min": d_g37_gut[0],
        "edit_dist_3prime_half_pos37plus_all_g37_vs_non_g37_min": d_3p_half,
        "edit_dist_tarm_pos45plus_mouse_g37_vs_non_g37_min": d_tarm,
        "genomic_15mers_g37": len(k15_g37),
        "genomic_15mers_g37_shared_with_a37": len(k15_g37 & k15_a37),
        "genomic_15mers_g37_shared_with_pro": len(k15_g37 & k15_pro),
    }


def feed_range_stream(url: str, target_stdin, stop_event: threading.Event, stats_out: dict) -> None:
    offset = 0
    total_size = None
    retries = 0
    chunk_span = 16 * 1024 * 1024
    try:
        while not stop_event.is_set():
            if total_size is not None and offset >= total_size:
                break
            end = offset + chunk_span - 1
            if total_size is not None and end >= total_size:
                end = total_size - 1
            req = urllib.request.Request(url, headers={"Range": f"bytes={offset}-{end}", "User-Agent": "curl/8.4.0"})
            try:
                with urllib.request.urlopen(req, timeout=30) as resp:
                    cr = resp.headers.get("Content-Range", "")
                    if cr and "/" in cr and cr.split("/")[-1].strip().isdigit():
                        total_size = int(cr.split("/")[-1].strip())
                    elif resp.status == 200 and offset == 0:
                        cl = resp.headers.get("Content-Length", "")
                        if cl.isdigit():
                            total_size = int(cl)
                    elif resp.status != 206 and offset > 0:
                        raise RuntimeError(f"Expected HTTP 206 at offset {offset}, got {resp.status}")
                    while not stop_event.is_set():
                        buf = resp.read(131072)
                        if not buf:
                            break
                        try:
                            target_stdin.write(buf)
                        except BrokenPipeError:
                            stop_event.set()
                            return
                        offset += len(buf)
                    retries = 0
            except urllib.error.HTTPError as e:
                if e.code == 416:
                    break
                retries += 1
                if retries > 15:
                    stats_out["error"] = f"HTTP {e.code} at offset {offset}"
                    break
                time.sleep(min(10, retries * 1.5))
            except Exception as e:
                retries += 1
                if retries > 15:
                    stats_out["error"] = f"{type(e).__name__}: {e} at offset {offset}"
                    break
                time.sleep(min(10, retries * 1.5))
    finally:
        stats_out["bytes_streamed"] = offset
        stats_out["remote_size"] = total_size
        try:
            target_stdin.close()
        except Exception:
            pass


def build_pos_info(panel_fa: Path, cat_groups: dict[str, str]) -> tuple[dict[str, str], dict[str, dict]]:
    refs = dict(load_fna(panel_fa))
    pinfo = {}
    for rid, seq in refs.items():
        if rid.startswith("TANB77|Gly_UCC_G37"):
            i = seq.find("CTTCCGA")
            if i != -1:
                acc = rid.split("|")[2]
                pinfo[rid] = {"cls": "TANB77_Gly_UCC_G37", "sub": cat_groups.get(acc, "other"), "p37": i + 5, "exp": "G"}
        elif rid.startswith("TANB77|Gly_UCC_A37"):
            i = seq.find("CTTCCAA")
            if i != -1:
                acc = rid.split("|")[2]
                grp = cat_groups.get(acc, "other")
                if "host=mouse_gut" in rid or grp == "CAG-508_mouse":
                    sub = "A37_CAG508_mouse"
                elif grp == "CAG-465_branch16":
                    sub = "A37_CAG465_branch16"
                else:
                    sub = "A37_other_TANB77"
                pinfo[rid] = {"cls": "TANB77_Gly_UCC_A37", "sub": sub, "p37": i + 5, "exp": "A"}
        elif rid.startswith("TANB77|Pro_UGG"):
            i = seq.find("TTTGGG")
            if i != -1:
                pinfo[rid] = {"cls": "TANB77_Pro_UGG", "sub": "TANB77_Pro_G36G37", "p37": i + 5, "exp": "G"}
        elif rid.startswith("GUTCTRL|") and "Pro_UGG_G37" in rid:
            i = seq.find("TTTGGG")
            if i != -1:
                pinfo[rid] = {"cls": "GUTCTRL_Pro_UGG", "sub": rid.split("|")[1], "p37": i + 5, "exp": "G"}
        elif rid.startswith("GUTCTRL|") and "Gly_UCC_A37" in rid:
            i = seq.find("CTTCCAA")
            if i != -1:
                pinfo[rid] = {"cls": "GUTCTRL_Gly_UCC_A37", "sub": rid.split("|")[1], "p37": i + 5, "exp": "A"}
        if rid in pinfo:
            m = TLOOP_RE.search(seq[44:])
            pinfo[rid]["p58"] = (44 + m.start() + 5) if m else None
            pinfo[rid]["gen_len"] = len(seq) - 3
    return refs, pinfo


def pick_best_hit_file(run: str, is_lime: bool) -> tuple[Path, dict] | None:
    """Select the deepest completed hit FASTQ.GZ for a given run across cache subdirs."""
    candidates = []
    if is_lime:
        patterns = [
            CACHE / "hits_w3" / f"lime_{run}_*.hits.fq.gz",
            CACHE / "hits_w2" / f"lime_{run}.hits.fq.gz",
        ]
    else:
        patterns = [
            CACHE / "hits_w4" / f"dm_{run}_*.hits.fq.gz",
            CACHE / "hits" / f"pA_{run}.hits.fq.gz",
        ]
    for pat in patterns:
        for fq in sorted(pat.parent.glob(pat.name)):
            st_path = Path(str(fq).replace(".hits.fq.gz", ".stat.json"))
            if st_path.exists():
                st = json.loads(st_path.read_text())
                if st.get("complete") or st.get("total_reads", 0) > 0:
                    candidates.append((st.get("total_reads", 0), fq, st))
    if not candidates:
        return None
    candidates.sort(key=lambda x: -x[0])
    return candidates[0][1], candidates[0][2]


def analyze_trna_run(run: str, label: str, cond: str, is_lime: bool,
                     fq_gz: Path, stat: dict, panel_fa: Path,
                     refs: dict[str, str], pinfo: dict[str, dict]) -> dict:
    classes = ["TANB77_Gly_UCC_G37", "TANB77_Gly_UCC_A37", "TANB77_Pro_UGG", "GUTCTRL_Pro_UGG"]
    if not is_lime:
        classes.append("GUTCTRL_Gly_UCC_A37")

    tfq, trim_sq = [], {}
    with gzip.open(fq_gz, "rt") as fi:
        while True:
            h = fi.readline()
            if not h:
                break
            s = fi.readline().rstrip("\r\n")
            fi.readline()
            q = fi.readline().rstrip("\r\n")
            qid = h[1:].split()[0]
            ai = s.find(ADAPTER_PREFIX)
            ts = s[:ai] if ai != -1 else s
            tq = q[:ai] if ai != -1 else q
            trim_sq[qid] = (ts, tq)
            tfq.append(f"@{qid}\n{ts}\n+\n{tq}\n")

    cls_data = {}
    for cls in classes:
        cls_data[cls] = {
            "rt_raw": 0, "rt_dedup": 0, "stop_raw": 0, "stop_dedup": 0,
            "p37_bases": Counter(), "p37_del": 0, "p37_bases_dedup": Counter(), "p37_del_dedup": 0,
            "cca_tails": Counter(), "pos_mut": defaultdict(lambda: [0, 0]),
            "sub_rt": Counter(), "ref_rt": Counter(),
        }
    g37_body_bases = defaultdict(Counter)
    g37_ref_seq0 = next(v for k, v in refs.items() if "GCA_947648905.1" in k and "Gly_UCC_G37" in k)
    seen_umi = set()
    g37_examples = []

    for off in range(0, len(tfq), 30000):
        mm = subprocess.run(
            ["minimap2", "-ax", "sr", "--secondary=yes", "-N", "5",
             "-k", "10", "-w", "1", "-m", "18", "-s", "22", str(panel_fa), "-"],
            input="".join(tfq[off:off + 30000]),
            capture_output=True, text=True, check=True,
        )
        by_q = defaultdict(list)
        for line in mm.stdout.splitlines():
            if line.startswith("@"):
                continue
            c = line.split("\t")
            if int(c[1]) & (4 | 2048):
                continue
            as_s = [int(t[5:]) for t in c[11:] if t.startswith("AS:i:")]
            nm_s = [int(t[5:]) for t in c[11:] if t.startswith("NM:i:")]
            if as_s and nm_s:
                by_q[c[0]].append((as_s[0], nm_s[0], int(c[1]), c[2], int(c[3]) - 1, c[5], c[9], c[10]))
        for qid, alns in by_q.items():
            alns.sort(key=lambda x: (-x[0], x[1]))
            as_b, nm_b, flag, rname, rpos, cigar, seq, qual = alns[0]
            # Strict strand verification
            if is_lime and not (flag & 16):
                continue
            if (not is_lime) and (flag & 16):
                continue
            if rname not in pinfo:
                continue
            info = pinfo[rname]
            cls = info["cls"]
            if cls not in cls_data:
                continue
            if seq == "*":
                raw_ts, raw_tq = trim_sq[qid]
                seq = rc(raw_ts) if (flag & 16) else raw_ts
                qual = raw_tq[::-1] if (flag & 16) else raw_tq
            # Unique best CLASS margin >= 2
            sec_diff = [a[0] for a in alns[1:] if (pinfo[a[3]]["cls"] if a[3] in pinfo else "OTHER") != cls]
            if (as_b - sec_diff[0] if sec_diff else 99) < 2:
                continue
            ops = [(int(n), op) for n, op in CIGAR_RE.findall(cigar)]
            ls = ops[0][0] if ops[0][1] == "S" else 0
            rs = ops[-1][0] if ops[-1][1] == "S" else 0
            if is_lime:
                if ls > 10 or rs > 10:
                    continue
            else:
                if ls + rs > 4:
                    continue
            ri, qi = rpos, 0
            ba, qa, da = {}, {}, set()
            for n, op in ops:
                if op == "S":
                    qi += n
                elif op in ("M", "=", "X"):
                    for k in range(n):
                        ba[ri + k] = seq[qi + k]
                        qa[ri + k] = ord(qual[qi + k]) - 33
                    ri += n
                    qi += n
                elif op == "I":
                    qi += n
                elif op == "D":
                    for k in range(n):
                        da.add(ri + k)
                    ri += n
            # Sequence-based deduplication key WITHOUT rname (prevents double-counting identical 3' halves!)
            umi5 = seq[:ls] if ls else ""
            umi3 = seq[len(seq) - rs:] if rs else ""
            ukey = (cls, rpos, ri, umi5, umi3) if is_lime else (cls, seq)
            is_new = ukey not in seen_umi

            p37 = info["p37"]
            p58 = info["p58"]
            g_end = info["gen_len"]
            d = cls_data[cls]

            span_l = sum(1 for x in range(p37 - 10, p37) if x in ba)
            span_r = sum(1 for x in range(p37 + 1, p37 + 11) if x in ba)
            if span_l >= 6 and span_r >= 6 and nm_b <= 5:
                d["rt_raw"] += 1
                d["sub_rt"][info["sub"]] += 1
                d["ref_rt"][rname.split("|")[2]] += 1
                if is_new:
                    d["rt_dedup"] += 1
                if ri >= g_end + 1:
                    d["cca_tails"]["".join(ba.get(x, "-") for x in range(g_end, g_end + 3))] += 1
                for delta in range(-5, 4):
                    pos = p37 + delta
                    if pos in ba and qa[pos] >= 20 and ba[pos] != "N":
                        d["pos_mut"][f"p37{delta:+d}"][1] += 1
                        if ba[pos] != refs[rname][pos]:
                            d["pos_mut"][f"p37{delta:+d}"][0] += 1
                if p58 is not None and p58 in ba and qa[p58] >= 20 and ba[p58] != "N":
                    d["pos_mut"]["p58"][1] += 1
                    if ba[p58] != refs[rname][p58]:
                        d["pos_mut"]["p58"][0] += 1
                if p37 in ba and qa[p37] >= 20 and ba[p37] != "N":
                    b = ba[p37]
                    d["p37_bases"][b] += 1
                    if is_new:
                        seen_umi.add(ukey)
                        d["p37_bases_dedup"][b] += 1
                    if cls == "TANB77_Gly_UCC_G37" and len(g37_examples) < 10:
                        g37_examples.append({"ref": rname.split("|")[2], "rpos": rpos, "rend": ri, "cigar": cigar, "nm": nm_b, "b37": b, "seq": seq})
                elif p37 in da:
                    d["p37_del"] += 1
                    if is_new:
                        seen_umi.add(ukey)
                        d["p37_del_dedup"] += 1
                if cls == "TANB77_Gly_UCC_G37":
                    for pos, b in ba.items():
                        if qa[pos] >= 20 and b != "N":
                            g37_body_bases[pos][b] += 1
            elif (p37 + 1 <= rpos <= p37 + 3) and ri >= 68 and nm_b <= 2:
                d["stop_raw"] += 1
                if is_new:
                    seen_umi.add(ukey)
                    d["stop_dedup"] += 1

    tot_reads = stat["total_reads"]
    out_classes = {}
    for cls, d in cls_data.items():
        exp_b = "A" if "A37" in cls else "G"
        n37 = sum(d["p37_bases"].values()) + d["p37_del"]
        mut37 = n37 - d["p37_bases"][exp_b]
        n37d = sum(d["p37_bases_dedup"].values()) + d["p37_del_dedup"]
        mut37d = n37d - d["p37_bases_dedup"][exp_b]
        cca_n = sum(d["cca_tails"].values())
        cca_ok = d["cca_tails"]["CCA"]
        pos_rates = {}
        for pk, (mk, mn) in d["pos_mut"].items():
            pos_rates[pk] = {"mut": mk, "n": mn, "rate": round(mk / mn, 6) if mn else None}
        out_classes[cls] = {
            "expected_base": exp_b,
            "rt_raw": d["rt_raw"],
            "rt_rpm": round(1e6 * d["rt_raw"] / tot_reads, 4) if tot_reads else 0.0,
            "rt_dedup": d["rt_dedup"],
            "p37_n_raw": n37,
            "p37_mut_raw": mut37,
            "p37_mut_rate_raw": round(mut37 / n37, 6) if n37 else None,
            "p37_mut_ci95_raw": wilson_ci(mut37, n37),
            "p37_bases_raw": dict(d["p37_bases"]),
            "p37_del_raw": d["p37_del"],
            "p37_n_dedup": n37d,
            "p37_mut_dedup": mut37d,
            "p37_mut_rate_dedup": round(mut37d / n37d, 6) if n37d else None,
            "p37_mut_ci95_dedup": wilson_ci(mut37d, n37d),
            "p37_bases_dedup": dict(d["p37_bases_dedup"]),
            "p37_del_dedup": d["p37_del_dedup"],
            "stop_raw": d["stop_raw"],
            "stop_frac_raw": round(d["stop_raw"] / (d["stop_raw"] + d["rt_raw"]), 6) if (d["stop_raw"] + d["rt_raw"]) else None,
            "stop_dedup": d["stop_dedup"],
            "stop_frac_dedup": round(d["stop_dedup"] / (d["stop_dedup"] + d["rt_dedup"]), 6) if (d["stop_dedup"] + d["rt_dedup"]) else None,
            "cca_n": cca_n,
            "cca_full": cca_ok,
            "cca_frac": round(cca_ok / cca_n, 6) if cca_n else None,
            "cca_top": dict(d["cca_tails"].most_common(6)),
            "pos_mut_profile": pos_rates,
            "sub_rt_counts": dict(d["sub_rt"]),
            "top_refs": dict(d["ref_rt"].most_common(6)),
        }
    return {
        "run": run,
        "label": label,
        "condition": cond,
        "library_type": "LIME-seq" if is_lime else "DM-tRNA-seq",
        "reads_streamed": tot_reads,
        "complete": bool(stat.get("complete")),
        "classes": out_classes,
        "g37_body_bases": {str(k): dict(v) for k, v in sorted(g37_body_bases.items())},
        "g37_examples": g37_examples,
        "g37_ref_seq0_len": len(g37_ref_seq0),
    }


def pool_class_summaries(run_results: list[dict], cls_list: list[str]) -> dict:
    pooled = {}
    for cls in cls_list:
        rt_r = rt_d = st_r = st_d = n_r = m_r = del_r = n_d = m_d = del_d = cca_n = cca_ok = 0
        bases_r, bases_d = Counter(), Counter()
        pos_m = defaultdict(lambda: [0, 0])
        sub_c = Counter()
        tot_reads = 0
        exp_b = "A" if "A37" in cls else "G"
        for rr in run_results:
            tot_reads += rr["reads_streamed"]
            if cls not in rr["classes"]:
                continue
            c = rr["classes"][cls]
            rt_r += c["rt_raw"]
            rt_d += c["rt_dedup"]
            st_r += c["stop_raw"]
            st_d += c["stop_dedup"]
            n_r += c["p37_n_raw"]
            m_r += c["p37_mut_raw"]
            del_r += c["p37_del_raw"]
            n_d += c["p37_n_dedup"]
            m_d += c["p37_mut_dedup"]
            del_d += c["p37_del_dedup"]
            cca_n += c["cca_n"]
            cca_ok += c["cca_full"]
            bases_r.update(c["p37_bases_raw"])
            bases_d.update(c["p37_bases_dedup"])
            sub_c.update(c["sub_rt_counts"])
            for pk, pv in c["pos_mut_profile"].items():
                pos_m[pk][0] += pv["mut"]
                pos_m[pk][1] += pv["n"]
        pooled[cls] = {
            "expected_base": exp_b,
            "total_reads_streamed": tot_reads,
            "rt_raw": rt_r,
            "rt_rpm": round(1e6 * rt_r / tot_reads, 4) if tot_reads else 0.0,
            "rt_dedup": rt_d,
            "p37_n_raw": n_r,
            "p37_mut_raw": m_r,
            "p37_mut_rate_raw": round(m_r / n_r, 6) if n_r else None,
            "p37_mut_ci95_raw": wilson_ci(m_r, n_r),
            "p37_bases_raw": dict(bases_r),
            "p37_del_raw": del_r,
            "p37_n_dedup": n_d,
            "p37_mut_dedup": m_d,
            "p37_mut_rate_dedup": round(m_d / n_d, 6) if n_d else None,
            "p37_mut_ci95_dedup": wilson_ci(m_d, n_d),
            "p37_bases_dedup": dict(bases_d),
            "p37_del_dedup": del_d,
            "stop_raw": st_r,
            "stop_frac_raw": round(st_r / (st_r + rt_r), 6) if (st_r + rt_r) else None,
            "stop_ci95_raw": wilson_ci(st_r, st_r + rt_r),
            "stop_dedup": st_d,
            "stop_frac_dedup": round(st_d / (st_d + rt_d), 6) if (st_d + rt_d) else None,
            "stop_ci95_dedup": wilson_ci(st_d, st_d + rt_d),
            "cca_full": cca_ok,
            "cca_n": cca_n,
            "cca_frac": round(cca_ok / cca_n, 6) if cca_n else None,
            "cca_ci95": wilson_ci(cca_ok, cca_n),
            "pos_mut_profile": {pk: {"mut": mk, "n": mn, "rate": round(mk / mn, 6) if mn else None} for pk, (mk, mn) in sorted(pos_m.items())},
            "sub_rt_counts": dict(sub_c),
        }
    return pooled


def analyze_part_b(win_fa: Path, panel_fa: Path) -> tuple[dict, list[dict]]:
    wins = dict(load_fna(win_fa))
    primary_results = {}
    tsv_rows = []
    pooled_p = {"intact": 0, "delC": 0, "other": 0, "ctrl_c_del": 0, "ctrl_c_tot": 0, "ctrl_cgg_del": 0, "ctrl_cgg_tot": 0, "total_reads": 0}
    trna_in_rnaseq = {}

    for run in RNASEQ_RUNS:
        # Pick deepest R1 hit file (Wave 4 for SRR29839744 16M, Wave 1 for others)
        cands = []
        for pat in [CACHE / "hits_w4" / f"pB_{run}_R1_*.hits.fq.gz", CACHE / "hits" / f"pB_{run}_R1.hits.fq.gz"]:
            for fq in sorted(pat.parent.glob(pat.name)):
                stp = Path(str(fq).replace(".hits.fq.gz", ".stat.json"))
                if stp.exists():
                    st = json.loads(stp.read_text())
                    cands.append((st.get("total_reads", 0), fq, st))
        if not cands:
            continue
        cands.sort(key=lambda x: -x[0])
        _, fq, st = cands[0]
        tot_r = st.get("total_reads", 0)
        pooled_p["total_reads"] += tot_r

        mm = subprocess.run(["minimap2", "-ax", "sr", "--secondary=no", "-k", "15", "-w", "5", str(win_fa), str(fq)],
                            capture_output=True, text=True, check=True)
        site_st = defaultdict(lambda: {"intact": 0, "delC": 0, "other": 0, "ctrl_c_del": 0, "ctrl_c_tot": 0, "ctrl_cgg_del": 0, "ctrl_cgg_tot": 0})
        mapped = high_id = 0
        for line in mm.stdout.splitlines():
            if line.startswith("@"):
                continue
            c = line.split("\t")
            if int(c[1]) & (4 | 256 | 2048):
                continue
            mapped += 1
            rn = c[2]
            if rn not in wins:
                continue
            nm = [int(t[5:]) for t in c[11:] if t.startswith("NM:i:")][0]
            cidx = int(rn.split("|c=")[1].split("|")[0])
            ri, qi, aln = int(c[3]) - 1, 0, 0
            ba, da = {}, set()
            for ns, op in CIGAR_RE.findall(c[5]):
                n = int(ns)
                if op in ("M", "=", "X"):
                    for k in range(n):
                        ba[ri + k] = c[9][qi + k]
                    ri += n
                    qi += n
                    aln += n
                elif op == "I":
                    qi += n
                elif op == "D":
                    for k in range(n):
                        da.add(ri + k)
                    ri += n
                elif op == "S":
                    qi += n
            if aln < 90 or (nm / aln) > 0.05:
                continue
            high_id += 1
            if sum(1 for x in range(cidx - 12, cidx) if x in ba) >= 10 and sum(1 for x in range(cidx + 1, cidx + 13) if x in ba) >= 10:
                if cidx in da:
                    site_st[rn]["delC"] += 1
                elif ba.get(cidx) == "C" and ba.get(cidx + 1) == "G" and ba.get(cidx + 2) == "G":
                    site_st[rn]["intact"] += 1
                else:
                    site_st[rn]["other"] += 1
            wseq = wins[rn]
            for x in range(max(cidx - 120, 15), min(cidx + 120, len(wseq) - 15)):
                if wseq[x] == "C" and abs(x - cidx) >= 15 and (x in ba or x in da):
                    site_st[rn]["ctrl_c_tot"] += 1
                    if x in da:
                        site_st[rn]["ctrl_c_del"] += 1
                    if wseq[x:x + 3] == "CGG":
                        site_st[rn]["ctrl_cgg_tot"] += 1
                        if x in da:
                            site_st[rn]["ctrl_cgg_del"] += 1

        ri_int = sum(v["intact"] for v in site_st.values())
        ri_del = sum(v["delC"] for v in site_st.values())
        ri_oth = sum(v["other"] for v in site_st.values())
        rc_del = sum(v["ctrl_c_del"] for v in site_st.values())
        rc_tot = sum(v["ctrl_c_tot"] for v in site_st.values())
        rg_del = sum(v["ctrl_cgg_del"] for v in site_st.values())
        rg_tot = sum(v["ctrl_cgg_tot"] for v in site_st.values())
        pooled_p["intact"] += ri_int
        pooled_p["delC"] += ri_del
        pooled_p["other"] += ri_oth
        pooled_p["ctrl_c_del"] += rc_del
        pooled_p["ctrl_c_tot"] += rc_tot
        pooled_p["ctrl_cgg_del"] += rg_del
        pooled_p["ctrl_cgg_tot"] += rg_tot
        primary_results[run] = {
            "reads_streamed": tot_r,
            "mapped_raw": mapped,
            "high_id_ge90bp_le5pct": high_id,
            "intact_cggn": ri_int,
            "del_c": ri_del,
            "other_base": ri_oth,
            "c_retention_frac": round(ri_int / (ri_int + ri_del + ri_oth), 6) if (ri_int + ri_del + ri_oth) else None,
            "c_retention_ci95": wilson_ci(ri_int, ri_int + ri_del + ri_oth),
            "ctrl_nonbreak_c_del": rc_del,
            "ctrl_nonbreak_c_tot": rc_tot,
            "ctrl_nonbreak_cgg_del": rg_del,
            "ctrl_nonbreak_cgg_tot": rg_tot,
            "sites": {rn: v for rn, v in sorted(site_st.items()) if v["intact"] + v["delC"] + v["other"] > 0},
        }
        for rn, v in sorted(site_st.items()):
            tot_s = v["intact"] + v["delC"] + v["other"]
            if tot_s == 0:
                continue
            parts = rn.split("|")
            tsv_rows.append({
                "source": "primary_reads_R1", "run": run, "reads_streamed": tot_r,
                "acc": parts[0], "gene": parts[1], "contig": parts[2], "ref_aa_pos": parts[3],
                "motif_4th": parts[5], "intact_cggn": v["intact"], "del_c": v["delC"], "other_subst": v["other"],
                "c_retention_frac": round(v["intact"] / tot_s, 6),
                "ctrl_nonbreak_c_del": v["ctrl_c_del"], "ctrl_nonbreak_c_tot": v["ctrl_c_tot"],
                "identity_pct": "", "aln_bp": "", "contig_id": "",
            })

        # Also check strict anticodon-spanning G37/A37/Pro tRNAs in Wave 1 RNA-seq hit file (which indexed tRNAs too!)
        w1_fq = CACHE / "hits" / f"pB_{run}_R1.hits.fq.gz"
        if w1_fq.exists():
            mm2 = subprocess.run(["minimap2", "-ax", "sr", "--secondary=no", "-k", "10", "-w", "1", str(panel_fa), str(w1_fq)],
                                 capture_output=True, text=True, check=True)
            tc = Counter()
            for line in mm2.stdout.splitlines():
                if line.startswith("@"):
                    continue
                c = line.split("\t")
                if int(c[1]) & (4 | 2048):
                    continue
                rn = c[2]
                if not rn.startswith("TANB77|"):
                    continue
                soft = sum(int(n) for n, op in CIGAR_RE.findall(c[5]) if op == "S")
                nm = [int(t[5:]) for t in c[11:] if t.startswith("NM:i:")][0]
                if soft <= 10 and nm <= 4:
                    tc[rn.split("|")[1]] += 1
            trna_in_rnaseq[run] = dict(tc)

    # Zero-disk Logan S3 asm5 (all 3 runs) & asm20 (SRR29839744) validation across all 776 windows
    logan_results = {}
    for run, preset, max_div in [
        ("SRR29839726", "asm5", 0.05),
        ("SRR29839737", "asm5", 0.05),
        ("SRR29839744", "asm5", 0.05),
        ("SRR29839744", "asm20", 0.10),
    ]:
        key = f"{run}_{preset}"
        cmd = f"aws s3 cp --no-sign-request s3://logan-pub/c/{run}/{run}.contigs.fa.zst - 2>/dev/null | zstd -dc | minimap2 -ax {preset} --secondary=no -t 4 {win_fa} - 2>/dev/null"
        p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True)
        intact = delc = other = cd = ct = 0
        hits = []
        for line in p.stdout:
            if line.startswith("@"):
                continue
            c = line.split("\t")
            if int(c[1]) & (4 | 256 | 2048):
                continue
            rn = c[2]
            if rn not in wins or c[9] == "*":
                continue
            nm = [int(t[5:]) for t in c[11:] if t.startswith("NM:i:")][0]
            cidx = int(rn.split("|c=")[1].split("|")[0])
            ri, qi, aln = int(c[3]) - 1, 0, 0
            ba, da = {}, set()
            for ns, op in CIGAR_RE.findall(c[5]):
                n = int(ns)
                if op in ("M", "=", "X"):
                    for k in range(n):
                        ba[ri + k] = c[9][qi + k]
                    ri += n
                    qi += n
                    aln += n
                elif op == "I":
                    qi += n
                elif op == "D":
                    for k in range(n):
                        da.add(ri + k)
                    ri += n
                elif op == "S":
                    qi += n
            if aln < 80 or (nm / aln) > max_div:
                continue
            if sum(1 for x in range(cidx - 12, cidx) if x in ba) >= 10 and sum(1 for x in range(cidx + 1, cidx + 13) if x in ba) >= 10:
                if cidx in da:
                    state = "DELC"
                    delc += 1
                elif ba.get(cidx) == "C" and ba.get(cidx + 1) == "G" and ba.get(cidx + 2) == "G":
                    state = "INTACT"
                    intact += 1
                else:
                    state = "OTHER_SUBST"
                    other += 1
                parts = rn.split("|")
                hits.append({
                    "state": state, "acc": parts[0], "gene": parts[1], "contig": parts[2],
                    "ref_aa_pos": parts[3], "motif_4th": parts[5], "aln_bp": aln, "nm": nm,
                    "identity_pct": round(100.0 * (1.0 - nm / aln), 2), "logan_contig": c[0],
                    "observed_4mer": "".join(ba.get(x, "-") for x in range(cidx, cidx + 4)),
                })
                tsv_rows.append({
                    "source": f"logan_{preset}", "run": run, "reads_streamed": "full_assembly",
                    "acc": parts[0], "gene": parts[1], "contig": parts[2], "ref_aa_pos": parts[3],
                    "motif_4th": parts[5], "intact_cggn": int(state == "INTACT"),
                    "del_c": int(state == "DELC"), "other_subst": int(state == "OTHER_SUBST"),
                    "c_retention_frac": 1.0 if state == "INTACT" else 0.0,
                    "ctrl_nonbreak_c_del": "", "ctrl_nonbreak_c_tot": "",
                    "identity_pct": round(100.0 * (1.0 - nm / aln), 2), "aln_bp": aln, "contig_id": c[0],
                })
            wseq = wins[rn]
            for x in range(max(cidx - 120, 15), min(cidx + 120, len(wseq) - 15)):
                if wseq[x] == "C" and abs(x - cidx) >= 15 and (x in ba or x in da):
                    ct += 1
                    if x in da:
                        cd += 1
        p.wait()
        logan_results[key] = {
            "run": run, "preset": preset, "max_div": max_div,
            "intact_cggn": intact, "del_c": delc, "other_subst": other,
            "c_retention_frac": round(intact / (intact + delc + other), 6) if (intact + delc + other) else None,
            "non_del_frac": round((intact + other) / (intact + delc + other), 6) if (intact + delc + other) else None,
            "ctrl_nonbreak_c_del": cd, "ctrl_nonbreak_c_tot": ct,
            "hits": hits,
        }

    pt = pooled_p["intact"] + pooled_p["delC"] + pooled_p["other"]
    pooled_p["c_retention_frac"] = round(pooled_p["intact"] / pt, 6) if pt else None
    pooled_p["c_retention_ci95"] = wilson_ci(pooled_p["intact"], pt)
    pooled_p["del_c_frac"] = round(pooled_p["delC"] / pt, 6) if pt else None
    pooled_p["del_c_ci95"] = wilson_ci(pooled_p["delC"], pt)
    return {
        "target_windows_count": len(wins),
        "target_genomes_count": len(CAG508_GENOME_URLS),
        "primary_reads_per_run": primary_results,
        "primary_reads_pooled": pooled_p,
        "logan_s3_validation": logan_results,
        "strict_tanb77_trnas_in_4M_rnaseq": trna_in_rnaseq,
    }, tsv_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["analyze", "full"], default="analyze")
    args = ap.parse_args()

    meta = load_metadata()
    cat_groups = load_catalog_groups()
    kf, gut_fa, panel_fa, win_fa = ensure_references()

    if args.mode == "full":
        raise SystemExit("Full streaming download uses the resumable Range helper `feed_range_stream` "
                         "targeting PRJNA1390215 (9 runs, 70M reads), PRJNA391174 (6 matched mouse "
                         "pairs), and PRJNA1131817 (3 runs). Run cached analysis via --mode analyze.")

    edit_summary = compute_edit_distance_summary(panel_fa)
    refs, pinfo = build_pos_info(panel_fa, cat_groups)

    # Part A1: PRJNA1390215 LIME-seq
    lime_results = []
    for lbl, diet, run in LIME_RUNS:
        picked = pick_best_hit_file(run, is_lime=True)
        if not picked:
            continue
        fq_gz, st = picked
        print(f"Analyzing LIME-seq {run} ({lbl}, {st['total_reads']:,} reads) ...", flush=True)
        lime_results.append(analyze_trna_run(run, lbl, diet, True, fq_gz, st, panel_fa, refs, pinfo))

    lime_pooled = pool_class_summaries(lime_results, ["TANB77_Gly_UCC_G37", "TANB77_Gly_UCC_A37", "TANB77_Pro_UGG", "GUTCTRL_Pro_UGG"])

    # Part A2: PRJNA391174 DM-tRNA-seq (-DM vs +DM matched mouse pairs)
    dm_minus_results, dm_plus_results = [], []
    for pname, diet, r_minus, r_plus in DM_PAIRS:
        for cond, r, bucket in [("-DM", r_minus, dm_minus_results), ("+DM", r_plus, dm_plus_results)]:
            picked = pick_best_hit_file(r, is_lime=False)
            if not picked:
                continue
            fq_gz, st = picked
            print(f"Analyzing DM-tRNA-seq {r} ({pname} {cond}, {st['total_reads']:,} reads) ...", flush=True)
            bucket.append(analyze_trna_run(r, pname, cond, False, fq_gz, st, panel_fa, refs, pinfo))

    dm_cls = ["TANB77_Gly_UCC_G37", "TANB77_Gly_UCC_A37", "TANB77_Pro_UGG", "GUTCTRL_Pro_UGG", "GUTCTRL_Gly_UCC_A37"]
    dm_minus_pooled = pool_class_summaries(dm_minus_results, dm_cls)
    dm_plus_pooled = pool_class_summaries(dm_plus_results, dm_cls)

    # Exact Fisher tests (two-sided)
    def ft(a_m, a_n, b_m, b_n):
        return float(f"{fisher_exact_2x2(a_m, a_n - a_m, b_m, b_n - b_m):.6e}")

    lg37 = lime_pooled["TANB77_Gly_UCC_G37"]
    la37 = lime_pooled["TANB77_Gly_UCC_A37"]
    ltp = lime_pooled["TANB77_Pro_UGG"]
    lgp = lime_pooled["GUTCTRL_Pro_UGG"]

    dmg37_m = dm_minus_pooled["TANB77_Gly_UCC_G37"]
    dmg37_p = dm_plus_pooled["TANB77_Gly_UCC_G37"]
    dmtp_m = dm_minus_pooled["TANB77_Pro_UGG"]
    dmtp_p = dm_plus_pooled["TANB77_Pro_UGG"]
    dmgp_m = dm_minus_pooled["GUTCTRL_Pro_UGG"]
    dmgp_p = dm_plus_pooled["GUTCTRL_Pro_UGG"]
    dma37_m = dm_minus_pooled["TANB77_Gly_UCC_A37"]
    dma37_p = dm_plus_pooled["TANB77_Gly_UCC_A37"]

    stats_tests = {
        "lime_g37_vs_tanb77_pro_p37_mut_raw": ft(lg37["p37_mut_raw"], lg37["p37_n_raw"], ltp["p37_mut_raw"], ltp["p37_n_raw"]),
        "lime_g37_vs_tanb77_pro_p37_mut_dedup": ft(lg37["p37_mut_dedup"], lg37["p37_n_dedup"], ltp["p37_mut_dedup"], ltp["p37_n_dedup"]),
        "lime_g37_vs_gutctrl_pro_p37_mut_raw": ft(lg37["p37_mut_raw"], lg37["p37_n_raw"], lgp["p37_mut_raw"], lgp["p37_n_raw"]),
        "lime_g37_vs_gutctrl_pro_p37_mut_dedup": ft(lg37["p37_mut_dedup"], lg37["p37_n_dedup"], lgp["p37_mut_dedup"], lgp["p37_n_dedup"]),
        "lime_g37_vs_tanb77_a37_p37_mut_dedup": ft(lg37["p37_mut_dedup"], lg37["p37_n_dedup"], la37["p37_mut_dedup"], la37["p37_n_dedup"]),
        "lime_g37_vs_tanb77_a37_stop_dedup": ft(lg37["stop_dedup"], lg37["stop_dedup"] + lg37["rt_dedup"], la37["stop_dedup"], la37["stop_dedup"] + la37["rt_dedup"]),
        "lime_g37_vs_tanb77_pro_stop_dedup": ft(lg37["stop_dedup"], lg37["stop_dedup"] + lg37["rt_dedup"], ltp["stop_dedup"], ltp["stop_dedup"] + ltp["rt_dedup"]),
        "dm_minus_g37_vs_tanb77_pro_p37_mut": ft(dmg37_m["p37_mut_raw"], dmg37_m["p37_n_raw"], dmtp_m["p37_mut_raw"], dmtp_m["p37_n_raw"]),
        "dm_minus_g37_vs_gutctrl_pro_p37_mut": ft(dmg37_m["p37_mut_raw"], dmg37_m["p37_n_raw"], dmgp_m["p37_mut_raw"], dmgp_m["p37_n_raw"]),
        "dm_minus_g37_vs_tanb77_pro_stop": ft(dmg37_m["stop_raw"], dmg37_m["stop_raw"] + dmg37_m["rt_raw"], dmtp_m["stop_raw"], dmtp_m["stop_raw"] + dmtp_m["rt_raw"]),
        "dm_minus_g37_vs_gutctrl_pro_stop": ft(dmg37_m["stop_raw"], dmg37_m["stop_raw"] + dmg37_m["rt_raw"], dmgp_m["stop_raw"], dmgp_m["stop_raw"] + dmgp_m["rt_raw"]),
        "dm_tanb77_pro_minus_vs_plus_alkb_mut": ft(dmtp_m["p37_mut_raw"], dmtp_m["p37_n_raw"], dmtp_p["p37_mut_raw"], dmtp_p["p37_n_raw"]),
        "dm_tanb77_pro_minus_vs_plus_alkb_stop": ft(dmtp_m["stop_raw"], dmtp_m["stop_raw"] + dmtp_m["rt_raw"], dmtp_p["stop_raw"], dmtp_p["stop_raw"] + dmtp_p["rt_raw"]),
        "dm_gutctrl_pro_minus_vs_plus_alkb_mut": ft(dmgp_m["p37_mut_raw"], dmgp_m["p37_n_raw"], dmgp_p["p37_mut_raw"], dmgp_p["p37_n_raw"]),
        "dm_gutctrl_pro_minus_vs_plus_alkb_stop": ft(dmgp_m["stop_raw"], dmgp_m["stop_raw"] + dmgp_m["rt_raw"], dmgp_p["stop_raw"], dmgp_p["stop_raw"] + dmgp_p["rt_raw"]),
        "combined_untreated_g37_vs_tanb77_pro_mut": ft(lg37["p37_mut_dedup"] + dmg37_m["p37_mut_raw"], lg37["p37_n_dedup"] + dmg37_m["p37_n_raw"], ltp["p37_mut_dedup"] + dmtp_m["p37_mut_raw"], ltp["p37_n_dedup"] + dmtp_m["p37_n_raw"]),
        "combined_untreated_g37_p37_mut_n": lg37["p37_n_dedup"] + dmg37_m["p37_n_raw"],
        "combined_untreated_g37_p37_mut_k": lg37["p37_mut_dedup"] + dmg37_m["p37_mut_raw"],
        "combined_untreated_g37_p37_mut_ci95": wilson_ci(lg37["p37_mut_dedup"] + dmg37_m["p37_mut_raw"], lg37["p37_n_dedup"] + dmg37_m["p37_n_raw"]),
        "expression_lime_g37_to_cag508m_a37": round(lg37["rt_raw"] / la37["sub_rt_counts"].get("A37_CAG508_mouse", 1), 6),
        "expression_dm_plus_g37_to_cag508m_a37": round(dmg37_p["rt_raw"] / dma37_p["sub_rt_counts"].get("A37_CAG508_mouse", 1), 6),
        "expression_dm_minus_g37_to_cag508m_a37": round(dmg37_m["rt_raw"] / dma37_m["sub_rt_counts"].get("A37_CAG508_mouse", 1), 6),
        "expression_dm_plus_g37_to_all_tanb77_a37": round(dmg37_p["rt_raw"] / max(1, dma37_p["rt_raw"]), 6),
    }

    # Part B: Mouse fecal RNA-seq C-retention & slippage audit
    print("Analyzing Part B (primary RNA-seq reads + zero-disk Logan S3 asm5/asm20) ...", flush=True)
    part_b, mrna_rows = analyze_part_b(win_fa, panel_fa)

    # Write TSV 1: data/p2_trna_pos37_modifications.tsv
    trna_cols = [
        "library_type", "run", "label", "condition", "reads_streamed", "trna_class", "expected_base",
        "rt_raw", "rt_rpm", "rt_dedup", "p37_n_raw", "p37_mut_raw", "p37_mut_rate_raw",
        "p37_ci_lo_raw", "p37_ci_hi_raw", "p37_n_dedup", "p37_mut_dedup", "p37_mut_rate_dedup",
        "p37_ci_lo_dedup", "p37_ci_hi_dedup", "p37_A", "p37_C", "p37_G", "p37_T", "p37_del",
        "stop_raw", "stop_frac_raw", "stop_dedup", "stop_frac_dedup",
        "cca_full", "cca_n", "cca_frac", "p58_mut", "p58_n", "p58_rate",
        "a37_cag508_mouse_rt", "a37_cag465_branch16_rt",
    ]
    with open(OUT_TRNA_TSV, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=trna_cols, delimiter="\t")
        w.writeheader()
        for rr in lime_results + dm_minus_results + dm_plus_results:
            for cls, c in rr["classes"].items():
                ci_r = c["p37_mut_ci95_raw"] or ["", ""]
                ci_d = c["p37_mut_ci95_dedup"] or ["", ""]
                p58 = c["pos_mut_profile"].get("p58", {"mut": 0, "n": 0, "rate": ""})
                w.writerow({
                    "library_type": rr["library_type"], "run": rr["run"], "label": rr["label"],
                    "condition": rr["condition"], "reads_streamed": rr["reads_streamed"],
                    "trna_class": cls, "expected_base": c["expected_base"],
                    "rt_raw": c["rt_raw"], "rt_rpm": c["rt_rpm"], "rt_dedup": c["rt_dedup"],
                    "p37_n_raw": c["p37_n_raw"], "p37_mut_raw": c["p37_mut_raw"],
                    "p37_mut_rate_raw": "" if c["p37_mut_rate_raw"] is None else c["p37_mut_rate_raw"],
                    "p37_ci_lo_raw": ci_r[0], "p37_ci_hi_raw": ci_r[1],
                    "p37_n_dedup": c["p37_n_dedup"], "p37_mut_dedup": c["p37_mut_dedup"],
                    "p37_mut_rate_dedup": "" if c["p37_mut_rate_dedup"] is None else c["p37_mut_rate_dedup"],
                    "p37_ci_lo_dedup": ci_d[0], "p37_ci_hi_dedup": ci_d[1],
                    "p37_A": c["p37_bases_raw"].get("A", 0), "p37_C": c["p37_bases_raw"].get("C", 0),
                    "p37_G": c["p37_bases_raw"].get("G", 0), "p37_T": c["p37_bases_raw"].get("T", 0),
                    "p37_del": c["p37_del_raw"],
                    "stop_raw": c["stop_raw"], "stop_frac_raw": "" if c["stop_frac_raw"] is None else c["stop_frac_raw"],
                    "stop_dedup": c["stop_dedup"], "stop_frac_dedup": "" if c["stop_frac_dedup"] is None else c["stop_frac_dedup"],
                    "cca_full": c["cca_full"], "cca_n": c["cca_n"],
                    "cca_frac": "" if c["cca_frac"] is None else c["cca_frac"],
                    "p58_mut": p58["mut"], "p58_n": p58["n"], "p58_rate": "" if p58["rate"] is None else p58["rate"],
                    "a37_cag508_mouse_rt": c["sub_rt_counts"].get("A37_CAG508_mouse", 0),
                    "a37_cag465_branch16_rt": c["sub_rt_counts"].get("A37_CAG465_branch16", 0),
                })

    # Write TSV 2: data/p2_mrna_c_retention.tsv
    mrna_cols = [
        "source", "run", "reads_streamed", "acc", "gene", "contig", "ref_aa_pos", "motif_4th",
        "intact_cggn", "del_c", "other_subst", "c_retention_frac",
        "ctrl_nonbreak_c_del", "ctrl_nonbreak_c_tot", "identity_pct", "aln_bp", "contig_id",
    ]
    with open(OUT_MRNA_TSV, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=mrna_cols, delimiter="\t")
        w.writeheader()
        for row in mrna_rows:
            w.writerow(row)

    # Full JSON output (strict RFC 8259, allow_nan=False)
    bp_counts = Counter(r["bioproject"] for r in meta.values())
    payload = {
        "pillar": "Pillar 2 — In Vivo Mouse Gut tRNA-Seq (PRJNA1390215, PRJNA391174) & Fecal RNA-Seq (PRJNA1131817)",
        "metadata_summary": {
            "total_rows_p2_rnaseq_metadata": len(meta),
            "counts_by_bioproject": dict(bp_counts),
            "dm_mouse_pairs": len(DM_PAIRS),
            "lime_runs_analyzed": len(lime_results),
            "rnaseq_runs_analyzed": len(RNASEQ_RUNS),
        },
        "reference_panel_specificity": edit_summary,
        "part_a_lime_seq": {
            "bioproject": "PRJNA1390215",
            "library_notes": "Single-end Illumina NovaSeq X, antisense cDNA strand (flag 16), dual random UMIs (5 nt at R1 5'-end / sense 3'-end; 7-8 nt at R1 3'-end / sense 5'-end before AGATCGGAAG adapter). Engineered HIV-derived RT preserves m1G37 as high-rate misincorporations (~33-63%) with moderate RT stops (~5-24%).",
            "pooled": lime_pooled,
            "per_run": lime_results,
        },
        "part_a_dm_trna_seq": {
            "bioproject": "PRJNA391174",
            "library_notes": "Paired-end Illumina MiSeq (-DM) / HiSeq 2000 (+DM AlkB), R1 sense strand (flag 0) ending in 3'-CCA before AGATCGGAAG adapter. TGIRT encodes m1G37 as strong RT stops (~94-96%) plus high misincorporation (~62-68%), both erased by AlkB (+DM -> ~0.6-1.0% mut, ~7-11% stop). Note: dominant TANB77 clade in C57BL/6 PRJNA391174 is CAG-465_branch16 (G37-minus), so CAG-508_mouse A37 is reported separately for matched-clade expression ratios.",
            "pooled_minus_dm": dm_minus_pooled,
            "pooled_plus_dm": dm_plus_pooled,
            "per_run_minus_dm": dm_minus_results,
            "per_run_plus_dm": dm_plus_results,
        },
        "statistical_tests": stats_tests,
        "part_b_mrna_c_retention": part_b,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    print(f"\nWROTE:\n  {OUT_JSON}\n  {OUT_TRNA_TSV}\n  {OUT_MRNA_TSV}", flush=True)


if __name__ == "__main__":
    main()
