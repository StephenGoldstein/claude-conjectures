#!/usr/bin/env python3
"""
Pillar 1 + Follow-up #2 Computational Audit for Conjecture #304:
"RNA edits made by ADAR may be inherited as DNA changes in some human retrocopies"

Stages:
  --stage discover  : GRCh38 + GENCODE v44 + UCSC RetroGenes v9 + RepeatMasker census,
                      mature mRNA/lncRNA inverted-repeat hairpin detection (Alu + non-Alu)
                      with parallel ViennaRNA folding, collinear retrocopy-parent alignment,
                      DNA-duplicate collapsing, and unpaired-Alu & nonrepetitive controls.
  --stage polarize  : Ensembl Compara EPO_EXTENDED (21+ primates) polarization of parent hairpins,
                      unpaired-Alu & nonrepetitive controls, retrocopy ortholog insertion-time
                      dating, and Loyfer et al. 2023 Human Methylation Atlas WGBS queries.
  --stage analyze   : Complete falsification suite (A->G vs T->C vs APOBEC3 G->A/C->T,
                      leave-top-5/10/14-genes-out, gene-level bootstrap & Wilcoxon,
                      5'/3' neighbor motifs, ViennaRNA dsRNA A:C vs A:U pairing,
                      ADAR1 35-nt / ADAR2 26-nt structural-disruption periodicity,
                      dense cluster tests, insertion-time dating, and Follow-up #2 CpG
                      restoration + primate conservation + human WGBS methylation).
  --stage all       : Run discover -> polarize -> analyze sequentially.
"""

from __future__ import annotations

import argparse
import bisect
import collections
import gzip
import hashlib
import json
import math
import os
import pickle
import re
import sys
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import py2bit
import requests
import RNA
from Bio import Align
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import CACHE_DIR, DATA_DIR, RESULTS_DIR

WORK_CACHE = CACHE_DIR / "human_retro"
EPO_CACHE = WORK_CACHE / "epo_cache"
WGBS_CACHE = WORK_CACHE / "wgbs_cache"
WORK_CACHE.mkdir(parents=True, exist_ok=True)
EPO_CACHE.mkdir(parents=True, exist_ok=True)
WGBS_CACHE.mkdir(parents=True, exist_ok=True)

PRIMARY_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
MATURE_TX_TYPES = {"protein_coding", "lncRNA"}
RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")

DOWNLOADS = {
    "ucscRetroInfo9.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ucscRetroInfo9.txt.gz",
    "ucscRetroAli9.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ucscRetroAli9.txt.gz",
    "rmsk.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz",
    "gencode.v44.annotation.gtf.gz": "http://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz",
    "hg38.2bit": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit",
}

# Primate phylogeny ordering from closest to most distant from human (Ensembl EPO_EXTENDED)
PRIMATE_ORDER = [
    "pan_troglodytes",
    "pan_paniscus",
    "gorilla_gorilla",
    "pongo_abelii",
    "nomascus_leucogenys",
    "macaca_mulatta",
    "macaca_fascicularis",
    "macaca_nemestrina",
    "papio_anubis",
    "cercocebus_atys",
    "mandrillus_leucophaeus",
    "chlorocebus_sabaeus",
    "rhinopithecus_roxellana",
    "rhinopithecus_bieti",
    "colobus_angolensis_palliatus",
    "piliocolobus_tephrosceles",
    "callithrix_jacchus",
    "cebus_imitator",
    "saimiri_boliviensis_boliviensis",
    "aotus_nancymaae",
    "carlito_syrichta",
    "microcebus_murinus",
    "prolemur_simus",
    "propithecus_coquereli",
    "otolemur_garnettii",
]
PRIMATE_RANK = {sp: i for i, sp in enumerate(PRIMATE_ORDER)}
PRIMATE_MYA = {
    "pan_troglodytes": 6.4,
    "pan_paniscus": 6.4,
    "gorilla_gorilla": 9.1,
    "pongo_abelii": 15.2,
    "nomascus_leucogenys": 19.5,
    "macaca_mulatta": 28.8,
    "macaca_fascicularis": 28.8,
    "macaca_nemestrina": 28.8,
    "papio_anubis": 28.8,
    "cercocebus_atys": 28.8,
    "mandrillus_leucophaeus": 28.8,
    "chlorocebus_sabaeus": 28.8,
    "rhinopithecus_roxellana": 28.8,
    "rhinopithecus_bieti": 28.8,
    "colobus_angolensis_palliatus": 28.8,
    "piliocolobus_tephrosceles": 28.8,
    "callithrix_jacchus": 43.0,
    "cebus_imitator": 43.0,
    "saimiri_boliviensis_boliviensis": 43.0,
    "aotus_nancymaae": 43.0,
    "carlito_syrichta": 67.0,
    "microcebus_murinus": 74.0,
    "prolemur_simus": 74.0,
    "propithecus_coquereli": 74.0,
    "otolemur_garnettii": 74.0,
}
MACAQUE_SPECIES = {"macaca_mulatta", "macaca_fascicularis"}
OWM_SPECIES = {
    "macaca_mulatta", "macaca_fascicularis", "macaca_nemestrina",
    "papio_anubis", "cercocebus_atys", "mandrillus_leucophaeus",
    "chlorocebus_sabaeus", "rhinopithecus_roxellana", "rhinopithecus_bieti",
    "colobus_angolensis_palliatus", "piliocolobus_tephrosceles",
}
WGBS_TRACKS = [
    "bloodTMerged",
    "neuronMerged",
    "liverHepMerged",
    "colonEpMerged",
    "dermalFibroMerged",
    "ovaryEpMerged",
]


def revcomp(seq: str) -> str:
    return seq.translate(RC_TABLE)[::-1]


def comp_base(b: str) -> str:
    return {"A": "T", "T": "A", "C": "G", "G": "C"}.get(b, b)


def ensure_downloads() -> None:
    for fname, url in DOWNLOADS.items():
        path = WORK_CACHE / fname
        if path.exists() and path.stat().st_size > 1000:
            continue
        print(f"[download] Fetching {fname} from {url} ...", flush=True)
        tmp = path.with_suffix(path.suffix + ".tmp")
        urllib.request.urlretrieve(url, tmp)
        tmp.rename(path)


def is_low_complexity_mask(seq: str) -> list[bool]:
    """Flag homopolymers (>=5), dinucleotide tandem repeats (>=8), and low-entropy 15-bp windows."""
    n = len(seq)
    mask = [False] * n
    i = 0
    while i < n:
        j = i + 1
        while j < n and seq[j] == seq[i]:
            j += 1
        if j - i >= 5:
            for k in range(i, j):
                mask[k] = True
        i = j
    for start in range(0, n - 7):
        unit = seq[start:start + 2]
        if unit[0] == unit[1] or "N" in unit:
            continue
        end = start + 2
        while end + 2 <= n and seq[end:end + 2] == unit:
            end += 2
        if end - start >= 8:
            for k in range(start, end):
                mask[k] = True
    w = 15
    half = w // 2
    for i in range(n):
        if mask[i]:
            continue
        s = max(0, i - half)
        e = min(n, s + w)
        sub = seq[s:e]
        if len(sub) < 10:
            continue
        cnts = collections.Counter(sub)
        top = cnts.most_common(1)[0][1]
        if top / len(sub) >= 0.75:
            mask[i] = True
            continue
        ent = -sum((c / len(sub)) * math.log2(c / len(sub)) for c in cnts.values())
        if ent < 1.1:
            mask[i] = True
    return mask


def merge_intervals(ivs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not ivs:
        return []
    ivs = sorted(ivs)
    out = [list(ivs[0])]
    for s, e in ivs[1:]:
        if s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def pos_in_merged(pos: int, merged: list[tuple[int, int]], starts: list[int]) -> bool:
    idx = bisect.bisect_right(starts, pos) - 1
    return idx >= 0 and merged[idx][0] <= pos < merged[idx][1]


def load_rmsk_features():
    alus = collections.defaultdict(list)
    lowc = collections.defaultdict(list)
    all_rep = collections.defaultdict(list)
    with gzip.open(WORK_CACHE / "rmsk.txt.gz", "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            chrom = p[5]
            if chrom not in PRIMARY_CHROMS:
                continue
            s, e, strand, rname, rclass, rfamily = int(p[6]), int(p[7]), p[9], p[10], p[11], p[12]
            all_rep[chrom].append((s, e))
            if rfamily == "Alu":
                alus[chrom].append((s, e, strand, rname))
            elif rclass in ("Simple_repeat", "Low_complexity", "Satellite"):
                lowc[chrom].append((s, e))
    for d in (alus, lowc, all_rep):
        for c in d:
            d[c].sort()
    return alus, lowc, all_rep


def parse_gencode_v44():
    """Parse GENCODE v44 mature protein_coding/lncRNA multi-exon transcripts and processed pseudogenes."""
    tx_exons = collections.defaultdict(list)
    tx_meta = {}
    gene_spans = {}
    gene_by_name = {}
    proc_pseudo = []

    with gzip.open(WORK_CACHE / "gencode.v44.annotation.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            chrom = p[0]
            if chrom not in PRIMARY_CHROMS:
                continue
            ftype = p[2]
            if ftype not in ("gene", "exon"):
                continue
            s, e, strand, attrs = int(p[3]) - 1, int(p[4]), p[6], p[8]
            if ftype == "gene":
                gt = re.search(r'gene_type "([^"]+)"', attrs).group(1)
                gid = re.search(r'gene_id "([^"]+)"', attrs).group(1)
                gname = re.search(r'gene_name "([^"]+)"', attrs).group(1)
                if "processed_pseudogene" in gt and "unprocessed" not in gt:
                    proc_pseudo.append((chrom, s, e, strand, gid, gname, gt))
            else:
                m_tt = re.search(r'transcript_type "([^"]+)"', attrs)
                tt = m_tt.group(1) if m_tt else ""
                if tt not in MATURE_TX_TYPES:
                    continue
                tid = re.search(r'transcript_id "([^"]+)"', attrs).group(1)
                tx_exons[tid].append((s, e))
                if tid not in tx_meta:
                    gid = re.search(r'gene_id "([^"]+)"', attrs).group(1)
                    gname = re.search(r'gene_name "([^"]+)"', attrs).group(1)
                    gt = re.search(r'gene_type "([^"]+)"', attrs).group(1)
                    is_canon = ('"Ensembl_canonical"' in attrs) or ('"MANE_Select"' in attrs)
                    tx_meta[tid] = (chrom, strand, gid, gname, gt, tt, is_canon)

    gene_txs = collections.defaultdict(list)
    for tid, exs in tx_exons.items():
        if len(exs) < 2:
            continue
        chrom, strand, gid, gname, gt, tt, is_canon = tx_meta[tid]
        if "pseudogene" in gt:
            continue
        exs.sort()
        gene_txs[gid].append((tid, exs, is_canon, tt))
        if gid not in gene_spans:
            gene_spans[gid] = [chrom, exs[0][0], exs[-1][1], strand, gname, gt]
            gene_by_name[gname] = gid
        else:
            gene_spans[gid][1] = min(gene_spans[gid][1], exs[0][0])
            gene_spans[gid][2] = max(gene_spans[gid][2], exs[-1][1])

    return tx_meta, gene_txs, gene_spans, gene_by_name, proc_pseudo


def build_retrocopy_catalog(gene_spans, gene_by_name, proc_pseudo):
    genes_by_cs = collections.defaultdict(list)
    for gid, (chrom, s, e, strand, gname, gt) in gene_spans.items():
        genes_by_cs[(chrom, strand)].append((s, e, gid, gname))
    for k in genes_by_cs:
        genes_by_cs[k].sort()

    raw_retros = []
    with gzip.open(WORK_CACHE / "ucscRetroInfo9.txt.gz", "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            rc, rs, re_, rname, rscore, rstr = p[0], int(p[1]), int(p[2]), p[3], int(p[4]), p[5]
            gc, gs, ge, gstr = p[15], int(p[16]), int(p[17]), p[18]
            proc_introns = int(p[34])
            if rc not in PRIMARY_CHROMS or gc not in PRIMARY_CHROMS or proc_introns < 1:
                continue
            best_gid, best_ov = None, 0
            for s, e, gid, gname in genes_by_cs.get((gc, gstr), []):
                if s > ge:
                    break
                if e < gs:
                    continue
                ov = min(e, ge) - max(s, gs)
                if ov > best_ov:
                    best_ov, best_gid = ov, gid
            if not best_gid:
                continue
            pgc, pgs, pge, pgstr, gname, gt = gene_spans[best_gid]
            if rc == pgc and not (re_ < pgs or rs > pge):
                continue
            raw_retros.append({
                "chrom": rc, "start": rs, "end": re_, "strand": rstr,
                "name": rname, "score": rscore, "axtScore": int(p[13]),
                "gid": best_gid, "gname": gname, "proc_introns": proc_introns,
                "milliBad": int(p[32]), "polyAlen": int(p[51]),
                "kgName": p[43], "refSeq": p[37], "source": "ucscRetro9",
            })

    raw_retros.sort(key=lambda x: (x["chrom"], x["start"], -x["axtScore"]))
    retros = []
    for r in raw_retros:
        if retros and retros[-1]["chrom"] == r["chrom"] and r["start"] < retros[-1]["end"]:
            if r["axtScore"] > retros[-1]["axtScore"]:
                retros[-1] = r
        else:
            retros.append(r)

    retro_by_c = collections.defaultdict(list)
    for r in retros:
        retro_by_c[r["chrom"]].append((r["start"], r["end"]))
    added_gc = 0
    for chrom, s, e, strand, pid, pname, gt in proc_pseudo:
        ov = any(re_ >= s for rs, re_ in retro_by_c[chrom] if rs <= e)
        if ov:
            continue
        m = re.match(r"^([A-Z0-9\-]+?)P\d+$", pname)
        if m and m.group(1) in gene_by_name:
            pgid = gene_by_name[m.group(1)]
            pgc, pgs, pge, pgstr, gname, pgt = gene_spans[pgid]
            if chrom == pgc and not (e < pgs or s > pge):
                continue
            retros.append({
                "chrom": chrom, "start": s, "end": e, "strand": strand,
                "name": pname, "score": 500, "axtScore": 50000,
                "gid": pgid, "gname": gname, "proc_introns": 1,
                "milliBad": 100, "polyAlen": 0,
                "kgName": "", "refSeq": "", "source": "gencode_pp",
            })
            added_gc += 1

    for i, r in enumerate(retros):
        r["retro_id"] = f"HR_{i+1:05d}_{r['gname']}_{r['chrom']}_{r['start']}"
    return retros, len(raw_retros), added_gc


def find_tx_alus(chrom: str, strand: str, exs: list[tuple[int, int]], alus_c, alu_starts_c):
    ordered = exs if strand == "+" else list(reversed(exs))
    tx_pos = 0
    found = []
    for es, ee in ordered:
        elen = ee - es
        idx = bisect.bisect_left(alu_starts_c, es - 600)
        while idx < len(alus_c) and alus_c[idx][0] < ee:
            as_, ae, astr, rname = alus_c[idx]
            ov_s, ov_e = max(es, as_), min(ee, ae)
            if ov_e - ov_s >= 35:
                if strand == "+":
                    ts, te = tx_pos + (ov_s - es), tx_pos + (ov_e - es)
                    rel = "+" if astr == "+" else "-"
                else:
                    ts, te = tx_pos + (ee - ov_e), tx_pos + (ee - ov_s)
                    rel = "+" if astr == "-" else "-"
                found.append((ts, te, rel, rname, ov_s, ov_e))
            idx += 1
        tx_pos += elen
    return found


def find_denovo_non_alu_irs(seq: str, existing_alu_spans: list[tuple[int, int]], max_sep: int = 3000):
    L = len(seq)
    if L < 80 or L > 25000:
        return []
    k = 13
    kmers = collections.defaultdict(list)
    for i in range(0, L - k + 1, 2):
        km = seq[i:i + k]
        if "N" not in km and len(set(km)) >= 3:
            kmers[km].append(i)
    pairs = []
    seen_diag = set()
    for i in range(0, L - k + 1, 2):
        km = seq[i:i + k]
        if "N" in km or len(set(km)) < 3:
            continue
        rc = revcomp(km)
        if rc not in kmers:
            continue
        for j in kmers[rc]:
            if j <= i + k or j - i > max_sep + 300:
                continue
            in_alu1 = any(s <= i < e for s, e in existing_alu_spans)
            in_alu2 = any(s <= j < e for s, e in existing_alu_spans)
            if in_alu1 and in_alu2:
                continue
            diag = (i + j) // 30
            if diag in seen_diag:
                continue
            left = 0
            while i - left > 0 and j + k + left < L and left < 500:
                if seq[i - left - 1] == comp_base(seq[j + k + left]):
                    left += 1
                elif i - left - 2 >= 0 and j + k + left + 1 < L and seq[i - left - 2] == comp_base(seq[j + k + left + 1]):
                    left += 1
                else:
                    break
            right = 0
            while i + k + right < j - right and right < 500:
                if seq[i + k + right] == comp_base(seq[j - right - 1]):
                    right += 1
                elif i + k + right + 1 < j - right - 1 and seq[i + k + right + 1] == comp_base(seq[j - right - 2]):
                    right += 1
                else:
                    break
            a1s, a1e = i - left, i + k + right
            a2s, a2e = j - right, j + k + left
            if a1e - a1s >= 40 and a2e - a2s >= 40 and 0 <= a2s - a1e < max_sep:
                s1 = seq[a1s:a1e]
                s2rc = revcomp(seq[a2s:a2e])
                m = sum(1 for x, y in zip(s1, s2rc) if x == y)
                if m >= 35 and m / len(s1) >= 0.72:
                    seen_diag.add(diag)
                    pairs.append(((a1s, a1e, "+", "nonAlu_IR", -1, -1), (a2s, a2e, "-", "nonAlu_IR", -1, -1)))
    return pairs


def tx_pos_to_genomic(tx_pos: int, strand: str, ex_blocks: list[tuple[int, int, int, int]]) -> int:
    for bs, be, es, ee in ex_blocks:
        if bs <= tx_pos < be:
            off = tx_pos - bs
            return es + off if strand == "+" else ee - 1 - off
    return -1


def fold_and_annotate_hairpin(pseq: str, a1s: int, a1e: int, a2s: int, a2e: int) -> dict[str, Any] | None:
    sep = a2s - a1e
    if sep < 0 or sep >= 3000:
        return None
    sub_seq = pseq[a1s:a2e]
    if len(sub_seq) > 3600:
        sub_seq = pseq[a1s:a1e] + ("N" * 10) + pseq[a2s:a2e]
        l1 = a1e - a1s
        idx_to_tx = [a1s + i for i in range(l1)] + [-1] * 10 + [a2s + i for i in range(a2e - a2s)]
    else:
        idx_to_tx = list(range(a1s, a2e))

    rna_seq = sub_seq.replace("T", "U")
    ss, mfe = RNA.fold(rna_seq)
    pt = RNA.ptable(ss)

    inter_pairs = {}
    for loc_i in range(1, len(ss) + 1):
        loc_j = pt[loc_i]
        if loc_j == 0:
            continue
        ti = idx_to_tx[loc_i - 1]
        tj = idx_to_tx[loc_j - 1]
        if ti < 0 or tj < 0:
            continue
        if (a1s <= ti < a1e and a2s <= tj < a2e) or (a2s <= ti < a2e and a1s <= tj < a1e):
            inter_pairs[ti] = tj

    n_inter_bp = len(inter_pairs) // 2
    if n_inter_bp < 35:
        return None

    # Pairwise duplex alignment of arm1 vs revcomp(arm2)
    s1 = pseq[a1s:a1e]
    s2rc = revcomp(pseq[a2s:a2e])
    dup_aln = Align.PairwiseAligner()
    dup_aln.mode = "local"
    dup_aln.match_score = 3.0
    dup_aln.mismatch_score = -2.0
    dup_aln.open_gap_score = -7.0
    dup_aln.extend_gap_score = -2.0
    aln = dup_aln.align(s1, s2rc)[0]
    duplex_partner = {}
    duplex_bp = 0
    for (p1s, p1e), (p2s, p2e) in zip(aln.aligned[0], aln.aligned[1]):
        for off in range(p1e - p1s):
            tx1 = a1s + int(p1s) + off
            tx2 = a2e - 1 - (int(p2s) + off)
            duplex_partner[tx1] = tx2
            duplex_partner[tx2] = tx1
            b1, b2 = pseq[tx1], pseq[tx2]
            if (b1, b2) in (("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")):
                duplex_bp += 1

    arm1_paired = sorted(t for t in inter_pairs if a1s <= t < a1e)
    arm2_paired = sorted(t for t in inter_pairs if a2s <= t < a2e)
    stem1_s, stem1_e = arm1_paired[0], arm1_paired[-1] + 1
    stem2_s, stem2_e = arm2_paired[0], arm2_paired[-1] + 1

    def compute_disruption_distances(arm_s: int, arm_e: int, stem_s: int, stem_e: int):
        disrupted = [t for t in range(stem_s, stem_e) if t not in inter_pairs]
        runs = []
        i = 0
        while i < len(disrupted):
            j = i
            while j + 1 < len(disrupted) and disrupted[j + 1] == disrupted[j] + 1:
                j += 1
            run = disrupted[i:j + 1]
            is_1x1 = (
                len(run) == 1
                and (run[0] - 1) in inter_pairs
                and (run[0] + 1) in inter_pairs
                and (inter_pairs[run[0] - 1] - inter_pairs[run[0] + 1] == 2)
            )
            runs.append((run[0], run[-1], not is_1x1))
            i = j + 1

        any_starts = [x[0] for x in runs]
        any_ends = [x[1] for x in runs]
        maj_starts = [x[0] for x in runs if x[2]]
        maj_ends = [x[1] for x in runs if x[2]]

        dist_down_any, dist_up_any, dist_down_major, dist_up_major = {}, {}, {}, {}
        for t in range(arm_s, arm_e):
            idx = bisect.bisect_right(any_starts, t)
            dist_down_any[t] = (any_starts[idx] - t) if idx < len(any_starts) else -1
            idx2 = bisect.bisect_left(any_ends, t) - 1
            dist_up_any[t] = (t - any_ends[idx2]) if idx2 >= 0 else -1

            idxm = bisect.bisect_right(maj_starts, t)
            dist_down_major[t] = (maj_starts[idxm] - t) if idxm < len(maj_starts) else -1
            idxm2 = bisect.bisect_left(maj_ends, t) - 1
            dist_up_major[t] = (t - maj_ends[idxm2]) if idxm2 >= 0 else -1
        return dist_down_any, dist_up_any, dist_down_major, dist_up_major

    d1_da, d1_ua, d1_dm, d1_um = compute_disruption_distances(a1s, a1e, stem1_s, stem1_e)
    d2_da, d2_ua, d2_dm, d2_um = compute_disruption_distances(a2s, a2e, stem2_s, stem2_e)

    pos_info = {}
    for arm_idx, (as_, ae_, ss_, se_, d_da, d_ua, d_dm, d_um) in enumerate([
        (a1s, a1e, stem1_s, stem1_e, d1_da, d1_ua, d1_dm, d1_um),
        (a2s, a2e, stem2_s, stem2_e, d2_da, d2_ua, d2_dm, d2_um),
    ], start=1):
        for t in range(as_, ae_):
            pb = pseq[t]
            in_stem = (ss_ <= t < se_)
            opp_tx = -1
            opp_base = ""
            pair_state = "outside_stem"
            pair_class = "outside_stem"
            if t in inter_pairs:
                opp_tx = inter_pairs[t]
                opp_base = pseq[opp_tx]
                pair_state = f"{pb}:{opp_base}"
                if pb == "A" and opp_base == "T":
                    pair_class = "A:U"
                elif pb == "T" and opp_base == "A":
                    pair_class = "U:A"
                elif (pb, opp_base) in (("G", "T"), ("T", "G")):
                    pair_class = "wobble_GU"
                else:
                    pair_class = "WC_GC"
            elif in_stem:
                if (t - 1) in inter_pairs and (t + 1) in inter_pairs and (inter_pairs[t - 1] - inter_pairs[t + 1] == 2):
                    opp_tx = inter_pairs[t + 1] + 1
                    opp_base = pseq[opp_tx]
                    pair_state = f"{pb}:{opp_base}_mm1x1"
                    pair_class = f"{pb}:{opp_base}_mm"
                elif t in duplex_partner:
                    opp_tx = duplex_partner[t]
                    opp_base = pseq[opp_tx]
                    if (pb, opp_base) == ("A", "T"):
                        pair_state = "A:T_dup"
                        pair_class = "A:U"
                    elif (pb, opp_base) == ("T", "A"):
                        pair_state = "T:A_dup"
                        pair_class = "U:A"
                    elif (pb, opp_base) in (("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")):
                        pair_state = f"{pb}:{opp_base}_dup"
                        pair_class = "WC_or_wobble_dup"
                    else:
                        pair_state = f"{pb}:{opp_base}_mm_dup"
                        pair_class = f"{pb}:{opp_base}_mm"
                else:
                    pair_state = "unpaired_loop_bulge"
                    pair_class = "unpaired_loop_bulge"

            prev_b = pseq[t - 1] if t > 0 else "N"
            next_b = pseq[t + 1] if t + 1 < len(pseq) else "N"
            opp_5p_of_opp = pseq[opp_tx + 1] if (opp_tx >= 0 and opp_tx + 1 < len(pseq)) else ""
            opp_3p_of_opp = pseq[opp_tx - 1] if (opp_tx >= 1) else ""
            opp_dinuc_for_cpa = (opp_base + opp_5p_of_opp) if (opp_base and opp_5p_of_opp) else ""
            opp_dinuc_for_tpg = (opp_3p_of_opp + opp_base) if (opp_base and opp_3p_of_opp) else ""

            pos_info[t] = {
                "arm": arm_idx,
                "in_stem": in_stem,
                "pair_state": pair_state,
                "pair_class": pair_class,
                "opp_tx": opp_tx,
                "opp_base": opp_base,
                "prev_b": prev_b,
                "next_b": next_b,
                "opp_dinuc_for_cpa": opp_dinuc_for_cpa,
                "opp_dinuc_for_tpg": opp_dinuc_for_tpg,
                "dist_down_any": d_da[t],
                "dist_up_any": d_ua[t],
                "dist_down_major": d_dm[t],
                "dist_up_major": d_um[t],
            }

    return {
        "n_inter_bp": n_inter_bp,
        "duplex_bp": duplex_bp,
        "mfe": float(mfe),
        "stem1": (stem1_s, stem1_e),
        "stem2": (stem2_s, stem2_e),
        "pos_info": pos_info,
    }


def _fold_worker(batch):
    tb = py2bit.open(str(WORK_CACHE / "hg38.2bit"))
    out = []
    failed = 0
    for h in batch:
        parts = []
        for _, _, es, ee in h["ex_blocks"]:
            s = tb.sequence(h["pchrom"], es, ee).upper()
            if h["pstrand"] == "-":
                s = revcomp(s)
            parts.append(s)
        pseq = "".join(parts)
        a1, a2 = h["arm1"], h["arm2"]
        fold = fold_and_annotate_hairpin(pseq, a1[0], a1[1], a2[0], a2[1])
        if fold is None:
            failed += 1
            continue
        stem1_s, stem1_e = fold["stem1"]
        stem2_s, stem2_e = fold["stem2"]
        scov1 = sum(1 for x in range(stem1_s, stem1_e) if x in h["p_to_r"])
        scov2 = sum(1 for x in range(stem2_s, stem2_e) if x in h["p_to_r"])
        sarms = (1 if scov1 >= 35 else 0) + (1 if scov2 >= 35 else 0)
        if sarms < 1:
            failed += 1
            continue
        h["pseq"] = pseq
        h["fold"] = fold
        h["arms_covered"] = sarms
        h["class"] = "two_arm_hairpin" if sarms == 2 else "one_arm_hairpin"
        h["cov1"] = scov1
        h["cov2"] = scov2
        out.append(h)
    tb.close()
    return out, failed


def _align_retro_worker(args):
    mode, tasks = args
    tb = py2bit.open(str(WORK_CACHE / "hg38.2bit"))
    chroms = tb.chroms()
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -3.0
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -1.0

    def get_tx(chrom, strand, exs):
        ordered = exs if strand == "+" else list(reversed(exs))
        seqs, ex_blocks = [], []
        pos = 0
        for es, ee in ordered:
            s = tb.sequence(chrom, es, ee).upper()
            if strand == "-":
                s = revcomp(s)
            seqs.append(s)
            ex_blocks.append((pos, pos + len(s), es, ee))
            pos += len(s)
        return "".join(seqs), ex_blocks

    tx_cache = {}
    out = []

    for r, tx_list in tasks:
        rc, rs, re_, rstr = r["chrom"], r["start"], r["end"], r["strand"]
        clen = chroms[rc]
        best = None

        for tid, pchrom, pstrand, exs, features, ttype in tx_list:
            if tid not in tx_cache:
                tx_cache[tid] = get_tx(pchrom, pstrand, exs)
            pseq, ex_blocks = tx_cache[tid]
            L = len(pseq)
            if L > 30000:
                continue

            pad = min(6000, L + 1000)
            ws, we = max(0, rs - pad), min(clen, re_ + pad)
            rseq = tb.sequence(rc, ws, we).upper()
            if rstr == "-":
                rseq = revcomp(rseq)

            # Fast 13-mer diagonal anchoring (wider +-1200 bp band so internal Alu indels don't cut off 3' UTR arms)
            k = 13
            pidx = collections.defaultdict(list)
            for i in range(0, L - k, 4):
                km = pseq[i:i + k]
                if "N" not in km:
                    pidx[km].append(i)
            diag_bins = collections.Counter()
            hits_by_bin = collections.defaultdict(list)
            for j in range(0, len(rseq) - k, 2):
                km = rseq[j:j + k]
                if km in pidx:
                    pts = pidx[km]
                    if len(pts) > 10:
                        continue
                    for i in pts:
                        b = (j - i) // 100
                        diag_bins[b] += 1
                        hits_by_bin[b].append((i, j))
            if not diag_bins:
                continue
            top_b, top_cnt = diag_bins.most_common(1)[0]
            if top_cnt < 5:
                continue
            pts = []
            for db in range(top_b - 12, top_b + 13):
                pts.extend(hits_by_bin.get(db, []))
            p_min = max(0, min(p for p, _ in pts) - 600)
            p_max = min(L, max(p for p, _ in pts) + 600)
            r_min = max(0, min(q for _, q in pts) - 600)
            r_max = min(len(rseq), max(q for _, q in pts) + 600)

            if mode == "hairpin":
                near = any(
                    (p_min < a1[1] and p_max > a1[0]) or (p_min < a2[1] and p_max > a2[0])
                    for a1, a2, _ in features
                )
                if not near:
                    continue
            elif mode == "unpaired_alu":
                near = any(p_min < a[1] and p_max > a[0] for a in features)
                if not near:
                    continue

            psub = pseq[p_min:p_max]
            rsub = rseq[r_min:r_max]
            if len(psub) * len(rsub) > 1.5e8:
                continue

            aln = aligner.align(psub, rsub)[0]
            p_blocks = aln.aligned[0]
            r_blocks = aln.aligned[1]
            p_aln_s = int(p_blocks[0][0]) + p_min
            p_aln_e = int(p_blocks[-1][1]) + p_min
            r_aln_s = int(r_blocks[0][0]) + r_min
            r_aln_e = int(r_blocks[-1][1]) + r_min

            if rstr == "+":
                retro_g_start = ws + r_aln_s
                retro_g_end = ws + r_aln_e
            else:
                retro_g_start = we - r_aln_e
                retro_g_end = we - r_aln_s

            hit_exons = [
                (bs, be, es, ee)
                for bs, be, es, ee in ex_blocks
                if min(be, p_aln_e) - max(bs, p_aln_s) >= 20
            ]
            exons_hit = len(hit_exons)
            parent_intron_loss_bp = 0
            if exons_hit >= 2:
                pg_min = min(x[2] for x in hit_exons)
                pg_max = max(x[3] for x in hit_exons)
                parent_intron_loss_bp = (pg_max - pg_min) - (retro_g_end - retro_g_start)

            p_to_r = {}
            n_match = 0
            n_aligned = 0
            for (ps, pe), (qs, qe) in zip(p_blocks, r_blocks):
                for off in range(pe - ps):
                    tx_i = p_min + int(ps) + off
                    r_off = r_min + int(qs) + off
                    rb = rseq[r_off]
                    rgpos = (ws + r_off) if rstr == "+" else (we - 1 - r_off)
                    p_to_r[tx_i] = (rb, rgpos)
                    n_aligned += 1
                    if pseq[tx_i] == rb:
                        n_match += 1
            if n_aligned < 100 or (n_match / n_aligned) < 0.72:
                continue

            if mode == "hairpin":
                for a1, a2, hp_type in features:
                    cov1 = sum(1 for x in range(a1[0], a1[1]) if x in p_to_r)
                    cov2 = sum(1 for x in range(a2[0], a2[1]) if x in p_to_r)
                    arms = (1 if cov1 >= 35 else 0) + (1 if cov2 >= 35 else 0)
                    if arms < 1:
                        continue
                    non_arm_aligned = sum(
                        1 for x in p_to_r
                        if not (a1[0] <= x < a1[1]) and not (a2[0] <= x < a2[1])
                    )
                    if non_arm_aligned < 60 and exons_hit < 2:
                        continue
                    non_arm_match = sum(
                        1 for x, (rb, _) in p_to_r.items()
                        if not (a1[0] <= x < a1[1]) and not (a2[0] <= x < a2[1]) and pseq[x] == rb
                    )
                    non_arm_id = (non_arm_match / non_arm_aligned) if non_arm_aligned > 0 else (n_match / n_aligned)
                    if non_arm_id < 0.74:
                        continue

                    cand = {
                        "rank": (arms, cov1 + cov2, float(aln.score)),
                        "class": "two_arm_hairpin" if arms == 2 else "one_arm_hairpin",
                        "hairpin_type": hp_type,
                        "transcript_type": ttype,
                        "arms_covered": arms,
                        "cov1": cov1,
                        "cov2": cov2,
                        "aln_score": float(aln.score),
                        "aln_identity": n_match / n_aligned,
                        "non_arm_aligned": non_arm_aligned,
                        "non_arm_identity": non_arm_id,
                        "exons_hit": exons_hit,
                        "parent_intron_loss_bp": parent_intron_loss_bp,
                        "retro": r,
                        "retro_g_start": retro_g_start,
                        "retro_g_end": retro_g_end,
                        "tid": tid,
                        "pchrom": pchrom,
                        "pstrand": pstrand,
                        "ex_blocks": ex_blocks,
                        "arm1": a1,
                        "arm2": a2,
                        "pseq_len": L,
                        "p_aln_span": (p_aln_s, p_aln_e),
                        "p_to_r": p_to_r,
                    }
                    if best is None or cand["rank"] > best["rank"]:
                        best = cand

            elif mode == "unpaired_alu":
                for a1 in features:
                    cov1 = sum(1 for x in range(a1[0], a1[1]) if x in p_to_r)
                    if cov1 < 35:
                        continue
                    non_arm_aligned = sum(1 for x in p_to_r if not (a1[0] <= x < a1[1]))
                    if non_arm_aligned < 60 and exons_hit < 2:
                        continue
                    non_arm_match = sum(
                        1 for x, (rb, _) in p_to_r.items()
                        if not (a1[0] <= x < a1[1]) and pseq[x] == rb
                    )
                    non_arm_id = (non_arm_match / non_arm_aligned) if non_arm_aligned > 0 else (n_match / n_aligned)
                    if non_arm_id < 0.74:
                        continue
                    cand = {
                        "rank": (1, cov1, float(aln.score)),
                        "class": "unpaired_alu",
                        "hairpin_type": "unpaired_Alu",
                        "transcript_type": ttype,
                        "arms_covered": 1,
                        "cov1": cov1,
                        "cov2": 0,
                        "aln_score": float(aln.score),
                        "aln_identity": n_match / n_aligned,
                        "non_arm_aligned": non_arm_aligned,
                        "non_arm_identity": non_arm_id,
                        "exons_hit": exons_hit,
                        "parent_intron_loss_bp": parent_intron_loss_bp,
                        "retro": r,
                        "retro_g_start": retro_g_start,
                        "retro_g_end": retro_g_end,
                        "tid": tid,
                        "pchrom": pchrom,
                        "pstrand": pstrand,
                        "ex_blocks": ex_blocks,
                        "arm1": a1,
                        "arm2": None,
                        "pseq_len": L,
                        "p_aln_span": (p_aln_s, p_aln_e),
                        "p_to_r": p_to_r,
                    }
                    if best is None or cand["rank"] > best["rank"]:
                        best = cand

            elif mode == "nonrepetitive":
                if exons_hit < 2 or parent_intron_loss_bp < 100 or n_aligned < 300:
                    continue
                cand = {
                    "rank": (exons_hit, n_aligned, float(aln.score)),
                    "class": "nonrepetitive",
                    "hairpin_type": "nonrepetitive",
                    "transcript_type": ttype,
                    "arms_covered": 0,
                    "cov1": n_aligned,
                    "cov2": 0,
                    "aln_score": float(aln.score),
                    "aln_identity": n_match / n_aligned,
                    "non_arm_aligned": n_aligned,
                    "non_arm_identity": n_match / n_aligned,
                    "exons_hit": exons_hit,
                    "parent_intron_loss_bp": parent_intron_loss_bp,
                    "retro": r,
                    "retro_g_start": retro_g_start,
                    "retro_g_end": retro_g_end,
                    "tid": tid,
                    "pchrom": pchrom,
                    "pstrand": pstrand,
                    "ex_blocks": ex_blocks,
                    "arm1": (p_aln_s, p_aln_e, "+", "nonrep", -1, -1),
                    "arm2": None,
                    "pseq_len": L,
                    "p_aln_span": (p_aln_s, p_aln_e),
                    "p_to_r": p_to_r,
                }
                if best is None or cand["rank"] > best["rank"]:
                    best = cand

        if best is not None:
            out.append(best)

    tb.close()
    return out


def collapse_dna_duplicated_retrocopies(hits: list[dict], tb: py2bit.TwoBitFile) -> tuple[list[dict], list[dict]]:
    chroms = tb.chroms()
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -3.0
    aligner.open_gap_score = -8.0
    aligner.extend_gap_score = -2.0

    def get_flanks(chrom, s, e, strand):
        cl = chroms[chrom]
        up = tb.sequence(chrom, max(0, s - 1000), s).upper()
        dn = tb.sequence(chrom, e, min(cl, e + 1000)).upper()
        if strand == "-":
            up, dn = revcomp(dn), revcomp(up)
        return up, dn

    filtered = []
    excluded = []
    for h in hits:
        r = h["retro"]
        if h["exons_hit"] >= 2 and h["parent_intron_loss_bp"] < 50:
            excluded.append((r["retro_id"], "introns_retained"))
            continue
        ex_blocks = h["ex_blocks"]
        pas, pae = h["p_aln_span"]
        pg_coords = [
            tx_pos_to_genomic(pas, h["pstrand"], ex_blocks),
            tx_pos_to_genomic(pae - 1, h["pstrand"], ex_blocks),
        ]
        pg_s, pg_e = min(pg_coords), max(pg_coords) + 1
        r_up, r_dn = get_flanks(r["chrom"], h["retro_g_start"], h["retro_g_end"], r["strand"])
        p_up, p_dn = get_flanks(h["pchrom"], pg_s, pg_e, h["pstrand"])
        up_score = aligner.score(r_up, p_up) if len(r_up) >= 200 and len(p_up) >= 200 else 0
        dn_score = aligner.score(r_dn, p_dn) if len(r_dn) >= 200 and len(p_dn) >= 200 else 0
        if h["exons_hit"] < 2 and (up_score > 600 or dn_score > 600):
            excluded.append((r["retro_id"], f"parent_flank_homolog_{up_score:.0f}_{dn_score:.0f}"))
            continue
        h["_flanks"] = (r_up, r_dn)
        filtered.append(h)

    by_gene = collections.defaultdict(list)
    for h in filtered:
        by_gene[h["retro"]["gid"]].append(h)

    kept = []
    collapsed = []
    for gid, group in by_gene.items():
        group.sort(key=lambda x: x["rank"], reverse=True)
        reps = []
        for h in group:
            u1, d1 = h["_flanks"]
            is_dup = False
            for rep in reps:
                u2, d2 = rep["_flanks"]
                us = aligner.score(u1, u2) if len(u1) >= 200 and len(u2) >= 200 else 0
                ds = aligner.score(d1, d2) if len(d1) >= 200 and len(d2) >= 200 else 0
                if us > 600 or ds > 600:
                    is_dup = True
                    collapsed.append((h["retro"]["retro_id"], rep["retro"]["retro_id"], f"flank_dup_{us:.0f}_{ds:.0f}"))
                    break
            if not is_dup:
                reps.append(h)
        for rep in reps:
            rep.pop("_flanks", None)
            kept.append(rep)

    return kept, excluded + collapsed


# ==============================================================================
# STAGE 1: DISCOVER
# ==============================================================================
def stage_discover():
    t0 = time.time()
    ensure_downloads()
    print("[discover] Loading RepeatMasker & GENCODE v44 (mature protein_coding + lncRNA) ...", flush=True)
    alus, lowc, all_rep = load_rmsk_features()
    alu_starts = {c: [x[0] for x in v] for c, v in alus.items()}
    lowc_merged = {c: merge_intervals(v) for c, v in lowc.items()}
    rep_merged = {c: merge_intervals(v) for c, v in all_rep.items()}

    tx_meta, gene_txs, gene_spans, gene_by_name, proc_pseudo = parse_gencode_v44()
    retros, n_ucsc_raw, n_gc_added = build_retrocopy_catalog(gene_spans, gene_by_name, proc_pseudo)
    parent_gids = set(r["gid"] for r in retros)
    print(
        f"[discover] Catalog: {len(retros)} deduplicated retrocopies "
        f"({n_ucsc_raw} raw ucscRetro9 + {n_gc_added} gencode_pp) across {len(parent_gids)} parent genes [{time.time()-t0:.1f}s]",
        flush=True,
    )

    tb = py2bit.open(str(WORK_CACHE / "hg38.2bit"))

    def get_tx_seq(chrom, strand, exs):
        ordered = exs if strand == "+" else list(reversed(exs))
        parts = []
        for es, ee in ordered:
            s = tb.sequence(chrom, es, ee).upper()
            if strand == "-":
                s = revcomp(s)
            parts.append(s)
        return "".join(parts)

    gene_hp_txs = {}
    gene_unpaired_txs = {}
    gene_nonrep_txs = {}
    n_non_alu_ir_genes = 0

    for gid in parent_gids:
        best_hp_by_key = {}
        best_unpaired = None
        best_canon = None
        gene_has_any_ir = False

        txs_sorted = sorted(
            gene_txs[gid],
            key=lambda x: (1 if x[2] else 0, len(x[1]), sum(e - s for s, e in x[1])),
            reverse=True,
        )

        for idx_t, (tid, exs, is_canon, ttype) in enumerate(txs_sorted):
            chrom, strand = tx_meta[tid][0], tx_meta[tid][1]
            ta = find_tx_alus(chrom, strand, exs, alus[chrom], alu_starts[chrom])
            irs = []
            for i in range(len(ta)):
                for j in range(i + 1, len(ta)):
                    if ta[i][2] != ta[j][2] and 0 <= (ta[j][0] - ta[i][1]) < 3000:
                        irs.append((ta[i], ta[j], "inverted_Alu"))

            if idx_t < 2:
                tseq = get_tx_seq(chrom, strand, exs)
                alu_spans = [(a[0], a[1]) for a in ta]
                non_alu_irs = find_denovo_non_alu_irs(tseq, alu_spans, max_sep=3000)
                if non_alu_irs:
                    for a1, a2 in non_alu_irs:
                        irs.append((a1, a2, "non_Alu_IR"))

            if irs:
                gene_has_any_ir = True
                if any(x[2] == "non_Alu_IR" for x in irs) and not any(x[2] == "inverted_Alu" for x in irs):
                    n_non_alu_ir_genes += 1
                key = tuple(sorted((a[4], a[5], b[4], b[5], a[0] // 100, b[0] // 100, ht) for a, b, ht in irs))
                tlen = sum(e - s for s, e in exs)
                score = (1 if is_canon else 0, len(exs), tlen)
                if key not in best_hp_by_key or score > best_hp_by_key[key][0]:
                    best_hp_by_key[key] = (score, tid, chrom, strand, exs, irs, ttype)
            elif ta and best_unpaired is None:
                best_unpaired = (tid, chrom, strand, exs, ta, ttype)

            if best_canon is None:
                best_canon = (tid, chrom, strand, exs, [], ttype)

        if best_hp_by_key:
            gene_hp_txs[gid] = [(v[1], v[2], v[3], v[4], v[5], v[6]) for v in best_hp_by_key.values()]
        elif best_unpaired is not None and not gene_has_any_ir:
            gene_unpaired_txs[gid] = [best_unpaired]
        if best_canon is not None:
            gene_nonrep_txs[gid] = [best_canon]

    tb.close()

    hp_retros = [r for r in retros if r["gid"] in gene_hp_txs]
    ua_retros = [r for r in retros if r["gid"] in gene_unpaired_txs]
    nr_by_gene = collections.defaultdict(list)
    for r in retros:
        if r["gid"] not in gene_hp_txs and r["gid"] in gene_nonrep_txs:
            nr_by_gene[r["gid"]].append(r)
    nr_candidates = [max(nr_by_gene[g], key=lambda x: (x["proc_introns"], x["axtScore"])) for g in sorted(nr_by_gene)]
    rng = np.random.default_rng(304)
    if len(nr_candidates) > 500:
        idx = sorted(rng.choice(len(nr_candidates), size=500, replace=False))
        nr_candidates = [nr_candidates[i] for i in idx]

    print(
        f"[discover] Hairpin parents={len(gene_hp_txs)} (non-Alu-only={n_non_alu_ir_genes}) -> {len(hp_retros)} retrocopies; "
        f"Unpaired-Alu parents={len(gene_unpaired_txs)} -> {len(ua_retros)} retrocopies; "
        f"Nonrepetitive sample={len(nr_candidates)} [{time.time()-t0:.1f}s]",
        flush=True,
    )

    n_workers = min(8, os.cpu_count() or 4)

    def run_pool(mode, rlist, tx_map):
        tasks = [(r, tx_map[r["gid"]]) for r in rlist]
        chunks = [(mode, tasks[i::n_workers]) for i in range(n_workers)]
        res = []
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for part in ex.map(_align_retro_worker, chunks):
                res.extend(part)
        return res

    hp_hits_raw = run_pool("hairpin", hp_retros, gene_hp_txs)
    print(f"[discover] Raw mature hairpin hits: {len(hp_hits_raw)} [{time.time()-t0:.1f}s]", flush=True)
    ua_hits_raw = run_pool("unpaired_alu", ua_retros, gene_unpaired_txs)
    print(f"[discover] Raw unpaired-Alu hits: {len(ua_hits_raw)} [{time.time()-t0:.1f}s]", flush=True)
    nr_hits_raw = run_pool("nonrepetitive", nr_candidates, gene_nonrep_txs)
    print(f"[discover] Raw nonrepetitive hits: {len(nr_hits_raw)} [{time.time()-t0:.1f}s]", flush=True)

    # Parallel ViennaRNA folding across 8 cores!
    fold_chunks = [hp_hits_raw[i::n_workers] for i in range(n_workers)]
    hp_folded = []
    failed_fold = 0
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for part, nfail in ex.map(_fold_worker, fold_chunks):
            hp_folded.extend(part)
            failed_fold += nfail
    print(f"[discover] ViennaRNA-confirmed hairpin hits (>=35 inter-arm bp): {len(hp_folded)} (dropped {failed_fold}) [{time.time()-t0:.1f}s]", flush=True)

    tb = py2bit.open(str(WORK_CACHE / "hg38.2bit"))

    def get_full_tx(pchrom, pstrand, ex_blocks):
        parts = []
        for _, _, es, ee in ex_blocks:
            s = tb.sequence(pchrom, es, ee).upper()
            if pstrand == "-":
                s = revcomp(s)
            parts.append(s)
        return "".join(parts)

    hp_kept, hp_dropped = collapse_dna_duplicated_retrocopies(hp_folded, tb)
    ua_kept, ua_dropped = collapse_dna_duplicated_retrocopies(ua_hits_raw, tb)
    nr_kept, nr_dropped = collapse_dna_duplicated_retrocopies(nr_hits_raw, tb)
    for h in ua_kept + nr_kept:
        h["pseq"] = get_full_tx(h["pchrom"], h["pstrand"], h["ex_blocks"])
    tb.close()

    # Keep up to 350 nonrepetitive controls (matching Anthropic's 377 scale)
    nr_kept.sort(key=lambda x: x["retro"]["retro_id"])
    if len(nr_kept) > 350:
        nr_kept = nr_kept[:350]

    print(
        f"[discover] FINAL independent cohorts: hairpin={len(hp_kept)} "
        f"(two-arm={sum(h['arms_covered']==2 for h in hp_kept)}, one-arm={sum(h['arms_covered']==1 for h in hp_kept)}, "
        f"dropped_dna_dup={len(hp_dropped)}); unpaired_alu={len(ua_kept)} (dropped={len(ua_dropped)}); "
        f"nonrepetitive={len(nr_kept)} [{time.time()-t0:.1f}s]",
        flush=True,
    )

    ckpt = {
        "catalog_stats": {
            "dedup_retrocopies": len(retros),
            "raw_ucsc_retro9": n_ucsc_raw,
            "gencode_pp_added": n_gc_added,
            "unique_parent_genes": len(parent_gids),
            "hairpin_parent_genes": len(gene_hp_txs),
            "non_alu_only_ir_genes": n_non_alu_ir_genes,
            "unpaired_alu_parent_genes": len(gene_unpaired_txs),
            "hp_dropped_dna_dups": hp_dropped,
            "ua_dropped_dna_dups": ua_dropped,
            "nr_dropped_dna_dups": nr_dropped,
        },
        "hairpin": hp_kept,
        "unpaired_alu": ua_kept,
        "nonrepetitive": nr_kept,
        "lowc_merged": lowc_merged,
        "rep_merged": rep_merged,
    }
    with open(WORK_CACHE / "stage1_discover.pkl", "wb") as f:
        pickle.dump(ckpt, f)
    print(f"[discover] Saved stage1_discover.pkl in {time.time()-t0:.1f}s", flush=True)


# ==============================================================================
# STAGE 2: PRIMATE EPO_EXTENDED POLARIZATION & WGBS METHYLATION
# ==============================================================================
def fetch_epo_region(chrom: str, start0: int, end0: int) -> list[dict]:
    """Fetch and cache Ensembl Compara EPO_EXTENDED primate alignment for GRCh38 [start0, end0)."""
    c = chrom.replace("chr", "")
    key = f"{chrom}_{start0}_{end0}"
    cache_file = EPO_CACHE / f"{key}.json.gz"
    if cache_file.exists():
        with gzip.open(cache_file, "rt") as f:
            return json.load(f)

    url = f"https://rest.ensembl.org/alignment/region/human/{c}:{start0 + 1}-{end0}:1?species_set_group=primates&method=EPO_EXTENDED"
    for attempt in range(5):
        try:
            r = requests.get(url, headers={"Content-Type": "application/json"}, timeout=45)
            if r.status_code == 200:
                data = r.json()
                with gzip.open(cache_file, "wt") as f:
                    json.dump(data, f)
                return data
            elif r.status_code == 429:
                wait = float(r.headers.get("Retry-After", 2.0)) + attempt
                time.sleep(wait)
            elif r.status_code == 400:
                # Region outside alignment or invalid
                with gzip.open(cache_file, "wt") as f:
                    json.dump([], f)
                return []
            else:
                time.sleep(1.5 * (attempt + 1))
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    return []


def parse_epo_columns(epo_data: list[dict]) -> dict[int, dict[str, str]]:
    """
    Convert Ensembl EPO_EXTENDED JSON into a map:
      hg38_0based_pos -> {species_name: base_on_hg38_plus_strand}
    """
    pos_map: dict[int, dict[str, str]] = {}
    for blk in epo_data:
        alns = blk.get("alignments", [])
        hs = None
        others = []
        for a in alns:
            sp = a.get("species", "")
            if sp == "homo_sapiens":
                hs = a
            elif sp and sp[0].islower():
                others.append(a)
        if hs is None:
            continue
        hs_seq = hs["seq"].upper()
        hs_strand = int(hs.get("strand", 1))
        hs_start0 = int(hs["start"]) - 1
        hs_end0 = int(hs["end"])
        cur_pos = hs_start0 if hs_strand == 1 else (hs_end0 - 1)
        step = 1 if hs_strand == 1 else -1

        other_seqs = [(a["species"], a["seq"].upper()) for a in others]
        for col_idx, hb in enumerate(hs_seq):
            if hb == "-":
                continue
            gpos = cur_pos
            cur_pos += step
            # Normalize to hg38 '+' strand
            if gpos not in pos_map:
                pos_map[gpos] = {}
            for sp, oseq in other_seqs:
                if col_idx >= len(oseq):
                    continue
                ob = oseq[col_idx]
                if ob in ("A", "C", "G", "T"):
                    if hs_strand == -1:
                        ob = comp_base(ob)
                    # Keep first if species duplicated in block
                    if sp not in pos_map[gpos]:
                        pos_map[gpos][sp] = ob
    return pos_map


def fetch_wgbs_region(chrom: str, start0: int, end0: int, track: str) -> dict[int, float]:
    """Fetch and cache Loyfer et al. 2023 Human Methylation Atlas WGBS signal for [start0, end0)."""
    key = f"{track}_{chrom}_{start0}_{end0}"
    cache_file = WGBS_CACHE / f"{key}.json.gz"
    if cache_file.exists():
        with gzip.open(cache_file, "rt") as f:
            raw = json.load(f)
        return {int(k): float(v) for k, v in raw.items()}

    url = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track={track};chrom={chrom};start={start0};end={end0}"
    out = {}
    for attempt in range(4):
        try:
            r = requests.get(url, timeout=30)
            if r.status_code == 200:
                j = r.json()
                for rec in j.get(track, []):
                    s, e, val = int(rec["start"]), int(rec["end"]), float(rec["value"])
                    for p in range(s, e):
                        out[p] = val
                with gzip.open(cache_file, "wt") as f:
                    json.dump(out, f)
                return out
            else:
                time.sleep(1.0 * (attempt + 1))
        except Exception:
            time.sleep(1.0 * (attempt + 1))
    return out


def collect_genomic_intervals_for_tx_spans(h: dict, spans: list[tuple[int, int]], pad: int = 5) -> list[tuple[str, int, int]]:
    """Convert transcript spans to merged genomic intervals on parent chrom."""
    ex_blocks = h["ex_blocks"]
    pstrand = h["pstrand"]
    pchrom = h["pchrom"]
    ivs = []
    for s, e in spans:
        for bs, be, es, ee in ex_blocks:
            os_ = max(s, bs)
            oe_ = min(e, be)
            if oe_ <= os_:
                continue
            if pstrand == "+":
                gs, ge = es + (os_ - bs), es + (oe_ - bs)
            else:
                gs, ge = ee - (oe_ - bs), ee - (os_ - bs)
            ivs.append((max(0, gs - pad), ge + pad))
    merged = merge_intervals(ivs)
    # Coalesce nearby intervals within 400 bp to reduce API calls
    coalesced = []
    for s, e in merged:
        if coalesced and s - coalesced[-1][1] <= 400 and (e - coalesced[-1][0]) <= 4000:
            coalesced[-1] = (coalesced[-1][0], max(coalesced[-1][1], e))
        else:
            coalesced.append((s, e))
    return [(pchrom, s, e) for s, e in coalesced]


def stage_polarize():
    t0 = time.time()
    with open(WORK_CACHE / "stage1_discover.pkl", "rb") as f:
        ckpt = pickle.load(f)

    hp_hits = ckpt["hairpin"]
    ua_hits = ckpt["unpaired_alu"]
    nr_hits = ckpt["nonrepetitive"]

    # Build unique genomic query list for Ensembl EPO_EXTENDED
    epo_queries = set()
    # 1. Hairpin parent arms + retrocopy arm loci
    for h in hp_hits:
        s1, e1 = h["fold"]["stem1"]
        s2, e2 = h["fold"]["stem2"]
        for iv in collect_genomic_intervals_for_tx_spans(h, [(s1, e1), (s2, e2)], pad=10):
            epo_queries.add(iv)
        # Retrocopy aligned arm genomic span (for insertion-time dating & Follow-up #2 CpG conservation!)
        r_gpos = [
            h["p_to_r"][x][1]
            for (s, e) in ((s1, e1), (s2, e2))
            for x in range(s, e)
            if x in h["p_to_r"]
        ]
        if r_gpos:
            rs, re_ = max(0, min(r_gpos) - 10), max(r_gpos) + 11
            # Chunk if span > 4000 bp (e.g. big insertion inside retrocopy)
            if re_ - rs <= 4500:
                epo_queries.add((h["retro"]["chrom"], rs, re_))
            else:
                for (s, e) in ((s1, e1), (s2, e2)):
                    ag = [h["p_to_r"][x][1] for x in range(s, e) if x in h["p_to_r"]]
                    if ag:
                        epo_queries.add((h["retro"]["chrom"], max(0, min(ag) - 10), max(ag) + 11))

    # 2. Unpaired-Alu parent arms
    for h in ua_hits:
        a1 = h["arm1"]
        for iv in collect_genomic_intervals_for_tx_spans(h, [(a1[0], a1[1])], pad=10):
            epo_queries.add(iv)

    # 3. Nonrepetitive controls: take up to 1500 bp middle slice of aligned parent exons per locus
    for h in nr_hits:
        pas, pae = h["p_aln_span"]
        if pae - pas > 1500:
            mid = (pas + pae) // 2
            pas, pae = mid - 750, mid + 750
        for iv in collect_genomic_intervals_for_tx_spans(h, [(pas, pae)], pad=5):
            if iv[2] - iv[1] <= 4500:
                epo_queries.add(iv)
            else:
                epo_queries.add((iv[0], iv[1], iv[1] + 2000))

    epo_list = sorted(epo_queries)
    print(f"[polarize] Total unique Ensembl EPO_EXTENDED queries: {len(epo_list)} (cached hits skip network)", flush=True)

    done = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(fetch_epo_region, c, s, e): (c, s, e) for c, s, e in epo_list}
        for fut in as_completed(futs):
            _ = fut.result()
            done += 1
            if done % 100 == 0 or done == len(epo_list):
                print(f"[polarize] EPO fetched {done}/{len(epo_list)} [{time.time()-t0:.1f}s]", flush=True)

    # 4. Fetch Loyfer et al. 2023 WGBS methylation across 6 primary human cell types for hairpin retrocopy arm loci
    wgbs_queries = set()
    for h in hp_hits:
        s1, e1 = h["fold"]["stem1"]
        s2, e2 = h["fold"]["stem2"]
        for (s, e) in ((s1, e1), (s2, e2)):
            ag = [h["p_to_r"][x][1] for x in range(s, e) if x in h["p_to_r"]]
            if ag:
                rs, re_ = max(0, min(ag) - 5), max(ag) + 6
                if re_ - rs <= 5000:
                    for tr in WGBS_TRACKS:
                        wgbs_queries.add((h["retro"]["chrom"], rs, re_, tr))

    wgbs_list = sorted(wgbs_queries)
    print(f"[polarize] Fetching Loyfer 2023 WGBS methylation ({len(wgbs_list)} track-region queries) ...", flush=True)
    wdone = 0
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(fetch_wgbs_region, c, s, e, tr): (c, s, e, tr) for c, s, e, tr in wgbs_list}
        for fut in as_completed(futs):
            _ = fut.result()
            wdone += 1
            if wdone % 150 == 0 or wdone == len(wgbs_list):
                print(f"[polarize] WGBS fetched {wdone}/{len(wgbs_list)} [{time.time()-t0:.1f}s]", flush=True)

    print(f"[polarize] Stage 2 complete in {time.time()-t0:.1f}s", flush=True)


# ==============================================================================
# STAGE 3: ANALYZE ALL FALSIFICATION TESTS + FOLLOW-UP #2
# ==============================================================================
def build_epo_lookup_for_intervals(ivs: list[tuple[str, int, int]]) -> dict[int, dict[str, str]]:
    combined: dict[int, dict[str, str]] = {}
    for c, s, e in ivs:
        data = fetch_epo_region(c, s, e)
        pm = parse_epo_columns(data)
        for pos, sp_dict in pm.items():
            if pos not in combined:
                combined[pos] = sp_dict
            else:
                combined[pos].update(sp_dict)
    return combined


def orient_species_bases(sp_dict: dict[str, str], strand: str) -> dict[str, str]:
    if strand == "+":
        return sp_dict
    return {sp: comp_base(b) for sp, b in sp_dict.items()}


def polarize_site(
    parent_base: str,
    retro_base: str,
    sp_bases_oriented: dict[str, str],
    prev_sp_bases: dict[str, str],
    next_sp_bases: dict[str, str],
) -> dict[str, Any]:
    """
    Polarize a parent-vs-retrocopy position using 20+ Ensembl EPO_EXTENDED primates.
    Returns:
      - n_outgroups: number of primate outgroups with ACGT call
      - polar_status:
          'parent_ancestral' if >=2 outgroups AND majority (>=60%) match parent_base
                             (and if OWM covered, OWM doesn't strongly contradict parent!)
          'retro_ancestral'  if >=2 outgroups AND majority match retro_base (parent mutated!)
          'ambiguous'        otherwise
      - macaque_status:
          'parent_ancestral' if >=1 macaque (rhesus/cynomolgus) covered and all covered macaques match parent_base
          'retro_ancestral'  if >=1 macaque covered and matches retro_base
          'uncovered_or_ambig' otherwise
      - is_cpg_ancestral: True if ancestral consensus dinucleotide (prev, cur) or (cur, next) is 'CG'
    """
    n_out = len(sp_bases_oriented)
    if n_out < 2:
        polar_status = "uncovered"
        anc_base = ""
        n_match_parent = 0
    else:
        cnts = collections.Counter(sp_bases_oriented.values())
        top_b, top_c = cnts.most_common(1)[0]
        n_match_parent = cnts.get(parent_base, 0)
        n_match_retro = cnts.get(retro_base, 0)
        if top_b == parent_base and top_c / n_out >= 0.60:
            polar_status = "parent_ancestral"
            anc_base = parent_base
        elif top_b == retro_base and top_c / n_out >= 0.60 and retro_base != parent_base:
            polar_status = "retro_ancestral"
            anc_base = retro_base
        else:
            polar_status = "ambiguous"
            anc_base = top_b

    # Strict macaque-only outgroup polarization (rhesus Mmul_10 / cynomolgus)
    mac_calls = [sp_bases_oriented[sp] for sp in MACAQUE_SPECIES if sp in sp_bases_oriented]
    if not mac_calls:
        mac_status = "uncovered"
    elif all(b == parent_base for b in mac_calls):
        mac_status = "parent_ancestral"
    elif retro_base != parent_base and all(b == retro_base for b in mac_calls):
        mac_status = "retro_ancestral"
    else:
        mac_status = "ambiguous"

    # Check if ancestral sequence was CpG (either prev-cur == CG or cur-next == CG in >=40% of covered outgroups)
    n_prev_cg = sum(1 for sp, b in sp_bases_oriented.items() if prev_sp_bases.get(sp) == "C" and b == "G")
    n_prev_tot = sum(1 for sp in sp_bases_oriented if sp in prev_sp_bases)
    n_next_cg = sum(1 for sp, b in sp_bases_oriented.items() if b == "C" and next_sp_bases.get(sp) == "G")
    n_next_tot = sum(1 for sp in sp_bases_oriented if sp in next_sp_bases)
    is_cpg_anc = (
        (n_prev_tot >= 2 and n_prev_cg / n_prev_tot >= 0.40)
        or (n_next_tot >= 2 and n_next_cg / n_next_tot >= 0.40)
    )

    return {
        "n_outgroups": n_out,
        "n_match_parent": n_match_parent,
        "polar_status": polar_status,
        "macaque_status": mac_status,
        "anc_base": anc_base,
        "is_cpg_ancestral": is_cpg_anc,
    }


def bootstrap_excess_ci(df: pd.DataFrame, group_col: str | None = None, n_boot: int = 10000, seed: int = 304):
    """
    Bootstrap 95% CI for pooled (A->G rate - T->C rate) in percentage points,
    resampling either over copies (group_col=None) or over parent genes (group_col='parent_gene').
    """
    if len(df) == 0:
        return {"excess_pp": 0.0, "ci_lo": 0.0, "ci_hi": 0.0, "ag_pct": 0.0, "tc_pct": 0.0}
    if group_col is None:
        ag = df["n_AG"].to_numpy(dtype=float)
        a = df["n_A"].to_numpy(dtype=float)
        tc = df["n_TC"].to_numpy(dtype=float)
        t = df["n_T"].to_numpy(dtype=float)
    else:
        g = df.groupby(group_col)[["n_AG", "n_A", "n_TC", "n_T"]].sum()
        ag = g["n_AG"].to_numpy(dtype=float)
        a = g["n_A"].to_numpy(dtype=float)
        tc = g["n_TC"].to_numpy(dtype=float)
        t = g["n_T"].to_numpy(dtype=float)

    ag_rate = 100.0 * ag.sum() / max(1.0, a.sum())
    tc_rate = 100.0 * tc.sum() / max(1.0, t.sum())
    obs = ag_rate - tc_rate
    n = len(ag)
    if n < 2:
        return {"excess_pp": obs, "ci_lo": obs, "ci_hi": obs, "ag_pct": ag_rate, "tc_pct": tc_rate}
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    b_ag = 100.0 * ag[idx].sum(axis=1) / np.maximum(1.0, a[idx].sum(axis=1))
    b_tc = 100.0 * tc[idx].sum(axis=1) / np.maximum(1.0, t[idx].sum(axis=1))
    diff = b_ag - b_tc
    lo, hi = np.percentile(diff, [2.5, 97.5])
    return {
        "ag_pct": round(float(ag_rate), 3),
        "tc_pct": round(float(tc_rate), 3),
        "excess_pp": round(float(obs), 3),
        "ci_lo": round(float(lo), 3),
        "ci_hi": round(float(hi), 3),
        "p_boot_two_sided": round(float(2.0 * min(np.mean(diff <= 0), np.mean(diff >= 0))), 6),
    }


def paired_wilcoxon_ag_tc(df: pd.DataFrame) -> dict[str, Any]:
    sub = df[(df["n_A"] >= 5) & (df["n_T"] >= 5)].copy()
    if len(sub) < 3:
        return {"n": int(len(sub)), "stat": None, "p_two_sided": None, "p_greater": None}
    r_ag = sub["n_AG"] / sub["n_A"]
    r_tc = sub["n_TC"] / sub["n_T"]
    diff = (r_ag - r_tc).to_numpy()
    if np.all(diff == 0):
        return {"n": int(len(sub)), "stat": 0.0, "p_two_sided": 1.0, "p_greater": 0.5}
    w_two = stats.wilcoxon(r_ag, r_tc, alternative="two-sided", zero_method="wilcox")
    w_gt = stats.wilcoxon(r_ag, r_tc, alternative="greater", zero_method="wilcox")
    return {
        "n": int(len(sub)),
        "median_ag_pct": round(float(100.0 * np.median(r_ag)), 3),
        "median_tc_pct": round(float(100.0 * np.median(r_tc)), 3),
        "mean_diff_pp": round(float(100.0 * np.mean(diff)), 3),
        "frac_ag_gt_tc": round(float(np.mean(diff > 0)), 4),
        "stat": float(w_two.statistic),
        "p_two_sided": float(w_two.pvalue),
        "p_greater": float(w_gt.pvalue),
    }


def binom_cluster_p(k_ag: int, k_tc: int, n_a: int, n_t: int) -> float:
    """One-sided binomial P-value testing whether k_ag out of (k_ag + k_tc) exceeds expected n_a / (n_a + n_t)."""
    tot = k_ag + k_tc
    if tot == 0 or (n_a + n_t) == 0:
        return 1.0
    p0 = n_a / (n_a + n_t)
    return float(stats.binomtest(k_ag, tot, p0, alternative="greater").pvalue)


def stage_analyze():
    t0 = time.time()
    with open(WORK_CACHE / "stage1_discover.pkl", "rb") as f:
        ckpt = pickle.load(f)

    hp_hits = ckpt["hairpin"]
    ua_hits = ckpt["unpaired_alu"]
    nr_hits = ckpt["nonrepetitive"]
    lowc_merged = ckpt["lowc_merged"]
    rep_merged = ckpt["rep_merged"]
    lowc_starts = {c: [x[0] for x in v] for c, v in lowc_merged.items()}
    rep_starts = {c: [x[0] for x in v] for c, v in rep_merged.items()}

    print(f"[analyze] Scoring {len(hp_hits)} hairpin, {len(ua_hits)} unpaired-Alu, {len(nr_hits)} nonrepetitive retrocopies ...", flush=True)

    # ------------------------------------------------------------------
    # 1. Score EVERY site in Hairpin retrocopies (with full structural,
    #    primate outgroup, retrocopy ortholog, CpG restoration, and WGBS data)
    # ------------------------------------------------------------------
    site_rows = []
    locus_rows = []
    wgbs_records = []  # for Follow-up #2 WGBS analysis

    for h in hp_hits:
        r = h["retro"]
        pseq = h["pseq"]
        L = len(pseq)
        pchrom, pstrand = h["pchrom"], h["pstrand"]
        ex_blocks = h["ex_blocks"]
        fold = h["fold"]
        s1, e1 = fold["stem1"]
        s2, e2 = fold["stem2"]
        lc_seq = is_low_complexity_mask(pseq)

        # Parent EPO lookup
        p_ivs = collect_genomic_intervals_for_tx_spans(h, [(s1, e1), (s2, e2)], pad=10)
        p_epo = build_epo_lookup_for_intervals(p_ivs)

        # Retrocopy EPO lookup (for insertion-time dating & CpG preservation!)
        r_gpos_all = [
            h["p_to_r"][x][1]
            for (s, e) in ((s1, e1), (s2, e2))
            for x in range(s, e)
            if x in h["p_to_r"]
        ]
        r_ivs = []
        if r_gpos_all:
            rs, re_ = max(0, min(r_gpos_all) - 10), max(r_gpos_all) + 11
            if re_ - rs <= 4500:
                r_ivs = [(r["chrom"], rs, re_)]
            else:
                for (s, e) in ((s1, e1), (s2, e2)):
                    ag = [h["p_to_r"][x][1] for x in range(s, e) if x in h["p_to_r"]]
                    if ag:
                        r_ivs.append((r["chrom"], max(0, min(ag) - 10), max(ag) + 11))
        r_epo = build_epo_lookup_for_intervals(r_ivs)

        # Determine TRUE oldest primate ortholog of THIS retrocopy locus:
        # require >=50% of aligned arm bases covered AND >=88% sequence identity to human retrocopy
        # (human-OWM orthologs are ~92-94% identical; unrelated paralogous Alus in NWM/lemurs are ~75-85%!)
        r_bases_by_gpos = {
            h["p_to_r"][x][1]: h["p_to_r"][x][0]
            for (s, e) in ((s1, e1), (s2, e2))
            for x in range(s, e)
            if x in h["p_to_r"]
        }
        n_arm_sites_total = len(r_bases_by_gpos)
        sp_cov_counts = collections.Counter()
        sp_match_counts = collections.Counter()
        for rgp, h_rb in r_bases_by_gpos.items():
            sp_or = orient_species_bases(r_epo.get(rgp, {}), r["strand"])
            for sp, ob in sp_or.items():
                if sp in PRIMATE_RANK:
                    sp_cov_counts[sp] += 1
                    if ob == h_rb:
                        sp_match_counts[sp] += 1
        present_primates = [
            sp for sp, cnt in sp_cov_counts.items()
            if n_arm_sites_total > 0
            and (cnt / n_arm_sites_total) >= 0.50
            and (sp_match_counts[sp] / max(1, cnt)) >= 0.88
        ]
        present_primates.sort(key=lambda sp: PRIMATE_RANK[sp])
        oldest_primate = present_primates[-1] if present_primates else "human_specific"
        oldest_primate_mya = PRIMATE_MYA.get(oldest_primate, 0.0)

        # Load WGBS methylation across 6 human tissues for this retrocopy's aligned arms
        wgbs_by_pos: dict[int, list[float]] = collections.defaultdict(list)
        wgbs_by_pos_tissue: dict[int, dict[str, float]] = collections.defaultdict(dict)
        for (s, e) in ((s1, e1), (s2, e2)):
            ag = [h["p_to_r"][x][1] for x in range(s, e) if x in h["p_to_r"]]
            if not ag:
                continue
            wrs, wre = max(0, min(ag) - 5), max(ag) + 6
            if wre - wrs <= 5000:
                for tr in WGBS_TRACKS:
                    wmap = fetch_wgbs_region(r["chrom"], wrs, wre, tr)
                    for pos_w, val_w in wmap.items():
                        wgbs_by_pos[pos_w].append(val_w)
                        wgbs_by_pos_tissue[pos_w][tr] = val_w

        # Per-locus accumulators:
        #   c_sym      : PRIMARY clean symmetric set (polarized + lowc-excl + parent/anc CpG excl + symmetric CpA/TpG excl)
        #   c_cpg3     : polarized + lowc-excl + CpG excluded in parent OR ancestral OR retrocopy (standard comparative masking)
        #   c_prim     : polarized + lowc-excl + parent/anc CpG excl (retains CpA->CpG / TpG->CpG)
        #   c_mac      : strict macaque-only outgroup (symmetric non-CpG/CpA/TpG)
        #   c_raw      : unpolarized raw (symmetric non-CpG/CpA/TpG)
        #   c_cpg_incl : polarized + lowc-excl (all CpGs included)
        c_sym = collections.Counter()
        c_cpg3 = collections.Counter()
        c_prim = collections.Counter()
        c_mac = collections.Counter()
        c_raw = collections.Counter()
        c_cpg_incl = collections.Counter()
        n_sub_all_sym = 0
        n_sub_all_prim = 0
        dated_ag_tot = dated_ag_shared = dated_tc_tot = dated_tc_shared = 0

        arm1_g = [tx_pos_to_genomic(x, pstrand, ex_blocks) for x in (s1, e1 - 1)]
        arm2_g = [tx_pos_to_genomic(x, pstrand, ex_blocks) for x in (s2, e2 - 1)]
        arm_subclass = "two_arm" if h["arms_covered"] == 2 else ("one_arm_3p_only" if h["cov2"] >= 35 else "one_arm_5p_only")

        locus_site_indices = []
        for arm_id, (as_, ae_) in enumerate(((s1, e1), (s2, e2)), start=1):
            for x in range(as_, ae_):
                if x not in h["p_to_r"]:
                    continue
                pb = pseq[x]
                rb, rgpos = h["p_to_r"][x]
                if pb not in "ACGT" or rb not in "ACGT":
                    continue
                pgpos = tx_pos_to_genomic(x, pstrand, ex_blocks)
                if pgpos < 0:
                    continue
                prev_g = tx_pos_to_genomic(x - 1, pstrand, ex_blocks) if x > 0 else -1
                next_g = tx_pos_to_genomic(x + 1, pstrand, ex_blocks) if x + 1 < L else -1

                sp_cur = orient_species_bases(p_epo.get(pgpos, {}), pstrand)
                sp_prev = orient_species_bases(p_epo.get(prev_g, {}), pstrand) if prev_g >= 0 else {}
                sp_next = orient_species_bases(p_epo.get(next_g, {}), pstrand) if next_g >= 0 else {}

                pol = polarize_site(pb, rb, sp_cur, sp_prev, sp_next)

                prev_b = pseq[x - 1] if x > 0 else "N"
                next_b = pseq[x + 1] if x + 1 < L else "N"
                prev_rgpos = h["p_to_r"][x - 1][1] if (x - 1) in h["p_to_r"] else -1
                next_rgpos = h["p_to_r"][x + 1][1] if (x + 1) in h["p_to_r"] else -1
                retro_prev_b = h["p_to_r"][x - 1][0] if (x - 1) in h["p_to_r"] else "N"
                retro_next_b = h["p_to_r"][x + 1][0] if (x + 1) in h["p_to_r"] else "N"

                is_cpg_parent = (pb == "C" and next_b == "G") or (pb == "G" and prev_b == "C")
                is_cpg_retro = (rb == "C" and retro_next_b == "G") or (rb == "G" and retro_prev_b == "C")
                is_cpg_either = is_cpg_parent or pol["is_cpg_ancestral"]
                is_cpg_any3 = is_cpg_either or is_cpg_retro
                is_cpa_or_tpg = (pb == "A" and prev_b == "C") or (pb == "T" and next_b == "G")
                is_rmsk_lowc = pos_in_merged(pgpos, lowc_merged[pchrom], lowc_starts[pchrom])
                is_lowc = lc_seq[x] or is_rmsk_lowc

                pi = fold["pos_info"].get(x, {})
                pair_state = pi.get("pair_state", "unknown")
                pair_class = pi.get("pair_class", "unknown")
                opp_base = pi.get("opp_base", "")
                opp_dinuc_cpa = pi.get("opp_dinuc_for_cpa", "")
                opp_dinuc_tpg = pi.get("opp_dinuc_for_tpg", "")

                cpg_rest_class = "other"
                if pb == "A":
                    if prev_b == "C":
                        if pair_class == "A:C_mm" and opp_dinuc_cpa == "CG":
                            cpg_rest_class = "CpA_opp_CpG_AC"
                        elif pair_class == "A:C_mm":
                            cpg_rest_class = "CpA_opp_C_other_AC"
                        elif pair_class == "A:U" and opp_dinuc_cpa == "TG":
                            cpg_rest_class = "CpA_opp_UpG_AU"
                        elif pair_class == "A:U":
                            cpg_rest_class = "CpA_opp_U_other_AU"
                        else:
                            cpg_rest_class = "CpA_other_pair"
                    else:
                        if pair_class == "A:C_mm":
                            cpg_rest_class = "nonCpA_AC"
                        elif pair_class == "A:U":
                            cpg_rest_class = "nonCpA_AU"
                        elif pair_class in ("A:G_mm", "A:A_mm"):
                            cpg_rest_class = "nonCpA_AG_AA"
                        else:
                            cpg_rest_class = "nonCpA_unpaired"
                elif pb == "T":
                    if next_b == "G":
                        if opp_dinuc_tpg == "CG":
                            cpg_rest_class = "TpG_opp_CpG_TC_ctrl"
                        elif opp_dinuc_tpg == "CA":
                            cpg_rest_class = "TpG_opp_CpA_TC_ctrl"
                        else:
                            cpg_rest_class = "TpG_other_TC_ctrl"
                    else:
                        cpg_rest_class = "nonTpG_T"

                r_sp_cur = orient_species_bases(r_epo.get(rgpos, {}), r["strand"])
                oldest_base = r_sp_cur.get(oldest_primate, "") if oldest_primate != "human_specific" else ""

                # WGBS methylation at retrocopy CpG
                wgbs_vals = []
                wgbs_cpg_type = ""
                cpg_partner_rgpos = -1
                if pb == "A" and prev_b == "C" and rb == "G" and retro_prev_b == "C" and prev_rgpos >= 0 and abs(rgpos - prev_rgpos) == 1:
                    wgbs_cpg_type = "restored_CpG_from_CpA"
                    cpg_partner_rgpos = prev_rgpos
                    wgbs_vals = wgbs_by_pos.get(rgpos, []) or wgbs_by_pos.get(prev_rgpos, [])
                elif pb == "G" and prev_b == "C" and rb == "G" and retro_prev_b == "C" and prev_rgpos >= 0 and abs(rgpos - prev_rgpos) == 1:
                    wgbs_cpg_type = "ancestral_intact_CpG"
                    cpg_partner_rgpos = prev_rgpos
                    wgbs_vals = wgbs_by_pos.get(rgpos, []) or wgbs_by_pos.get(prev_rgpos, [])
                elif pb == "T" and next_b == "G" and rb == "C" and retro_next_b == "G" and next_rgpos >= 0 and abs(rgpos - next_rgpos) == 1:
                    wgbs_cpg_type = "restored_CpG_from_TpG"
                    cpg_partner_rgpos = next_rgpos
                    wgbs_vals = wgbs_by_pos.get(rgpos, []) or wgbs_by_pos.get(next_rgpos, [])

                wgbs_mean = float(np.mean(wgbs_vals)) if wgbs_vals else np.nan

                n_prim_retro_cov = n_prim_retro_cpg = n_prim_retro_cpa = n_prim_retro_tpg = 0
                if wgbs_cpg_type in ("restored_CpG_from_CpA", "ancestral_intact_CpG", "restored_CpG_from_TpG") and cpg_partner_rgpos >= 0:
                    r_sp_part = orient_species_bases(r_epo.get(cpg_partner_rgpos, {}), r["strand"])
                    for sp in present_primates:
                        b_cur = r_sp_cur.get(sp, "")
                        b_prt = r_sp_part.get(sp, "")
                        if b_cur in "ACGT" and b_prt in "ACGT":
                            n_prim_retro_cov += 1
                            din = (b_prt + b_cur) if wgbs_cpg_type != "restored_CpG_from_TpG" else (b_cur + b_prt)
                            if din == "CG":
                                n_prim_retro_cpg += 1
                            elif din == "CA":
                                n_prim_retro_cpa += 1
                            elif din == "TG":
                                n_prim_retro_tpg += 1
                    wt = wgbs_by_pos_tissue.get(rgpos, wgbs_by_pos_tissue.get(cpg_partner_rgpos, {}))
                    wgbs_records.append({
                        "retro_id": r["retro_id"],
                        "parent_gene": r["gname"],
                        "arms_covered": h["arms_covered"],
                        "arm_subclass": arm_subclass,
                        "retro_chrom": r["chrom"],
                        "retro_pos_0based": rgpos,
                        "parent_chrom": pchrom,
                        "parent_pos_0based": pgpos,
                        "wgbs_cpg_type": wgbs_cpg_type,
                        "cpg_rest_class": cpg_rest_class,
                        "polar_status": pol["polar_status"],
                        "is_low_complexity": is_lowc,
                        "oldest_primate": oldest_primate,
                        "oldest_primate_mya": oldest_primate_mya,
                        "n_prim_retro_cov": n_prim_retro_cov,
                        "n_prim_retro_cpg": n_prim_retro_cpg,
                        "n_prim_retro_cpa": n_prim_retro_cpa,
                        "n_prim_retro_tpg": n_prim_retro_tpg,
                        "wgbs_n_tissues": len(wgbs_vals),
                        "wgbs_mean_meth": wgbs_mean,
                        "wgbs_ovary_meth": wt.get("ovaryEpMerged", np.nan),
                        "wgbs_bloodT_meth": wt.get("bloodTMerged", np.nan),
                        "wgbs_neuron_meth": wt.get("neuronMerged", np.nan),
                    })

                sub_type = f"{pb}>{rb}" if pb != rb else "unchanged"

                if not is_lowc:
                    if not is_cpg_parent and not is_cpa_or_tpg:
                        c_raw[f"n_{pb}"] += 1
                        if pb != rb:
                            c_raw[f"n_{pb}{rb}"] += 1
                    if pol["polar_status"] == "parent_ancestral":
                        c_cpg_incl[f"n_{pb}"] += 1
                        if pb != rb:
                            c_cpg_incl[f"n_{pb}{rb}"] += 1
                        if not is_cpg_either:
                            c_prim[f"n_{pb}"] += 1
                            if pb != rb:
                                c_prim[f"n_{pb}{rb}"] += 1
                                n_sub_all_prim += 1
                        if not is_cpg_any3:
                            c_cpg3[f"n_{pb}"] += 1
                            if pb != rb:
                                c_cpg3[f"n_{pb}{rb}"] += 1
                        if not is_cpg_either and not is_cpa_or_tpg:
                            c_sym[f"n_{pb}"] += 1
                            if pb != rb:
                                c_sym[f"n_{pb}{rb}"] += 1
                                n_sub_all_sym += 1
                            if pb == "A" and rb == "G" and oldest_base in "ACGT":
                                dated_ag_tot += 1
                                if oldest_base == "G":
                                    dated_ag_shared += 1
                            elif pb == "T" and rb == "C" and oldest_base in "ACGT":
                                dated_tc_tot += 1
                                if oldest_base == "C":
                                    dated_tc_shared += 1
                    if pol["macaque_status"] == "parent_ancestral" and not is_cpg_either and not is_cpa_or_tpg:
                        c_mac[f"n_{pb}"] += 1
                        if pb != rb:
                            c_mac[f"n_{pb}{rb}"] += 1

                locus_site_indices.append(len(site_rows))
                site_rows.append({
                    "parent_chrom": pchrom,
                    "parent_pos_0based": pgpos,
                    "parent_pos_1based": pgpos + 1,
                    "parent_strand": pstrand,
                    "parent_gene": r["gname"],
                    "parent_gene_id": r["gid"],
                    "transcript_id": h["tid"],
                    "transcript_type": h["transcript_type"],
                    "retro_id": r["retro_id"],
                    "retro_chrom": r["chrom"],
                    "retro_pos_0based": rgpos,
                    "retro_strand": r["strand"],
                    "arms_covered": h["arms_covered"],
                    "arm_subclass": arm_subclass,
                    "hairpin_type": h["hairpin_type"],
                    "arm_idx": arm_id,
                    "parent_base": pb,
                    "retro_base": rb,
                    "is_changed": int(pb != rb),
                    "sub_type": sub_type,
                    "polar_ancestral_status": pol["polar_status"],
                    "macaque_ancestral_status": pol["macaque_status"],
                    "outgroup_support_n": pol["n_outgroups"],
                    "is_cpg_parent": int(is_cpg_parent),
                    "is_cpg_ancestral": int(pol["is_cpg_ancestral"]),
                    "is_cpg_retro": int(is_cpg_retro),
                    "is_cpa_or_tpg": int(is_cpa_or_tpg),
                    "is_low_complexity": int(is_lowc),
                    "context_5p": prev_b,
                    "context_3p": next_b,
                    "trinuc": f"{prev_b}{pb}{next_b}",
                    "pair_state": pair_state,
                    "pair_class": pair_class,
                    "opp_base": opp_base,
                    "cpg_restoration_class": cpg_rest_class,
                    "dist_down_any": pi.get("dist_down_any", -1),
                    "dist_up_any": pi.get("dist_up_any", -1),
                    "dist_down_major": pi.get("dist_down_major", -1),
                    "dist_up_major": pi.get("dist_up_major", -1),
                    "oldest_primate_ortholog": oldest_primate,
                    "oldest_primate_base": oldest_base,
                    "wgbs_mean_meth": round(wgbs_mean, 4) if not np.isnan(wgbs_mean) else "",
                })

        # Compute cluster stats on clean symmetric non-CpG/CpA/TpG counts (zero ancestral CpG deamination artifact!)
        nA, nAG = c_sym["n_A"], c_sym["n_AG"]
        nT, nTC = c_sym["n_T"], c_sym["n_TC"]
        nG, nGA = c_sym["n_G"], c_sym["n_GA"]
        nC, nCT = c_sym["n_C"], c_sym["n_CT"]

        p_ag = binom_cluster_p(nAG, nTC, nA, nT)
        p_tc = binom_cluster_p(nTC, nAG, nT, nA)
        p_ga = binom_cluster_p(nGA, nCT, nG, nC)
        p_ct = binom_cluster_p(nCT, nGA, nC, nG)

        frac_ag_all = (nAG / n_sub_all_sym) if n_sub_all_sym > 0 else 0.0
        frac_tc_all = (nTC / n_sub_all_sym) if n_sub_all_sym > 0 else 0.0
        frac_ga_all = (nGA / n_sub_all_sym) if n_sub_all_sym > 0 else 0.0
        frac_ct_all = (nCT / n_sub_all_sym) if n_sub_all_sym > 0 else 0.0

        # Also check dense >=5 & >=70% under parent+anc+retro CpG exclusion (where n_sub_all_cpg3 excludes CpA->CpG/TpG->CpG)
        n_sub_cpg3 = sum(v for k, v in c_cpg3.items() if len(k) == 4 and k.startswith("n_") and k[2] != k[3])
        dense_ag_5_70 = int(nAG >= 5 and frac_ag_all >= 0.70)
        dense_tc_5_70 = int(nTC >= 5 and frac_tc_all >= 0.70)
        dense_ga_5_70 = int(nGA >= 5 and frac_ga_all >= 0.70)
        dense_ct_5_70 = int(nCT >= 5 and frac_ct_all >= 0.70)
        dense_ag_1e4 = int(p_ag < 1e-4)
        dense_ag_1e3 = int(p_ag < 1e-3)
        dense_ag_1e2 = int(p_ag < 1e-2)
        dense_tc_1e4 = int(p_tc < 1e-4)
        dense_tc_1e3 = int(p_tc < 1e-3)
        dense_tc_1e2 = int(p_tc < 1e-2)
        dense_ga_1e4 = int(p_ga < 1e-4)
        dense_ct_1e4 = int(p_ct < 1e-4)

        for idx_s in locus_site_indices:
            site_rows[idx_s]["is_dense_cluster_1e4"] = dense_ag_1e4
            site_rows[idx_s]["is_dense_cluster_1e3"] = dense_ag_1e3
            site_rows[idx_s]["is_dense_cluster_1e2"] = dense_ag_1e2
            site_rows[idx_s]["is_dense_cluster_5_70"] = dense_ag_5_70

        locus_rows.append({
            "retro_id": r["retro_id"],
            "retro_name": r["name"],
            "source": r["source"],
            "parent_gene": r["gname"],
            "parent_gene_id": r["gid"],
            "transcript_id": h["tid"],
            "transcript_type": h["transcript_type"],
            "hairpin_type": h["hairpin_type"],
            "arms_covered": h["arms_covered"],
            "arm_subclass": arm_subclass,
            "parent_chrom": pchrom,
            "parent_strand": pstrand,
            "parent_arm1_start": min(arm1_g),
            "parent_arm1_end": max(arm1_g) + 1,
            "parent_arm2_start": min(arm2_g),
            "parent_arm2_end": max(arm2_g) + 1,
            "retro_chrom": r["chrom"],
            "retro_start": h["retro_g_start"],
            "retro_end": h["retro_g_end"],
            "retro_strand": r["strand"],
            "exons_hit": h["exons_hit"],
            "parent_intron_loss_bp": h["parent_intron_loss_bp"],
            "aln_identity": round(h["aln_identity"], 4),
            "non_arm_identity": round(h["non_arm_identity"], 4),
            "cov_arm1_bp": h["cov1"],
            "cov_arm2_bp": h["cov2"],
            "hairpin_inter_bp": fold["n_inter_bp"],
            "hairpin_mfe_kcal": round(fold["mfe"], 2),
            "oldest_primate_ortholog": oldest_primate,
            "oldest_primate_mya": oldest_primate_mya,
            "n_primates_with_retro": len(present_primates),
            # Primary clean polarized (symmetric non-CpG / non-CpA / non-TpG, lowc excluded)
            "n_A": nA, "n_AG": nAG, "rate_AG_pct": round(100.0 * nAG / max(1, nA), 3),
            "n_T": nT, "n_TC": nTC, "rate_TC_pct": round(100.0 * nTC / max(1, nT), 3),
            "n_G": nG, "n_GA": nGA, "rate_GA_pct": round(100.0 * nGA / max(1, nG), 3),
            "n_C": nC, "n_CT": nCT, "rate_CT_pct": round(100.0 * nCT / max(1, nC), 3),
            "n_all_subs": n_sub_all_sym,
            "frac_AG_of_all_subs": round(frac_ag_all, 4),
            "binom_p_AG": p_ag,
            "binom_p_TC": p_tc,
            "binom_p_GA": p_ga,
            "binom_p_CT": p_ct,
            "dense_AG_5_70": dense_ag_5_70,
            "dense_TC_5_70": dense_tc_5_70,
            "dense_GA_5_70": dense_ga_5_70,
            "dense_CT_5_70": dense_ct_5_70,
            "dense_AG_1e4": dense_ag_1e4,
            "dense_AG_1e3": dense_ag_1e3,
            "dense_AG_1e2": dense_ag_1e2,
            "dense_TC_1e4": dense_tc_1e4,
            "dense_TC_1e3": dense_tc_1e3,
            "dense_TC_1e2": dense_tc_1e2,
            "dense_GA_1e4": dense_ga_1e4,
            "dense_CT_1e4": dense_ct_1e4,
            # Standard 3-way CpG exclusion (parent OR ancestral OR retrocopy CpG excluded)
            "cpg3_n_A": c_cpg3["n_A"], "cpg3_n_AG": c_cpg3["n_AG"],
            "cpg3_n_T": c_cpg3["n_T"], "cpg3_n_TC": c_cpg3["n_TC"],
            # Parent+ancestral CpG excluded only (retains CpA->CpG & TpG->CpG)
            "pa_n_A": c_prim["n_A"], "pa_n_AG": c_prim["n_AG"],
            "pa_n_T": c_prim["n_T"], "pa_n_TC": c_prim["n_TC"],
            # Strict macaque outgroup polarized (symmetric non-CpG/CpA/TpG)
            "mac_n_A": c_mac["n_A"], "mac_n_AG": c_mac["n_AG"],
            "mac_n_T": c_mac["n_T"], "mac_n_TC": c_mac["n_TC"],
            "mac_n_G": c_mac["n_G"], "mac_n_GA": c_mac["n_GA"],
            "mac_n_C": c_mac["n_C"], "mac_n_CT": c_mac["n_CT"],
            # CpG-included polarized
            "cpg_incl_n_A": c_cpg_incl["n_A"], "cpg_incl_n_AG": c_cpg_incl["n_AG"],
            "cpg_incl_n_T": c_cpg_incl["n_T"], "cpg_incl_n_TC": c_cpg_incl["n_TC"],
            # Unpolarized raw (symmetric non-CpG/CpA/TpG)
            "raw_n_A": c_raw["n_A"], "raw_n_AG": c_raw["n_AG"],
            "raw_n_T": c_raw["n_T"], "raw_n_TC": c_raw["n_TC"],
            # Insertion-time dating
            "dated_AG_tot": dated_ag_tot, "dated_AG_shared": dated_ag_shared,
            "dated_TC_tot": dated_tc_tot, "dated_TC_shared": dated_tc_shared,
        })

    df_loci = pd.DataFrame(locus_rows)
    df_sites = pd.DataFrame(site_rows)
    df_wgbs = pd.DataFrame(wgbs_records)

    # Rank parent genes by polarized A->G contribution (and by A->G - T->C excess!)
    gene_rank_df = (
        df_loci.groupby("parent_gene", as_index=False)
        .agg(
            n_copies=("retro_id", "count"),
            n_two_arm=("arms_covered", lambda s: int((s == 2).sum())),
            n_A=("n_A", "sum"), n_AG=("n_AG", "sum"),
            n_T=("n_T", "sum"), n_TC=("n_TC", "sum"),
            n_G=("n_G", "sum"), n_GA=("n_GA", "sum"),
            n_C=("n_C", "sum"), n_CT=("n_CT", "sum"),
            n_dense_1e4=("dense_AG_1e4", "sum"),
            n_dense_5_70=("dense_AG_5_70", "sum"),
        )
    )
    gene_rank_df["ag_minus_tc"] = gene_rank_df["n_AG"] - gene_rank_df["n_TC"]
    gene_rank_df["rate_AG_pct"] = (100.0 * gene_rank_df["n_AG"] / gene_rank_df["n_A"].clip(lower=1)).round(3)
    gene_rank_df["rate_TC_pct"] = (100.0 * gene_rank_df["n_TC"] / gene_rank_df["n_T"].clip(lower=1)).round(3)
    gene_rank_df = gene_rank_df.sort_values(["n_AG", "ag_minus_tc"], ascending=False).reset_index(drop=True)
    gene_rank_df["gene_rank_by_AG"] = np.arange(1, len(gene_rank_df) + 1)
    rank_map = dict(zip(gene_rank_df["parent_gene"], gene_rank_df["gene_rank_by_AG"]))
    df_loci["gene_rank_by_AG"] = df_loci["parent_gene"].map(rank_map)
    df_loci = df_loci.sort_values(["gene_rank_by_AG", "n_AG"], ascending=[True, False]).reset_index(drop=True)

    # ------------------------------------------------------------------
    # 2. Score Controls: Unpaired single-Alu & Nonrepetitive coding/UTR
    #    (using exact same symmetric non-CpG / non-CpA / non-TpG filter!)
    # ------------------------------------------------------------------
    def score_control_cohort(cohort_hits, is_nonrep: bool = False):
        rows = []
        for h in cohort_hits:
            r = h["retro"]
            pseq = h["pseq"]
            L = len(pseq)
            pchrom, pstrand = h["pchrom"], h["pstrand"]
            ex_blocks = h["ex_blocks"]
            lc_seq = is_low_complexity_mask(pseq)
            if is_nonrep:
                pas, pae = h["p_aln_span"]
                if pae - pas > 1500:
                    mid = (pas + pae) // 2
                    pas, pae = mid - 750, mid + 750
                spans = [(pas, pae)]
                p_ivs = collect_genomic_intervals_for_tx_spans(h, spans, pad=5)
                p_ivs = [(c, s, min(e, s + 2000) if (e - s) > 4500 else e) for c, s, e in p_ivs]
            else:
                a1 = h["arm1"]
                spans = [(a1[0], a1[1])]
                p_ivs = collect_genomic_intervals_for_tx_spans(h, spans, pad=10)
            p_epo = build_epo_lookup_for_intervals(p_ivs)

            c_sym = collections.Counter()
            c_cpg3 = collections.Counter()
            c_mac = collections.Counter()
            for s, e in spans:
                for x in range(s, e):
                    if x not in h["p_to_r"] or lc_seq[x]:
                        continue
                    pb = pseq[x]
                    rb, _ = h["p_to_r"][x]
                    if pb not in "ACGT" or rb not in "ACGT":
                        continue
                    pgpos = tx_pos_to_genomic(x, pstrand, ex_blocks)
                    if pgpos < 0:
                        continue
                    if pos_in_merged(pgpos, lowc_merged[pchrom], lowc_starts[pchrom]):
                        continue
                    if is_nonrep and pos_in_merged(pgpos, rep_merged[pchrom], rep_starts[pchrom]):
                        continue
                    prev_g = tx_pos_to_genomic(x - 1, pstrand, ex_blocks) if x > 0 else -1
                    next_g = tx_pos_to_genomic(x + 1, pstrand, ex_blocks) if x + 1 < L else -1
                    sp_cur = orient_species_bases(p_epo.get(pgpos, {}), pstrand)
                    sp_prev = orient_species_bases(p_epo.get(prev_g, {}), pstrand) if prev_g >= 0 else {}
                    sp_next = orient_species_bases(p_epo.get(next_g, {}), pstrand) if next_g >= 0 else {}
                    pol = polarize_site(pb, rb, sp_cur, sp_prev, sp_next)
                    prev_b = pseq[x - 1] if x > 0 else "N"
                    next_b = pseq[x + 1] if x + 1 < L else "N"
                    retro_prev_b = h["p_to_r"][x - 1][0] if (x - 1) in h["p_to_r"] else "N"
                    retro_next_b = h["p_to_r"][x + 1][0] if (x + 1) in h["p_to_r"] else "N"
                    is_cpg_pa = (pb == "C" and next_b == "G") or (pb == "G" and prev_b == "C") or pol["is_cpg_ancestral"]
                    is_cpg_r = (rb == "C" and retro_next_b == "G") or (rb == "G" and retro_prev_b == "C")
                    is_cpa_tpg = (pb == "A" and prev_b == "C") or (pb == "T" and next_b == "G")
                    if is_cpg_pa:
                        continue
                    if pol["polar_status"] == "parent_ancestral":
                        if not is_cpg_r:
                            c_cpg3[f"n_{pb}"] += 1
                            if pb != rb:
                                c_cpg3[f"n_{pb}{rb}"] += 1
                        if not is_cpa_tpg:
                            c_sym[f"n_{pb}"] += 1
                            if pb != rb:
                                c_sym[f"n_{pb}{rb}"] += 1
                    if pol["macaque_status"] == "parent_ancestral" and not is_cpa_tpg:
                        c_mac[f"n_{pb}"] += 1
                        if pb != rb:
                            c_mac[f"n_{pb}{rb}"] += 1
            if c_sym["n_A"] + c_sym["n_T"] >= 10:
                rows.append({
                    "retro_id": r["retro_id"], "parent_gene": r["gname"],
                    "n_A": c_sym["n_A"], "n_AG": c_sym["n_AG"],
                    "n_T": c_sym["n_T"], "n_TC": c_sym["n_TC"],
                    "n_G": c_sym["n_G"], "n_GA": c_sym["n_GA"],
                    "n_C": c_sym["n_C"], "n_CT": c_sym["n_CT"],
                    "cpg3_n_A": c_cpg3["n_A"], "cpg3_n_AG": c_cpg3["n_AG"],
                    "cpg3_n_T": c_cpg3["n_T"], "cpg3_n_TC": c_cpg3["n_TC"],
                    "mac_n_A": c_mac["n_A"], "mac_n_AG": c_mac["n_AG"],
                    "mac_n_T": c_mac["n_T"], "mac_n_TC": c_mac["n_TC"],
                })
        return pd.DataFrame(rows)

    df_ua = score_control_cohort(ua_hits, is_nonrep=False)
    df_nr = score_control_cohort(nr_hits, is_nonrep=True)

    df_hp_scored = df_loci[(df_loci["n_A"] + df_loci["n_T"]) >= 10].copy()
    df_two = df_hp_scored[df_hp_scored["arms_covered"] == 2].copy()
    df_one = df_hp_scored[df_hp_scored["arms_covered"] == 1].copy()
    df_one_3p = df_hp_scored[df_hp_scored["arm_subclass"] == "one_arm_3p_only"].copy()
    df_one_5p = df_hp_scored[df_hp_scored["arm_subclass"] == "one_arm_5p_only"].copy()

    def summarize_cohort(df_sub: pd.DataFrame, col_prefix: str = ""):
        nA = int(df_sub[f"{col_prefix}n_A"].sum())
        nAG = int(df_sub[f"{col_prefix}n_AG"].sum())
        nT = int(df_sub[f"{col_prefix}n_T"].sum())
        nTC = int(df_sub[f"{col_prefix}n_TC"].sum())
        res = {
            "n_copies": int(len(df_sub)),
            "n_genes": int(df_sub["parent_gene"].nunique()),
            "n_A": nA, "n_AG": nAG, "rate_AG_pct": round(100.0 * nAG / max(1, nA), 3),
            "n_T": nT, "n_TC": nTC, "rate_TC_pct": round(100.0 * nTC / max(1, nT), 3),
            "excess_AG_minus_TC_pp": round(100.0 * nAG / max(1, nA) - 100.0 * nTC / max(1, nT), 3),
            "ratio_AG_to_TC": round((nAG / max(1, nA)) / max(1e-9, nTC / max(1, nT)), 3),
            "fisher_AG_vs_TC_p": float(stats.fisher_exact([[nAG, nA - nAG], [nTC, nT - nTC]]).pvalue) if (nA > 0 and nT > 0) else 1.0,
        }
        if f"{col_prefix}n_G" in df_sub.columns:
            nG = int(df_sub[f"{col_prefix}n_G"].sum())
            nGA = int(df_sub[f"{col_prefix}n_GA"].sum())
            nC = int(df_sub[f"{col_prefix}n_C"].sum())
            nCT = int(df_sub[f"{col_prefix}n_CT"].sum())
            res.update({
                "n_G": nG, "n_GA": nGA, "rate_GA_pct": round(100.0 * nGA / max(1, nG), 3),
                "n_C": nC, "n_CT": nCT, "rate_CT_pct": round(100.0 * nCT / max(1, nC), 3),
                "excess_GA_minus_CT_pp": round(100.0 * nGA / max(1, nG) - 100.0 * nCT / max(1, nC), 3),
            })
        if col_prefix == "":
            res["boot_copy_95ci"] = bootstrap_excess_ci(df_sub, group_col=None)
            res["boot_gene_95ci"] = bootstrap_excess_ci(df_sub, group_col="parent_gene")
            res["wilcoxon_copy"] = paired_wilcoxon_ag_tc(df_sub)
        return res

    # ------------------------------------------------------------------
    # 3. Leave-Top-Genes-Out & Gene-Level (1-copy-per-gene) Stress Tests
    # ------------------------------------------------------------------
    total_ag_hp = int(df_hp_scored["n_AG"].sum())
    total_tc_hp = int(df_hp_scored["n_TC"].sum())
    total_excess_cnt = max(1, total_ag_hp - total_tc_hp)
    top_genes_ordered = gene_rank_df["parent_gene"].tolist()

    leave_out = {}
    for k in (0, 1, 3, 5, 10, 14):
        drop_set = set(top_genes_ordered[:k])
        sub = df_hp_scored[~df_hp_scored["parent_gene"].isin(drop_set)]
        dropped = df_hp_scored[df_hp_scored["parent_gene"].isin(drop_set)]
        leave_out[f"leave_top_{k}_out"] = {
            "dropped_genes": top_genes_ordered[:k],
            "dropped_AG_share_pct": round(100.0 * dropped["n_AG"].sum() / max(1, total_ag_hp), 2),
            "dropped_excess_share_pct": round(100.0 * (dropped["n_AG"].sum() - dropped["n_TC"].sum()) / total_excess_cnt, 2),
            "remaining": summarize_cohort(sub),
        }

    two_ag_tot = int(df_two["n_AG"].sum())
    two_exc_tot = max(1, two_ag_tot - int(df_two["n_TC"].sum()))
    two_genes_ordered = df_two.groupby("parent_gene")["n_AG"].sum().sort_values(ascending=False).index.tolist()
    leave_out_two = {}
    for k in (0, 1, 2, 3, 5, 7):
        drop_set = set(two_genes_ordered[:k])
        sub = df_two[~df_two["parent_gene"].isin(drop_set)]
        dropped = df_two[df_two["parent_gene"].isin(drop_set)]
        leave_out_two[f"two_arm_leave_top_{k}_out"] = {
            "dropped_genes": two_genes_ordered[:k],
            "dropped_AG_share_pct": round(100.0 * dropped["n_AG"].sum() / max(1, two_ag_tot), 2),
            "dropped_excess_share_pct": round(100.0 * (dropped["n_AG"].sum() - dropped["n_TC"].sum()) / two_exc_tot, 2),
            "remaining": summarize_cohort(sub),
        }

    df_1per_gene = df_hp_scored.sort_values(["n_A", "n_T"], ascending=False).drop_duplicates(subset=["parent_gene"], keep="first")
    df_gene_pooled = df_hp_scored.groupby("parent_gene", as_index=False)[["n_A", "n_AG", "n_T", "n_TC", "n_G", "n_GA", "n_C", "n_CT"]].sum()
    df_two_1per_gene = df_two.sort_values(["n_A", "n_T"], ascending=False).drop_duplicates(subset=["parent_gene"], keep="first")
    df_two_gene_pooled = df_two.groupby("parent_gene", as_index=False)[["n_A", "n_AG", "n_T", "n_TC", "n_G", "n_GA", "n_C", "n_CT"]].sum()

    # ------------------------------------------------------------------
    # 4. ADAR1 Molecular Signatures (5'/3' motif, symmetric A:C vs U:G
    #    & A:U vs U:A dsRNA pairing, ADAR1 35-nt / ADAR2 26-nt periodicity,
    #    dense cluster counts, and insertion-time dating)
    # ------------------------------------------------------------------
    pol_sym = df_sites[
        (df_sites["polar_ancestral_status"] == "parent_ancestral")
        & (df_sites["is_low_complexity"] == 0)
        & (df_sites["is_cpg_parent"] == 0)
        & (df_sites["is_cpg_ancestral"] == 0)
        & (df_sites["is_cpa_or_tpg"] == 0)
    ].copy()
    pol_pa = df_sites[
        (df_sites["polar_ancestral_status"] == "parent_ancestral")
        & (df_sites["is_low_complexity"] == 0)
        & (df_sites["is_cpg_parent"] == 0)
        & (df_sites["is_cpg_ancestral"] == 0)
    ].copy()

    def neighbor_profile(sub_df: pd.DataFrame, ref_base: str, alt_base: str) -> dict[str, Any]:
        s = sub_df[sub_df["parent_base"] == ref_base]
        mut = s[s["retro_base"] == alt_base]
        unm = s[s["retro_base"] == ref_base]
        out = {"n_mut": int(len(mut)), "n_ref": int(len(s))}
        for side, col in (("5p", "context_5p"), ("3p", "context_3p")):
            prof = {}
            for b in "ACGT":
                k_m = int((mut[col] == b).sum())
                k_u = int((unm[col] == b).sum())
                tot_b = k_m + k_u
                other_m = len(mut) - k_m
                other_u = len(unm) - k_u
                odds, pval = stats.fisher_exact([[k_m, other_m], [k_u, other_u]]) if (len(mut) > 0 and len(unm) > 0 and tot_b > 0) else (1.0, 1.0)
                prof[b] = {
                    "n_mut": k_m, "n_tot": tot_b,
                    "rate_pct": round(100.0 * k_m / max(1, tot_b), 3),
                    "mut_frac_pct": round(100.0 * k_m / max(1, len(mut)), 2),
                    "bg_frac_pct": round(100.0 * k_u / max(1, len(unm)), 2),
                    "odds_ratio": round(float(odds), 3),
                    "fisher_p": float(pval),
                }
            out[side] = prof
        return out

    motifs = {
        "AG_all_hairpin_nonCpA": neighbor_profile(pol_sym, "A", "G"),
        "AG_two_arm_nonCpA": neighbor_profile(pol_sym[pol_sym["arms_covered"] == 2], "A", "G"),
        "AG_two_arm_allA_inclCpA": neighbor_profile(pol_pa[pol_pa["arms_covered"] == 2], "A", "G"),
        "AG_clustered_1e3_nonCpA": neighbor_profile(pol_sym[pol_sym["is_dense_cluster_1e3"] == 1], "A", "G"),
        "AG_clustered_1e2_nonCpA": neighbor_profile(pol_sym[pol_sym["is_dense_cluster_1e2"] == 1], "A", "G"),
        "TC_two_arm_nonTpG": neighbor_profile(pol_sym[pol_sym["arms_covered"] == 2], "T", "C"),
        "GA_APOBEC3_minus_strand_all": neighbor_profile(pol_sym, "G", "A"),
        "CT_APOBEC3_plus_strand_all": neighbor_profile(pol_sym, "C", "T"),
    }

    # (b) dsRNA base-pairing preference WITH airtight symmetric controls (A:C vs U:G and A:U vs U:A!)
    def pairing_block(sub_df: pd.DataFrame) -> dict[str, Any]:
        a_sub = sub_df[sub_df["parent_base"] == "A"]
        t_sub = sub_df[sub_df["parent_base"] == "T"]
        tbl = {}
        for pcls in ["A:C_mm", "A:U", "A:G_mm", "A:A_mm", "unpaired_loop_bulge"]:
            s = a_sub[a_sub["pair_class"] == pcls]
            k = int((s["retro_base"] == "G").sum())
            tbl[pcls] = {"n_AG": k, "n_A": int(len(s)), "rate_pct": round(100.0 * k / max(1, len(s)), 3)}
        # Symmetric T->C controls: U:G wobble (parallel to A:C!) and U:A pair (parallel to A:U!)
        ug = t_sub[t_sub["pair_class"] == "wobble_GU"]
        ug_k = int((ug["retro_base"] == "C").sum())
        ua = t_sub[t_sub["pair_class"] == "U:A"]
        ua_k = int((ua["retro_base"] == "C").sum())
        tbl["U:G_wobble_TC_ctrl"] = {"n_TC": ug_k, "n_T": int(len(ug)), "rate_pct": round(100.0 * ug_k / max(1, len(ug)), 3)}
        tbl["U:A_pair_TC_ctrl"] = {"n_TC": ua_k, "n_T": int(len(ua)), "rate_pct": round(100.0 * ua_k / max(1, len(ua)), 3)}

        def fpair(k1, n1, k2, n2):
            if n1 == 0 or n2 == 0:
                return {"odds_ratio": None, "fisher_p": None}
            o, p = stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])
            return {"odds_ratio": round(float(o), 3), "fisher_p": float(p)}

        ac_k, ac_n = tbl["A:C_mm"]["n_AG"], tbl["A:C_mm"]["n_A"]
        au_k, au_n = tbl["A:U"]["n_AG"], tbl["A:U"]["n_A"]
        tbl["net_ADAR_excess_AC_minus_UG_pp"] = round(tbl["A:C_mm"]["rate_pct"] - tbl["U:G_wobble_TC_ctrl"]["rate_pct"], 3)
        tbl["net_ADAR_excess_AU_minus_UA_pp"] = round(tbl["A:U"]["rate_pct"] - tbl["U:A_pair_TC_ctrl"]["rate_pct"], 3)
        tbl["fisher_AC_vs_AU"] = fpair(ac_k, ac_n, au_k, au_n)
        tbl["fisher_AC_vs_UG_ctrl"] = fpair(ac_k, ac_n, ug_k, len(ug))
        tbl["fisher_AU_vs_UA_ctrl"] = fpair(au_k, au_n, ua_k, len(ua))
        return tbl

    dsrna_pairing = {
        "all_hairpin_nonCpA": pairing_block(pol_sym),
        "two_arm_nonCpA": pairing_block(pol_sym[pol_sym["arms_covered"] == 2]),
        "clustered_1e2_nonCpA": pairing_block(pol_sym[pol_sym["is_dense_cluster_1e2"] == 1]),
        "one_arm_nonCpA_null_ctrl": pairing_block(pol_sym[pol_sym["arms_covered"] == 1]),
    }

    # (c) ADAR1 35-nt / ADAR2 26-nt structural-disruption periodicity
    def periodicity_scan(sub_df: pd.DataFrame, dist_col: str, ref_b: str = "A", alt_b: str = "G"):
        s = sub_df[(sub_df["parent_base"] == ref_b) & (sub_df[dist_col] >= 1) & (sub_df[dist_col] <= 60)]
        by_dist = {}
        for d in range(1, 56):
            sd = s[s[dist_col] == d]
            k = int((sd["retro_base"] == alt_b).sum())
            n = int(len(sd))
            by_dist[d] = {"n_mut": k, "n_tot": n, "rate_pct": round(100.0 * k / max(1, n), 3)}

        def window_test(lo, hi, bg_lo=5, bg_hi=55):
            w = s[(s[dist_col] >= lo) & (s[dist_col] <= hi)]
            bg = s[(s[dist_col] >= bg_lo) & (s[dist_col] <= bg_hi) & ~((s[dist_col] >= lo) & (s[dist_col] <= hi))]
            kw, nw = int((w["retro_base"] == alt_b).sum()), int(len(w))
            kb, nb = int((bg["retro_base"] == alt_b).sum()), int(len(bg))
            odds, pval = stats.fisher_exact([[kw, nw - kw], [kb, nb - kb]]) if (nw > 0 and nb > 0) else (1.0, 1.0)
            return {
                "window": f"{lo}-{hi}", "n_mut": kw, "n_tot": nw,
                "rate_pct": round(100.0 * kw / max(1, nw), 3),
                "bg_rate_pct": round(100.0 * kb / max(1, nb), 3),
                "odds_ratio": round(float(odds), 3), "fisher_p": float(pval),
            }

        return {
            "adar1_35nt_window_32_38": window_test(32, 38),
            "adar1_30nt_window_27_33": window_test(27, 33),
            "adar2_26nt_window_24_28": window_test(24, 28),
            "by_distance_1_55": by_dist,
        }

    periodicity = {
        "AG_two_arm_upstream_of_major_disruption": periodicity_scan(pol_sym[pol_sym["arms_covered"] == 2], "dist_down_major", "A", "G"),
        "AG_two_arm_downstream_of_major_disruption": periodicity_scan(pol_sym[pol_sym["arms_covered"] == 2], "dist_up_major", "A", "G"),
        "AG_all_upstream_of_major_disruption": periodicity_scan(pol_sym, "dist_down_major", "A", "G"),
        "AG_clustered_1e2_upstream_of_major_disruption": periodicity_scan(pol_sym[pol_sym["is_dense_cluster_1e2"] == 1], "dist_down_major", "A", "G"),
        "TC_two_arm_control_upstream_of_major_disruption": periodicity_scan(pol_sym[pol_sym["arms_covered"] == 2], "dist_down_major", "T", "C"),
    }

    # (d) Dense cluster counts across all 4 transition channels (symmetric non-CpG/CpA/TpG)
    clusters = {
        "n_scored_hairpin_copies": int(len(df_hp_scored)),
        "n_two_arm_copies": int(len(df_two)),
        "dense_5_and_70pct": {
            "AG": int(df_hp_scored["dense_AG_5_70"].sum()),
            "TC": int(df_hp_scored["dense_TC_5_70"].sum()),
            "GA": int(df_hp_scored["dense_GA_5_70"].sum()),
            "CT": int(df_hp_scored["dense_CT_5_70"].sum()),
        },
        "binom_p_lt_1e4": {
            "AG": int(df_hp_scored["dense_AG_1e4"].sum()),
            "TC": int(df_hp_scored["dense_TC_1e4"].sum()),
            "GA": int(df_hp_scored["dense_GA_1e4"].sum()),
            "CT": int(df_hp_scored["dense_CT_1e4"].sum()),
        },
        "binom_p_lt_1e3": {
            "AG": int(df_hp_scored["dense_AG_1e3"].sum()),
            "TC": int(df_hp_scored["dense_TC_1e3"].sum()),
        },
        "binom_p_lt_1e2": {
            "AG": int(df_hp_scored["dense_AG_1e2"].sum()),
            "TC": int(df_hp_scored["dense_TC_1e2"].sum()),
        },
        "top_clustered_loci": df_hp_scored.sort_values("binom_p_AG")[
            ["retro_id", "parent_gene", "arms_covered", "oldest_primate_ortholog", "n_AG", "n_A", "n_TC", "n_T", "n_GA", "n_CT", "binom_p_AG", "dated_AG_shared", "dated_AG_tot"]
        ].head(12).to_dict(orient="records"),
    }

    # (e) Insertion-time dating (fixed >=82% identity true ortholog rule!)
    def dating_block(sub_df: pd.DataFrame) -> dict[str, Any]:
        return {
            "n_copies": int(len(sub_df)),
            "n_with_primate_ortholog": int((sub_df["oldest_primate_ortholog"] != "human_specific").sum()),
            "oldest_primate_distribution": sub_df["oldest_primate_ortholog"].value_counts().to_dict(),
            "dated_AG_total": int(sub_df["dated_AG_tot"].sum()),
            "dated_AG_shared_with_oldest_primate": int(sub_df["dated_AG_shared"].sum()),
            "dated_AG_shared_pct": round(100.0 * sub_df["dated_AG_shared"].sum() / max(1, sub_df["dated_AG_tot"].sum()), 2),
            "dated_TC_total": int(sub_df["dated_TC_tot"].sum()),
            "dated_TC_shared_with_oldest_primate": int(sub_df["dated_TC_shared"].sum()),
            "dated_TC_shared_pct": round(100.0 * sub_df["dated_TC_shared"].sum() / max(1, sub_df["dated_TC_tot"].sum()), 2),
        }

    dating = {
        "all_hairpin": dating_block(df_hp_scored),
        "two_arm": dating_block(df_two),
        "clustered_1e2": dating_block(df_hp_scored[df_hp_scored["dense_AG_1e2"] == 1]),
    }

    # ------------------------------------------------------------------
    # 5. FOLLOW-UP #2: Do Inherited ADAR Edits Restore Lost CpG Sites?
    #    (Stratified across ALL, TWO-ARM, CLUSTERED P<1e-2, and ONE-ARM null!)
    # ------------------------------------------------------------------
    pol_fu2 = df_sites[
        (df_sites["polar_ancestral_status"] == "parent_ancestral")
        & (df_sites["is_low_complexity"] == 0)
        & (df_sites["is_cpg_ancestral"] == 0)
    ].copy()

    fu2_classes = [
        ("CpA_opp_CpG_AC", "A", "G", "CpA facing intact CpG (A:C mismatch -> restores CpG)"),
        ("CpA_opp_UpG_AU", "A", "G", "CpA facing UpG (A:U pair -> would restore CpG, no A:C mismatch)"),
        ("CpA_opp_C_other_AC", "A", "G", "CpA facing non-CpG C (A:C mismatch -> restores CpG)"),
        ("CpA_opp_U_other_AU", "A", "G", "CpA facing non-UpG U (A:U pair -> restores CpG)"),
        ("nonCpA_AC", "A", "G", "Non-CpA A:C mismatch (A:C mismatch, does NOT create CpG)"),
        ("nonCpA_AU", "A", "G", "Non-CpA A:U pair (baseline paired A)"),
        ("nonCpA_AG_AA", "A", "G", "Non-CpA A:G or A:A mismatch"),
        ("nonCpA_unpaired", "A", "G", "Non-CpA unpaired bulge/loop/outside stem"),
        ("TpG_opp_CpG_TC_ctrl", "T", "C", "CONTROL: TpG facing CpG (T->C restores CpG, non-ADAR)"),
        ("TpG_opp_CpA_TC_ctrl", "T", "C", "CONTROL: TpG facing CpA (T->C restores CpG, non-ADAR)"),
        ("TpG_other_TC_ctrl", "T", "C", "CONTROL: TpG other pairing (T->C restores CpG, non-ADAR)"),
        ("nonTpG_T", "T", "C", "CONTROL: Non-TpG T->C baseline"),
    ]

    fu2_rows = []
    fu2_by_cohort = {}
    for cohort_lbl, mask in [
        ("all_hairpin", pd.Series(True, index=pol_fu2.index)),
        ("two_arm", pol_fu2["arms_covered"] == 2),
        ("clustered_1e2", pol_fu2["is_dense_cluster_1e2"] == 1),
        ("one_arm_null_ctrl", pol_fu2["arms_covered"] == 1),
    ]:
        sub_c = pol_fu2[mask]
        c_dict = {}
        for cls_key, ref_b, alt_b, desc in fu2_classes:
            s = sub_c[(sub_c["cpg_restoration_class"] == cls_key) & (sub_c["parent_base"] == ref_b)]
            k = int((s["retro_base"] == alt_b).sum())
            n = int(len(s))
            rec = {
                "cohort": cohort_lbl,
                "class": cls_key,
                "description": desc,
                "ref_base": ref_b,
                "alt_base": alt_b,
                "n_changed": k,
                "n_total": n,
                "rate_pct": round(100.0 * k / max(1, n), 3),
            }
            fu2_rows.append(rec)
            c_dict[cls_key] = rec
        fu2_by_cohort[cohort_lbl] = c_dict

    def fisher_pair(a_k, a_n, b_k, b_n):
        if a_n == 0 or b_n == 0:
            return {"odds_ratio": None, "fisher_p": None}
        or_, p_ = stats.fisher_exact([[a_k, a_n - a_k], [b_k, b_n - b_k]])
        return {"odds_ratio": round(float(or_), 3), "fisher_p": float(p_)}

    fu2_tests = {}
    for cohort_lbl in ("all_hairpin", "two_arm", "clustered_1e2", "one_arm_null_ctrl"):
        cd = fu2_by_cohort[cohort_lbl]
        fu2_tests[cohort_lbl] = {
            "CpA_opp_CpG_vs_CpA_opp_UpG": fisher_pair(cd["CpA_opp_CpG_AC"]["n_changed"], cd["CpA_opp_CpG_AC"]["n_total"], cd["CpA_opp_UpG_AU"]["n_changed"], cd["CpA_opp_UpG_AU"]["n_total"]),
            "CpA_opp_CpG_vs_TpG_opp_CpG_ctrl": fisher_pair(cd["CpA_opp_CpG_AC"]["n_changed"], cd["CpA_opp_CpG_AC"]["n_total"], cd["TpG_opp_CpG_TC_ctrl"]["n_changed"], cd["TpG_opp_CpG_TC_ctrl"]["n_total"]),
            "CpA_opp_CpG_vs_nonCpA_AC": fisher_pair(cd["CpA_opp_CpG_AC"]["n_changed"], cd["CpA_opp_CpG_AC"]["n_total"], cd["nonCpA_AC"]["n_changed"], cd["nonCpA_AC"]["n_total"]),
            "CpA_opp_CpG_vs_nonCpA_AU": fisher_pair(cd["CpA_opp_CpG_AC"]["n_changed"], cd["CpA_opp_CpG_AC"]["n_total"], cd["nonCpA_AU"]["n_changed"], cd["nonCpA_AU"]["n_total"]),
        }

    # WGBS methylation & primate conservation (all + two-arm / clustered genuine ADAR-restored CpGs!)
    wgbs_summary = {}
    if len(df_wgbs) > 0:
        w_clean = df_wgbs[(df_wgbs["polar_status"] == "parent_ancestral") & (df_wgbs["is_low_complexity"] == 0)].copy()
        cl_ids = set(df_hp_scored[df_hp_scored["dense_AG_1e2"] == 1]["retro_id"])
        w_clean["is_clustered_1e2"] = w_clean["retro_id"].isin(cl_ids)

        def summarize_wgbs(sub):
            meth = sub["wgbs_mean_meth"].dropna()
            ov_meth = sub["wgbs_ovary_meth"].dropna()
            prim_cov = int(sub["n_prim_retro_cov"].sum())
            prim_cpg = int(sub["n_prim_retro_cpg"].sum())
            prim_cpa = int(sub["n_prim_retro_cpa"].sum())
            prim_tpg = int(sub["n_prim_retro_tpg"].sum())
            return {
                "n_sites": int(len(sub)),
                "n_with_wgbs": int(len(meth)),
                "wgbs_mean_meth_pct": round(float(100.0 * meth.mean()), 2) if len(meth) else None,
                "wgbs_median_meth_pct": round(float(100.0 * meth.median()), 2) if len(meth) else None,
                "wgbs_frac_hypermethylated_ge70pct": round(float((meth >= 0.70).mean()), 4) if len(meth) else None,
                "wgbs_ovary_mean_meth_pct": round(float(100.0 * ov_meth.mean()), 2) if len(ov_meth) else None,
                "primate_ortholog_site_calls": prim_cov,
                "primate_ortholog_cpg_retained_pct": round(100.0 * prim_cpg / max(1, prim_cov), 2) if prim_cov else None,
                "primate_ortholog_cpa_pct": round(100.0 * prim_cpa / max(1, prim_cov), 2) if prim_cov else None,
                "primate_ortholog_tpg_pct": round(100.0 * prim_tpg / max(1, prim_cov), 2) if prim_cov else None,
            }

        for wtype in ["restored_CpG_from_CpA", "ancestral_intact_CpG", "restored_CpG_from_TpG"]:
            wgbs_summary[f"all_{wtype}"] = summarize_wgbs(w_clean[w_clean["wgbs_cpg_type"] == wtype])
        wgbs_summary["all_restored_CpG_CpA_opp_CpG_AC"] = summarize_wgbs(
            w_clean[(w_clean["wgbs_cpg_type"] == "restored_CpG_from_CpA") & (w_clean["cpg_rest_class"] == "CpA_opp_CpG_AC")]
        )
        wgbs_summary["two_arm_restored_CpG_from_CpA"] = summarize_wgbs(
            w_clean[(w_clean["arms_covered"] == 2) & (w_clean["wgbs_cpg_type"] == "restored_CpG_from_CpA")]
        )
        wgbs_summary["two_arm_restored_CpG_CpA_opp_CpG_AC"] = summarize_wgbs(
            w_clean[(w_clean["arms_covered"] == 2) & (w_clean["wgbs_cpg_type"] == "restored_CpG_from_CpA") & (w_clean["cpg_rest_class"] == "CpA_opp_CpG_AC")]
        )
        wgbs_summary["clustered_1e2_restored_CpG_from_CpA"] = summarize_wgbs(
            w_clean[(w_clean["is_clustered_1e2"]) & (w_clean["wgbs_cpg_type"] == "restored_CpG_from_CpA")]
        )
        wgbs_summary["two_arm_ancestral_intact_CpG"] = summarize_wgbs(
            w_clean[(w_clean["arms_covered"] == 2) & (w_clean["wgbs_cpg_type"] == "ancestral_intact_CpG")]
        )

    # ------------------------------------------------------------------
    # 6. Write ALL deliverable TSVs & JSON!
    # ------------------------------------------------------------------
    df_loci.to_csv(DATA_DIR / "human_retrocopy_hairpins.tsv", sep="\t", index=False)
    df_sites.to_csv(DATA_DIR / "human_hairpin_sites.tsv", sep="\t", index=False)
    df_fu2 = pd.DataFrame(fu2_rows)
    df_fu2.to_csv(DATA_DIR / "human_cpg_restoration.tsv", sep="\t", index=False)
    if len(df_wgbs) > 0:
        df_wgbs.to_csv(DATA_DIR / "human_cpg_restoration_wgbs_sites.tsv", sep="\t", index=False)

    audit_json = {
        "catalog_summary": ckpt["catalog_stats"],
        "cohorts_polarized_primary_symmetric_nonCpG_nonCpATpG": {
            "hairpin_all": summarize_cohort(df_hp_scored),
            "hairpin_two_arm": summarize_cohort(df_two),
            "hairpin_one_arm": summarize_cohort(df_one),
            "hairpin_one_arm_3p_only": summarize_cohort(df_one_3p),
            "hairpin_one_arm_5p_only": summarize_cohort(df_one_5p),
            "unpaired_alu_control": summarize_cohort(df_ua),
            "nonrepetitive_control": summarize_cohort(df_nr),
        },
        "cpg_and_polarization_sensitivity": {
            "hairpin_all_3way_cpg_excl": summarize_cohort(df_hp_scored, col_prefix="cpg3_"),
            "hairpin_two_arm_3way_cpg_excl": summarize_cohort(df_two, col_prefix="cpg3_"),
            "hairpin_one_arm_3way_cpg_excl": summarize_cohort(df_one, col_prefix="cpg3_"),
            "unpaired_alu_3way_cpg_excl": summarize_cohort(df_ua, col_prefix="cpg3_"),
            "nonrepetitive_3way_cpg_excl": summarize_cohort(df_nr, col_prefix="cpg3_"),
            "hairpin_all_parent_anc_cpg_only": summarize_cohort(df_hp_scored, col_prefix="pa_"),
            "hairpin_two_arm_parent_anc_cpg_only": summarize_cohort(df_two, col_prefix="pa_"),
            "hairpin_all_macaque_only_outgroup": summarize_cohort(df_hp_scored[df_hp_scored["mac_n_A"] + df_hp_scored["mac_n_T"] >= 10], col_prefix="mac_"),
            "hairpin_two_arm_macaque_only_outgroup": summarize_cohort(df_two[df_two["mac_n_A"] + df_two["mac_n_T"] >= 10], col_prefix="mac_"),
            "hairpin_all_cpg_included": summarize_cohort(df_hp_scored, col_prefix="cpg_incl_"),
            "hairpin_two_arm_cpg_included": summarize_cohort(df_two, col_prefix="cpg_incl_"),
            "hairpin_all_unpolarized_raw": summarize_cohort(df_hp_scored, col_prefix="raw_"),
            "hairpin_two_arm_unpolarized_raw": summarize_cohort(df_two, col_prefix="raw_"),
        },
        "leave_top_genes_out_all_hairpin": leave_out,
        "leave_top_genes_out_two_arm": leave_out_two,
        "gene_level_tests": {
            "all_hairpin_one_best_copy_per_gene": summarize_cohort(df_1per_gene),
            "all_hairpin_gene_pooled": summarize_cohort(df_gene_pooled),
            "two_arm_one_best_copy_per_gene": summarize_cohort(df_two_1per_gene),
            "two_arm_gene_pooled": summarize_cohort(df_two_gene_pooled),
        },
        "top_15_parent_genes": gene_rank_df.head(15).to_dict(orient="records"),
        "adar1_molecular_signatures": {
            "neighbor_motifs": motifs,
            "dsrna_pairing_with_symmetric_controls": dsrna_pairing,
            "structural_disruption_periodicity": periodicity,
            "dense_clusters": clusters,
        },
        "insertion_time_dating": dating,
        "followup2_cpg_restoration": {
            "stratified_rates": fu2_rows,
            "pairwise_fisher_tests_by_cohort": fu2_tests,
            "wgbs_methylation_and_primate_conservation": wgbs_summary,
        },
    }

    with open(RESULTS_DIR / "human_retro_audit.json", "w") as f:
        json.dump(audit_json, f, indent=2)

    print("\n================ PILLAR 1 + FOLLOW-UP #2 AUDIT SUMMARY ================", flush=True)
    for k, v in audit_json["cohorts_polarized_primary_symmetric_nonCpG_nonCpATpG"].items():
        print(
            f"  {k:24s} n={v['n_copies']:3d} ({v['n_genes']:3d} g): "
            f"A->G={v['n_AG']:4d}/{v['n_A']:5d} ({v['rate_AG_pct']:5.2f}%), "
            f"T->C={v['n_TC']:4d}/{v['n_T']:5d} ({v['rate_TC_pct']:5.2f}%), "
            f"exc={v['excess_AG_minus_TC_pp']:+6.2f} pp "
            f"[copy CI {v['boot_copy_95ci']['ci_lo']:+.2f},{v['boot_copy_95ci']['ci_hi']:+.2f}; "
            f"gene CI {v['boot_gene_95ci']['ci_lo']:+.2f},{v['boot_gene_95ci']['ci_hi']:+.2f}], "
            f"G->A={v.get('rate_GA_pct',0):5.2f}%, C->T={v.get('rate_CT_pct',0):5.2f}%"
        )
    print("\n--- Leave-Top-Genes-Out (All Hairpin) ---")
    for k, v in leave_out.items():
        r = v["remaining"]
        print(
            f"  {k:18s} drop_AG={v['dropped_AG_share_pct']:5.1f}% drop_exc={v['dropped_excess_share_pct']:5.1f}% | "
            f"rem n={r['n_copies']:3d} ({r['n_genes']:2d} g): A->G={r['rate_AG_pct']:5.2f}% vs T->C={r['rate_TC_pct']:5.2f}% "
            f"(exc={r['excess_AG_minus_TC_pp']:+.2f} pp, gene CI [{r['boot_gene_95ci']['ci_lo']:+.2f},{r['boot_gene_95ci']['ci_hi']:+.2f}], "
            f"Wilcoxon p={r['wilcoxon_copy']['p_two_sided']:.3g})"
        )
    print("\n--- Leave-Top-Genes-Out (Two-Arm Hairpin) ---")
    for k, v in leave_out_two.items():
        r = v["remaining"]
        wp = r["wilcoxon_copy"]["p_two_sided"]
        wp_s = f"{wp:.3g}" if wp is not None else "NA"
        print(
            f"  {k:24s} drop_AG={v['dropped_AG_share_pct']:5.1f}% drop_exc={v['dropped_excess_share_pct']:5.1f}% | "
            f"rem n={r['n_copies']:2d} ({r['n_genes']:2d} g): A->G={r['rate_AG_pct']:5.2f}% vs T->C={r['rate_TC_pct']:5.2f}% "
            f"(exc={r['excess_AG_minus_TC_pp']:+.2f} pp, gene CI [{r['boot_gene_95ci']['ci_lo']:+.2f},{r['boot_gene_95ci']['ci_hi']:+.2f}], "
            f"Wilcoxon p={wp_s})"
        )
    print("\n--- Insertion-Time Dating (True >=82%-ID Primate Orthologs) ---")
    for k, v in dating.items():
        print(f"  {k:16s}: n_orth={v['n_with_primate_ortholog']}/{v['n_copies']}, A->G shared={v['dated_AG_shared_with_oldest_primate']}/{v['dated_AG_total']} ({v['dated_AG_shared_pct']}%), T->C shared={v['dated_TC_shared_with_oldest_primate']}/{v['dated_TC_total']} ({v['dated_TC_shared_pct']}%)")
    print("\n--- WGBS & Primate Conservation (Follow-up #2) ---")
    for k, v in wgbs_summary.items():
        print(f"  {k:38s}: n={v['n_sites']:3d} (wgbs={v['n_with_wgbs']:3d}), mean_meth={v['wgbs_mean_meth_pct']}%, hyper>=70%={v['wgbs_frac_hypermethylated_ge70pct']}, prim_cpg_ret={v['primate_ortholog_cpg_retained_pct']}%")
    print(f"\n[analyze] Complete in {time.time()-t0:.1f}s! Wrote all TSVs & JSON.", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["discover", "polarize", "analyze", "all"], default="all")
    args = ap.parse_args()
    if args.stage in ("discover", "all"):
        stage_discover()
    if args.stage in ("polarize", "all"):
        stage_polarize()
    if args.stage in ("analyze", "all"):
        stage_analyze()


if __name__ == "__main__":
    main()
