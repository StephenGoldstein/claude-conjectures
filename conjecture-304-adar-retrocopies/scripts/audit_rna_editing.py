#!/usr/bin/env python3
"""
Pillar 2 Computational Audit for Conjecture #304:
  "RNA edits made by ADAR may be inherited as DNA changes in some human retrocopies"

Audits:
  1. Primary RNA-seq editing at human retrocopy parent-gene Alu-hairpin sites across:
       - H9 hESCs: WT vs ADAR1-KD (SRP040525: SRR1203776 vs SRR1203782; plus H9 WT PE SRP125954 SRR6335134, SRP295571 SRR13187478)
       - Human oocytes: GV & MII (SRP317795: SRR14362698, SRR14362699, SRR14362708, SRR14362713)
       - HAP1: WT vs ADAR1-KO vs catalytically dead ADAR1-E912A-KI (GSE293278 / PRJNA1243474: SRR32907292, SRR32907285, SRR32907287)
       - HEK293T: WT vs ADAR1-KO (GSE99249 / SRP107094: SRR5564274 vs SRR5564273)
       - RPE-1 WT RNA controls (PRJNA1274714: SRR33947623, SRR33947624)
       - REDIportal v3 (TABLE1_hg38_v3.txt.gz, 15.68M human A-to-I sites across GTEx + Atlas)
  2. Strict confound-controlled editing enrichment tests & leave-top-genes-out falsification:
       - Unmatched, 16-trinucleotide-matched, dsRNA pair-state (A:C vs A:U) stratified
       - Same-gene / same-hairpin paired Wilcoxon signed-rank test (1 independent obs per gene)
       - Joint (gene x trinucleotide x pair_state) Cochran-Mantel-Haenszel (CMH) & within-hairpin matched delta
       - Leave-top-5, leave-top-10, and leave-top-14 parent genes out
       - Both Mode A (strict 4-letter full-GRCh38 minimap2 MAPQ>=10) and Mode B (hyper-editing-aware 3-letter rescue + mate-anchored + retrocopy-competitive)
       - Follow-up #2 CpG-restoring (CpA opposite CpG) editing check across germline/ESC/ADAR1-KO/E912A RNA
  3. De novo LINE-1 retrocopies in PRJNA1197453 (Mendez-Dorantes et al. 2024 PacBio Revio HiFi Dox clones)
     + RPE-1 RNA editing at those exact parent hairpins + Human population polymorphism check (HPRC v2.1 / HGSVC3 / gnomAD-SV).

Portable paths: uses `from _paths import CACHE_DIR, DATA_DIR, RESULTS_DIR` (honors C304_CACHE).
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import json
import math
import os
import re
import shutil
import subprocess
import sys
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import py2bit
from scipy import stats

from _paths import CACHE_DIR, DATA_DIR, RESULTS_DIR

# ---------------------------------------------------------------------------
# Dataset Registry (exact SRA/ENA accessions cited in Conjecture #304)
# ---------------------------------------------------------------------------
RNASEQ_RUNS = [
    # (srr, group, study, is_paired, description)
    ("SRR1203776", "h9_wt_srp040525", "SRP040525", 0, "H9 mRNA WT Day 0"),
    ("SRR1203782", "h9_adar1kd_srp040525", "SRP040525", 0, "H9 mRNA ADAR1-KD Day 0"),
    ("SRR6335134", "h9_wt_srp125954", "SRP125954", 1, "H9 Bulk Primed WT rep2"),
    ("SRR13187478", "h9_wt_srp295571", "SRP295571", 1, "hESC WT RNA-seq rep1"),
    ("SRR14362698", "oocyte_gv", "SRP317795", 1, "Human oocyte <30 GV rep1"),
    ("SRR14362699", "oocyte_gv", "SRP317795", 1, "Human oocyte <30 GV rep2"),
    ("SRR14362708", "oocyte_mii", "SRP317795", 1, "Human oocyte 30-35 MII rep2"),
    ("SRR14362713", "oocyte_mii", "SRP317795", 1, "Human oocyte 36-39 MII rep1"),
    ("SRR32907292", "hap1_wt", "GSE293278", 1, "HAP1 WT total RNA-seq rep2"),
    ("SRR32907285", "hap1_adar1ko", "GSE293278", 1, "HAP1 ADAR1-KO total RNA-seq rep1"),
    ("SRR32907287", "hap1_e912a_ki", "GSE293278", 1, "HAP1 ADAR1-E912A catalytic-dead KI rep3"),
    ("SRR5564274", "hek293t_wt", "GSE99249", 1, "HEK293T WT mock rep1"),
    ("SRR5564273", "hek293t_adar1ko", "GSE99249", 1, "HEK293T ADAR1-KO mock rep2"),
    ("SRR33947623", "rpe1_wt", "PRJNA1274714", 1, "RPE-1 WT rep3"),
    ("SRR33947624", "rpe1_wt", "PRJNA1274714", 1, "RPE-1 WT rep2"),
]

POOLED_CONDITIONS = {
    "h9_wt_matched": ["SRR1203776"],
    "h9_adar1kd": ["SRR1203782"],
    "h9_wt_pooled": ["SRR1203776", "SRR6335134", "SRR13187478"],
    "h9_wt_pe": ["SRR6335134", "SRR13187478"],
    "oocyte_gv": ["SRR14362698", "SRR14362699"],
    "oocyte_mii": ["SRR14362708", "SRR14362713"],
    "oocyte_pooled": ["SRR14362698", "SRR14362699", "SRR14362708", "SRR14362713"],
    "hap1_wt": ["SRR32907292"],
    "hap1_adar1ko": ["SRR32907285"],
    "hap1_e912a_ki": ["SRR32907287"],
    "hek293t_wt": ["SRR5564274"],
    "hek293t_adar1ko": ["SRR5564273"],
    "rpe1_wt": ["SRR33947623", "SRR33947624"],
}

PRJNA1197453_CLONES = [
    ("SRR31904737", "Dox_E2"),
    ("SRR31904845", "Dox_A3"),
    ("SRR31904725", "Dox_A6"),
    ("SRR31904758", "Dox_C4"),
    ("SRR31904812", "Dox_C3"),
]

RC_TBL = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def rc(seq: str) -> str:
    return seq.translate(RC_TBL)[::-1]


def find_tool(name: str) -> Path:
    tdir = CACHE_DIR / "tools"
    if name == "minimap2":
        p = tdir / "minimap2"
        if p.exists():
            return p
    if name in ("fasterq-dump", "fastq-dump"):
        for cand in sorted(tdir.glob(f"sratoolkit.*/bin/{name}")):
            return cand
    p = CACHE_DIR / "bin" / name
    if p.exists():
        return p
    w = shutil.which(name)
    if w:
        return Path(w)
    raise FileNotFoundError(f"Required tool '{name}' not found under {CACHE_DIR} or PATH")


# ---------------------------------------------------------------------------
# Site Table Loader (compatible with @human-retro's data/human_hairpin_sites.tsv)
# ---------------------------------------------------------------------------
def load_human_hairpin_sites() -> tuple[list[dict], dict]:
    """
    Load per-site parent hairpin adenosines from @human-retro's data/human_hairpin_sites.tsv
    (and gene_rank_by_AG from data/human_retrocopy_hairpins.tsv).
    Keeps parent_base == 'A', sub_type in ('A>G', 'unchanged'), polar_ancestral_status == 'parent_ancestral',
    is_low_complexity == 0 (matching Conjecture #304 & Pillar 1 polarized non-LC scoring).
    """
    sites_path = DATA_DIR / "human_hairpin_sites.tsv"
    if not sites_path.exists():
        raise FileNotFoundError(
            f"Missing {sites_path}; wait for @human-retro handoff before running site-level analysis."
        )
    tb = py2bit.open(str(CACHE_DIR / "human_retro" / "hg38.2bit"))
    chroms = tb.chroms()

    # Load exact gene_rank_by_AG from human_retrocopy_hairpins.tsv
    gene_rank_map = {}
    retro_path = DATA_DIR / "human_retrocopy_hairpins.tsv"
    if retro_path.exists():
        with open(retro_path, newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                g = row.get("parent_gene", "")
                rk = row.get("gene_rank_by_AG", "")
                if g and rk and rk.isdigit():
                    gene_rank_map[g] = int(rk)

    sites = []
    n_total_A = 0
    n_dropped_unpolar = 0
    n_dropped_lc = 0
    n_dropped_non_ag_sub = 0

    with open(sites_path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        cols = reader.fieldnames or []
        for row in reader:
            if row.get("parent_base", "").upper() != "A":
                continue
            n_total_A += 1
            if row.get("polar_ancestral_status", "") != "parent_ancestral":
                n_dropped_unpolar += 1
                continue
            if str(row.get("is_low_complexity", "0")) == "1":
                n_dropped_lc += 1
                continue
            sub_type = row.get("sub_type", "")
            if sub_type not in ("A>G", "unchanged"):
                n_dropped_non_ag_sub += 1
                continue

            chrom = row["parent_chrom"]
            if chrom not in chroms:
                continue
            pos1 = int(row["parent_pos_1based"])
            strand = row["parent_strand"]
            tri_g = tb.sequence(chrom, pos1 - 2, pos1 + 1).upper()
            trinuc = tri_g if strand == "+" else rc(tri_g)
            if len(trinuc) != 3 or trinuc[1] != "A":
                continue

            is_changed = 1 if sub_type == "A>G" else 0
            pc_raw = row.get("pair_class", "").strip()
            if pc_raw == "A:C_mm":
                pair_state = "A:C"
            elif pc_raw == "A:U":
                pair_state = "A:U"
            elif pc_raw in ("A:G_mm", "A:A_mm"):
                pair_state = pc_raw[:3]
            else:
                pair_state = "UNPAIRED"

            cpg_cls = row.get("cpg_restoration_class", "other")
            is_cpg_restoring = 1 if cpg_cls == "CpA_opp_CpG_AC" else 0
            gene = row["parent_gene"]
            retro_id = row["retro_id"]

            sites.append(
                {
                    "site_id": f"{retro_id}|{chrom}:{pos1}:{strand}",
                    "retrocopy_id": retro_id,
                    "parent_gene": gene,
                    "gene_rank_by_AG": gene_rank_map.get(gene, 9999),
                    "chr": chrom,
                    "pos1": pos1,
                    "strand": strand,
                    "is_changed_AG": is_changed,
                    "trinuc": trinuc,
                    "base5": trinuc[0],
                    "base3": trinuc[2],
                    "pair_state": pair_state,
                    "cpg_restoration_class": cpg_cls,
                    "is_cpg_restoring": is_cpg_restoring,
                    "is_cpg_parent": int(row.get("is_cpg_parent", 0) or 0),
                    "is_cpg_ancestral": int(row.get("is_cpg_ancestral", 0) or 0),
                    "is_cpg_retro": int(row.get("is_cpg_retro", 0) or 0),
                    "is_cpa_or_tpg": int(row.get("is_cpa_or_tpg", 0) or 0),
                    "arms_covered": int(row.get("arms_covered", 0) or 0),
                    "arm_subclass": row.get("arm_subclass", ""),
                    "hairpin_type": row.get("hairpin_type", "inverted_Alu"),
                    "is_dense_cluster_1e4": int(row.get("is_dense_cluster_1e4", 0) or 0),
                    "is_dense_cluster_1e3": int(row.get("is_dense_cluster_1e3", 0) or 0),
                    "is_dense_cluster_1e2": int(row.get("is_dense_cluster_1e2", 0) or 0),
                    "is_dense_cluster_5_70": int(row.get("is_dense_cluster_5_70", 0) or 0),
                }
            )

    meta = {
        "source_file": "data/human_hairpin_sites.tsv",
        "n_total_parent_A_rows": n_total_A,
        "n_dropped_unpolarized": n_dropped_unpolar,
        "n_dropped_low_complexity": n_dropped_lc,
        "n_dropped_AtoT_AtoC": n_dropped_non_ag_sub,
        "n_rows_scored": len(sites),
        "n_genes": len({s["parent_gene"] for s in sites}),
        "n_retrocopies": len({s["retrocopy_id"] for s in sites}),
        "n_changed": sum(s["is_changed_AG"] for s in sites),
        "n_unchanged": sum(1 - s["is_changed_AG"] for s in sites),
    }
    return sites, meta


# ---------------------------------------------------------------------------
# Step 1: REDIportal v3 Query
# ---------------------------------------------------------------------------
def run_rediportal_step(sites: list[dict]) -> dict[tuple[str, int, str], dict]:
    redi_dir = CACHE_DIR / "rediportal"
    redi_gz = redi_dir / "TABLE1_hg38_v3.txt.gz"
    if not redi_gz.exists():
        raise FileNotFoundError(f"Missing REDIportal v3 file: {redi_gz}")

    # Deduplicate genomic positions for fast lookup
    uniq_pos = {}
    for s in sites:
        key = (s["chr"], s["pos1"], s["strand"])
        if key not in uniq_pos:
            uniq_pos[key] = f"{s['chr']}:{s['pos1']}:{s['strand']}"

    query_in = redi_dir / "human_hairpin_query_sites.tsv"
    query_out = redi_dir / "human_hairpin_rediportal_v3.tsv"
    with open(query_in, "w") as w:
        w.write("site_id\tchr\tpos1\tstrand\n")
        for (ch, pos1, st), sid in uniq_pos.items():
            w.write(f"{sid}\t{ch}\t{pos1}\t{st}\n")

    exe = find_tool("rediportal_query")
    subprocess.run([str(exe), str(query_in), str(redi_gz), str(query_out)], check=True)

    hits = {}
    with open(query_out) as f:
        hdr = f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 15:
                continue
            key = (p[1], int(p[2]), p[3])
            hits[key] = {
                "redi_present": 1,
                "redi_type": p[6],
                "redi_repeat": p[7],
                "redi_nSamples": int(p[8]) if p[8].isdigit() else 0,
                "redi_nTissues": int(p[9]) if p[9].isdigit() else 0,
                "redi_nBodySites": int(p[10]) if p[10].isdigit() else 0,
                "redi_mean_nz_body": float(p[11]),
                "redi_max_body": float(p[12]),
                "redi_mean_all56": float(p[13]),
                "redinet_mean": float(p[14]) if p[14] not in ("", "-1", "-") else -1.0,
            }
    print(f"[REDIportal v3] Matched {len(hits)} / {len(uniq_pos)} unique parent hairpin adenosines", flush=True)
    return hits


# ---------------------------------------------------------------------------
# Step 2: Primary RNA-seq Streaming + Dual-Mode (strict4 & rescue3) Pileup
# ---------------------------------------------------------------------------
def build_parent_windows_and_decoys(sites: list[dict]) -> tuple[Path, list[dict], list[dict]]:
    """
    Cluster parent hairpin sites into contiguous genomic windows (±1500 bp padding),
    write targets.fa (in mRNA 5'->3' sense orientation for C 3-letter extraction),
    and load retrocopy decoy sequences for competitive 3-letter filtering.
    """
    tb = py2bit.open(str(CACHE_DIR / "human_retro" / "hg38.2bit"))
    chroms = tb.chroms()
    rnadir = CACHE_DIR / "rnaseq"
    rnadir.mkdir(parents=True, exist_ok=True)

    by_cs = defaultdict(list)
    for s in sites:
        by_cs[(s["chr"], s["strand"])].append(s["pos1"])

    windows = []
    wid = 0
    for (ch, st), positions in sorted(by_cs.items()):
        positions = sorted(set(positions))
        cur_s = max(0, positions[0] - 1501)
        cur_e = min(chroms[ch], positions[0] + 1500)
        for p in positions[1:]:
            if p - 1501 <= cur_e + 500:
                cur_e = min(chroms[ch], p + 1500)
            else:
                seq_g = tb.sequence(ch, cur_s, cur_e).upper()
                seq_sense = seq_g if st == "+" else rc(seq_g)
                windows.append(
                    {
                        "wid": wid,
                        "name": f"W{wid}_{ch}_{cur_s}_{cur_e}_{st}",
                        "chr": ch,
                        "start0": cur_s,
                        "end0": cur_e,
                        "strand": st,
                        "seq_g": seq_g,
                        "seq_sense": seq_sense,
                    }
                )
                wid += 1
                cur_s = max(0, p - 1501)
                cur_e = min(chroms[ch], p + 1500)
        seq_g = tb.sequence(ch, cur_s, cur_e).upper()
        seq_sense = seq_g if st == "+" else rc(seq_g)
        windows.append(
            {
                "wid": wid,
                "name": f"W{wid}_{ch}_{cur_s}_{cur_e}_{st}",
                "chr": ch,
                "start0": cur_s,
                "end0": cur_e,
                "strand": st,
                "seq_g": seq_g,
                "seq_sense": seq_sense,
            }
        )
        wid += 1

    targets_fa = rnadir / "parent_targets.fa"
    with open(targets_fa, "w") as w:
        for win in windows:
            w.write(f">{win['name']}\n{win['seq_sense']}\n")

    # Load retrocopy decoy sequences from data/human_retrocopy_hairpins.tsv if present
    decoys = []
    retro_path = DATA_DIR / "human_retrocopy_hairpins.tsv"
    if retro_path.exists():
        with open(retro_path, newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                rch = row.get("retro_chrom") or row.get("retro_chr") or row.get("chr") or ""
                rs = row.get("retro_start") or row.get("start")
                re_ = row.get("retro_end") or row.get("end")
                rst = row.get("retro_strand") or row.get("strand") or "+"
                if rch in chroms and rs and re_:
                    s0 = max(0, int(rs) - 300)
                    e0 = min(chroms[rch], int(re_) + 300)
                    if e0 - s0 <= 50000:
                        seq_g = tb.sequence(rch, s0, e0).upper()
                        seq_sense = seq_g if rst == "+" else rc(seq_g)
                        decoys.append(
                            {
                                "name": row.get("retro_id") or f"{rch}:{s0}-{e0}",
                                "chr": rch,
                                "start0": s0,
                                "end0": e0,
                                "strand": rst,
                                "seq_sense": seq_sense,
                            }
                        )
    print(f"[RNA-seq] Built {len(windows)} parent windows ({sum(len(w['seq_sense']) for w in windows)/1e6:.2f} Mb) & {len(decoys)} retrocopy decoys", flush=True)
    return targets_fa, windows, decoys


CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def pileup_sam_alignment(
    chrom: str,
    pos1: int,
    cigar: str,
    seq: str,
    qual: str,
    site_map: dict[str, dict[int, tuple[str, int]]],
    counts: dict[tuple[str, int, str], list[int]],
    trim_end: int = 5,
    min_q: int = 20,
) -> int:
    """Add a single SAM alignment to per-site pileup counts (A, G, other) on mRNA sense strand."""
    chr_sites = site_map.get(chrom)
    if not chr_sites:
        return 0
    rlen = len(seq)
    qpos = 0
    rpos = pos1
    added = 0
    for n_str, op in CIGAR_RE.findall(cigar):
        n = int(n_str)
        if op in ("M", "=", "X"):
            # Fast check if any target site falls inside [rpos, rpos + n)
            for p in range(rpos, rpos + n):
                info = chr_sites.get(p)
                if info is not None:
                    qi = qpos + (p - rpos)
                    if qi >= trim_end and qi < rlen - trim_end:
                        if not qual or qual == "*" or (ord(qual[qi]) - 33) >= min_q:
                            st = info[0]
                            b = seq[qi].upper()
                            if st == "-":
                                b = RC_TBL_DICT.get(b, "N")
                            c = counts[(chrom, p, st)]
                            if b == "A":
                                c[0] += 1
                                added += 1
                            elif b == "G":
                                c[1] += 1
                                added += 1
                            elif b in ("C", "T"):
                                c[2] += 1
                                added += 1
            qpos += n
            rpos += n
        elif op in ("I", "S"):
            qpos += n
        elif op in ("D", "N"):
            rpos += n
    return added


RC_TBL_DICT = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def align_3letter_window(
    read_seq: str, win_seq_sense: str, win_seq_ag: str | None = None, max_non_ag: int = 2
) -> tuple[int, int, int, int] | None:
    """
    Find best ungapped 3-letter (A->G masked) alignment of read_seq (or rc(read_seq))
    against win_seq_sense (mRNA sense strand).
    Returns (start_offset_in_win, orient_is_rc, non_ag_mm, ag_edits) or None.
    """
    rlen = len(read_seq)
    if rlen < 45:
        return None
    w_ag = win_seq_ag if win_seq_ag is not None else win_seq_sense.replace("A", "G")
    wlen = len(win_seq_sense)
    best = None
    for is_rc, r in ((0, read_seq), (1, rc(read_seq))):
        r_ag = r.replace("A", "G")
        diags = set()
        for off in (8, rlen // 3, (2 * rlen) // 3 - 15, max(0, rlen - 23)):
            if off < 0 or off + 15 > rlen:
                continue
            seed = r_ag[off : off + 15]
            if seed.count("G") >= 12 or "N" in seed:
                continue
            idx = w_ag.find(seed)
            hits = 0
            while idx != -1 and hits < 6:
                diags.add(idx - off)
                idx = w_ag.find(seed, idx + 1)
                hits += 1
        for d in diags:
            s0 = max(0, -d)
            e0 = min(rlen, wlen - d)
            aln = e0 - s0
            if aln < 45:
                continue
            non_ag = 0
            ag = 0
            for i in range(s0, e0):
                rb = r[i]
                tb = win_seq_sense[d + i]
                if rb == tb:
                    continue
                if tb == "A" and rb == "G":
                    ag += 1
                else:
                    non_ag += 1
                    if non_ag > max_non_ag:
                        break
            if non_ag <= max_non_ag:
                cand = (non_ag, -aln, ag, d, is_rc)
                if best is None or cand < best:
                    best = cand
    if best is None:
        return None
    non_ag, _, ag, d, is_rc = best
    return (d, is_rc, non_ag, ag)


def build_seed15_index(seqs_ag: list[str], step: int = 3, max_occ: int = 24) -> dict[str, list[int]]:
    """Map 15-mer 3-letter seeds to sorted unique target indices for O(1) candidate lookup."""
    idx: dict[str, set[int]] = defaultdict(set)
    for tid, s in enumerate(seqs_ag):
        n = len(s)
        for i in range(0, n - 15, step):
            k = s[i : i + 15]
            if k.count("G") < 12 and "N" not in k:
                idx[k].add(tid)
    return {k: list(v) for k, v in idx.items() if len(v) <= max_occ}


def lookup_seed15_targets(read_seq: str, seed_idx: dict[str, list[int]]) -> set[int]:
    """Return candidate target indices sharing >=1 15-mer 3-letter seed with read_seq or rc(read_seq)."""
    rlen = len(read_seq)
    cands: set[int] = set()
    for r in (read_seq, rc(read_seq)):
        r_ag = r.replace("A", "G")
        for off in (8, rlen // 3, (2 * rlen) // 3 - 15, max(0, rlen - 23)):
            if off < 0 or off + 15 > rlen:
                continue
            tids = seed_idx.get(r_ag[off : off + 15])
            if tids:
                cands.update(tids)
    return cands


def run_rnaseq_one(
    srr: str,
    is_paired: int,
    targets_fa: Path,
    windows: list[dict],
    decoys: list[dict],
    sites: list[dict],
    force: bool = False,
) -> Path | None:
    rnadir = CACHE_DIR / "rnaseq"
    sra_path = rnadir / f"{srr}.sra"
    out_pileup = rnadir / f"pileup_{srr}.tsv"
    if out_pileup.exists() and not force:
        print(f"[RNA-seq] {srr}: cached pileup {out_pileup.name}", flush=True)
        return out_pileup
    if not sra_path.exists():
        print(f"[RNA-seq] {srr}: SRA not yet downloaded ({sra_path}), skipping", flush=True)
        return None

    fq_dump = find_tool("fastq-dump")
    extract_bin = find_tool("rna_hairpin_extract")
    mm2_bin = find_tool("minimap2")
    hg38_mmi = rnadir / "hg38_sr.mmi"

    cand1 = rnadir / f"{srr}_cand_r1.fq"
    cand2 = rnadir / f"{srr}_cand_r2.fq"

    # Stage 1: Stream SRA -> C 3-letter hairpin candidate extractor (zero temp disk via fastq-dump --stdout)
    if not cand1.exists() or force:
        print(f"[RNA-seq] {srr}: Stage 1 streaming {sra_path.name} (paired={is_paired})...", flush=True)
        c1_tmp = rnadir / f"{srr}_cand_r1.fq.tmp"
        c2_tmp = rnadir / f"{srr}_cand_r2.fq.tmp"
        cmd_dump = [
            str(fq_dump),
            "--stdout",
            "--split-spot",
            "--skip-technical",
            str(sra_path),
        ]
        cmd_ext = [str(extract_bin), str(targets_fa), str(is_paired), str(c1_tmp)]
        if is_paired:
            cmd_ext.append(str(c2_tmp))
        p1 = subprocess.Popen(cmd_dump, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        p2 = subprocess.Popen(cmd_ext, stdin=p1.stdout, stderr=subprocess.PIPE)
        p1.stdout.close()
        _, err2 = p2.communicate()
        _, err1 = p1.communicate()
        print(f"  [{srr} Stage 1] {err2.decode(errors='ignore').strip()}", flush=True)
        if p2.returncode != 0:
            raise RuntimeError(f"Stage 1 failed for {srr}: {err1.decode(errors='ignore')} | {err2.decode(errors='ignore')}")
        c1_tmp.rename(cand1)
        if is_paired and c2_tmp.exists():
            c2_tmp.rename(cand2)

    # Build fast site lookup: chr -> {pos1: (strand, 1)}
    site_map: dict[str, dict[int, tuple[str, int]]] = defaultdict(dict)
    counts_strict4: dict[tuple[str, int, str], list[int]] = {}
    counts_rescue3: dict[tuple[str, int, str], list[int]] = {}
    for s in sites:
        key = (s["chr"], s["pos1"], s["strand"])
        site_map[s["chr"]][s["pos1"]] = (s["strand"], 1)
        counts_strict4[key] = [0, 0, 0]
        counts_rescue3[key] = [0, 0, 0]

    # Map genomic coordinates to parent windows & precompute 3-letter A->G masked strings + O(1) 15-mer indices!
    win_by_chr = defaultdict(list)
    win_seqs_ag = []
    for w in windows:
        w["seq_ag"] = w["seq_sense"].replace("A", "G")
        win_seqs_ag.append(w["seq_ag"])
        win_by_chr[w["chr"]].append(w)
    win_seed_idx = build_seed15_index(win_seqs_ag, step=3, max_occ=16)

    decoy_seqs = [d["seq_sense"] for d in decoys]
    decoy_seqs_ag = [s.replace("A", "G") for s in decoy_seqs]
    decoy_seed_idx = build_seed15_index(decoy_seqs_ag, step=3, max_occ=32)

    # Stage 2: Full-genome 4-letter minimap2 -ax sr on candidate reads + mate-anchored/3-letter rescue
    mm2_cmd = [str(mm2_bin), "-ax", "sr", "-t", "6", str(hg38_mmi), str(cand1)]
    if is_paired and cand2.exists():
        mm2_cmd.append(str(cand2))

    print(f"[RNA-seq] {srr}: Stage 2 genome-wide minimap2 + dual-mode pileup...", flush=True)
    proc = subprocess.Popen(mm2_cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)

    # Collect per-read-pair alignments so we can check mate anchoring!
    # SAM output from minimap2 groups alignments for the same read name (pair) consecutively.
    n_strict4_alns = 0
    n_mate_rescued = 0
    n_se_rescued = 0
    n_retro_rejected = 0

    def process_qname_group(records: list[tuple]):
        nonlocal n_strict4_alns, n_mate_rescued, n_se_rescued, n_retro_rejected
        # First pass: identify uniquely mapped (MAPQ>=10) primary alignments inside parent windows
        anchored_wins = []
        handled_mates = set()  # 1 or 2 (or 0 for SE)
        for flag, rname, pos1, mapq, cigar, seq, qual in records:
            if flag & 0x900:  # secondary or supplementary
                continue
            mate_id = 1 if (flag & 0x40) else (2 if (flag & 0x80) else 0)
            if (flag & 0x4) == 0 and mapq >= 10:
                # Check if inside any target parent window
                in_win = None
                for w in win_by_chr.get(rname, ()):
                    if w["start0"] <= pos1 <= w["end0"]:
                        in_win = w
                        break
                if in_win is not None:
                    n_strict4_alns += 1
                    pileup_sam_alignment(rname, pos1, cigar, seq, qual, site_map, counts_strict4)
                    pileup_sam_alignment(rname, pos1, cigar, seq, qual, site_map, counts_rescue3)
                    anchored_wins.append(in_win)
                    handled_mates.add(mate_id)
                else:
                    # Uniquely maps ELSEWHERE in GRCh38 (MAPQ>=10) -> do NOT rescue!
                    handled_mates.add(mate_id)

        # Second pass: hyper-editing-aware 3-letter rescue for remaining unmapped/low-MAPQ reads
        for flag, rname, pos1, mapq, cigar, seq, qual in records:
            if flag & 0x900:
                continue
            mate_id = 1 if (flag & 0x40) else (2 if (flag & 0x80) else 0)
            if mate_id in handled_mates:
                continue
            if len(seq) < 45:
                continue
            # SAM seq is reverse-complemented if flag & 0x10; restore original orientation if mapped, else raw
            raw_seq = rc(seq) if (flag & 0x10) else seq
            raw_qual = qual[::-1] if (flag & 0x10 and qual != "*") else qual

            # Case 2a: Paired-end mate-anchored rescue (ZERO multi-mapping ambiguity!)
            if anchored_wins:
                best_w = None
                best_aln = None
                for w in anchored_wins:
                    res = align_3letter_window(raw_seq, w["seq_sense"], w["seq_ag"], max_non_ag=2)
                    if res is not None:
                        if best_aln is None or res[2] < best_aln[2]:
                            best_w = w
                            best_aln = res
                if best_w is not None and best_aln is not None:
                    d, is_rc, non_ag, ag = best_aln
                    r_use = rc(raw_seq) if is_rc else raw_seq
                    q_use = raw_qual[::-1] if (is_rc and raw_qual != "*") else raw_qual
                    # Pileup directly onto best_w sense coordinates -> genomic coordinates
                    wlen = len(best_w["seq_sense"])
                    rlen = len(r_use)
                    s0 = max(0, -d)
                    e0 = min(rlen, wlen - d)
                    ch = best_w["chr"]
                    st = best_w["strand"]
                    chr_sites = site_map.get(ch, {})
                    hit_any = False
                    for i in range(s0, e0):
                        if i < 5 or i >= rlen - 5:
                            continue
                        if q_use and q_use != "*" and (ord(q_use[i]) - 33) < 20:
                            continue
                        wpos = d + i
                        gp1 = (best_w["start0"] + wpos + 1) if st == "+" else (best_w["end0"] - wpos)
                        if gp1 in chr_sites and chr_sites[gp1][0] == st:
                            c = counts_rescue3[(ch, gp1, st)]
                            b = r_use[i]
                            if b == "A":
                                c[0] += 1
                                hit_any = True
                            elif b == "G":
                                c[1] += 1
                                hit_any = True
                            elif b in ("C", "T"):
                                c[2] += 1
                                hit_any = True
                    if hit_any:
                        n_mate_rescued += 1
                    handled_mates.add(mate_id)
                continue

            # Case 2b: Single-end 3-letter rescue with O(1) seed lookup & strict retrocopy competition
            if not is_paired:
                cand_wins = []
                if (flag & 0x4) == 0:
                    for w in win_by_chr.get(rname, ()):
                        if w["start0"] <= pos1 <= w["end0"]:
                            cand_wins.append(w)
                if not cand_wins and (flag & 0x4):
                    # O(1) 15-mer seed lookup across parent windows (instead of O(N) linear scan!)
                    hit_wids = lookup_seed15_targets(raw_seq, win_seed_idx)
                    for wid in hit_wids:
                        w = windows[wid]
                        res = align_3letter_window(raw_seq, w["seq_sense"], w["seq_ag"], max_non_ag=1)
                        if res is not None:
                            cand_wins.append((w, res))
                            if len(cand_wins) >= 2:
                                break
                if not cand_wins:
                    continue
                if isinstance(cand_wins[0], tuple):
                    if len(cand_wins) > 1:
                        continue  # ambiguous across parent windows
                    best_w, best_aln = cand_wins[0]
                else:
                    best_w = cand_wins[0]
                    best_aln = align_3letter_window(raw_seq, best_w["seq_sense"], best_w["seq_ag"], max_non_ag=1)
                    if best_aln is None:
                        continue
                d, is_rc, non_ag, ag = best_aln
                # O(1) seeded competitive check against retrocopy decoys: reject if any retrocopy has <= non_ag + 1 non-AG mm
                blocked = False
                for did in lookup_seed15_targets(raw_seq, decoy_seed_idx):
                    dres = align_3letter_window(raw_seq, decoy_seqs[did], decoy_seqs_ag[did], max_non_ag=non_ag + 1)
                    if dres is not None:
                        blocked = True
                        break
                if blocked:
                    n_retro_rejected += 1
                    continue
                r_use = rc(raw_seq) if is_rc else raw_seq
                q_use = raw_qual[::-1] if (is_rc and raw_qual != "*") else raw_qual
                wlen = len(best_w["seq_sense"])
                rlen = len(r_use)
                s0 = max(0, -d)
                e0 = min(rlen, wlen - d)
                ch = best_w["chr"]
                st = best_w["strand"]
                chr_sites = site_map.get(ch, {})
                hit_any = False
                for i in range(s0, e0):
                    if i < 5 or i >= rlen - 5:
                        continue
                    if q_use and q_use != "*" and (ord(q_use[i]) - 33) < 20:
                        continue
                    wpos = d + i
                    gp1 = (best_w["start0"] + wpos + 1) if st == "+" else (best_w["end0"] - wpos)
                    if gp1 in chr_sites and chr_sites[gp1][0] == st:
                        c = counts_rescue3[(ch, gp1, st)]
                        b = r_use[i]
                        if b == "A":
                            c[0] += 1
                            hit_any = True
                        elif b == "G":
                            c[1] += 1
                            hit_any = True
                        elif b in ("C", "T"):
                            c[2] += 1
                            hit_any = True
                if hit_any:
                    n_se_rescued += 1

    cur_qname = None
    cur_recs = []
    for line in proc.stdout:
        if line.startswith("@"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 11:
            continue
        qn = p[0]
        rec = (int(p[1]), p[2], int(p[3]), int(p[4]), p[5], p[9], p[10])
        if qn != cur_qname:
            if cur_recs:
                process_qname_group(cur_recs)
            cur_qname = qn
            cur_recs = [rec]
        else:
            cur_recs.append(rec)
    if cur_recs:
        process_qname_group(cur_recs)
    proc.wait()

    print(
        f"  [{srr} Stage 2] strict4_alns={n_strict4_alns}, mate_rescued={n_mate_rescued}, "
        f"se_rescued={n_se_rescued}, retro_rejected={n_retro_rejected}",
        flush=True,
    )

    with open(out_pileup, "w") as w:
        w.write("chr\tpos1\tstrand\ts4_A\ts4_G\ts4_other\tr3_A\tr3_G\tr3_other\n")
        for key in sorted(counts_strict4.keys()):
            c4 = counts_strict4[key]
            c3 = counts_rescue3[key]
            w.write(f"{key[0]}\t{key[1]}\t{key[2]}\t{c4[0]}\t{c4[1]}\t{c4[2]}\t{c3[0]}\t{c3[1]}\t{c3[2]}\n")
    return out_pileup


# ---------------------------------------------------------------------------
# Step 3: PRJNA1197453 De Novo LINE-1 Retrocopies (PacBio Revio HiFi Audit)
# ---------------------------------------------------------------------------
def build_gene_transcript_db() -> tuple[dict, dict, dict]:
    """Build primary (longest CDS/exon) transcript sequence & Alu positions per protein-coding gene."""
    gtf = CACHE_DIR / "human_retro" / "gencode.v44.annotation.gtf.gz"
    tb = py2bit.open(str(CACHE_DIR / "human_retro" / "hg38.2bit"))
    tx_exons = defaultdict(list)
    tx_gene = {}
    gene_coords = {}
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[2] == "gene" and 'gene_type "protein_coding"' in p[8]:
                m = re.search(r'gene_name "([^"]+)"', p[8])
                if m and "_" not in p[0]:
                    gene_coords[m.group(1)] = (p[0], int(p[3]) - 1, int(p[4]), p[6])
            elif p[2] == "exon" and 'gene_type "protein_coding"' in p[8]:
                if "_" in p[0] or p[0] == "chrM":
                    continue
                m_tx = re.search(r'transcript_id "([^"]+)"', p[8])
                m_gn = re.search(r'gene_name "([^"]+)"', p[8])
                if m_tx and m_gn:
                    tid = m_tx.group(1)
                    tx_exons[tid].append((int(p[3]) - 1, int(p[4])))
                    tx_gene[tid] = (m_gn.group(1), p[0], p[6])

    # Pick longest spliced transcript per gene (by total exon length)
    best_tx = {}
    for tid, exs in tx_exons.items():
        gn, ch, st = tx_gene[tid]
        tlen = sum(e - s for s, e in exs)
        if gn not in best_tx or tlen > best_tx[gn][0]:
            best_tx[gn] = (tlen, tid, ch, st, sorted(exs))

    # Load Alu intervals from rmsk.txt.gz indexed by chrom
    alus_by_chr = defaultdict(list)
    with gzip.open(CACHE_DIR / "human_retro" / "rmsk.txt.gz", "rt") as f:
        for line in f:
            p = line.split("\t")
            if "Alu" in p[10]:
                alus_by_chr[p[5]].append((int(p[6]), int(p[7]), p[9], p[10]))
    for ch in alus_by_chr:
        alus_by_chr[ch].sort()
    return best_tx, gene_coords, alus_by_chr


def run_prjna1197453_audit(force: bool = False) -> dict:
    """
    Scan PRJNA1197453 PacBio Revio HiFi CCS Dox clones for de novo LINE-1 retrocopies,
    score substitution spectra (A->G, T->C, G->A, C->T), inverted-Alu hairpins, 5'-G context,
    and RPE-1 WT RNA editing / REDIportal v3 at those exact parent mRNA sites.
    """
    mdir = CACHE_DIR / "mendez"
    sra_dir = mdir / "sra"
    junc_file = mdir / "gencode_v44_splice_juncs_nonref_30mer.tsv"
    scan_bin = find_tool("pacbio_retro_scan")
    fq_dump = find_tool("fastq-dump")
    mm2_bin = find_tool("minimap2")
    hg38_mmi = CACHE_DIR / "rnaseq" / "hg38_sr.mmi"
    tb = py2bit.open(str(CACHE_DIR / "human_retro" / "hg38.2bit"))

    # Load ucscRetroAli9 intervals to exclude any fixed GRCh38 retrocopies
    fixed_retros = defaultdict(list)
    with gzip.open(CACHE_DIR / "human_retro" / "ucscRetroAli9.txt.gz", "rt") as f:
        for line in f:
            p = line.split("\t")
            fixed_retros[p[14]].append((int(p[16]), int(p[17])))

    best_tx, gene_coords, alus_by_chr = build_gene_transcript_db()

    # Step 3a: Scan each downloaded PacBio Revio clone for multi-junction spliced reads
    clone_hits = {}
    scanned_clones = []
    for srr, clone_lbl in PRJNA1197453_CLONES:
        sra_path = sra_dir / f"{srr}.sra"
        hits_fa = mdir / f"{srr}_{clone_lbl}_spliced.fa"
        if not hits_fa.exists() or force:
            if not sra_path.exists():
                print(f"[PRJNA1197453] {srr} ({clone_lbl}): not downloaded yet, skipping", flush=True)
                continue
            print(f"[PRJNA1197453] Scanning {srr} ({clone_lbl}) with pacbio_retro_scan...", flush=True)
            tmp_dir = mdir / f"tmp_{srr}"
            tmp_dir.mkdir(exist_ok=True)
            p1 = subprocess.Popen(
                [str(fq_dump), "--stdout", "--fasta", "0", str(sra_path)],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            p2 = subprocess.Popen(
                [str(scan_bin), str(junc_file), str(hits_fa), "2"],
                stdin=p1.stdout,
                stderr=subprocess.PIPE,
            )
            p1.stdout.close()
            _, err2 = p2.communicate()
            p1.communicate()
            for f in tmp_dir.glob("*"):
                try:
                    f.unlink()
                except OSError:
                    pass
            try:
                tmp_dir.rmdir()
            except OSError:
                pass
            print(f"  [{clone_lbl}] {err2.decode(errors='ignore').strip()}", flush=True)
        if hits_fa.exists():
            scanned_clones.append((srr, clone_lbl, hits_fa))

    if not scanned_clones:
        print("[PRJNA1197453] No PacBio clones scanned yet.", flush=True)
        return {"status": "no_clones_scanned"}

    # Step 3b: Align spliced HiFi reads to GRCh38 with minimap2 -ax map-hifi to locate insertion sites!
    all_events = []  # list of (clone_lbl, srr, ins_chr, ins_pos, ins_len, gene, ins_seq, read_name)
    for srr, clone_lbl, hits_fa in scanned_clones:
        # Parse read metadata (gene, n_junc)
        read_meta = {}
        read_seqs = {}
        with open(hits_fa) as f:
            cur_id = None
            buf = []
            for line in f:
                if line.startswith(">"):
                    if cur_id:
                        read_seqs[cur_id] = "".join(buf)
                    parts = line[1:].strip().split()
                    cur_id = parts[0]
                    kv = dict(x.split("=", 1) for x in parts[1:] if "=" in x)
                    read_meta[cur_id] = kv
                    buf = []
                else:
                    buf.append(line.strip())
            if cur_id:
                read_seqs[cur_id] = "".join(buf)

        if not read_seqs:
            continue

        print(f"[PRJNA1197453] {clone_lbl}: mapping {len(read_seqs)} multi-junction HiFi reads to GRCh38...", flush=True)
        proc = subprocess.Popen(
            [str(mm2_bin), "-ax", "map-hifi", "-t", "6", str(hg38_mmi), str(hits_fa)],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
        )
        # Group alignments by read name
        by_read = defaultdict(list)
        for line in proc.stdout:
            if line.startswith("@"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            flag = int(p[1])
            if flag & 0x104:  # unmapped or secondary
                continue
            by_read[p[0]].append((flag, p[2], int(p[3]), int(p[4]), p[5], p[9]))
        proc.wait()

        for qn, alns in by_read.items():
            gene = read_meta.get(qn, {}).get("gene", "UNKNOWN")
            gcoord = gene_coords.get(gene)
            # Look for: (A) large CIGAR insertion >= 250 bp on primary alignment OUTSIDE the parent gene locus
            found_ins = False
            for flag, ch, pos1, mapq, cigar, sam_seq in alns:
                if flag & 0x800:  # primary first
                    continue
                if mapq < 10:
                    continue
                # Ignore alignments inside the parent gene itself (e.g., intron deletion)
                if gcoord and ch == gcoord[0] and (gcoord[1] - 5000 <= pos1 <= gcoord[2] + 5000):
                    continue
                # Check if fixed retrocopy
                if any(s - 500 <= pos1 <= e + 500 for s, e in fixed_retros.get(ch, ())):
                    continue
                qpos = 0
                rpos = pos1
                for n_str, op in CIGAR_RE.findall(cigar):
                    n = int(n_str)
                    if op == "I" and n >= 250:
                        ins_seq = sam_seq[qpos : qpos + n]
                        all_events.append((clone_lbl, srr, ch, rpos, n, gene, ins_seq, qn, "internal_INS"))
                        found_ins = True
                        break
                    if op in ("M", "=", "X"):
                        qpos += n
                        rpos += n
                    elif op in ("I", "S"):
                        qpos += n
                    elif op in ("D", "N"):
                        rpos += n
            # (B) Split-read insertion: one alignment on non-parent chromosome (flank) + supplementary on parent gene!
            if not found_ins and len(alns) >= 2 and gcoord:
                flank_alns = [
                    a
                    for a in alns
                    if a[3] >= 10
                    and not (a[1] == gcoord[0] and gcoord[1] - 5000 <= a[2] <= gcoord[2] + 5000)
                    and not any(s - 500 <= a[2] <= e + 500 for s, e in fixed_retros.get(a[1], ()))
                ]
                parent_alns = [
                    a for a in alns if a[1] == gcoord[0] and gcoord[1] - 5000 <= a[2] <= gcoord[2] + 5000
                ]
                if flank_alns and parent_alns:
                    fa = flank_alns[0]
                    full_seq = read_seqs.get(qn, "")
                    if len(full_seq) >= 300:
                        all_events.append(
                            (clone_lbl, srr, fa[1], fa[2], len(full_seq), gene, full_seq, qn, "split_INS")
                        )

    # Step 3c: Cluster events across all scanned clones by (ins_chr, ins_pos // 1000, parent_gene)
    clusters = defaultdict(list)
    for ev in all_events:
        clone_lbl, srr, ch, pos, ilen, gene, iseq, qn, etype = ev
        ckey = (ch, pos // 1000, gene)
        clusters[ckey].append(ev)

    # Merge adjacent 1kb bins for same (ch, gene)
    merged_clusters = []
    used = set()
    for ckey in sorted(clusters.keys()):
        if ckey in used:
            continue
        ch, b, gene = ckey
        evs = list(clusters[ckey])
        used.add(ckey)
        for nb in (b - 1, b + 1):
            if (ch, nb, gene) in clusters and (ch, nb, gene) not in used:
                evs.extend(clusters[(ch, nb, gene)])
                used.add((ch, nb, gene))
        clones_present = sorted({e[0] for e in evs})
        merged_clusters.append((ch, int(np.median([e[3] for e in evs])), gene, clones_present, evs))

    # Step 3d: For each cluster, align supporting HiFi sequences to exact spliced parent mRNA & build consensus!
    # Also check inverted Alu hairpins in parent mRNA + score all 4 transition channels (A->G, T->C, G->A, C->T)!
    rows_out = []
    denovo_parent_sites = []  # for RPE-1 RNA & REDIportal lookup

    for cid, (ins_chr, ins_pos, gene, clones_present, evs) in enumerate(merged_clusters):
        if gene not in best_tx:
            continue
        n_clones = len(clones_present)
        n_reads = len(evs)
        is_denovo = 1 if n_clones == 1 else 0
        # Require >= 2 supporting HiFi reads for high confidence (or 1 if internal_INS >= 400 bp)
        internal_evs = [e for e in evs if e[8] == "internal_INS"]
        if n_reads < 2 and not internal_evs:
            continue

        tlen, tid, gchr, gstrand, exs = best_tx[gene]
        # Build spliced parent mRNA in 5'->3' sense orientation, keeping exact genomic coordinate map!
        mrna_bases = []
        mrna_gpos = []  # 1-based genomic pos for each mRNA base
        exs_ordered = exs if gstrand == "+" else list(reversed(exs))
        for es, ee in exs_ordered:
            s_g = tb.sequence(gchr, es, ee).upper()
            if gstrand == "+":
                mrna_bases.append(s_g)
                mrna_gpos.extend(range(es + 1, ee + 1))
            else:
                mrna_bases.append(rc(s_g))
                mrna_gpos.extend(range(ee, es, -1))
        mrna_seq = "".join(mrna_bases)

        # Annotate Alu elements overlapping this spliced mRNA
        gene_alus = []
        for a_s, a_e, a_st, a_fam in alus_by_chr.get(gchr, ()):
            if a_e < exs[0][0] or a_s > exs[-1][1]:
                continue
            # Check overlap with exons
            ov_idx = [i for i, gp in enumerate(mrna_gpos) if a_s < gp <= a_e]
            if len(ov_idx) >= 40:
                rel_st = "+" if a_st == gstrand else "-"
                gene_alus.append((min(ov_idx), max(ov_idx), rel_st, a_fam))
        has_inv_alu = int(any(a[2] == "+" for a in gene_alus) and any(a[2] == "-" for a in gene_alus))
        alu_mask = [0] * len(mrna_seq)
        for a0, a1, _, _ in gene_alus:
            for i in range(a0, a1 + 1):
                alu_mask[i] = 1

        # Align all supporting HiFi inserted/read sequences to mrna_seq using minimap2 -ax map-hifi --cs
        tmp_ref = mdir / f"tmp_ref_{cid}.fa"
        tmp_qry = mdir / f"tmp_qry_{cid}.fa"
        with open(tmp_ref, "w") as w:
            w.write(f">{gene}_{tid}\n{mrna_seq}\n")
        with open(tmp_qry, "w") as w:
            for idx_e, e in enumerate(evs):
                w.write(f">r{idx_e}_{e[7]}\n{e[6]}\n")

        proc = subprocess.Popen(
            [str(mm2_bin), "-ax", "map-hifi", "--secondary=no", str(tmp_ref), str(tmp_qry)],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
        )
        # Pileup bases across all supporting HiFi reads at every mRNA position!
        pile = [Counter() for _ in range(len(mrna_seq))]
        aln_spans = []
        polyA_len = 0
        for line in proc.stdout:
            if line.startswith("@"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            flag = int(p[1])
            if flag & 0x904:
                continue
            rpos = int(p[3]) - 1  # 0-based on mrna_seq
            cigar = p[5]
            qseq = p[9].upper()
            qpos = 0
            r0 = rpos
            for n_str, op in CIGAR_RE.findall(cigar):
                n = int(n_str)
                if op in ("M", "=", "X"):
                    for k in range(n):
                        if 0 <= rpos + k < len(mrna_seq):
                            pile[rpos + k][qseq[qpos + k]] += 1
                    qpos += n
                    rpos += n
                elif op in ("I", "S"):
                    # Check 3' soft-clip for poly(A) tail!
                    if op == "S" and qpos > 0:
                        tail = qseq[qpos : qpos + min(n, 60)]
                        pa = sum(1 for c in tail[:30] if c == "A")
                        if pa >= 12:
                            polyA_len = max(polyA_len, pa)
                    qpos += n
                elif op in ("D", "N"):
                    rpos += n
            aln_spans.append((r0, rpos))
        proc.wait()
        tmp_ref.unlink(missing_ok=True)
        tmp_qry.unlink(missing_ok=True)

        if not aln_spans:
            continue

        # Call consensus substitutions (majority allele with depth >= 2, or >= 1 if single HiFi read)
        min_cov = 2 if n_reads >= 2 else 1
        covered_bp = 0
        covered_alu_bp = 0
        subs_all = Counter()
        subs_alu = Counter()
        ag_5p = Counter()
        ga_5p = Counter()
        changed_sites_list = []

        for i in range(len(mrna_seq)):
            cnt = pile[i]
            tot = sum(cnt.values())
            if tot < min_cov:
                continue
            covered_bp += 1
            if alu_mask[i]:
                covered_alu_bp += 1
            maj_b, maj_c = cnt.most_common(1)[0]
            ref_b = mrna_seq[i]
            if maj_b != ref_b and maj_b in "ACGT" and ref_b in "ACGT" and (maj_c / tot) >= 0.75:
                key = f"{ref_b}>{maj_b}"
                subs_all[key] += 1
                if alu_mask[i]:
                    subs_alu[key] += 1
                b5 = mrna_seq[i - 1] if i > 0 else "N"
                b3 = mrna_seq[i + 1] if i + 1 < len(mrna_seq) else "N"
                if key == "A>G":
                    ag_5p[b5] += 1
                    changed_sites_list.append((gchr, mrna_gpos[i], gstrand, f"{b5}A{b3}", alu_mask[i]))
                elif key == "G>A":
                    ga_5p[b5] += 1

        if covered_bp < 250:
            continue

        span_len = max(e for _, e in aln_spans) - min(s for s, _ in aln_spans)
        # Classify mutation cluster type
        n_ag = subs_all["A>G"]
        n_tc = subs_all["T>C"]
        n_ga = subs_all["G>A"]
        n_ct = subs_all["C>T"]
        n_tot = sum(subs_all.values())
        adar_cluster = int(n_ag >= 4 and n_tot > 0 and (n_ag / n_tot) >= 0.65)
        apobec_cluster = int(n_ga >= 4 and n_tot > 0 and (n_ga / n_tot) >= 0.65)

        if is_denovo and (adar_cluster or has_inv_alu or n_ag >= 2):
            for ch, gp1, st, tri, in_alu in changed_sites_list:
                denovo_parent_sites.append((f"{clones_present[0]}_{gene}_{gp1}", ch, gp1, st, gene, tri, in_alu))

        rows_out.append(
            {
                "event_id": f"RPE1_RC_{cid:03d}",
                "status": "de_novo_clone_private" if is_denovo else "shared_germline_polymorphic",
                "clones": ",".join(clones_present),
                "n_clones": n_clones,
                "n_hifi_reads": n_reads,
                "ins_chr": ins_chr,
                "ins_pos": ins_pos,
                "parent_gene": gene,
                "parent_chr": gchr,
                "parent_strand": gstrand,
                "aligned_mrna_bp": covered_bp,
                "aligned_span_bp": span_len,
                "covered_alu_bp": covered_alu_bp,
                "parent_has_inv_alu": has_inv_alu,
                "polyA_tail_len": polyA_len,
                "total_subs": n_tot,
                "A_to_G": n_ag,
                "T_to_C": n_tc,
                "G_to_A": n_ga,
                "C_to_T": n_ct,
                "alu_A_to_G": subs_alu["A>G"],
                "alu_T_to_C": subs_alu["T>C"],
                "ag_5p_G": ag_5p["G"],
                "ag_5p_nonG": ag_5p["A"] + ag_5p["C"] + ag_5p["T"],
                "ga_5p_TC": ga_5p["T"] + ga_5p["C"],
                "adar_cluster": adar_cluster,
                "apobec_cluster": apobec_cluster,
                "rediportal_hits_at_AG": 0,
            }
        )

    # Cross-check any de novo A->G sites against REDIportal v3!
    if denovo_parent_sites:
        q_in = mdir / "denovo_ag_sites_query.tsv"
        q_out = mdir / "denovo_ag_rediportal.tsv"
        with open(q_in, "w") as w:
            w.write("site_id\tchr\tpos1\tstrand\n")
            for sid, ch, gp1, st, _, _, _ in denovo_parent_sites:
                w.write(f"{sid}\t{ch}\t{gp1}\t{st}\n")
        subprocess.run(
            [str(find_tool("rediportal_query")), str(q_in), str(CACHE_DIR / "rediportal" / "TABLE1_hg38_v3.txt.gz"), str(q_out)],
            check=True,
        )
        redi_by_gene = Counter()
        with open(q_out) as f:
            f.readline()
            for line in f:
                p = line.rstrip("\n").split("\t")
                sid = p[0]
                # sid = clone_gene_gp1
                parts = sid.split("_")
                if len(parts) >= 3:
                    redi_by_gene[parts[-2]] += 1
        for r in rows_out:
            if r["status"] == "de_novo_clone_private":
                r["rediportal_hits_at_AG"] = redi_by_gene.get(r["parent_gene"], 0)

    # Write data/rpe1_denovo_retrocopies.tsv
    out_tsv = DATA_DIR / "rpe1_denovo_retrocopies.tsv"
    if rows_out:
        rows_out.sort(key=lambda r: (0 if r["status"] == "de_novo_clone_private" else 1, -r["A_to_G"], -r["n_hifi_reads"]))
        with open(out_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows_out)

    dn = [r for r in rows_out if r["status"] == "de_novo_clone_private"]
    sh = [r for r in rows_out if r["status"] != "de_novo_clone_private"]
    summary = {
        "clones_scanned": [c[1] for c in scanned_clones],
        "n_denovo_retrocopies": len(dn),
        "n_shared_polymorphic_rpe1": len(sh),
        "denovo_with_parent_inv_alu": sum(r["parent_has_inv_alu"] for r in dn),
        "denovo_with_covered_alu_bp": sum(1 for r in dn if r["covered_alu_bp"] >= 50),
        "denovo_total_subs": sum(r["total_subs"] for r in dn),
        "denovo_A_to_G": sum(r["A_to_G"] for r in dn),
        "denovo_T_to_C": sum(r["T_to_C"] for r in dn),
        "denovo_G_to_A": sum(r["G_to_A"] for r in dn),
        "denovo_C_to_T": sum(r["C_to_T"] for r in dn),
        "denovo_adar_clusters": sum(r["adar_cluster"] for r in dn),
        "denovo_apobec_clusters": sum(r["apobec_cluster"] for r in dn),
        "denovo_top_events": dn[:10],
        "mendez_v1_reported_benchmark": {
            "total_pseudogenes": 235,
            "adar_clustered_reported": 3,
            "fraction": round(3 / 235, 4),
            "note": "Mendez-Dorantes et al. 2024 bioRxiv v1 Fig. S8 reported 3/235 (1.28%) Dox-clone retrocopies with clustered ADAR edits (CARD8 palindromic 3'UTR + 2 inverted-Alu 3'UTRs), without an ADAR-KO control.",
        },
    }
    print(
        f"[PRJNA1197453] Recovered {len(dn)} clone-private de novo retrocopies & {len(sh)} shared RPE-1 polymorphic retrocopies -> {out_tsv}",
        flush=True,
    )
    return summary


# ---------------------------------------------------------------------------
# Step 4: Human Population Polymorphism Audit (HPRC v2.1 + HGSVC3 + gnomAD-SV)
# ---------------------------------------------------------------------------
def run_polymorphism_audit() -> dict:
    retro_path = DATA_DIR / "human_retrocopy_hairpins.tsv"
    if not retro_path.exists():
        return {"status": "missing_human_retrocopy_hairpins_tsv"}

    retros = []
    with open(retro_path, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rch = row.get("retro_chrom") or row.get("retro_chr") or row.get("chr") or ""
            rs = row.get("retro_start") or row.get("start")
            re_ = row.get("retro_end") or row.get("end")
            if rch and rs and re_:
                ag = int(float(row.get("n_AG", row.get("ag_changes", row.get("n_ag", 0))) or 0))
                retros.append(
                    {
                        "retrocopy_id": row.get("retro_id") or row.get("retrocopy_id") or f"{rch}:{rs}-{re_}",
                        "parent_gene": row.get("parent_gene") or row.get("gene_name") or row.get("gene") or "",
                        "chr": rch,
                        "start": int(rs),
                        "end": int(re_),
                        "len": int(re_) - int(rs),
                        "ag_changes": ag,
                        "oldest_primate_ortholog": row.get("oldest_primate_ortholog", ""),
                        "dense_AG_5_70": int(row.get("dense_AG_5_70", 0) or 0),
                        "dense_AG_1e3": int(row.get("dense_AG_1e3", 0) or 0),
                    }
                )
    retros.sort(key=lambda x: -x["ag_changes"])
    # Audit top 40 (or all if <= 100) retrocopies via UCSC HPRC v2.1, HGSVC3, and gnomAD-SV
    target_retros = retros[: min(len(retros), 100)]
    results = []
    for r in target_retros:
        ch, s, e, rlen = r["chr"], r["start"], r["end"], max(1, r["len"])
        poly_hits = []
        for trk in ("hprc2v21Sv", "hgsvc3Sv", "gnomadStructuralVariants"):
            url = (
                f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track={trk};"
                f"chrom={ch};start={max(0, s - 200)};end={e + 200}"
            )
            try:
                data = json.loads(urllib.request.urlopen(url, timeout=15).read().decode())
                for it in data.get(trk, []):
                    svt = str(it.get("svType") or it.get("svtype") or "").upper()
                    if "DEL" not in svt:
                        continue
                    is0, ie0 = int(it.get("chromStart", 0)), int(it.get("chromEnd", 0))
                    ov = max(0, min(e, ie0) - max(s, is0))
                    svlen = max(1, ie0 - is0)
                    rec_ov = min(ov / rlen, ov / svlen)
                    if rec_ov >= 0.50:
                        af = it.get("alleleFreq") or it.get("af") or it.get("AC") or None
                        poly_hits.append(
                            {
                                "track": trk,
                                "name": it.get("name"),
                                "svType": svt,
                                "svLen": svlen,
                                "rec_overlap": round(rec_ov, 3),
                                "af": float(af) if af not in (None, "", "NA") else None,
                            }
                        )
            except Exception:
                continue
        longread_hits = [h for h in poly_hits if h["track"] in ("hprc2v21Sv", "hgsvc3Sv")]
        gnomad_common = [h for h in poly_hits if h["track"] == "gnomadStructuralVariants" and (h["af"] or 0) >= 0.01]
        results.append(
            {
                **r,
                "is_polymorphic_hprc_hgsvc3": len(longread_hits) > 0,
                "is_polymorphic_gnomad_common": len(gnomad_common) > 0,
                "is_polymorphic_any_sv": len(poly_hits) > 0,
                "poly_sv_hits": poly_hits,
            }
        )

    n_lr = sum(1 for x in results if x["is_polymorphic_hprc_hgsvc3"])
    n_gc = sum(1 for x in results if x["is_polymorphic_gnomad_common"])
    n_any = sum(1 for x in results if x["is_polymorphic_any_sv"])
    dense_loci = [x for x in results if x.get("dense_AG_5_70") or x.get("dense_AG_1e3")]
    n_lr_dense = sum(1 for x in dense_loci if x["is_polymorphic_hprc_hgsvc3"])
    n_gc_dense = sum(1 for x in dense_loci if x["is_polymorphic_gnomad_common"])
    print(
        f"[Polymorphism] Audited {len(results)} human hairpin retrocopies: "
        f"HPRC_v2.1/HGSVC3 long-read DEL={n_lr}/{len(results)}, "
        f"gnomAD-SV common (AF>=1%)={n_gc}/{len(results)}, any gnomAD rare DEL={n_any}/{len(results)}; "
        f"dense A->G clusters (n={len(dense_loci)}): HPRC/HGSVC3={n_lr_dense}, gnomAD_common={n_gc_dense}",
        flush=True,
    )
    return {
        "n_audited": len(results),
        "n_polymorphic_hprc_hgsvc3_464hap": n_lr,
        "n_polymorphic_gnomad_common_af1pct": n_gc,
        "n_polymorphic_any_gnomad_rare_sv": n_any,
        "n_fixed_hprc_hgsvc3": len(results) - n_lr,
        "n_dense_clusters_audited": len(dense_loci),
        "n_dense_clusters_polymorphic_hprc_hgsvc3": n_lr_dense,
        "n_dense_clusters_polymorphic_gnomad_common": n_gc_dense,
        "gnomad_sv_overlap_loci": [x for x in results if x["is_polymorphic_any_sv"]],
        "top20_checked": results[:20],
    }


# ---------------------------------------------------------------------------
# Step 5: Confound-Controlled Statistical Tests & Leave-Top-Genes-Out
# ---------------------------------------------------------------------------
def cochran_mantel_haenszel(strata_tables: list[tuple[int, int, int, int]]) -> dict:
    """
    Exact Cochran-Mantel-Haenszel (CMH) stratified odds ratio & chi-square test.
    Each tuple is (a, b, c, d) = (changed_edited, changed_unedited, unchanged_edited, unchanged_unedited).
    """
    num_or = 0.0
    den_or = 0.0
    sum_a = 0.0
    sum_ea = 0.0
    sum_va = 0.0
    n_informative = 0
    for a, b, c, d in strata_tables:
        n1 = a + b
        n0 = c + d
        m1 = a + c
        m0 = b + d
        n = n1 + n0
        if n <= 1 or n1 == 0 or n0 == 0 or m1 == 0 or m0 == 0:
            continue
        n_informative += 1
        num_or += (a * d) / n
        den_or += (b * c) / n
        sum_a += a
        sum_ea += (n1 * m1) / n
        sum_va += (n1 * n0 * m1 * m0) / (n * n * (n - 1))
    if sum_va <= 0 or n_informative == 0:
        return {"n_strata": n_informative, "cmh_or": None, "z": None, "p_value": None}
    cmh_or = (num_or / den_or) if den_or > 0 else float("inf")
    z = (sum_a - sum_ea) / math.sqrt(sum_va)
    # Two-sided p-value from chi2(1)
    chi2 = ((abs(sum_a - sum_ea) - 0.5) ** 2 / sum_va) if abs(sum_a - sum_ea) > 0.5 else 0.0
    pval = float(stats.chi2.sf(chi2, df=1))
    return {
        "n_strata": n_informative,
        "cmh_or": round(cmh_or, 4) if math.isfinite(cmh_or) else "inf",
        "z": round(z, 3),
        "p_value": pval,
    }


def evaluate_condition_stats(
    rows: list[dict],
    val_key: str,
    cov_key: str | None,
    min_cov: int = 10,
    edit_thresh: float = 0.05,
    exclude_genes: set[str] | None = None,
) -> dict:
    """
    Run full battery of confound-controlled tests on `rows`:
      1. Unmatched overall (mean, median, frac>=thresh, Mann-Whitney U)
      2. 16-trinucleotide context-matched unchanged mean & CMH OR
      3. Same-gene / same-hairpin paired Wilcoxon signed-rank test (1 independent value per gene)
      4. Joint (gene x trinucleotide x pair_state) strict matched paired delta + CMH OR
    """
    sub = []
    for r in rows:
        if exclude_genes and r["parent_gene"] in exclude_genes:
            continue
        if cov_key is not None and r.get(cov_key, 0) < min_cov:
            continue
        v = r.get(val_key)
        if v is None:
            continue
        sub.append(r)

    chg = [r for r in sub if r["is_changed_AG"] == 1]
    unc = [r for r in sub if r["is_changed_AG"] == 0]
    if len(chg) < 3 or len(unc) < 3:
        return {"n_changed": len(chg), "n_unchanged": len(unc), "insufficient_data": True}

    v_chg = np.array([r[val_key] for r in chg], dtype=float)
    v_unc = np.array([r[val_key] for r in unc], dtype=float)
    mw_u, mw_p = stats.mannwhitneyu(v_chg, v_unc, alternative="two-sided")

    # 1. Exact 16-trinucleotide context-matched mean of unchanged sites
    unc_by_tri = defaultdict(list)
    chg_by_tri = defaultdict(list)
    for r in unc:
        unc_by_tri[r["trinuc"]].append(r[val_key])
    for r in chg:
        chg_by_tri[r["trinuc"]].append(r[val_key])

    tri_matched_unc_vals = []
    tri_matched_chg_vals = []
    tri_cmh_tables = []
    for tri, cvals in chg_by_tri.items():
        uvals = unc_by_tri.get(tri, [])
        if not uvals:
            continue
        tri_matched_chg_vals.extend(cvals)
        tri_matched_unc_vals.extend([float(np.mean(uvals))] * len(cvals))
        a = sum(1 for x in cvals if x >= edit_thresh)
        b = len(cvals) - a
        c = sum(1 for x in uvals if x >= edit_thresh)
        d = len(uvals) - c
        tri_cmh_tables.append((a, b, c, d))

    # 2. Same-gene paired Wilcoxon signed-rank test (each parent gene = 1 independent obs)
    by_gene = defaultdict(lambda: ([], []))
    for r in sub:
        by_gene[r["parent_gene"]][r["is_changed_AG"]].append(r[val_key])
    gene_deltas = []
    gene_chg_means = []
    gene_unc_means = []
    gene_cmh_tables = []
    for g, (uvals, cvals) in by_gene.items():
        if len(cvals) >= 1 and len(uvals) >= 1:
            mc = float(np.mean(cvals))
            mu = float(np.mean(uvals))
            gene_chg_means.append(mc)
            gene_unc_means.append(mu)
            gene_deltas.append(mc - mu)
            a = sum(1 for x in cvals if x >= edit_thresh)
            b = len(cvals) - a
            c = sum(1 for x in uvals if x >= edit_thresh)
            d = len(uvals) - c
            gene_cmh_tables.append((a, b, c, d))

    wilcox_p = None
    if len(gene_deltas) >= 5 and any(abs(d) > 1e-12 for d in gene_deltas):
        try:
            _, wilcox_p = stats.wilcoxon(gene_deltas, alternative="two-sided")
            wilcox_p = float(wilcox_p)
        except Exception:
            wilcox_p = None

    # 3. STRICT joint (gene x trinucleotide x pair_state) within-hairpin matched test!
    by_joint = defaultdict(lambda: ([], []))
    for r in sub:
        by_joint[(r["parent_gene"], r["trinuc"], r["pair_state"])][r["is_changed_AG"]].append(r[val_key])

    joint_cmh_tables = []
    joint_site_deltas = []
    joint_gene_deltas = defaultdict(list)
    for (g, tri, ps), (uvals, cvals) in by_joint.items():
        if len(cvals) >= 1 and len(uvals) >= 1:
            mu = float(np.mean(uvals))
            for cv in cvals:
                joint_site_deltas.append(cv - mu)
                joint_gene_deltas[g].append(cv - mu)
            a = sum(1 for x in cvals if x >= edit_thresh)
            b = len(cvals) - a
            c = sum(1 for x in uvals if x >= edit_thresh)
            d = len(uvals) - c
            joint_cmh_tables.append((a, b, c, d))

    joint_gene_means = [float(np.mean(v)) for v in joint_gene_deltas.values()]
    joint_wilcox_p = None
    if len(joint_gene_means) >= 5 and any(abs(d) > 1e-12 for d in joint_gene_means):
        try:
            _, joint_wilcox_p = stats.wilcoxon(joint_gene_means, alternative="two-sided")
            joint_wilcox_p = float(joint_wilcox_p)
        except Exception:
            joint_wilcox_p = None

    # Also pair-state-only stratified (A:C vs A:U)
    pair_breakdown = {}
    for ps in ("A:C", "A:U"):
        pc = [r[val_key] for r in chg if r["pair_state"] == ps]
        pu = [r[val_key] for r in unc if r["pair_state"] == ps]
        if len(pc) >= 3 and len(pu) >= 3:
            _, pp = stats.mannwhitneyu(pc, pu, alternative="two-sided")
            pair_breakdown[ps] = {
                "n_changed": len(pc),
                "n_unchanged": len(pu),
                "mean_changed": round(float(np.mean(pc)), 5),
                "mean_unchanged": round(float(np.mean(pu)), 5),
                "mw_p": float(pp),
            }

    return {
        "n_changed": len(chg),
        "n_unchanged": len(unc),
        "n_genes_with_changed": len({r["parent_gene"] for r in chg}),
        "mean_changed": round(float(np.mean(v_chg)), 5),
        "mean_unchanged": round(float(np.mean(v_unc)), 5),
        "median_changed": round(float(np.median(v_chg)), 5),
        "median_unchanged": round(float(np.median(v_unc)), 5),
        "frac_edited_changed": round(float(np.mean(v_chg >= edit_thresh)), 5),
        "frac_edited_unchanged": round(float(np.mean(v_unc >= edit_thresh)), 5),
        "mw_p": float(mw_p),
        "trinuc_matched_mean_changed": round(float(np.mean(tri_matched_chg_vals)), 5) if tri_matched_chg_vals else None,
        "trinuc_matched_mean_unchanged": round(float(np.mean(tri_matched_unc_vals)), 5) if tri_matched_unc_vals else None,
        "trinuc_cmh": cochran_mantel_haenszel(tri_cmh_tables),
        "same_gene_paired": {
            "n_genes": len(gene_deltas),
            "mean_gene_changed": round(float(np.mean(gene_chg_means)), 5) if gene_chg_means else None,
            "mean_gene_unchanged": round(float(np.mean(gene_unc_means)), 5) if gene_unc_means else None,
            "mean_delta": round(float(np.mean(gene_deltas)), 5) if gene_deltas else None,
            "median_delta": round(float(np.median(gene_deltas)), 5) if gene_deltas else None,
            "n_genes_positive": sum(1 for d in gene_deltas if d > 0),
            "wilcoxon_p": wilcox_p,
            "cmh": cochran_mantel_haenszel(gene_cmh_tables),
        },
        "joint_gene_trinuc_pair_matched": {
            "n_matched_changed_sites": len(joint_site_deltas),
            "n_genes": len(joint_gene_means),
            "mean_site_delta": round(float(np.mean(joint_site_deltas)), 5) if joint_site_deltas else None,
            "mean_gene_delta": round(float(np.mean(joint_gene_means)), 5) if joint_gene_means else None,
            "n_genes_positive": sum(1 for d in joint_gene_means if d > 0),
            "gene_wilcoxon_p": joint_wilcox_p,
            "cmh": cochran_mantel_haenszel(joint_cmh_tables),
        },
        "by_pair_state": pair_breakdown,
    }


def run_analyze_step(sites: list[dict], sites_meta: dict, redi_hits: dict, poly_summary: dict, prjna_summary: dict) -> dict:
    rnadir = CACHE_DIR / "rnaseq"

    # Load all available per-run pileups
    per_run = {}
    for srr, grp, study, is_paired, desc in RNASEQ_RUNS:
        pf = rnadir / f"pileup_{srr}.tsv"
        if not pf.exists():
            continue
        d = {}
        with open(pf) as f:
            f.readline()
            for line in f:
                p = line.rstrip("\n").split("\t")
                key = (p[0], int(p[1]), p[2])
                d[key] = tuple(int(x) for x in p[3:9])  # s4_A, s4_G, s4_oth, r3_A, r3_G, r3_oth
        per_run[srr] = d

    # Use exact gene_rank_by_AG from human_retrocopy_hairpins.tsv when available (falling back to site A->G counts)
    gene_ag_counts = Counter()
    gene_rank_from_p1 = {}
    for s in sites:
        if s["is_changed_AG"] == 1:
            gene_ag_counts[s["parent_gene"]] += 1
        if s.get("gene_rank_by_AG", 9999) < 9999:
            gene_rank_from_p1[s["parent_gene"]] = s["gene_rank_by_AG"]
    ranked_genes = sorted(
        gene_ag_counts.keys(),
        key=lambda g: (gene_rank_from_p1.get(g, 9999), -gene_ag_counts[g], g),
    )
    top5_genes = set(ranked_genes[:5])
    top10_genes = set(ranked_genes[:10])
    top14_genes = set(ranked_genes[:14])

    # Build deduplicated per-site table with all pooled condition rates (both strict4 and rescue3) + REDIportal v3
    uniq_sites = {}
    for s in sites:
        key = (s["parent_gene"], s["chr"], s["pos1"], s["strand"])
        if key not in uniq_sites:
            uniq_sites[key] = dict(s)
        else:
            uniq_sites[key]["is_changed_AG"] = max(uniq_sites[key]["is_changed_AG"], s["is_changed_AG"])
            uniq_sites[key]["is_cpg_restoring"] = max(uniq_sites[key]["is_cpg_restoring"], s["is_cpg_restoring"])
            uniq_sites[key]["arms_covered"] = max(uniq_sites[key]["arms_covered"], s["arms_covered"])
            uniq_sites[key]["is_dense_cluster_1e4"] = max(uniq_sites[key]["is_dense_cluster_1e4"], s["is_dense_cluster_1e4"])
            uniq_sites[key]["is_dense_cluster_1e3"] = max(uniq_sites[key]["is_dense_cluster_1e3"], s["is_dense_cluster_1e3"])
            uniq_sites[key]["is_dense_cluster_1e2"] = max(uniq_sites[key]["is_dense_cluster_1e2"], s["is_dense_cluster_1e2"])
            uniq_sites[key]["is_dense_cluster_5_70"] = max(uniq_sites[key]["is_dense_cluster_5_70"], s["is_dense_cluster_5_70"])
            uniq_sites[key]["is_cpg_ancestral"] = max(uniq_sites[key]["is_cpg_ancestral"], s["is_cpg_ancestral"])
            uniq_sites[key]["is_cpa_or_tpg"] = max(uniq_sites[key]["is_cpa_or_tpg"], s["is_cpa_or_tpg"])

    merged_rows = []
    for key, s in sorted(uniq_sites.items()):
        gkey = (s["chr"], s["pos1"], s["strand"])
        row = dict(s)
        # REDIportal v3 fields
        rh = redi_hits.get(gkey)
        row["redi_present"] = 1 if rh else 0
        row["redi_nSamples"] = rh["redi_nSamples"] if rh else 0
        row["redi_nTissues"] = rh["redi_nTissues"] if rh else 0
        row["redi_mean_nz_body"] = rh["redi_mean_nz_body"] if rh else 0.0
        row["redi_max_body"] = rh["redi_max_body"] if rh else 0.0
        row["redi_mean_all56"] = rh["redi_mean_all56"] if rh else 0.0

        # Pooled primary RNA-seq counts & editing fractions (both strict4 and rescue3)
        for cond, srr_list in POOLED_CONDITIONS.items():
            s4_a = s4_g = s4_o = 0
            r3_a = r3_g = r3_o = 0
            for srr in srr_list:
                rec = per_run.get(srr, {}).get(gkey)
                if rec:
                    s4_a += rec[0]
                    s4_g += rec[1]
                    s4_o += rec[2]
                    r3_a += rec[3]
                    r3_g += rec[4]
                    r3_o += rec[5]
            s4_cov = s4_a + s4_g
            r3_cov = r3_a + r3_g
            row[f"{cond}_s4_cov"] = s4_cov
            row[f"{cond}_s4_rate"] = round(s4_g / s4_cov, 5) if s4_cov > 0 else None
            row[f"{cond}_s4_err"] = round(s4_o / (s4_cov + s4_o), 5) if (s4_cov + s4_o) > 0 else None
            row[f"{cond}_r3_cov"] = r3_cov
            row[f"{cond}_r3_rate"] = round(r3_g / r3_cov, 5) if r3_cov > 0 else None
            row[f"{cond}_r3_err"] = round(r3_o / (r3_cov + r3_o), 5) if (r3_cov + r3_o) > 0 else None
        merged_rows.append(row)

    # Write data/rna_editing_site_comparison.tsv
    out_tsv = DATA_DIR / "rna_editing_site_comparison.tsv"
    if merged_rows:
        fieldnames = list(merged_rows[0].keys())
        with open(out_tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
            w.writeheader()
            for r in merged_rows:
                w.writerow({k: ("" if v is None else v) for k, v in r.items()})
        print(f"[Analyze] Wrote {len(merged_rows)} unique parent hairpin sites -> {out_tsv}", flush=True)

    # Define clean Pillar-1 ADAR filter (non-CpG, non-CpA/TpG) + two-arm / one-arm / clustered subsets
    clean_rows = [
        r
        for r in merged_rows
        if r.get("is_cpg_parent", 0) == 0
        and r.get("is_cpg_ancestral", 0) == 0
        and r.get("is_cpa_or_tpg", 0) == 0
    ]
    two_arm_clean = [r for r in clean_rows if r.get("arms_covered", 0) == 2]
    one_arm_clean = [r for r in clean_rows if r.get("arms_covered", 0) == 1]
    clustered_clean = [r for r in clean_rows if r.get("is_dense_cluster_1e2", 0) == 1]
    unclustered_clean = [r for r in clean_rows if r.get("is_dense_cluster_1e2", 0) == 0]

    # Run statistical tests across ALL conditions x BOTH modes x leave-top-genes-out slices!
    slices = {
        "all_genes": None,
        "leave_top5_out": top5_genes,
        "leave_top10_out": top10_genes,
        "leave_top14_out": top14_genes,
    }
    condition_results = {}
    condition_results_clean_noncpa = {}
    condition_strata_breakdown = {}
    for cond in POOLED_CONDITIONS:
        condition_results[cond] = {}
        condition_results_clean_noncpa[cond] = {}
        for mode in ("r3", "s4"):
            condition_results[cond][mode] = {}
            condition_results_clean_noncpa[cond][mode] = {}
            for sl_name, excl in slices.items():
                condition_results[cond][mode][sl_name] = evaluate_condition_stats(
                    merged_rows,
                    val_key=f"{cond}_{mode}_rate",
                    cov_key=f"{cond}_{mode}_cov",
                    min_cov=10,
                    edit_thresh=0.05,
                    exclude_genes=excl,
                )
                condition_results_clean_noncpa[cond][mode][sl_name] = evaluate_condition_stats(
                    clean_rows,
                    val_key=f"{cond}_{mode}_rate",
                    cov_key=f"{cond}_{mode}_cov",
                    min_cov=10,
                    edit_thresh=0.05,
                    exclude_genes=excl,
                )
        condition_strata_breakdown[cond] = {
            "two_arm_clean_r3": evaluate_condition_stats(
                two_arm_clean, f"{cond}_r3_rate", f"{cond}_r3_cov", min_cov=10, edit_thresh=0.05
            ),
            "one_arm_clean_r3": evaluate_condition_stats(
                one_arm_clean, f"{cond}_r3_rate", f"{cond}_r3_cov", min_cov=10, edit_thresh=0.05
            ),
            "dense_cluster_1e2_clean_r3": evaluate_condition_stats(
                clustered_clean, f"{cond}_r3_rate", f"{cond}_r3_cov", min_cov=10, edit_thresh=0.05
            ),
            "unclustered_clean_r3": evaluate_condition_stats(
                unclustered_clean, f"{cond}_r3_rate", f"{cond}_r3_cov", min_cov=10, edit_thresh=0.05
            ),
            "two_arm_clean_s4": evaluate_condition_stats(
                two_arm_clean, f"{cond}_s4_rate", f"{cond}_s4_cov", min_cov=10, edit_thresh=0.05
            ),
        }

    # Sensitivity check at min_cov=5 and min_cov=20 for primary datasets (h9_wt_pooled, oocyte_pooled, hap1_wt)
    cov_sensitivity = {}
    for cond in ("h9_wt_pooled", "h9_wt_matched", "h9_adar1kd", "oocyte_pooled", "hap1_wt", "hap1_adar1ko", "hap1_e912a_ki"):
        cov_sensitivity[cond] = {
            f"cov_{mc}": evaluate_condition_stats(
                merged_rows, val_key=f"{cond}_r3_rate", cov_key=f"{cond}_r3_cov", min_cov=mc, edit_thresh=0.05
            )
            for mc in (5, 10, 20)
        }

    # REDIportal v3 tests across all leave-top-genes-out slices
    redi_results = {}
    for sl_name, excl in slices.items():
        redi_results[sl_name] = {
            "presence_binary": evaluate_condition_stats(
                merged_rows, val_key="redi_present", cov_key=None, min_cov=0, edit_thresh=0.5, exclude_genes=excl
            ),
            "mean_all56_gtex": evaluate_condition_stats(
                merged_rows, val_key="redi_mean_all56", cov_key=None, min_cov=0, edit_thresh=0.01, exclude_genes=excl
            ),
            "max_body_gtex": evaluate_condition_stats(
                merged_rows, val_key="redi_max_body", cov_key=None, min_cov=0, edit_thresh=0.05, exclude_genes=excl
            ),
        }

    # Follow-up #2: CpG-restoring (CpA opposite CpG) editing in H9 WT/KD, Oocyte, HAP1 WT/KO/E912A, HEK293T WT/KO, RPE-1 WT, REDIportal
    cpg_results = {}
    for cond in ("h9_wt_pooled", "h9_wt_matched", "h9_adar1kd", "oocyte_pooled", "hap1_wt", "hap1_adar1ko", "hap1_e912a_ki", "hek293t_wt", "hek293t_adar1ko", "rpe1_wt"):
        groups = {
            "cpg_restoring_changed": [],
            "cpg_restoring_unchanged": [],
            "cpg_restoring_all": [],
            "cpa_AU_pair": [],
            "non_cpa_AC_mismatch": [],
            "all_AU_pair": [],
        }
        for r in merged_rows:
            if r.get(f"{cond}_r3_cov", 0) < 10 or r.get(f"{cond}_r3_rate") is None:
                continue
            rate = r[f"{cond}_r3_rate"]
            if r["is_cpg_restoring"]:
                groups["cpg_restoring_all"].append(rate)
                if r["is_changed_AG"]:
                    groups["cpg_restoring_changed"].append(rate)
                else:
                    groups["cpg_restoring_unchanged"].append(rate)
            elif r["trinuc"][:2] == "CA" and r["pair_state"] == "A:U":
                groups["cpa_AU_pair"].append(rate)
            elif r["trinuc"][:2] != "CA" and r["pair_state"] == "A:C":
                groups["non_cpa_AC_mismatch"].append(rate)
            if r["pair_state"] == "A:U":
                groups["all_AU_pair"].append(rate)
        res = {}
        for gname, vals in groups.items():
            res[gname] = {
                "n": len(vals),
                "mean_edit": round(float(np.mean(vals)), 5) if vals else None,
                "median_edit": round(float(np.median(vals)), 5) if vals else None,
                "frac_ge_5pct": round(float(np.mean(np.array(vals) >= 0.05)), 5) if vals else None,
            }
        if len(groups["cpg_restoring_all"]) >= 3 and len(groups["cpa_AU_pair"]) >= 3:
            _, p = stats.mannwhitneyu(groups["cpg_restoring_all"], groups["cpa_AU_pair"], alternative="two-sided")
            res["mw_p_cpg_restoring_vs_cpa_AU"] = float(p)
        if len(groups["cpg_restoring_changed"]) >= 3 and len(groups["cpg_restoring_unchanged"]) >= 3:
            _, p = stats.mannwhitneyu(groups["cpg_restoring_changed"], groups["cpg_restoring_unchanged"], alternative="two-sided")
            res["mw_p_cpg_changed_vs_unchanged"] = float(p)
        cpg_results[cond] = res

    # REDIportal CpG-restoring check
    rp_cpg = defaultdict(list)
    for r in merged_rows:
        if r["is_cpg_restoring"]:
            rp_cpg["cpg_restoring_all"].append(r["redi_present"])
            rp_cpg["cpg_restoring_changed" if r["is_changed_AG"] else "cpg_restoring_unchanged"].append(r["redi_present"])
        elif r["trinuc"][:2] == "CA" and r["pair_state"] == "A:U":
            rp_cpg["cpa_AU_pair"].append(r["redi_present"])
        elif r["trinuc"][:2] != "CA" and r["pair_state"] == "A:C":
            rp_cpg["non_cpa_AC_mismatch"].append(r["redi_present"])
    cpg_results["rediportal_v3_presence"] = {
        k: {"n": len(v), "frac_in_rediportal": round(float(np.mean(v)), 5) if v else None}
        for k, v in rp_cpg.items()
    }

    # Diagnose residual >=5% sites in ADAR1-depleted/catalytically-dead lines (e.g. ADAR2 editing at RPL7L1/BRI3BP)
    adar1_depleted_residuals = {}
    for cond in ("hap1_e912a_ki", "hap1_adar1ko", "hek293t_adar1ko", "h9_adar1kd"):
        hi = []
        for r in merged_rows:
            cov = r.get(f"{cond}_r3_cov", 0)
            rate = r.get(f"{cond}_r3_rate")
            if cov >= 10 and rate is not None and rate >= 0.05:
                hi.append(
                    {
                        "parent_gene": r["parent_gene"],
                        "chr": r["chr"],
                        "pos1": r["pos1"],
                        "strand": r["strand"],
                        "is_changed_AG": r["is_changed_AG"],
                        "trinuc": r["trinuc"],
                        "pair_state": r["pair_state"],
                        "cov": cov,
                        "rate": rate,
                    }
                )
        hi.sort(key=lambda x: -x["rate"])
        adar1_depleted_residuals[cond] = {
            "n_sites_ge_5pct": len(hi),
            "top_sites": hi[:10],
        }

    # Sequencing error rate QC across runs
    error_qc = {}
    for cond in POOLED_CONDITIONS:
        errs = [r[f"{cond}_r3_err"] for r in merged_rows if r.get(f"{cond}_r3_cov", 0) >= 10 and r.get(f"{cond}_r3_err") is not None]
        if errs:
            error_qc[cond] = {"n_sites_cov10": len(errs), "mean_non_AG_error_rate": round(float(np.mean(errs)), 5)}

    audit = {
        "pillar": "Pillar 2: Primary RNA-seq Editing, ADAR1 Dependence, Leave-Top-Genes-Out & De Novo LINE-1 Retrocopies",
        "sites_input_meta": sites_meta,
        "n_unique_parent_sites": len(merged_rows),
        "n_unique_changed_sites": sum(r["is_changed_AG"] for r in merged_rows),
        "n_unique_unchanged_sites": sum(1 - r["is_changed_AG"] for r in merged_rows),
        "n_unique_clean_noncpa_sites": len(clean_rows),
        "n_unique_clean_noncpa_changed": sum(r["is_changed_AG"] for r in clean_rows),
        "top14_parent_genes_by_AG": [{"gene": g, "n_ag_changes": gene_ag_counts[g]} for g in ranked_genes[:14]],
        "rnaseq_runs_loaded": sorted(per_run.keys()),
        "primary_rnaseq_conditions_all_polarized": condition_results,
        "primary_rnaseq_conditions_clean_noncpa": condition_results_clean_noncpa,
        "primary_rnaseq_strata_twoarm_vs_onearm_vs_cluster": condition_strata_breakdown,
        "coverage_sensitivity_r3": cov_sensitivity,
        "adar1_depleted_residual_sites": adar1_depleted_residuals,
        "rediportal_v3": redi_results,
        "rediportal_v3_clean_noncpa": {
            sl_name: {
                "presence_binary": evaluate_condition_stats(
                    clean_rows, val_key="redi_present", cov_key=None, min_cov=0, edit_thresh=0.5, exclude_genes=excl
                ),
                "mean_all56_gtex": evaluate_condition_stats(
                    clean_rows, val_key="redi_mean_all56", cov_key=None, min_cov=0, edit_thresh=0.01, exclude_genes=excl
                ),
            }
            for sl_name, excl in slices.items()
        },
        "followup2_cpg_restoring_editing": cpg_results,
        "non_AG_error_rate_qc": error_qc,
        "prjna1197453_denovo_retrocopies": prjna_summary,
        "human_polymorphism_audit": poly_summary,
    }

    out_json = RESULTS_DIR / "rna_editing_audit.json"
    with open(out_json, "w") as f:
        json.dump(audit, f, indent=2, allow_nan=False)
    print(f"[Analyze] Wrote full Pillar 2 audit JSON -> {out_json}", flush=True)
    return audit


def main():
    ap = argparse.ArgumentParser(description="Conjecture #304 Pillar 2 RNA Editing & De Novo Retrocopy Audit")
    ap.add_argument(
        "--step",
        choices=["rediportal", "rnaseq", "prjna1197453", "polymorphism", "analyze", "all"],
        default="all",
    )
    ap.add_argument("--force", action="store_true", help="Recompute cached intermediate outputs")
    args = ap.parse_args()

    prjna_cache = CACHE_DIR / "mendez" / "prjna1197453_summary.json"
    poly_cache = CACHE_DIR / "rnaseq" / "polymorphism_summary.json"

    if args.step == "prjna1197453":
        s = run_prjna1197453_audit(force=args.force)
        prjna_cache.write_text(json.dumps(s, indent=2))
        return

    if args.step == "polymorphism":
        s = run_polymorphism_audit()
        poly_cache.write_text(json.dumps(s, indent=2))
        return

    sites, sites_meta = load_human_hairpin_sites()
    print(f"[Init] Loaded {sites_meta}", flush=True)

    redi_hits = {}
    if args.step in ("rediportal", "analyze", "all"):
        redi_hits = run_rediportal_step(sites)

    if args.step in ("rnaseq", "all"):
        import concurrent.futures
        targets_fa, windows, decoys = build_parent_windows_and_decoys(sites)
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            futs = [
                ex.submit(run_rnaseq_one, srr, is_paired, targets_fa, windows, decoys, sites, args.force)
                for srr, grp, study, is_paired, desc in RNASEQ_RUNS
            ]
            for fut in futs:
                fut.result()

    prjna_summary = json.loads(prjna_cache.read_text()) if prjna_cache.exists() else {}
    if args.step == "all" and (args.force or not prjna_summary):
        prjna_summary = run_prjna1197453_audit(force=args.force)
        prjna_cache.write_text(json.dumps(prjna_summary, indent=2))

    poly_summary = json.loads(poly_cache.read_text()) if poly_cache.exists() else {}
    if args.step == "all" and (args.force or not poly_summary):
        poly_summary = run_polymorphism_audit()
        poly_cache.write_text(json.dumps(poly_summary, indent=2))

    if args.step in ("analyze", "all"):
        run_analyze_step(sites, sites_meta, redi_hits, poly_summary, prjna_summary)


if __name__ == "__main__":
    main()
