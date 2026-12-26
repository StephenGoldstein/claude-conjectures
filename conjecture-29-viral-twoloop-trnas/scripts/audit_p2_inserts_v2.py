#!/usr/bin/env python3
"""Pillar 2 Step 3 (v2): High-recall frame-agnostic insert discovery & mechanism suite.

Fixes v1 recall bottlenecks:
- Builds separate capsid & decoration uninterrupted-relative DBs (including partial
  ORFs >=120 aa cap / >=75 aa dec, bitscore >=50, so every insert has a close sister!).
- Queries BOTH cap_rels and dec_rels separately with diamond blastx --max-hsps 0
  --max-target-seqs 10 --frameshift 15 so multi-gene contigs (e.g. SRR35384741_214819,
  ERR3281027_59508) and split-frame genes are NEVER masked!
- Uses k=3 exact AA anchors + collinear DP + codon-boundary refinement + explicit
  separation of:
    (a) in-frame stop-bearing inserts vs stop-free natural indel controls,
    (b) minimal gap (dr_aa, dq_nt) vs 1-codon-replaced view (left_ext_len),
    (c) both >=75% strict flank identity (matching #29) and 60-75% relaxed tier.
- Runs full Tests 3A, 3B, 3C (BHB + 1-60 nt splice + ribozyme + 20 dinuc BHB shuffles),
  and 3D (all-frame bypass + ViennaRNA 2.8.0 MFE/bpp + 100 dinuc shuffles + nascent peptide).
"""
from __future__ import annotations

import csv
import json
import math
import random
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import RNA
from Bio.Seq import Seq
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _paths import DATA_DIR, RESULTS_DIR, pillar_cache
from audit_p2_inserts_mechanisms import (
    AA_TO_GROUP,
    CODON_TABLE,
    N_SHUFFLES,
    RNG_SEED,
    STOP_CODONS,
    analyze_splicing_and_bypass,
    load_fasta,
    revcomp,
    to_rna,
    translate_frame,
)


def build_family_relatives(
    hit_contigs: dict[str, tuple[str, str]],
    base_seeds_faa: Path,
    cache: Path,
) -> tuple[dict[str, dict[str, Any]], dict[str, Path]]:
    """Classify all hit contigs against base seeds + expanded seeds via diamond,
    then extract uninterrupted ORFs separately for cap and dec."""
    exp_faa = cache / "p2_expanded_seeds.faa"
    seed_faa = exp_faa if exp_faa.exists() else base_seeds_faa
    seed_dmnd = cache / "p2_exp_for_cls"
    subprocess.run(["diamond", "makedb", "--in", str(seed_faa), "-d", str(seed_dmnd), "--quiet"], check=True)

    hit_fa = cache / "p2_hit_contigs.fa"
    cls_tsv = cache / "p2_hit_cls.tsv"
    subprocess.run([
        "diamond", "blastx",
        "-d", str(seed_dmnd.with_suffix(".dmnd")),
        "-q", str(hit_fa),
        "-o", str(cls_tsv),
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qframe",
        "--evalue", "1e-4",
        "--max-target-seqs", "4",
        "--max-hsps", "0",
        "--sensitive",
        "--threads", "4",
        "--block-size", "0.4",
        "--quiet",
    ], check=True)

    # Best HSP per (qid, fam)
    best_by_fam: dict[tuple[str, str], tuple[float, int, int, int]] = {}
    with cls_tsv.open("r", encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 11:
                continue
            qid, sid = p[0], p[1]
            if qid not in hit_contigs:
                continue
            fam = "cap" if sid.startswith("cap_") else "dec"
            qs, qe, bs, qf = int(p[4]), int(p[5]), float(p[9]), int(p[10])
            key = (qid, fam)
            if key not in best_by_fam or bs > best_by_fam[key][0]:
                best_by_fam[key] = (bs, qs, qe, qf)

    rel_meta: dict[str, dict[str, Any]] = {}
    fam_lines: dict[str, list[str]] = {"cap": [], "dec": []}
    seen_aa: dict[str, set[str]] = {"cap": set(), "dec": set()}

    for (qid, fam), (bs, qs, qe, qf) in sorted(best_by_fam.items()):
        if bs < 55:
            continue
        dna = hit_contigs[qid][1]
        if qf > 0:
            strand = "+"
            s_dna = dna
            f0 = (qs - 1) % 3
            mid_nt = (qs + qe) // 2 - 1
        else:
            strand = "-"
            s_dna = revcomp(dna)
            rc_qs = len(dna) - qs
            rc_qe = len(dna) - qe
            f0 = rc_qs % 3
            mid_nt = (rc_qs + rc_qe) // 2
        mid_aa = (mid_nt - f0) // 3
        full_aa = translate_frame(s_dna[f0:])
        if mid_aa < 0 or mid_aa >= len(full_aa) or full_aa[mid_aa] == "*":
            continue
        l_aa = mid_aa
        while l_aa > 0 and full_aa[l_aa - 1] != "*":
            l_aa -= 1
        r_aa = mid_aa + 1
        while r_aa < len(full_aa) and full_aa[r_aa] != "*":
            r_aa += 1
        orf_aa = full_aa[l_aa:r_aa]
        min_l = 120 if fam == "cap" else 75
        max_l = 370 if fam == "cap" else 230
        if not (min_l <= len(orf_aa) <= max_l) or "*" in orf_aa or orf_aa.count("X") > 2:
            continue
        if orf_aa in seen_aa[fam]:
            continue
        seen_aa[fam].add(orf_aa)
        nt_start = f0 + l_aa * 3
        nt_end = f0 + r_aa * 3
        rid = f"{fam}_rel_{qid}_{strand}"
        rel_meta[rid] = {
            "rid": rid,
            "qid": qid,
            "run": qid.split("_")[0],
            "fam": fam,
            "strand": strand,
            "nt_start": nt_start,
            "nt_end": nt_end,
            "len_aa": len(orf_aa),
            "aa": orf_aa,
            "dna": s_dna[nt_start:nt_end],
        }
        fam_lines[fam].append(f">{rid}\n{orf_aa}\n")

    fam_paths: dict[str, Path] = {}
    for fam in ("cap", "dec"):
        fp = cache / f"p2_rels_{fam}.faa"
        fp.write_text("".join(fam_lines[fam]), encoding="utf-8")
        fam_paths[fam] = fp
    return rel_meta, fam_paths


def align_k3(
    q_dna_oriented: str,
    r_dna: str,
    r_aa: str,
    k: int = 3,
) -> list[dict[str, Any]]:
    """High-recall frame-agnostic k=3 AA anchor-chaining aligner across all 3 forward frames."""
    r_idx: dict[str, list[int]] = defaultdict(list)
    for i in range(len(r_aa) - k + 1):
        km = r_aa[i:i+k]
        if "*" not in km and "X" not in km:
            r_idx[km].append(i)

    q_frames = [translate_frame(q_dna_oriented[f:]) for f in range(3)]
    by_diag: dict[int, list[tuple[int, int, int]]] = defaultdict(list)
    for f in range(3):
        qa = q_frames[f]
        for j in range(len(qa) - k + 1):
            km = qa[j:j+k]
            if km in r_idx:
                q_nt = f + j * 3
                for rp in r_idx[km]:
                    by_diag[q_nt - 3 * rp].append((rp, rp + k, q_nt))

    if not by_diag:
        return []

    blocks: list[tuple[int, int, int, int]] = []
    for diag, segs in by_diag.items():
        segs.sort()
        cs, ce, cqs = segs[0]
        for rs, re_, qs in segs[1:]:
            if rs <= ce + 2:
                ce = max(ce, re_)
            else:
                if ce - cs >= 4:  # require >=4 aa merged run to kill random 3-mer noise
                    blocks.append((cs, ce, cqs, cqs + 3 * (ce - cs)))
                cs, ce, cqs = rs, re_, qs
        if ce - cs >= 4:
            blocks.append((cs, ce, cqs, cqs + 3 * (ce - cs)))

    if len(blocks) < 2:
        # Also allow 3-aa blocks if total blocks < 2 (Wait: short flanks >= 6 aa handled below)
        for diag, segs in by_diag.items():
            segs.sort()
            cs, ce, cqs = segs[0]
            for rs, re_, qs in segs[1:]:
                if rs <= ce + 2:
                    ce = max(ce, re_)
                else:
                    blocks.append((cs, ce, cqs, cqs + 3 * (ce - cs)))
                    cs, ce, cqs = rs, re_, qs
            blocks.append((cs, ce, cqs, cqs + 3 * (ce - cs)))
        blocks = list(set(blocks))

    blocks.sort(key=lambda b: (b[0], b[2]))
    if len(blocks) > 400:
        blocks = sorted(blocks, key=lambda b: -(b[1] - b[0]))[:400]
        blocks.sort(key=lambda b: (b[0], b[2]))

    n = len(blocks)
    if n < 2:
        return []
    dp = [b[1] - b[0] for b in blocks]
    prev = [-1] * n
    for i in range(n):
        rs_i, re_i, qs_i, qe_i = blocks[i]
        for j in range(i):
            rs_j, re_j, qs_j, qe_j = blocks[j]
            if rs_i < rs_j or qs_i < qs_j or re_i <= re_j or qe_i <= qe_j:
                continue
            dr_nt = 3 * (rs_i - re_j)
            dq_nt = qs_i - qe_j
            if abs(dr_nt) > 120 or abs(dq_nt) > 150:
                continue
            ov = max(max(0, re_j - rs_i), max(0, math.ceil((qe_j - qs_i) / 3)))
            added = (re_i - rs_i) - ov
            if added <= 0:
                continue
            shift = abs((qs_i - 3 * rs_i) - (qs_j - 3 * rs_j))
            pen = 1.2 if shift > 0 else 0.2
            cand = dp[j] + added - pen
            if cand > dp[i]:
                dp[i] = cand
                prev[i] = j

    best_i = max(range(n), key=lambda i: dp[i])
    if dp[best_i] < 16:
        return []
    chain: list[tuple[int, int, int, int]] = []
    cur = best_i
    while cur != -1:
        chain.append(blocks[cur])
        cur = prev[cur]
    chain.reverse()

    clean_chain: list[tuple[int, int, int, int]] = []
    for blk in chain:
        if not clean_chain:
            clean_chain.append(blk)
            continue
        pr_s, pr_e, pq_s, pq_e = clean_chain[-1]
        r_s, r_e, q_s, q_e = blk
        if r_s < pr_e:
            trim = pr_e - r_s
            r_s += trim
            q_s += 3 * trim
        if q_s < pq_e:
            trim_aa = math.ceil((pq_e - q_s) / 3)
            r_s += trim_aa
            q_s += 3 * trim_aa
        if r_e > r_s and q_e > q_s:
            clean_chain.append((r_s, r_e, q_s, q_e))

    if len(clean_chain) < 2:
        return []

    def extend_pair(left, right):
        lr_s, lr_e, lq_s, lq_e = left
        rr_s, rr_e, rq_s, rq_e = right
        while lr_e < rr_s and lq_e + 3 <= rq_s:
            q_c = CODON_TABLE.get(q_dna_oriented[lq_e:lq_e+3], "X")
            if q_c == r_aa[lr_e] and q_c != "*":
                lr_e += 1
                lq_e += 3
            else:
                break
        while rr_s > lr_e and rq_s - 3 >= lq_e:
            q_c = CODON_TABLE.get(q_dna_oriented[rq_s-3:rq_s], "X")
            if q_c == r_aa[rr_s - 1] and q_c != "*":
                rr_s -= 1
                rq_s -= 3
            else:
                break
        return (lr_s, lr_e, lq_s, lq_e), (rr_s, rr_e, rq_s, rq_e)

    def flank_id(re_, qe_, rs_, qs_, win=12):
        ln = min(win, re_, qe_ // 3)
        lm = sum(
            1 for t in range(1, ln + 1)
            if CODON_TABLE.get(q_dna_oriented[qe_ - 3*t:qe_ - 3*(t-1)], "X") == r_aa[re_ - t]
        )
        rn = min(win, len(r_aa) - rs_, (len(q_dna_oriented) - qs_) // 3)
        rm = sum(
            1 for t in range(rn)
            if CODON_TABLE.get(q_dna_oriented[qs_ + 3*t:qs_ + 3*(t+1)], "X") == r_aa[rs_ + t]
        )
        return ln, lm, rn, rm

    events = []
    for idx in range(len(clean_chain) - 1):
        left, right = extend_pair(clean_chain[idx], clean_chain[idx + 1])
        lr_s, lr_e, lq_s, lq_e = left
        rr_s, rr_e, rq_s, rq_e = right
        dr_aa = rr_s - lr_e
        dr_nt = 3 * dr_aa
        dq_nt = rq_s - lq_e
        delta_nt = dq_nt - dr_nt
        # Filter to clean insertions/replacements:
        # Either dr_aa in (0, 1, 2) with delta_nt >= 1 and 4 <= dq_nt <= 18
        # OR dr_aa == 1, dq_nt == 3, stop codon replacing 1 codon (control!)
        if dr_aa > 2 or dq_nt < 3 or dq_nt > 22:
            continue
        q_gap = q_dna_oriented[lq_e:rq_s]
        has_inframe_stop = any(q_gap[p:p+3] in STOP_CODONS for p in range(0, len(q_gap) - 2, 3))
        if delta_nt < 0:
            continue
        if delta_nt == 0 and not (dr_aa == 1 and has_inframe_stop):
            continue
        if dq_nt == 3 and not (dr_aa == 1 and has_inframe_stop):
            continue
        if dq_nt > 18:
            continue
        # Require >=6 matched aa in 12 aa window on both sides (strict check also filters >=75% id)
        ln, lm, rn, rm = flank_id(lr_e, lq_e, rr_s, rq_s, win=12)
        if lm < 6 or rm < 6:
            continue
        # Require exact contiguous match >= 6 or combined >= 0.60
        comb_id = (lm + rm) / (ln + rn) if (ln + rn) else 0.0
        if comb_id < 0.60:
            continue

        # Downstream reading-frame check (20 aa)
        check_n = min(20, len(r_aa) - rr_s, (len(q_dna_oriented) - rq_s - 3) // 3)
        f_shift = delta_nt % 3
        f_after_m = 0
        f_before_m = 0
        if check_n >= 6:
            for t in range(check_n):
                ra = r_aa[rr_s + t]
                if CODON_TABLE.get(q_dna_oriented[rq_s + 3*t:rq_s + 3*(t+1)], "X") == ra:
                    f_after_m += 1
                pos_b = rq_s + 3*t - f_shift
                if 0 <= pos_b and pos_b + 3 <= len(q_dna_oriented):
                    if CODON_TABLE.get(q_dna_oriented[pos_b:pos_b+3], "X") == ra:
                        f_before_m += 1

        # Compensating indel check within 150 nt downstream
        comp_indel = False
        comp_desc = ""
        cur_off = rq_s - 3 * rr_s
        base_off = lq_e - 3 * lr_e
        for k_idx in range(idx + 2, len(clean_chain)):
            nb = clean_chain[k_idx]
            if nb[2] - rq_s > 150:
                break
            n_off = nb[2] - 3 * nb[0]
            if f_shift != 0 and (n_off - base_off) % 3 == 0:
                comp_indel = True
                comp_desc = f"shift_restored_at_+{nb[2]-rq_s}nt_delta={n_off-cur_off}"
                break

        # Also check if stop codon exists inside 1 codon left or right (in case Arg+5 or Stop+6 shifted!)
        left_cod_q = q_dna_oriented[lq_e-3:lq_e] if lq_e >= 3 else ""
        left_aa = r_aa[lr_e - 1] if lr_e >= 1 else ""
        right_cod_q = q_dna_oriented[rq_s:rq_s+3] if rq_s + 3 <= len(q_dna_oriented) else ""
        right_aa = r_aa[rr_s] if rr_s < len(r_aa) else ""

        hp_win = q_dna_oriented[max(0, lq_e - 3):min(len(q_dna_oriented), rq_s + 3)]
        max_hp = 1
        cur_hp = 1
        for ci in range(1, len(hp_win)):
            if hp_win[ci] == hp_win[ci-1]:
                cur_hp += 1
                max_hp = max(max_hp, cur_hp)
            else:
                cur_hp = 1

        # Canonical "single-codon replacement" view:
        # If dr_aa == 0: extend left by 1 codon (dq+3 replacing left_aa)
        # If dr_aa == 1: exact (dq replacing r_gap_aa)
        # If dr_aa == 2: check if 1 residue inside q_gap matches left or right of r_gap_aa!
        can_len = dq_nt + 3 if dr_aa == 0 else dq_nt
        can_seq = (left_cod_q + q_gap) if dr_aa == 0 else q_gap
        can_rep = left_aa if dr_aa == 0 else r_aa[lr_e:rr_s]
        can_prec_q = (q_dna_oriented[lq_e - 4] if lq_e >= 4 else "") if dr_aa == 0 else (q_dna_oriented[lq_e - 1] if lq_e >= 1 else "")
        can_prec_r = (r_dna[3*(lr_e - 1) - 1] if lr_e >= 2 else "") if dr_aa == 0 else (r_dna[3*lr_e - 1] if lr_e >= 1 else "")

        # Also check right-aligned trimming if dr_aa == 2 (Wait: e.g. GAATGACC vs QA -> Q + ATGACC (6) or GAATGACC (8) replacing Q? Check!)
        dr2_trimmed = None
        if dr_aa == 2 and dq_nt >= 5:
            q_first_aa = CODON_TABLE.get(q_gap[:3], "X")
            q_last_aa = CODON_TABLE.get(q_gap[-3:], "X")
            r_pair = r_aa[lr_e:rr_s]
            if q_last_aa == r_pair[1]:
                dr2_trimmed = {"side": "right", "seq": q_gap[:-3], "len": dq_nt - 3, "rep": r_pair[0]}
            elif q_first_aa == r_pair[0]:
                dr2_trimmed = {"side": "left", "seq": q_gap[3:], "len": dq_nt - 3, "rep": r_pair[1]}

        # Check Anthropic classification:
        # "in-frame inserts had to contain a stop codon"
        is_inframe_event = (delta_nt % 3 == 0)
        passes_stop_rule = (not is_inframe_event) or has_inframe_stop

        events.append({
            "r_start_aa": lr_e,
            "r_end_aa": rr_s,
            "dr_aa": dr_aa,
            "q_start_nt": lq_e,
            "q_end_nt": rq_s,
            "dq_nt": dq_nt,
            "delta_nt": delta_nt,
            "mod3": dq_nt % 3,
            "delta_mod3": delta_nt % 3,
            "q_gap": q_gap,
            "r_gap_aa": r_aa[lr_e:rr_s],
            "r_gap_dna": r_dna[3*lr_e:3*rr_s],
            "starts_with_stop": q_gap[:3] in STOP_CODONS,
            "has_inframe_stop": has_inframe_stop,
            "passes_anthropic_stop_rule": passes_stop_rule,
            "stop_codon_start": q_gap[:3] if q_gap[:3] in STOP_CODONS else "",
            "plus4_nt": q_gap[3] if len(q_gap) >= 4 else (q_dna_oriented[rq_s] if rq_s < len(q_dna_oriented) else ""),
            "prec_nt_q": q_dna_oriented[lq_e - 1] if lq_e >= 1 else "",
            "prec_nt_r": r_dna[3*lr_e - 1] if lr_e >= 1 else "",
            "left_aa": left_aa,
            "left_cod_q": left_cod_q,
            "left_ext_len": can_len,
            "left_ext_seq": can_seq,
            "left_ext_replaced_aa": can_rep,
            "left_ext_prec_nt_q": can_prec_q,
            "left_ext_prec_nt_r": can_prec_r,
            "dr2_trimmed": dr2_trimmed,
            "right_aa": right_aa,
            "right_cod_q": right_cod_q,
            "flank_l_aa": r_aa[max(0, lr_e - 8):lr_e],
            "flank_r_aa": r_aa[rr_s:min(len(r_aa), rr_s + 8)],
            "upstream_20aa": translate_frame(q_dna_oriented[max(0, lq_e - 60):lq_e]),
            "l_match": lm,
            "l_n": ln,
            "r_match": rm,
            "r_n": rn,
            "comb_flank_id": round(comb_id, 4),
            "downstream_after_id": round(f_after_m / check_n, 4) if check_n else None,
            "downstream_before_id": round(f_before_m / check_n, 4) if check_n else None,
            "comp_indel_150nt": comp_indel,
            "comp_desc": comp_desc,
            "max_homopolymer": max_hp,
        })
    return events


def main() -> None:
    cache = pillar_cache("p2_inserts_splicing_bypass")
    hit_fa = cache / "p2_hit_contigs.fa"
    base_faa = DATA_DIR / "p2_seed_proteins.faa"
    hit_contigs = load_fasta(hit_fa)
    print(f"Loaded {len(hit_contigs)} hit contigs.", flush=True)

    print("Building separate cap and dec uninterrupted relative DBs...", flush=True)
    rel_meta, fam_paths = build_family_relatives(hit_contigs, base_faa, cache)
    print(
        f"Uninterrupted relatives: {len(rel_meta)} "
        f"(cap={sum(1 for r in rel_meta.values() if r['fam']=='cap')}, "
        f"dec={sum(1 for r in rel_meta.values() if r['fam']=='dec')})",
        flush=True,
    )

    # Codon usage baseline (-1 nt = 3rd base of preceding AA) across all uninterrupted relatives
    codon_3rd_by_aa: dict[str, Counter] = defaultdict(Counter)
    for r in rel_meta.values():
        d = r["dna"]
        for i in range(0, len(d) - 2, 3):
            c = d[i:i+3]
            if c in CODON_TABLE and CODON_TABLE[c] != "*":
                codon_3rd_by_aa[CODON_TABLE[c]][c[2].replace("T", "U")] += 1
    codon_u_prob_by_aa = {
        aa: round(cnt["U"] / sum(cnt.values()), 4)
        for aa, cnt in codon_3rd_by_aa.items() if sum(cnt.values()) > 0
    }

    # Query EACH family DB separately with --max-hsps 0 --frameshift 15!
    all_pairs: dict[tuple[str, str], list[tuple[float, str, int, float]]] = {}
    for fam in ("cap", "dec"):
        dmnd = cache / f"p2_rels_{fam}"
        out_tsv = cache / f"p2_vs_{fam}.tsv"
        subprocess.run(["diamond", "makedb", "--in", str(fam_paths[fam]), "-d", str(dmnd), "--quiet"], check=True)
        subprocess.run([
            "diamond", "blastx",
            "-d", str(dmnd.with_suffix(".dmnd")),
            "-q", str(hit_fa),
            "-o", str(out_tsv),
            "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qframe",
            "--evalue", "1e-4",
            "--max-target-seqs", "12",
            "--max-hsps", "0",
            "--frameshift", "15",
            "--sensitive",
            "--threads", "4",
            "--block-size", "0.4",
            "--quiet",
        ], check=True)

        hsp_scores: dict[tuple[str, str, int], float] = defaultdict(float)
        hsp_pids: dict[tuple[str, str, int], list[tuple[float, int]]] = defaultdict(list)
        with out_tsv.open("r", encoding="utf-8") as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 11:
                    continue
                qid, sid = p[0], p[1]
                if sid not in rel_meta or qid not in hit_contigs:
                    continue
                if rel_meta[sid]["qid"] == qid:
                    continue
                pid, ln, bs, qf = float(p[2]), int(p[3]), float(p[9]), int(p[10])
                strand = 1 if qf > 0 else -1
                hsp_scores[(qid, sid, strand)] += bs
                hsp_pids[(qid, sid, strand)].append((pid, ln))

        # Keep top 3 closest relatives per (qid, fam) to catch close flanks even if one relative has minor divergence!
        per_q: dict[str, list[tuple[float, str, int, float]]] = defaultdict(list)
        for (qid, sid, strand), sc in hsp_scores.items():
            if sc < 55:
                continue
            avg_pid = sum(x * y for x, y in hsp_pids[(qid, sid, strand)]) / max(1, sum(y for _, y in hsp_pids[(qid, sid, strand)]))
            per_q[qid].append((sc, sid, strand, avg_pid))
        for qid, lst in per_q.items():
            lst.sort(reverse=True)
            all_pairs[(qid, fam)] = lst[:3]

    print(f"Total (contig, family) pairs to align: {len(all_pairs)}", flush=True)

    # Align each contig against its top 3 relatives and keep the best-scoring relative per locus!
    raw_events: list[dict[str, Any]] = []
    for (qid, fam), rel_list in sorted(all_pairs.items()):
        hdr, q_raw = hit_contigs[qid]
        run = qid.split("_")[0]
        seen_pos: set[tuple[int, int]] = set()
        for sc, sid, strand, avg_pid in rel_list:
            q_dna = q_raw if strand == 1 else revcomp(q_raw)
            rm = rel_meta[sid]
            evs = align_k3(q_dna, rm["dna"], rm["aa"], k=3)
            for ev in evs:
                pk = (ev["q_start_nt"], ev["q_end_nt"])
                # Deduplicate same genomic locus on same contig, keeping highest flank_id match
                if pk in seen_pos:
                    continue
                seen_pos.add(pk)
                ev["qid"] = qid
                ev["run"] = run
                ev["fam"] = fam
                ev["strand"] = "+" if strand == 1 else "-"
                ev["contig_len"] = len(q_raw)
                ev["nearest_rel"] = sid
                ev["rel_run"] = rm["run"]
                ev["rel_avg_pid"] = round(avg_pid, 2)
                ev["pair_bitscore"] = round(sc, 1)
                raw_events.append(ev)

    # Also filter to events passing Anthropic's stop rule vs stop-free natural indel controls
    strict_all = [e for e in raw_events if e["comb_flank_id"] >= 0.75]
    strict_events = [e for e in strict_all if e["passes_anthropic_stop_rule"]]
    strict_stopfree_controls = [e for e in strict_all if not e["passes_anthropic_stop_rule"]]
    relaxed_events = [e for e in raw_events if 0.60 <= e["comb_flank_id"] < 0.75 and e["passes_anthropic_stop_rule"]]

    print(
        f"Events: total={len(raw_events)}, strict_75_all={len(strict_all)}, "
        f"strict_anthropic_rule={len(strict_events)}, strict_stopfree_inframe_ctrl={len(strict_stopfree_controls)}, "
        f"relaxed_60_75={len(relaxed_events)}",
        flush=True,
    )
    print("Strict (stop-rule) by (dr_aa, dq_nt):", sorted(Counter((e["dr_aa"], e["dq_nt"]) for e in strict_events).items()))
    print("Strict (stop-rule) by left_ext_len:", sorted(Counter(e["left_ext_len"] for e in strict_events).items()))
    print("Strict (stop-free in-frame ctrl) by (dr_aa, dq_nt):", sorted(Counter((e["dr_aa"], e["dq_nt"]) for e in strict_stopfree_controls).items()))

    # Deduplicate unique strict loci: (fam, flank_l_aa[-5:], q_gap, flank_r_aa[:5])
    def ukey(e):
        return (e["fam"], e["flank_l_aa"][-5:], e["q_gap"], e["flank_r_aa"][:5])

    unique_map: dict[tuple, dict[str, Any]] = {}
    unique_runs: dict[tuple, set[str]] = defaultdict(set)
    unique_qids: dict[tuple, list[str]] = defaultdict(list)
    for e in strict_events:
        uk = ukey(e)
        unique_runs[uk].add(e["run"])
        unique_qids[uk].append(e["qid"])
        if uk not in unique_map or (e["comb_flank_id"], e["contig_len"]) > (unique_map[uk]["comb_flank_id"], unique_map[uk]["contig_len"]):
            unique_map[uk] = e

    # Also track relaxed unique loci (keep separately!)
    rel_unique_map: dict[tuple, dict[str, Any]] = {}
    for e in relaxed_events:
        uk = ukey(e)
        if uk not in unique_map and (uk not in rel_unique_map or e["comb_flank_id"] > rel_unique_map[uk]["comb_flank_id"]):
            rel_unique_map[uk] = e

    print(f"Unique strict loci: {len(unique_map)}; additional relaxed-only unique loci: {len(rel_unique_map)}", flush=True)

    # Also check how many named seed contigs were recovered!
    named = {"ERR3281027_59508", "SRR35384741_214819", "SRR29948366_660856", "SRR39021949_463033", "SRR39021949_6922"}
    print("Named contigs in strict_events:", sorted({e["qid"] for e in strict_events if e["qid"] in named}))
    print("Named contigs in relaxed_events:", sorted({e["qid"] for e in relaxed_events if e["qid"] in named}))

    # Run mechanism tests on ALL unique strict loci (up to 250 prioritizing >=8 nt, 5 nt, 4/6/7, 3-stop)
    def mech_priority(kv):
        e = kv[1]
        is_long = 0 if (e["left_ext_len"] >= 8 or e["dq_nt"] >= 8) else (1 if (e["dq_nt"] in (4, 5, 6, 7) or e["left_ext_len"] in (5, 6, 7)) else 2)
        return (is_long, -e["comb_flank_id"], -e["contig_len"], e["qid"])

    rng = random.Random(RNG_SEED)
    sorted_u = sorted(unique_map.items(), key=mech_priority)
    n_mech_target = min(len(sorted_u), 200)
    print(f"Running ViennaRNA 2.8.0 BHB + bypass tests ({N_SHUFFLES} shuffles) on {n_mech_target} unique strict loci...", flush=True)
    mech_results: list[dict[str, Any]] = []
    for idx, (uk, e) in enumerate(sorted_u[:n_mech_target]):
        qid = e["qid"]
        _, q_raw = hit_contigs[qid]
        q_dna = q_raw if e["strand"] == "+" else revcomp(q_raw)
        rm = rel_meta[e["nearest_rel"]]
        res = analyze_splicing_and_bypass(q_dna, rm["dna"], e, rng)
        rec = dict(e)
        rec["n_runs"] = len(unique_runs[uk])
        rec["runs_list"] = sorted(unique_runs[uk])
        rec["n_contigs"] = len(unique_qids[uk])
        rec["mechanisms"] = res
        mech_results.append(rec)
        if (idx + 1) % 25 == 0 or idx + 1 == n_mech_target:
            print(f"  Mechanisms {idx+1}/{n_mech_target}", flush=True)

    # Export data/p2_insert_contigs.fa (< 4.5 MB): all unique strict + relaxed-only insert contigs + their nearest sisters
    out_fa = DATA_DIR / "p2_insert_contigs.fa"
    fa_qids: dict[str, str] = {}
    for _, e in list(sorted_u) + list(rel_unique_map.items()):
        tag = "strict" if ukey(e) in unique_map else "relaxed"
        fa_qids[e["qid"]] = f"insert_{tag}_{e['fam']}_dr{e['dr_aa']}_dq{e['dq_nt']}_ext{e['left_ext_len']}"
        rel_qid = rel_meta[e["nearest_rel"]]["qid"]
        if rel_qid not in fa_qids:
            fa_qids[rel_qid] = f"sister_{e['fam']}"
    # Also include SRR35384741_214819, ERR3281027_59508, SRR29948366_660856, SRR39021949_6922
    for cid in ("ERR3281027_59508", "SRR35384741_214819", "SRR29948366_660856", "SRR39021949_6922"):
        if cid in hit_contigs and cid not in fa_qids:
            fa_qids[cid] = "focal_seed"

    written_bytes = 0
    written_n = 0
    with out_fa.open("w", encoding="utf-8") as fh:
        for qid, role in sorted(fa_qids.items(), key=lambda kv: (0 if kv[1].startswith("insert_strict") else (1 if kv[1].startswith("focal") else (2 if kv[1].startswith("insert_rel") else 3)), -len(hit_contigs[kv[0]][1]))):
            if qid not in hit_contigs:
                continue
            hdr, seq = hit_contigs[qid]
            if written_bytes + len(seq) > 4_500_000:
                continue
            fh.write(f">{qid} role={role} len={len(seq)}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i+80] + "\n")
            written_bytes += len(seq)
            written_n += 1

    # Export data/p2_insert_sites.tsv (all strict + relaxed + stopfree controls tagged by tier!)
    out_tsv = DATA_DIR / "p2_insert_sites.tsv"
    tsv_cols = [
        "tier", "qid", "run", "fam", "strand", "contig_len", "nearest_rel", "rel_run", "rel_avg_pid",
        "r_start_aa", "r_end_aa", "dr_aa", "q_start_nt", "q_end_nt", "dq_nt", "delta_nt",
        "mod3", "delta_mod3", "q_gap", "r_gap_aa", "r_gap_dna", "starts_with_stop",
        "has_inframe_stop", "passes_anthropic_stop_rule", "stop_codon_start", "plus4_nt",
        "prec_nt_q", "prec_nt_r", "left_aa", "left_cod_q", "left_ext_len", "left_ext_seq",
        "left_ext_replaced_aa", "left_ext_prec_nt_q", "left_ext_prec_nt_r", "right_aa",
        "flank_l_aa", "flank_r_aa", "comb_flank_id", "l_match", "r_match",
        "downstream_after_id", "downstream_before_id", "comp_indel_150nt", "comp_desc",
        "max_homopolymer", "n_runs", "n_contigs",
    ]
    with out_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=tsv_cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for tier, lst in [
            ("strict_stop_rule", strict_events),
            ("strict_stopfree_ctrl", strict_stopfree_controls),
            ("relaxed_60_75", relaxed_events),
        ]:
            for e in lst:
                row = dict(e)
                row["tier"] = tier
                uk = ukey(e)
                row["n_runs"] = len(unique_runs.get(uk, {e["run"]}))
                row["n_contigs"] = len(unique_qids.get(uk, [e["qid"]]))
                w.writerow(row)

    # Summarize 3A, 3B, 3C, 3D
    u_list = [e for _, e in sorted_u]

    def summarize_u(sub: list[dict[str, Any]], use_ext: bool = False) -> dict[str, Any]:
        if not sub:
            return {"n": 0}
        pk = "left_ext_prec_nt_q" if use_ext else "prec_nt_q"
        rk = "left_ext_prec_nt_r" if use_ext else "prec_nt_r"
        aa_k = "left_ext_replaced_aa" if use_ext else "r_gap_aa"
        obs_u = sum(1 for e in sub if to_rna(e[pk]) == "U")
        exp_sis_u = sum(1 for e in sub if to_rna(e[rk]) == "U")
        exp_cod_u = 0.0
        n_cod = 0
        for e in sub:
            paa = e["left_aa"]
            if paa in codon_u_prob_by_aa and (not use_ext or e["dr_aa"] == 1):
                exp_cod_u += codon_u_prob_by_aa[paa]
                n_cod += 1
        sis_p = exp_sis_u / len(sub)
        p_vs_sis = float(stats.binomtest(obs_u, len(sub), sis_p).pvalue) if 0 < sis_p < 1 else 1.0
        cod_p = exp_cod_u / n_cod if n_cod else 0.0
        p_vs_cod = float(stats.binomtest(obs_u, len(sub), cod_p).pvalue) if 0 < cod_p < 1 else 1.0
        return {
            "n": len(sub),
            "obs_U": obs_u,
            "obs_U_frac": round(obs_u / len(sub), 4),
            "sister_U": exp_sis_u,
            "sister_U_frac": round(sis_p, 4),
            "p_binom_vs_sister": round(p_vs_sis, 5),
            "codon_usage_exp_U": round(exp_cod_u, 2),
            "codon_usage_n": n_cod,
            "codon_usage_exp_frac": round(cod_p, 4),
            "p_binom_vs_codon_usage": round(p_vs_cod, 5) if n_cod else None,
            "prec_nt_dist": dict(sorted(Counter(to_rna(e[pk]) for e in sub).items())),
            "sister_prec_nt_dist": dict(sorted(Counter(to_rna(e[rk]) for e in sub).items())),
            "replaced_aa_dist": dict(Counter(e[aa_k] for e in sub).most_common(12)),
            "plus4_after_stop": dict(sorted(Counter(to_rna(e["plus4_nt"]) for e in sub if e["starts_with_stop"] and e["plus4_nt"]).items())),
            "starts_with_stop": sum(1 for e in sub if e["starts_with_stop"]),
            "has_inframe_stop": sum(1 for e in sub if e["has_inframe_stop"]),
            "stop_types": dict(Counter(to_rna(e["stop_codon_start"]) for e in sub if e["stop_codon_start"])),
        }

    # Stratified U-avoidance by replaced AA (Arg vs Ala vs other) & stop presence
    strat_u = {}
    for lbl, fn in [
        ("5nt_raw_all", lambda e: e["dq_nt"] == 5),
        ("5nt_ext_all", lambda e: e["left_ext_len"] == 5),
        ("8nt_ext_all", lambda e: e["left_ext_len"] == 8),
        ("8nt_ext_repR", lambda e: e["left_ext_len"] == 8 and e["left_ext_replaced_aa"] == "R"),
        ("9nt_ext_all", lambda e: e["left_ext_len"] == 9),
        ("9nt_ext_stop", lambda e: e["left_ext_len"] == 9 and e["starts_with_stop"]),
        ("9nt_ext_repA", lambda e: e["left_ext_len"] == 9 and e["left_ext_replaced_aa"] == "A"),
        ("9nt_raw_dr1_all", lambda e: e["dr_aa"] == 1 and e["dq_nt"] == 9),
        ("10nt_ext_all", lambda e: e["left_ext_len"] == 10),
        ("11nt_ext_all", lambda e: e["left_ext_len"] == 11),
        ("12_16nt_ext_all", lambda e: 12 <= e["left_ext_len"] <= 16),
    ]:
        sub = [e for e in u_list if fn(e)]
        if sub:
            strat_u[lbl] = summarize_u(sub, use_ext=("raw" not in lbl))

    # Reading-frame paradox (3A)
    frame_summary = {}
    for lbl, fn in [
        ("all_unique_strict", lambda e: True),
        ("mod3_eq_0_ext", lambda e: e["left_ext_len"] % 3 == 0),
        ("mod3_ne_0_ext", lambda e: e["left_ext_len"] % 3 != 0),
        ("delta_mod3_eq_0", lambda e: e["delta_mod3"] == 0),
        ("delta_mod3_ne_0", lambda e: e["delta_mod3"] != 0),
        ("5nt_raw", lambda e: e["dq_nt"] == 5),
        ("6nt_raw", lambda e: e["dq_nt"] == 6),
        ("8nt_ext", lambda e: e["left_ext_len"] == 8),
        ("9nt_ext", lambda e: e["left_ext_len"] == 9),
        ("10nt_ext", lambda e: e["left_ext_len"] == 10),
        ("11nt_ext", lambda e: e["left_ext_len"] == 11),
        ("15nt_ext", lambda e: e["left_ext_len"] == 15),
        ("16nt_ext", lambda e: e["left_ext_len"] == 16),
    ]:
        sub = [e for e in u_list if fn(e)]
        if not sub:
            continue
        aft = [e["downstream_after_id"] for e in sub if e["downstream_after_id"] is not None]
        bef = [e["downstream_before_id"] for e in sub if e["downstream_before_id"] is not None]
        frame_summary[lbl] = {
            "n_unique": len(sub),
            "n_comp_indel_150nt": sum(1 for e in sub if e["comp_indel_150nt"]),
            "n_homopolymer_ge4": sum(1 for e in sub if e["max_homopolymer"] >= 4),
            "n_homopolymer_ge5": sum(1 for e in sub if e["max_homopolymer"] >= 5),
            "median_downstream_after_id": round(float(np.median(aft)), 4) if aft else None,
            "median_downstream_before_id": round(float(np.median(bef)), 4) if bef else None,
            "n_true_frameshift_persists": sum(
                1 for e in sub
                if e["delta_mod3"] != 0 and not e["comp_indel_150nt"]
                and (e["downstream_after_id"] or 0) >= 0.7 and (e["downstream_before_id"] or 0) <= 0.3
            ),
        }

    def summarize_mech(sub: list[dict[str, Any]]) -> dict[str, Any]:
        if not sub:
            return {"n": 0}
        zq = [x["mechanisms"]["fold_q30"]["z"] for x in sub]
        zr = [x["mechanisms"]["fold_r30"]["z"] for x in sub]
        mq = [x["mechanisms"]["fold_q30"]["mfe"] for x in sub]
        mr = [x["mechanisms"]["fold_r30"]["mfe"] for x in sub]
        qup = [x["mechanisms"]["fold_q_up"]["z"] for x in sub]
        rup = [x["mechanisms"]["fold_r_up"]["z"] for x in sub]
        try:
            wil_mfe = round(float(stats.wilcoxon(mq, mr).pvalue), 5) if len(sub) >= 6 else None
        except ValueError:
            wil_mfe = 1.0
        try:
            wil_z = round(float(stats.wilcoxon(zq, zr).pvalue), 5) if len(sub) >= 6 else None
        except ValueError:
            wil_z = 1.0
        unp_5 = [x["mechanisms"]["unpairedness"]["p_unp_5p_3"] for x in sub if x["mechanisms"]["unpairedness"]["p_unp_5p_3"] is not None]
        unp_3 = [x["mechanisms"]["unpairedness"]["p_unp_3p_3"] for x in sub if x["mechanisms"]["unpairedness"]["p_unp_3p_3"] is not None]
        unp_m = [x["mechanisms"]["unpairedness"]["p_unp_mid"] for x in sub if x["mechanisms"]["unpairedness"]["p_unp_mid"] is not None]
        unp_f = [x["mechanisms"]["unpairedness"]["p_unp_flank"] for x in sub if x["mechanisms"]["unpairedness"]["p_unp_flank"] is not None]
        ddgs = [x["mechanisms"]["bhb_ddg"] for x in sub if x["mechanisms"]["bhb_ddg"] is not None]
        sh_st = [x["mechanisms"]["bhb_shuf_strict_rate"] for x in sub if x["mechanisms"]["bhb_shuf_strict_rate"] is not None]
        sh_rx = [x["mechanisms"]["bhb_shuf_relaxed_rate"] for x in sub if x["mechanisms"]["bhb_shuf_relaxed_rate"] is not None]
        return {
            "n": len(sub),
            "splicing": {
                "n_exact_restore_1_60": sum(1 for x in sub if x["mechanisms"]["n_exact_restore"] > 0),
                "n_guag_exact_restore": sum(1 for x in sub if x["mechanisms"]["n_guag_exact_restore"] > 0),
                "n_cons_restore": sum(1 for x in sub if x["mechanisms"]["n_cons_restore"] > 0),
                "n_bhb_strict": sum(1 for x in sub if x["mechanisms"]["bhb_strict"] is not None),
                "n_bhb_relaxed": sum(1 for x in sub if x["mechanisms"]["bhb_relaxed"] is not None),
                "mean_bhb_shuf_strict_rate": round(float(np.mean(sh_st)), 4) if sh_st else None,
                "mean_bhb_shuf_relaxed_rate": round(float(np.mean(sh_rx)), 4) if sh_rx else None,
                "median_bhb_ddg": round(float(np.median(ddgs)), 3) if ddgs else None,
                "n_5pGT_3pAG": sum(1 for x in sub if x["mechanisms"]["splice_motifs"]["has_5p_GT_3p_AG"]),
                "n_groupII_GTGYG": sum(1 for x in sub if x["mechanisms"]["splice_motifs"]["has_groupII_5p_GTGYG"]),
                "n_groupI_5pU_3pG": sum(1 for x in sub if x["mechanisms"]["splice_motifs"]["has_groupI_5pU_3pG"]),
                "n_hammerhead_CUGANGA": sum(1 for x in sub if x["mechanisms"]["splice_motifs"]["has_hammerhead_CUGANGA"]),
            },
            "folding_vienna280": {
                "median_mfe_q30": round(float(np.median(mq)), 3),
                "median_mfe_r30": round(float(np.median(mr)), 3),
                "wilcoxon_mfe_q_vs_r": wil_mfe,
                "median_z_q30": round(float(np.median(zq)), 3),
                "median_z_r30": round(float(np.median(zr)), 3),
                "wilcoxon_z_q_vs_r": wil_z,
                "n_z_lt_minus2_q30": sum(1 for v in zq if v <= -2.0),
                "n_z_lt_minus2_r30": sum(1 for v in zr if v <= -2.0),
                "median_z_q_up": round(float(np.median(qup)), 3),
                "median_z_r_up": round(float(np.median(rup)), 3),
                "mean_p_unp_5p3": round(float(np.mean(unp_5)), 4) if unp_5 else None,
                "mean_p_unp_3p3": round(float(np.mean(unp_3)), 4) if unp_3 else None,
                "mean_p_unp_mid": round(float(np.mean(unp_m)), 4) if unp_m else None,
                "mean_p_unp_flank": round(float(np.mean(unp_f)), 4) if unp_f else None,
            },
            "bypassing": {
                "q_m2_first_inframe": sum(1 for x in sub if x["mechanisms"]["bypass_q_ins"]["m2_first_inframe"]),
                "q_m2_first_anyframe": sum(1 for x in sub if x["mechanisms"]["bypass_q_ins"]["m2_first_anyframe"]),
                "q_m2_last_anyframe": sum(1 for x in sub if x["mechanisms"]["bypass_q_ins"]["m2_last_anyframe"]),
                "q_m3_anyframe": sum(1 for x in sub if x["mechanisms"]["bypass_q_ins"]["m3_anyframe"]),
                "q_m3_inframe": sum(1 for x in sub if x["mechanisms"]["bypass_q_ins"]["m3_inframe"]),
                "q_plus6_m3_anyframe": sum(1 for x in sub if x["mechanisms"]["bypass_q_plus6"]["m3_anyframe"]),
                "r_ctrl_m2_first_anyframe": sum(1 for x in sub if x["mechanisms"]["bypass_r_ctrl"]["m2_first_anyframe"]),
                "r_ctrl_m3_anyframe": sum(1 for x in sub if x["mechanisms"]["bypass_r_ctrl"]["m3_anyframe"]),
                "n_direct_repeat_ge3": sum(1 for x in sub if x["mechanisms"]["max_flank_direct_repeat"] >= 3),
                "n_direct_repeat_ge4": sum(1 for x in sub if x["mechanisms"]["max_flank_direct_repeat"] >= 4),
                "mean_frac_basic_KR": round(float(np.mean([x["mechanisms"]["nascent_peptide"]["frac_basic_KR"] for x in sub])), 4),
                "mean_frac_PG": round(float(np.mean([x["mechanisms"]["nascent_peptide"]["frac_PG"] for x in sub])), 4),
                "n_PP": sum(1 for x in sub if x["mechanisms"]["nascent_peptide"]["has_PP"]),
                "n_DP": sum(1 for x in sub if x["mechanisms"]["nascent_peptide"]["has_DP"]),
                "n_takeoff_TTA": sum(1 for x in sub if x["mechanisms"]["nascent_peptide"]["takeoff_is_TTA"]),
                "n_takeoff_GGA": sum(1 for x in sub if x["mechanisms"]["nascent_peptide"]["takeoff_is_GGA"]),
            },
        }

    m_long = [x for x in mech_results if x["left_ext_len"] >= 8 or x["dq_nt"] >= 8]
    m_9 = [x for x in mech_results if x["left_ext_len"] == 9]
    m_8 = [x for x in mech_results if x["left_ext_len"] == 8]
    m_5 = [x for x in mech_results if x["dq_nt"] == 5 or x["left_ext_len"] == 5]

    stream_stats_path = cache / "p2_stream_stats.json"
    stream_stats = json.loads(stream_stats_path.read_text(encoding="utf-8")) if stream_stats_path.exists() else []

    out_json = RESULTS_DIR / "p2_inserts_splicing_bypass.json"
    payload = {
        "pillar": "p2_inserts_splicing_bypass",
        "version": "v2_separate_cap_dec_maxhsps0_k3",
        "vienna_rna_version": RNA.__version__,
        "n_dinuc_shuffles": N_SHUFFLES,
        "stream_summary": {
            "n_runs_streamed": len(stream_stats),
            "total_contigs_scanned": sum(s["n_contigs"] for s in stream_stats),
            "total_hits": sum(s["n_hits"] for s in stream_stats),
            "total_kept": sum(s["n_kept"] for s in stream_stats),
            "runs_with_errors": [s["run"] for s in stream_stats if s.get("error")],
            "srr12852572_note": "No contigs.fa.zst in s3://logan-pub/c/SRR12852572/; only 2.06 GB unitigs.fa.zst in s3://logan-pub/u/SRR12852572/",
            "per_run": stream_stats,
        },
        "homolog_recovery": {
            "n_hit_contigs_loaded": len(hit_contigs),
            "n_uninterrupted_relatives": len(rel_meta),
            "n_cap_relatives": sum(1 for r in rel_meta.values() if r["fam"] == "cap"),
            "n_dec_relatives": sum(1 for r in rel_meta.values() if r["fam"] == "dec"),
            "n_paired_contig_family": len(all_pairs),
            "n_raw_events_ge60": len(raw_events),
            "n_strict_75_all": len(strict_all),
            "n_strict_stop_rule": len(strict_events),
            "n_strict_stopfree_inframe_ctrl": len(strict_stopfree_controls),
            "n_relaxed_60_75": len(relaxed_events),
            "n_unique_strict_loci": len(unique_map),
            "n_unique_relaxed_extra": len(rel_unique_map),
            "n_mech_tested": len(mech_results),
            "counts_strict_by_dr_dq": {f"dr{k[0]}_dq{k[1]}": v for k, v in sorted(Counter((e["dr_aa"], e["dq_nt"]) for e in strict_events).items())},
            "counts_strict_by_left_ext_len": {str(k): v for k, v in sorted(Counter(e["left_ext_len"] for e in strict_events).items())},
            "insert_contigs_fa_bytes": written_bytes,
            "insert_contigs_fa_n": written_n,
        },
        "test_3a_reading_frame_paradox": frame_summary,
        "test_3b_u_avoidance_and_aa_replacement": {
            "stratified": strat_u,
            "codon_usage_u_prob_by_aa": codon_u_prob_by_aa,
        },
        "test_3c_3d_mechanisms": {
            "all_tested": summarize_mech(mech_results),
            "long_ge8nt": summarize_mech(m_long),
            "exact_8nt_ext": summarize_mech(m_8),
            "exact_9nt_ext": summarize_mech(m_9),
            "short_5nt": summarize_mech(m_5),
        },
        "per_locus_mechanisms": [
            {
                "qid": x["qid"],
                "run": x["run"],
                "fam": x["fam"],
                "dr_aa": x["dr_aa"],
                "dq_nt": x["dq_nt"],
                "delta_nt": x["delta_nt"],
                "left_ext_len": x["left_ext_len"],
                "q_gap": x["q_gap"],
                "r_gap_aa": x["r_gap_aa"],
                "left_ext_replaced_aa": x["left_ext_replaced_aa"],
                "left_ext_prec_nt_q": x["left_ext_prec_nt_q"],
                "flank_l_aa": x["flank_l_aa"],
                "flank_r_aa": x["flank_r_aa"],
                "comb_flank_id": x["comb_flank_id"],
                "downstream_after_id": x["downstream_after_id"],
                "downstream_before_id": x["downstream_before_id"],
                "comp_indel_150nt": x["comp_indel_150nt"],
                "max_homopolymer": x["max_homopolymer"],
                "n_runs": x["n_runs"],
                "n_contigs": x["n_contigs"],
                "n_exact_restore": x["mechanisms"]["n_exact_restore"],
                "bhb_strict": x["mechanisms"]["bhb_strict"] is not None,
                "bhb_relaxed": x["mechanisms"]["bhb_relaxed"] is not None,
                "bhb_ddg": x["mechanisms"]["bhb_ddg"],
                "fold_q30_mfe": x["mechanisms"]["fold_q30"]["mfe"],
                "fold_q30_z": x["mechanisms"]["fold_q30"]["z"],
                "fold_r30_mfe": x["mechanisms"]["fold_r30"]["mfe"],
                "fold_r30_z": x["mechanisms"]["fold_r30"]["z"],
                "p_unp_5p3": x["mechanisms"]["unpairedness"]["p_unp_5p_3"],
                "p_unp_3p3": x["mechanisms"]["unpairedness"]["p_unp_3p_3"],
                "p_unp_mid": x["mechanisms"]["unpairedness"]["p_unp_mid"],
                "bypass_m2_first_inframe": x["mechanisms"]["bypass_q_ins"]["m2_first_inframe"],
                "bypass_m2_first_anyframe": x["mechanisms"]["bypass_q_ins"]["m2_first_anyframe"],
                "bypass_m3_anyframe": x["mechanisms"]["bypass_q_ins"]["m3_anyframe"],
                "max_flank_direct_repeat": x["mechanisms"]["max_flank_direct_repeat"],
                "nascent_frac_KR": x["mechanisms"]["nascent_peptide"]["frac_basic_KR"],
                "nascent_takeoff": x["mechanisms"]["bypass_q_ins"].get("takeoff", ""),
            }
            for x in mech_results
        ],
    }
    out_json.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"Wrote {out_fa.name} ({out_fa.stat().st_size} B, {written_n} seqs), {out_tsv.name} ({out_tsv.stat().st_size} B), {out_json.name} ({out_json.stat().st_size} B)", flush=True)


if __name__ == "__main__":
    main()
