#!/usr/bin/env python3
"""Pillar 2 Step 3: Frame-agnostic insert discovery & alternative decoding tests.

Reads harvested capsid/decoration contigs from C29_CACHE/p2_inserts_splicing_bypass/
p2_hit_contigs.fa, builds uninterrupted relative CDS DB, aligns every contig
without fixing reading frame, detects 4-16 nt inserts (and net +1..+16 indels,
plus 3-nt stop-replacement controls), saves compact:
  - data/p2_insert_contigs.fa (< 5 MB)
  - data/p2_insert_sites.tsv
  - results/p2_inserts_splicing_bypass.json (partial; Step 4 updates raw-read section)

Tests:
  3A. Reading-frame paradox, compensating indels, homopolymer runs, stop codons.
  3B. U-avoidance (-1 nt) & Arg/Ala replacement (vs sister column, codon-usage
      baseline for the preceding AA, replaced-AA stratification, +4 stop context).
  3C. Archaeal BHB splicing (canonical & relaxed hBHBh') + 1-60 nt single-intron
      removal + group I/II/hammerhead/twister motifs + ViennaRNA 2.8.0 MFE/bpp
      vs 100 exact Altschul-Erickson dinucleotide shuffles & sister controls.
  3D. Translational bypassing (ANY 2-4 nt take-off/landing match in all frames,
      T4 gp60 / Magnusiomyces / Streptomyces UUA rules, ViennaRNA stem-loop
      stability & end unpairedness vs sisters & 100 dinucleotide shuffles,
      nascent peptide motifs -20..-1 aa).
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

RNG_SEED = 20261226
N_SHUFFLES = 100
STOP_CODONS = {"TAA", "TAG", "TGA"}
WC_GU = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}
BLOSUM_GROUPS = [
    set("DE"), set("KRH"), set("NQ"), set("ST"), set("AILMV"), set("FWY"), set("PG"), set("C")
]
AA_TO_GROUP = {aa: i for i, grp in enumerate(BLOSUM_GROUPS) for aa in grp}
CODON_TABLE = {}
for b1 in "ACGT":
    for b2 in "ACGT":
        for b3 in "ACGT":
            c = b1 + b2 + b3
            CODON_TABLE[c] = str(Seq(c).translate())
CODONS_BY_AA: dict[str, list[str]] = defaultdict(list)
for c, aa in CODON_TABLE.items():
    CODONS_BY_AA[aa].append(c)


def to_rna(s: str) -> str:
    return s.upper().replace("T", "U")


def revcomp(s: str) -> str:
    return str(Seq(s).reverse_complement())


def dinuc_shuffle(seq: str, rng: random.Random) -> str:
    """Altschul-Erickson exact dinucleotide-preserving shuffle."""
    s = list(seq.upper())
    n = len(s)
    if n <= 3:
        return "".join(s)
    end = s[-1]
    adj: dict[str, list[str]] = defaultdict(list)
    for i in range(n - 1):
        adj[s[i]].append(s[i + 1])
    non_end = [v for v in adj if v != end]
    if not non_end:
        return "".join(s)
    for _ in range(200):
        last_edge: dict[str, str] = {}
        for v in non_end:
            last_edge[v] = rng.choice(adj[v])
        # Verify every non-end vertex reaches end (no cycle)
        ok = True
        for v in non_end:
            cur = v
            seen = set()
            while cur != end:
                if cur in seen or cur not in last_edge:
                    ok = False
                    break
                seen.add(cur)
                cur = last_edge[cur]
            if not ok:
                break
        if ok:
            rem: dict[str, list[str]] = {}
            for v, nbrs in adj.items():
                lst = list(nbrs)
                if v in last_edge:
                    lst.remove(last_edge[v])
                    rng.shuffle(lst)
                    lst.append(last_edge[v])
                else:
                    rng.shuffle(lst)
                rem[v] = lst
            idx = {v: 0 for v in rem}
            out = [s[0]]
            cur = s[0]
            for _ in range(n - 1):
                nxt = rem[cur][idx[cur]]
                idx[cur] += 1
                out.append(nxt)
                cur = nxt
            return "".join(out)
    # Fallback (should virtually never trigger)
    mid = s[1:-1]
    rng.shuffle(mid)
    return s[0] + "".join(mid) + s[-1]


def load_fasta(path: Path) -> dict[str, tuple[str, str]]:
    recs: dict[str, tuple[str, str]] = {}
    cur_h = ""
    cur_id = ""
    buf: list[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur_id:
                    recs[cur_id] = (cur_h, "".join(buf).upper())
                cur_h = line[1:].strip()
                cur_id = cur_h.split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur_id:
            recs[cur_id] = (cur_h, "".join(buf).upper())
    return recs


def translate_frame(dna: str) -> str:
    L = (len(dna) // 3) * 3
    if L <= 0:
        return ""
    out = []
    for i in range(0, L, 3):
        c = dna[i:i+3]
        out.append(CODON_TABLE.get(c, "X"))
    return "".join(out)


def build_uninterrupted_relatives(
    hit_contigs: dict[str, tuple[str, str]],
    hit_tsv: Path,
    cache: Path,
) -> tuple[dict[str, dict[str, Any]], Path]:
    """Extract full-length uninterrupted ORFs matching capsid or decoration."""
    rel_faa = cache / "p2_uninterrupted_rels.faa"
    rel_meta: dict[str, dict[str, Any]] = {}
    # Deduplicate exact AA sequences while keeping one representative CDS
    seen_aa: set[str] = set()
    kept_lines: list[str] = []
    with hit_tsv.open("r", encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 15:
                continue
            run, qid, sid, pident, length, _, _, qs, qe, ss, se, ev, bs, qframe = p[:14]
            if qid not in hit_contigs:
                continue
            try:
                qs_i, qe_i, bs_f = int(qs), int(qe), float(bs)
                qf = int(qframe)
            except ValueError:
                continue
            if bs_f < 55:
                continue
            fam = "cap" if sid.startswith("cap_") else "dec"
            dna = hit_contigs[qid][1]
            # Orient strand matching qframe
            if qf > 0:
                strand = "+"
                s_dna = dna
                f0 = (qs_i - 1) % 3
                mid_nt = (qs_i + qe_i) // 2 - 1
            else:
                strand = "-"
                s_dna = revcomp(dna)
                rc_qs = len(dna) - qs_i
                rc_qe = len(dna) - qe_i
                f0 = rc_qs % 3
                mid_nt = (rc_qs + rc_qe) // 2
            # Extend ORF left and right in frame f0 until stop or contig end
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
            # Require substantial length and no internal stops or X
            min_len = 220 if fam == "cap" else 110
            max_len = 360 if fam == "cap" else 220
            if not (min_len <= len(orf_aa) <= max_len):
                continue
            if "*" in orf_aa or orf_aa.count("X") > 2:
                continue
            # Ensure contig hit spans a real core (bitscore >= 80)
            if bs_f < 80:
                continue
            nt_start = f0 + l_aa * 3
            nt_end = f0 + r_aa * 3
            orf_dna = s_dna[nt_start:nt_end]
            # Exclude if exact AA already seen
            if orf_aa in seen_aa:
                continue
            seen_aa.add(orf_aa)
            rid = f"{fam}_rel_{qid}_{strand}"
            rel_meta[rid] = {
                "rid": rid,
                "qid": qid,
                "run": run,
                "fam": fam,
                "strand": strand,
                "nt_start": nt_start,
                "nt_end": nt_end,
                "len_aa": len(orf_aa),
                "aa": orf_aa,
                "dna": orf_dna,
            }
            kept_lines.append(f">{rid}\n{orf_aa}\n")

    rel_faa.write_text("".join(kept_lines), encoding="utf-8")
    return rel_meta, rel_faa


def align_contig_to_relative(
    q_dna_oriented: str,
    r_dna: str,
    r_aa: str,
    k: int = 4,
) -> list[dict[str, Any]]:
    """Frame-agnostic anchor-chaining aligner between oriented query DNA and uninterrupted relative CDS.

    Finds all exact k-aa anchors in ALL 3 forward reading frames of q_dna_oriented,
    chains them collinearly maximizing matched residues, merges contiguous diagonals,
    then inspects every inter-block gap for insertions/replacements of 4-18 nt (and 3-nt stop replacements).
    """
    # Index relative k-mers
    r_idx: dict[str, list[int]] = defaultdict(list)
    for i in range(len(r_aa) - k + 1):
        km = r_aa[i:i+k]
        if "*" not in km and "X" not in km:
            r_idx[km].append(i)

    # Translate all 3 frames of query and collect hits
    q_frames = [translate_frame(q_dna_oriented[f:]) for f in range(3)]
    # Collect exact 1-aa diagonal votes (r_pos, q_nt) -> group by offset = q_nt - 3*r_pos
    # First find anchor hits of length k
    raw_anchors: list[tuple[int, int, int, int]] = []  # (r_start, q_nt_start, length_aa, frame)
    for f in range(3):
        qa = q_frames[f]
        for j in range(len(qa) - k + 1):
            km = qa[j:j+k]
            if km in r_idx:
                q_nt = f + j * 3
                for rp in r_idx[km]:
                    raw_anchors.append((rp, q_nt, k, f))

    if not raw_anchors:
        return []

    # Merge collinear adjacent anchors on exact same diagonal (q_nt - 3*rp)
    by_diag: dict[int, list[tuple[int, int, int]]] = defaultdict(list)
    for rp, q_nt, ln, f in raw_anchors:
        by_diag[q_nt - 3 * rp].append((rp, rp + ln, q_nt))

    blocks: list[tuple[int, int, int, int]] = []  # (r_s, r_e, q_s_nt, q_e_nt)
    for diag, segs in by_diag.items():
        segs.sort()
        cs, ce, cqs = segs[0]
        for rs, re_, qs in segs[1:]:
            if rs <= ce + 1:
                ce = max(ce, re_)
            else:
                blocks.append((cs, ce, cqs, cqs + 3 * (ce - cs)))
                cs, ce, cqs = rs, re_, qs
        blocks.append((cs, ce, cqs, cqs + 3 * (ce - cs)))

    # Sort blocks and run DP chaining maximizing matched aa minus gap penalty
    blocks.sort(key=lambda b: (b[0], b[2]))
    # Keep blocks sorted; if too many (unlikely), keep top 300 by length
    if len(blocks) > 400:
        blocks = sorted(blocks, key=lambda b: -(b[1] - b[0]))[:400]
        blocks.sort(key=lambda b: (b[0], b[2]))

    n = len(blocks)
    dp = [b[1] - b[0] for b in blocks]
    prev = [-1] * n
    for i in range(n):
        rs_i, re_i, qs_i, qe_i = blocks[i]
        for j in range(i):
            rs_j, re_j, qs_j, qe_j = blocks[j]
            if rs_i < rs_j or qs_i < qs_j:
                continue
            # Allow slight overlap (trimmed later) if strictly advancing
            if re_i <= re_j or qe_i <= qe_j:
                continue
            # Penalty for diagonal shift and large gaps
            dr_nt = 3 * (rs_i - re_j)
            dq_nt = qs_i - qe_j
            if abs(dr_nt) > 150 or abs(dq_nt) > 180:
                continue
            # Compute non-overlapping added length
            ov_r = max(0, re_j - rs_i)
            ov_q_aa = max(0, math.ceil((qe_j - qs_i) / 3))
            ov = max(ov_r, ov_q_aa)
            added = (re_i - rs_i) - ov
            if added <= 0:
                continue
            shift = abs((qs_i - 3 * rs_i) - (qs_j - 3 * rs_j))
            pen = 1.5 if shift > 0 else 0.3
            cand = dp[j] + added - pen
            if cand > dp[i]:
                dp[i] = cand
                prev[i] = j

    best_i = max(range(n), key=lambda i: dp[i])
    chain: list[tuple[int, int, int, int]] = []
    cur = best_i
    while cur != -1:
        chain.append(blocks[cur])
        cur = prev[cur]
    chain.reverse()

    # Trim any overlaps between consecutive blocks in chain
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

    # Extend each gap boundary inward by matching single amino acids in the respective block's frame!
    def extend_pair(left: tuple[int, int, int, int], right: tuple[int, int, int, int]):
        lr_s, lr_e, lq_s, lq_e = left
        rr_s, rr_e, rq_s, rq_e = right
        # Extend left rightward while single aa matches (and no stop)
        while lr_e < rr_s and lq_e + 3 <= rq_s:
            r_c = r_aa[lr_e]
            q_cod = q_dna_oriented[lq_e:lq_e+3]
            q_c = CODON_TABLE.get(q_cod, "X")
            if q_c == r_c and q_c != "*":
                lr_e += 1
                lq_e += 3
            else:
                break
        # Extend right leftward while single aa matches
        while rr_s > lr_e and rq_s - 3 >= lq_e:
            r_c = r_aa[rr_s - 1]
            q_cod = q_dna_oriented[rq_s-3:rq_s]
            q_c = CODON_TABLE.get(q_cod, "X")
            if q_c == r_c and q_c != "*":
                rr_s -= 1
                rq_s -= 3
            else:
                break
        return (lr_s, lr_e, lq_s, lq_e), (rr_s, rr_e, rq_s, rq_e)

    # First compute total flank identity helper
    def flank_identity(r_pos_end: int, q_nt_end: int, r_pos_start: int, q_nt_start: int, win: int = 12):
        # Compute match fraction in up to win aa on left and right in their own frames
        l_n = min(win, r_pos_end, q_nt_end // 3)
        l_match = 0
        for t in range(1, l_n + 1):
            qa = CODON_TABLE.get(q_dna_oriented[q_nt_end - 3*t : q_nt_end - 3*(t-1)], "X")
            if qa == r_aa[r_pos_end - t]:
                l_match += 1
        r_n = min(win, len(r_aa) - r_pos_start, (len(q_dna_oriented) - q_nt_start) // 3)
        r_match = 0
        for t in range(r_n):
            qa = CODON_TABLE.get(q_dna_oriented[q_nt_start + 3*t : q_nt_start + 3*(t+1)], "X")
            if qa == r_aa[r_pos_start + t]:
                r_match += 1
        return l_n, l_match, r_n, r_match

    events: list[dict[str, Any]] = []
    # Also compute overall chain offset shifts for downstream compensating-indel detection
    block_offsets = [b[2] - 3 * b[0] for b in clean_chain]

    for idx in range(len(clean_chain) - 1):
        left, right = extend_pair(clean_chain[idx], clean_chain[idx + 1])
        lr_s, lr_e, lq_s, lq_e = left
        rr_s, rr_e, rq_s, rq_e = right
        dr_aa = rr_s - lr_e
        dr_nt = 3 * dr_aa
        dq_nt = rq_s - lq_e
        delta_nt = dq_nt - dr_nt
        # Filter to candidate inserts / replacements:
        # Either dr_aa in (0, 1) and dq_nt in 3..18 with (delta_nt >= 1 OR stop in q_gap)
        q_gap = q_dna_oriented[lq_e:rq_s]
        if dr_aa > 2 or dq_nt < 3 or dq_nt > 24:
            continue
        has_inframe_stop = any(q_gap[p:p+3] in STOP_CODONS for p in range(0, len(q_gap) - 2, 3))
        if delta_nt == 0 and not has_inframe_stop:
            continue
        if delta_nt < 0:
            continue
        # Only keep events where dq_nt in 4..18 (or 3-nt in-frame stop control, or dr_aa==1 extended 4..18)
        if dq_nt == 3 and not (dr_aa == 1 and has_inframe_stop):
            continue
        if dq_nt > 18:
            continue
        # Check >=6 residues aligned on each side (total contiguous block or >=6 matched in 12 aa window)
        l_n, l_m, r_n, r_m = flank_identity(lr_e, lq_e, rr_s, rq_s, win=12)
        if l_m < 6 or r_m < 6:
            continue
        l_id = l_m / l_n if l_n else 0.0
        r_id = r_m / r_n if r_n else 0.0
        comb_id = (l_m + r_m) / (l_n + r_n) if (l_n + r_n) else 0.0
        # Also compute 15-aa downstream frame-after vs frame-before identity
        f_before_m, f_after_m, check_n = 0, 0, min(20, len(r_aa) - rr_s, (len(q_dna_oriented) - rq_s - 3) // 3)
        f_shift = delta_nt % 3
        if check_n >= 6:
            for t in range(check_n):
                ra = r_aa[rr_s + t]
                qa_after = CODON_TABLE.get(q_dna_oriented[rq_s + 3*t : rq_s + 3*(t+1)], "X")
                # What if stayed in frame before (shift by -f_shift)?
                pos_b = rq_s + 3*t - f_shift
                if pos_b >= 0 and pos_b + 3 <= len(q_dna_oriented):
                    qa_bef = CODON_TABLE.get(q_dna_oriented[pos_b : pos_b + 3], "X")
                    if qa_bef == ra:
                        f_before_m += 1
                if qa_after == ra:
                    f_after_m += 1

        # Compensating indel check within 150 nt downstream in the chain
        comp_indel = False
        comp_desc = ""
        cur_off = rq_s - 3 * rr_s
        for k_idx in range(idx + 2, len(clean_chain)):
            next_b = clean_chain[k_idx]
            if next_b[2] - rq_s > 150:
                break
            n_off = next_b[2] - 3 * next_b[0]
            if (n_off - (lq_e - 3 * lr_e)) % 3 == 0 and f_shift != 0:
                comp_indel = True
                comp_desc = f"shift_restored_at_+{next_b[2]-rq_s}nt_delta={n_off-cur_off}"
                break

        # Homopolymer check (run >= 4 identical bases overlapping [lq_e-3, rq_s+3])
        hp_win = q_dna_oriented[max(0, lq_e - 3):min(len(q_dna_oriented), rq_s + 3)]
        max_hp = 1
        cur_hp = 1
        for ci in range(1, len(hp_win)):
            if hp_win[ci] == hp_win[ci-1]:
                cur_hp += 1
                if cur_hp > max_hp:
                    max_hp = cur_hp
            else:
                cur_hp = 1

        # Check left-codon-shifted representation (when dr_aa == 0, e.g. Arg + 5nt = 8nt replacing Arg!)
        left_aa = r_aa[lr_e - 1] if lr_e >= 1 else ""
        left_cod_q = q_dna_oriented[lq_e-3:lq_e] if lq_e >= 3 else ""
        right_aa = r_aa[rr_s] if rr_s < len(r_aa) else ""
        right_cod_q = q_dna_oriented[rq_s:rq_s+3] if rq_s + 3 <= len(q_dna_oriented) else ""
        r_gap_aa = r_aa[lr_e:rr_s]
        r_gap_dna = r_dna[3*lr_e:3*rr_s]

        # Canonical codon-replacement view for comparison with Anthropic:
        # If dr_aa == 1: exact replaced AA is r_gap_aa, insert is q_gap (len dq_nt).
        # If dr_aa == 0: check left-extended (left_cod_q + q_gap replacing left_aa)
        prec_nt = q_dna_oriented[lq_e - 1] if lq_e >= 1 else ""
        prec_nt_r = r_dna[3*lr_e - 1] if lr_e >= 1 else ""
        left_ext_prec_nt = q_dna_oriented[lq_e - 4] if lq_e >= 4 else ""
        left_ext_prec_nt_r = r_dna[3*(lr_e - 1) - 1] if lr_e >= 2 else ""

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
            "r_gap_aa": r_gap_aa,
            "r_gap_dna": r_gap_dna,
            "starts_with_stop": q_gap[:3] in STOP_CODONS,
            "has_inframe_stop": has_inframe_stop,
            "stop_codon_start": q_gap[:3] if q_gap[:3] in STOP_CODONS else "",
            "plus4_nt": q_gap[3] if len(q_gap) >= 4 else (q_dna_oriented[rq_s] if rq_s < len(q_dna_oriented) else ""),
            "prec_nt_q": prec_nt,
            "prec_nt_r": prec_nt_r,
            "left_aa": left_aa,
            "left_cod_q": left_cod_q,
            "left_ext_len": dq_nt + 3 if dr_aa == 0 else dq_nt,
            "left_ext_seq": (left_cod_q + q_gap) if dr_aa == 0 else q_gap,
            "left_ext_replaced_aa": left_aa if dr_aa == 0 else r_gap_aa,
            "left_ext_prec_nt_q": left_ext_prec_nt if dr_aa == 0 else prec_nt,
            "left_ext_prec_nt_r": left_ext_prec_nt_r if dr_aa == 0 else prec_nt_r,
            "right_aa": right_aa,
            "right_cod_q": right_cod_q,
            "flank_l_aa": r_aa[max(0, lr_e - 8):lr_e],
            "flank_r_aa": r_aa[rr_s:min(len(r_aa), rr_s + 8)],
            "upstream_20aa": translate_frame(q_dna_oriented[max(0, lq_e - 60):lq_e]),
            "l_match": l_m,
            "l_n": l_n,
            "r_match": r_m,
            "r_n": r_n,
            "comb_flank_id": round(comb_id, 4),
            "downstream_after_id": round(f_after_m / check_n, 4) if check_n else None,
            "downstream_before_id": round(f_before_m / check_n, 4) if check_n else None,
            "comp_indel_150nt": comp_indel,
            "comp_desc": comp_desc,
            "max_homopolymer": max_hp,
        })
    return events


def is_bp(a: str, b: str) -> bool:
    return (a, b) in WC_GU


def check_bhb_motif(rna_win: str, s5: int, s3: int, strict: bool = True) -> dict[str, Any] | None:
    """Check archaeal BHB motif straddling splice sites s5 (5' exon|intron) and s3 (intron|3' exon).

    In canonical archaeal hBHBh':
      5' cut lies after 2nd nt of 3-nt 5' bulge: bulge5 = [s5-2, s5-1, s5]
      3' cut lies after 2nd nt of 3-nt 3' bulge: bulge3 = [s3-2, s3-1, s3]
      Central helix h (4 bp) pairs [s5+1..s5+4] (5'->3') with [s3-3..s3-6] (3'->5')!
      Flanking helix H1 pairs [s5-3, s5-4, ...] with [s3+1, s3+2, ...] (up to 4 bp).
    Note: strict=True requires 3-nt bulges, 4/4 central bp, >=2/2 flanking bp.
    Relaxed allows bulges 2-4 nt, central helix 3-5 bp (all paired), >=2 flanking bp.
    """
    n = len(rna_win)
    bulge_sizes = [3] if strict else [3, 2, 4]
    h_lens = [4] if strict else [4, 3, 5]
    for b5 in bulge_sizes:
        for b3 in bulge_sizes:
            for hl in h_lens:
                # 5' side: [H1_5] [b5] [h_5] [intron loop...] [h_3] [b3] [H1_3]
                # Splice cuts: s5 is inside b5 (offset 1..b5-1 from bulge start), s3 inside b3
                # Try canonical offset (b-1, i.e., 2 nt in exon, 1 nt in bulge? Wait standard is 2 nt before cut, 1 nt after)
                h5_start = s5 + 1
                h5_end = h5_start + hl  # excl
                h3_end = s3 - (b3 - 1)  # excl; bulge3 = [s3-(b3-1)..s3]
                h3_start = h3_end - hl
                b5_start = s5 - (b5 - 1)
                b3_end = s3 + 1
                if b5_start < 2 or b3_end + 2 > n or h5_end >= h3_start:
                    continue
                # Central helix h pairing: h5_start+i pairs with h3_end-1-i
                h_ok = True
                h_wc = 0
                for i in range(hl):
                    a, b = rna_win[h5_start + i], rna_win[h3_end - 1 - i]
                    if not is_bp(a, b):
                        h_ok = False
                        break
                    if (a, b) != ("G", "U") and (a, b) != ("U", "G"):
                        h_wc += 1
                if not h_ok:
                    continue
                # Flanking helix H1: pairs b5_start-1-i with b3_end+i
                f_bp = 0
                for i in range(6):
                    li = b5_start - 1 - i
                    ri = b3_end + i
                    if li < 0 or ri >= n:
                        break
                    if is_bp(rna_win[li], rna_win[ri]):
                        f_bp += 1
                    else:
                        break
                min_f = 2
                if f_bp < min_f:
                    continue
                return {
                    "b5": b5, "b3": b3, "h_len": hl, "h_wc": h_wc, "flank_bp": f_bp,
                    "h_5p": rna_win[h5_start:h5_end], "h_3p": rna_win[h3_start:h3_end],
                    "bulge_5p": rna_win[b5_start:s5+1], "bulge_3p": rna_win[s3-(b3-1):b3_end],
                    "s5": s5, "s3": s3, "intron_len": s3 - s5,
                    "strict": strict,
                }
    return None


def analyze_splicing_and_bypass(
    q_dna: str,
    r_dna: str,
    ev: dict[str, Any],
    rng: random.Random,
) -> dict[str, Any]:
    """Run Steps 3C (splicing/BHB/ribozyme) and 3D (bypassing/folding/nascent peptide)."""
    qs = ev["q_start_nt"]
    qe = ev["q_end_nt"]
    ins_len = qe - qs
    rs = ev["r_start_aa"] * 3
    re_ = ev["r_end_aa"] * 3
    mid_q = (qs + qe) // 2
    mid_r = (rs + re_) // 2

    # --- 3C-1: Single-intron linear removal (1..60 nt) restoring exact sister tripeptide OR conservative ---
    # Check 5-codon window centered on replaced codon (covers ±6 nt beyond tripeptide)
    t_aa_s = max(0, ev["r_start_aa"] - 2)
    t_aa_e = min(len(r_dna) // 3, ev["r_end_aa"] + (2 if ev["dr_aa"] >= 1 else 3))
    target_aa = translate_frame(r_dna[3*t_aa_s:3*t_aa_e])
    q_ctx_s = max(0, qs - 3 * (ev["r_start_aa"] - t_aa_s))
    q_ctx_e = min(len(q_dna), qe + 3 * (t_aa_e - ev["r_end_aa"]))
    # Allow splice boundaries within [q_ctx_s - 20, q_ctx_e + 20]
    w_s = max(0, qs - 30)
    w_e = min(len(q_dna), qe + 30)
    exact_restore = []
    cons_restore = []
    guag_restore = []
    target_len_nt = len(target_aa) * 3
    # To yield exact target_aa, spliced length from q_ctx_s to q_ctx_e must equal target_len_nt
    orig_len = q_ctx_e - q_ctx_s
    req_rem = orig_len - target_len_nt
    if 1 <= req_rem <= 60:
        for a in range(q_ctx_s, q_ctx_e - req_rem + 1):
            b = a + req_rem
            spliced = q_dna[q_ctx_s:a] + q_dna[b:q_ctx_e]
            if len(spliced) != target_len_nt:
                continue
            sp_aa = translate_frame(spliced)
            if sp_aa == target_aa:
                din = q_dna[a:a+2] + "-" + q_dna[b-2:b]
                exact_restore.append({"a": a - qs, "b": b - qs, "rem": req_rem, "dinuc": din})
                if q_dna[a:a+2] in ("GT", "GC") and q_dna[b-2:b] == "AG":
                    guag_restore.append({"a": a - qs, "b": b - qs, "rem": req_rem, "dinuc": din})
            elif (
                len(sp_aa) == len(target_aa)
                and sp_aa[0] == target_aa[0]
                and sp_aa[-1] == target_aa[-1]
                and all(
                    (sp_aa[i] == target_aa[i])
                    or (AA_TO_GROUP.get(sp_aa[i], -1) == AA_TO_GROUP.get(target_aa[i], -2))
                    for i in range(len(target_aa))
                )
            ):
                cons_restore.append({"a": a - qs, "b": b - qs, "rem": req_rem, "aa": sp_aa, "target": target_aa})

    # Also check ANY removal 1..60 nt yielding exact flank AA + ANY single non-stop aa in middle (trivially true if 1 codon replaced, check GT-AG/AT-AC/GUGYG-AY motifs!)
    intron_dna_approx = q_dna[qs:qe]
    splice_motifs = {
        "has_5p_GT_3p_AG": intron_dna_approx[:2] == "GT" and intron_dna_approx[-2:] == "AG",
        "has_5p_AT_3p_AC": intron_dna_approx[:2] == "AT" and intron_dna_approx[-2:] == "AC",
        "has_groupII_5p_GTGYG": intron_dna_approx[:5] in ("GTGCG", "GTGTG", "GCGCG", "GCGTG"),
        "has_groupII_3p_AY": intron_dna_approx[-2:] in ("AC", "AT"),
        "has_groupI_5pU_3pG": (qs > 0 and q_dna[qs-1] == "T" and qe > 0 and q_dna[qe-1] == "G"),
        "has_hammerhead_CUGANGA": "CTGANGA" in q_dna[w_s:w_e] or "CTGATGA" in q_dna[w_s:w_e] or "CTGACGA" in q_dna[w_s:w_e] or "CTGAAGA" in q_dna[w_s:w_e] or "CTGAGGA" in q_dna[w_s:w_e],
        "has_groupII_DV_AGC": "AGC" in q_dna[w_s:w_e] and "GT" in q_dna[w_s:w_e],
    }

    # --- 3C-2: BHB motif scan on ±60 nt window (with ViennaRNA MFE/ΔΔG & 100 dinuc shuffles!) ---
    bw_s = max(0, mid_q - 60)
    bw_e = min(len(q_dna), mid_q + 60)
    rna_120 = to_rna(q_dna[bw_s:bw_e])
    qs_loc = qs - bw_s
    qe_loc = qe - bw_s

    # Check canonical and relaxed BHB removing 1..60 nt straddling insert (with frame-restoring length req_rem or any inside ±10 nt)
    best_strict_bhb = None
    best_relaxed_bhb = None
    for s5 in range(max(4, qs_loc - 10), min(len(rna_120) - 10, qe_loc + 5)):
        for s3 in range(s5 + 3, min(len(rna_120) - 4, max(qe_loc + 10, s5 + 60))):
            rem = s3 - s5
            if rem % 3 != (ev["delta_nt"] % 3):
                continue
            if abs(rem - ev["dq_nt"]) > 15 and rem != req_rem:
                continue
            if best_strict_bhb is None:
                m = check_bhb_motif(rna_120, s5, s3, strict=True)
                if m:
                    best_strict_bhb = m
            if best_relaxed_bhb is None:
                m = check_bhb_motif(rna_120, s5, s3, strict=False)
                if m:
                    best_relaxed_bhb = m
            if best_strict_bhb and best_relaxed_bhb:
                break
        if best_strict_bhb and best_relaxed_bhb:
            break

    # ViennaRNA folding on multiple windows: [-30,+30], [-40,+10], [0,+50], [-20,+20], [-60,+60]
    def fold_z(seq_rna: str, n_shuf: int = N_SHUFFLES) -> dict[str, float]:
        if len(seq_rna) < 20:
            return {"len": len(seq_rna), "mfe": 0.0, "shuf_mean": 0.0, "shuf_sd": 0.0, "z": 0.0, "p_emp": 1.0}
        ss, mfe = RNA.fold(seq_rna)
        sh_mfes = []
        for _ in range(n_shuf):
            sh = dinuc_shuffle(seq_rna, rng)
            _, sm = RNA.fold(sh)
            sh_mfes.append(sm)
        arr = np.array(sh_mfes, dtype=float)
        mu = float(arr.mean())
        sd = float(arr.std(ddof=1)) if len(arr) > 1 else 0.0
        z = (mfe - mu) / sd if sd > 1e-6 else 0.0
        p_emp = float((np.sum(arr <= mfe) + 1) / (len(arr) + 1))
        return {
            "len": len(seq_rna),
            "mfe": round(float(mfe), 3),
            "shuf_mean": round(mu, 3),
            "shuf_sd": round(sd, 3),
            "z": round(float(z), 3),
            "p_emp": round(p_emp, 4),
            "ss": ss,
        }

    def unpaired_profile(seq_rna: str, ins_a: int, ins_b: int) -> dict[str, float | None]:
        if len(seq_rna) < 20 or ins_a < 0 or ins_b > len(seq_rna) or ins_b - ins_a < 4:
            return {"p_unp_ins_all": None, "p_unp_5p_3": None, "p_unp_3p_3": None, "p_unp_mid": None, "p_unp_flank": None}
        fc = RNA.fold_compound(seq_rna)
        fc.pf()
        bpp = fc.bpp()  # 1-indexed upper triangle
        n = len(seq_rna)
        p_pair = [0.0] * n
        for i in range(1, n + 1):
            for j in range(i + 1, n + 1):
                p = bpp[i][j]
                if p > 0:
                    p_pair[i - 1] += p
                    p_pair[j - 1] += p
        p_unp = [max(0.0, 1.0 - x) for x in p_pair]
        end5 = p_unp[ins_a:ins_a+3]
        end3 = p_unp[ins_b-3:ins_b]
        mid = p_unp[ins_a+3:ins_b-3] if ins_b - ins_a > 6 else []
        flank = p_unp[max(0, ins_a-10):ins_a] + p_unp[ins_b:min(n, ins_b+10)]
        return {
            "p_unp_ins_all": round(float(np.mean(p_unp[ins_a:ins_b])), 4),
            "p_unp_5p_3": round(float(np.mean(end5)), 4),
            "p_unp_3p_3": round(float(np.mean(end3)), 4),
            "p_unp_mid": round(float(np.mean(mid)), 4) if mid else None,
            "p_unp_flank": round(float(np.mean(flank)), 4) if flank else None,
        }

    # Query windows
    q_w30 = to_rna(q_dna[max(0, mid_q - 30):min(len(q_dna), mid_q + 30)])
    q_w_up = to_rna(q_dna[max(0, qs - 40):min(len(q_dna), qs + 10)])
    q_w_dn = to_rna(q_dna[max(0, qs):min(len(q_dna), qe + 40)])
    # Sister windows at exact same alignment column
    r_w30 = to_rna(r_dna[max(0, mid_r - 30):min(len(r_dna), mid_r + 30)])
    r_w_up = to_rna(r_dna[max(0, rs - 40):min(len(r_dna), rs + 10)])

    fold_q30 = fold_z(q_w30)
    fold_r30 = fold_z(r_w30)
    fold_q_up = fold_z(q_w_up, n_shuf=50)
    fold_r_up = fold_z(r_w_up, n_shuf=50)
    fold_q_dn = fold_z(q_w_dn, n_shuf=50)

    # Unpairedness profile on ±40 nt window
    uw_s = max(0, qs - 40)
    uw_e = min(len(q_dna), qe + 40)
    unp = unpaired_profile(to_rna(q_dna[uw_s:uw_e]), qs - uw_s, qe - uw_s)

    # Constrained ΔΔG for best BHB if found + 20-shuffle background BHB rate!
    bhb_ddg = None
    bhb_shuf_strict_rate = None
    bhb_shuf_relaxed_rate = None
    if ev["left_ext_len"] >= 8 or ev["dq_nt"] >= 8:
        n_bs = 20
        sc_st = 0
        sc_rx = 0
        for _ in range(n_bs):
            sh120 = dinuc_shuffle(rna_120, rng)
            got_s = False
            got_r = False
            for s5_sh in range(max(4, qs_loc - 10), min(len(sh120) - 10, qe_loc + 5)):
                for s3_sh in range(s5_sh + 3, min(len(sh120) - 4, max(qe_loc + 10, s5_sh + 60))):
                    rem_sh = s3_sh - s5_sh
                    if rem_sh % 3 != (ev["delta_nt"] % 3):
                        continue
                    if abs(rem_sh - ev["dq_nt"]) > 15 and rem_sh != req_rem:
                        continue
                    if not got_s and check_bhb_motif(sh120, s5_sh, s3_sh, strict=True):
                        got_s = True
                    if not got_r and check_bhb_motif(sh120, s5_sh, s3_sh, strict=False):
                        got_r = True
                    if got_s and got_r:
                        break
                if got_s and got_r:
                    break
            sc_st += int(got_s)
            sc_rx += int(got_r)
        bhb_shuf_strict_rate = round(sc_st / n_bs, 3)
        bhb_shuf_relaxed_rate = round(sc_rx / n_bs, 3)
    if best_relaxed_bhb:
        s5_b = best_relaxed_bhb["s5"]
        s3_b = best_relaxed_bhb["s3"]
        hl = best_relaxed_bhb["h_len"]
        b5 = best_relaxed_bhb["b5"]
        fbp = best_relaxed_bhb["flank_bp"]
        cons = ["."] * len(rna_120)
        h5_s = s5_b + 1
        h3_e = s3_b - 2
        b5_s = s5_b - (b5 - 1)
        b3_e = s3_b + 1
        for i in range(hl):
            cons[h5_s + i] = "("
            cons[h3_e - 1 - i] = ")"
        for i in range(min(fbp, 3)):
            if b5_s - 1 - i >= 0 and b3_e + i < len(rna_120):
                cons[b5_s - 1 - i] = "("
                cons[b3_e + i] = ")"
        cons_str = "".join(cons)
        fc_c = RNA.fold_compound(rna_120)
        _, mfe_free = fc_c.mfe()
        fc_c.constraints_add(cons_str, RNA.CONSTRAINT_DB_DEFAULT)
        _, mfe_bhb = fc_c.mfe()
        bhb_ddg = round(float(mfe_bhb - mfe_free), 3)

    # --- 3D-1: Translational bypassing take-off / landing exact matches (ALL frames!) ---
    # Check preceding codon (prec3 = q[qs-3:qs]) AND left-ext preceding codon (q[qs-6:qs-3])
    # Also check matches inside insert + up to +15 nt downstream (all offsets, not just in-frame!)
    def bypass_matches(takeoff_codon: str, land_region: str, min_k: int = 2) -> dict[str, Any]:
        t = to_rna(takeoff_codon)
        lr = to_rna(land_region)
        if len(t) < 3 or len(lr) < 3:
            return {"m2_first_anyframe": False, "m2_last_anyframe": False, "m3_anyframe": False, "m3_inframe": False, "m2_first_inframe": False, "hits_3nt": []}
        hits3 = [i for i in range(len(lr) - 2) if lr[i:i+3] == t]
        hits2_first = [i for i in range(len(lr) - 1) if lr[i:i+2] == t[:2]]
        hits2_last = [i for i in range(len(lr) - 1) if lr[i:i+2] == t[1:]]
        return {
            "takeoff": t,
            "m2_first_anyframe": bool(hits2_first),
            "m2_first_inframe": any(i % 3 == 0 and i >= 3 for i in hits2_first),
            "m2_last_anyframe": bool(hits2_last),
            "m3_anyframe": bool(hits3),
            "m3_inframe": any(i % 3 == 0 and i >= 3 for i in hits3),
            "n_m3_anyframe": len(hits3),
            "hits_3nt": hits3[:5],
        }

    prec_cod = q_dna[max(0, qs - 3):qs]
    land_q = q_dna[qs:min(len(q_dna), qe + 6)]
    land_q_ins_only = q_dna[qs:qe]
    bp_q = bypass_matches(prec_cod, land_q_ins_only)
    bp_q_plus6 = bypass_matches(prec_cod, land_q)
    # Sister control: check same preceding codon length against window of exact same length in sister
    r_prec_cod = r_dna[max(0, rs - 3):rs]
    r_land = r_dna[rs:min(len(r_dna), rs + max(len(land_q_ins_only), 3))]
    bp_r = bypass_matches(r_prec_cod, r_land)

    # Check direct repeat flanking insert (Magnusiomyces-like: >=3 nt exact repeat between [-9,0] and [len-9, +9])
    fl_up = to_rna(q_dna[max(0, qs - 9):qs + 3])
    fl_dn = to_rna(q_dna[max(qs, qe - 3):min(len(q_dna), qe + 9)])
    max_rep = 0
    for krep in (5, 4, 3):
        if any(fl_up[i:i+krep] in fl_dn for i in range(len(fl_up) - krep + 1)):
            max_rep = krep
            break

    # Check T4 gp60 / Streptomyces UUA cues
    up20 = ev["upstream_20aa"]
    nascent = {
        "len": len(up20),
        "frac_basic_KR": round(sum(c in "KR" for c in up20) / len(up20), 3) if up20 else 0.0,
        "frac_acidic_DE": round(sum(c in "DE" for c in up20) / len(up20), 3) if up20 else 0.0,
        "frac_PG": round(sum(c in "PG" for c in up20) / len(up20), 3) if up20 else 0.0,
        "frac_hydrophobic": round(sum(c in "AILMVFWY" for c in up20) / len(up20), 3) if up20 else 0.0,
        "has_PP": "PP" in up20,
        "has_DP": "DP" in up20,
        "has_K_R_within5": any(c in "KR" for c in up20[-5:]),
        "ends_with": up20[-4:] if len(up20) >= 4 else up20,
        "takeoff_is_TTA": prec_cod == "TTA",
        "takeoff_is_GGA": prec_cod == "GGA",
    }

    return {
        "exact_restore_1_60": exact_restore[:5],
        "n_exact_restore": len(exact_restore),
        "n_guag_exact_restore": len(guag_restore),
        "n_cons_restore": len(cons_restore),
        "splice_motifs": splice_motifs,
        "bhb_strict": best_strict_bhb,
        "bhb_relaxed": best_relaxed_bhb,
        "bhb_ddg": bhb_ddg,
        "bhb_shuf_strict_rate": bhb_shuf_strict_rate,
        "bhb_shuf_relaxed_rate": bhb_shuf_relaxed_rate,
        "fold_q30": fold_q30,
        "fold_r30": fold_r30,
        "fold_q_up": fold_q_up,
        "fold_r_up": fold_r_up,
        "fold_q_dn": fold_q_dn,
        "unpairedness": unp,
        "bypass_q_ins": bp_q,
        "bypass_q_plus6": bp_q_plus6,
        "bypass_r_ctrl": bp_r,
        "max_flank_direct_repeat": max_rep,
        "nascent_peptide": nascent,
    }


def main() -> None:
    cache = pillar_cache("p2_inserts_splicing_bypass")
    hit_fa = cache / "p2_hit_contigs.fa"
    hit_tsv = cache / "p2_hit_table.tsv"
    if not hit_fa.exists() or not hit_tsv.exists():
        raise SystemExit(f"Missing {hit_fa} or {hit_tsv}; run audit_p2_stream_runs.py first.")

    print("Loading harvested hit contigs...", flush=True)
    hit_contigs = load_fasta(hit_fa)
    print(f"Loaded {len(hit_contigs)} contigs from {hit_fa.name}", flush=True)

    print("Building uninterrupted relative CDS database...", flush=True)
    rel_meta, rel_faa = build_uninterrupted_relatives(hit_contigs, hit_tsv, cache)
    n_cap_rel = sum(1 for r in rel_meta.values() if r["fam"] == "cap")
    n_dec_rel = sum(1 for r in rel_meta.values() if r["fam"] == "dec")
    print(f"Uninterrupted relatives: {len(rel_meta)} (cap={n_cap_rel}, dec={n_dec_rel})", flush=True)

    # Compute codon-usage baseline (-1 nt = 3rd codon position of preceding AA) across ALL uninterrupted relatives
    codon_3rd_by_aa: dict[str, Counter] = defaultdict(Counter)
    codon_counts_all: Counter = Counter()
    for r in rel_meta.values():
        d = r["dna"]
        for i in range(0, len(d) - 2, 3):
            c = d[i:i+3]
            if c in CODON_TABLE:
                aa = CODON_TABLE[c]
                if aa != "*":
                    codon_3rd_by_aa[aa][c[2].replace("T", "U")] += 1
                    codon_counts_all[c] += 1
    codon_u_prob_by_aa = {
        aa: round(cnt["U"] / sum(cnt.values()), 4)
        for aa, cnt in codon_3rd_by_aa.items() if sum(cnt.values()) > 0
    }

    # Run diamond blastx against uninterrupted relatives to pair every contig with its nearest relative!
    rel_dmnd = cache / "p2_uninterrupted_rels"
    subprocess.run(["diamond", "makedb", "--in", str(rel_faa), "-d", str(rel_dmnd), "--quiet"], check=True)
    pair_tsv = cache / "p2_vs_rels.tsv"
    subprocess.run([
        "diamond", "blastx",
        "-d", str(rel_dmnd.with_suffix(".dmnd")),
        "-q", str(hit_fa),
        "-o", str(pair_tsv),
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qframe",
        "--evalue", "1e-5",
        "--max-target-seqs", "8",
        "--sensitive",
        "--threads", "4",
        "--block-size", "0.4",
        "--quiet",
    ], check=True)

    # Choose best uninterrupted relative per (contig, fam) by summed HSP bitscore on the same strand
    best_pair: dict[tuple[str, str], tuple[float, str, int, float]] = {}
    hsp_scores: dict[tuple[str, str, str, int], float] = defaultdict(float)
    hsp_pids: dict[tuple[str, str, str, int], list[tuple[float, int]]] = defaultdict(list)
    with pair_tsv.open("r", encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 11:
                continue
            qid, sid = p[0], p[1]
            if sid not in rel_meta or qid not in hit_contigs:
                continue
            # Exclude self-match!
            if rel_meta[sid]["qid"] == qid:
                continue
            fam = rel_meta[sid]["fam"]
            pid, ln, bs, qf = float(p[2]), int(p[3]), float(p[9]), int(p[10])
            strand = 1 if qf > 0 else -1
            key = (qid, fam, sid, strand)
            hsp_scores[key] += bs
            hsp_pids[key].append((pid, ln))

    for (qid, fam, sid, strand), sc in hsp_scores.items():
        avg_pid = sum(x * y for x, y in hsp_pids[(qid, fam, sid, strand)]) / max(1, sum(y for _, y in hsp_pids[(qid, fam, sid, strand)]))
        cur = best_pair.get((qid, fam))
        if cur is None or sc > cur[0]:
            best_pair[(qid, fam)] = (sc, sid, strand, avg_pid)

    print(f"Paired {len(best_pair)} (contig, family) instances with nearest uninterrupted relative.", flush=True)

    # Align every pair frame-agnostically
    all_events: list[dict[str, Any]] = []
    # Also track per-(fam, ref_col) extra-residue frequency across relatives? We can check against our rel_meta!
    for (qid, fam), (sc, sid, strand, avg_pid) in sorted(best_pair.items()):
        if sc < 60:
            continue
        hdr, q_raw = hit_contigs[qid]
        run = qid.split("_")[0]
        q_dna = q_raw if strand == 1 else revcomp(q_raw)
        rm = rel_meta[sid]
        evs = align_contig_to_relative(q_dna, rm["dna"], rm["aa"], k=4)
        for ev in evs:
            ev["qid"] = qid
            ev["run"] = run
            ev["fam"] = fam
            ev["strand"] = "+" if strand == 1 else "-"
            ev["contig_len"] = len(q_raw)
            ev["nearest_rel"] = sid
            ev["rel_run"] = rm["run"]
            ev["rel_avg_pid"] = round(avg_pid, 2)
            ev["pair_bitscore"] = round(sc, 1)
            ev["q_dna_oriented_len"] = len(q_dna)
            # Store compact reference to run mechanism tests on unique (fam, left_ext_seq, flank_l_aa, flank_r_aa)
            all_events.append(ev)

    strict_events = [e for e in all_events if e["comb_flank_id"] >= 0.75]
    print(f"Recovered {len(all_events)} candidate events (>=60 score, >=6 aa flanks); {len(strict_events)} strict (>=75% flank identity).", flush=True)

    # Count by (dr_aa, dq_nt) and by left_ext_len!
    by_dr_dq = Counter((e["dr_aa"], e["dq_nt"]) for e in strict_events)
    print("Strict events by (dr_aa, dq_nt):", sorted(by_dr_dq.items()))
    by_ext = Counter(e["left_ext_len"] for e in strict_events)
    print("Strict events by left_ext_len (1-codon-replaced view):", sorted(by_ext.items()))

    # Deduplicate strict events into unique insert loci for ViennaRNA folding & summary
    # Key: (fam, flank_l_aa[-6:], q_gap, flank_r_aa[:6])
    unique_map: dict[tuple, dict[str, Any]] = {}
    unique_runs: dict[tuple, set[str]] = defaultdict(set)
    unique_qids: dict[tuple, list[str]] = defaultdict(list)
    for e in strict_events:
        uk = (e["fam"], e["flank_l_aa"][-6:], e["q_gap"], e["flank_r_aa"][:6])
        unique_runs[uk].add(e["run"])
        unique_qids[uk].append(e["qid"])
        if uk not in unique_map or e["contig_len"] > unique_map[uk]["contig_len"]:
            unique_map[uk] = e

    print(f"Unique strict insert loci: {len(unique_map)}", flush=True)

    # Run mechanism tests (3C + 3D) on every unique strict locus (and cap if huge at 400 prioritizing >=8 nt, 5 nt, 3-nt stop)
    # Sort so all 8+, 9, 10, 11, 15, 16, 6, 7, 12..18 are always included, then 5, 4, 3-stop
    def mech_priority(kv):
        e = kv[1]
        l_ext = e["left_ext_len"]
        dq = e["dq_nt"]
        is_long = 0 if (dq >= 8 or l_ext >= 8) else (1 if (dq in (5, 6, 7) or l_ext in (5, 6, 7)) else 2)
        return (is_long, -e["contig_len"], e["qid"])

    rng = random.Random(RNG_SEED)
    sorted_u = sorted(unique_map.items(), key=mech_priority)
    mech_results: dict[str, dict[str, Any]] = {}
    n_mech_target = min(len(sorted_u), 250)
    print(f"Running ViennaRNA BHB + bypassing tests ({N_SHUFFLES} dinuc shuffles each) on {n_mech_target} unique strict loci...", flush=True)
    for idx, (uk, e) in enumerate(sorted_u[:n_mech_target]):
        qid = e["qid"]
        _, q_raw = hit_contigs[qid]
        q_dna = q_raw if e["strand"] == "+" else revcomp(q_raw)
        rm = rel_meta[e["nearest_rel"]]
        res = analyze_splicing_and_bypass(q_dna, rm["dna"], e, rng)
        e["mech_tested"] = True
        e["n_runs"] = len(unique_runs[uk])
        e["runs_list"] = sorted(unique_runs[uk])
        e["n_contigs"] = len(unique_qids[uk])
        mech_key = f"{qid}:{e['q_start_nt']}-{e['q_end_nt']}"
        mech_results[mech_key] = {**e, "mechanisms": res}
        if (idx + 1) % 25 == 0 or idx + 1 == n_mech_target:
            print(f"  Mechanisms {idx+1}/{n_mech_target}", flush=True)

    # Mark untested if >250
    for uk, e in sorted_u[n_mech_target:]:
        e["mech_tested"] = False
        e["n_runs"] = len(unique_runs[uk])
        e["runs_list"] = sorted(unique_runs[uk])
        e["n_contigs"] = len(unique_qids[uk])

    # Export compact data/p2_insert_contigs.fa (unique insert contigs + top uninterrupted sisters, < 5 MB!)
    out_fa = DATA_DIR / "p2_insert_contigs.fa"
    fa_qids: dict[str, str] = {}  # qid -> role tag
    for _, e in sorted_u:
        fa_qids[e["qid"]] = f"insert_{e['fam']}_dr{e['dr_aa']}_dq{e['dq_nt']}_ext{e['left_ext_len']}"
        rel_qid = rel_meta[e["nearest_rel"]]["qid"]
        if rel_qid not in fa_qids:
            fa_qids[rel_qid] = f"sister_{e['fam']}"
    # Enforce < 4.5 MB cap
    written_bytes = 0
    written_n = 0
    with out_fa.open("w", encoding="utf-8") as fh:
        # Insert contigs first, then sisters
        for qid, role in sorted(fa_qids.items(), key=lambda kv: (0 if kv[1].startswith("insert_") else 1, -len(hit_contigs[kv[0]][1]))):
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

    # Export data/p2_insert_sites.tsv
    out_tsv = DATA_DIR / "p2_insert_sites.tsv"
    tsv_cols = [
        "qid", "run", "fam", "strand", "contig_len", "nearest_rel", "rel_run", "rel_avg_pid",
        "r_start_aa", "r_end_aa", "dr_aa", "q_start_nt", "q_end_nt", "dq_nt", "delta_nt",
        "mod3", "delta_mod3", "q_gap", "r_gap_aa", "r_gap_dna", "starts_with_stop",
        "has_inframe_stop", "stop_codon_start", "plus4_nt", "prec_nt_q", "prec_nt_r",
        "left_aa", "left_cod_q", "left_ext_len", "left_ext_seq", "left_ext_replaced_aa",
        "left_ext_prec_nt_q", "left_ext_prec_nt_r", "right_aa", "flank_l_aa", "flank_r_aa",
        "comb_flank_id", "l_match", "r_match", "downstream_after_id", "downstream_before_id",
        "comp_indel_150nt", "comp_desc", "max_homopolymer", "n_runs", "n_contigs",
    ]
    with out_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=tsv_cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for e in strict_events:
            row = dict(e)
            uk = (e["fam"], e["flank_l_aa"][-6:], e["q_gap"], e["flank_r_aa"][:6])
            row["n_runs"] = len(unique_runs[uk])
            row["n_contigs"] = len(unique_qids[uk])
            w.writerow(row)

    # --- Summarize Statistics (3A, 3B, 3C, 3D) on UNIQUE STRICT LOCI ---
    u_list = [e for _, e in sorted_u]

    def summarize_u_avoidance(sub: list[dict[str, Any]], use_ext: bool = False) -> dict[str, Any]:
        if not sub:
            return {"n": 0}
        pk = "left_ext_prec_nt_q" if use_ext else "prec_nt_q"
        rk = "left_ext_prec_nt_r" if use_ext else "prec_nt_r"
        aa_k = "left_ext_replaced_aa" if use_ext else "r_gap_aa"
        obs_u = sum(1 for e in sub if to_rna(e[pk]) == "U")
        exp_sis_u = sum(1 for e in sub if to_rna(e[rk]) == "U")
        # Codon-usage expected U given preceding AA
        exp_cod_u = 0.0
        n_cod = 0
        for e in sub:
            # Preceding AA is left_aa if not use_ext else r_aa before left_aa (approx use left_aa if dr_aa==1)
            paa = e["left_aa"]
            if paa in codon_u_prob_by_aa and (not use_ext or e["dr_aa"] == 1):
                exp_cod_u += codon_u_prob_by_aa[paa]
                n_cod += 1
        # Binomial test vs sister observed fraction & vs codon-usage expected fraction
        sis_p = exp_sis_u / len(sub)
        p_vs_sis = float(stats.binomtest(obs_u, len(sub), sis_p).pvalue) if 0 < sis_p < 1 else 1.0
        cod_p = exp_cod_u / n_cod if n_cod else 0.0
        p_vs_cod = float(stats.binomtest(obs_u, len(sub), cod_p).pvalue) if 0 < cod_p < 1 else 1.0
        # +4 context after stop
        plus4 = Counter(to_rna(e["plus4_nt"]) for e in sub if e["starts_with_stop"] and e["plus4_nt"])
        rep_aa = Counter(e[aa_k] for e in sub)
        prec_dist = Counter(to_rna(e[pk]) for e in sub)
        sis_prec_dist = Counter(to_rna(e[rk]) for e in sub)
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
            "prec_nt_dist": dict(sorted(prec_dist.items())),
            "sister_prec_nt_dist": dict(sorted(sis_prec_dist.items())),
            "replaced_aa_dist": dict(rep_aa.most_common(12)),
            "plus4_after_stop": dict(sorted(plus4.items())),
            "starts_with_stop": sum(1 for e in sub if e["starts_with_stop"]),
            "has_inframe_stop": sum(1 for e in sub if e["has_inframe_stop"]),
            "stop_types": dict(Counter(to_rna(e["stop_codon_start"]) for e in sub if e["stop_codon_start"])),
        }

    # Group by both raw dq_nt (for dr_aa==1) and left_ext_len (for dr_aa in (0,1))
    len_buckets_raw = {}
    for L in (4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16):
        sub_all = [e for e in u_list if e["dq_nt"] == L]
        sub_dr1 = [e for e in u_list if e["dr_aa"] == 1 and e["dq_nt"] == L]
        sub_ext = [e for e in u_list if e["dr_aa"] in (0, 1) and e["left_ext_len"] == L]
        if sub_all or sub_ext:
            len_buckets_raw[str(L)] = {
                "raw_all": summarize_u_avoidance(sub_all, use_ext=False),
                "raw_dr1_only": summarize_u_avoidance(sub_dr1, use_ext=False),
                "codon_replaced_view": summarize_u_avoidance(sub_ext, use_ext=True),
            }

    # Compare 5-nt vs 9-nt U avoidance directly (Fisher exact)
    def fish(a_u, a_n, b_u, b_n):
        if a_n == 0 or b_n == 0:
            return None
        _, p = stats.fisher_exact([[a_u, a_n - a_u], [b_u, b_n - b_u]])
        return round(float(p), 5)

    u5 = len_buckets_raw.get("5", {}).get("codon_replaced_view", {})
    u9 = len_buckets_raw.get("9", {}).get("codon_replaced_view", {})
    u5_raw = len_buckets_raw.get("5", {}).get("raw_all", {})
    u9_raw = len_buckets_raw.get("9", {}).get("raw_all", {})

    # Reading-frame paradox summary (3A)
    frame_summary = {}
    for key_lbl, fn in [
        ("mod3_eq_0_ext", lambda e: e["left_ext_len"] in (9, 12, 15)),
        ("mod3_ne_0_ext_8_10_11_16", lambda e: e["left_ext_len"] in (8, 10, 11, 16)),
        ("5nt_raw", lambda e: e["dq_nt"] == 5),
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
        frame_summary[key_lbl] = {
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

    # Mechanism tests summary (3C + 3D)
    m_list = list(mech_results.values())
    m_long = [x for x in m_list if x["left_ext_len"] >= 8 or x["dq_nt"] >= 8]
    m_short = [x for x in m_list if x["left_ext_len"] == 5 or x["dq_nt"] == 5]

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
        return {
            "n": len(sub),
            "splicing": {
                "n_exact_restore_1_60": sum(1 for x in sub if x["mechanisms"]["n_exact_restore"] > 0),
                "n_guag_exact_restore": sum(1 for x in sub if x["mechanisms"]["n_guag_exact_restore"] > 0),
                "n_cons_restore": sum(1 for x in sub if x["mechanisms"]["n_cons_restore"] > 0),
                "n_bhb_strict": sum(1 for x in sub if x["mechanisms"]["bhb_strict"] is not None),
                "n_bhb_relaxed": sum(1 for x in sub if x["mechanisms"]["bhb_relaxed"] is not None),
                "mean_bhb_shuf_strict_rate": round(float(np.mean([x["mechanisms"]["bhb_shuf_strict_rate"] for x in sub if x["mechanisms"]["bhb_shuf_strict_rate"] is not None])), 4) if any(x["mechanisms"]["bhb_shuf_strict_rate"] is not None for x in sub) else None,
                "mean_bhb_shuf_relaxed_rate": round(float(np.mean([x["mechanisms"]["bhb_shuf_relaxed_rate"] for x in sub if x["mechanisms"]["bhb_shuf_relaxed_rate"] is not None])), 4) if any(x["mechanisms"]["bhb_shuf_relaxed_rate"] is not None for x in sub) else None,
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

    # Check exact seed loci (ERR3281027_59508, SRR35384741_214819, SRR29948366_660856)
    seed_loci = [
        {k: v for k, v in x.items() if k != "mechanisms"} | {"mechanisms": {
            "n_exact_restore": x["mechanisms"]["n_exact_restore"],
            "bhb_strict": x["mechanisms"]["bhb_strict"] is not None,
            "bhb_relaxed": x["mechanisms"]["bhb_relaxed"],
            "bhb_ddg": x["mechanisms"]["bhb_ddg"],
            "fold_q30_mfe": x["mechanisms"]["fold_q30"]["mfe"],
            "fold_q30_z": x["mechanisms"]["fold_q30"]["z"],
            "fold_r30_mfe": x["mechanisms"]["fold_r30"]["mfe"],
            "fold_r30_z": x["mechanisms"]["fold_r30"]["z"],
            "bypass_q_ins": x["mechanisms"]["bypass_q_ins"],
            "bypass_q_plus6": x["mechanisms"]["bypass_q_plus6"],
            "unpairedness": x["mechanisms"]["unpairedness"],
            "nascent_peptide": x["mechanisms"]["nascent_peptide"],
        }}
        for x in m_list
        if x["qid"] in ("ERR3281027_59508", "SRR35384741_214819", "SRR29948366_660856")
    ]

    # Load metadata summary + stream stats to integrate cleanly into results JSON
    stream_stats_path = cache / "p2_stream_stats.json"
    stream_stats = json.loads(stream_stats_path.read_text(encoding="utf-8")) if stream_stats_path.exists() else []

    out_json = RESULTS_DIR / "p2_inserts_splicing_bypass.json"
    payload = {
        "pillar": "p2_inserts_splicing_bypass",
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
            "n_cap_relatives": n_cap_rel,
            "n_dec_relatives": n_dec_rel,
            "n_paired_contig_family": len(best_pair),
            "n_candidate_events_6aa": len(all_events),
            "n_strict_events_75pct": len(strict_events),
            "n_unique_strict_loci": len(unique_map),
            "n_mech_tested": len(mech_results),
            "counts_by_dr_dq_strict": {f"dr{k[0]}_dq{k[1]}": v for k, v in sorted(by_dr_dq.items())},
            "counts_by_left_ext_len_strict": {str(k): v for k, v in sorted(by_ext.items())},
            "insert_contigs_fa_bytes": written_bytes,
            "insert_contigs_fa_n": written_n,
        },
        "seed_loci_detail": seed_loci,
        "test_3a_reading_frame_paradox": frame_summary,
        "test_3b_u_avoidance_and_aa_replacement": {
            "by_length": len_buckets_raw,
            "fisher_5_vs_9_ext": fish(u5.get("obs_U", 0), u5.get("n", 0), u9.get("obs_U", 0), u9.get("n", 0)),
            "fisher_5_vs_9_raw": fish(u5_raw.get("obs_U", 0), u5_raw.get("n", 0), u9_raw.get("obs_U", 0), u9_raw.get("n", 0)),
            "codon_usage_u_prob_by_aa": codon_u_prob_by_aa,
        },
        "test_3c_3d_mechanisms": {
            "all_tested": summarize_mech(m_list),
            "long_ge8nt": summarize_mech(m_long),
            "short_5nt": summarize_mech(m_short),
        },
        "per_locus_mechanisms_sample": [
            {k: v for k, v in x.items() if k not in ("upstream_20aa",)}
            for x in m_list[:100]
        ],
    }
    # Sanitize NaN/Inf just in case
    out_json.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"Wrote {out_fa.name} ({out_fa.stat().st_size} B, {written_n} seqs), {out_tsv.name} ({out_tsv.stat().st_size} B), {out_json.name} ({out_json.stat().st_size} B)", flush=True)


if __name__ == "__main__":
    main()
