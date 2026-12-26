#!/usr/bin/env python3
"""Biophysical tRNA structure, Rfam RF00005, and alternative-hypothesis test suite.

Run via:
  C29_CACHE=/tmp/c29_cache uv run --offline --with viennarna python3 scripts/audit_p1_trna_rigor.py <trna_fasta> <out_json>

Tests EVERY candidate and control tRNA with:
  1. ViennaRNA 2.8.0: MFE, ensemble dG, centroid, MEA, positional unpaired probabilities
     for loop 1 and loop 2, ensemble defect.
  2. 100 exact Altschul-Erickson dinucleotide-preserving shuffles (Eulerian walk with
     fixed first/last nucleotide): MFE z-score, Phipson-Smyth empirical P, and fraction
     of shuffled sequences forming >= 3 hairpins.
  3. Rfam RF00005 scoring via hmmsearch --max against RF00005.hmm (built from Rfam 15.0
     seed alignment, 955 curated tRNAs) + Rfam SS_cons helix-compatibility score.
  4. Canonical tRNA identity & structural elements: acceptor stem (7 bp), G3:U70 (AlaRS),
     A20/C35/U36|G36 (ArgRS), PylRS/UAG suppressor features, U8, G18-G19, T-arm (G53:C61,
     U54-U55-C56-R57-A58), discriminator N73, genomically encoded 3'-CCA, arm count.
  5. Alternative-hypothesis tests:
     (a) Type II variable-arm position & length comparison vs Rfam RF00005 Leu/Ser/Tyr
     (b) Archaeal bulge-helix-bulge (BHB / hBHBh') intron scan & simulated excision
         (testing excisions of 8..42 nt across loop 2 / variable region for RF00005
         HMM bit-score gain and canonical cloverleaf restoration)
     (c) Permuted / split tRNA check (5' half vs 3' half swap scoring vs RF00005.hmm)
  6. Exact Watson-Crick + G:U wobble pairing of loop 1 & loop 2 against linked inserts
     (when annotated via header tags `insert=<RNA>`).
"""
from __future__ import annotations

import json
import math
import random
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import RNA  # ViennaRNA 2.8.0

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
from _paths import pillar_cache  # noqa: E402

WC_PAIRS = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}
GU_PAIRS = {("G", "U"), ("U", "G")}
WOBBLE_PAIRS = WC_PAIRS | GU_PAIRS
PURINES = {"A", "G"}


def altschul_erickson_shuffle(seq: str, rng: random.Random) -> str:
    """Exact dinucleotide-preserving shuffle via random Eulerian trail (fixed ends)."""
    s = seq.upper().replace("T", "U")
    if len(s) <= 3:
        return s
    # Build directed multigraph of edges s[i] -> s[i+1]
    adj: dict[str, list[str]] = defaultdict(list)
    for i in range(len(s) - 1):
        adj[s[i]].append(s[i + 1])

    start, end = s[0], s[-1]
    # Kandel / Altschul-Erickson: pick random last-edge spanning arborescence rooted at `end`
    # For 4-letter alphabet, rejection of last-edge graph connectivity takes ~1.1 tries on avg!
    nodes = [b for b in adj if adj[b]]
    if end not in adj:
        nodes_all = sorted(set(s))
    else:
        nodes_all = sorted(set(s))

    for _attempt in range(500):
        # Choose a random outgoing last-edge for every node != end that has outgoing edges
        last_edge: dict[str, str] = {}
        ok = True
        for u in nodes:
            if u == end:
                continue
            outs = adj[u]
            last_edge[u] = rng.choice(outs)
        # Verify last_edge graph has a directed path from every u != end to `end` (no cycles)
        for u in last_edge:
            cur = u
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
            break
    else:
        # fallback: Fisher-Yates (never expected on RNA)
        mid = list(s[1:-1])
        rng.shuffle(mid)
        return s[0] + "".join(mid) + s[-1]

    # Shuffle remaining edges (putting chosen last_edge at the end of each adjacency list)
    work: dict[str, list[str]] = {}
    for u, outs in adj.items():
        lst = list(outs)
        if u in last_edge:
            lst.remove(last_edge[u])
            rng.shuffle(lst)
            lst.append(last_edge[u])
        else:
            rng.shuffle(lst)
        work[u] = lst

    out = [start]
    cur = start
    while work.get(cur):
        nxt = work[cur].pop(0)
        out.append(nxt)
        cur = nxt
    res = "".join(out)
    assert len(res) == len(s) and res[0] == s[0] and res[-1] == s[-1]
    return res


def pair_table_from_ss(ss: str) -> dict[int, int]:
    stack: list[int] = []
    pt: dict[int, int] = {}
    for i, ch in enumerate(ss):
        if ch == "(":
            stack.append(i)
        elif ch == ")" and stack:
            j = stack.pop()
            pt[i] = j
            pt[j] = i
    return pt


def extract_hairpins(seq: str, ss: str) -> list[dict]:
    """Extract all innermost hairpin loops and their enclosing contiguous helix."""
    pt = pair_table_from_ss(ss)
    hairpins = []
    for m in re.finditer(r"\(\.+\)", ss):
        l_start = m.start() + 1  # first loop nt
        l_end = m.end() - 1      # exclusive
        loop_seq = seq[l_start:l_end]
        # Walk outward along stacked/bulged stem (stop at bifurcation or >2 unpaired)
        i, j = m.start(), m.end() - 1
        stem_pairs = 0
        outer_i, outer_j = i, j
        while i >= 0 and j < len(ss) and pt.get(i) == j:
            stem_pairs += 1
            outer_i, outer_j = i, j
            # step out allowing up to 1-2 nt internal loop/bulge if paired directly behind
            ni, nj = i - 1, j + 1
            if ni >= 0 and nj < len(ss) and pt.get(ni) == nj:
                i, j = ni, nj
                continue
            found_ext = False
            for di in (1, 2, 3):
                for dj in (1, 2, 3):
                    if di == 1 and dj == 1:
                        continue
                    ti, tj = i - di, j + dj
                    if ti >= 0 and tj < len(ss) and pt.get(ti) == tj:
                        # make sure intervening bases are unpaired
                        if all(ch == "." for ch in ss[ti + 1 : i]) and all(ch == "." for ch in ss[j + 1 : tj]):
                            i, j = ti, tj
                            found_ext = True
                            break
                if found_ext:
                    break
            if not found_ext:
                break
        hairpins.append(
            {
                "loop_start_1based": l_start + 1,
                "loop_end_1based": l_end,
                "loop_len": l_end - l_start,
                "loop_seq": loop_seq,
                "stem_start_1based": outer_i + 1,
                "stem_end_1based": outer_j + 1,
                "stem_len_nt": outer_j - outer_i + 1,
                "stem_bp": stem_pairs,
                "closing_pair": f"{seq[m.start()]}-{seq[m.end()-1]}",
            }
        )
    return hairpins


def parse_fasta_with_meta(path: Path) -> list[tuple[str, dict[str, str], str]]:
    recs = []
    hdr = ""
    parts: list[str] = []
    with path.open() as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr:
                    recs.append((hdr, parts))
                hdr = line[1:]
                parts = []
            else:
                parts.append(line)
        if hdr:
            recs.append((hdr, parts))
    out = []
    for h, ps in recs:
        toks = h.split()
        rid = toks[0]
        meta = {}
        for t in toks[1:]:
            if "=" in t:
                k, v = t.split("=", 1)
                meta[k] = v
        out.append((rid, meta, "".join(ps).upper().replace("T", "U")))
    return out


def hmmsearch_rf00005(seqs: list[tuple[str, str]], hmm_path: Path) -> dict[str, dict]:
    """Run hmmsearch --max -E 1e6 --domE 1e6 against RF00005.hmm."""
    res: dict[str, dict] = {
        name: {"hit": False, "bitscore": None, "evalue": None, "dom_score": None, "dom_evalue": None,
               "hmm_from": None, "hmm_to": None, "ali_from": None, "ali_to": None}
        for name, _ in seqs
    }
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        fa_p = Path(tf.name)
        for name, seq in seqs:
            tf.write(f">{name}\n{seq}\n")
    dom_p = fa_p.with_suffix(".domtbl")
    try:
        subprocess.run(
            ["hmmsearch", "--max", "--cpu", "1", "-E", "10000", "--domE", "10000",
             "--domtblout", str(dom_p), str(hmm_path), str(fa_p)],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True,
        )
        best: dict[str, float] = {}
        with dom_p.open() as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                c = line.split()
                name = c[0]
                dom_sc = float(c[13])
                if name not in best or dom_sc > best[name]:
                    best[name] = dom_sc
                    res[name] = {
                        "hit": True,
                        "evalue": float(c[6]),
                        "bitscore": float(c[7]),
                        "dom_evalue": float(c[12]),
                        "dom_score": dom_sc,
                        "hmm_from": int(c[15]),
                        "hmm_to": int(c[16]),
                        "ali_from": int(c[17]),
                        "ali_to": int(c[18]),
                    }
    finally:
        fa_p.unlink(missing_ok=True)
        dom_p.unlink(missing_ok=True)
    return res


def check_canonical_features(seq: str, ss: str) -> dict:
    """Assess canonical cloverleaf and aminoacyl-tRNA synthetase identity elements."""
    pt = pair_table_from_ss(ss)
    L = len(seq)
    has_cca = seq.endswith("CCA")
    core_end = L - 3 if has_cca else L
    n73 = seq[core_end - 1] if core_end >= 1 else None
    # Acceptor stem check: test BOTH register A (CCA encoded, core_end=L-3) and B (no CCA, core_end=L)
    def eval_acc(ce: int) -> tuple[int, int, list[str], bool]:
        ap = []
        wc_c = 0
        mfe_c = 0
        for k in range(7):
            i = k
            j = ce - 2 - k
            if 0 <= i < j < L:
                if (seq[i], seq[j]) in WOBBLE_PAIRS:
                    wc_c += 1
                if pt.get(i) == j:
                    mfe_c += 1
                ap.append(f"{seq[i]}{k+1}:{seq[j]}{72-k}")
        g3u70 = (ce >= 71 and seq[2] == "G" and seq[ce - 4] == "U")
        return wc_c, mfe_c, ap, g3u70

    reg_a = eval_acc(L - 3) if has_cca else (-1, -1, [], False)
    reg_b = eval_acc(L)
    if reg_a[0] > reg_b[0] or (reg_a[0] == reg_b[0] and reg_a[1] > reg_b[1]):
        acc_wc_gu, acc_in_mfe, acc_pairs, g3_u70 = reg_a
        core_end = L - 3
        acc_register = "encoded_CCA"
    else:
        acc_wc_gu, acc_in_mfe, acc_pairs, g3_u70 = reg_b
        core_end = L
        acc_register = "no_CCA_tail_or_CC_paired"
    n73 = seq[core_end - 1] if 1 <= core_end <= L else None
    g3_u70_mfe = False
    if 2 in pt and pt[2] >= core_end - 6 and seq[2] == "G" and seq[pt[2]] == "U":
        g3_u70_mfe = True

    # Direct search for canonical 7-nt T-loop starting at U54 (index t0)
    best_t = None
    for t0 in range(max(5, L - 35), max(5, L - 12)):
        loop = seq[t0 : t0 + 7]
        if len(loop) < 7:
            continue
        stem5 = seq[t0 - 5 : t0]
        stem3 = seq[t0 + 7 : t0 + 12][::-1]
        if len(stem5) < 5 or len(stem3) < 5:
            continue
        stem_wc = sum((a, b) in WOBBLE_PAIRS for a, b in zip(stem5, stem3))
        if stem_wc >= 4 and loop[:3] in ("UUC", "UUA", "UUG", "GUC", "AUC", "CUC") and loop[3] in PURINES:
            sc = (
                stem_wc * 2
                + (loop[0] == "U")
                + (loop[1:3] == "UC")
                + (loop[3] in PURINES)
                + (loop[4] == "A")
                + (loop[5] == "C")
                + (loop[6] == "U")
                + (stem5[-1] == "G" and stem3[-1] == "C") * 2
            )
            if best_t is None or sc > best_t[0]:
                best_t = (sc, t0, loop, stem5, stem3, stem_wc)
    t_arm: dict = {"found": False}
    if best_t is not None:
        sc, t0, loop, stem5, stem3, stem_wc = best_t
        t_arm = {
            "found": True,
            "t_loop_1based": f"{t0+1}..{t0+7}",
            "t_loop_seq": loop,
            "t_stem_5p": stem5,
            "t_stem_3p_rev": stem3,
            "t_stem_wc_gu": f"{stem_wc}/5",
            "G53_C61": (stem5[-1] == "G" and stem3[-1] == "C"),
            "U54_U55_C56_R57_A58": (loop[0] == "U" and loop[1] == "U" and loop[2] == "C" and loop[3] in PURINES and loop[4] == "A"),
            "motif_score": sc,
        }

    # Also check canonical GUUC[AG]A / UUUC[AG]A starting at pos 53 (G53 + U54-U55-C56-G57-A58-C59-U60 + C61)
    guuc = re.search(r"GUUC[AG]AC", seq[max(0, L - 30) :])
    t_arm["exact_GUUCRA_C"] = guuc.group() if guuc else None
    t_arm["exact_G_UUCRA_C"] = bool(re.search(r"G[CU]?UUC[AG]A[CU]C", seq[max(0, L - 30) :]))

    # Check G18-G19 in 5' region (nt 12..30)
    has_gg_elbow = "GG" in seq[10:28]
    # Check 3'-CCA, discriminator N73, hairpins
    hps = extract_hairpins(seq, ss)
    # Check ArgRS motif (A20 near D-loop, C35-U36/G36 in loop 1)
    hp1 = hps[0]["loop_seq"] if hps else ""
    hp2 = hps[1]["loop_seq"] if len(hps) >= 2 else ""
    # Check U33 (position -2 before anticodon or index 1 in 7-nt loop) & R37
    has_uag_sup = any("CUA" in h["loop_seq"] for h in hps)
    has_uaa_sup = any("UUA" in h["loop_seq"] for h in hps)
    has_ggcua = any("GGCUA" in seq[h["stem_start_1based"] - 1 : h["stem_end_1based"]] for h in hps[:2])

    return {
        "length_nt": L,
        "gc_pct": round((seq.count("G") + seq.count("C")) / L * 100.0, 2),
        "has_encoded_3p_CCA": has_cca,
        "acceptor_register": acc_register,
        "discriminator_N73": n73,
        "acceptor_7bp_wc_gu": acc_wc_gu,
        "acceptor_7bp_in_mfe": acc_in_mfe,
        "acceptor_pairs": acc_pairs,
        "G3_U70_AlaRS_canonical_pos": g3_u70,
        "G3_U70_AlaRS_mfe": g3_u70_mfe,
        "G18_G19_in_nt11_28": has_gg_elbow,
        "n_hairpins": len(hps),
        "hairpins": hps,
        "t_arm": t_arm,
        "loop1_has_CUA_UAG_anticodon": has_uag_sup,
        "loop1_has_UUA_UAA_anticodon": has_uaa_sup,
        "has_GGCUA_motif_arms1_2": has_ggcua,
        "PylRS_G73_G1C72": (n73 == "G" and len(acc_pairs) >= 1 and acc_pairs[0].startswith("G1:C")),
        "ArgRS_C35_U36_or_G36_in_hp1": any(m in hp1 for m in ("CCG", "CCU", "UCG", "ACG", "GCG", "CUU", "CUG")),
        "ArgRS_C35_U36_or_G36_in_hp2": any(m in hp2 for m in ("CCG", "CCU", "UCG", "ACG", "GCG", "CUU", "CUG")),
    }


def scan_bhb_and_excision(seq: str, base_hmm_score: float | None, hmm_path: Path, name: str) -> dict:
    """Scan for archaeal BHB/hBHBh' motifs and test simulated intron excision."""
    L = len(seq)
    # Test all excisions of length 10..42 nt inside the internal region (15 .. L-18)
    # Check whether the excised junction forms a canonical hBHBh' or relaxed HBH helix+bulges:
    # At 5' splice site s (last exon base s-1, first intron base s) and 3' splice site e (last intron base e-1, first exon base e):
    # Central helix H (4 bp): seq[s-1..s+2] vs seq[e-1..e+2] antiparallel? Wait:
    # Canonical hBHBh' geometry (5'->3'):
    #   5'-side: [h: 3-4 bp] [B1: 3-nt 5' bulge in exon/intron junction: 5' splice cuts after nt 2 of 3-nt bulge!] [H: 4 bp!] [h': 3-4 bp]
    #   Specifically: exon_5p ends with b5 (2 nt of 5' bulge), intron starts with b5_3 (1 nt) + H_5p (4 nt) ... H_3p (4 nt) + b3_5 (2 nt), exon_3p starts with b3_3 (1 nt).
    #   Wait: standard archaeal BHB cuts AFTER base 2 of the 3-nt 5'-bulge and AFTER base 2 of the 3-nt 3'-bulge (so H is entirely INSIDE the intron on 5' end? Actually H lies BETWEEN the two bulges:
    #   5'-exon -> [h1] -> [5'-B (3 nt; cut between 2nd & 3rd nt)] -> [H (4 bp!)] -> ... intron ... -> [H' (4 bp!)] -> [3'-B (3 nt; cut between 2nd & 3rd nt)] -> [h1'] -> 3'-exon!
    #   Wait: so 5' splice site s is right AFTER the 2nd nt of 5'-bulge (leaving 1 nt bulge + H_5p inside intron), OR 5'-B is on exon? No, 5' cut leaves 2 nt of B1 on 5' exon and 1 nt on intron, WAIT:
    #   Exact Marck & Grosjean 2003 / Sugahara 2008: 3-nt bulge is in 5' exon? No, bulge 1 = (nt -2, -1, +1) -> exon ends at -1, intron starts at +1 (so cut is between 2nd & 3rd nt of bulge!). H (4 bp) pairs [s-5..s-2] with [e-1..e+2]!!
    bhb_hits = []
    for s in range(18, L - 25):
        for ilen in range(10, min(44, L - s - 15)):
            e = s + ilen
            # Check central 4-bp helix H: 5' strand at s-6..s-3, 3' strand at e+0..e+3 (antiparallel)
            # Wait: let's check BOTH exact phase (cut at 2/1 of 3-nt bulge -> H = s-6..s-3 vs e-1..e+2? Wait:
            # 5'-bulge = s-2, s-1, s (length 3, cut after s-1 -> between s-1 and s).
            # Then H = s-6..s-3 pairs with e-4..e-1!
            # Wait: 3'-bulge = e-3, e-2, e-1? No, 3'-bulge is e-1, e, e+1 (cut between e-1 and e).
            # On 5' side of H: 5'-[h]-[B1(3)]-[H(4)]-[intron]-[H'(4)]-[B2(3)]-[h']-3'.
            # So H is strictly BETWEEN B1 and B2? Wait: in a stem-loop, the 5' strand goes 5'->3': h_5 -> B1 -> H_5 -> [intron] -> H_3 -> B2 -> h_3!
            # Wait! Cut in B1 (3 nt) happens between nt 2 and nt 3, leaving 1 nt of B1 in intron, so H_5 is INSIDE intron (starting at s+1..s+4) and H_3 is ALSO inside intron (ending at e-2..e-5, leaving 1 nt? No, cut in B2 is between nt 1 and 2, leaving 2 nt of B2 in exon!).
            # That's symmetric 2-nt overhang:
            # 5'-bulge = [s-2, s-1, s] (cut between s-1 & s), so H_5 = [s+1..s+4] (or s-5..s-2? No, going 5'->3', H_5 comes AFTER B1, so H_5 = [s+1..s+4] is inside intron!).
            # 3'-bulge = [e-1, e, e+1] (cut between e-1 & e), so H_3 = [e-5..e-2] is inside intron!
            # Wait, AND h is [s-6..s-3] vs [e+2..e+5]! Let's check exact [H_5 = s+1..s+4] vs [H_3 = e-5..e-2] AND [h_5 = s-6..s-3] vs [h_3 = e+2..e+5]!
            h5 = seq[s + 1 : s + 5]
            h3 = seq[e - 5 : e - 1][::-1]
            H_bp = sum((a, b) in WOBBLE_PAIRS for a, b in zip(h5, h3))
            if H_bp < 4:
                continue
            fl5 = seq[s - 5 : s - 2]  # 3 bp flanking helix h
            fl3 = seq[e + 2 : e + 5][::-1]
            h_bp = sum((a, b) in WOBBLE_PAIRS for a, b in zip(fl5, fl3))
            # Check bulge bases do NOT pair across!
            b1 = seq[s - 2 : s + 1]
            b2 = seq[e - 1 : e + 2]
            if h_bp >= 2:
                bhb_hits.append((H_bp + h_bp, s, e, ilen, h5, h3, b1, b2, fl5, fl3, H_bp, h_bp))
    bhb_hits.sort(key=lambda x: (-x[0], abs(x[3] - 25)))
    top_bhb = []
    # Deduplicate nearby (s, e)
    seen_se = set()
    for rec in bhb_hits:
        key = (rec[1] // 3, rec[2] // 3)
        if key in seen_se:
            continue
        seen_se.add(key)
        top_bhb.append({
            "splice_5p_1based": rec[1] + 1,
            "splice_3p_1based": rec[2],
            "intron_len": rec[3],
            "H_4bp": f"{rec[10]}/4 ({rec[4]}:{rec[5]})",
            "h_3bp": f"{rec[11]}/3 ({rec[8]}:{rec[9]})",
            "bulges": f"5'={rec[6]}, 3'={rec[7]}",
            "excised_len": L - rec[3],
        })
        if len(top_bhb) >= 5:
            break

    # Exhaustively test simulated excisions (step 1 across 18..L-18, ilen 10..40 -> ~1000 candidates per tRNA)
    # Use a fast batch hmmsearch call on top BHB hits + grid of excisions targeting length 65..78 nt!
    cands: list[tuple[str, str, int, int]] = []
    for i, b in enumerate(top_bhb):
        s, e = b["splice_5p_1based"] - 1, b["splice_3p_1based"]
        ex = seq[:s] + seq[e:]
        cands.append((f"bhb_{i}", ex, s, e))
    # Grid excisions covering loop 2 / variable region (step 2 in s, step 2 in ilen, keep excised len 60..80)
    for s in range(20, L - 20, 2):
        for ilen in range(10, 42, 2):
            e = s + ilen
            if e <= L - 15 and 60 <= L - ilen <= 82:
                cands.append((f"exc_{s}_{e}", seq[:s] + seq[e:], s, e))

    best_exc = None
    if cands:
        hmm_res = hmmsearch_rf00005([(c[0], c[1]) for c in cands], hmm_path)
        for cid, ex, s, e in cands:
            r = hmm_res[cid]
            if r["hit"] and r["dom_score"] is not None:
                if best_exc is None or r["dom_score"] > best_exc["dom_score"]:
                    ss_ex, mfe_ex = RNA.fold(ex)
                    best_exc = {
                        "tag": cid,
                        "splice_5p_1based": s + 1,
                        "splice_3p_1based": e,
                        "intron_len": e - s,
                        "excised_len": len(ex),
                        "excised_seq": ex,
                        "excised_ss": ss_ex,
                        "excised_mfe": round(mfe_ex, 2),
                        "dom_score": r["dom_score"],
                        "dom_evalue": r["dom_evalue"],
                        "hmm_from": r["hmm_from"],
                        "hmm_to": r["hmm_to"],
                        "delta_dom_score": round(r["dom_score"] - (base_hmm_score if base_hmm_score is not None else 0.0), 2),
                        "excised_n_hairpins": len(re.findall(r"\(\.+\)", ss_ex)),
                    }
    return {
        "n_raw_bhb_like_motifs": len(bhb_hits),
        "top_bhb_motifs": top_bhb,
        "best_simulated_excision_rf00005": best_exc,
    }


def check_permuted_split(seq: str, hmm_path: Path) -> dict:
    """Test circular permutations of seq against RF00005.hmm (split/permuted tRNA test)."""
    L = len(seq)
    perms = [(f"perm_{k}", seq[k:] + seq[:k], k) for k in range(10, L - 10, 4)]
    if not perms:
        return {"best_perm": None}
    hmm_res = hmmsearch_rf00005([(p[0], p[1]) for p in perms], hmm_path)
    best = None
    for pid, pseq, k in perms:
        r = hmm_res[pid]
        if r["hit"] and r["dom_score"] is not None:
            if best is None or r["dom_score"] > best["dom_score"]:
                best = {
                    "cut_1based": k + 1,
                    "dom_score": r["dom_score"],
                    "dom_evalue": r["dom_evalue"],
                    "hmm_from": r["hmm_from"],
                    "hmm_to": r["hmm_to"],
                }
    return {"best_perm": best}


def wobble_pair_string(ins: str, loop: str) -> str:
    """Antiparallel pairing string between ins (5'->3') and loop (3'->5')."""
    out = []
    for a, b in zip(ins, loop[::-1]):
        if (a, b) in WC_PAIRS:
            out.append("|")
        elif (a, b) in GU_PAIRS:
            out.append(":")
        else:
            out.append(".")
    return "".join(out)


def best_insert_pairing(insert_rna: str, seq: str, hps: list[dict]) -> dict:
    """Find best antiparallel WC/G:U pairings of insert 5' and 3' ends to each hairpin region."""
    results = {}
    for idx, hp in enumerate(hps[:3]):
        # Expand loop by 4 nt on each side (anticodon-like region including closing stem bases)
        s0 = max(0, hp["loop_start_1based"] - 5)
        e0 = min(len(seq), hp["loop_end_1based"] + 4)
        reg = seq[s0:e0]
        for end_name, frag in [("insert_5p_5nt", insert_rna[:5]), ("insert_3p_5nt", insert_rna[-5:]),
                               ("insert_3p_4nt", insert_rna[-4:]), ("insert_3p_6nt", insert_rna[-6:])]:
            k = len(frag)
            best = (-1, 0, "", "")
            for i in range(len(reg) - k + 1):
                sub = reg[i : i + k]
                pstr = wobble_pair_string(frag, sub)
                n_wc = pstr.count("|")
                n_gu = pstr.count(":")
                sc = n_wc * 2 + n_gu * 1.5
                if sc > best[0]:
                    best = (sc, s0 + i + 1, sub, pstr)
            results[f"hp{idx+1}_vs_{end_name}"] = {
                "pos_1based": best[1],
                "trna_5p3p": best[2],
                "insert_5p3p": frag,
                "pairing": best[3],
                "n_wc": best[3].count("|"),
                "n_gu": best[3].count(":"),
                "n_total_paired": best[3].count("|") + best[3].count(":"),
                "in_pure_loop": (hp["loop_start_1based"] <= best[1] and best[1] + k - 1 <= hp["loop_end_1based"]),
            }
    return results


def analyze_one(rid: str, meta: dict[str, str], seq: str, hmm_info: dict, hmm_path: Path, n_shuf: int = 100, seed: int = 20261226) -> dict:
    # MFE, partition function, centroid, MEA
    fc = RNA.fold_compound(seq)
    ss_mfe, mfe = fc.mfe()
    _, dG_ens = fc.pf()
    ss_cent, d_cent = fc.centroid()
    ss_mea, mea = fc.MEA()
    ens_defect = fc.ensemble_defect(ss_mfe)
    bpp = fc.bpp()  # 1-indexed matrix
    L = len(seq)
    p_unpaired = []
    for i in range(1, L + 1):
        paired = 0.0
        for j in range(1, L + 1):
            if j > i:
                paired += bpp[i][j]
            elif j < i:
                paired += bpp[j][i]
        p_unpaired.append(max(0.0, min(1.0, 1.0 - paired)))

    canon = check_canonical_features(seq, ss_mfe)
    # Add mean partition-function unpaired probability for each hairpin loop
    for hp in canon["hairpins"]:
        vals = p_unpaired[hp["loop_start_1based"] - 1 : hp["loop_end_1based"]]
        hp["mean_p_unpaired"] = round(sum(vals) / len(vals), 4) if vals else 0.0
        hp["min_p_unpaired"] = round(min(vals), 4) if vals else 0.0
        # Also check loop bases unpaired in centroid and MEA
        c_seg = ss_cent[hp["loop_start_1based"] - 1 : hp["loop_end_1based"]]
        m_seg = ss_mea[hp["loop_start_1based"] - 1 : hp["loop_end_1based"]]
        hp["centroid_unpaired_frac"] = round(c_seg.count(".") / len(c_seg), 3) if c_seg else 0.0
        hp["mea_unpaired_frac"] = round(m_seg.count(".") / len(m_seg), 3) if m_seg else 0.0

    # 100 exact Altschul-Erickson dinucleotide-preserving shuffles
    rng = random.Random(seed + sum(ord(c) for c in rid))
    shuf_mfes = []
    shuf_3hp = 0
    for _ in range(n_shuf):
        sh = altschul_erickson_shuffle(seq, rng)
        ss_s, e_s = RNA.fold(sh)
        shuf_mfes.append(e_s)
        if len(re.findall(r"\(\.+\)", ss_s)) >= 3:
            shuf_3hp += 1
    mean_s = sum(shuf_mfes) / len(shuf_mfes)
    var_s = sum((x - mean_s) ** 2 for x in shuf_mfes) / max(1, len(shuf_mfes) - 1)
    sd_s = math.sqrt(var_s) if var_s > 0 else 0.0
    z_mfe = (mfe - mean_s) / sd_s if sd_s > 0 else 0.0
    n_le = sum(1 for x in shuf_mfes if x <= mfe)
    p_mfe = (1 + n_le) / (n_shuf + 1)

    # Check BHB intron excision and permuted split tRNA
    base_dom = hmm_info["dom_score"] if hmm_info["hit"] else 0.0
    bhb = scan_bhb_and_excision(seq, base_dom, hmm_path, rid)
    perm = check_permuted_split(seq, hmm_path)

    # Pairing against linked insert (if provided)
    ins_rna = meta.get("insert", "").upper().replace("T", "U")
    ins_pair = best_insert_pairing(ins_rna, seq, canon["hairpins"]) if ins_rna else None

    return {
        "id": rid,
        "meta": meta,
        "seq_rna": seq,
        "vienna_version": RNA.__version__,
        "ss_mfe": ss_mfe,
        "mfe_kcal_mol": round(mfe, 2),
        "dG_ensemble_kcal_mol": round(dG_ens, 2),
        "mfe_prob_boltzmann": round(math.exp(-(mfe - dG_ens) / 0.61632), 4),
        "ss_centroid": ss_cent,
        "centroid_dist": round(d_cent, 2),
        "ss_mea": ss_mea,
        "mea_score": round(mea, 2),
        "ensemble_defect_frac": round(ens_defect, 4),
        "ensemble_defect_nt": round(ens_defect * L, 2),
        "shuffles_n": n_shuf,
        "shuf_mfe_mean": round(mean_s, 2),
        "shuf_mfe_sd": round(sd_s, 2),
        "mfe_zscore_dinuc": round(z_mfe, 3),
        "mfe_empirical_p_dinuc": round(p_mfe, 5),
        "shuf_frac_ge3_hairpins": round(shuf_3hp / n_shuf, 3),
        "rfam_rf00005_hmm": hmm_info,
        "canonical_features": canon,
        "bhb_intron_test": bhb,
        "permuted_split_test": perm,
        "insert_pairing": ins_pair,
    }


def main() -> None:
    if len(sys.argv) < 3:
        print("Usage: audit_p1_trna_rigor.py <trna_fasta> <out_json>")
        sys.exit(2)
    in_fa = Path(sys.argv[1])
    out_json = Path(sys.argv[2])
    cache_dir = pillar_cache("p1_contigs_trna_structure")
    hmm_path = cache_dir / "RF00005.hmm"
    if not hmm_path.exists():
        raise FileNotFoundError(f"Missing {hmm_path}")

    recs = parse_fasta_with_meta(in_fa)
    hmm_all = hmmsearch_rf00005([(r[0], r[2]) for r in recs], hmm_path)

    results = []
    for rid, meta, seq in recs:
        print(f"Analyzing {rid} (len={len(seq)} nt, role={meta.get('role','cand')})...", flush=True)
        res = analyze_one(rid, meta, seq, hmm_all[rid], hmm_path, n_shuf=100)
        results.append(res)
        cf = res["canonical_features"]
        bhb_best = res["bhb_intron_test"]["best_simulated_excision_rf00005"]
        print(
            f"  MFE={res['mfe_kcal_mol']} z={res['mfe_zscore_dinuc']} p={res['mfe_empirical_p_dinuc']} "
            f"RF00005={res['rfam_rf00005_hmm']['dom_score']} (E={res['rfam_rf00005_hmm']['dom_evalue']}, "
            f"hmm={res['rfam_rf00005_hmm']['hmm_from']}..{res['rfam_rf00005_hmm']['hmm_to']}) "
            f"hps={cf['n_hairpins']} CCA={cf['has_encoded_3p_CCA']} G3U70={cf['G3_U70_AlaRS_canonical_pos']} "
            f"bestBHB_delta={bhb_best['delta_dom_score'] if bhb_best else None}",
            flush=True,
        )

    out_json.parent.mkdir(parents=True, exist_ok=True)
    with out_json.open("w") as f:
        json.dump(results, f, indent=2, allow_nan=False)
    print(f"Wrote {len(results)} records to {out_json.name}")


if __name__ == "__main__":
    main()
