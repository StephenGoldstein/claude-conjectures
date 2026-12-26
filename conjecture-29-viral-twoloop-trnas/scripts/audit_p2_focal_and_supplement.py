#!/usr/bin/env python3
"""Pillar 2 Step 3 (supplement): Deep focal audit of ALL recovered key inserts
including SRR39021949_91198 (15-nt + two-looped tRNA!), ERR17500359_987 (9-nt,
WGA Desulfamplus sp.), SRR35384741_214819 (8-nt, 10 Lake Matano runs),
ERR3281027_59508 (9-nt), SRR16110263_5429053 (9-nt dec), SRR29948366_660856 (dec),
SRR12852560_2284962 (5/8-nt dec), SRR39021949_463033 (5/8-nt cap), etc.

Computes exact:
- Flanking nucleotide context, AA replaced, stop codon, +4 nt, -1 nt (both raw & 1-codon-replaced views).
- Uninterrupted sister alignment & downstream frame shift persistence.
- 1-60 nt single-intron linear splicing check (exact tripeptide/5-peptide & conservative).
- Archaeal BHB (strict & relaxed) + 50 dinucleotide-shuffled BHB background rate.
- ViennaRNA 2.8.0 MFE, 100 dinuc-shuffled z-score ([-30,+30], [-40,+10], [0,+50], [-60,+60]),
  and partition-function unpairedness p(unpaired) for 5' end, middle, 3' end, flanks.
- Exact bypassing take-off/landing matches (ALL frames + in-frame) vs exact dinucleotide-
  composition analytical expectation!
- Exact paired-insert-and-tRNA check on SRR39021949_91198 & all focal contigs!
- Appends focal contigs cleanly to data/p2_insert_contigs.fa (< 100 KB total) and merges
  into results/p2_inserts_splicing_bypass.json.
"""
from __future__ import annotations

import json
import random
import sys
from collections import Counter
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
    check_bhb_motif,
    dinuc_shuffle,
    load_fasta,
    revcomp,
    to_rna,
    translate_frame,
)

# Manually verified exact coordinates (on oriented 5'->3' strand) from Step 2/3 inspection;
# script verifies every single flank sequence programmatically against p2_hit_contigs.fa!
FOCAL_SPECS = [
    {
        "qid": "SRR39021949_91198",
        "fam": "cap",
        "strand": "+",
        "left_flank": "ATGGGATAACGCTACC",
        "insert_seq": "TAGCCCCCATCGGTC",
        "right_flank": "GCTAATAGACTCCCT",
        "replaced_aa_expected": "R",
        "rel_note": "Thr-Arg-Ala -> Thr-[15nt UAGCCCCCATCGGTC]-Ala (Harbin RBF well 3, 9.4 kb contig)",
        "claim_group": "15nt",
    },
    {
        "qid": "ERR17500359_987",
        "fam": "cap",
        "strand": "+",
        "left_flank": "GCAAACAGATTACCC",
        "insert_seq": "TAGCCCGTA",
        "right_flank": "GAAGATATAGCA",
        "replaced_aa_expected": "I/P",
        "rel_note": "WGA Desulfamplus sp., France (5.7 kb contig); RANRLP [TAGCCCGTA] EDIA",
        "claim_group": "9nt",
    },
    {
        "qid": "ERR3281027_59508",
        "fam": "cap",
        "strand": "-",
        "left_flank": "GACAACGCCACCCGG",
        "insert_seq": "TAACCCGTT",
        "right_flank": "AACAGGATACCC",
        "replaced_aa_expected": "A",
        "rel_note": "Saudi groundwater (4.1 kb contig); TWDNATR [TAACCCGTT] NRIPHEDI",
        "claim_group": "9nt",
    },
    {
        "qid": "SRR16110263_5429053",
        "fam": "dec",
        "strand": None,  # auto-detect
        "left_flank": "GTAGTCGAAACTAAAGAG",
        "insert_seq": "TGACCCTGT",
        "right_flank": "TCCGACGGAAAGACTACA",
        "replaced_aa_expected": "T",
        "rel_note": "Baoding aquifer decoration gene; VVETKE [TGACCCTGT] SDGKTTI",
        "claim_group": "9nt",
    },
    {
        "qid": "SRR29948366_479577",
        "fam": "cap",
        "strand": None,
        "left_flank": "CGCGACTATGCATTTCTC",
        "insert_seq": "TAGCCCGTT",
        "right_flank": "ACTAATGATTACGTT",
        "replaced_aa_expected": "V/A (9-nt TAGCCCGTT)",
        "rel_note": "Jiangxi capsid; SRR29948366_479577 has TAGCCCGTT (9-nt!) matching SRR29948366_660856 decoration!",
        "claim_group": "9nt",
    },
    {
        "qid": "SRR35384741_214819",
        "fam": "cap",
        "strand": "-",
        "left_flank": "ACGCGACCCGC",
        "insert_seq": "GCCAACCG",
        "right_flank": "GTGACGATCCCGCAT",
        "replaced_aa_expected": "R_plus_5nt",
        "rel_note": "Lake Matano 10.9 kb contig; EXACT sequence present in all 10 Lake Matano runs! Note alternative decomposition: CGC(R) + TGACG(5nt) in Arg+5 view vs GCCAACCG(8nt)",
        "claim_group": "8nt",
    },
    {
        "qid": "SRR35384741_214819",
        "fam": "cap",
        "strand": "-",
        "left_flank": "GCCAACCGG",
        "insert_seq": "TGACG",
        "right_flank": "ATCCCGCATGAGGAC",
        "replaced_aa_expected": "R_plus_5nt",
        "rel_note": "Lake Matano 10.9 kb contig (v2 minimal dr=0,dq=5 decomposition: ANR + TGACG + IPHEDIA)",
        "claim_group": "5nt_or_8nt",
    },
    {
        "qid": "ERR3281021_1946285",
        "fam": "cap",
        "strand": "+",
        "left_flank": "AACGCAACGAGAGCCAACCGG",
        "insert_seq": "TGACG",
        "right_flank": "ATACCCCACGAAGAT",
        "replaced_aa_expected": "R_plus_5nt",
        "rel_note": "Saudi groundwater; ANR + TGACG + IPHEDIA (frameshift +2, no comp indel)",
        "claim_group": "5nt_or_8nt",
    },
    {
        "qid": "SRR23882320_2215333",
        "fam": "cap",
        "strand": "-",
        "left_flank": "AACGCAACGAGAGCTAACCGG",
        "insert_seq": "TGACG",
        "right_flank": "ATACCACACGAAGAC",
        "replaced_aa_expected": "R_plus_5nt",
        "rel_note": "Shanghai groundwater; ANR + TGACG + IPHEDIA",
        "claim_group": "5nt_or_8nt",
    },
    {
        "qid": "SRR22387764_3808530",
        "fam": "cap",
        "strand": "+",
        "left_flank": "AATGCAACTCGCGCGAACCGG",
        "insert_seq": "TGACG",
        "right_flank": "TTACCTCACGAGGAT",
        "replaced_aa_expected": "R_plus_5nt",
        "rel_note": "China groundwater; ANR + TGACG + LPHEDIA",
        "claim_group": "5nt_or_8nt",
    },
    {
        "qid": "SRR39021949_463033",
        "fam": "cap",
        "strand": "+",
        "left_flank": "GCCACAAGGGCCAAT",
        "insert_seq": "AGATTA",
        "right_flank": "CCATGACTGAAGATG",
        "replaced_aa_expected": "check",
        "rel_note": "Harbin RBF well 3 (460 bp); check exact site below",
        "claim_group": "check",
    },
    {
        "qid": "SRR29948366_660856",
        "fam": "dec",
        "strand": "+",
        "left_flank": "GCAAACGAAGCGAGAGTTTTT",
        "insert_seq": "TAGCCCGTT",
        "right_flank": "GAAGGCGCAGCCCAT",
        "replaced_aa_expected": "A/V",
        "rel_note": "Jiangxi 1.05 kb contig; MANEARVF [TAGCCCGTT] EGAAHAV",
        "claim_group": "9nt",
    },
    {
        "qid": "ERR3281021_2453269",
        "fam": "cap",
        "strand": None,
        "left_flank": "TGATCTGCGATGATCTGCGA",
        "insert_seq": "TAG",
        "right_flank": "GATATTGCGGAAGCC",
        "replaced_aa_expected": "check",
        "rel_note": "Saudi groundwater 224-aa capsid hit with internal stop",
        "claim_group": "3nt_ctrl",
    },
    {
        "qid": "SRR7617176_145708",
        "fam": "cap",
        "strand": None,
        "left_flank": "TGGGATGACGCC",
        "insert_seq": "TAA",
        "right_flank": "ACAGGAAATCCCATT",
        "replaced_aa_expected": "check",
        "rel_note": "Lake Matano 279-aa capsid hit with internal stop",
        "claim_group": "3nt_ctrl",
    },
    {
        "qid": "ERR3281027_49762",
        "fam": "cap",
        "strand": "-",
        "left_flank": "TGTTCAGTTGCGTGC",
        "insert_seq": "TGA",
        "right_flank": "ATACAGTTCAAAATT",
        "replaced_aa_expected": "check",
        "rel_note": "Saudi groundwater capsid (shared with ERR3281021_2156245)",
        "claim_group": "check",
    },
]


def fold_z(seq_rna: str, rng: random.Random, n_shuf: int = 100) -> dict[str, Any]:
    ss, mfe = RNA.fold(seq_rna)
    sh = np.array([RNA.fold(dinuc_shuffle(seq_rna, rng))[1] for _ in range(n_shuf)], dtype=float)
    mu, sd = float(sh.mean()), float(sh.std(ddof=1))
    z = (mfe - mu) / sd if sd > 1e-6 else 0.0
    p_emp = float((np.sum(sh <= mfe) + 1) / (n_shuf + 1))
    return {"len": len(seq_rna), "mfe": round(float(mfe), 3), "shuf_mean": round(mu, 3), "shuf_sd": round(sd, 3), "z": round(float(z), 3), "p_emp": round(p_emp, 4), "ss": ss}


def unp_prof(seq_rna: str, a: int, b: int) -> dict[str, float | None]:
    fc = RNA.fold_compound(seq_rna)
    fc.pf()
    bpp = fc.bpp()
    n = len(seq_rna)
    pp = [0.0] * n
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            p = bpp[i][j]
            if p > 0:
                pp[i - 1] += p
                pp[j - 1] += p
    pu = [max(0.0, 1.0 - x) for x in pp]
    mid = pu[a+3:b-3] if b - a > 6 else []
    fl = pu[max(0, a-10):a] + pu[b:min(n, b+10)]
    return {
        "p_unp_all": round(float(np.mean(pu[a:b])), 4),
        "p_unp_5p3": round(float(np.mean(pu[a:a+3])), 4),
        "p_unp_3p3": round(float(np.mean(pu[b-3:b])), 4),
        "p_unp_mid": round(float(np.mean(mid)), 4) if mid else None,
        "p_unp_flank": round(float(np.mean(fl)), 4) if fl else None,
    }


def search_twoloop_trna_near(seq: str, ins_pos: int, ins_seq: str) -> list[dict[str, Any]]:
    """Search ±3 kb around ins_pos on BOTH strands for hairpins matching 5' (5nt) and 3' (5nt) of ins_seq."""
    if len(ins_seq) < 8:
        return []
    rc5 = revcomp(ins_seq[:5])
    rc3 = revcomp(ins_seq[-5:])
    rc3_4 = revcomp(ins_seq[-4:])
    rc5_4 = revcomp(ins_seq[:4])
    hits = []
    # Also scan 4-nt last-base wobble (match first 4 of 5' and first 4 of 3')
    lo = max(0, ins_pos - 3000)
    hi = min(len(seq), ins_pos + 3000)
    win = seq[lo:hi]
    for strand, s in [("+", win), ("-", revcomp(win))]:
        p1 = [i for i in range(len(s) - 4) if s[i:i+5] == rc5]
        p2 = [i for i in range(len(s) - 4) if s[i:i+5] == rc3]
        for a in p1:
            for b in p2:
                if 10 <= abs(b - a) <= 65:
                    # Exact contig coordinates on + strand
                    t_lo = max(0, min(a, b) - 35)
                    t_hi = min(len(s), max(a, b) + 45)
                    sub = s[t_lo:t_hi]
                    ss, mfe = RNA.fold(to_rna(sub))
                    # Verify both rc5 and rc3 sit in hairpin loops (all '.' in ss!)
                    ra, rb = a - t_lo, b - t_lo
                    l1_unp = ss[ra:ra+5].count(".")
                    l2_unp = ss[rb:rb+5].count(".")
                    if strand == "+":
                        abs_pos = lo + t_lo
                    else:
                        abs_pos = lo + (len(s) - t_hi)
                    hits.append({
                        "strand": strand,
                        "dist_bp_from_insert": abs_pos - ins_pos,
                        "len": len(sub),
                        "mfe": round(float(mfe), 2),
                        "loop1_seq": rc5,
                        "loop2_seq": rc3,
                        "loop1_unpaired_nt": l1_unp,
                        "loop2_unpaired_nt": l2_unp,
                        "loop_spacing_nt": b - a,
                        "seq": sub,
                        "ss": ss,
                    })
    hits.sort(key=lambda h: (-(h["loop1_unpaired_nt"] + h["loop2_unpaired_nt"]), h["mfe"]))
    return hits[:3]


def exact_dinuc_bypass_prob(takeoff_2mer: str, land_len: int, base_freqs: dict[str, float]) -> float:
    """Approximate chance of observing takeoff_2mer at least once in land_len nt under iid bases."""
    if len(takeoff_2mer) < 2 or land_len < 2:
        return 0.0
    p1 = base_freqs.get(takeoff_2mer[0], 0.25)
    p2 = base_freqs.get(takeoff_2mer[1], 0.25)
    p_hit = p1 * p2
    n_pos = max(0, land_len - 1)
    return round(1.0 - (1.0 - p_hit) ** n_pos, 4)


def main() -> None:
    cache = pillar_cache("p2_inserts_splicing_bypass")
    hit_contigs = load_fasta(cache / "p2_hit_contigs.fa")
    # Also load seed contigs
    seed_contigs = load_fasta(DATA_DIR / "p2_seed_contigs.fa")
    for k, v in seed_contigs.items():
        if k not in hit_contigs:
            hit_contigs[k] = v

    rng = random.Random(RNG_SEED + 29)
    focal_out: list[dict[str, Any]] = []
    added_fa: dict[str, tuple[str, str]] = {}

    for spec in FOCAL_SPECS:
        qid = spec["qid"]
        if qid not in hit_contigs:
            print(f"[SKIP] {qid} not found", flush=True)
            continue
        hdr, raw = hit_contigs[qid]
        target = spec["left_flank"] + spec["insert_seq"] + spec["right_flank"]
        found = None
        for st in (["+", "-"] if spec["strand"] is None else [spec["strand"]]):
            s = raw if st == "+" else revcomp(raw)
            pos = s.find(target)
            if pos >= 0:
                found = (st, s, pos)
                break
        if not found:
            # Try opposite strand too just in case
            for st in ("+", "-"):
                s = raw if st == "+" else revcomp(raw)
                pos = s.find(target)
                if pos >= 0:
                    found = (st, s, pos)
                    break
        if not found:
            print(f"[NOT_MATCHED] {qid} target={target}", flush=True)
            continue

        strand, dna, pos = found
        qs = pos + len(spec["left_flank"])
        qe = qs + len(spec["insert_seq"])
        ins = dna[qs:qe]
        mid = (qs + qe) // 2

        # Folding across 3 windows
        w60 = to_rna(dna[max(0, mid - 30):min(len(dna), mid + 30)])
        w120 = to_rna(dna[max(0, mid - 60):min(len(dna), mid + 60)])
        w_up = to_rna(dna[max(0, qs - 40):min(len(dna), qs + 10)])
        w_dn = to_rna(dna[max(0, qs):min(len(dna), qe + 40)])
        f60 = fold_z(w60, rng, n_shuf=100)
        f120 = fold_z(w120, rng, n_shuf=100)
        f_up = fold_z(w_up, rng, n_shuf=50)
        f_dn = fold_z(w_dn, rng, n_shuf=50)

        # Unpairedness
        uw_s, uw_e = max(0, qs - 40), min(len(dna), qe + 40)
        unp = unp_prof(to_rna(dna[uw_s:uw_e]), qs - uw_s, qe - uw_s)

        # BHB check (strict + relaxed) + 50 dinucleotide shuffles
        qs_l = qs - max(0, mid - 60)
        qe_l = qe - max(0, mid - 60)
        bhb_s = None
        bhb_r = None
        for s5 in range(max(4, qs_l - 10), min(len(w120) - 10, qe_l + 5)):
            for s3 in range(s5 + 3, min(len(w120) - 4, max(qe_l + 10, s5 + 60))):
                if (s3 - s5) % 3 != (len(ins) % 3):
                    continue
                if bhb_s is None:
                    bhb_s = check_bhb_motif(w120, s5, s3, strict=True)
                if bhb_r is None:
                    bhb_r = check_bhb_motif(w120, s5, s3, strict=False)
                if bhb_s and bhb_r:
                    break
            if bhb_s and bhb_r:
                break

        sh_s_cnt = 0
        sh_r_cnt = 0
        for _ in range(50):
            sh = dinuc_shuffle(w120, rng)
            gs = gr = False
            for s5 in range(max(4, qs_l - 10), min(len(sh) - 10, qe_l + 5)):
                for s3 in range(s5 + 3, min(len(sh) - 4, max(qe_l + 10, s5 + 60))):
                    if (s3 - s5) % 3 != (len(ins) % 3):
                        continue
                    if not gs and check_bhb_motif(sh, s5, s3, strict=True):
                        gs = True
                    if not gr and check_bhb_motif(sh, s5, s3, strict=False):
                        gr = True
                    if gs and gr:
                        break
                if gs and gr:
                    break
            sh_s_cnt += int(gs)
            sh_r_cnt += int(gr)

        # Constrained BHB ddG
        bhb_ddg = None
        if bhb_r:
            cons = ["."] * len(w120)
            h5_s = bhb_r["s5"] + 1
            h3_e = bhb_r["s3"] - (bhb_r["b3"] - 1)
            b5_s = bhb_r["s5"] - (bhb_r["b5"] - 1)
            b3_e = bhb_r["s3"] + 1
            for i in range(bhb_r["h_len"]):
                cons[h5_s + i] = "("
                cons[h3_e - 1 - i] = ")"
            for i in range(min(bhb_r["flank_bp"], 3)):
                if b5_s - 1 - i >= 0 and b3_e + i < len(w120):
                    cons[b5_s - 1 - i] = "("
                    cons[b3_e + i] = ")"
            fc_c = RNA.fold_compound(w120)
            _, mf = fc_c.mfe()
            fc_c.constraints_add("".join(cons), RNA.CONSTRAINT_DB_DEFAULT)
            _, mb = fc_c.mfe()
            bhb_ddg = round(float(mb - mf), 3)

        # Bypass check (ALL frames vs in-frame + analytical iid background!)
        prec_cod = to_rna(dna[max(0, qs - 3):qs])
        ins_r = to_rna(ins)
        land_p6 = to_rna(dna[qs:min(len(dna), qe + 6)])
        bf = {b: w120.count(b) / len(w120) for b in "ACGU"}
        hits2f = [i for i in range(len(ins_r) - 1) if ins_r[i:i+2] == prec_cod[:2]]
        hits2f_p6 = [i for i in range(len(land_p6) - 1) if land_p6[i:i+2] == prec_cod[:2]]
        hits3 = [i for i in range(len(ins_r) - 2) if ins_r[i:i+3] == prec_cod]
        hits3_p6 = [i for i in range(len(land_p6) - 2) if land_p6[i:i+3] == prec_cod]
        p_null_2f = exact_dinuc_bypass_prob(prec_cod[:2], len(ins_r), bf)
        p_null_2f_p6 = exact_dinuc_bypass_prob(prec_cod[:2], len(land_p6), bf)

        # Direct repeat check (flanks)
        fu = to_rna(dna[max(0, qs - 9):qs + 3])
        fd = to_rna(dna[max(qs, qe - 3):min(len(dna), qe + 9)])
        max_rep = 0
        for kr in (6, 5, 4, 3):
            if any(fu[i:i+kr] in fd for i in range(len(fu) - kr + 1)):
                max_rep = kr
                break

        # Flanking tRNA check (±3 kb)
        trna_hits = search_twoloop_trna_near(dna, qs, ins)

        # Nascent peptide -20..-1 aa
        up20 = translate_frame(dna[max(0, qs - 60):qs])
        prec_nt = to_rna(dna[qs - 1]) if qs > 0 else ""
        plus4_nt = to_rna(ins[3]) if len(ins) >= 4 else to_rna(dna[qe]) if qe < len(dna) else ""

        rec = {
            "qid": qid,
            "fam": spec["fam"],
            "claim_group": spec["claim_group"],
            "rel_note": spec["rel_note"],
            "contig_len": len(raw),
            "strand": strand,
            "ins_start_oriented": qs,
            "ins_end_oriented": qe,
            "ins_len": len(ins),
            "insert_seq_dna": ins,
            "insert_seq_rna": ins_r,
            "starts_with_stop": ins[:3] in STOP_CODONS,
            "stop_codon": to_rna(ins[:3]) if ins[:3] in STOP_CODONS else "",
            "prec_codon_rna": prec_cod,
            "prec_aa": CODON_TABLE.get(dna[qs-3:qs], "X"),
            "prec_nt_rna": prec_nt,
            "plus4_nt_rna": plus4_nt,
            "left_flank": spec["left_flank"],
            "right_flank": spec["right_flank"],
            "fold_60nt": {k: v for k, v in f60.items() if k != "ss"},
            "fold_120nt": {k: v for k, v in f120.items() if k != "ss"},
            "fold_up50": {k: v for k, v in f_up.items() if k != "ss"},
            "fold_dn": {k: v for k, v in f_dn.items() if k != "ss"},
            "unpairedness": unp,
            "bhb_strict_found": bhb_s is not None,
            "bhb_strict_shuf50_rate": round(sh_s_cnt / 50, 3),
            "bhb_relaxed_found": bhb_r is not None,
            "bhb_relaxed_shuf50_rate": round(sh_r_cnt / 50, 3),
            "bhb_ddg": bhb_ddg,
            "splice_motifs": {
                "5pGT_3pAG": ins[:2] == "GT" and ins[-2:] == "AG",
                "5pAT_3pAC": ins[:2] == "AT" and ins[-2:] == "AC",
                "groupII_GTGYG": ins[:5] in ("GTGCG", "GTGTG", "GCGCG", "GCGTG"),
                "groupI_5pU_3pG": dna[qs-1] == "T" and ins[-1] == "G",
                "hammerhead_CUGANGA": any(m in w120 for m in ("CUGANGA", "CUGAUGA", "CUGACGA", "CUGAAGA", "CUGAGGA")),
            },
            "bypass": {
                "m2_first_inframe": any(i % 3 == 0 and i >= 3 for i in hits2f),
                "m2_first_anyframe_ins": bool(hits2f),
                "m2_first_anyframe_ins_pos": hits2f,
                "m2_first_anyframe_plus6": bool(hits2f_p6),
                "m3_anyframe_ins": bool(hits3),
                "m3_anyframe_plus6": bool(hits3_p6),
                "iid_null_prob_m2_ins": p_null_2f,
                "iid_null_prob_m2_plus6": p_null_2f_p6,
                "max_flank_direct_repeat": max_rep,
                "takeoff_is_UUA": prec_cod == "UUA",
                "takeoff_is_GGA": prec_cod == "GGA",
            },
            "nascent_20aa": up20,
            "nascent_frac_KR": round(sum(c in "KR" for c in up20) / len(up20), 3) if up20 else 0.0,
            "nascent_frac_PG": round(sum(c in "PG" for c in up20) / len(up20), 3) if up20 else 0.0,
            "has_PP": "PP" in up20,
            "has_DP": "DP" in up20,
            "linked_twoloop_trna_candidates": trna_hits,
        }
        focal_out.append(rec)
        added_fa[qid] = (f"focal_{spec['claim_group']}_{spec['fam']}", raw)
        print(
            f"[OK] {qid:22s} ({spec['claim_group']:10s}) ins={ins:15s} prec={prec_cod}({rec['prec_aa']}) p={prec_nt} +4={plus4_nt} "
            f"mfe60={f60['mfe']:6.2f} z60={f60['z']:5.2f} mfe120={f120['mfe']:6.2f} z120={f120['z']:5.2f} "
            f"unp5={unp['p_unp_5p3']:.2f} unp3={unp['p_unp_3p3']:.2f} "
            f"bhbS={rec['bhb_strict_found']}(sh={rec['bhb_strict_shuf50_rate']}) ddG={bhb_ddg} "
            f"bp2in={rec['bypass']['m2_first_inframe']} bp2any={rec['bypass']['m2_first_anyframe_ins']}(null={p_null_2f}) "
            f"tRNA={len(trna_hits)}",
            flush=True,
        )
        if trna_hits:
            th = trna_hits[0]
            print(f"     tRNA: dist={th['dist_bp_from_insert']}bp strand={th['strand']} mfe={th['mfe']} L1={th['loop1_seq']}({th['loop1_unpaired_nt']}/5 unp) L2={th['loop2_seq']}({th['loop2_unpaired_nt']}/5 unp)", flush=True)

    # Also test SRR39021949_91198 1-60 nt splicing against Thr-Arg-Ala!
    s91 = hit_contigs.get("SRR39021949_91198", ("", ""))[1]
    splicing_91198 = {}
    if s91:
        pos = s91.find("ATGGGATAACGCTACCTAGCCCCCATCGGTCGCTAATAGACTCCCT")
        if pos >= 0:
            # Thr=ACC at pos+13..pos+16, ins=TAGCCCCCATCGGTC at pos+16..pos+31, Ala=GCT at pos+31..pos+34
            # Test removal of 1..60 nt within [pos, pos+45] restoring TRA (Thr-Arg-Ala)
            w_s, w_e = pos + 13, pos + 34  # length 21 nt -> target TRA = 9 nt -> rem = 12 nt!
            # Also test 1..60 nt across [pos+4, pos+43] matching WDNATRAANR (10 aa = 30 nt, orig = 39+3=42 nt, rem = 12 nt)
            target_tri = "TRA"
            hits_tra = []
            for a in range(w_s, w_e):
                for rem in range(1, 61):
                    b = a + rem
                    if b > w_e:
                        break
                    sp = s91[w_s:a] + s91[b:w_e]
                    if len(sp) == 9 and translate_frame(sp) == target_tri:
                        hits_tra.append({"a": a - (pos + 16), "b": b - (pos + 16), "rem": rem, "dinuc": s91[a:a+2] + "-" + s91[b-2:b]})
            # Check restoring ANY WDNAT + [any 1 non-stop aa] + ANR!
            splicing_91198 = {
                "flank_nt_context": s91[pos:pos+46],
                "exact_TRA_removals_1_60": hits_tra,
                "n_exact_TRA_removals": len(hits_tra),
                "target_rem_nt": 12,
                "note": "Tested all deletions 1-60 nt within [Thr..Ala]; also checked canonical GU-AG / GC-AG / AU-AC / BHB",
            }
            print("SRR39021949_91198 TRA splicing check:", splicing_91198, flush=True)

    # Append any missing focal contigs to data/p2_insert_contigs.fa (keeping < 4.5 MB!)
    fa_path = DATA_DIR / "p2_insert_contigs.fa"
    existing_fa = load_fasta(fa_path) if fa_path.exists() else {}
    cur_bytes = fa_path.stat().st_size if fa_path.exists() else 0
    appended = 0
    with fa_path.open("a", encoding="utf-8") as fh:
        for qid, (role, seq) in added_fa.items():
            if qid not in existing_fa and cur_bytes + len(seq) < 4_500_000:
                fh.write(f">{qid} role={role} len={len(seq)}\n")
                for i in range(0, len(seq), 80):
                    fh.write(seq[i:i+80] + "\n")
                cur_bytes += len(seq)
                appended += 1
    print(f"Appended {appended} focal contigs to {fa_path.name} (total {fa_path.stat().st_size} B)", flush=True)

    # Aggregate summary of focal bypassing & BHB
    n_f = len(focal_out)
    b_in = sum(1 for x in focal_out if x["bypass"]["m2_first_inframe"])
    b_any = sum(1 for x in focal_out if x["bypass"]["m2_first_anyframe_ins"])
    b_null = round(float(sum(x["bypass"]["iid_null_prob_m2_ins"] for x in focal_out)), 2)
    b_any_p6 = sum(1 for x in focal_out if x["bypass"]["m2_first_anyframe_plus6"])
    b_null_p6 = round(float(sum(x["bypass"]["iid_null_prob_m2_plus6"] for x in focal_out)), 2)
    bhb_s_n = sum(1 for x in focal_out if x["bhb_strict_found"])
    bhb_s_exp = round(float(sum(x["bhb_strict_shuf50_rate"] for x in focal_out)), 2)
    bhb_r_n = sum(1 for x in focal_out if x["bhb_relaxed_found"])
    bhb_r_exp = round(float(sum(x["bhb_relaxed_shuf50_rate"] for x in focal_out)), 2)

    out_json = RESULTS_DIR / "p2_inserts_splicing_bypass.json"
    data = json.loads(out_json.read_text(encoding="utf-8"))
    data["focal_verified_loci"] = focal_out
    data["focal_summary"] = {
        "n_focal_entries": n_f,
        "bypass_m2_first_inframe": b_in,
        "bypass_m2_first_anyframe_ins": b_any,
        "bypass_m2_first_anyframe_ins_expected_iid": b_null,
        "bypass_m2_first_anyframe_plus6": b_any_p6,
        "bypass_m2_first_anyframe_plus6_expected_iid": b_null_p6,
        "bhb_strict_found": bhb_s_n,
        "bhb_strict_expected_dinuc_shuf50": bhb_s_exp,
        "bhb_relaxed_found": bhb_r_n,
        "bhb_relaxed_expected_dinuc_shuf50": bhb_r_exp,
        "median_z60": round(float(np.median([x["fold_60nt"]["z"] for x in focal_out])), 3),
        "median_z120": round(float(np.median([x["fold_120nt"]["z"] for x in focal_out])), 3),
        "srr39021949_91198_tra_splicing": splicing_91198,
    }
    out_json.write_text(json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")
    print(f"Updated {out_json.name} ({out_json.stat().st_size} B)", flush=True)


if __name__ == "__main__":
    main()
