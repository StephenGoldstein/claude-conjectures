#!/usr/bin/env python3
"""Unified, deterministic paired-end RNA-seq repertoire audit of SRR2183469
(Common hippo adult female multi-tissue pool, PRJNA293689).

Performs five independent audits directly from raw deduplicated paired-end reads:
  1. H1 expression share across 4 loci (A93, CH2 start, P329Q, inflated J->CH1 dropout)
     + A93 pairwise linkage to J->CH2 vs HNG->CH2.
  2. Productive G1 (H2) ancestral CH1-less J->Hinge3->Hinge4->CH2 splicing & H1 CH3->M1 BCR splicing.
  3. De novo somatic neo-hinge J-junction insertions (both dedup-pair & non-redundant clone-collapsed,
     strictly excluding G9 intron retention CCCCTCCCAG/CCTCCCAG) across H1 vs CONV_IgG vs IgM.
  4. Full CDR3 length & odd/1-Cys enrichment across H1 vs CONV_IgG vs IgM.
  5. Zero-hop single-molecule physical 3-isotype FR2 (37/44/45/47) & FR2/CDR2 R/S SHM audit
     (combining clone-unique CDR3_5'<->FR2 and direct J->C<->FR2 pairs with zero assembly hops).

Inputs (via C111_CACHE or data/):
  - SRR2183469_strict_R1.fq, SRR2183469_strict_R2.fq
  - srr2183469_all_vh_pairs.tsv (from scripts/extract_all_vh_fr2.c on SRR2183469_ig_R1/R2.fq)
  - data/germline_vh_comparative.fna

Outputs:
  - results/srr2183469_repertoire_audit.json
  - data/zero_hop_3iso_clones.tsv
  - data/neohinge_clones.tsv
"""
import json
import os
import re
from collections import Counter, defaultdict
import numpy as np
from scipy.stats import binomtest, fisher_exact, mannwhitneyu
from _paths import DATA_DIR, RESULTS_DIR, resolve_file

RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
COD = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','AGT':'S','AGC':'S','CCT':'P','CCC':'P',
    'CCA':'P','CCG':'P','ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A',
    'GCA':'A','GCG':'A','TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGA':'*',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','AAT':'N','AAC':'N','AAA':'K','AAG':'K',
    'GAT':'D','GAC':'D','GAA':'E','GAG':'E','TGT':'C','TGC':'C','TGG':'W',
    'CGT':'R','CGC':'R','CGA':'R','CGG':'R','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}


def rc(s):
    return s.translate(RC)[::-1]


def trans(s, f=0):
    return "".join(COD.get(s[i:i+3], "X") for i in range(f, len(s) - 2, 3))


FAST_SEEDS = (
    "CCTGCGAGAC", "GTCTCGCAGG", "CCTGTGAGAC", "GTCTCACAGG", "CCCCTGAGCT", "AGCTCAGGGG",
    "CCTCCGTCAC", "GTGACGGAGG", "CCTCTGTCAC", "GTGACAGAGG", "CCTCCGCCAC", "GTGGCGGAGG",
    "CCTGCTTAGT", "ACTAAGCAGG", "CCTGCTTGGT", "ACCAAGCAGG", "CATGCTTGGT", "ACCAAGCATG",
    "CCTGCCTGGT", "ACCAGGCAGG", "CCTGCGTGGT", "ACCACGCAGG", "GGCCTCCAGG", "CCTGGAGGCC",
    "GGCCTCCCGG", "CCGGGAGGCC", "GCCCTCCCAG", "CTGGGAGGGC", "GTCTTCAGCT", "AGCTGAAGAC",
    "GTCACCTGCA", "TGCAGGTGAC", "GCCCCAGCTG", "CAGCTGGGGC", "CGAGCCCATC", "GATGGGCTCG",
    "CCCTGGTCTC", "GAGACCAGGG", "GAGACCAGCC", "GGCTGGTCTC", "GTCATCGCTT", "AAGCGATGAC",
    "TCTCCGGGTA", "TACCCGGAGA", "GAACTGCTCC", "GGAGCAGTTC", "CGACGCCCAG", "CTGGGCGTCG",
    "TGGGTCCGCC", "GGCGGACCCA", "TGGATCCGCC", "GGCGGATCCA", "TGGTTCCGCC", "GGCGGAACCA",
    "GTCACCGTCT", "AGACGGTGAC", "GTCTCCTCAG", "CTGAGGAGAC", "GTCTCCTCGG", "CCGAGGAGAC",
    "GAGCCCGTGA", "TCACGGGCTC", "GAACCCGTGA", "TCACGGGTTC", "GCCTCCACCC", "GGGTGGAGGC",
    "GAGCTCGACT", "AGTCGAGCTC", "GAGCTGGACG", "CGTCCAGCTC", "ACGTGAACGT", "ACGTTCACGT",
    "GGCTCCGGTG", "CACCGGAGCC", "GTCTTCATCT", "AGATGAAGAC", "TTCTACCCCA", "TGGGGTAGAA",
    "TGCCCCAGCT", "AGCTGGGGCA", "CCCAGCCCCT", "AGGGGCTGGG",
)

# Canonical IGHJ endings (both VTVSS/VTVAS/VTVPS and germline WGHGLRVFVST!)
RE_WG_J       = re.compile(r"TGGGG[ACGT]{4}GG[ACGT]")
RE_J_END      = re.compile(r"GT[CT]TC[CT](?:[CTGA][CTGA][ACGT]|ACA)G$")
RE_J_INS_FALL = re.compile(r"(GT[CT]TC[CT](?:[CTGA][CTGA][ACGT]|ACA))([ACGT]{3,57})G$")
RE_CH2_ACETP  = re.compile(r"CCTG[CT]GAGA[CT]C[CT]")
RE_CH2_APELL  = re.compile(r"CCCCTGAGCT[CG][CT]")
RE_CH1_START  = re.compile(r"CCTC[CT][GA]TCACGG|CCTCCGCCACGG")
RE_IGHM_START = re.compile(r"CGAGCCCATCCT[CA]CC")
RE_G1_HNG_ST  = re.compile(r"ACAAAATATGCCCCAGCTGC|AAAAAACATGCCCCAGCTGC|AGAGACCTCCATGCCCCAGC")
RE_G1_HNG_CH2 = re.compile(r"ATGCCCAGCCCCTGAGCTGCTCAG|ATGTCCAGCCCCTGAGCTGCTCAG")
RE_CDR3_AA    = re.compile(r"[YF][YF]C([A-Z]{3,38})WG[A-Z]G")

# Strict zero-false-positive FR2 core matchers (positions 36-49, requiring canonical G[KQR] at 42-43)
RE_YYC_BROAD = re.compile(r"[DEGN][STAGV][AGVLIMST][VAILMFT][YFHSW][YFHSW]C([A-Z]{4,})")
RE_FR2_A     = re.compile(r"W([A-Z])RQ[A-Z][PGAS]G([KQR])([A-Z])([A-Z])([EQDKH])([A-Z])")
RE_FR2_B     = re.compile(r"[APSTV][PGAS]G([KQR])([A-Z])([A-Z])([EQDKH])([A-Z])([LVIFMV])([GASCT])")
RE_FR2_C     = re.compile(r"^.{0,12}([KQR])([A-Z])([A-Z])([EQDKH])([A-Z])([LVIFMV])([GASCT]).{6,25}(?:RL[ST]I|RFT[IVLM]|R[VF][ST]I|YY[ANP][PDST]|TYY|AD[SA]V|AEK)")


def extract_fr2_core(seq):
    """Return (r37, r44, r45, r47, motif, pos43_nt, full_aa) on sense strand, or None."""
    for f in range(3):
        aa = trans(seq, f)
        if "*" in aa:
            continue
        m = RE_FR2_A.search(aa)
        if m:
            r37, r43, r44, r45, r46, r47 = m.groups()
            pos43 = f + (m.start() + 7) * 3
            return r37, r44, r45, r47, aa[m.start():min(len(aa), m.start() + 14)], pos43, aa
        m = RE_FR2_B.search(aa)
        if m:
            r43, r44, r45, r46, r47, r48, r49 = m.groups()
            pos43 = f + (m.start() + 3) * 3
            return "?", r44, r45, r47, aa[max(0, m.start() - 4):m.end()], pos43, aa
        m = RE_FR2_C.search(aa)
        if m:
            r43, r44, r45, r46, r47, r48, r49 = m.groups()
            pos43 = f + m.start(1) * 3
            return "?", r44, r45, r47, aa[m.start(1):m.start(1) + 7], pos43, aa
    return None


def is_g9_intron_ins(pre, ins=""):
    """Exclude unspliced G9/paralog intron retention ending in CCCCTCCCAG/CCTCCCAG/CCCCCCCCAG/CCCATCAG."""
    return (
        pre.endswith(("CCCCTCCCAG", "CCTCCCAG", "CCCATCAG", "CCCATTAG", "CCCTCCCAG", "CCCCCCCCAG"))
        or "CCCCTCCC" in ins
        or "CCTCCCA" in ins
        or "CCCCCCCC" in ins
    )


def parse_j_junction(pre):
    """Classify a J->C upstream sequence `pre` (immediately 5' of the constant exon start)
    into ('CLEAN', None), ('INS', ins_dna), or (None, None).

    Anchors to canonical IGHJ WGxG (33 bp coding + 1 bp splice G = 34 bp) whenever present
    so both WGQGLSVTVSS and germline WGHGLRVFVST (and tandem VTVSS+intron+VTVSS duplications)
    are called cleanly with zero false frameshifts or CDR3 hits.
    """
    if is_g9_intron_ins(pre):
        return None, None
    # 1. Preferred: WGxG-anchored exact J-end parsing (immune to WGHGLR / CDR3 false matches!)
    wg_hits = list(RE_WG_J.finditer(pre))
    if wg_hits:
        # Take the leftmost WGxG whose distance to end of pre is 34..96 bp (handles tandem dups!)
        for mw in wg_hits:
            rem = len(pre) - mw.start()
            if rem == 34 and pre.endswith("G"):
                return "CLEAN", None
            if 37 <= rem <= 96 and pre.endswith("G"):
                ins = pre[mw.start() + 33 : -1]
                if not is_g9_intron_ins(pre, ins):
                    return "INS", ins
        # If WGxG is present but <34 bp from junction, not a standard J+insert
        return None, None

    # 2. Fallback when read begins downstream of WGxG (short pre < 34 bp):
    # Check for tandem exon-intron duplication carrying GACCGGCCCT even if it ends in VTVSS|G!
    if "GACCGGCCCT" in pre or "ACCGGCCCT" in pre:
        mi = RE_J_INS_FALL.search(pre)
        if mi and not is_g9_intron_ins(pre, mi.group(2)):
            return "INS", mi.group(2)
    if RE_J_END.search(pre):
        return "CLEAN", None
    mi = RE_J_INS_FALL.search(pre)
    if mi:
        # Guard against matching GTCTCCGGG inside WGHGLRVFVST when WGxG was clipped off
        if pre[mi.start():mi.start() + 9] == "GTCTCCGGG" and pre.endswith("GTCTCCACAG"):
            return "CLEAN", None
        ins = mi.group(2)
        if not is_g9_intron_ins(pre, ins) and "TGGGG" not in ins:
            return "INS", ins
    return None, None


def classify_mate(seq):
    tags = {}
    for s in (seq, rc(seq)):
        if "CACCTGCTTAGTGG" in s or "CCTGCTTAGTGGTGG" in s:
            tags["ch2_allele"] = "H1_A93"
        elif any(x in s for x in ("CACCTGCTTGGTGG", "CACATGCTTGGTGG", "CACCTGCCTGGTGG", "CACCTGCGTGGTGC")):
            tags["ch2_allele"] = "CONV_G93"
        elif "GATGTTGAATTCTCCTGGTACGTGGATGG" in s or "GTCTTCAGCTTCCCCCCAAAACCCAAG" in s or "GTCACCTGCATGGTGGTGGACC" in s:
            tags["ch2_allele"] = "G1_CH2"

        if "AAGGGCCTCCAGGCCCCCAT" in s:
            tags["p329"] = "H1_Q329"
        elif "AAGGGCCTCCCGGCCCCCAT" in s or "AAAGCCCTCCCAGCCCCCAT" in s:
            tags["p329"] = "CONV_P329"

        m = RE_CH2_ACETP.search(s)
        if m and m.start() >= 10:
            pre = s[:m.start()]
            if is_g9_intron_ins(pre):
                tags["ch2_junc"] = "INTRON_CH2"
            elif pre.endswith(("ATGCCCAG", "ATGTCCAG", "ATGCCCAC", "CTGCCCAG", "TGCCCAG", "TGTCCAG")):
                tags["ch2_junc"] = "HNG_CH2"
            else:
                j_kind, j_ins = parse_j_junction(pre)
                if j_kind == "CLEAN":
                    tags["ch2_junc"] = "J_CH2_CLEAN"
                    tags["j_pre"] = pre
                    tags["j_read_sense"] = s
                elif j_kind == "INS":
                    tags["ch2_junc"] = "J_CH2_INS"
                    tags["j_ins"] = j_ins
                    tags["j_pre"] = pre
                    tags["j_read_sense"] = s
                elif "GTCTCC" in pre or "GTCTCG" in pre or "GTCACC" in pre or "GGGCTC" in pre:
                    tags["ch2_junc"] = "J_CH2_OTHER"
                    tags["j_pre"] = pre
                    tags["j_read_sense"] = s

        if "ch2_junc" not in tags:
            m = RE_CH2_APELL.search(s)
            if m and m.start() >= 10:
                pre = s[:m.start()]
                if pre.endswith(("CCCACCAG", "CCCTCTAG")):
                    tags["ch2_junc"] = "INTRON_APELL"
                elif pre.endswith(("ATGCCCAG", "ATGTCCAG", "ATGCCCAC", "TGCCCAG")):
                    if "GCTGCTCAGAAAACC" in s[m.start():m.start()+25]:
                        tags["g1_junc"] = "G1_HNG_CH2"
                    else:
                        tags["ch2_junc"] = "HNG_CH2_APELL"
                elif RE_J_END.search(pre):
                    if "GCTGCTCAGAAAACC" in s[m.start():m.start()+25]:
                        tags["g1_junc"] = "J_G1_CH2"

        if RE_G1_HNG_CH2.search(s):
            tags["g1_junc"] = "G1_HNG_CH2"
            tags["g1_read"] = s
        mg1 = RE_G1_HNG_ST.search(s)
        if mg1 and mg1.start() >= 10:
            pre = s[:mg1.start()]
            if RE_J_END.search(pre) or "GTCTCCTCA" in pre or "GTCTCCTCG" in pre or "GTCACCGTCTCC" in pre:
                tags["g1_junc"] = "J_G1_HNG"
                tags["g1_read"] = s
            elif pre.endswith("TCTCTCTGCAG"):
                tags["g1_junc"] = "INTRON_G1_HNG"

        mc1 = RE_CH1_START.search(s)
        if mc1 and mc1.start() >= 10:
            pre = s[:mc1.start()]
            if pre.endswith(("TCTCACAG", "CTCTCACAG")):
                tags["ch1_junc"] = "INTRON_CH1"
            else:
                j_kind, j_ins = parse_j_junction(pre)
                if j_kind == "CLEAN":
                    tags["ch1_junc"] = "J_CH1_CLEAN"
                    tags["j_pre_ch1"] = pre
                    tags["j_read_sense"] = s
                elif j_kind == "INS":
                    tags["ch1_junc"] = "J_CH1_INS"
                    tags["j_ins_ch1"] = j_ins
                    tags["j_pre_ch1"] = pre
                    tags["j_read_sense"] = s

        mm = RE_IGHM_START.search(s)
        if mm and mm.start() >= 10:
            pre = s[:mm.start()]
            if pre.endswith("TCCTCAG") and not ("GTCACC" in pre or "GTCTCC" in pre):
                tags["igm_junc"] = "INTRON_IGHM"
            else:
                j_kind, j_ins = parse_j_junction(pre)
                if j_kind == "CLEAN":
                    tags["igm_junc"] = "J_IGHM_CLEAN"
                    tags["j_pre_igm"] = pre
                    tags["j_read_sense"] = s
                elif j_kind == "INS":
                    tags["igm_junc"] = "J_IGHM_INS"
                    tags["j_ins_igm"] = j_ins
                    tags["j_pre_igm"] = pre
                    tags["j_read_sense"] = s

        if "GTCTCCGGGTAAATGA" in s or "TCTCCGGGTAAATGAG" in s:
            tags["ch3_sec"] = True
        if "TCTCCGGAACTGCTCCTG" in s or "TCCCCGGAACTGCTCCTG" in s:
            tags["ch3_m1_splice"] = True
        if "CGACGCCCAGGAAGGGGAGCTGGACGGGCTGTGGACA" in s:
            tags["m1_exact"] = "H1_M1"
        elif "CGACGCCCAGGACGGGGAGCTGGATGGGCTGTGGACC" in s or "CGACGCCCAGGACGGGGAGCTGGACGGGCTGTGGACC" in s:
            tags["m1_exact"] = "CONV_M1"

        if any(k in s for k in ("ACTATTACTGT", "ACTACTACTGT", "TATTACTGTGC", "TACTACTGTGC", "TTCTACTGTGC", "GTCACCGTCTCC", "GGGGCCAAGGG", "GGGGCCAGGGG", "GGGCCAGGGGC")):
            for f in range(3):
                aa = trans(s, f)
                mc = RE_CDR3_AA.search(aa)
                if mc and "*" not in mc.group(1):
                    tags["cdr3"] = mc.group(1)
                    break
    return tags


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    r1_p = resolve_file("SRR2183469_strict_R1.fq")
    r2_p = resolve_file("SRR2183469_strict_R2.fq")
    vh_p = resolve_file("srr2183469_all_vh_pairs.tsv")

    # Load Common Hippo germline VHs aligned at pos 43 (K43)
    germ_vhs = []
    with open(os.path.join(DATA_DIR, "germline_vh_comparative.fna")) as fh:
        h, buf = None, []
        for line in fh:
            if line.startswith(">"):
                if h and h.startswith("CommonHippo_"):
                    s = "".join(buf).upper()
                    aa = trans(s, 0)
                    m = RE_FR2_A.search(aa)
                    if m:
                        germ_vhs.append((h.split()[0], s[(m.start() + 7) * 3:], aa[m.start():m.start() + 14], m.group(3), m.group(6)))
                h, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
        if h and h.startswith("CommonHippo_"):
            s = "".join(buf).upper()
            aa = trans(s, 0)
            m = RE_FR2_A.search(aa)
            if m:
                germ_vhs.append((h.split()[0], s[(m.start() + 7) * 3:], aa[m.start():m.start() + 14], m.group(3), m.group(6)))

    # Pass 1: Exhaustive deduplicated paired-end scan of SRR2183469_strict_R1/R2.fq
    seen = set()
    raw_n = dedup_n = 0
    counts = Counter()
    a93_link = Counter()
    m1_counts = Counter()
    g1_examples = []

    # Neo-hinge pair-level & clone-level tracking
    nh_pair = Counter()  # (iso, 'clean'/'inframe'/'fs')
    nh_ins_motif = Counter()  # (iso, len_bp, aa_or_FS, ins_dna)
    # Clone-collapsed tracking: key each J->C clone by its unique 18-bp C+15bp CDR3_5' (or J-upstream 24-bp flank!)
    # Use a clean, symmetric clone-collapse rule across all 3 isotypes:
    #   clone_id = (24-bp upstream flank before VTVSS, OR C+15bp CDR3_5' on Mate B if available)
    clone_nh = defaultdict(lambda: defaultdict(Counter))  # iso -> clone_key -> Counter('clean'/'inframe'/'fs')
    clone_nh_motifs = defaultdict(list)  # H1 clone_key -> list of (len_bp, aa, ins_dna)

    # CDR3 unique sets by isotype
    cdr3_by_iso = defaultdict(Counter)

    # Clone-unique anchors (C + 15bp or C + 12bp CDR3_5') for zero-hop FR2 linkage
    anc_iso = defaultdict(Counter)
    anc_aa = {}
    jc_direct_fr2 = defaultdict(list)  # direct J->C mate pair where 5' mate already contains FR2!

    with open(r1_p) as f1, open(r2_p) as f2:
        while True:
            h1 = f1.readline()
            if not h1:
                break
            s1 = f1.readline().strip(); f1.readline(); f1.readline()
            f2.readline(); s2 = f2.readline().strip(); f2.readline(); f2.readline()
            raw_n += 1
            if not (any(sd in s1 for sd in FAST_SEEDS) or any(sd in s2 for sd in FAST_SEEDS)):
                continue
            key = (s1, s2) if s1 <= s2 else (s2, s1)
            if key in seen:
                continue
            seen.add(key)
            dedup_n += 1

            t1, t2 = classify_mate(s1), classify_mate(s2)
            ch2_j = t1.get("ch2_junc") or t2.get("ch2_junc")
            ch1_j = t1.get("ch1_junc") or t2.get("ch1_junc")
            g1_j  = t1.get("g1_junc")  or t2.get("g1_junc")
            igm_j = t1.get("igm_junc") or t2.get("igm_junc")
            allele = t1.get("ch2_allele") or t2.get("ch2_allele")
            p329   = t1.get("p329") or t2.get("p329")
            cdr3   = t1.get("cdr3") or t2.get("cdr3")

            if ch2_j: counts[ch2_j] += 1
            if ch1_j: counts[ch1_j] += 1
            if g1_j:
                counts[g1_j] += 1
                gr = t1.get("g1_read") or t2.get("g1_read")
                if g1_j in ("J_G1_HNG", "G1_HNG_CH2") and len(g1_examples) < 20:
                    g1_examples.append((g1_j, s1, s2))
            if igm_j: counts[igm_j] += 1
            if allele: counts["ALLELE_" + allele] += 1
            if p329:   counts["P329_" + p329] += 1
            if t1.get("ch3_sec") or t2.get("ch3_sec"): m1_counts["CH3_sec"] += 1
            if t1.get("ch3_m1_splice") or t2.get("ch3_m1_splice"): m1_counts["CH3_M1_splice"] += 1
            m1e = t1.get("m1_exact") or t2.get("m1_exact")
            if m1e: m1_counts[m1e] += 1

            if ch2_j and allele: a93_link[(ch2_j, allele)] += 1

            # Determine J-C isotype tag (strictly J-spliced pairs; productive inframe requires %3==0 AND no stop '*'!)
            def is_prod_inframe(ins_s):
                return (len(ins_s) % 3 == 0) and ("*" not in trans(ins_s, 0))

            jc_iso = None
            j_cat = None
            j_ins = None
            if ch2_j == "J_CH2_CLEAN":
                jc_iso, j_cat = "H1", "clean"
            elif ch2_j == "J_CH2_INS":
                jc_iso = "H1"
                j_ins = t1.get("j_ins") or t2.get("j_ins")
                j_cat = "inframe" if is_prod_inframe(j_ins) else "fs"
            elif ch2_j == "J_CH2_OTHER":
                jc_iso = "H1"
            elif ch1_j == "J_CH1_CLEAN":
                jc_iso, j_cat = "CONV_IgG", "clean"
            elif ch1_j == "J_CH1_INS":
                jc_iso = "CONV_IgG"
                j_ins = t1.get("j_ins_ch1") or t2.get("j_ins_ch1")
                j_cat = "inframe" if is_prod_inframe(j_ins) else "fs"
            elif igm_j == "J_IGHM_CLEAN":
                jc_iso, j_cat = "IgM", "clean"
            elif igm_j == "J_IGHM_INS":
                jc_iso = "IgM"
                j_ins = t1.get("j_ins_igm") or t2.get("j_ins_igm")
                j_cat = "inframe" if is_prod_inframe(j_ins) else "fs"

            if jc_iso and j_cat:
                nh_pair[(jc_iso, j_cat)] += 1
                if j_ins is not None:
                    ins_aa = trans(j_ins, 0) if is_prod_inframe(j_ins) else "FS_OR_STOP"
                    nh_ins_motif[(jc_iso, len(j_ins), ins_aa, j_ins)] += 1

            if not jc_iso:
                continue

            if cdr3:
                cdr3_by_iso[jc_iso][cdr3] += 1

            # Extract YYC + CDR3_5' anchor from either mate (for both clone-collapsing neo-hinge AND zero-hop FR2!)
            found_anc = None
            for r_cur in (s1, s2):
                for r in (r_cur, rc(r_cur)):
                    for f in range(3):
                        aa = trans(r, f)
                        m = RE_YYC_BROAD.search(aa)
                        if m:
                            c_nt = f + (m.start(1) - 1) * 3
                            if c_nt + 15 <= len(r):
                                alen = 18 if c_nt + 18 <= len(r) else 15
                                anc = r[c_nt:c_nt + alen]
                                if "N" not in anc:
                                    found_anc = (anc, "C" + m.group(1)[:alen // 3 - 1])
                            break
                    if found_anc:
                        break
                if found_anc:
                    break

            if found_anc:
                anc_iso[found_anc[0]][jc_iso] += 1
                anc_aa[found_anc[0]] = found_anc[1]

            # Clone-collapse neo-hinge: key on (YYC+15bp CDR3_5' if available, else 21-bp upstream of WGxGT on J-read)
            if j_cat:
                ckey = None
                if found_anc:
                    ckey = "A:" + found_anc[0][:15]
                else:
                    # Use 18-bp directly upstream of conserved WGxGT (TGGGG..AGGGC) on J-mate!
                    jr = t1.get("j_read_sense") or t2.get("j_read_sense") or ""
                    mw = re.search(r"([ACGT]{18})TGGGG[ACGT]CAGGGC", jr)
                    if mw:
                        ckey = "W:" + mw.group(1)
                if ckey:
                    clone_nh[jc_iso][ckey][j_cat] += 1
                    if jc_iso == "H1" and j_cat == "inframe" and j_ins:
                        clone_nh_motifs[ckey].append((len(j_ins), trans(j_ins, 0), j_ins))

            # Direct zero-hop J->C mate pair touching FR2 core!
            for r in (s1, s2, rc(s1), rc(s2)):
                res = extract_fr2_core(r)
                if res:
                    jc_direct_fr2[jc_iso].append((res, r))
                    break

    # --- Summarize Section 1: H1 expression shares & A93 linkage ---
    j_ch2_tot = counts["J_CH2_CLEAN"] + counts["J_CH2_INS"] + counts["J_CH2_OTHER"]
    hng_ch2_tot = counts["HNG_CH2"]
    j_ch1_tot = counts["J_CH1_CLEAN"] + counts["J_CH1_INS"]
    h1_a93 = counts["ALLELE_H1_A93"]
    conv_g93 = counts["ALLELE_CONV_G93"]
    h1_q329 = counts["P329_H1_Q329"]
    conv_p329 = counts["P329_CONV_P329"]

    jch2_a93 = a93_link[("J_CH2_CLEAN", "H1_A93")] + a93_link[("J_CH2_INS", "H1_A93")] + a93_link[("J_CH2_OTHER", "H1_A93")]
    jch2_g93 = a93_link[("J_CH2_CLEAN", "CONV_G93")] + a93_link[("J_CH2_INS", "CONV_G93")] + a93_link[("J_CH2_OTHER", "CONV_G93")]
    jch2_clean_a93 = a93_link[("J_CH2_CLEAN", "H1_A93")]
    jch2_clean_g93 = a93_link[("J_CH2_CLEAN", "CONV_G93")]
    hng_a93 = a93_link[("HNG_CH2", "H1_A93")]
    hng_g93 = a93_link[("HNG_CH2", "CONV_G93")]

    expr_summary = {
        "strict_pairs_scanned": raw_n,
        "seed_matched_dedup_pairs": dedup_n,
        "counts": dict(counts),
        "h1_share_A93_pct": round(100.0 * h1_a93 / (h1_a93 + conv_g93), 2),
        "h1_share_CH2_start_pct": round(100.0 * j_ch2_tot / (j_ch2_tot + hng_ch2_tot), 2),
        "h1_share_P329Q_pct": round(100.0 * h1_q329 / (h1_q329 + conv_p329), 2),
        "h1_share_inflated_J_CH1_pct": round(100.0 * j_ch2_tot / (j_ch2_tot + j_ch1_tot), 2),
        "a93_linkage": {
            "J_CH2_clean_A93": jch2_clean_a93, "J_CH2_clean_G93": jch2_clean_g93,
            "J_CH2_all_A93": jch2_a93, "J_CH2_all_G93": jch2_g93,
            "HNG_CH2_A93": hng_a93, "HNG_CH2_G93": hng_g93,
            "fisher_P_all": fisher_exact([[jch2_a93, jch2_g93], [hng_a93, hng_g93]])[1],
        },
        "membrane_vs_secreted": dict(m1_counts),
        "g1_h2_productive_examples_n": len(g1_examples),
    }

    # --- Summarize Section 2: Neo-hinge J-insertions (pair-level AND clone-collapsed!) ---
    nh_summary = {"pair_level": {}, "clone_collapsed": {}}
    for iso in ("H1", "CONV_IgG", "IgM"):
        cl = nh_pair[(iso, "clean")]
        inf = nh_pair[(iso, "inframe")]
        fs = nh_pair[(iso, "fs")]
        tot = cl + inf + fs
        nh_summary["pair_level"][iso] = {
            "clean": cl, "inframe": inf, "frameshift": fs, "total": tot,
            "inframe_pct_of_total": round(100.0 * inf / max(1, tot), 2),
            "inframe_pct_of_ins": round(100.0 * inf / max(1, inf + fs), 1),
            "binom_P_vs_one_third": binomtest(inf, inf + fs, 1.0 / 3.0).pvalue if (inf + fs) else 1.0,
        }
    nh_summary["pair_level"]["fisher_H1_vs_CONV_P"] = fisher_exact(
        [[nh_pair[("H1", "inframe")], nh_pair[("H1", "clean")] + nh_pair[("H1", "fs")]],
         [nh_pair[("CONV_IgG", "inframe")], nh_pair[("CONV_IgG", "clean")] + nh_pair[("CONV_IgG", "fs")]]]
    )[1]
    nh_summary["pair_level"]["fisher_H1_vs_IgM_P"] = fisher_exact(
        [[nh_pair[("H1", "inframe")], nh_pair[("H1", "clean")] + nh_pair[("H1", "fs")]],
         [nh_pair[("IgM", "inframe")], nh_pair[("IgM", "clean")] + nh_pair[("IgM", "fs")]]]
    )[1]

    # Clone-collapsed neo-hinge: each clone classified by its dominant status (clean / inframe / fs)
    neohinge_tsv_rows = []
    for iso in ("H1", "CONV_IgG", "IgM"):
        cl = inf = fs = 0
        distinct_motifs = Counter()
        for ckey, cnts in clone_nh[iso].items():
            dom = cnts.most_common(1)[0][0]
            if dom == "clean":
                cl += 1
            elif dom == "inframe":
                inf += 1
                if iso == "H1" and ckey in clone_nh_motifs:
                    top_m = Counter(clone_nh_motifs[ckey]).most_common(1)[0][0]
                    distinct_motifs[top_m] += 1
                    neohinge_tsv_rows.append((ckey, top_m[0], top_m[1], top_m[2], sum(cnts.values())))
            else:
                fs += 1
        tot = cl + inf + fs
        nh_summary["clone_collapsed"][iso] = {
            "clean_clones": cl, "inframe_clones": inf, "frameshift_clones": fs, "total_clones": tot,
            "inframe_pct_of_clones": round(100.0 * inf / max(1, tot), 2),
            "inframe_pct_of_ins_clones": round(100.0 * inf / max(1, inf + fs), 1),
            "binom_P_vs_one_third": binomtest(inf, inf + fs, 1.0 / 3.0).pvalue if (inf + fs) else 1.0,
            "distinct_inframe_motifs": len(distinct_motifs) if iso == "H1" else None,
        }
    h1_cc = nh_summary["clone_collapsed"]["H1"]
    cv_cc = nh_summary["clone_collapsed"]["CONV_IgG"]
    im_cc = nh_summary["clone_collapsed"]["IgM"]
    nh_summary["clone_collapsed"]["fisher_H1_vs_CONV_P"] = fisher_exact(
        [[h1_cc["inframe_clones"], h1_cc["clean_clones"] + h1_cc["frameshift_clones"]],
         [cv_cc["inframe_clones"], cv_cc["clean_clones"] + cv_cc["frameshift_clones"]]]
    )[1]
    nh_summary["clone_collapsed"]["fisher_H1_vs_IgM_P"] = fisher_exact(
        [[h1_cc["inframe_clones"], h1_cc["clean_clones"] + h1_cc["frameshift_clones"]],
         [im_cc["inframe_clones"], im_cc["clean_clones"] + im_cc["frameshift_clones"]]]
    )[1]
    # Top H1 neo-hinge motifs (pair-level)
    h1_motifs_top = [
        {"reads": cnt, "len_bp": k[1], "aa": k[2], "dna": k[3]}
        for k, cnt in sorted(nh_ins_motif.items(), key=lambda kv: -kv[1])
        if k[0] == "H1" and k[2] != "FS_OR_STOP"
    ][:25]
    nh_summary["top_h1_inframe_motifs"] = h1_motifs_top

    with open(os.path.join(DATA_DIR, "neohinge_clones.tsv"), "w") as out:
        out.write("clone_key\tlen_bp\tinsert_aa\tinsert_dna\tsupporting_pairs\n")
        for row in sorted(neohinge_tsv_rows, key=lambda x: (-x[4], -x[1])):
            out.write("\t".join(map(str, row)) + "\n")

    # --- Summarize Section 3: CDR3 length & 1-Cys distributions ---
    cdr3_summary = {}
    lens_by_iso = {}
    for iso in ("H1", "CONV_IgG", "IgM"):
        uniq = list(cdr3_by_iso[iso].keys())
        lens = [len(x) for x in uniq]
        lens_by_iso[iso] = lens
        c0 = sum(1 for x in uniq if x.count("C") == 0)
        c1 = sum(1 for x in uniq if x.count("C") == 1)
        c2 = sum(1 for x in uniq if x.count("C") >= 2)
        n = len(uniq)
        cdr3_summary[iso] = {
            "unique_cdr3": n,
            "mean_len": round(float(np.mean(lens)), 2) if n else 0.0,
            "median_len": float(np.median(lens)) if n else 0.0,
            "iqr_len": [float(np.percentile(lens, 25)), float(np.percentile(lens, 75))] if n else [],
            "cys0": c0, "cys1": c1, "cys2plus": c2,
            "cys1_pct": round(100.0 * c1 / max(1, n), 1),
            "lengths": sorted(lens),
        }
    cdr3_summary["tests"] = {
        "mwu_len_H1_vs_CONV_P": float(mannwhitneyu(lens_by_iso["H1"], lens_by_iso["CONV_IgG"], alternative="two-sided").pvalue),
        "mwu_len_H1_vs_IgM_P": float(mannwhitneyu(lens_by_iso["H1"], lens_by_iso["IgM"], alternative="two-sided").pvalue),
        "fisher_1cys_H1_vs_CONV_P": fisher_exact(
            [[cdr3_summary["H1"]["cys1"], cdr3_summary["H1"]["unique_cdr3"] - cdr3_summary["H1"]["cys1"]],
             [cdr3_summary["CONV_IgG"]["cys1"], cdr3_summary["CONV_IgG"]["unique_cdr3"] - cdr3_summary["CONV_IgG"]["cys1"]]]
        )[1],
        "fisher_1cys_H1_vs_IgM_P": fisher_exact(
            [[cdr3_summary["H1"]["cys1"], cdr3_summary["H1"]["unique_cdr3"] - cdr3_summary["H1"]["cys1"]],
             [cdr3_summary["IgM"]["cys1"], cdr3_summary["IgM"]["unique_cdr3"] - cdr3_summary["IgM"]["cys1"]]]
        )[1],
    }

    # --- Summarize Section 4: Zero-hop direct single-molecule 3-isotype FR2 & SHM R/S audit ---
    # Cluster isotype-pure CDR3_5' anchors at Hamming <= 2 (18bp) / <= 1 (15bp)
    pure = {}
    for anc, cnts in anc_iso.items():
        tot = sum(cnts.values())
        top_iso, top_n = cnts.most_common(1)[0]
        if top_n / tot >= 0.95:
            pure[anc] = (top_iso, top_n, anc_aa[anc])
    rep_of, clusters = {}, {}
    for anc, (iso, cnt, aa_s) in sorted(pure.items(), key=lambda kv: (-len(kv[0]), -kv[1][1])):
        matched = None
        for rep, (riso, rcnt, raa, rancs) in clusters.items():
            if riso != iso:
                continue
            Lm = min(len(anc), len(rep))
            if sum(a != b for a, b in zip(anc[:Lm], rep[:Lm])) <= (2 if Lm >= 18 else 1):
                matched = rep
                break
        if matched:
            riso, rcnt, raa, rancs = clusters[matched]
            rancs.add(anc)
            clusters[matched] = (riso, rcnt + cnt, raa, rancs)
            rep_of[anc] = matched
        else:
            clusters[anc] = (iso, cnt, aa_s, {anc})
            rep_of[anc] = anc

    pref15_to_reps = defaultdict(set)
    for anc, rep in rep_of.items():
        pref15_to_reps[anc[:15]].add(rep)
    uniq15 = {p15: next(iter(reps)) for p15, reps in pref15_to_reps.items() if len(reps) == 1}
    u18_fwd = {k: v for k, v in rep_of.items() if len(k) == 18}
    u18_rc  = {rc(k): v for k, v in u18_fwd.items()}
    u15_fwd = uniq15
    u15_rc  = {rc(k): v for k, v in u15_fwd.items()}
    p10 = set(k[:10] for k in u18_fwd) | set(k[:10] for k in u18_rc) | set(k[:10] for k in u15_fwd) | set(k[:10] for k in u15_rc)

    def find_clone(seq):
        L = len(seq)
        for i in range(0, L - 14):
            if seq[i:i+10] in p10:
                if i + 18 <= L:
                    s18 = seq[i:i+18]
                    if s18 in u18_fwd: return u18_fwd[s18], "+", i
                    if s18 in u18_rc:  return u18_rc[s18], "-", i
                s15 = seq[i:i+15]
                if s15 in u15_fwd: return u15_fwd[s15], "+", i
                if s15 in u15_rc:  return u15_rc[s15], "-", i
        return None, None, -1

    # Pass 2: Scan all deduplicated VH pairs for zero-hop physical CDR3_5' <-> FR2 molecules!
    t1_hits = defaultdict(list)
    seen_vh = set()
    with open(vh_p) as fh:
        for line in fh:
            s1, s2 = line.rstrip("\n").split("\t")
            key = (s1, s2) if s1 < s2 else (s2, s1)
            if key in seen_vh:
                continue
            seen_vh.add(key)
            rep, st, pos = find_clone(s1)
            if rep:
                s_r5 = rc(s2) if st == "+" else s2
            else:
                rep, st, pos = find_clone(s2)
                if not rep:
                    continue
                s_r5 = rc(s1) if st == "+" else s1
            res = extract_fr2_core(s_r5)
            if res:
                t1_hits[rep].append((res, s_r5))

    def codon_nw(obs_cods, grm_cods):
        """Exact codon-level semi-global Needleman-Wunsch alignment (handles somatic CDR2 indels cleanly)."""
        n, m = len(obs_cods), len(grm_cods)
        # Allow free end-gap on germline (since read stops before full VH end)
        dp = [[0] * (m + 1) for _ in range(n + 1)]
        bt = [[0] * (m + 1) for _ in range(n + 1)]  # 1=diag, 2=up(ins in obs), 3=left(del in obs)
        GAP = -4
        for i in range(1, n + 1):
            dp[i][0] = i * GAP; bt[i][0] = 2
        for j in range(1, m + 1):
            dp[0][j] = j * GAP; bt[0][j] = 3
        for i in range(1, n + 1):
            co = obs_cods[i - 1]
            ao = COD.get(co, "X")
            for j in range(1, m + 1):
                cg = grm_cods[j - 1]
                if co == cg:
                    sc = 3
                elif ao == COD.get(cg, "X"):
                    sc = 2
                else:
                    sc = -1
                v_diag = dp[i - 1][j - 1] + sc
                v_up = dp[i - 1][j] + GAP
                v_left = dp[i][j - 1] + GAP
                if v_diag >= v_up and v_diag >= v_left:
                    dp[i][j] = v_diag; bt[i][j] = 1
                elif v_up >= v_left:
                    dp[i][j] = v_up; bt[i][j] = 2
                else:
                    dp[i][j] = v_left; bt[i][j] = 3
        # Pick best end column j in [max(1, n-4), min(m, n+4)] (free 3' germline overhang)
        best_j = max(range(max(1, n - 4), min(m, n + 4) + 1), key=lambda j: dp[n][j])
        score = dp[n][best_j]
        i, j = n, best_j
        aln = []
        while i > 0 or j > 0:
            b = bt[i][j]
            if b == 1:
                aln.append((obs_cods[i - 1], grm_cods[j - 1], j - 1))
                i -= 1; j -= 1
            elif b == 2:
                aln.append((obs_cods[i - 1], None, j))
                i -= 1
            else:
                aln.append((None, grm_cods[j - 1], j - 1))
                j -= 1
        aln.reverse()
        return score, aln

    def score_germline_rs(read_seq, pos43):
        sub = read_seq[pos43:]
        sub = sub[:(len(sub) // 3) * 3]
        obs_cods = [sub[i:i + 3] for i in range(0, len(sub), 3)]
        if len(obs_cods) < 15:
            return "", "?", 0.0, 0, 0, 0, 0, 0
        best_score = -10**9
        best_pack = None
        for gname, gseq, gfr2, g44, g47 in germ_vhs:
            g_len = min(len(gseq) // 3, len(obs_cods) + 4)
            if g_len < 15:
                continue
            grm_cods = [gseq[i * 3:i * 3 + 3] for i in range(g_len)]
            sc, aln = codon_nw(obs_cods, grm_cods)
            if sc > best_score:
                best_score = sc
                best_pack = (gname, gfr2, g44, aln)
        f2R = f2S = c2R = c2S = 0
        g_fr2 = ""; g44 = "?"; shm = 0.0; aln_nt = 0
        if best_pack:
            gname, g_fr2, g44, aln = best_pack
            nt_mm = 0
            for co, cg, g_ci in aln:
                if co is None or cg is None or "N" in co or "N" in cg:
                    continue
                aln_nt += 3
                nt_mm += sum(a != b for a, b in zip(co, cg))
                if co == cg:
                    continue
                is_R = COD.get(co, "X") != COD.get(cg, "X")
                if g_ci < 7:
                    f2R += is_R; f2S += (not is_R)
                elif g_ci < 24:
                    c2R += is_R; c2S += (not is_R)
            shm = nt_mm / aln_nt if aln_nt else 0.0
        return g_fr2, g44, round(shm, 4), aln_nt, f2R, f2S, c2R, c2S

    zh_clones = {"H1": [], "CONV_IgG": [], "IgM": []}
    seen_fr2_sigs = {"H1": set(), "CONV_IgG": set(), "IgM": set()}

    # 4a. CDR3-anchored zero-hop physical clones
    for rep, items in t1_hits.items():
        iso, jc_cnt, aa_s, _ = clusters[rep]
        votes = Counter((x[0][1], x[0][2], x[0][3]) for x in items)
        (r44, r45, r47), top_n = votes.most_common(1)[0]
        if top_n / sum(votes.values()) < 0.85:
            continue
        matching = [x for x in items if (x[0][1], x[0][2], x[0][3]) == (r44, r45, r47)]
        r37s = [x[0][0] for x in matching if x[0][0] != "?"]
        r37 = Counter(r37s).most_common(1)[0][0] if r37s else "?"
        best_res, best_read = max(matching, key=lambda x: len(x[1]) - x[0][5])
        g_fr2, g44, shm, aln, f2R, f2S, c2R, c2S = score_germline_rs(best_read, best_res[5])
        sig = best_read[best_res[5]:best_res[5] + 45]
        seen_fr2_sigs[iso].add(sig)
        zh_clones[iso].append({
            "source": "CDR3_mate_0hop", "clone_id": aa_s, "jc_pairs": jc_cnt, "mol_support": top_n,
            "r37": r37, "r44": r44, "r45": r45, "r47": r47, "motif": best_res[4],
            "germ_fr2": g_fr2, "germ_44": g44, "shm_nt": shm, "aln_nt": aln,
            "f2R": f2R, "f2S": f2S, "c2R": c2R, "c2S": c2S,
        })

    # 4b. Direct J->C<->FR2 zero-hop physical clones (deduplicated against 4a AND clustered at Hamming <= 3 over 45-bp FR2+CDR2!)
    for iso in ("H1", "CONV_IgG", "IgM"):
        direct_sigs = []
        for res, read in jc_direct_fr2[iso]:
            sig = read[res[5]:res[5] + 45]
            if len(sig) < 30:
                continue
            # Check if already present in 4a or direct_sigs (Hamming <= 3 on shared length)
            dup = False
            for ex_sig in seen_fr2_sigs[iso]:
                Lm = min(len(sig), len(ex_sig))
                if Lm >= 30 and sum(a != b for a, b in zip(sig[:Lm], ex_sig[:Lm])) <= 3:
                    dup = True
                    break
            if dup:
                continue
            seen_fr2_sigs[iso].add(sig)
            direct_sigs.append((res, read))
            g_fr2, g44, shm, aln, f2R, f2S, c2R, c2S = score_germline_rs(read, res[5])
            zh_clones[iso].append({
                "source": "JC_direct_0hop", "clone_id": f"JC_{len(direct_sigs)}", "jc_pairs": 1, "mol_support": 1,
                "r37": res[0], "r44": res[1], "r45": res[2], "r47": res[3], "motif": res[4],
                "germ_fr2": g_fr2, "germ_44": g44, "shm_nt": shm, "aln_nt": aln,
                "f2R": f2R, "f2S": f2S, "c2R": c2R, "c2S": c2S,
            })

    # Save zero-hop clones TSV
    zh_tsv = os.path.join(DATA_DIR, "zero_hop_3iso_clones.tsv")
    with open(zh_tsv, "w") as out:
        out.write("isotype\tsource\tclone_id\tjc_pairs\tmol_support\tr37\tr44\tr45\tr47\tmotif\tgerm_fr2\tgerm_44\tshm_nt\tf2R\tf2S\tc2R\tc2S\n")
        for iso in ("H1", "CONV_IgG", "IgM"):
            for x in sorted(zh_clones[iso], key=lambda z: (-z["mol_support"], -z["jc_pairs"])):
                out.write(iso + "\t" + "\t".join(str(x[k]) for k in (
                    "source", "clone_id", "jc_pairs", "mol_support",
                    "r37", "r44", "r45", "r47", "motif", "germ_fr2", "germ_44",
                    "shm_nt", "f2R", "f2S", "c2R", "c2S"
                )) + "\n")

    # Compute summary stats & Fisher tests for zero-hop FR2 clones
    zh_summary = {}
    for iso in ("H1", "CONV_IgG", "IgM"):
        L = zh_clones[iso]
        n = len(L)
        c47 = sum(1 for x in L if x["r47"] == "C")
        e44 = sum(1 for x in L if x["r44"] == "E")
        d44 = sum(1 for x in L if x["r44"] == "D")
        ed44 = e44 + d44
        som_ed44 = sum(1 for x in L if x["r44"] in ("E", "D") and x["germ_44"] not in ("?", x["r44"]))
        r45 = sum(1 for x in L if x["r45"] == "R")
        kere = sum(1 for x in L if x["r44"] in ("E", "D") and x["r45"] == "R")
        both = sum(1 for x in L if x["r44"] in ("E", "D") and x["r47"] == "C")
        g47 = sum(1 for x in L if x["r47"] == "G")
        f2R = sum(x["f2R"] for x in L); f2S = sum(x["f2S"] for x in L)
        c2R = sum(x["c2R"] for x in L); c2S = sum(x["c2S"] for x in L)
        zh_summary[iso] = {
            "n_clones": n,
            "n_cdr3_anchored": sum(1 for x in L if x["source"] == "CDR3_mate_0hop"),
            "n_jc_direct": sum(1 for x in L if x["source"] == "JC_direct_0hop"),
            "cys47": c47, "cys47_pct": round(100.0 * c47 / max(1, n), 1),
            "ed44": ed44, "ed44_pct": round(100.0 * ed44 / max(1, n), 1),
            "e44": e44, "d44_somatic": d44, "de_novo_somatic_ed44_vs_germ": som_ed44,
            "r45": r45, "kere": kere,
            "ed44_c47": both, "ed44_c47_pct": round(100.0 * both / max(1, n), 1),
            "g47": g47,
            "fr2_R": f2R, "fr2_S": f2S, "fr2_RS": round(f2R / max(1, f2S), 2),
            "cdr2_R": c2R, "cdr2_S": c2S, "cdr2_RS": round(c2R / max(1, c2S), 2),
        }

    def ft(a, na, b, nb):
        return fisher_exact([[a, na - a], [b, nb - b]])[1]

    h1z, cvz, imz = zh_summary["H1"], zh_summary["CONV_IgG"], zh_summary["IgM"]
    zh_tests = {}
    for k in ("cys47", "ed44", "ed44_c47", "d44_somatic"):
        zh_tests[k] = {
            "H1_vs_CONV_P": ft(h1z[k], h1z["n_clones"], cvz[k], cvz["n_clones"]),
            "H1_vs_IgM_P": ft(h1z[k], h1z["n_clones"], imz[k], imz["n_clones"]),
            "H1_vs_pooled_CONV_IgM_P": ft(
                h1z[k], h1z["n_clones"],
                cvz[k] + imz[k], cvz["n_clones"] + imz["n_clones"],
            ),
        }
    zh_tests["fr2_RS_H1_vs_CONV_P"] = fisher_exact([[h1z["fr2_R"], h1z["fr2_S"]], [cvz["fr2_R"], cvz["fr2_S"]]])[1]
    zh_tests["H1_CDR2_vs_FR2_RS_P"] = fisher_exact([[h1z["cdr2_R"], h1z["cdr2_S"]], [h1z["fr2_R"], h1z["fr2_S"]]])[1]
    zh_summary["fisher_tests"] = zh_tests

    full_out = {
        "expression_and_linkage": expr_summary,
        "neohinge_insertions": nh_summary,
        "cdr3_remodeling": cdr3_summary,
        "zero_hop_3iso_fr2": zh_summary,
    }
    out_json = os.path.join(RESULTS_DIR, "srr2183469_repertoire_audit.json")
    with open(out_json, "w") as out:
        json.dump(full_out, out, indent=2)

    print(f"Wrote {out_json} and {zh_tsv}")
    print("\n=== SUMMARY ===")
    print(f"H1 shares: A93={expr_summary['h1_share_A93_pct']}%, CH2_start={expr_summary['h1_share_CH2_start_pct']}%, P329Q={expr_summary['h1_share_P329Q_pct']}%, J->CH1_dropout={expr_summary['h1_share_inflated_J_CH1_pct']}%")
    print(f"A93 linkage: J->CH2 clean={jch2_clean_a93}/{jch2_clean_a93+jch2_clean_g93}, all={jch2_a93}/{jch2_a93+jch2_g93} vs HNG->CH2={hng_a93}/{hng_a93+hng_g93}")
    print(f"Neo-hinge (pair-level): H1={nh_summary['pair_level']['H1']} | CONV={nh_summary['pair_level']['CONV_IgG']} | IgM={nh_summary['pair_level']['IgM']} | P_cv={nh_summary['pair_level']['fisher_H1_vs_CONV_P']:.2e}")
    print(f"Neo-hinge (clone-collapsed): H1={h1_cc} | CONV={cv_cc} | IgM={im_cc} | P_cv={nh_summary['clone_collapsed']['fisher_H1_vs_CONV_P']:.2e} | P_im={nh_summary['clone_collapsed']['fisher_H1_vs_IgM_P']:.2e}")
    print(f"CDR3: H1 n={cdr3_summary['H1']['unique_cdr3']} med={cdr3_summary['H1']['median_len']}aa mean={cdr3_summary['H1']['mean_len']}aa 1-Cys={cdr3_summary['H1']['cys1_pct']}% | CONV n={cdr3_summary['CONV_IgG']['unique_cdr3']} med={cdr3_summary['CONV_IgG']['median_len']}aa 1-Cys={cdr3_summary['CONV_IgG']['cys1_pct']}% | IgM n={cdr3_summary['IgM']['unique_cdr3']} med={cdr3_summary['IgM']['median_len']}aa 1-Cys={cdr3_summary['IgM']['cys1_pct']}%")
    print(f"Zero-hop FR2:")
    for iso in ("H1", "CONV_IgG", "IgM"):
        d = zh_summary[iso]
        print(f"  {iso:9s}: n={d['n_clones']:2d} (CDR3={d['n_cdr3_anchored']}, JC={d['n_jc_direct']}) | C47={d['cys47']}/{d['n_clones']} ({d['cys47_pct']}%) | E/D44={d['ed44']}/{d['n_clones']} ({d['ed44_pct']}%, D44={d['d44_somatic']}, som={d['de_novo_somatic_ed44_vs_germ']}) | KERE={d['kere']} | FR2 R/S={d['fr2_R']}/{d['fr2_S']} ({d['fr2_RS']}) | CDR2 R/S={d['cdr2_R']}/{d['cdr2_S']} ({d['cdr2_RS']})")
    print(f"  Tests: {zh_tests}")


if __name__ == "__main__":
    main()
