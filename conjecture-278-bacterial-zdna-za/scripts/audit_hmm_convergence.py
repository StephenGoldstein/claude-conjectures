#!/usr/bin/env python3
"""
Pillar 2 Independent Computational Audit of Conjecture #278:
Sequence Convergence vs. Homology, Masked-Triad HMMs, Arbitrary Triad Controls,
Site-Wise Evolutionary Conservation, and MAFFT + IQ-TREE 3 Phylogenetics.

All inputs are read from cached primary database downloads in /tmp/c278_cache/hmm/
(or C278_CACHE env var): Pfam CL0123 (830 HMMs), PF02295 seed & HMM, PF00035 (dsrm)
& PF02481 (DNA_processg_A), PDB 1QBJ (human ADAR1 Zalpha bound to Z-DNA),
UniProt/RefProt bacterial Zalpha-like harvest (1,028 entries), 1,500 masked-search
weak controls, 47 eukaryotic/viral Zalpha/Zbeta references, 10 canonical wHTH
outgroups, and Lactobacillus negative control A0A0R2BT23.
"""

import collections
import csv
import gzip
import json
import math
import os
import random
import re
import subprocess
import sys
import warnings

import numpy as np
from Bio import AlignIO, SeqIO
from Bio.PDB import PDBParser, ShrakeRupley
from scipy import stats

warnings.filterwarnings("ignore")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CONJ_DIR = os.path.dirname(SCRIPT_DIR)
DATA_DIR = os.path.join(CONJ_DIR, "data")
SEQ_DIR = os.path.join(DATA_DIR, "sequences")
RESULTS_DIR = os.path.join(CONJ_DIR, "results")
CACHE_DIR = os.environ.get("C278_CACHE", "/tmp/c278_cache/hmm")
WORK_DIR = os.path.join(CACHE_DIR, "audit_work")

os.makedirs(SEQ_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)
os.makedirs(WORK_DIR, exist_ok=True)

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
NA_RES = {"DA", "DC", "DG", "DT", "A", "C", "G", "U", "5CM", "BRU"}
MAX_ASA = {
    "A": 129, "R": 274, "N": 195, "D": 193, "C": 167,
    "Q": 225, "E": 223, "G": 104, "H": 224, "I": 197,
    "L": 201, "K": 236, "M": 224, "F": 240, "P": 159,
    "S": 155, "T": 172, "W": 285, "Y": 263, "V": 174,
}
HYDROPHOBIC = set("AVILMFYW")
POSITIVE = set("KRH")
BASIC_KR = set("KR")

# ADAR1 Zalpha (PDB 1QBJ, chain A, res 134..198) -> PF02295.hmm (M=67) mapping.
# Verified by hmmsearch --max: ADAR1_REF (135..199) aligns 1..65 to PF02295 1..65 ungapped.
ADAR1_OFFSET = 134  # pdb_pos = hmm_pos + 134
CONTACT_9_PDB = {
    169: "K", 170: "K", 173: "N", 174: "R", 177: "Y",
    191: "T", 192: "P", 193: "P", 195: "W",
}
TRIAD_3_PDB = {173: "N", 177: "Y", 195: "W"}
CONTACT_9_HMM = {p - ADAR1_OFFSET: aa for p, aa in CONTACT_9_PDB.items()}
TRIAD_3_HMM = {p - ADAR1_OFFSET: aa for p, aa in TRIAD_3_PDB.items()}

NAMED_SEEDS = [
    "A0A6J6L6F9", "A0A1V6HV79", "A0A0K6ILA5", "A0A1I0Y641",
    "A0A7W4FGZ6", "A0A009PSZ3", "WP_114797382.1", "WP_023096322.1",
]

# Known canonical Zbeta domains in euk_vir_za_domains.faa (2nd domain of ADAR1/ZBP1)
KNOWN_ZBETA = {
    "P55265_d2", "P55266_d2", "Q99MU3_d2",
    "Q8VDA5_d2", "Q9H171_d2", "Q9QY24_d2",
}


def run_cmd(cmd, stdout_path=None):
    if stdout_path:
        with open(stdout_path, "w") as out:
            subprocess.run(cmd, check=True, stdout=out, stderr=subprocess.PIPE)
    else:
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)


def write_fasta(records, path):
    with open(path, "w") as f:
        for hdr, seq in records:
            f.write(f">{hdr}\n{seq}\n")


def read_fasta(path):
    recs = {}
    hdr = None
    chunks = []
    with open(path) as f:
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if hdr is not None:
                    recs[hdr] = "".join(chunks)
                hdr = ln[1:].split()[0]
                chunks = []
            else:
                chunks.append(ln)
    if hdr is not None:
        recs[hdr] = "".join(chunks)
    return recs


def parse_1qbj_structure(pdb_path):
    """Extract DNA contact distance (<4.5 A) and isolated rASA for ADAR1 Zalpha (chain A)."""
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("1QBJ", pdb_path)
    model = struct[0]

    # Identify DNA chains by residue names (exclude water/ions)
    dna_chains = []
    dna_atoms = []
    for c in model:
        res_names = {r.resname.strip() for r in c if r.id[0] == " "}
        if res_names & NA_RES:
            dna_chains.append(c.id)
            for r in c:
                if r.resname.strip() in NA_RES:
                    for a in r:
                        if a.element != "H":
                            dna_atoms.append(a)

    # Identify ADAR1 Zalpha chain A
    chain_a = [r for r in model["A"] if r.id[0] == " " and r.resname in AA3]
    sr = ShrakeRupley(n_points=200)
    sr.compute(model["A"], level="R")

    # Also compute complex SASA to report buried surface area upon DNA binding
    # Build a clean copy containing only chain A + DNA chains
    chain_a_atoms_all = []
    from Bio.PDB import Structure, Model, Chain
    parser2 = PDBParser(QUIET=True)
    struct2 = parser2.get_structure("1QBJ_cpx", pdb_path)
    m2 = struct2[0]
    for c in list(m2):
        if c.id != "A" and c.id not in dna_chains:
            m2.detach_child(c.id)
    sr2 = ShrakeRupley(n_points=200)
    sr2.compute(m2, level="R")
    sasa_cpx = {r.id[1]: r.sasa for r in m2["A"] if r.id[0] == " " and r.resname in AA3}

    per_pos = {}
    for r in chain_a:
        pdb_pos = r.id[1]
        aa = AA3[r.resname]
        min_d = min((a - da) for a in r if a.element != "H" for da in dna_atoms)
        asa_free = float(r.sasa)
        rsa_free = asa_free / MAX_ASA[aa]
        bsa = max(0.0, asa_free - float(sasa_cpx.get(pdb_pos, asa_free)))
        hmm_pos = pdb_pos - ADAR1_OFFSET

        if pdb_pos in CONTACT_9_PDB:
            cls = "contact_9"
        elif min_d < 4.5:
            cls = "other_dna_contact"
        elif rsa_free < 0.20:
            cls = "buried_core"
        elif rsa_free >= 0.30:
            cls = "solvent_exposed"
        else:
            cls = "intermediate"

        per_pos[hmm_pos] = {
            "pdb_pos": pdb_pos,
            "hmm_pos": hmm_pos,
            "aa": aa,
            "min_dna_dist_A": round(float(min_d), 2),
            "asa_free_A2": round(asa_free, 1),
            "rsa_free": round(rsa_free, 3),
            "bsa_dna_A2": round(bsa, 1),
            "structural_class": cls,
        }
    return {
        "dna_chains": dna_chains,
        "n_dna_heavy_atoms": len(dna_atoms),
        "chain_a_range": [chain_a[0].id[1], chain_a[-1].id[1]],
        "per_pos": per_pos,
    }


def classify_carrier(v):
    """Objective carrier-family classification using Pfam architecture, length, desc, and source."""
    acc = v["acc"]
    arch = v.get("arch") or ""
    desc = (v.get("desc") or "").lower()
    src = v.get("source") or ""
    all_srcs = set(v.get("all_sources") or [])
    plen = int(v.get("prot_len") or 0)

    # Off-target IclR transcriptional regulators leaked into sub_small_nuc
    if "PF01614" in arch or "PF09339" in arch:
        return "IclR_offtarget_control"

    # Explicit named seed overrides verified from Conjecture #278 / UniProt / RefSeq
    if acc in ("WP_023096322.1", "A0A0K6ILA5"):
        return "ZorC"
    if acc == "WP_114797382.1":
        return "XPB_SF2_helicase"
    if acc == "A0A1V6HV79":
        return "Helicase_nuclease"
    if acc == "A0A009PSZ3":
        return "Other_Za_like"
    if acc == "A0A6J6L6F9":
        return "Other_Za_like"
    if acc == "A0A1I0Y641":
        return "Other_Za_like"
    if acc == "A0A7W4FGZ6":
        return "Other_Za_like"

    # 1. ZorC (EH_Signature PF15611 or explicit ZorC description)
    if "PF15611" in arch or "zorc" in desc or "eh_signature" in desc or "eh domain" in desc:
        return "ZorC"

    # 2. Small UvrD-type helicase (PF00580 / PF13361 / DNA 3'-5' helicase)
    if "PF00580" in arch or "PF13361" in arch or "dna 3'-5' helicase" in desc:
        return "UvrD_helicase"

    # 3. XPB/SF2 helicase (PF04851 ResIII or PF00271 Helicase_C without MTES_1575/DUF559 nuclease)
    if ("PF04851" in arch or "PF00271" in arch or "dead/deah" in desc or "dna repair helicase" in desc) and \
       ("PF18741" not in arch and "PF04480" not in arch and "PF13086" not in arch and "PF13087" not in arch):
        return "XPB_SF2_helicase"

    # 4. Helicase-nuclease (MTES_1575 PF18741, DUF559 PF04480, AAA_11/12/22/30 PF13086/PF13087/PF13401/PF13604, DUF2075)
    if any(pf in arch for pf in ("PF18741", "PF04480", "PF13086", "PF13087", "PF13401", "PF13604", "PF13245")) or \
       ("helicase" in desc and "nuclease" in desc) or "dna2/nam7" in desc or "duf2075" in desc or "type iii restriction" in desc:
        return "Helicase_nuclease"

    # 5. GHKL ATPase (HATPase_c PF02518 or explicit GHKL/gyrase/HSP90 annotation, or c2_GHKL_ATPase-only)
    if "PF02518" in arch or "histidine kinase" in desc or "gyrase" in desc or "ghkl" in desc or \
       ("atpase-like" in desc) or (src == "c2_GHKL_ATPase" and "c2_CapK_kinase" not in all_srcs and v.get("phylum") != "Pseudomonadota"):
        return "GHKL_ATPase"
    if src == "c2_GHKL_ATPase" and "c2_CapK_kinase" not in all_srcs:
        return "GHKL_ATPase"

    # 6. CapK kinase / ATP-binding ~300-400 aa Pseudomonadota family (note overlap with GHKL in UniProt)
    if src in ("c2_CapK_kinase", "sub_capk_ghkl") or ("c2_CapK_kinase" in all_srcs and "atp-binding protein" in desc):
        return "CapK_kinase"

    # 7. Small nuclease-like (200-300 aa mostly Bacillota/Cyanobacteriota/Actinomycetota, PD-(D/E)XK or c2_Small_nuclease_like)
    if src in ("c2_Small_nuclease_like", "sub_small_nuc") or "pd-(d/e)xk" in desc or ("nuclease" in desc and plen <= 350):
        if plen <= 350:
            return "Small_nuclease_like"

    # 8. Remaining helicases / ATPases / uncharacterized / wHTH
    if "helicase" in desc or src in ("c2_XPB_SF2_helicase", "sub_xpb"):
        return "XPB_SF2_helicase"
    if "c2_Helicase_nuclease" in all_srcs and plen >= 450:
        return "Helicase_nuclease"
    return "Other_Za_like"


def hmm_align_to_pf02295(seqs_dict, pf02295_hmm, tag):
    """
    Align every sequence to PF02295.hmm using hmmsearch --max (local profile alignment)
    and return a dict acc -> {hmm_map: {hmm_pos(1..67): aa}, seq_pos_map: {hmm_pos: 1-based seq_pos}, score, evalue, hmmfrom, hmmto}.
    """
    fa_path = os.path.join(WORK_DIR, f"{tag}_for_pf02295.faa")
    write_fasta(list(seqs_dict.items()), fa_path)
    out = subprocess.run(
        ["hmmsearch", "--max", "-E", "10000", "--domE", "10000", pf02295_hmm, fa_path],
        capture_output=True, text=True, check=True,
    ).stdout

    # Parse domain alignments (best domain per target sequence)
    results = {}
    cur_acc = None
    cur_score = None
    cur_evalue = None
    cur_hmmfrom = None
    cur_hmmto = None
    cur_alifrom = None
    cur_alito = None
    in_dom = False
    q_lines = []
    t_lines = []
    q_starts = []
    t_starts = []

    def flush():
        if cur_acc is None or not q_lines:
            return
        if cur_acc in results and results[cur_acc]["score"] >= cur_score:
            return
        hmm_map = {}
        seq_pos_map = {}
        h_pos = q_starts[0]
        s_pos = t_starts[0]
        for ql, tl in zip(q_lines, t_lines):
            for qc, tc in zip(ql, tl):
                if qc != ".":
                    if tc != "-":
                        hmm_map[h_pos] = tc.upper()
                        seq_pos_map[h_pos] = s_pos
                    else:
                        hmm_map[h_pos] = "-"
                    h_pos += 1
                if tc != "-":
                    s_pos += 1
        results[cur_acc] = {
            "score": cur_score,
            "evalue": cur_evalue,
            "hmmfrom": cur_hmmfrom,
            "hmmto": cur_hmmto,
            "alifrom": cur_alifrom,
            "alito": cur_alito,
            "hmm_map": hmm_map,
            "seq_pos_map": seq_pos_map,
        }

    lines = out.splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith(">> "):
            flush()
            cur_acc = ln[3:].strip().split()[0]
            cur_score = -999.0
            cur_evalue = 999.0
            q_lines, t_lines, q_starts, t_starts = [], [], [], []
            in_dom = False
        elif cur_acc is not None and ln.startswith("  == domain "):
            flush()
            q_lines, t_lines, q_starts, t_starts = [], [], [], []
            m = re.search(r"score:\s*([-\d.]+)\s*bits;\s*conditional E-value:\s*([\deE.+-]+)", ln)
            cur_score = float(m.group(1)) if m else -999.0
            cur_evalue = float(m.group(2)) if m else 999.0
            in_dom = True
        elif in_dom and ln.strip().startswith("z-alpha "):
            p = ln.split()
            if len(p) >= 4 and p[1].isdigit():
                q_starts.append(int(p[1]))
                q_lines.append(p[2])
                if len(q_starts) == 1:
                    cur_hmmfrom = int(p[1])
                cur_hmmto = int(p[3])
                # Skip match line, read target line
                if i + 2 < len(lines):
                    tp = lines[i + 2].split()
                    if len(tp) >= 4 and tp[1].isdigit():
                        t_starts.append(int(tp[1]))
                        t_lines.append(tp[2])
                        if len(t_starts) == 1:
                            cur_alifrom = int(tp[1])
                        cur_alito = int(tp[3])
                i += 2
        elif ln.startswith("Internal pipeline statistics summary:"):
            flush()
            break
        i += 1
    flush()
    return results


def mafft_anchor_align_to_pf02295(seqs_dict, seed_aln_path, tag):
    """
    Globally align every sequence to the curated PF02295_seed.sto MSA using `mafft --add`
    (WITHOUT --keeplength so no residue is ever dropped and 1-based raw indices are exact).
    Unlike local PF02295 hmmsearch (which truncates before the bacterial aromatic beta-wing
    on ~94% of domains), global MAFFT --add reliably registers BOTH alpha3 and the beta-wing
    (including W195 and P192-P193 / Y-F-W replacements).
    Returns: acc -> {hmm_map: {1..67: aa/'-'}, seq_pos_map: {1..67: 1-based raw idx}, score: None}
    """
    fa_path = os.path.join(WORK_DIR, f"{tag}_for_mafft_add.faa")
    afa_path = os.path.join(WORK_DIR, f"{tag}_mafft_add.afa")
    write_fasta(list(seqs_dict.items()), fa_path)
    run_cmd(["mafft", "--add", fa_path, "--thread", "4", seed_aln_path], stdout_path=afa_path)

    aln = AlignIO.read(afa_path, "fasta")
    seed_ids = set(read_fasta(seed_aln_path).keys())
    by_id = {rec.id: str(rec.seq).upper() for rec in aln}
    adar_aln = by_id["DSRAD_HUMAN/135-201"]

    # Map PF02295/ADAR1 ungapped positions 1..67 (ADAR1 135..201) -> alignment column index
    ref_col = {}
    rp = 0
    for ci, ch in enumerate(adar_aln):
        if ch != "-":
            rp += 1
            ref_col[rp] = ci

    results = {}
    for acc in seqs_dict:
        s = by_id.get(acc)
        if not s:
            results[acc] = {"hmm_map": {}, "seq_pos_map": {}}
            continue
        # Map alignment column -> 1-based raw sequence position
        col_to_raw = {}
        raw_p = 0
        for ci, ch in enumerate(s):
            if ch != "-":
                raw_p += 1
                col_to_raw[ci] = raw_p
        hmm_map = {}
        seq_pos_map = {}
        for hp, ci in ref_col.items():
            ch = s[ci]
            hmm_map[hp] = ch
            if ch != "-":
                seq_pos_map[hp] = col_to_raw[ci]
        results[acc] = {"hmm_map": hmm_map, "seq_pos_map": seq_pos_map}
    return results


def hmm_score_pf02295(seqs_dict, pf02295_hmm, tag):
    """Score every sequence against PF02295.hmm (local --max) and return acc -> (bit_score, i_evalue)."""
    fa_path = os.path.join(WORK_DIR, f"{tag}_pf02295_score.faa")
    dom_path = os.path.join(WORK_DIR, f"{tag}_pf02295_score.domtbl")
    write_fasta(list(seqs_dict.items()), fa_path)
    run_cmd([
        "hmmsearch", "--max", "--noali", "-E", "10000", "--domE", "10000",
        "--domtblout", dom_path, pf02295_hmm, fa_path,
    ])
    scores = {}
    with open(dom_path) as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p = ln.split()
            acc = p[0]
            sc = float(p[13])
            ev = float(p[12])
            if acc not in scores or sc > scores[acc][0]:
                scores[acc] = (sc, ev)
    return scores


def mask_sequence(seq, seq_pos_map, hmm_positions_to_mask):
    chars = list(seq)
    for hp in hmm_positions_to_mask:
        if hp in seq_pos_map:
            idx = seq_pos_map[hp] - 1
            if 0 <= idx < len(chars):
                chars[idx] = "X"
    return "".join(chars)


def run_cl0123_competition(seqs_dict, hmm_db, tag, evalue_cut=10.0, use_max=False, z_fixed=832):
    """Run hmmsearch with CL0123+extras against seqs_dict with fixed -Z for cohort-comparable E-values."""
    fa_path = os.path.join(WORK_DIR, f"comp_{tag}.faa")
    dom_path = os.path.join(WORK_DIR, f"comp_{tag}.domtbl")
    write_fasta(list(seqs_dict.items()), fa_path)
    cmd = [
        "hmmsearch", "--noali", "--cpu", "4",
        "-Z", str(z_fixed), "--domZ", str(z_fixed),
        "-E", str(evalue_cut), "--domE", str(evalue_cut),
        "--domtblout", dom_path,
    ]
    if use_max:
        cmd.append("--max")
    cmd.extend([hmm_db, fa_path])
    run_cmd(cmd)

    # target -> dict(qacc -> (best_iEvalue, best_score, qid))
    hits = collections.defaultdict(dict)
    with open(dom_path) as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p = ln.split()
            tgt = p[0]
            qid = p[3]
            qacc = p[4].split(".")[0]
            i_ev = float(p[12])
            sc = float(p[13])
            prev = hits[tgt].get(qacc)
            if prev is None or i_ev < prev[0] or (i_ev == prev[0] and sc > prev[1]):
                hits[tgt][qacc] = (i_ev, sc, qid)

    best_e_counts = collections.Counter()
    best_s_counts = collections.Counter()
    pf02295_best_e = 0
    pf02295_best_s = 0
    pf02295_top5 = 0
    pf02295_any = 0
    pf02295_scores = []
    pf02295_ranks = []
    delta_scores = []
    per_target = {}

    for tgt in seqs_dict:
        th = hits.get(tgt, {})
        if not th:
            best_e_counts["NO_HIT"] += 1
            best_s_counts["NO_HIT"] += 1
            per_target[tgt] = {"best_e": "NO_HIT", "best_s": "NO_HIT", "pf02295_rank": None, "pf02295_score": None}
            continue
        ranked_e = sorted(th.items(), key=lambda x: (x[1][0], -x[1][1]))
        ranked_s = sorted(th.items(), key=lambda x: (-x[1][1], x[1][0]))

        be_acc, (be_ev, be_sc, be_id) = ranked_e[0]
        bs_acc, (bs_ev, bs_sc, bs_id) = ranked_s[0]
        best_e_counts[f"{be_acc} ({be_id})"] += 1
        best_s_counts[f"{bs_acc} ({bs_id})"] += 1

        if be_acc == "PF02295":
            pf02295_best_e += 1
        if bs_acc == "PF02295":
            pf02295_best_s += 1

        pf_rank = None
        pf_sc = None
        pf_ev = None
        for r_idx, (qa, (ev, sc, _)) in enumerate(ranked_e, 1):
            if qa == "PF02295":
                pf_rank = r_idx
                pf_sc = sc
                pf_ev = ev
                break
        if pf_rank is not None:
            pf02295_any += 1
            pf02295_ranks.append(pf_rank)
            pf02295_scores.append(pf_sc)
            if pf_rank <= 5:
                pf02295_top5 += 1
            # Delta vs best non-PF02295 hit
            other = [sc for qa, (_, sc, _) in ranked_s if qa != "PF02295"]
            if other:
                delta_scores.append(pf_sc - other[0])

        per_target[tgt] = {
            "best_e": f"{be_acc} ({be_id})",
            "best_e_val": be_ev,
            "best_e_score": be_sc,
            "best_s": f"{bs_acc} ({bs_id})",
            "best_s_score": bs_sc,
            "pf02295_rank": pf_rank,
            "pf02295_score": pf_sc,
            "pf02295_evalue": pf_ev,
        }

    n = len(seqs_dict)
    summary = {
        "n_queries": n,
        "pf02295_best_by_evalue": pf02295_best_e,
        "pf02295_best_by_evalue_pct": round(100.0 * pf02295_best_e / n, 2) if n else 0.0,
        "pf02295_best_by_bitscore": pf02295_best_s,
        "pf02295_best_by_bitscore_pct": round(100.0 * pf02295_best_s / n, 2) if n else 0.0,
        "pf02295_top5_by_evalue": pf02295_top5,
        "pf02295_any_hit_E10": pf02295_any,
        "pf02295_median_score": round(float(np.median(pf02295_scores)), 2) if pf02295_scores else None,
        "pf02295_median_rank": round(float(np.median(pf02295_ranks)), 2) if pf02295_ranks else None,
        "median_delta_bitscore_vs_best_non_pf02295": round(float(np.median(delta_scores)), 2) if delta_scores else None,
        "top20_winners_by_evalue": [{"family": k, "count": v, "pct": round(100.0 * v / n, 2)} for k, v in best_e_counts.most_common(20)],
        "top15_winners_by_bitscore": [{"family": k, "count": v, "pct": round(100.0 * v / n, 2)} for k, v in best_s_counts.most_common(15)],
    }
    return summary, per_target


def shannon_entropy(aas):
    """Shannon entropy in bits (base 2) ignoring gaps/X."""
    clean = [a for a in aas if a in MAX_ASA]
    n = len(clean)
    if n == 0:
        return None
    cnt = collections.Counter(clean)
    return -sum((c / n) * math.log2(c / n) for c in cnt.values())


def effective_n_aa(aas):
    ent = shannon_entropy(aas)
    return (2.0 ** ent) if ent is not None else None


def arbitrary_triad_control(triad_pos_hmm_maps, all_bact_hmm_maps, weak_hmm_maps, iclr_hmm_maps, struct_info):
    """
    Enumerate ALL 3-position combinations (i,j,k) among well-covered PF02295 HMM columns
    and test enrichment of the modal 3-residue tuple (a,b,c) vs:
      (1) independent site-wise background frequencies in weak_controls_1500
      (2) exact 3-residue matches in weak_controls_1500
      (3) independent site-wise background frequencies in IclR_offtarget_control
    Also compare (N173, Y177, W195) explicitly against:
      - ALL triples
      - buried hydrophobic core triples
      - solvent-exposed non-contact triples
    """
    # Select PF02295 columns with >=60% occupancy in bacterial triad+ and >=40% in weak/IclR controls
    cols = []
    for hp in range(1, 68):
        cov_t = sum(1 for m in triad_pos_hmm_maps if m.get(hp, "-") in MAX_ASA) / len(triad_pos_hmm_maps)
        cov_w = sum(1 for m in weak_hmm_maps if m.get(hp, "-") in MAX_ASA) / len(weak_hmm_maps)
        cov_i = sum(1 for m in iclr_hmm_maps if m.get(hp, "-") in MAX_ASA) / len(iclr_hmm_maps)
        if cov_t >= 0.60 and cov_w >= 0.40 and cov_i >= 0.40:
            cols.append(hp)
    # Force inclusion of the 3 triad sites (N173=39, Y177=43, W195=61) regardless of weak-control wing coverage
    for hp in (39, 43, 61):
        if hp not in cols:
            cols.append(hp)
    cols = sorted(set(cols))

    # Precompute modal AA & frequencies in triad+, all_bact, weak, iclr
    # Use pseudo-count 0.5/20 = 0.025 (or Laplace +0.5/len) to avoid division by zero
    modal_aa = {}
    freq_t, freq_all, freq_w, freq_i = {}, {}, {}, {}
    for hp in cols:
        at = [m[hp] for m in triad_pos_hmm_maps if m.get(hp, "-") in MAX_ASA]
        aa = [m[hp] for m in all_bact_hmm_maps if m.get(hp, "-") in MAX_ASA]
        aw = [m[hp] for m in weak_hmm_maps if m.get(hp, "-") in MAX_ASA]
        ai = [m[hp] for m in iclr_hmm_maps if m.get(hp, "-") in MAX_ASA]
        ct = collections.Counter(at)
        ca = collections.Counter(aa)
        cw = collections.Counter(aw)
        ci = collections.Counter(ai)
        top_a = ct.most_common(1)[0][0]
        modal_aa[hp] = top_a
        freq_t[hp] = (ct[top_a]) / len(at)
        freq_all[hp] = (ca[top_a]) / len(aa)
        freq_w[hp] = (cw[top_a] + 0.5) / (len(aw) + 10.0)
        freq_i[hp] = (ci[top_a] + 0.5) / (len(ai) + 10.0)

    # Enumerate triples using all_bact (unbiased with respect to triad selection!) AND triad+
    n_triples = 0
    all_bact_results = []
    nyw_tuple = (39, 43, 61)  # N173, Y177, W195

    # Pre-extract per-column lists of characters for fast exact triple counting
    col_vecs_all = {hp: [m.get(hp, "-") for m in all_bact_hmm_maps] for hp in cols}
    col_vecs_w = {hp: [m.get(hp, "-") for m in weak_hmm_maps] for hp in cols}
    col_vecs_t = {hp: [m.get(hp, "-") for m in triad_pos_hmm_maps] for hp in cols}
    n_all = len(all_bact_hmm_maps)
    n_w = len(weak_hmm_maps)
    n_t = len(triad_pos_hmm_maps)

    per_pos_cls = struct_info["per_pos"]
    triples_all = []
    import itertools
    for i, j, k in itertools.combinations(cols, 3):
        n_triples += 1
        ai, aj, ak = modal_aa[i], modal_aa[j], modal_aa[k]
        # Exact counts in all_bact (Wait: to avoid conditioning on triad+, also compute modal in all_bact)
        # For clean comparison, test (ai,aj,ak) where modal is chosen in all_bact!
        vi_a, vj_a, vk_a = col_vecs_all[i], col_vecs_all[j], col_vecs_all[k]
        vi_w, vj_w, vk_w = col_vecs_w[i], col_vecs_w[j], col_vecs_w[k]

        obs_all = sum(1 for x in range(n_all) if vi_a[x] == ai and vj_a[x] == aj and vk_a[x] == ak)
        f_obs_all = obs_all / n_all
        exp_w_indep = freq_w[i] * freq_w[j] * freq_w[k]
        exp_i_indep = freq_i[i] * freq_i[j] * freq_i[k]
        obs_w_exact = sum(1 for x in range(n_w) if vi_w[x] == ai and vj_w[x] == aj and vk_w[x] == ak)
        f_w_exact = (obs_w_exact + 0.5) / (n_w + 1.0)

        enr_w_indep = f_obs_all / exp_w_indep
        enr_i_indep = f_obs_all / exp_i_indep
        enr_w_exact = f_obs_all / f_w_exact

        # Classify triple by 1QBJ structural class
        clss = {per_pos_cls[p]["structural_class"] for p in (i, j, k) if p in per_pos_cls}
        if (i, j, k) == nyw_tuple:
            tcat = "ADAR1_triad_NYW"
        elif clss == {"buried_core"}:
            tcat = "buried_core_3"
        elif clss == {"solvent_exposed"}:
            tcat = "solvent_exposed_3"
        elif clss <= {"contact_9", "other_dna_contact"}:
            tcat = "dna_contact_3"
        else:
            tcat = "mixed_3"

        triples_all.append({
            "hmm_pos": [i, j, k],
            "pdb_pos": [i + ADAR1_OFFSET, j + ADAR1_OFFSET, k + ADAR1_OFFSET],
            "motif": f"{ai}{i+ADAR1_OFFSET}-{aj}{j+ADAR1_OFFSET}-{ak}{k+ADAR1_OFFSET}",
            "category": tcat,
            "obs_all_bact": obs_all,
            "frac_all_bact": round(f_obs_all, 4),
            "obs_weak_exact": obs_w_exact,
            "enr_vs_weak_indep": round(enr_w_indep, 2),
            "enr_vs_weak_exact": round(enr_w_exact, 2),
            "enr_vs_iclr_indep": round(enr_i_indep, 2),
            "exp_weak_indep_pct": round(100.0 * exp_w_indep, 4),
        })

    # Rank by enrichment vs weak independent background, and vs exact weak matches
    by_indep = sorted(triples_all, key=lambda x: -x["enr_vs_weak_indep"])
    by_exact = sorted(triples_all, key=lambda x: -x["enr_vs_weak_exact"])
    by_iclr = sorted(triples_all, key=lambda x: -x["enr_vs_iclr_indep"])

    # Also evaluate exact ADAR1 N173-Y177-W195 tuple explicitly (even if modal AA differs in all_bact)
    nyw_obs_all = sum(1 for x in range(n_all) if col_vecs_all[39][x] == "N" and col_vecs_all[43][x] == "Y" and col_vecs_all[61][x] == "W")
    nyw_obs_w = sum(1 for x in range(n_w) if col_vecs_w[39][x] == "N" and col_vecs_w[43][x] == "Y" and col_vecs_w[61][x] == "W")
    nyw_obs_t = sum(1 for x in range(n_t) if col_vecs_t[39][x] == "N" and col_vecs_t[43][x] == "Y" and col_vecs_t[61][x] == "W")
    # Independent frequencies of literal N, Y, W in weak & iclr
    def lit_freq(maps, hp, aa):
        xs = [m[hp] for m in maps if m.get(hp, "-") in MAX_ASA]
        return (sum(1 for x in xs if x == aa) + 0.5) / (len(xs) + 10.0), sum(1 for x in xs if x == aa), len(xs)
    fw_n, nw_n, tw_n = lit_freq(weak_hmm_maps, 39, "N")
    fw_y, nw_y, tw_y = lit_freq(weak_hmm_maps, 43, "Y")
    fw_w, nw_w, tw_w = lit_freq(weak_hmm_maps, 61, "W")
    fi_n, ni_n, ti_n = lit_freq(iclr_hmm_maps, 39, "N")
    fi_y, ni_y, ti_y = lit_freq(iclr_hmm_maps, 43, "Y")
    fi_w, ni_w, ti_w = lit_freq(iclr_hmm_maps, 61, "W")

    nyw_enr_w_indep = (nyw_obs_all / n_all) / (fw_n * fw_y * fw_w)
    nyw_enr_i_indep = (nyw_obs_all / n_all) / (fi_n * fi_y * fi_w)
    nyw_enr_w_exact = (nyw_obs_all / n_all) / ((nyw_obs_w + 0.5) / (n_w + 1.0))

    rank_indep = sum(1 for t in triples_all if t["enr_vs_weak_indep"] > nyw_enr_w_indep) + 1
    rank_exact = sum(1 for t in triples_all if t["enr_vs_weak_exact"] > nyw_enr_w_exact) + 1
    rank_iclr = sum(1 for t in triples_all if t["enr_vs_iclr_indep"] > nyw_enr_i_indep) + 1

    # Summary by structural class
    cat_summary = {}
    for cat in ("ADAR1_triad_NYW", "buried_core_3", "solvent_exposed_3", "dna_contact_3", "mixed_3"):
        sub = [t for t in triples_all if t["category"] == cat]
        if sub:
            vals = [t["enr_vs_weak_indep"] for t in sub]
            cat_summary[cat] = {
                "n_triples": len(sub),
                "median_enr_vs_weak_indep": round(float(np.median(vals)), 2),
                "p95_enr_vs_weak_indep": round(float(np.percentile(vals, 95)), 2),
                "max_enr_vs_weak_indep": round(float(max(vals)), 2),
                "n_beating_NYW": sum(1 for v in vals if v > nyw_enr_w_indep),
            }

    return {
        "n_columns_tested": len(cols),
        "columns_pdb_pos": [c + ADAR1_OFFSET for c in cols],
        "n_triples_tested": n_triples,
        "modal_at_NYW_in_all_bact": {
            "N173": modal_aa.get(39), "Y177": modal_aa.get(43), "W195": modal_aa.get(61),
        },
        "literal_NYW": {
            "obs_all_bact": nyw_obs_all,
            "n_all_bact": n_all,
            "frac_all_bact": round(nyw_obs_all / n_all, 4),
            "obs_weak_exact": nyw_obs_w,
            "n_weak": n_w,
            "weak_site_freqs": {
                "N173": {"count": nw_n, "n": tw_n, "pct": round(100.0 * nw_n / tw_n, 2)},
                "Y177": {"count": nw_y, "n": tw_y, "pct": round(100.0 * nw_y / tw_y, 2)},
                "W195": {"count": nw_w, "n": tw_w, "pct": round(100.0 * nw_w / tw_w, 2)},
            },
            "iclr_site_freqs": {
                "N173": {"count": ni_n, "n": ti_n, "pct": round(100.0 * ni_n / ti_n, 2)},
                "Y177": {"count": ni_y, "n": ti_y, "pct": round(100.0 * ni_y / ti_y, 2)},
                "W195": {"count": ni_w, "n": ti_w, "pct": round(100.0 * ni_w / ti_w, 2)},
            },
            "expected_weak_indep_pct": round(100.0 * fw_n * fw_y * fw_w, 4),
            "enr_vs_weak_indep": round(nyw_enr_w_indep, 2),
            "enr_vs_weak_exact": round(nyw_enr_w_exact, 2),
            "enr_vs_iclr_indep": round(nyw_enr_i_indep, 2),
            "rank_vs_weak_indep": f"{rank_indep}/{n_triples}",
            "pct_rank_vs_weak_indep": round(100.0 * (1.0 - (rank_indep - 1) / n_triples), 2),
            "n_triples_beating_NYW_weak_indep": rank_indep - 1,
            "rank_vs_weak_exact": f"{rank_exact}/{n_triples}",
            "n_triples_beating_NYW_weak_exact": rank_exact - 1,
            "rank_vs_iclr_indep": f"{rank_iclr}/{n_triples}",
            "n_triples_beating_NYW_iclr_indep": rank_iclr - 1,
        },
        "by_structural_class": cat_summary,
        "top20_by_enr_vs_weak_indep": by_indep[:20],
        "top15_by_enr_vs_weak_exact": by_exact[:15],
        "top15_by_enr_vs_iclr_indep": by_iclr[:15],
    }


def compute_sitewise_conservation(corpus_records, hmm_alns, struct_info):
    """Per-carrier-family and global conservation across all 9 ADAR1 Z-contact sites + entropy test."""
    contact_order = [169, 170, 173, 174, 177, 191, 192, 193, 195]
    per_family = {}
    groups = collections.defaultdict(list)
    for r in corpus_records:
        groups[r["carrier"]].append(r)

    # Also add pooled groups
    groups["ALL_CURATED"] = list(corpus_records)
    groups["ALL_TRIAD_POS"] = [r for r in corpus_records if r["triad_pos"]]
    groups["ALL_TRIAD_NEG"] = [r for r in corpus_records if not r["triad_pos"]]
    groups["PRO_WING_SUBTYPE"] = [r for r in corpus_records if r["wing_subtype"] == "PP_wing"]
    groups["AROM_WING_SUBTYPE"] = [r for r in corpus_records if r["wing_subtype"] == "Aromatic_wing"]

    for fam, items in sorted(groups.items()):
        n = len(items)
        if n == 0:
            continue
        maps = [hmm_alns[r["acc"]]["hmm_map"] for r in items]

        # Exact counts at 9 contact sites
        sites = {}
        for pdb_p in contact_order:
            hp = pdb_p - ADAR1_OFFSET
            ref_aa = CONTACT_9_PDB[pdb_p]
            aas = [m.get(hp, "-") for m in maps]
            non_gap = [a for a in aas if a in MAX_ASA]
            cnt = collections.Counter(non_gap)
            n_ng = len(non_gap)
            sites[f"{ref_aa}{pdb_p}"] = {
                "ref_aa": ref_aa,
                "pdb_pos": pdb_p,
                "n_covered": n_ng,
                "ref_match_count": cnt[ref_aa],
                "ref_match_pct": round(100.0 * cnt[ref_aa] / n_ng, 1) if n_ng else 0.0,
                "entropy_bits": round(shannon_entropy(non_gap), 3) if n_ng else None,
                "top5": [{"aa": a, "count": c, "pct": round(100.0 * c / n_ng, 1)} for a, c in cnt.most_common(5)],
            }

        # Combined motif retention
        n_nyw = sum(1 for m in maps if m.get(39) == "N" and m.get(43) == "Y" and m.get(61) == "W")
        n_ny = sum(1 for m in maps if m.get(39) == "N" and m.get(43) == "Y")
        n_w = sum(1 for m in maps if m.get(61) == "W")
        n_pp = sum(1 for m in maps if m.get(58) == "P" and m.get(59) == "P")
        n_p192 = sum(1 for m in maps if m.get(58) == "P")
        n_p193 = sum(1 for m in maps if m.get(59) == "P")
        n_t191_ts = sum(1 for m in maps if m.get(57) in ("T", "S"))
        # Basic phosphate ladder: K169 (35), K170 (36), R174 (40)
        pos_counts = [
            sum(1 for hp in (35, 36, 40) if m.get(hp, "-") in BASIC_KR)
            for m in maps
        ]
        n_kkr_exact = sum(1 for m in maps if m.get(35) == "K" and m.get(36) == "K" and m.get(40) == "R")
        n_kkr_3of3_kr = sum(1 for c in pos_counts if c == 3)
        n_kkr_ge2_kr = sum(1 for c in pos_counts if c >= 2)
        n_k169_kr = sum(1 for m in maps if m.get(35) in BASIC_KR)
        n_k170_kr = sum(1 for m in maps if m.get(36) in BASIC_KR)
        n_r174_kr = sum(1 for m in maps if m.get(40) in BASIC_KR)

        # Aromatic beta-wing signature (F/Y/W at hmm_pos 59 or 60 before W61)
        n_arom_wing = sum(1 for m in maps if m.get(61) == "W" and (m.get(60) in ("Y", "F") or m.get(59) in ("Y", "F")) and not (m.get(58) == "P" and m.get(59) == "P"))

        per_family[fam] = {
            "n": n,
            "n_NYW": n_nyw, "pct_NYW": round(100.0 * n_nyw / n, 1),
            "n_NY": n_ny, "pct_NY": round(100.0 * n_ny / n, 1),
            "n_W195": n_w, "pct_W195": round(100.0 * n_w / n, 1),
            "n_P192_P193": n_pp, "pct_P192_P193": round(100.0 * n_pp / n, 1),
            "n_P192": n_p192, "pct_P192": round(100.0 * n_p192 / n, 1),
            "n_P193": n_p193, "pct_P193": round(100.0 * n_p193 / n, 1),
            "n_arom_wing": n_arom_wing, "pct_arom_wing": round(100.0 * n_arom_wing / n, 1),
            "n_T191_TS": n_t191_ts, "pct_T191_TS": round(100.0 * n_t191_ts / n, 1),
            "n_KKR_exact": n_kkr_exact, "pct_KKR_exact": round(100.0 * n_kkr_exact / n, 1),
            "n_KKR_3of3_KR": n_kkr_3of3_kr, "pct_KKR_3of3_KR": round(100.0 * n_kkr_3of3_kr / n, 1),
            "n_KKR_ge2_KR": n_kkr_ge2_kr, "pct_KKR_ge2_KR": round(100.0 * n_kkr_ge2_kr / n, 1),
            "pct_K169_KR": round(100.0 * n_k169_kr / n, 1),
            "pct_K170_KR": round(100.0 * n_k170_kr / n, 1),
            "pct_R174_KR": round(100.0 * n_r174_kr / n, 1),
            "sites": sites,
        }

    # Entropy / relative evolutionary rate comparison: contact sites vs buried core vs solvent-exposed
    def entropy_vs_surface(items, label):
        maps = [hmm_alns[r["acc"]]["hmm_map"] for r in items]
        by_cls = collections.defaultdict(list)
        all_sites = []
        for hp in range(1, 68):
            if hp not in struct_info["per_pos"]:
                continue
            aas = [m.get(hp, "-") for m in maps]
            n_ng = sum(1 for a in aas if a in MAX_ASA)
            if n_ng < max(5, int(0.5 * len(items))):
                continue
            ent = shannon_entropy(aas)
            si = struct_info["per_pos"][hp]
            rec = {
                "hmm_pos": hp,
                "pdb_pos": si["pdb_pos"],
                "adar1_aa": si["aa"],
                "structural_class": si["structural_class"],
                "rsa_free": si["rsa_free"],
                "min_dna_dist_A": si["min_dna_dist_A"],
                "entropy_bits": round(ent, 3),
                "n_covered": n_ng,
            }
            all_sites.append(rec)
            by_cls[si["structural_class"]].append(ent)

        surf_ents = by_cls["solvent_exposed"]
        core_ents = by_cls["buried_core"]
        surf_med = float(np.median(surf_ents)) if surf_ents else None
        core_med = float(np.median(core_ents)) if core_ents else None

        # Relative entropy ratio (site entropy / median solvent-exposed entropy)
        for rec in all_sites:
            rec["rel_entropy_vs_surface"] = round(rec["entropy_bits"] / surf_med, 3) if surf_med else None

        c9_ents = [r["entropy_bits"] for r in all_sites if r["structural_class"] == "contact_9"]
        u_surf, p_surf = stats.mannwhitneyu(c9_ents, surf_ents, alternative="less") if (c9_ents and surf_ents) else (None, None)
        u_core, p_core = stats.mannwhitneyu(c9_ents, core_ents, alternative="less") if (c9_ents and core_ents) else (None, None)

        return {
            "subset": label,
            "n_seqs": len(items),
            "median_entropy_solvent_exposed": round(surf_med, 3) if surf_med is not None else None,
            "n_solvent_exposed_sites": len(surf_ents),
            "median_entropy_buried_core": round(core_med, 3) if core_med is not None else None,
            "n_buried_core_sites": len(core_ents),
            "median_entropy_contact_9": round(float(np.median(c9_ents)), 3) if c9_ents else None,
            "mannwhitney_contact9_vs_surface_less": {"U": float(u_surf), "p": float(p_surf)} if p_surf is not None else None,
            "mannwhitney_contact9_vs_core_less": {"U": float(u_core), "p": float(p_core)} if p_core is not None else None,
            "contact_9_relative_to_surface": [r for r in all_sites if r["structural_class"] == "contact_9"],
        }

    entropy_tests = {
        "ALL_CURATED": entropy_vs_surface(corpus_records, "ALL_CURATED"),
        "ALL_CURATED_NON_TRIAD_CONDITIONED_HELNUC": entropy_vs_surface(
            [r for r in corpus_records if r["carrier"] == "Helicase_nuclease"], "Helicase_nuclease"
        ),
        "XPB_SF2_helicase": entropy_vs_surface(
            [r for r in corpus_records if r["carrier"] == "XPB_SF2_helicase"], "XPB_SF2_helicase"
        ),
        "ZorC": entropy_vs_surface(
            [r for r in corpus_records if r["carrier"] == "ZorC"], "ZorC"
        ),
        "Small_nuclease_like": entropy_vs_surface(
            [r for r in corpus_records if r["carrier"] == "Small_nuclease_like"], "Small_nuclease_like"
        ),
        "CapK_kinase": entropy_vs_surface(
            [r for r in corpus_records if r["carrier"] == "CapK_kinase"], "CapK_kinase"
        ),
    }

    return {"per_family": per_family, "entropy_tests": entropy_tests}


def parse_newick_clade_tests(tree_path, label_map):
    """
    Use Biopython Phylo to compute unrooted bipartition / monophyly statistics:
    - After rooting on canonical wHTH outgroups (midpoint/outgroup rooting),
      check monophyly, largest clade fraction, and UFBoot/SH-aLRT support values.
    """
    from Bio import Phylo
    tree = Phylo.read(tree_path, "newick")
    all_tips = {t.name for t in tree.get_terminals()}

    # Compute unrooted split-based best clade purity & recall for each group
    # (exact tree topology metric invariant to rooting!)
    groups = collections.defaultdict(set)
    for tip in all_tips:
        g = label_map.get(tip, "UNKNOWN")
        groups[g].add(tip)

    # Also composite groups
    euk_vir_za = groups["EUK_Za"] | groups["VIR_Za"] | groups["CAPSASPORA_Za"]
    euk_vir_all = euk_vir_za | groups["EUK_Zb"]
    bact_pos = groups["BACT_triad_pos"]
    bact_neg = groups["BACT_triad_neg"] | groups["LAC_ctrl"]
    bact_all = bact_pos | bact_neg
    out_all = groups["OUT_wHTH"] | groups["OUT_IclR"]

    targets = {
        "EUK_VIR_Za_only": euk_vir_za,
        "EUK_VIR_Za_plus_Zb": euk_vir_all,
        "EUK_Zb_only": groups["EUK_Zb"],
        "BACT_all": bact_all,
        "BACT_triad_pos": bact_pos,
        "EUK_VIR_Za_plus_BACT_all": euk_vir_za | bact_all,
        "EUK_VIR_Za_plus_BACT_triad_pos": euk_vir_za | bact_pos,
        "OUT_wHTH_plus_IclR": out_all,
    }

    # Enumerate all bipartitions (internal branches)
    bipartitions = []
    for cl in tree.get_nonterminals():
        if cl == tree.root:
            continue
        side_a = {t.name for t in cl.get_terminals()}
        side_b = all_tips - side_a
        bipartitions.append((side_a, side_b, cl.name or "", cl.confidence))

    metrics = {}
    for gname, gset in targets.items():
        if len(gset) < 2:
            continue
        exact_mono = False
        best_f1 = 0.0
        best_info = None
        for sa, sb, lbl, conf in bipartitions:
            for s in (sa, sb):
                inter = len(s & gset)
                if inter == 0:
                    continue
                if s == gset:
                    exact_mono = True
                prec = inter / len(s)
                rec = inter / len(gset)
                f1 = 2 * prec * rec / (prec + rec)
                if f1 > best_f1 or (f1 == best_f1 and (best_info is None or len(s) < best_info["clade_size"])):
                    best_f1 = f1
                    # Parse IQ-TREE "alrt/ufboot" label
                    sup = lbl if lbl else (str(conf) if conf is not None else "")
                    n_out = len(s & out_all)
                    n_bact = len(s & bact_all)
                    n_ev = len(s & euk_vir_za)
                    best_info = {
                        "clade_size": len(s),
                        "in_group": inter,
                        "group_size": len(gset),
                        "precision": round(prec, 3),
                        "recall": round(rec, 3),
                        "f1": round(f1, 3),
                        "support_alrt_ufboot": sup,
                        "n_outgroup_intruding": n_out,
                        "n_bact_in_clade": n_bact,
                        "n_eukvir_za_in_clade": n_ev,
                    }
        metrics[gname] = {
            "exact_monophyletic": exact_mono,
            "best_split": best_info,
        }

    # Check mean patristic distances between groups
    dist_summary = {}
    # Root tree at outgroup clade if possible? No, patristic distance is rooting-invariant!
    # Sample pairs deterministically if large
    def mean_dist(set_a, set_b, diff=False):
        ds = []
        la, lb = sorted(set_a), sorted(set_b)
        for i, a in enumerate(la):
            for j, b in enumerate(lb):
                if diff and j <= i:
                    continue
                if a == b:
                    continue
                ds.append(tree.distance(a, b))
        return round(float(np.mean(ds)), 3) if ds else None

    dist_summary["within_EUK_VIR_Za"] = mean_dist(euk_vir_za, euk_vir_za, diff=True)
    dist_summary["within_BACT_triad_pos"] = mean_dist(bact_pos, bact_pos, diff=True)
    dist_summary["within_OUT_wHTH"] = mean_dist(groups["OUT_wHTH"], groups["OUT_wHTH"], diff=True)
    dist_summary["EUK_VIR_Za__vs__BACT_triad_pos"] = mean_dist(euk_vir_za, bact_pos)
    dist_summary["EUK_VIR_Za__vs__BACT_triad_neg"] = mean_dist(euk_vir_za, bact_neg)
    dist_summary["EUK_VIR_Za__vs__OUT_wHTH"] = mean_dist(euk_vir_za, groups["OUT_wHTH"])
    dist_summary["BACT_triad_pos__vs__OUT_wHTH"] = mean_dist(bact_pos, groups["OUT_wHTH"])
    dist_summary["BACT_triad_pos__vs__BACT_triad_neg"] = mean_dist(bact_pos, bact_neg)
    dist_summary["EUK_VIR_Za__vs__EUK_Zb"] = mean_dist(euk_vir_za, groups["EUK_Zb"])
    dist_summary["BACT_triad_pos__vs__OUT_IclR"] = mean_dist(bact_pos, groups["OUT_IclR"])

    # Also find the nearest neighbor of EUK_VIR_Za (distance to closest tip outside euk_vir_all)
    nn_euk = []
    for t in sorted(euk_vir_za):
        best_d, best_n = 999.0, None
        for u in all_tips - euk_vir_all:
            d = tree.distance(t, u)
            if d < best_d:
                best_d, best_n = d, u
        nn_euk.append((best_d, t, best_n, label_map.get(best_n, "")))
    nn_euk.sort()
    closest_non_euk = [
        {"euk_vir": t, "neighbor": n, "neighbor_group": g, "patristic_dist": round(d, 3)}
        for d, t, n, g in nn_euk[:8]
    ]

    return {
        "n_tips": len(all_tips),
        "monophyly_tests": metrics,
        "mean_patristic_distances": dist_summary,
        "closest_non_eukvir_neighbors_of_EUK_VIR_Za": closest_non_euk,
    }


def run_phylogeny_audit(corpus_records, iclr_records, hmm_alns, pf02295_hmm):
    """Build balanced taxonomy panel, run MAFFT L-INS-i + IQ-TREE 3 (unmasked & triad-masked) + AU test."""
    rng = random.Random(20261222)
    euk_vir_fa = read_fasta(os.path.join(CACHE_DIR, "euk_vir_za_domains.faa"))
    out_fa = read_fasta(os.path.join(CACHE_DIR, "outgroup_whth_domains.faa"))
    seeds_raw = json.load(open(os.path.join(CACHE_DIR, "seeds_raw.json")))
    lac_seq = seeds_raw["A0A0R2BT23"]["seq"][1:64]  # res 2..64 (PF02295 ali 4..65)

    panel = {}
    label_map = {}
    meta_rows = []

    def add_taxon(tid, seq, grp, sub=""):
        clean = re.sub(r"[^A-Za-z0-9_.-]", "_", tid)[:55]
        # Avoid duplicate IDs
        base = clean
        k = 2
        while clean in panel:
            clean = f"{base}_{k}"
            k += 1
        panel[clean] = seq
        label_map[clean] = grp
        meta_rows.append({"tip_id": clean, "group": grp, "subgroup": sub, "len": len(seq)})

    # 1. Eukaryotic & viral Zalpha/Zbeta references (diverse curated selection)
    zb_accs = {z.split("_")[0] for z in KNOWN_ZBETA}
    keep_ev_sub = [
        "P55265__Homo_sapiens_d1", "P55265__Homo_sapiens_d2",
        "P55266__Rattus_norvegicus_d1", "Q99MU3__Mus_musculus_d1", "Q99MU3__Mus_musculus_d2",
        "Q9H171__Homo_sapiens_d1", "Q9H171__Homo_sapiens_d2",
        "Q9QY24__Mus_musculus_d1", "Q9QY24__Mus_musculus_d2",
        "Q8VDA5__Rattus_norvegicus_d1",
        "A0A0D2WVC4__Capsaspora",
        "P21605__Vaccinia", "P33863__Variola", "Q8V2W2__Camelpox",
        "Q91EP5__Ectromelia", "A0A1C9KBN8__Skunkpox", "A0A0G3G2H6__Raccoon",
        "A0A0D5Y964__Orf", "Q7T6C0__Bovine_papular", "Q7T6C1__Tillquist",
        "A0A223FMP4__Murmansk", "A0A3F2YKJ3__Sheeppox", "A7XCF0__Tanapox",
        "Q9DHS8__Yaba-like", "K7PC11__Cyprinid_herpesvirus",
    ]
    for hdr, seq in sorted(euk_vir_fa.items()):
        if not any(s in hdr for s in keep_ev_sub):
            continue
        is_zb = any(za in hdr for za in zb_accs) and hdr.endswith("_d2")
        if hdr.startswith("CAPSASPORA"):
            grp = "CAPSASPORA_Za"
        elif is_zb:
            grp = "EUK_Zb"
        elif any(v in hdr.lower() for v in ("virus", "pox", "variola", "vaccinia", "herpes")):
            grp = "VIR_Za"
        else:
            grp = "EUK_Za"
        add_taxon(hdr, seq, grp, "canonical_ref")

    # 2. All 8 named bacterial seeds
    by_acc = {r["acc"]: r for r in corpus_records}
    chosen_accs = set()
    for acc in NAMED_SEEDS:
        if acc in by_acc:
            r = by_acc[acc]
            grp = "BACT_triad_pos" if r["triad_pos"] else "BACT_triad_neg"
            add_taxon(f"BACT_{r['carrier'][:6]}_{'POS' if r['triad_pos'] else 'NEG'}_{r['acc']}", r["domain_seq"], grp, r["carrier"])
            chosen_accs.add(acc)

    # 3. Balanced bacterial triad+ & triad- across all carrier families (90%-NR preferred)
    carrier_quotas_pos = {
        "Small_nuclease_like": 8, "UvrD_helicase": 5, "Helicase_nuclease": 8,
        "ZorC": 7, "XPB_SF2_helicase": 6, "GHKL_ATPase": 5, "CapK_kinase": 6, "Other_Za_like": 7,
    }
    carrier_quotas_neg = {
        "Small_nuclease_like": 3, "UvrD_helicase": 3, "Helicase_nuclease": 4,
        "ZorC": 4, "XPB_SF2_helicase": 4, "GHKL_ATPase": 3, "CapK_kinase": 4, "Other_Za_like": 4,
    }
    nr90_accs = {r["acc"] for r in corpus_records if r.get("in_nr90")}

    for want_pos, quotas in ((True, carrier_quotas_pos), (False, carrier_quotas_neg)):
        for fam, q in quotas.items():
            cands = [
                r for r in corpus_records
                if r["carrier"] == fam and r["triad_pos"] == want_pos
                and r["acc"] not in chosen_accs and r["acc"] in nr90_accs
                and len(r["domain_seq"]) >= 48
            ]
            # Sort by PF02295 score descending to sample highest-confidence representatives, with diversity across phyla
            cands.sort(key=lambda x: (-x["pf02295_score"], x["acc"]))
            picked = []
            seen_phyla = set()
            for r in cands:
                if r["phylum"] not in seen_phyla:
                    picked.append(r)
                    seen_phyla.add(r["phylum"])
                if len(picked) >= q:
                    break
            if len(picked) < q:
                for r in cands:
                    if r not in picked:
                        picked.append(r)
                    if len(picked) >= q:
                        break
            for r in picked:
                grp = "BACT_triad_pos" if r["triad_pos"] else "BACT_triad_neg"
                add_taxon(f"BACT_{fam[:6]}_{'POS' if r['triad_pos'] else 'NEG'}_{r['acc']}", r["domain_seq"], grp, fam)
                chosen_accs.add(r["acc"])

    # 4. Lactobacillus negative control A0A0R2BT23
    add_taxon("LAC_CTRL_A0A0R2BT23", lac_seq, "LAC_ctrl", "Lactobacillus_FtsK")

    # 5. Canonical wHTH outgroups + 5 IclR off-target regulators
    for hdr, seq in sorted(out_fa.items()):
        add_taxon(hdr, seq, "OUT_wHTH", hdr.split("__")[-1])
    iclr_sample = sorted(iclr_records, key=lambda x: -x["score"])[:5]
    for r in iclr_sample:
        add_taxon(f"OUT_IclR_{r['acc']}", r["domain_seq"], "OUT_IclR", "IclR")

    panel_fa = os.path.join(SEQ_DIR, "phylogeny_panel.faa")
    afa_unmasked = os.path.join(SEQ_DIR, "phylogeny_panel.afa")
    afa_masked3 = os.path.join(SEQ_DIR, "phylogeny_panel_masked3.afa")
    write_fasta(list(panel.items()), panel_fa)

    # Align panel with MAFFT L-INS-i (reuse cached alignment if present)
    if not os.path.exists(afa_unmasked):
        run_cmd(["mafft", "--localpair", "--maxiterate", "1000", "--thread", "4", panel_fa], stdout_path=afa_unmasked)

    # Identify exact alignment columns corresponding to ADAR1 N173, Y177, W195
    aln = AlignIO.read(afa_unmasked, "fasta")
    # Use human ADAR1 Zalpha d1 as reference row
    adar_row = [rec for rec in aln if "P55265__Homo_sapiens_d1" in rec.id][0]
    ref_seq_str = str(adar_row.seq)
    ref_nongap_pos = 0
    triad_aln_cols = {}
    for c_idx, ch in enumerate(ref_seq_str):
        if ch != "-":
            ref_nongap_pos += 1
            if ref_nongap_pos in (39, 43, 61):
                triad_aln_cols[ref_nongap_pos] = (c_idx, ch)

    # Write triad-masked alignment (masking those 3 columns to 'X' in ALL taxa)
    if not os.path.exists(afa_masked3):
        mask_col_idxs = {v[0] for v in triad_aln_cols.values()}
        masked_recs = []
        for rec in aln:
            s = list(str(rec.seq))
            for ci in mask_col_idxs:
                if s[ci] != "-":
                    s[ci] = "X"
            masked_recs.append((rec.id, "".join(s)))
        write_fasta(masked_recs, afa_masked3)

    # Run IQ-TREE 3 on UNMASKED alignment (reuse cached tree if present)
    pfx_u = os.path.join(WORK_DIR, "iqtree_unmasked")
    if not (os.path.exists(f"{pfx_u}.treefile") and os.path.exists(f"{pfx_u}.iqtree")):
        run_cmd([
            "iqtree3", "-s", afa_unmasked, "-m", "MFP", "-bb", "1000", "-alrt", "1000",
            "-nt", "4", "-seed", "20261222", "-pre", pfx_u, "-redo",
        ])
    # Run IQ-TREE 3 on TRIAD-MASKED alignment (reuse cached tree if present)
    pfx_m = os.path.join(WORK_DIR, "iqtree_masked3")
    if not (os.path.exists(f"{pfx_m}.treefile") and os.path.exists(f"{pfx_m}.iqtree")):
        run_cmd([
            "iqtree3", "-s", afa_masked3, "-m", "MFP", "-bb", "1000", "-alrt", "1000",
            "-nt", "4", "-seed", "20261222", "-pre", pfx_m, "-redo",
        ])

    # Extract best-fit model from .iqtree files
    def get_model(iq_path):
        with open(iq_path) as f:
            for ln in f:
                if ln.startswith("Best-fit model according to BIC:"):
                    return ln.split(":", 1)[1].strip()
        return ""

    # Copy final treefiles to data/sequences/
    tree_u_dst = os.path.join(SEQ_DIR, "phylogeny_unmasked.treefile")
    tree_m_dst = os.path.join(SEQ_DIR, "phylogeny_masked3.treefile")
    for src, dst in ((f"{pfx_u}.treefile", tree_u_dst), (f"{pfx_m}.treefile", tree_m_dst)):
        with open(src) as fs, open(dst, "w") as fd:
            fd.write(fs.read())

    # AU topology tests (using unrooted ((grp_rest),grp_mono) syntax compatible with IQ-TREE 3)
    all_names = [rec.id for rec in aln]
    grp_mono = [t for t in all_names if label_map[t] in ("EUK_Za", "VIR_Za", "CAPSASPORA_Za", "BACT_triad_pos")]
    grp_rest = [t for t in all_names if t not in grp_mono]
    constraint_path = os.path.join(WORK_DIR, "constraint_mono_ev_bactpos.nwk")
    if not os.path.exists(constraint_path):
        with open(constraint_path, "w") as f:
            f.write(f"(({','.join(grp_mono)}),{','.join(grp_rest)});\n")

    grp_mono_all = [t for t in all_names if label_map[t] in ("EUK_Za", "VIR_Za", "CAPSASPORA_Za", "BACT_triad_pos", "BACT_triad_neg", "LAC_ctrl")]
    grp_rest_all = [t for t in all_names if t not in grp_mono_all]
    constraint_all_path = os.path.join(WORK_DIR, "constraint_mono_ev_bactall_fixed.nwk")
    with open(constraint_all_path, "w") as f:
        f.write(f"(({','.join(grp_rest_all)}),{','.join(grp_mono_all)});\n")

    model_u = get_model(f"{pfx_u}.iqtree")
    au_results = {}
    for cname, cpath in (("EV_Za_plus_BACT_triad_pos", constraint_path), ("EV_Za_plus_BACT_all", constraint_all_path)):
        pfx_c = os.path.join(WORK_DIR, f"iqtree_c_{cname}")
        pfx_au = os.path.join(WORK_DIR, f"iqtree_au_{cname}")
        if not (os.path.exists(f"{pfx_c}.treefile") and os.path.exists(f"{pfx_c}.iqtree")):
            run_cmd([
                "iqtree3", "-s", afa_unmasked, "-m", model_u, "-g", cpath,
                "-nt", "4", "-seed", "20261222", "-pre", pfx_c, "-redo",
            ])
        if not os.path.exists(f"{pfx_au}.iqtree"):
            trees_comb = os.path.join(WORK_DIR, f"trees_au_{cname}.nwk")
            with open(trees_comb, "w") as fo:
                fo.write(open(f"{pfx_u}.treefile").read().strip() + "\n")
                fo.write(open(f"{pfx_c}.treefile").read().strip() + "\n")
            run_cmd([
                "iqtree3", "-s", afa_unmasked, "-m", model_u, "-z", trees_comb,
                "-n", "0", "-zb", "10000", "-au", "-nt", "4", "-seed", "20261222", "-pre", pfx_au, "-redo",
            ])
        # Parse AU table
        au_lines = []
        grab = False
        with open(f"{pfx_au}.iqtree") as f:
            for ln in f:
                if "Tree      logL    deltaL" in ln:
                    grab = True
                    au_lines.append(ln.strip())
                    continue
                if grab:
                    if not ln.strip() or ln.startswith("Plus signs"):
                        if len(au_lines) >= 3:
                            break
                        continue
                    au_lines.append(ln.strip())
        au_results[cname] = au_lines

    # Also write phylogenetic taxon metadata
    with open(os.path.join(SEQ_DIR, "phylogeny_panel_metadata.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["tip_id", "group", "subgroup", "len"], delimiter="\t")
        w.writeheader()
        w.writerows(meta_rows)

    res_u = parse_newick_clade_tests(tree_u_dst, label_map)
    res_m = parse_newick_clade_tests(tree_m_dst, label_map)
    grp_counts = dict(collections.Counter(label_map[t] for t in all_names))

    return {
        "n_taxa": len(panel),
        "alignment_length_aa": aln.get_alignment_length(),
        "group_counts": grp_counts,
        "masked3_alignment_columns_1based": {f"ADAR1_{k+ADAR1_OFFSET}": {"aln_col": v[0]+1, "ref_aa": v[1]} for k, v in triad_aln_cols.items()},
        "unmasked_model": model_u,
        "masked3_model": get_model(f"{pfx_m}.iqtree"),
        "unmasked_tree": res_u,
        "masked3_tree": res_m,
        "au_monophyly_tests_unmasked": au_results,
    }


def main():
    print("=== Pillar 2: Bacterial Zalpha-like Sequence Convergence vs Homology Audit ===")
    pf02295_hmm = os.path.join(CACHE_DIR, "PF02295.hmm")
    cl0123_hmm = os.path.join(CACHE_DIR, "CL0123_all.hmm")
    extras_hmm = os.path.join(CACHE_DIR, "extras.hmm")

    # Build combined competition DB: CL0123 (830 HMMs) + PF00035 (dsrm) + PF02481 (DNA_processg_A)
    comp_db = os.path.join(WORK_DIR, "CL0123_plus_dsrm_dpra.hmm")
    with open(comp_db, "w") as out:
        out.write(open(cl0123_hmm).read())
        # Append dsrm and DNA_processg_A from extras.hmm
        cur = []
        keep = False
        for ln in open(extras_hmm):
            if ln.startswith("HMMER3/"):
                if keep and cur:
                    out.writelines(cur)
                cur = [ln]
                keep = False
            else:
                cur.append(ln)
                if ln.startswith("NAME ") and ln.split()[1] in ("dsrm", "DNA_processg_A"):
                    keep = True
        if keep and cur:
            out.writelines(cur)
    n_hmms_db = sum(1 for ln in open(comp_db) if ln.startswith("NAME "))
    print(f"[1/7] Competition HMM DB built: {n_hmms_db} HMMs (CL0123 + PF00035 dsrm + PF02481 DprA)")

    # 1. Structural mapping from PDB 1QBJ
    struct_info = parse_1qbj_structure(os.path.join(CACHE_DIR, "1QBJ.pdb"))
    cls_counts = collections.Counter(v["structural_class"] for v in struct_info["per_pos"].values())
    print(f"[2/7] 1QBJ structural classes: {dict(cls_counts)} (DNA chains={struct_info['dna_chains']})")

    # 2. Load harvest, classify carriers, separate IclR off-target controls
    harvest = json.load(open(os.path.join(CACHE_DIR, "combined_bacterial_harvest.json")))
    weak_raw = json.load(open(os.path.join(CACHE_DIR, "weak_controls_1500.json")))
    euk_vir_fa = read_fasta(os.path.join(CACHE_DIR, "euk_vir_za_domains.faa"))
    seeds_raw = json.load(open(os.path.join(CACHE_DIR, "seeds_raw.json")))
    lac_seq = seeds_raw["A0A0R2BT23"]["seq"][1:64]

    curated_raw = {}
    iclr_raw = {}
    for acc, v in harvest.items():
        fam = classify_carrier(v)
        rec = dict(v)
        rec["carrier"] = fam
        if fam == "IclR_offtarget_control":
            iclr_raw[acc] = rec
        else:
            curated_raw[acc] = rec

    print(f"[3/7] Harvest loaded: total={len(harvest)}, curated_non_IclR={len(curated_raw)}, IclR_offtarget_control={len(iclr_raw)}")
    fam_counts_raw = collections.Counter(r["carrier"] for r in curated_raw.values())
    print("      Carrier breakdown (curated):", dict(fam_counts_raw.most_common()))

    # 3. MMseqs2 90%-identity clustering on curated non-IclR domains
    cur_fa = os.path.join(WORK_DIR, "curated_all.faa")
    write_fasta([(k, v["domain_seq"]) for k, v in curated_raw.items()], cur_fa)
    mm_pfx = os.path.join(WORK_DIR, "curated_c90")
    mm_tmp = os.path.join(WORK_DIR, "mmtmp_c90")
    os.makedirs(mm_tmp, exist_ok=True)
    run_cmd([
        "mmseqs", "easy-cluster", cur_fa, mm_pfx, mm_tmp,
        "--min-seq-id", "0.90", "-c", "0.80", "--cov-mode", "0", "--threads", "4",
    ])
    nr90_accs = set(read_fasta(f"{mm_pfx}_rep_seq.fasta").keys())
    # Always preserve the 8 named seeds in nr90
    for ns in NAMED_SEEDS:
        if ns in curated_raw:
            nr90_accs.add(ns)
    print(f"      MMseqs2 90%-ID non-redundant clusters (+8 named seeds): {len(nr90_accs)}")

    # 4. Globally align all sets to PF02295_seed.sto via `mafft --add` (registers BOTH alpha3 and beta-wing!)
    #    and separately score PF02295.hmm bit scores (local --max).
    seed_sto = AlignIO.read(os.path.join(CACHE_DIR, "PF02295_seed.sto"), "stockholm")
    seed_aln_path = os.path.join(WORK_DIR, "pf02295_seed_aln.afa")
    write_fasta([(r.id, str(r.seq).replace(".", "-").upper()) for r in seed_sto], seed_aln_path)

    cur_seqs = {k: v["domain_seq"] for k, v in curated_raw.items()}
    iclr_seqs = {k: v["domain_seq"] for k, v in iclr_raw.items()}
    weak_seqs = {f"WC_{i}_{w['acc']}": w["aseq"].replace("-", "").replace(".", "").upper() for i, w in enumerate(weak_raw)}
    lac_dict = {"A0A0R2BT23": lac_seq}

    print("[4/7] Globally aligning curated, IclR, weak_controls_1500, euk_vir, and A0A0R2BT23 via MAFFT --add to PF02295_seed...")
    aln_cur = mafft_anchor_align_to_pf02295(cur_seqs, seed_aln_path, "curated")
    aln_iclr = mafft_anchor_align_to_pf02295(iclr_seqs, seed_aln_path, "iclr")
    aln_weak = mafft_anchor_align_to_pf02295(weak_seqs, seed_aln_path, "weak1500")
    aln_ev = mafft_anchor_align_to_pf02295(euk_vir_fa, seed_aln_path, "eukvir")
    aln_lac = mafft_anchor_align_to_pf02295(lac_dict, seed_aln_path, "lac")
    pf_scores_cur = hmm_score_pf02295(cur_seqs, pf02295_hmm, "curated")

    # Build curated record list with exact motif calls
    corpus_records = []
    for acc, v in curated_raw.items():
        al = aln_cur[acc]
        hm = al["hmm_map"]
        sc_pf, ev_pf = pf_scores_cur.get(acc, (-999.0, 999.0))
        triad_str = "".join(hm.get(p, "-") for p in (39, 43, 61))
        motif9_str = "".join(hm.get(p, "-") for p in (35, 36, 39, 40, 43, 57, 58, 59, 61))
        triad_pos = (hm.get(39) == "N" and hm.get(43) == "Y" and hm.get(61) == "W")
        if hm.get(58) == "P" and hm.get(59) == "P":
            wing_sub = "PP_wing"
        elif hm.get(58) == "P" or hm.get(59) == "P":
            wing_sub = "Single_P_wing"
        elif hm.get(59) in ("Y", "F", "W") or hm.get(60) in ("Y", "F"):
            wing_sub = "Aromatic_wing"
        else:
            wing_sub = "Other_wing"
        corpus_records.append({
            "acc": acc,
            "carrier": v["carrier"],
            "source": v["source"],
            "phylum": v.get("phylum", ""),
            "species": v.get("species", ""),
            "prot_len": v.get("prot_len", 0),
            "dom_len": len(v["domain_seq"]),
            "domain_seq": v["domain_seq"],
            "arch": v.get("arch", ""),
            "desc": v.get("desc", ""),
            "in_nr90": acc in nr90_accs,
            "pf02295_score": round(sc_pf, 2),
            "pf02295_evalue": ev_pf,
            "triad": triad_str,
            "triad_pos": triad_pos,
            "motif9": motif9_str,
            "wing_subtype": wing_sub,
        })

    # Audit weak controls (all 1500 AND exact 12-21 bits subset matching Conjecture #278)
    empty_al = {"hmm_map": {}, "seq_pos_map": {}}
    wc_triad_all = sum(1 for k in weak_seqs if aln_weak.get(k, empty_al)["hmm_map"].get(39) == "N" and aln_weak.get(k, empty_al)["hmm_map"].get(43) == "Y" and aln_weak.get(k, empty_al)["hmm_map"].get(61) == "W")
    wc_12_21_keys = [f"WC_{i}_{w['acc']}" for i, w in enumerate(weak_raw) if 12.0 <= w["score"] <= 21.0 and f"WC_{i}_{w['acc']}" in aln_weak]
    wc_triad_12_21 = sum(1 for k in wc_12_21_keys if aln_weak[k]["hmm_map"].get(39) == "N" and aln_weak[k]["hmm_map"].get(43) == "Y" and aln_weak[k]["hmm_map"].get(61) == "W")
    iclr_keys_aligned = [k for k in iclr_seqs if k in aln_iclr]
    iclr_triad_pos = sum(1 for k in iclr_keys_aligned if aln_iclr[k]["hmm_map"].get(39) == "N" and aln_iclr[k]["hmm_map"].get(43) == "Y" and aln_iclr[k]["hmm_map"].get(61) == "W")
    ev_keys_aligned = [k for k in euk_vir_fa if k in aln_ev]
    ev_triad_pos = sum(1 for k in ev_keys_aligned if aln_ev[k]["hmm_map"].get(39) == "N" and aln_ev[k]["hmm_map"].get(43) == "Y" and aln_ev[k]["hmm_map"].get(61) == "W")

    n_triad_pos = sum(1 for r in corpus_records if r["triad_pos"])
    n_triad_pos_nr90 = sum(1 for r in corpus_records if r["triad_pos"] and r["in_nr90"])
    print(f"      Triad+ (N173/Y177/W195): curated={n_triad_pos}/{len(corpus_records)} ({100*n_triad_pos/len(corpus_records):.1f}%), nr90={n_triad_pos_nr90}/{len(nr90_accs)} ({100*n_triad_pos_nr90/len(nr90_accs):.1f}%)")
    print(f"      Controls triad+: IclR={iclr_triad_pos}/{len(iclr_seqs)}, weak_all={wc_triad_all}/{len(weak_seqs)}, weak_12_21={wc_triad_12_21}/{len(wc_12_21_keys)}, euk_vir={ev_triad_pos}/{len(euk_vir_fa)}")

    # 5. CL0123 (+dsrm +DprA) HMM competition: unmasked, triad-masked (3), 9-site-masked (9)
    print("[5/7] Running CL0123 (+dsrm +DprA) HMM competition (unmasked, masked3, masked9)...")
    triad_pos_recs = [r for r in corpus_records if r["triad_pos"]]
    triad_pos_nr90_recs = [r for r in corpus_records if r["triad_pos"] and r["in_nr90"]]

    def build_masked_dict(recs, aln_map, mask_positions):
        return {
            r["acc"]: mask_sequence(r["domain_seq"], aln_map[r["acc"]]["seq_pos_map"], mask_positions)
            for r in recs
        }

    comp_sets = {
        "triad_pos_all": triad_pos_recs,
        "triad_pos_nr90": triad_pos_nr90_recs,
        "all_curated": corpus_records,
    }
    comp_results = {}
    per_target_triad_u = {}
    per_target_triad_m3 = {}
    per_target_triad_m9 = {}
    for sname, recs in comp_sets.items():
        d_u = build_masked_dict(recs, aln_cur, [])
        d_m3 = build_masked_dict(recs, aln_cur, [39, 43, 61])
        d_m9 = build_masked_dict(recs, aln_cur, sorted(CONTACT_9_HMM.keys()))
        su, pu = run_cl0123_competition(d_u, comp_db, f"{sname}_unmasked")
        sm3, pm3 = run_cl0123_competition(d_m3, comp_db, f"{sname}_masked3")
        sm9, pm9 = run_cl0123_competition(d_m9, comp_db, f"{sname}_masked9")
        comp_results[sname] = {"unmasked": su, "masked3": sm3, "masked9": sm9}
        if sname in ("triad_pos_all", "triad_pos_nr90"):
            sm3_max, _ = run_cl0123_competition(d_m3, comp_db, f"{sname}_masked3_max", use_max=True)
            comp_results[sname]["masked3_max"] = sm3_max
        if sname == "all_curated":
            per_target_triad_u, per_target_triad_m3, per_target_triad_m9 = pu, pm3, pm9
        print(f"      [{sname} n={len(recs)}] PF02295 best (E-val): unmasked={su['pf02295_best_by_evalue']} ({su['pf02295_best_by_evalue_pct']}%), masked3={sm3['pf02295_best_by_evalue']} ({sm3['pf02295_best_by_evalue_pct']}%), masked9={sm9['pf02295_best_by_evalue']} ({sm9['pf02295_best_by_evalue_pct']}%)")

    # Positive control: eukaryotic/viral Zalpha (exclude Zbeta)
    ev_za_only = {k: v for k, v in euk_vir_fa.items() if not any(z in k for z in KNOWN_ZBETA)}
    ev_u, _ = run_cl0123_competition(ev_za_only, comp_db, "eukvir_za_unmasked")
    ev_m3_d = {k: mask_sequence(v, aln_ev.get(k, empty_al)["seq_pos_map"], [39, 43, 61]) for k, v in ev_za_only.items()}
    ev_m3, _ = run_cl0123_competition(ev_m3_d, comp_db, "eukvir_za_masked3")
    ev_m9_d = {k: mask_sequence(v, aln_ev.get(k, empty_al)["seq_pos_map"], sorted(CONTACT_9_HMM.keys())) for k, v in ev_za_only.items()}
    ev_m9, _ = run_cl0123_competition(ev_m9_d, comp_db, "eukvir_za_masked9")
    comp_results["eukvir_za_positive_ctrl"] = {"unmasked": ev_u, "masked3": ev_m3, "masked9": ev_m9}
    print(f"      [eukvir_za_pos_ctrl n={len(ev_za_only)}] PF02295 best (E-val): unmasked={ev_u['pf02295_best_by_evalue']} ({ev_u['pf02295_best_by_evalue_pct']}%), masked3={ev_m3['pf02295_best_by_evalue']} ({ev_m3['pf02295_best_by_evalue_pct']}%), masked9={ev_m9['pf02295_best_by_evalue']} ({ev_m9['pf02295_best_by_evalue_pct']}%)")

    # Negative control: Lactobacillus A0A0R2BT23
    lac_u, lac_pu = run_cl0123_competition(lac_dict, comp_db, "lac_unmasked")
    lac_m3_d = {"A0A0R2BT23": mask_sequence(lac_seq, aln_lac["A0A0R2BT23"]["seq_pos_map"], [39, 43, 61])}
    lac_m3, lac_pm3 = run_cl0123_competition(lac_m3_d, comp_db, "lac_masked3")
    lac_m9_d = {"A0A0R2BT23": mask_sequence(lac_seq, aln_lac["A0A0R2BT23"]["seq_pos_map"], sorted(CONTACT_9_HMM.keys()))}
    lac_m9, lac_pm9 = run_cl0123_competition(lac_m9_d, comp_db, "lac_masked9")
    comp_results["lactobacillus_A0A0R2BT23_ctrl"] = {
        "triad": "".join(aln_lac["A0A0R2BT23"]["hmm_map"].get(p, "-") for p in (39, 43, 61)),
        "motif9": "".join(aln_lac["A0A0R2BT23"]["hmm_map"].get(p, "-") for p in (35, 36, 39, 40, 43, 57, 58, 59, 61)),
        "unmasked": lac_pu["A0A0R2BT23"],
        "masked3": lac_pm3["A0A0R2BT23"],
        "masked9": lac_pm9["A0A0R2BT23"],
    }

    # Named 8 seeds CL0123 competition table
    named_seed_table = []
    for ns in NAMED_SEEDS:
        r = next((x for x in corpus_records if x["acc"] == ns), None)
        if not r:
            continue
        named_seed_table.append({
            "acc": ns,
            "carrier": r["carrier"],
            "phylum": r["phylum"],
            "triad": r["triad"],
            "motif9": r["motif9"],
            "wing_subtype": r["wing_subtype"],
            "pf02295_score": r["pf02295_score"],
            "unmasked_best": per_target_triad_u[ns]["best_e"],
            "unmasked_pf02295_rank": per_target_triad_u[ns]["pf02295_rank"],
            "masked3_best": per_target_triad_m3[ns]["best_e"],
            "masked3_pf02295_rank": per_target_triad_m3[ns]["pf02295_rank"],
            "masked9_best": per_target_triad_m9[ns]["best_e"],
            "masked9_pf02295_rank": per_target_triad_m9[ns]["pf02295_rank"],
        })

    # 6. Arbitrary 3-residue triad control (using 90%-NR curated set to avoid clade-size inflation!)
    print("[6/7] Running arbitrary 3-residue triad control & site-wise conservation...")
    nr90_recs = [r for r in corpus_records if r["in_nr90"]]
    arb_ctrl_nr90 = arbitrary_triad_control(
        [aln_cur[r["acc"]]["hmm_map"] for r in nr90_recs if r["triad_pos"]],
        [aln_cur[r["acc"]]["hmm_map"] for r in nr90_recs],
        [aln_weak[k]["hmm_map"] for k in wc_12_21_keys],
        [aln_iclr[k]["hmm_map"] for k in iclr_keys_aligned],
        struct_info,
    )
    print(f"      Arbitrary triad control (NR90 n={len(nr90_recs)}, {arb_ctrl_nr90['n_triples_tested']} triples): literal N-Y-W rank vs weak_indep = {arb_ctrl_nr90['literal_NYW']['rank_vs_weak_indep']}, enr={arb_ctrl_nr90['literal_NYW']['enr_vs_weak_indep']}x, beating={arb_ctrl_nr90['literal_NYW']['n_triples_beating_NYW_weak_indep']}")

    # 7. Site-wise conservation (all curated + NR90) + per-carrier MAFFT alignments
    cons_all = compute_sitewise_conservation(corpus_records, aln_cur, struct_info)
    cons_nr90 = compute_sitewise_conservation(nr90_recs, aln_cur, struct_info)

    # Save curated sequences, NR90 sequences, metadata TSV, and per-carrier MAFFT alignments
    write_fasta([
        (f"{r['acc']}|{r['carrier']}|{'POS' if r['triad_pos'] else 'NEG'}|{r['triad']}|{r['wing_subtype']}|{r['phylum']}", r["domain_seq"])
        for r in corpus_records
    ], os.path.join(SEQ_DIR, "bacterial_za_corpus.faa"))
    write_fasta([
        (f"{r['acc']}|{r['carrier']}|{'POS' if r['triad_pos'] else 'NEG'}|{r['triad']}|{r['wing_subtype']}|{r['phylum']}", r["domain_seq"])
        for r in nr90_recs
    ], os.path.join(SEQ_DIR, "bacterial_za_nr90.faa"))

    # Per-carrier MAFFT alignments (90%-NR + ADAR1 reference for easy visual inspection)
    adar_ref_seq = open(os.path.join(CACHE_DIR, "adar1_ref.faa")).read().splitlines()[1].strip()
    for fam in sorted({r["carrier"] for r in nr90_recs}):
        items = [r for r in nr90_recs if r["carrier"] == fam]
        in_fa = os.path.join(WORK_DIR, f"carrier_{fam}.faa")
        out_afa = os.path.join(SEQ_DIR, f"per_carrier_{fam}.afa")
        recs_fa = [("ADAR1_1QBJ_REF", adar_ref_seq)] + [
            (f"{r['acc']}|{'POS' if r['triad_pos'] else 'NEG'}|{r['triad']}|{r['motif9']}", r["domain_seq"])
            for r in items
        ]
        write_fasta(recs_fa, in_fa)
        run_cmd(["mafft", "--auto", "--thread", "4", in_fa], stdout_path=out_afa)

    # Metadata TSV
    meta_fields = [
        "acc", "carrier", "source", "phylum", "species", "prot_len", "dom_len", "in_nr90",
        "pf02295_score", "pf02295_evalue", "triad", "triad_pos", "motif9", "wing_subtype",
        "unmasked_best", "unmasked_pf02295_rank", "masked3_best", "masked3_pf02295_rank",
        "masked9_best", "masked9_pf02295_rank", "arch", "desc",
    ]
    with open(os.path.join(SEQ_DIR, "bacterial_za_metadata.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=meta_fields, delimiter="\t")
        w.writeheader()
        for r in sorted(corpus_records, key=lambda x: (x["carrier"], -x["pf02295_score"])):
            row = {k: r.get(k, "") for k in meta_fields}
            row["unmasked_best"] = per_target_triad_u[r["acc"]]["best_e"]
            row["unmasked_pf02295_rank"] = per_target_triad_u[r["acc"]]["pf02295_rank"]
            row["masked3_best"] = per_target_triad_m3[r["acc"]]["best_e"]
            row["masked3_pf02295_rank"] = per_target_triad_m3[r["acc"]]["pf02295_rank"]
            row["masked9_best"] = per_target_triad_m9[r["acc"]]["best_e"]
            row["masked9_pf02295_rank"] = per_target_triad_m9[r["acc"]]["pf02295_rank"]
            w.writerow(row)

    # 8. MAFFT L-INS-i + IQ-TREE 3 phylogenetic test
    print("[7/7] Running MAFFT L-INS-i + IQ-TREE 3 (unmasked, masked3, AU monophyly tests)...")
    phylo_res = run_phylogeny_audit(corpus_records, list(iclr_raw.values()), aln_cur, pf02295_hmm)
    print(f"      IQ-TREE 3 complete: n_taxa={phylo_res['n_taxa']}, aln_len={phylo_res['alignment_length_aa']}, model={phylo_res['unmasked_model']}")

    # Assemble final JSON output
    final = {
        "audit_metadata": {
            "conjecture_id": 278,
            "snapshot_file": "data/conjecture_278_snapshot_2026-12-22.txt",
            "hmm_library": f"Pfam CL0123 (830 HMMs) + PF00035 (dsrm) + PF02481 (DNA_processg_A) = {n_hmms_db} HMMs",
            "adar1_reference": "PDB 1QBJ chain A (res 134-198), ungapped 1:1 to PF02295.hmm (pos = pdb - 134)",
            "seed_harvest_total": len(harvest),
            "iclr_offtarget_excluded": len(iclr_raw),
            "iclr_offtarget_triad_pos": iclr_triad_pos,
            "curated_bacterial_za_like_total": len(corpus_records),
            "curated_nr90_total": len(nr90_accs),
            "curated_triad_pos": n_triad_pos,
            "curated_nr90_triad_pos": n_triad_pos_nr90,
            "curated_phylum_counts": dict(collections.Counter(r["phylum"] for r in corpus_records if r["phylum"]).most_common(20)),
            "curated_carrier_counts": dict(collections.Counter(r["carrier"] for r in corpus_records).most_common()),
            "curated_nr90_carrier_counts": dict(collections.Counter(r["carrier"] for r in nr90_recs).most_common()),
            "curated_wing_subtype_counts": dict(collections.Counter(r["wing_subtype"] for r in corpus_records)),
            "weak_controls_all1500_triad_pos": f"{wc_triad_all}/{len(weak_seqs)}",
            "weak_controls_12_to_21_bits_triad_pos": f"{wc_triad_12_21}/{len(wc_12_21_keys)}",
            "euk_vir_panel_triad_pos": f"{ev_triad_pos}/{len(euk_vir_fa)}",
        },
        "cl0123_hmm_competition": comp_results,
        "named_seeds_audit": named_seed_table,
        "arbitrary_triad_control_nr90": arb_ctrl_nr90,
        "sitewise_conservation_all_curated": cons_all,
        "sitewise_conservation_nr90": cons_nr90,
        "phylogeny_mafft_iqtree3": phylo_res,
        "structure_1qbj_contact_table": [
            struct_info["per_pos"][p - ADAR1_OFFSET]
            for p in (169, 170, 173, 174, 177, 191, 192, 193, 195)
        ],
    }

    out_json = os.path.join(RESULTS_DIR, "hmm_convergence_audit.json")
    with open(out_json, "w") as f:
        json.dump(final, f, indent=2)
    print(f"\nDONE! Saved: {out_json}")


if __name__ == "__main__":
    main()
