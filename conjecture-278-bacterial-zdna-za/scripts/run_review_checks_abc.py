#!/usr/bin/env python3
"""Domain-review follow-up Checks A, B, and C for Conjecture #278.

Computes and writes results/review_checks_abc.json (strict RFC 8259 JSON, no NaN/Inf):
  - Check B: De-duplicated Pillar 1 positive-control sensitivity (n=8, n=7 non-self,
             n=6 natural-only, n=5 non-redundant ZBP1) vs. bact_triad (n=25), plus
             bdna_whth (n=5) TM-score comparisons and PP-wing / cis-P192 counts.
  - Check C: (C1) 3D K/R phosphate-patch charge within 6 A (and 4.5 A) including
             position-shifted non-canonical K/R outside K169/K170/R174, comparing
             pos_control on 1QBJ Z-DNA, bact_triad (n=25) on 1QBJ Z-DNA, and
             bdna_whth (n=4 with DNA; 1HST apo excluded) on their cognate B-DNA
             crystal structures (+ supplementary replication set: 1Z9C, 2UZK, 4ON0).
             (C2) Full n=165 bacterial Triad+ (and n=106 nr90, n=365 Triad-, and
             n=47 Euk/Vir controls) ladder3 (K169/K170/R174) net charge distribution
             and >= +2 fraction by carrier family and beta-wing subtype.
  - Check A: Pairwise TM-score structural distance matrix and average-linkage (UPGMA)
             clustering across Z-alpha controls (n=8), bacterial triad+ (n=25),
             Lactobacillus binding-negative control (n=1), canonical B-DNA wHTHs
             (n=5), IclR crystal wHTHs (1MKM, 2G7U; n=2), and extra B-DNA wHTHs
             (1Z9C, 2UZK, 4ON0, 13CT; n=4) — total 45 wHTH domains.

Run with:
  C278_CACHE=/tmp/c278_cache/struct python3 scripts/run_review_checks_abc.py
"""
import collections
import csv
import gzip
import json
import math
import os
import subprocess
import sys
import tempfile
import time

import numpy as np
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import MMCIFParser
from scipy.cluster.hierarchy import cophenet, fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import mannwhitneyu

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from _paths import DATA_DIR, RESULTS_DIR, STRUCT_DIR, get_cache_dir

CACHE = get_cache_dir()
PDB_DIR = os.path.join(CACHE, "pdb")
PDB_EXTRA_DIR = os.path.join(CACHE, "pdb_extra")
AFDB_DIR = os.path.join(CACHE, "afdb")
HMM_CACHE = os.environ.get("C278_HMM_CACHE", os.path.join(os.path.dirname(CACHE), "hmm"))

PARSER = MMCIFParser(QUIET=True)
CHG = {"K": 1, "R": 1, "D": -1, "E": -1}
CHG_WITH_H = {"K": 1, "R": 1, "H": 1, "D": -1, "E": -1}
PO4_ATOM_NAMES = {"P", "OP1", "OP2", "O1P", "O2P"}
CANON9_ORDER = [169, 170, 173, 174, 177, 191, 192, 193, 195]
CANON9_HMM1 = {169: 35, 170: 36, 173: 39, 174: 40, 177: 43, 191: 57, 192: 58, 193: 59, 195: 61}
KNOWN_ZBETA = {
    "P55265_d2", "P55266_d2", "Q99MU3_d2",
    "Q8VDA5_d2", "Q9H171_d2", "Q9QY24_d2",
}


def sanitize_json(obj):
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(x) for x in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    return obj


def load_chain(path, chain_id=None, res_range=None):
    if path.endswith(".gz"):
        with gzip.open(path, "rt") as fh:
            st = PARSER.get_structure("S", fh)
    else:
        st = PARSER.get_structure("S", path)
    ch = st[0][chain_id] if chain_id else list(st[0])[0]
    res = []
    for r in ch:
        if r.id[0] != " " or "CA" not in r:
            continue
        if res_range and not (res_range[0] <= r.id[1] <= res_range[1]):
            continue
        rn = r.get_resname().strip()
        if rn not in protein_letters_3to1:
            continue
        atoms = [(a.get_name(), a.get_coord().astype(np.float64)) for a in r if a.element != "H"]
        res.append({
            "resnum": int(r.id[1]),
            "aa": protein_letters_3to1[rn],
            "ca": r["CA"].get_coord().astype(np.float64),
            "atoms": atoms,
        })
    return res


def load_dna_atoms(path, dna_chains):
    with gzip.open(path, "rt") as fh:
        st = PARSER.get_structure("D", fh)
    atoms = []
    for cid in dna_chains:
        for r in st[0][cid]:
            if r.id[0] != " ":
                continue
            rn = r.get_resname().strip()
            for a in r:
                if a.element != "H":
                    atoms.append((cid, int(r.id[1]), rn, a.get_name(), a.get_coord().astype(np.float64)))
    return atoms


def kabsch(P, Q):
    Pm, Qm = P.mean(axis=0), Q.mean(axis=0)
    Pc, Qc = P - Pm, Q - Qm
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    D = np.diag([1.0, 1.0, float(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    t = Qm - Pm @ R.T
    return R, t


def tm_score(d_arr, L_norm):
    d0 = max(0.5, 1.24 * ((L_norm - 15.0) ** (1.0 / 3.0)) - 1.8) if L_norm > 15 else 0.5
    return float(np.sum(1.0 / (1.0 + (d_arr / d0) ** 2)) / L_norm)


def align_3d_fast(resP, resQ, gap=-0.35, seed_stride_q=4, n_seeds=6):
    """Exact same algorithm as audit_3d_interface.align_3d using fast Python-list DP."""
    caP = np.array([r["ca"] for r in resP])
    caQ = np.array([r["ca"] for r in resQ])
    nP, nQ = len(resP), len(resQ)
    L = min(16, nP, nQ)
    seeds = []
    for j in range(0, max(1, nQ - L + 1), seed_stride_q):
        qseg = caQ[j:j + L]
        qmean = qseg.mean(axis=0)
        qc = qseg - qmean
        best = (999.0, None, None)
        for i in range(0, max(1, nP - L + 1)):
            pseg = caP[i:i + L]
            pmean = pseg.mean(axis=0)
            pc = pseg - pmean
            U, _, Vt = np.linalg.svd(pc.T @ qc)
            det = float(np.linalg.det(Vt.T @ U.T))
            if det < 0:
                Vt = Vt.copy()
                Vt[2, :] = -Vt[2, :]
            R0 = Vt.T @ U.T
            t0 = qmean - pmean @ R0.T
            diff = pseg @ R0.T + t0 - qseg
            rm = float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
            if rm < best[0]:
                best = (rm, R0, t0)
        if best[1] is not None:
            seeds.append(best)
    seeds.sort(key=lambda x: x[0])

    d0_dp = max(1.5, 1.24 * ((min(nP, nQ) - 15.0) ** (1.0 / 3.0)) - 1.8) if min(nP, nQ) > 15 else 1.5
    inv_d02 = 1.0 / (d0_dp * d0_dp)
    best_res = None
    for _, R, t in seeds[:n_seeds]:
        pairs = []
        for _ in range(8):
            P_tr = caP @ R.T + t
            diff = P_tr[:, None, :] - caQ[None, :, :]
            D2 = np.sum(diff * diff, axis=2)
            D = np.sqrt(D2)
            S_list = (1.0 / (1.0 + D2 * inv_d02)).tolist()

            F_prev = [0.0] * (nQ + 1)
            bt = [None] * (nP + 1)
            for i in range(1, nP + 1):
                si = S_list[i - 1]
                F_cur = [0.0] * (nQ + 1)
                bti = [0] * (nQ + 1)
                fp = F_prev
                fc_jm1 = 0.0
                for j in range(1, nQ + 1):
                    s1 = fp[j - 1] + si[j - 1]
                    s2 = fp[j] + gap
                    s3 = fc_jm1 + gap
                    if s1 >= s2 and s1 >= s3:
                        fc_jm1 = s1
                        bti[j] = 1
                    elif s2 >= s3:
                        fc_jm1 = s2
                        bti[j] = 2
                    else:
                        fc_jm1 = s3
                        bti[j] = 3
                    F_cur[j] = fc_jm1
                F_prev = F_cur
                bt[i] = bti

            i, j = nP, nQ
            pairs = []
            while i > 0 and j > 0:
                code = bt[i][j]
                if code == 1:
                    pairs.append((i - 1, j - 1))
                    i -= 1
                    j -= 1
                elif code == 2:
                    i -= 1
                else:
                    j -= 1
            pairs.reverse()
            close = [(p, q) for p, q in pairs if D[p, q] < 4.5]
            if len(close) < 12:
                close = sorted(pairs, key=lambda pq: D[pq[0], pq[1]])[:min(20, len(pairs))]
            R, t = kabsch(caP[[p for p, q in close]], caQ[[q for p, q in close]])
        P_tr = caP @ R.T + t
        close = [(p, q) for p, q in pairs if float(np.linalg.norm(P_tr[p] - caQ[q])) < 5.0]
        if len(close) < 10:
            continue
        d_cl = np.array([float(np.linalg.norm(P_tr[p] - caQ[q])) for p, q in close])
        tm_q = tm_score(d_cl, nQ)
        tm_p = tm_score(d_cl, nP)
        rmsd = float(np.sqrt(np.mean(d_cl * d_cl)))
        if best_res is None or tm_q > best_res["tm_Q"]:
            best_res = {
                "R": R, "t": t, "pairs": close, "all_pairs": pairs,
                "tm_Q": tm_q, "tm_P": tm_p, "rmsd": rmsd, "n_aln": len(close),
            }
    return best_res


def fmt_stats(vals):
    arr = [float(x) for x in vals if x is not None]
    if not arr:
        return None
    return {
        "n": len(arr),
        "median": round(float(np.median(arr)), 4),
        "mean": round(float(np.mean(arr)), 4),
        "q25": round(float(np.percentile(arr, 25)), 4),
        "q75": round(float(np.percentile(arr, 75)), 4),
        "min": round(float(np.min(arr)), 4),
        "max": round(float(np.max(arr)), 4),
    }


def mwu(a, b, label_a="a", label_b="b"):
    aa = [float(x) for x in a if x is not None]
    bb = [float(x) for x in b if x is not None]
    if not aa or not bb:
        return None
    has_ties = (len(set(aa + bb)) < len(aa) + len(bb))
    # Use method="auto" (exact when no ties, tie-corrected asymptotic when ties exist)
    res = mannwhitneyu(aa, bb, alternative="two-sided", method="auto")
    # Also compute exact p-value via scipy exact ONLY if no ties (else note asymptotic)
    method_used = "asymptotic_tie_corrected" if has_ties else "exact"
    return {
        f"{label_a}": fmt_stats(aa),
        f"{label_b}": fmt_stats(bb),
        "U": float(res.statistic),
        "p_value": float(res.pvalue),
        "method": method_used,
    }


def run_check_b(struct_audit):
    records = struct_audit["per_structure_audit"]
    bact = [r for r in records if r["group"] == "bact_triad"]
    bdna = [r for r in records if r["group"] == "bdna_whth"]
    pos_all = [r for r in records if r["group"] == "pos_control"]

    subsets = {
        "pos_n8": pos_all,
        "pos_n7": [r for r in pos_all if r["id"] != "1QBJ_ADAR1_Za"],
        "pos_n6_nat": [r for r in pos_all if r["id"] not in ("1QBJ_ADAR1_Za", "7C0J_H5_Za")],
        "pos_n5_nr": [
            r for r in pos_all
            if r["id"] not in ("1QBJ_ADAR1_Za", "7C0J_H5_Za", "A0A2Y9G3B4_ZBP1")
        ],
    }

    metrics = {
        "tm_norm_1QBJ": lambda r: r["align_1QBJ"]["tm_norm_1QBJ"],
        "n_exact_canon9": lambda r: r["n_exact_canon9"],
        "ladder3_net_charge": lambda r: r["electrostatics"]["ladder3_net_charge"],
        "iface_6A_net_charge": lambda r: r["electrostatics"]["iface_6A_net_charge"],
        "wing_span_aa": lambda r: r["beta_wing"]["wing_span_Y177_to_W195_aa"],
        "zdna_all_clashes_lt22": lambda r: r["zdna_1QBJ_clashes_domain"]["all_lt22"],
        "arsr_bdna_all_clashes_lt22": lambda r: r["bdna_whth_superposition"]["ArsR_9T6T"]["all_lt22"],
        "min_wing_tip_to_ZDNA_A": lambda r: r["beta_wing"]["min_wing_tip_to_ZDNA_A"],
        "marr_bdna_all_clashes_lt22": lambda r: r["bdna_whth_superposition"]["MarR_3Q5F"]["all_lt22"],
    }

    out = {
        "bact_triad_n": len(bact),
        "bact_triad_pp_wing_count": sum(1 for r in bact if r["has_PP_wing"]),
        "bact_triad_cis_p192_count": sum(1 for r in bact if r["beta_wing"]["is_cis_P192"]),
        "subsets": {},
        "bdna_whth_tm_comparisons": {},
    }

    for sname, srows in subsets.items():
        mres = {}
        for mname, fn in metrics.items():
            mres[mname] = mwu([fn(r) for r in srows], [fn(r) for r in bact], sname, "bact_triad")
        out["subsets"][sname] = {
            "n": len(srows),
            "ids": [r["id"] for r in srows],
            "has_PP_wing_count": sum(1 for r in srows if r["has_PP_wing"]),
            "has_PP_wing_frac": round(sum(1 for r in srows if r["has_PP_wing"]) / len(srows), 4),
            "is_cis_P192_count": sum(1 for r in srows if r["beta_wing"]["is_cis_P192"]),
            "is_cis_P192_frac": round(sum(1 for r in srows if r["beta_wing"]["is_cis_P192"]) / len(srows), 4),
            "has_ladder3_ge_plus2_count": sum(1 for r in srows if r["electrostatics"]["ladder3_net_charge"] >= 2),
            "has_R174_basic_KR_count": sum(1 for r in srows if r["sites9"]["174"]["aa"] in ("K", "R")),
            "metrics_vs_bact_triad": mres,
        }

    # Verify bdna_whth TM-score comparisons
    bdna_tm = [r["align_1QBJ"]["tm_norm_1QBJ"] for r in bdna]
    bact_tm = [r["align_1QBJ"]["tm_norm_1QBJ"] for r in bact]
    out["bdna_whth_tm_comparisons"] = {
        "bdna_whth_ids": [r["id"] for r in bdna],
        "bdna_whth_vs_bact_triad": mwu(bdna_tm, bact_tm, "bdna_whth", "bact_triad"),
        "bdna_whth_vs_pos_n8": mwu(bdna_tm, [r["align_1QBJ"]["tm_norm_1QBJ"] for r in subsets["pos_n8"]], "bdna_whth", "pos_n8"),
        "bdna_whth_vs_pos_n7": mwu(bdna_tm, [r["align_1QBJ"]["tm_norm_1QBJ"] for r in subsets["pos_n7"]], "bdna_whth", "pos_n7"),
        "bdna_whth_vs_pos_n6_nat": mwu(bdna_tm, [r["align_1QBJ"]["tm_norm_1QBJ"] for r in subsets["pos_n6_nat"]], "bdna_whth", "pos_n6_nat"),
        "bdna_whth_vs_pos_n5_nr": mwu(bdna_tm, [r["align_1QBJ"]["tm_norm_1QBJ"] for r in subsets["pos_n5_nr"]], "bdna_whth", "pos_n5_nr"),
    }
    return out


def measure_dna_patch(res_list, R, t, dna_atoms, canon_ladder_resnums):
    """Measure basic K/R (and acidic D/E) residues and heavy-atom contacts near DNA/RNA.

    Reports measurements against both:
      (a) phosphate atoms (P, OP1, OP2, O1P, O2P) — primary electrostatic metric
      (b) all DNA/RNA heavy atoms — parity check with audit_3d_interface.py
    """
    dna_xyz = np.array([x[4] for x in dna_atoms])
    po4_xyz = np.array([x[4] for x in dna_atoms if x[3] in PO4_ATOM_NAMES])
    assert len(po4_xyz) > 0, "No phosphate atoms found in DNA/RNA chains"

    canon_set = {x for x in canon_ladder_resnums if x is not None}

    kr_po4_6 = []
    kr_po4_45 = []
    de_po4_6 = []
    h_po4_6 = []
    kr_po4_contacts_6 = 0
    kr_po4_contacts_45 = 0

    kr_all_6 = []
    de_all_6 = []
    kr_all_contacts_6 = 0

    for r in res_list:
        coords = np.array([c for _, c in r["atoms"]]) @ R.T + t
        d_po4 = np.linalg.norm(coords[:, None, :] - po4_xyz[None, :, :], axis=2)
        min_po4 = float(d_po4.min())
        d_all = np.linalg.norm(coords[:, None, :] - dna_xyz[None, :, :], axis=2)
        min_all = float(d_all.min())

        is_canon = r["resnum"] in canon_set
        tag = f"{r['aa']}{r['resnum']}"
        if min_po4 < 6.0:
            if r["aa"] in ("K", "R"):
                c6 = int((d_po4 < 6.0).sum())
                c45 = int((d_po4 < 4.5).sum())
                kr_po4_6.append({
                    "res": tag, "resnum": r["resnum"], "aa": r["aa"],
                    "min_dist_A": round(min_po4, 2),
                    "is_canon_169_170_174": is_canon,
                    "atom_contacts_6A": c6, "atom_contacts_4_5A": c45,
                })
                kr_po4_contacts_6 += c6
                kr_po4_contacts_45 += c45
                if min_po4 < 4.5:
                    kr_po4_45.append(tag)
            elif r["aa"] in ("D", "E"):
                de_po4_6.append({"res": tag, "resnum": r["resnum"], "min_dist_A": round(min_po4, 2)})
            elif r["aa"] == "H":
                h_po4_6.append({"res": tag, "resnum": r["resnum"], "min_dist_A": round(min_po4, 2)})

        if min_all < 6.0:
            if r["aa"] in ("K", "R"):
                kr_all_6.append({"res": tag, "resnum": r["resnum"], "is_canon_169_170_174": is_canon})
                kr_all_contacts_6 += int((d_all < 6.0).sum())
            elif r["aa"] in ("D", "E"):
                de_all_6.append(tag)

    canon_kr_po4_6 = [x["res"] for x in kr_po4_6 if x["is_canon_169_170_174"]]
    noncanon_kr_po4_6 = [x["res"] for x in kr_po4_6 if not x["is_canon_169_170_174"]]
    canon_kr_all_6 = [x["res"] for x in kr_all_6 if x["is_canon_169_170_174"]]
    noncanon_kr_all_6 = [x["res"] for x in kr_all_6 if not x["is_canon_169_170_174"]]

    return {
        "po4_6A_total_KR": len(kr_po4_6),
        "po4_6A_canonical_KR": len(canon_kr_po4_6),
        "po4_6A_non_canonical_KR": len(noncanon_kr_po4_6),
        "po4_6A_total_DE": len(de_po4_6),
        "po4_6A_total_H": len(h_po4_6),
        "po4_6A_net_charge": len(kr_po4_6) - len(de_po4_6),
        "po4_6A_KR_heavy_atom_contacts": kr_po4_contacts_6,
        "po4_4_5A_total_KR": len(kr_po4_45),
        "po4_4_5A_KR_heavy_atom_contacts": kr_po4_contacts_45,
        "po4_6A_canonical_KR_list": canon_kr_po4_6,
        "po4_6A_non_canonical_KR_list": noncanon_kr_po4_6,
        "po4_6A_DE_list": [x["res"] for x in de_po4_6],
        "po4_6A_H_list": [x["res"] for x in h_po4_6],
        "all_dna_6A_total_KR": len(kr_all_6),
        "all_dna_6A_canonical_KR": len(canon_kr_all_6),
        "all_dna_6A_non_canonical_KR": len(noncanon_kr_all_6),
        "all_dna_6A_total_DE": len(de_all_6),
        "all_dna_6A_net_charge": len(kr_all_6) - len(de_all_6),
        "all_dna_6A_KR_heavy_atom_contacts": kr_all_contacts_6,
    }


def load_cohort_domains(struct_audit):
    """Load exact domain residue lists matching cohort_manifest.tsv / structure_interface_audit.json."""
    pdb_chain_map = {
        "1QBJ": "A", "2GXB": "A", "7C0J": "A", "3EYI": "A",
        "1J75": "A", "1SFU": "A", "4KMF": "A",
        "1HST": "A", "9T6T": "A", "3Q5F": "A", "1H9T": "A", "1VTN": "C",
    }
    loaded = {}
    for r in struct_audit["per_structure_audit"]:
        if r["id"] == "A0A2U9NUF7_dsRBD":
            continue  # non-wHTH dsRBD fold excluded from structural wHTH checks
        fid = r["accession"]
        drng = None if r["source_type"] == "pdb" and r["id"] == "7C0J_H5_Za" else tuple(r["domain_range"])
        if r["source_type"] == "pdb":
            path = os.path.join(PDB_DIR, f"{fid}.cif.gz")
            chid = pdb_chain_map[fid]
        else:
            path = os.path.join(AFDB_DIR, f"{fid}.cif")
            chid = None
        loaded[r["id"]] = load_chain(path, chid, drng)
    return loaded


def run_check_c1(struct_audit, domains):
    """3D K/R phosphate-patch charge: Z-DNA (1QBJ) vs cognate B-DNA wHTH crystal complexes."""
    res_1qbj = load_chain(os.path.join(PDB_DIR, "1QBJ.cif.gz"), "A")
    zdna_atoms = load_dna_atoms(os.path.join(PDB_DIR, "1QBJ.cif.gz"), ["D", "E"])
    I3 = np.eye(3)
    z0 = np.zeros(3)

    per_struct_zdna = []
    for r in struct_audit["per_structure_audit"]:
        sid = r["id"]
        if r["group"] not in ("pos_control", "bact_triad", "bdna_whth", "neg_control") or sid not in domains:
            continue
        dom_r = domains[sid]
        if sid == "1QBJ_ADAR1_Za":
            R, t = I3, z0
        else:
            aln = align_3d_fast(dom_r, res_1qbj)
            R, t = aln["R"], aln["t"]
        canon_nums = [r["sites9"][str(p)]["resnum"] for p in (169, 170, 174)]
        patch = measure_dna_patch(dom_r, R, t, zdna_atoms, canon_nums)
        per_struct_zdna.append({
            "id": sid,
            "group": r["group"],
            "carrier_class": r["carrier_class"],
            "ladder3_net_charge": r["electrostatics"]["ladder3_net_charge"],
            "audit_iface_6A_net_charge": r["electrostatics"]["iface_6A_net_charge"],
            **patch,
        })

    # Cognate B-DNA crystal complexes for bdna_whth (verify 1HST has no DNA)
    hst_has_dna = False
    with gzip.open(os.path.join(PDB_DIR, "1HST.cif.gz"), "rt") as fh:
        hst_st = PARSER.get_structure("1HST", fh)[0]
    for ch in hst_st:
        rns = {res.get_resname().strip() for res in ch if res.id[0] == " "}
        if rns & {"DA", "DC", "DG", "DT", "A", "C", "G", "U"}:
            hst_has_dna = True

    rec_by_id = {r["id"]: r for r in struct_audit["per_structure_audit"]}
    cognate_specs = [
        ("9T6T_ArsR_CadC", "9T6T", "A", (35, 105), ["C", "D"], "primary"),
        ("3Q5F_MarR_SlyA", "3Q5F", "A", (42, 112), ["C", "D"], "primary"),
        ("1H9T_GntR_FadR", "1H9T", "A", (5, 76),   ["X", "Y"], "primary"),
        ("1VTN_FoxA3",     "1VTN", "C", (117, 195),["A", "B"], "primary"),
        # Supplementary cached complete-duplex B-DNA wHTH crystal structures
        ("1Z9C_OhrR_MarR", "1Z9C", "A", (42, 114), ["G", "H"], "supplementary"),
        ("2UZK_FOXO3a",    "2UZK", "A", (157, 253),["B", "E"], "supplementary"),
        ("4ON0_NolR",      "4ON0", "A", (6, 102),  ["E", "F"], "supplementary"),
    ]
    cognate_bdna = []
    for sid, pid, pch, rng, dchs, tier in cognate_specs:
        dom_r = load_chain(os.path.join(PDB_DIR, f"{pid}.cif.gz"), pch, rng)
        dna_atoms = load_dna_atoms(os.path.join(PDB_DIR, f"{pid}.cif.gz"), dchs)
        if sid in rec_by_id:
            canon_nums = [rec_by_id[sid]["sites9"][str(p)]["resnum"] for p in (169, 170, 174)]
            q3 = rec_by_id[sid]["electrostatics"]["ladder3_net_charge"]
        else:
            aln = align_3d_fast(dom_r, res_1qbj)
            q2p = {res_1qbj[q]["resnum"]: p for p, q in aln["all_pairs"]}
            canon_nums = [dom_r[q2p[p]]["resnum"] if p in q2p else None for p in (169, 170, 174)]
            q3 = sum(CHG.get(dom_r[q2p[p]]["aa"], 0) for p in (169, 170, 174) if p in q2p)
        patch = measure_dna_patch(dom_r, I3, z0, dna_atoms, canon_nums)
        cognate_bdna.append({
            "id": sid,
            "pdb": pid,
            "tier": tier,
            "dna_chains": dchs,
            "dom_range": list(rng),
            "ladder3_net_charge": q3,
            **patch,
        })

    # Verify exact parity with audit_3d_interface.py's all-DNA iface_6A_net_charge
    max_parity_diff = max(abs(x["all_dna_6A_net_charge"] - x["audit_iface_6A_net_charge"]) for x in per_struct_zdna)

    pos8 = [x for x in per_struct_zdna if x["group"] == "pos_control"]
    pos7 = [x for x in pos8 if x["id"] != "1QBJ_ADAR1_Za"]
    pos6 = [x for x in pos7 if x["id"] != "7C0J_H5_Za"]
    bact = [x for x in per_struct_zdna if x["group"] == "bact_triad"]
    bdna_prim = [x for x in cognate_bdna if x["tier"] == "primary"]
    bdna_all = cognate_bdna

    patch_metrics = [
        "po4_6A_total_KR",
        "po4_6A_canonical_KR",
        "po4_6A_non_canonical_KR",
        "po4_6A_net_charge",
        "po4_6A_KR_heavy_atom_contacts",
        "po4_4_5A_total_KR",
        "po4_4_5A_KR_heavy_atom_contacts",
        "all_dna_6A_total_KR",
        "all_dna_6A_non_canonical_KR",
        "all_dna_6A_net_charge",
    ]

    comparisons = {}
    pairs = [
        ("pos_n8_vs_bact_triad", pos8, "pos_n8", bact, "bact_triad"),
        ("pos_n7_vs_bact_triad", pos7, "pos_n7", bact, "bact_triad"),
        ("pos_n6_nat_vs_bact_triad", pos6, "pos_n6_nat", bact, "bact_triad"),
        ("pos_n7_vs_bdna_cognate_n4", pos7, "pos_n7", bdna_prim, "bdna_cognate_n4"),
        ("pos_n8_vs_bdna_cognate_n4", pos8, "pos_n8", bdna_prim, "bdna_cognate_n4"),
        ("bact_triad_vs_bdna_cognate_n4", bact, "bact_triad", bdna_prim, "bdna_cognate_n4"),
        ("pos_n7_vs_bdna_cognate_n7", pos7, "pos_n7", bdna_all, "bdna_cognate_n7"),
        ("bact_triad_vs_bdna_cognate_n7", bact, "bact_triad", bdna_all, "bdna_cognate_n7"),
    ]
    for key, ga, la, gb, lb in pairs:
        comparisons[key] = {m: mwu([x[m] for x in ga], [x[m] for x in gb], la, lb) for m in patch_metrics}

    return {
        "note": (
            "1HST (Histone H5) is an apo crystal structure with no DNA atoms and is excluded from "
            "cognate B-DNA contact measurements. 13CT (SqrR) contains only 1 DNA strand in the ASU "
            "so is excluded from cognate duplex contacts (included in Check A fold matrix). "
            "2UZK cognate duplex uses chains B+E (chains B/E are the primary duplex contacting A; F is a packing mate). "
            "Parity check vs audit_3d_interface.py all-DNA iface_6A_net_charge max |diff| = " + str(max_parity_diff)
        ),
        "1HST_has_dna_in_pdb": hst_has_dna,
        "parity_max_abs_diff_all_dna_net_charge": max_parity_diff,
        "group_summaries": {
            "pos_n8_on_1QBJ_ZDNA": {m: fmt_stats([x[m] for x in pos8]) for m in patch_metrics},
            "pos_n7_on_1QBJ_ZDNA": {m: fmt_stats([x[m] for x in pos7]) for m in patch_metrics},
            "pos_n6_nat_on_1QBJ_ZDNA": {m: fmt_stats([x[m] for x in pos6]) for m in patch_metrics},
            "bact_triad_n25_on_1QBJ_ZDNA": {m: fmt_stats([x[m] for x in bact]) for m in patch_metrics},
            "bdna_cognate_primary_n4": {m: fmt_stats([x[m] for x in bdna_prim]) for m in patch_metrics},
            "bdna_cognate_all_n7": {m: fmt_stats([x[m] for x in bdna_all]) for m in patch_metrics},
        },
        "mann_whitney_comparisons": comparisons,
        "per_structure_on_1QBJ_ZDNA": per_struct_zdna,
        "per_structure_cognate_BDNA": cognate_bdna,
    }


def summarize_ladder3_group(items):
    n = len(items)
    if n == 0:
        return None
    qs = [x["ladder3_q"] for x in items]
    qs_h = [x["ladder3_q_with_H"] for x in items]
    dist = {str(k): int(sum(1 for q in qs if q == k)) for k in range(-2, 4)}
    n_ge2 = sum(1 for q in qs if q >= 2)
    n_ge3 = sum(1 for q in qs if q >= 3)
    n_r174_kr = sum(1 for x in items if x["aa174"] in ("K", "R"))
    n_r174_h = sum(1 for x in items if x["aa174"] == "H")
    n_ge2_h = sum(1 for q in qs_h if q >= 2)
    return {
        "n": n,
        "median": round(float(np.median(qs)), 3),
        "mean": round(float(np.mean(qs)), 3),
        "min": int(min(qs)),
        "max": int(max(qs)),
        "n_ge_plus2": int(n_ge2),
        "frac_ge_plus2": round(n_ge2 / n, 4),
        "n_eq_plus3": int(n_ge3),
        "frac_eq_plus3": round(n_ge3 / n, 4),
        "n_R174_KR": int(n_r174_kr),
        "frac_R174_KR": round(n_r174_kr / n, 4),
        "n_R174_H": int(n_r174_h),
        "n_ge_plus2_if_H_pos1": int(n_ge2_h),
        "frac_ge_plus2_if_H_pos1": round(n_ge2_h / n, 4),
        "charge_distribution": dist,
    }


def read_fasta(path):
    out = {}
    name = None
    seq = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(seq)
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)
    if name is not None:
        out[name] = "".join(seq)
    return out


def run_check_c2(struct_audit):
    """Full n=165 bacterial Triad+ (and Euk/Vir n=47) ladder3 breakdown."""
    meta_path = os.path.join(DATA_DIR, "sequences", "bacterial_za_metadata.tsv")
    with open(meta_path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    def parse_row(r):
        m9 = r["motif9"]
        assert len(m9) == 9, f"Unexpected motif9 len for {r['acc']}: {m9}"
        aa169, aa170, aa173, aa174, aa177, aa191, aa192, aa193, aa195 = list(m9)
        q = CHG.get(aa169, 0) + CHG.get(aa170, 0) + CHG.get(aa174, 0)
        qh = CHG_WITH_H.get(aa169, 0) + CHG_WITH_H.get(aa170, 0) + CHG_WITH_H.get(aa174, 0)
        return {
            "acc": r["acc"],
            "carrier": r["carrier"],
            "wing_subtype": r["wing_subtype"],
            "in_nr90": r["in_nr90"] == "True",
            "triad_pos": r["triad_pos"] == "True",
            "motif9": m9,
            "aa169": aa169, "aa170": aa170, "aa174": aa174,
            "ladder3_q": q,
            "ladder3_q_with_H": qh,
        }

    all_bact = [parse_row(r) for r in rows]
    tp = [x for x in all_bact if x["triad_pos"]]
    tn = [x for x in all_bact if not x["triad_pos"]]
    tp_nr90 = [x for x in tp if x["in_nr90"]]

    # Verify parity of ladder3_q between sequence MAFFT_motif9 and 3D cohort_manifest for overlapping accs
    by_acc_seq = {x["acc"]: x for x in all_bact}
    overlap_checked = 0
    overlap_mismatches = 0
    struct_triad_false_in_seq = []
    for r in struct_audit["per_structure_audit"]:
        if r["group"] == "bact_triad" and r["accession"] in by_acc_seq:
            overlap_checked += 1
            sq = by_acc_seq[r["accession"]]
            if sq["ladder3_q"] != r["electrostatics"]["ladder3_net_charge"]:
                overlap_mismatches += 1
            if not sq["triad_pos"]:
                struct_triad_false_in_seq.append({
                    "id": r["id"], "acc": r["accession"],
                    "sig9_3D": r["sig9_KKNRYTPPW"], "motif9_seq": sq["motif9"],
                })

    by_carrier = {}
    for c in sorted({x["carrier"] for x in tp}):
        by_carrier[c] = summarize_ladder3_group([x for x in tp if x["carrier"] == c])

    by_carrier_nr90 = {}
    for c in sorted({x["carrier"] for x in tp_nr90}):
        by_carrier_nr90[c] = summarize_ladder3_group([x for x in tp_nr90 if x["carrier"] == c])

    by_wing = {}
    for w in sorted({x["wing_subtype"] for x in tp}):
        by_wing[w] = summarize_ladder3_group([x for x in tp if x["wing_subtype"] == w])

    by_wing_nr90 = {}
    for w in sorted({x["wing_subtype"] for x in tp_nr90}):
        by_wing_nr90[w] = summarize_ladder3_group([x for x in tp_nr90 if x["wing_subtype"] == w])

    cross_carrier_wing = {}
    for c in sorted({x["carrier"] for x in tp}):
        sub = [x for x in tp if x["carrier"] == c]
        cross_carrier_wing[c] = {
            w: summarize_ladder3_group([x for x in sub if x["wing_subtype"] == w])
            for w in sorted({x["wing_subtype"] for x in sub})
        }

    # Euk/Vir n=47 aligned to PF02295.hmm via hmmalign
    euk_afa_path = os.path.join(HMM_CACHE, "euk_vir_pf02295.afa")
    euk_faa_path = os.path.join(HMM_CACHE, "euk_vir_za_domains.faa")
    pf_hmm_path = os.path.join(HMM_CACHE, "PF02295.hmm")
    if not os.path.exists(euk_afa_path) and os.path.exists(euk_faa_path) and os.path.exists(pf_hmm_path):
        subprocess.run(
            ["hmmalign", "--outformat", "afa", "-o", euk_afa_path, pf_hmm_path, euk_faa_path],
            check=True,
        )
    euk_items = []
    if os.path.exists(euk_afa_path):
        afa = read_fasta(euk_afa_path)
        ref_seq = afa["EUK__P55265__Homo_sapiens_d1"]
        mcols = [i for i, ch in enumerate(ref_seq) if ch.isupper() or ch == "-"]
        assert len(mcols) == 67, f"Expected 67 PF02295 match columns, got {len(mcols)}"
        for name, aln_seq in sorted(afa.items()):
            m9 = "".join(aln_seq[mcols[CANON9_HMM1[p] - 1]].upper() for p in CANON9_ORDER)
            aa169, aa170, aa173, aa174, aa177, aa191, aa192, aa193, aa195 = list(m9)
            is_tp = (aa173 == "N" and aa177 == "Y" and aa195 == "W")
            is_zbeta = any(
                (zb.split("_")[0] in name and name.endswith("_" + zb.split("_")[1]))
                for zb in KNOWN_ZBETA
            )
            q = CHG.get(aa169, 0) + CHG.get(aa170, 0) + CHG.get(aa174, 0)
            qh = CHG_WITH_H.get(aa169, 0) + CHG_WITH_H.get(aa170, 0) + CHG_WITH_H.get(aa174, 0)
            wing = "PP_wing" if (aa192 == "P" and aa193 == "P") else (
                "Single_P_wing" if (aa192 == "P" or aa193 == "P") else "Other_wing"
            )
            euk_items.append({
                "id": name,
                "is_zbeta": is_zbeta,
                "triad_pos": is_tp,
                "motif9": m9,
                "wing_subtype": wing,
                "aa169": aa169, "aa170": aa170, "aa174": aa174,
                "ladder3_q": q,
                "ladder3_q_with_H": qh,
            })

    return {
        "parity_3D_vs_MAFFT_motif9": {
            "overlapping_bact_triad_structures": overlap_checked,
            "ladder3_mismatches": overlap_mismatches,
            "struct_NYW_but_seq_triad_pos_False": struct_triad_false_in_seq,
        },
        "bacterial_triad_pos_all_165": summarize_ladder3_group(tp),
        "bacterial_triad_pos_nr90_106": summarize_ladder3_group(tp_nr90),
        "bacterial_triad_neg_all_365": summarize_ladder3_group(tn),
        "bacterial_triad_pos_by_carrier": by_carrier,
        "bacterial_triad_pos_nr90_by_carrier": by_carrier_nr90,
        "bacterial_triad_pos_by_wing_subtype": by_wing,
        "bacterial_triad_pos_nr90_by_wing_subtype": by_wing_nr90,
        "bacterial_triad_pos_carrier_x_wing": cross_carrier_wing,
        "euk_vir_controls": {
            "all_47": summarize_ladder3_group(euk_items),
            "triad_pos_only": summarize_ladder3_group([x for x in euk_items if x["triad_pos"]]),
            "non_zbeta_triad_pos": summarize_ladder3_group([x for x in euk_items if x["triad_pos"] and not x["is_zbeta"]]),
            "zbeta_only": summarize_ladder3_group([x for x in euk_items if x["is_zbeta"]]),
            "triad_pos_PP_wing": summarize_ladder3_group([x for x in euk_items if x["triad_pos"] and x["wing_subtype"] == "PP_wing"]),
            "triad_pos_non_PP_wing": summarize_ladder3_group([x for x in euk_items if x["triad_pos"] and x["wing_subtype"] != "PP_wing"]),
            "per_sequence": euk_items,
        },
        "aa_counts_triad_pos_165": {
            "pos169": dict(collections.Counter(x["aa169"] for x in tp).most_common()),
            "pos170": dict(collections.Counter(x["aa170"] for x in tp).most_common()),
            "pos174": dict(collections.Counter(x["aa174"] for x in tp).most_common()),
        },
    }


def run_check_a(struct_audit, domains):
    """Pairwise TM-score matrix & UPGMA clustering across 45 wHTH domains."""
    rec_by_id = {r["id"]: r for r in struct_audit["per_structure_audit"]}

    items = []
    # Core 39 wHTH structures from Pillar 1 (8 pos + 25 bact_triad + 1 LactoNEG + 5 bdna_whth)
    for r in struct_audit["per_structure_audit"]:
        sid = r["id"]
        if sid not in domains:
            continue
        if r["group"] == "pos_control":
            subg = "Za_pos"
            if sid == "7C0J_H5_Za":
                subg = "Za_pos_eng"
        elif r["group"] == "bact_triad":
            ws = r["wing_subtype"]
            if ws == "SubtypeA_cisProPro_wing":
                subg = "Bact_cisPP"
            elif ws == "SubtypeA2_transPro_wing":
                subg = "Bact_transP"
            elif ws == "SubtypeB_truncated_aromatic_wing":
                subg = "Bact_arom"
            else:
                subg = "Bact_other"
        elif r["group"] == "neg_control":
            subg = "LactoNEG"
        else:
            subg = "BDNA_wHTH"
        items.append({
            "id": sid,
            "group": r["group"],
            "subgroup": subg,
            "carrier_class": r["carrier_class"],
            "wing_subtype": r["wing_subtype"],
            "n_res": len(domains[sid]),
            "res": domains[sid],
        })

    # Add cached IclR crystal wHTHs (1MKM, 2G7U) and extra B-DNA wHTHs (1Z9C, 2UZK, 4ON0, 13CT)
    extra_specs = [
        ("1MKM_IclR_Tm",  "iclr_whth", "IclR_wHTH", os.path.join(PDB_EXTRA_DIR, "1MKM.cif.gz"), "A", (1, 65)),
        ("2G7U_IclR_Rhod","iclr_whth", "IclR_wHTH", os.path.join(PDB_EXTRA_DIR, "2G7U.cif.gz"), "A", (9, 72)),
        ("1Z9C_OhrR_MarR","bdna_whth_extra", "BDNA_wHTH_extra", os.path.join(PDB_DIR, "1Z9C.cif.gz"), "A", (42, 114)),
        ("2UZK_FOXO3a",   "bdna_whth_extra", "BDNA_wHTH_extra", os.path.join(PDB_DIR, "2UZK.cif.gz"), "A", (157, 253)),
        ("4ON0_NolR",     "bdna_whth_extra", "BDNA_wHTH_extra", os.path.join(PDB_DIR, "4ON0.cif.gz"), "A", (6, 102)),
        ("13CT_SqrR_ArsR","bdna_whth_extra", "BDNA_wHTH_extra", os.path.join(PDB_DIR, "13CT.cif.gz"), "A", (18, 90)),
    ]
    for sid, grp, subg, path, chid, rng in extra_specs:
        if os.path.exists(path):
            rlist = load_chain(path, chid, rng)
            items.append({
                "id": sid,
                "group": grp,
                "subgroup": subg,
                "carrier_class": grp,
                "wing_subtype": "n/a",
                "n_res": len(rlist),
                "res": rlist,
            })

    n = len(items)
    tm_sym = np.eye(n, dtype=np.float64)
    tm_min = np.eye(n, dtype=np.float64)
    tm_max = np.eye(n, dtype=np.float64)

    t0 = time.time()
    n_pairs = n * (n - 1) // 2
    for i in range(n):
        for j in range(i + 1, n):
            aln = align_3d_fast(items[i]["res"], items[j]["res"])
            if aln is None:
                v_mean = v_min = v_max = 0.0
            else:
                v_p, v_q = aln["tm_P"], aln["tm_Q"]
                v_mean = 0.5 * (v_p + v_q)
                v_min = min(v_p, v_q)
                v_max = max(v_p, v_q)
            tm_sym[i, j] = tm_sym[j, i] = v_mean
            tm_min[i, j] = tm_min[j, i] = v_min
            tm_max[i, j] = tm_max[j, i] = v_max
    elapsed = time.time() - t0
    print(f"Check A: computed {n_pairs} pairwise TM alignments ({n}x{n}) in {elapsed:.1f}s")

    ids = [x["id"] for x in items]
    id2idx = {x["id"]: idx for idx, x in enumerate(items)}

    def group_idx(pred):
        return [idx for idx, x in enumerate(items) if pred(x)]

    def pairwise_block(mat, idx_a, idx_b, same=False):
        vals = []
        if same:
            for a_i in range(len(idx_a)):
                for b_i in range(a_i + 1, len(idx_a)):
                    vals.append(float(mat[idx_a[a_i], idx_a[b_i]]))
        else:
            for ia in idx_a:
                for ib in idx_b:
                    if ia != ib:
                        vals.append(float(mat[ia, ib]))
        return fmt_stats(vals)

    g_za8 = group_idx(lambda x: x["group"] == "pos_control")
    g_za7 = group_idx(lambda x: x["group"] == "pos_control" and x["id"] != "1QBJ_ADAR1_Za")
    g_za6 = group_idx(lambda x: x["group"] == "pos_control" and x["id"] not in ("1QBJ_ADAR1_Za", "7C0J_H5_Za"))
    g_bact = group_idx(lambda x: x["group"] == "bact_triad")
    g_pp = group_idx(lambda x: x["subgroup"] == "Bact_cisPP")
    g_transp = group_idx(lambda x: x["subgroup"] == "Bact_transP")
    g_xpb = group_idx(lambda x: x["carrier_class"] == "Helicase_SF2_XPB")
    g_arom = group_idx(lambda x: x["subgroup"] == "Bact_arom")
    g_bdna5 = group_idx(lambda x: x["group"] == "bdna_whth")
    g_bdna_all = group_idx(lambda x: x["group"] in ("bdna_whth", "bdna_whth_extra"))
    g_iclr = group_idx(lambda x: x["group"] == "iclr_whth")
    g_nonza_whth = group_idx(lambda x: x["group"] in ("bdna_whth", "bdna_whth_extra", "iclr_whth"))
    g_lacto = group_idx(lambda x: x["id"] == "A0A0R2BT23_LactoNEG")

    summary_specs = [
        ("within_Za_pos_n6_nat", g_za6, g_za6, True),
        ("within_Za_pos_n7", g_za7, g_za7, True),
        ("within_Za_pos_n8", g_za8, g_za8, True),
        ("within_bact_triad_n25", g_bact, g_bact, True),
        ("within_bact_cisPP_n3", g_pp, g_pp, True),
        ("within_bact_XPB_n4", g_xpb, g_xpb, True),
        ("within_bact_arom_n18", g_arom, g_arom, True),
        ("within_bdna_whth_n5", g_bdna5, g_bdna5, True),
        ("within_bdna_plus_extra_n9", g_bdna_all, g_bdna_all, True),
        ("within_iclr_n2", g_iclr, g_iclr, True),
        ("bact_triad_vs_Za_n6_nat", g_bact, g_za6, False),
        ("bact_triad_vs_Za_n7", g_bact, g_za7, False),
        ("bact_cisPP_vs_Za_n6_nat", g_pp, g_za6, False),
        ("bact_cisPP_vs_Za_n7", g_pp, g_za7, False),
        ("bact_transP_vs_Za_n6_nat", g_transp, g_za6, False),
        ("bact_XPB_vs_Za_n6_nat", g_xpb, g_za6, False),
        ("bact_arom_vs_Za_n6_nat", g_arom, g_za6, False),
        ("bact_triad_vs_bdna_whth_n5", g_bact, g_bdna5, False),
        ("bact_triad_vs_iclr_n2", g_bact, g_iclr, False),
        ("bact_triad_vs_nonza_whth_n11", g_bact, g_nonza_whth, False),
        ("bact_cisPP_vs_nonza_whth_n11", g_pp, g_nonza_whth, False),
        ("bact_arom_vs_nonza_whth_n11", g_arom, g_nonza_whth, False),
        ("Za_n6_nat_vs_bdna_whth_n5", g_za6, g_bdna5, False),
        ("Za_n6_nat_vs_iclr_n2", g_za6, g_iclr, False),
        ("Za_n6_nat_vs_nonza_whth_n11", g_za6, g_nonza_whth, False),
        ("LactoNEG_vs_Za_n6_nat", g_lacto, g_za6, False),
        ("LactoNEG_vs_bact_triad", g_lacto, g_bact, False),
        ("LactoNEG_vs_nonza_whth_n11", g_lacto, g_nonza_whth, False),
    ]
    block_stats_mean = {k: pairwise_block(tm_sym, ia, ib, same) for k, ia, ib, same in summary_specs}
    block_stats_min = {k: pairwise_block(tm_min, ia, ib, same) for k, ia, ib, same in summary_specs}

    # Per-structure nearest neighbor (excluding self AND excluding 1QBJ<->2GXB duplicate only if reported separately)
    nearest_neighbors = []
    for i, x in enumerate(items):
        order = sorted([(j, float(tm_sym[i, j])) for j in range(n) if j != i], key=lambda z: -z[1])
        top3 = [{"id": items[j]["id"], "subgroup": items[j]["subgroup"], "tm_mean": round(v, 4)} for j, v in order[:3]]
        # Mean TM to Za_n6_nat (excluding self), to nonza_whth_n11 (excluding self), and delta
        za_ref = [j for j in g_za6 if j != i]
        nz_ref = [j for j in g_nonza_whth if j != i]
        m_za = float(np.mean([tm_sym[i, j] for j in za_ref]))
        m_nz = float(np.mean([tm_sym[i, j] for j in nz_ref]))
        nearest_neighbors.append({
            "id": x["id"],
            "group": x["group"],
            "subgroup": x["subgroup"],
            "carrier_class": x["carrier_class"],
            "n_res": x["n_res"],
            "mean_tm_to_Za_n6_nat": round(m_za, 4),
            "mean_tm_to_nonza_whth_n11": round(m_nz, 4),
            "delta_tm_Za_minus_nonza": round(m_za - m_nz, 4),
            "top3_neighbors": top3,
        })

    # Per-query Mann-Whitney: for bact_triad (n=25), is delta_tm (Za - nonza) > 0 or higher than bdna/iclr?
    nn_bact = [x for x in nearest_neighbors if x["group"] == "bact_triad"]
    nn_arom = [x for x in nearest_neighbors if x["subgroup"] == "Bact_arom"]
    nn_pp = [x for x in nearest_neighbors if x["subgroup"] == "Bact_cisPP"]
    nn_xpb = [x for x in nearest_neighbors if x["carrier_class"] == "Helicase_SF2_XPB"]
    nn_za = [x for x in nearest_neighbors if x["group"] == "pos_control" and x["id"] not in ("1QBJ_ADAR1_Za", "7C0J_H5_Za")]
    nn_nz = [x for x in nearest_neighbors if x["group"] in ("bdna_whth", "bdna_whth_extra", "iclr_whth")]

    # UPGMA clustering on distance D = 1 - tm_sym (and verify cophenetic r)
    D_mean = np.clip(1.0 - tm_sym, 0.0, 1.0)
    np.fill_diagonal(D_mean, 0.0)
    cond = squareform(D_mean, checks=True)
    Z = linkage(cond, method="average")
    coph_r, _ = cophenet(Z, cond)

    # Also build Newick string for the UPGMA tree
    def to_newick(node_id):
        if node_id < n:
            return items[node_id]["id"]
        row = Z[node_id - n]
        left, right, dist = int(row[0]), int(row[1]), float(row[2])
        # Store branch lengths from child height to parent height
        lh = 0.0 if left < n else float(Z[left - n, 2])
        rh = 0.0 if right < n else float(Z[right - n, 2])
        return f"({to_newick(left)}:{max(0.0, (dist - lh) / 2.0):.4f},{to_newick(right)}:{max(0.0, (dist - rh) / 2.0):.4f})"

    newick = to_newick(2 * n - 2) + ";"

    # Check leaf order in UPGMA dendrogram & cluster purity across k=2..6
    def leaf_order(node_id):
        if node_id < n:
            return [node_id]
        row = Z[node_id - n]
        return leaf_order(int(row[0])) + leaf_order(int(row[1]))

    order_idx = leaf_order(2 * n - 2)
    upgma_leaf_order = [
        {"id": items[i]["id"], "group": items[i]["group"], "subgroup": items[i]["subgroup"]}
        for i in order_idx
    ]

    clusters_by_k = {}
    for k in (2, 3, 4, 5, 6):
        labels = fcluster(Z, t=k, criterion="maxclust")
        cdict = collections.defaultdict(list)
        for idx, lab in enumerate(labels):
            cdict[int(lab)].append(items[idx])
        clusters_by_k[f"k={k}"] = {
            f"C{lab}": {
                "n": len(mem),
                "subgroup_counts": dict(collections.Counter(m["subgroup"] for m in mem)),
                "members": [m["id"] for m in mem],
            }
            for lab, mem in sorted(cdict.items())
        }

    # Find exact smallest UPGMA clade containing all Za_n6_nat (and which non-Za/bact structures interleave inside it!)
    za6_set = set(g_za6)
    smallest_za6_clade = None
    for row_i in range(n - 1):
        mem_ids = leaf_order(n + row_i)
        if za6_set.issubset(set(mem_ids)):
            mem_items = [items[j] for j in mem_ids]
            smallest_za6_clade = {
                "merge_distance_1_minus_tm": round(float(Z[row_i, 2]), 4),
                "implied_avg_tm": round(1.0 - float(Z[row_i, 2]), 4),
                "n_members": len(mem_items),
                "subgroup_counts": dict(collections.Counter(m["subgroup"] for m in mem_items)),
                "members": [m["id"] for m in mem_items],
            }
            break

    # Same for TM_min (conservative length-penalized distance)
    D_min = np.clip(1.0 - tm_min, 0.0, 1.0)
    np.fill_diagonal(D_min, 0.0)
    Z_min = linkage(squareform(D_min, checks=True), method="average")
    coph_r_min, _ = cophenet(Z_min, squareform(D_min, checks=True))

    def leaf_order_z(zmat, node_id):
        if node_id < n:
            return [node_id]
        row = zmat[node_id - n]
        return leaf_order_z(zmat, int(row[0])) + leaf_order_z(zmat, int(row[1]))

    smallest_za6_clade_min = None
    for row_i in range(n - 1):
        mem_ids = leaf_order_z(Z_min, n + row_i)
        if za6_set.issubset(set(mem_ids)):
            mem_items = [items[j] for j in mem_ids]
            smallest_za6_clade_min = {
                "merge_distance_1_minus_tm_min": round(float(Z_min[row_i, 2]), 4),
                "implied_avg_tm_min": round(1.0 - float(Z_min[row_i, 2]), 4),
                "n_members": len(mem_items),
                "subgroup_counts": dict(collections.Counter(m["subgroup"] for m in mem_items)),
                "members": [m["id"] for m in mem_items],
            }
            break

    # Clean TM_sym matrix saved rounded to 4 decimals
    return {
        "n_structures": n,
        "n_pairs": n_pairs,
        "runtime_sec": round(elapsed, 2),
        "method": (
            "Pairwise multi-seed Kabsch + iterative 3D Needleman-Wunsch DP (exact same scoring as "
            "scripts/audit_3d_interface.py; TM_mean = 0.5*(tm_P + tm_Q), TM_min = min(tm_P, tm_Q)). "
            "TMalign/USalign/foldseek CLI were not installed locally."
        ),
        "ids": ids,
        "metadata": [
            {
                "id": x["id"], "group": x["group"], "subgroup": x["subgroup"],
                "carrier_class": x["carrier_class"], "wing_subtype": x["wing_subtype"],
                "n_res": x["n_res"],
            }
            for x in items
        ],
        "tm_mean_matrix": [[round(float(v), 4) for v in row] for row in tm_sym],
        "tm_min_matrix": [[round(float(v), 4) for v in row] for row in tm_min],
        "pairwise_block_stats_tm_mean": block_stats_mean,
        "pairwise_block_stats_tm_min": block_stats_min,
        "delta_tm_Za_minus_nonza_summary": {
            "Za_n6_nat": fmt_stats([x["delta_tm_Za_minus_nonza"] for x in nn_za]),
            "bact_triad_n25": fmt_stats([x["delta_tm_Za_minus_nonza"] for x in nn_bact]),
            "bact_cisPP_n3": fmt_stats([x["delta_tm_Za_minus_nonza"] for x in nn_pp]),
            "bact_XPB_n4": fmt_stats([x["delta_tm_Za_minus_nonza"] for x in nn_xpb]),
            "bact_arom_n18": fmt_stats([x["delta_tm_Za_minus_nonza"] for x in nn_arom]),
            "nonza_whth_n11": fmt_stats([x["delta_tm_Za_minus_nonza"] for x in nn_nz]),
            "LactoNEG": [x for x in nearest_neighbors if x["id"] == "A0A0R2BT23_LactoNEG"][0]["delta_tm_Za_minus_nonza"],
            "mwu_bact_triad_vs_nonza_whth": mwu(
                [x["delta_tm_Za_minus_nonza"] for x in nn_bact],
                [x["delta_tm_Za_minus_nonza"] for x in nn_nz],
                "bact_triad", "nonza_whth_n11",
            ),
            "mwu_bact_cisPP_vs_bact_arom": mwu(
                [x["delta_tm_Za_minus_nonza"] for x in nn_pp],
                [x["delta_tm_Za_minus_nonza"] for x in nn_arom],
                "bact_cisPP", "bact_arom",
            ),
            "mwu_bact_XPB_vs_nonza_whth": mwu(
                [x["delta_tm_Za_minus_nonza"] for x in nn_xpb],
                [x["delta_tm_Za_minus_nonza"] for x in nn_nz],
                "bact_XPB", "nonza_whth_n11",
            ),
            "mwu_bact_arom_vs_nonza_whth": mwu(
                [x["delta_tm_Za_minus_nonza"] for x in nn_arom],
                [x["delta_tm_Za_minus_nonza"] for x in nn_nz],
                "bact_arom", "nonza_whth_n11",
            ),
        },
        "upgma_tm_mean": {
            "cophenetic_r": round(float(coph_r), 4),
            "newick": newick,
            "smallest_clade_containing_all_Za_n6_nat": smallest_za6_clade,
            "leaf_order": upgma_leaf_order,
            "clusters": clusters_by_k,
        },
        "upgma_tm_min": {
            "cophenetic_r": round(float(coph_r_min), 4),
            "smallest_clade_containing_all_Za_n6_nat": smallest_za6_clade_min,
        },
        "per_structure_nearest_neighbors": nearest_neighbors,
    }


def main():
    # Quick equivalence sanity check between align_3d_fast and audit_3d_interface.align_3d
    import audit_3d_interface as a3
    r_qbj = load_chain(os.path.join(PDB_DIR, "1QBJ.cif.gz"), "A")
    r_sfu = load_chain(os.path.join(PDB_DIR, "1SFU.cif.gz"), "A")
    t_old = a3.align_3d(r_sfu, r_qbj)
    t_new = align_3d_fast(r_sfu, r_qbj)
    assert abs(t_old["tm_Q"] - t_new["tm_Q"]) < 1e-6 and abs(t_old["tm_P"] - t_new["tm_P"]) < 1e-6, (
        f"align_3d_fast mismatch: {t_old['tm_Q']} vs {t_new['tm_Q']}"
    )
    print(f"Parity check OK: align_3d_fast == align_3d on 1SFU vs 1QBJ (tm_Q={t_new['tm_Q']:.6f}, tm_P={t_new['tm_P']:.6f})")

    struct_audit = json.load(open(os.path.join(RESULTS_DIR, "structure_interface_audit.json")))
    domains = load_cohort_domains(struct_audit)

    print("Running Check B...")
    check_b = run_check_b(struct_audit)
    print("Running Check C1 (3D K/R phosphate patch)...")
    check_c1 = run_check_c1(struct_audit, domains)
    print("Running Check C2 (165-domain ladder3 breakdown + Euk/Vir controls)...")
    check_c2 = run_check_c2(struct_audit)
    print("Running Check A (45x45 pairwise TM-score matrix + UPGMA)...")
    check_a = run_check_a(struct_audit, domains)

    payload = {
        "conjecture": "Anthropic Claude Conjecture #278",
        "purpose": "Domain-review follow-up Checks A (structural distance/UPGMA), B (deduplicated positive-control sensitivity), and C (shifted K/R phosphate patch + full 165-domain ladder3 breakdown)",
        "check_b_deduplicated_pillar1": check_b,
        "check_c_electrostatics": {
            "c1_3d_kr_phosphate_patch": check_c1,
            "c2_full_sequence_ladder3": check_c2,
        },
        "check_a_structural_distance_upgma": check_a,
    }
    payload = sanitize_json(payload)
    out_path = os.path.join(RESULTS_DIR, "review_checks_abc.json")
    with open(out_path, "w") as fh:
        json.dump(payload, fh, indent=2, allow_nan=False)
    print(f"Wrote strict RFC 8259 JSON: {out_path} ({os.path.getsize(out_path):,} bytes)")

    # Print concise stdout summary for verification
    print("\n=== CHECK B SUMMARY (pos vs bact_triad n=25) ===")
    for sname, sdat in check_b["subsets"].items():
        print(f"  {sname} (n={sdat['n']}, PP={sdat['has_PP_wing_count']}/{sdat['n']}, cisP192={sdat['is_cis_P192_count']}/{sdat['n']}):")
        for m in ["tm_norm_1QBJ", "n_exact_canon9", "ladder3_net_charge", "iface_6A_net_charge", "wing_span_aa", "zdna_all_clashes_lt22", "arsr_bdna_all_clashes_lt22"]:
            d = sdat["metrics_vs_bact_triad"][m]
            print(f"    {m:28s}: med {d[sname]['median']} [{d[sname]['min']}..{d[sname]['max']}] vs {d['bact_triad']['median']} [{d['bact_triad']['min']}..{d['bact_triad']['max']}] | U={d['U']} P={d['p_value']:.4g}")

    print("\n=== CHECK C1 SUMMARY (6A PO4 K/R patch) ===")
    for gname, gdat in check_c1["group_summaries"].items():
        print(f"  {gname:28s}: totKR={gdat['po4_6A_total_KR']['median']}, noncanKR={gdat['po4_6A_non_canonical_KR']['median']}, netQ={gdat['po4_6A_net_charge']['median']}, contacts6A={gdat['po4_6A_KR_heavy_atom_contacts']['median']}")

    print("\n=== CHECK C2 SUMMARY (ladder3 >= +2) ===")
    for lbl, obj in [("bact_tp_165", check_c2["bacterial_triad_pos_all_165"]), ("bact_tp_nr90_106", check_c2["bacterial_triad_pos_nr90_106"]), ("euk_vir_all_47", check_c2["euk_vir_controls"]["all_47"]), ("euk_vir_tp_42", check_c2["euk_vir_controls"]["triad_pos_only"])]:
        print(f"  {lbl:20s}: n={obj['n']:3d}, med={obj['median']}, mean={obj['mean']}, >=+2: {obj['n_ge_plus2']}/{obj['n']} ({100*obj['frac_ge_plus2']:.1f}%)")
    print("  By carrier (165):")
    for c, obj in check_c2["bacterial_triad_pos_by_carrier"].items():
        print(f"    {c:22s}: n={obj['n']:2d}, med={obj['median']}, >=+2: {obj['n_ge_plus2']}/{obj['n']} ({100*obj['frac_ge_plus2']:.1f}%), R174_KR={obj['n_R174_KR']}")
    print("  By wing (165):")
    for w, obj in check_c2["bacterial_triad_pos_by_wing_subtype"].items():
        print(f"    {w:16s}: n={obj['n']:3d}, med={obj['median']}, >=+2: {obj['n_ge_plus2']}/{obj['n']} ({100*obj['frac_ge_plus2']:.1f}%)")

    print("\n=== CHECK A SUMMARY ===")
    for k in [
        "within_Za_pos_n6_nat", "within_bact_triad_n25", "within_bdna_whth_n5", "within_iclr_n2",
        "bact_triad_vs_Za_n6_nat", "bact_cisPP_vs_Za_n6_nat", "bact_XPB_vs_Za_n6_nat", "bact_arom_vs_Za_n6_nat",
        "bact_triad_vs_nonza_whth_n11", "Za_n6_nat_vs_nonza_whth_n11", "LactoNEG_vs_Za_n6_nat",
    ]:
        s = check_a["pairwise_block_stats_tm_mean"][k]
        print(f"  {k:30s}: mean={s['mean']:.3f}, med={s['median']:.3f} [{s['min']:.3f}..{s['max']:.3f}] (n={s['n']})")
    print("  Smallest UPGMA clade containing all Za_n6_nat (TM_mean):", check_a["upgma_tm_mean"]["smallest_clade_containing_all_Za_n6_nat"]["subgroup_counts"],
          f"(n={check_a['upgma_tm_mean']['smallest_clade_containing_all_Za_n6_nat']['n_members']}, avg_tm={check_a['upgma_tm_mean']['smallest_clade_containing_all_Za_n6_nat']['implied_avg_tm']})")
    print("  Smallest UPGMA clade containing all Za_n6_nat (TM_min):", check_a["upgma_tm_min"]["smallest_clade_containing_all_Za_n6_nat"]["subgroup_counts"],
          f"(n={check_a['upgma_tm_min']['smallest_clade_containing_all_Za_n6_nat']['n_members']}, avg_tm_min={check_a['upgma_tm_min']['smallest_clade_containing_all_Za_n6_nat']['implied_avg_tm_min']})")


if __name__ == "__main__":
    main()
