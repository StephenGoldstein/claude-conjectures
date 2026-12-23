#!/usr/bin/env python3
"""Pillar 1: 3D Z-DNA Interface, Steric/Electrostatic Audit, ZorC Cryo-EM Mapping
& Dark-Nuclease Foldseek Resolution for Anthropic Conjecture #278.

Reproducibly audits 40 experimental RCSB and AlphaFold DB structures:
  - 8 Z-alpha positive controls (1QBJ, 2GXB, 7C0J, 3EYI, 1J75, 1SFU, 4KMF, seal ZBP1 A0A2Y9G3B4)
  - 7 negative / B-DNA wHTH controls (Lactobacillus A0A0R2BT23, fish ADAR1 dsRBD A0A2U9NUF7,
    1HST H5, 9T6T ArsR, 3Q5F MarR, 1H9T GntR, 1VTN FoxA3)
  - 25 bacterial/metagenomic triad+ Z-alpha-like carriers spanning all 7 carrier families:
    ZorC, 240-270 aa Bacillota PD-(D/E)XK "small nuclease-like", UvrD/RecD/DNA2 helicases,
    XPB/DEAD-DEAH SF2 helicases, CapK/GHKL kinases, YbjN-Za, ArsR, and uncharacterized.

Run with:
  C278_CACHE=/tmp/c278_cache/struct python3 scripts/audit_3d_interface.py
"""
import gzip
import json
import math
import os
import re
import shutil
import sys
import urllib.request
import numpy as np
from scipy.stats import mannwhitneyu
from Bio.PDB import MMCIFParser, PDBIO, Select
from Bio.Data.PDBData import protein_letters_3to1

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from _paths import CONJ_DIR, DATA_DIR, STRUCT_DIR, RESULTS_DIR, get_cache_dir

CACHE = get_cache_dir()
PDB_DIR = os.path.join(CACHE, "pdb")
AFDB_DIR = os.path.join(CACHE, "afdb")
FS_DIR = os.path.join(CACHE, "foldseek")

os.makedirs(PDB_DIR, exist_ok=True)
os.makedirs(AFDB_DIR, exist_ok=True)
os.makedirs(STRUCT_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)

PARSER = MMCIFParser(QUIET=True)
CANON9 = [169, 170, 173, 174, 177, 191, 192, 193, 195]
CANON9_AA = {169: "K", 170: "K", 173: "N", 174: "R", 177: "Y", 191: "T", 192: "P", 193: "P", 195: "W"}
CHG = {"K": 1, "R": 1, "D": -1, "E": -1}
BB_ATOMS = {"N", "CA", "C", "O", "CB"}

# Verified Z-alpha PDB IDs in PDB100 (animal ADAR1/ZBP1/PKZ, viral E3L/ORF112/I73R, chimeric H5/E3L-Za)
ZA_PDB_IDS = {
    "1j75", "1qbj", "1qgp", "1sfu", "2acj", "2gxb", "2heo", "2l4m", "2lnb",
    "3eyi", "3f21", "3f22", "3f23", "3irq", "4hob", "4ka4", "4kmf", "4lb5",
    "4wcg", "5j6x", "5zu1", "5zup", "7c0i", "7c0j", "7viv", "7vwv",
}

# Verified bacterial/archaeal/eukaryotic non-Za wHTH PDB IDs in Foldseek top hits
BACT_WHTH_KEYWORDS = [
    "marr", "mexr", "mepr", "ohrr", "hpar", "pcav", "rv2887", "slya", "tcar", "emrr",
    "arsr", "smtb", "czra", "cadc", "zitr", "antr", "nolr", "sqrr", "sufr",
    "gntr", "fadr", "padr", "vanr", "hmgr", "iclr", "blcr", "cggr", "bira",
    "fur", "zur", "nur", "mntr", "feoc", "mecr2", "hsrosr", "rosr", "trmbl2",
    "csa3", "ruvb", "rok", "transcriptional regulator", "repressor", "activator",
    "winged-helix", "winged helix", "hth", "dna-binding", "histone", "forkhead",
    "rv1846c", "tm0710", "st1889", "f93", "mota",
]


def ensure_download(url, path):
    if os.path.exists(path) and os.path.getsize(path) > 500:
        return path
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        data = r.read()
    with open(path, "wb") as f:
        f.write(data)
    return path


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
            "N": r["N"].get_coord().astype(np.float64) if "N" in r else None,
            "C": r["C"].get_coord().astype(np.float64) if "C" in r else None,
            "bfac": float(r["CA"].get_bfactor()),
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
    U, S, Vt = np.linalg.svd(Pc.T @ Qc)
    D = np.diag([1.0, 1.0, float(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    t = Qm - Pm @ R.T
    return R, t


def dihedral_deg(p0, p1, p2, p3):
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def tm_score(d_arr, L_norm):
    d0 = max(0.5, 1.24 * ((L_norm - 15.0) ** (1.0 / 3.0)) - 1.8) if L_norm > 15 else 0.5
    return float(np.sum(1.0 / (1.0 + (d_arr / d0) ** 2)) / L_norm)


def align_3d(resP, resQ, gap=-0.35, seed_stride_q=4, n_seeds=6):
    """Exact multi-seed Kabsch + iterative 3D Needleman-Wunsch DP (TM-align style)."""
    caP = np.array([r["ca"] for r in resP])
    caQ = np.array([r["ca"] for r in resQ])
    nP, nQ = len(resP), len(resQ)
    L = min(16, nP, nQ)
    seeds = []
    for j in range(0, max(1, nQ - L + 1), seed_stride_q):
        best = (999.0, None, None)
        for i in range(0, max(1, nP - L + 1)):
            R0, t0 = kabsch(caP[i:i+L], caQ[j:j+L])
            rm = float(np.sqrt(np.mean(np.sum((caP[i:i+L] @ R0.T + t0 - caQ[j:j+L]) ** 2, axis=1))))
            if rm < best[0]:
                best = (rm, R0, t0)
        if best[1] is not None:
            seeds.append(best)
    seeds.sort(key=lambda x: x[0])

    d0_dp = max(1.5, 1.24 * ((min(nP, nQ) - 15.0) ** (1.0 / 3.0)) - 1.8) if min(nP, nQ) > 15 else 1.5
    best_res = None
    for _, R, t in seeds[:n_seeds]:
        pairs = []
        for _ in range(8):
            P_tr = caP @ R.T + t
            D = np.linalg.norm(P_tr[:, None, :] - caQ[None, :, :], axis=2)
            S = 1.0 / (1.0 + (D / d0_dp) ** 2)
            F = np.zeros((nP + 1, nQ + 1), dtype=np.float64)
            bt = np.zeros((nP + 1, nQ + 1), dtype=np.int8)
            for i in range(1, nP + 1):
                for j in range(1, nQ + 1):
                    s1 = F[i - 1, j - 1] + S[i - 1, j - 1]
                    s2 = F[i - 1, j] + gap
                    s3 = F[i, j - 1] + gap
                    if s1 >= s2 and s1 >= s3:
                        F[i, j] = s1
                        bt[i, j] = 1
                    elif s2 >= s3:
                        F[i, j] = s2
                        bt[i, j] = 2
                    else:
                        F[i, j] = s3
                        bt[i, j] = 3
            i, j = nP, nQ
            pairs = []
            while i > 0 and j > 0:
                if bt[i, j] == 1:
                    pairs.append((i - 1, j - 1))
                    i -= 1
                    j -= 1
                elif bt[i, j] == 2:
                    i -= 1
                else:
                    j -= 1
            pairs.reverse()
            close = [(p, q) for p, q in pairs if D[p, q] < 4.5]
            if len(close) < 12:
                close = sorted(pairs, key=lambda pq: D[pq[0], pq[1]])[:min(20, len(pairs))]
            R, t = kabsch(caP[[p for p, q in close]], caQ[[q for p, q in close]])
        P_tr = caP @ R.T + t
        close = [(p, q) for p, q in pairs if np.linalg.norm(P_tr[p] - caQ[q]) < 5.0]
        if len(close) < 10:
            continue
        d_cl = np.array([np.linalg.norm(P_tr[p] - caQ[q]) for p, q in close])
        tm_q = tm_score(d_cl, nQ)
        tm_p = tm_score(d_cl, nP)
        rmsd = float(np.sqrt(np.mean(d_cl ** 2)))
        if best_res is None or tm_q > best_res["tm_Q"]:
            best_res = {
                "R": R, "t": t, "pairs": close, "all_pairs": pairs,
                "tm_Q": tm_q, "tm_P": tm_p, "rmsd": rmsd, "n_aln": len(close)
            }
    return best_res


def clash_audit(res_list, R, t, dna_atoms, dna_xyz, dna_po4_xyz=None):
    bb22 = bb25 = all22 = all25 = 0
    min_d = 999.0
    clashing_pairs = []
    iface_res = {}
    acidic_near_po4 = []
    for r in res_list:
        coords = np.array([c for _, c in r["atoms"]]) @ R.T + t
        anames = [an for an, _ in r["atoms"]]
        dmat = np.linalg.norm(coords[:, None, :] - dna_xyz[None, :, :], axis=2)
        min_per_atom = dmat.min(axis=1)
        argmin_per_atom = dmat.argmin(axis=1)
        r_min = float(min_per_atom.min())
        if r_min < min_d:
            min_d = r_min
        if r_min < 6.0:
            iface_res[r["resnum"]] = r["aa"]
            if dna_po4_xyz is not None and r["aa"] in ("D", "E"):
                d_po4 = float(np.linalg.norm(coords[:, None, :] - dna_po4_xyz[None, :, :], axis=2).min())
                if d_po4 < 6.0:
                    acidic_near_po4.append(f"{r['aa']}{r['resnum']}({d_po4:.2f}A)")
        for an, d, dj in zip(anames, min_per_atom, argmin_per_atom):
            if d < 2.2:
                all22 += 1
                if an in BB_ATOMS:
                    bb22 += 1
                da = dna_atoms[int(dj)]
                if len(clashing_pairs) < 12:
                    clashing_pairs.append(
                        f"{r['aa']}{r['resnum']}.{an}-{da[0]}:{da[2]}{da[1]}.{da[3]}({d:.2f}A)"
                    )
            if d < 2.5:
                all25 += 1
                if an in BB_ATOMS:
                    bb25 += 1
    net_q6 = sum(CHG.get(aa, 0) for aa in iface_res.values())
    n_pos6 = sum(1 for aa in iface_res.values() if aa in ("K", "R"))
    n_neg6 = sum(1 for aa in iface_res.values() if aa in ("D", "E"))
    return {
        "bb_lt22": bb22, "bb_lt25": bb25,
        "all_lt22": all22, "all_lt25": all25,
        "min_dist_A": round(min_d, 2),
        "iface_6A_nres": len(iface_res),
        "iface_6A_net_charge": net_q6,
        "iface_6A_pos": n_pos6,
        "iface_6A_neg": n_neg6,
        "acidic_near_po4_6A": acidic_near_po4,
        "clashing_atoms_lt22": clashing_pairs,
    }


def compute_wing_geometry(resP, R, t, qbj_by_r, zdna_xyz, q2p=None):
    cas = np.array([r["ca"] for r in resP]) @ R.T + t
    q_a3 = np.array([qbj_by_r[k]["ca"] for k in range(169, 181)])
    a3_idx = [int(np.argmin(np.linalg.norm(cas - q, axis=1))) for q in q_a3]
    a3_pts = cas[a3_idx]
    _, _, vt = np.linalg.svd(a3_pts - a3_pts.mean(axis=0))
    a3_vec = vt[0]
    if np.dot(a3_vec, a3_pts[-1] - a3_pts[0]) < 0:
        a3_vec = -a3_vec

    # Strictly bound the beta2-beta3 wing hairpin between end of alpha3 and W195 (never the C-terminal tail!)
    y177_i = q2p[177] if (q2p and 177 in q2p) else a3_idx[8]
    w195_i = q2p[195] if (q2p and 195 in q2p) else min(len(resP) - 1, y177_i + 18)
    w_start = min(len(resP) - 2, max(y177_i + 4, max(a3_idx) + 1))
    w_end = min(len(resP), max(w_start + 3, w195_i + 1))
    if w_end - w_start < 3:
        return None
    wing_cas = cas[w_start:w_end]
    q_base = 0.5 * (qbj_by_r[186]["ca"] + qbj_by_r[196]["ca"])
    # Pick beta-wing turn apex as residue within hairpin furthest from q_base AND closest to 1QBJ wing direction!
    q_wing_dir = qbj_by_r[192]["ca"] - q_base
    q_wing_dir = q_wing_dir / np.linalg.norm(q_wing_dir)
    proj = (wing_cas - q_base) @ q_wing_dir
    tip_local = int(np.argmax(proj))
    tip_xyz = wing_cas[tip_local]
    tip_res = resP[w_start + tip_local]
    tip_vec = tip_xyz - q_base
    tip_len = float(np.linalg.norm(tip_vec))
    tip_vec = tip_vec / max(tip_len, 1e-6)
    ang_deg = float(np.degrees(np.arccos(np.clip(np.dot(a3_vec, tip_vec), -1.0, 1.0))))
    tip_disp_p192 = float(np.linalg.norm(tip_xyz - qbj_by_r[192]["ca"]))

    wing_atoms = np.array([c for r in resP[w_start:w_end] for _, c in r["atoms"]]) @ R.T + t
    min_wing_z = float(np.linalg.norm(wing_atoms[:, None, :] - zdna_xyz[None, :, :], axis=2).min())
    t0 = max(w_start, w_start + tip_local - 1)
    t1 = min(w_end, w_start + tip_local + 2)
    tip_atoms = np.array([c for r in resP[t0:t1] for _, c in r["atoms"]]) @ R.T + t
    min_tip_z = float(np.linalg.norm(tip_atoms[:, None, :] - zdna_xyz[None, :, :], axis=2).min())
    return {
        "wing_tip_res": f"{tip_res['aa']}{tip_res['resnum']}",
        "wing_length_A": round(tip_len, 2),
        "alpha3_wing_angle_deg": round(ang_deg, 1),
        "tip_disp_from_1QBJ_P192_A": round(tip_disp_p192, 2),
        "min_wing_to_ZDNA_A": round(min_wing_z, 2),
        "min_wing_tip_to_ZDNA_A": round(min_tip_z, 2),
    }


def classify_pdb_target(target_str):
    pid = target_str[:4].lower()
    if pid in ZA_PDB_IDS:
        return "Z-alpha"
    low = target_str.lower()
    if any(k in low for k in ["marr", "mexr", "mepr", "ohrr", "hpar", "pcav", "rv2887", "slya", "tcar", "emrr"]):
        return "MarR_wHTH"
    if any(k in low for k in ["arsr", "smtb", "czra", "cadc", "zitr", "antr", "nolr", "sqrr", "sufr"]):
        return "ArsR_wHTH"
    if any(k in low for k in ["bira", "biotin"]):
        return "BirA_wHTH"
    if any(k in low for k in ["fur", "zur", "nur", "mntr"]):
        return "Fur_wHTH"
    if any(k in low for k in ["iclr", "blcr", "cggr", "gntr", "fadr", "padr", "vanr", "hmgr", "hsrosr", "rosr", "trmbl2", "csa3", "mecr2"]):
        return "Other_Bact_Arch_wHTH"
    if any(k in low for k in BACT_WHTH_KEYWORDS):
        return "Other_wHTH"
    return "Other"


def summarize_foldseek():
    za_queries = [
        ("A0A0K6ILA5_Za", "Marinomonas_ZorC (cited)"),
        ("A0A6J6L6F9_Za", "Metagenome_YbjN-Za (cited)"),
        ("A0A1V6HV79_Za", "Acidobacteria_RecD (cited)"),
        ("A0A1I0Y641_Za", "Cellulomonas_Unchar (cited)"),
        ("A0A009PSZ3_Za", "Acinetobacter_unchar_280aa (cited)"),
        ("A6VE71_Za",     "PA7_ZorC WP_023096322.1 (cited)"),
        ("A0A7M2YU36_Za", "Gaiella_DEAD-Hel WP_114797382.1 (cited)"),
        ("A0A7W4FGZ6_Za", "Psychromonas_ArsR (cited)"),
        ("A0A3E5GQV8_Za", "Dorea_250aa_PD-DEXK_Nuc"),
        ("A0A5V6M4A7_Za", "Enterobacterales_CapK (Chambers2026)"),
        ("A0A0R2BT23_Za", "Lactobacillus_FtsK_NEG (Romero2024)"),
    ]
    out_za = {}
    for key, label in za_queries:
        p = os.path.join(FS_DIR, f"{key}.json")
        if not os.path.exists(p):
            continue
        data = json.load(open(p))
        rec = {"label": label}
        for rg in data.get("results", []):
            db = rg.get("db")
            hits = rg["alignments"][0]
            if db == "pdb100":
                top20_classes = {}
                first_za = None
                first_nonza = None
                top5 = []
                for rank, h in enumerate(hits, 1):
                    cls = classify_pdb_target(h["target"])
                    if rank <= 20:
                        top20_classes[cls] = top20_classes.get(cls, 0) + 1
                    if cls == "Z-alpha" and first_za is None:
                        first_za = {
                            "rank": rank, "pdb": h["target"][:4].upper(),
                            "prob": round(float(h.get("prob", 0)), 4),
                            "eval": float(h.get("eval", 99)),
                            "seqId": float(h.get("seqId", 0)),
                            "target": h["target"][:95],
                        }
                    if cls != "Z-alpha" and first_nonza is None:
                        first_nonza = {
                            "rank": rank, "class": cls, "pdb": h["target"][:4].upper(),
                            "prob": round(float(h.get("prob", 0)), 4),
                            "eval": float(h.get("eval", 99)),
                            "seqId": float(h.get("seqId", 0)),
                            "target": h["target"][:95],
                        }
                    if rank <= 5:
                        top5.append({
                            "rank": rank, "class": cls, "pdb": h["target"][:4].upper(),
                            "prob": round(float(h.get("prob", 0)), 4),
                            "eval": float(h.get("eval", 99)),
                            "seqId": float(h.get("seqId", 0)),
                            "target": h["target"][:90],
                        })
                rec["pdb100"] = {
                    "n_hits": len(hits),
                    "za_beats_nonza": (first_za is not None and (first_nonza is None or first_za["rank"] < first_nonza["rank"])),
                    "first_za": first_za,
                    "first_nonza": first_nonza,
                    "top20_za_count": top20_classes.get("Z-alpha", 0),
                    "top20_class_breakdown": top20_classes,
                    "top5": top5,
                }
            elif db == "afdb50":
                rec["afdb50_top5"] = [
                    {
                        "rank": i + 1, "prob": round(float(h.get("prob", 0)), 4),
                        "eval": float(h.get("eval", 99)), "seqId": float(h.get("seqId", 0)),
                        "dbLen": int(h.get("dbLen", 0)), "taxName": h.get("taxName", ""),
                        "target": h["target"][:85],
                    }
                    for i, h in enumerate(hits[:5])
                ]
        out_za[key] = rec

    # Partner & dark-nuclease domains
    partner_keys = [
        "A0A3E5GQV8_Cterm", "A0A4R4FBT3_Cterm",
        "A0A2J7KPZ2_Cterm", "A0A009PSZ3_Cterm", "A0A6J6L6F9_Nterm"
    ]
    out_partner = {}
    for key in partner_keys:
        p = os.path.join(FS_DIR, f"{key}.json")
        if not os.path.exists(p):
            continue
        data = json.load(open(p))
        rec = {}
        for rg in data.get("results", []):
            db = rg.get("db")
            hits = rg["alignments"][0]
            rec[db] = {
                "n_hits": len(hits),
                "top10": [
                    {
                        "rank": i + 1, "prob": round(float(h.get("prob", 0)), 4),
                        "eval": float(h.get("eval", 99)), "seqId": float(h.get("seqId", 0)),
                        "qStart": h.get("qStartPos"), "qEnd": h.get("qEndPos"),
                        "dbLen": h.get("dbLen"), "taxName": h.get("taxName", ""),
                        "target": h["target"][:95],
                    }
                    for i, h in enumerate(hits[:10])
                ],
            }
        out_partner[key] = rec
    return {"za_domains": out_za, "partner_and_dark_nuclease_domains": out_partner}


def audit_zorc_cryoem():
    """Task 4c: Superpose E. coli, M. fungiae, and PA7 ZorC AFDB models onto 8R68 cryo-EM."""
    res_8r68 = load_chain(os.path.join(PDB_DIR, "8R68.cif.gz"), "A")
    r8_by_num = {r["resnum"]: r for r in res_8r68}
    ca_8r68 = np.array([r["ca"] for r in res_8r68])
    e400_ca = r8_by_num[400]["ca"]
    h443_ca = r8_by_num[443]["ca"]
    eh_mid = 0.5 * (e400_ca + h443_ca)
    cterm478_ca = r8_by_num[478]["ca"]

    results = {
        "reference_pdb": "8R68",
        "reference_desc": "E. coli Type I Zorya ZorC WT cryo-EM (3.6 A, Hu et al.)",
        "resolved_range": [res_8r68[0]["resnum"], res_8r68[-1]["resnum"]],
        "n_resolved_residues": len(res_8r68),
        "eh_signature_residues": {"E400": r8_by_num[400]["aa"], "H443": r8_by_num[443]["aa"]},
        "homologs": {},
    }
    specs = [
        ("A0A2J7KPZ2", "E_coli_ZorC_WT_AFDB", (1, 485), (475, 560), (475, 500), False),
        ("A0A0K6ILA5", "M_fungiae_ZorC",      (1, 500), (502, 571), (485, 505), True),
        ("A6VE71",     "P_paraeruginosa_PA7_ZorC", (1, 500), (588, 662), (501, 587), True),
    ]
    for uid, name, core_rng, cdom_rng, link_rng, has_za in specs:
        full_r = load_chain(os.path.join(AFDB_DIR, f"{uid}.cif"))
        core_r = [r for r in full_r if core_rng[0] <= r["resnum"] <= core_rng[1]]
        cdom_r = [r for r in full_r if cdom_rng[0] <= r["resnum"] <= cdom_rng[1]]
        link_r = [r for r in full_r if link_rng[0] <= r["resnum"] <= link_rng[1]]

        # Sequence-guided + iterative 3D DP core alignment (fast & accurate for ~400-aa cores)
        from Bio.Align import PairwiseAligner
        aligner = PairwiseAligner()
        aligner.mode = "global"
        aligner.match_score = 2
        aligner.mismatch_score = -1
        aligner.open_gap_score = -5
        aligner.extend_gap_score = -0.5
        aln0 = aligner.align("".join(r["aa"] for r in core_r), "".join(r["aa"] for r in res_8r68))[0]
        pairs = []
        for (p0, p1), (q0, q1) in zip(aln0.aligned[0], aln0.aligned[1]):
            for k in range(p1 - p0):
                pairs.append((p0 + k, q0 + k))
        caP = np.array([r["ca"] for r in core_r])
        caQ = ca_8r68
        R, t = kabsch(caP[[p for p, q in pairs]], caQ[[q for p, q in pairs]])
        nP, nQ = len(core_r), len(res_8r68)
        for _ in range(6):
            P_tr = caP @ R.T + t
            D = np.linalg.norm(P_tr[:, None, :] - caQ[None, :, :], axis=2)
            S = 1.0 / (1.0 + (D / 4.0) ** 2)
            F = np.zeros((nP + 1, nQ + 1))
            bt = np.zeros((nP + 1, nQ + 1), dtype=np.int8)
            for i in range(1, nP + 1):
                for j in range(1, nQ + 1):
                    s1, s2, s3 = F[i - 1, j - 1] + S[i - 1, j - 1], F[i - 1, j] - 0.6, F[i, j - 1] - 0.6
                    if s1 >= s2 and s1 >= s3:
                        F[i, j] = s1; bt[i, j] = 1
                    elif s2 >= s3:
                        F[i, j] = s2; bt[i, j] = 2
                    else:
                        F[i, j] = s3; bt[i, j] = 3
            i, j = nP, nQ
            pairs = []
            while i > 0 and j > 0:
                if bt[i, j] == 1:
                    pairs.append((i - 1, j - 1)); i -= 1; j -= 1
                elif bt[i, j] == 2:
                    i -= 1
                else:
                    j -= 1
            pairs.reverse()
            close = [(p, q) for p, q in pairs if D[p, q] < 5.0]
            if len(close) < 20:
                close = sorted(pairs, key=lambda pq: D[pq[0], pq[1]])[:40]
            R, t = kabsch(caP[[p for p, q in close]], caQ[[q for p, q in close]])
        P_tr = caP @ R.T + t
        close = [(p, q) for p, q in pairs if np.linalg.norm(P_tr[p] - caQ[q]) < 5.0]
        d_cl = np.array([np.linalg.norm(P_tr[p] - caQ[q]) for p, q in close])
        q2p = {res_8r68[q]["resnum"]: core_r[p] for p, q in close}
        eh_mapped = {}
        for ref_pos in (400, 443):
            if ref_pos in q2p:
                rr = q2p[ref_pos]
                d_eh = float(np.linalg.norm(rr["ca"] @ R.T + t - r8_by_num[ref_pos]["ca"]))
                eh_mapped[f"8R68_{ref_pos}"] = f"{rr['aa']}{rr['resnum']} ({d_eh:.2f}A)"
            else:
                eh_mapped[f"8R68_{ref_pos}"] = "unaligned"

        cdom_ca_tr = np.array([r["ca"] for r in cdom_r]) @ R.T + t
        cdom_com = cdom_ca_tr.mean(axis=0)
        min_dist_to_8r68 = float(np.linalg.norm(cdom_ca_tr[:, None, :] - ca_8r68[None, :, :], axis=2).min())
        results["homologs"][name] = {
            "uniprot": uid,
            "full_length_aa": len(full_r),
            "has_cterm_za_domain": has_za,
            "core_n_aln": len(close),
            "core_ca_rmsd_A": round(float(np.sqrt(np.mean(d_cl ** 2))), 2),
            "core_tm_vs_8R68": round(tm_score(d_cl, len(res_8r68)), 3),
            "core_seq_id_pct": round(100.0 * sum(1 for p, q in close if core_r[p]["aa"] == res_8r68[q]["aa"]) / max(1, len(close)), 1),
            "eh_signature_mapped": eh_mapped,
            "cterm_domain_range": list(cdom_rng),
            "cterm_domain_mean_pLDDT": round(float(np.mean([r["bfac"] for r in cdom_r])), 1),
            "linker_range": list(link_rng),
            "linker_length_aa": len(link_r),
            "linker_mean_pLDDT": round(float(np.mean([r["bfac"] for r in link_r])), 1) if link_r else None,
            "cterm_min_CA_dist_to_8R68_core_A": round(min_dist_to_8r68, 1),
            "cterm_centroid_to_8R68_Cterm478_A": round(float(np.linalg.norm(cdom_com - cterm478_ca)), 1),
            "cterm_centroid_to_EH_site_A": round(float(np.linalg.norm(cdom_com - eh_mid)), 1),
        }
    return results


def audit_dark_nuclease_active_site():
    """Task 4b: Exact 3D catalytic superposition of Bacillota 250-aa C-term onto Can2 (8Q41 & 8Q3Y)."""
    q_full = load_chain(os.path.join(AFDB_DIR, "A0A3E5GQV8.cif"))
    q_cterm = [r for r in q_full if 66 <= r["resnum"] <= 250]
    q_by_r = {r["resnum"]: r for r in q_full}

    t_8q41 = load_chain(os.path.join(PDB_DIR, "8Q41.cif.gz"), "A", (230, 437))
    t_8q3y = load_chain(os.path.join(PDB_DIR, "8Q3Y.cif.gz"), "B", (230, 437))

    aln_41 = align_3d(q_cterm, t_8q41, gap=-0.45, seed_stride_q=6, n_seeds=5)
    aln_3y = align_3d(q_cterm, t_8q3y, gap=-0.45, seed_stride_q=6, n_seeds=5)

    # Active-site local 16-CA Kabsch fit onto 8Q41:A to measure Mn2+ & ssDNA coordination geometry
    t_by_r = {r["resnum"]: r for r in t_8q41}
    anchor_pairs = [
        (154, 339), (155, 340), (156, 341), (157, 342), (158, 343),
        (170, 355), (171, 356), (172, 357), (173, 358), (174, 359), (175, 360),
        (180, 367), (182, 369), (185, 372), (188, 375), (241, 433),
    ]
    P = np.array([q_by_r[qp]["ca"] for qp, _ in anchor_pairs])
    Q = np.array([t_by_r[tp]["ca"] for _, tp in anchor_pairs])
    R_loc, t_loc = kabsch(P, Q)
    loc_rmsd = float(np.sqrt(np.mean(np.sum((P @ R_loc.T + t_loc - Q) ** 2, axis=1))))

    with gzip.open(os.path.join(PDB_DIR, "8Q41.cif.gz"), "rt") as fh:
        s8 = PARSER.get_structure("8Q41", fh)[0]
    as_center = t_by_r[343]["ca"]
    mn_xyz = None
    ssdna_xyz = []
    for ch in s8:
        for r in ch:
            rn = r.get_resname().strip()
            if rn == "MN" and ch.id == "A" and r.id[1] == 501:
                mn_xyz = list(r.get_atoms())[0].get_coord().astype(np.float64)
            elif rn in ("DA", "DC", "DG", "DT"):
                for a in r:
                    if a.element != "H":
                        c = a.get_coord().astype(np.float64)
                        if np.linalg.norm(c - as_center) < 15.0:
                            ssdna_xyz.append(c)
    ssdna_xyz = np.array(ssdna_xyz)

    catalytic_audit = {}
    for qpos, role in [
        (156, "Can2_E341_equiv_beta2_Y156"),
        (158, "PD-(D/E)XK_canonical_Asp158_beta2 (Can2_D343)"),
        (171, "PD-(D/E)XK_canonical_Glu171_beta3 (Can2_S356)"),
        (173, "PD-(D/E)XK_canonical_Lys173_beta3 (Can2_T358)"),
        (182, "Flanking_helix_Glu182 (Can2_K369)"),
        (185, "Flanking_helix_Gln185 (Can2_E372)"),
    ]:
        r = q_by_r[qpos]
        coords = np.array([c for _, c in r["atoms"]]) @ R_loc.T + t_loc
        d_mn = float(np.linalg.norm(coords - mn_xyz, axis=1).min()) if mn_xyz is not None else None
        d_dna = float(np.linalg.norm(coords[:, None, :] - ssdna_xyz[None, :, :], axis=2).min())
        catalytic_audit[f"{r['aa']}{qpos}"] = {
            "role": role,
            "min_dist_to_8Q41_MN501_A": round(d_mn, 2) if d_mn is not None else None,
            "min_dist_to_8Q41_ssDNA_A": round(d_dna, 2),
        }

    # Inter-domain contacts between N-term Za (1-63) and C-term PD-(D/E)XK (68-250)
    n_atoms = np.array([c for r in q_full if r["resnum"] <= 63 for _, c in r["atoms"]])
    c_atoms = np.array([c for r in q_full if r["resnum"] >= 68 for _, c in r["atoms"]])
    id_dmat = np.linalg.norm(n_atoms[:, None, :] - c_atoms[None, :, :], axis=2)

    return {
        "representative_uniprot": "A0A3E5GQV8",
        "organism": "Dorea formicigenerans (Bacillota, Lachnospiraceae)",
        "full_length_aa": len(q_full),
        "n_term_za_range": [1, 65],
        "c_term_nuclease_range": [66, 250],
        "resolved_fold": "PD-(D/E)XK Type II restriction endonuclease superfamily (CRISPR Can2 / McrBC / DUF2075 / NERD clade)",
        "foldseek_top_pdb100": {"pdb": "8Q41", "name": "Can2 (E341A) + cA4 + ssDNA", "prob": 1.000, "eval": 4.43e-5},
        "superposition_8Q41_Can2_ssDNA": {
            "n_aln": aln_41["n_aln"], "ca_rmsd_A": round(aln_41["rmsd"], 2), "tm_norm_185": round(aln_41["tm_P"], 3)
        },
        "superposition_8Q3Y_Can2_apo": {
            "n_aln": aln_3y["n_aln"], "ca_rmsd_A": round(aln_3y["rmsd"], 2), "tm_norm_185": round(aln_3y["tm_P"], 3)
        },
        "active_site_16CA_core_rmsd_A": round(loc_rmsd, 2),
        "catalytic_triad_motif": "Y156-A157-D158 ... E171-F172-K173 (100% conserved D158/E171/K173 across 8/8 Bacillota & Bacteroidota homologs)",
        "catalytic_distances_in_8Q41_frame": catalytic_audit,
        "interdomain_packing_1_63_vs_68_250": {
            "min_heavy_atom_dist_A": round(float(id_dmat.min()), 2),
            "atom_pairs_lt4_5A": int((id_dmat < 4.5).sum()),
            "dist_Za_Y39_to_Nuc_D158_A": round(float(np.linalg.norm(q_by_r[39]["ca"] - q_by_r[158]["ca"])), 1),
        },
    }


def main():
    # Reference 1QBJ Chain A + Z-DNA duplex (D + E)
    res_1qbj = load_chain(os.path.join(PDB_DIR, "1QBJ.cif.gz"), "A")
    qbj_by_r = {r["resnum"]: r for r in res_1qbj}
    zdna_atoms = load_dna_atoms(os.path.join(PDB_DIR, "1QBJ.cif.gz"), ["D", "E"])
    zdna_xyz = np.array([x[4] for x in zdna_atoms])
    zdna_po4_xyz = np.array([x[4] for x in zdna_atoms if x[3] in ("P", "OP1", "OP2", "O1P", "O2P")])

    # Canonical B-DNA wHTH references
    bdna_refs = {}
    for bkey, pid, pch, dchs, rng in [
        ("ArsR_9T6T", "9T6T", "A", ["C", "D"], (35, 105)),
        ("MarR_3Q5F", "3Q5F", "A", ["C", "D"], (42, 112)),
        ("GntR_1H9T", "1H9T", "A", ["X", "Y"], (5, 76)),
        ("FoxA3_1VTN", "1VTN", "C", ["A", "B"], (117, 195)),
    ]:
        rb = load_chain(os.path.join(PDB_DIR, f"{pid}.cif.gz"), pch, rng)
        db = load_dna_atoms(os.path.join(PDB_DIR, f"{pid}.cif.gz"), dchs)
        bdna_refs[bkey] = (rb, db, np.array([x[4] for x in db]))

    # Complete 40-structure cohort specification
    # (id, group, carrier_class, source_type, file_id, chain, dom_range, cited_in_278, organism)
    cohort = [
        # --- 8 Z-alpha Positive Controls ---
        ("1QBJ_ADAR1_Za",   "pos_control", "Euk_ADAR1",  "pdb", "1QBJ", "A", None,      True,  "Homo sapiens"),
        ("2GXB_ADAR1_ZRNA", "pos_control", "Euk_ADAR1",  "pdb", "2GXB", "A", None,      False, "Homo sapiens"),
        ("7C0J_H5_Za",      "pos_control", "Eng_H5_Za",  "pdb", "7C0J", "A", None,      True,  "Gallus gallus (engineered)"),
        ("3EYI_ZBP1_Za2",   "pos_control", "Euk_ZBP1",   "pdb", "3EYI", "A", None,      False, "Homo sapiens"),
        ("1J75_ZBP1_Za1",   "pos_control", "Euk_ZBP1",   "pdb", "1J75", "A", None,      False, "Mus musculus"),
        ("1SFU_E3L_Za",     "pos_control", "Viral_E3L",  "pdb", "1SFU", "A", None,      False, "Yaba-like disease virus"),
        ("4KMF_PKZ_Za",     "pos_control", "Euk_PKZ",    "pdb", "4KMF", "A", None,      False, "Carassius auratus"),
        ("A0A2Y9G3B4_ZBP1", "pos_control", "Euk_ZBP1",   "afdb","A0A2Y9G3B4", None, (7, 69), True, "Neomonachus schauinslandi"),
        # --- 7 Negative / Canonical B-DNA wHTH Controls ---
        ("A0A0R2BT23_LactoNEG", "neg_control", "Lacto_FtsK_NEG", "afdb", "A0A0R2BT23", None, (1, 70), True, "Lapidilactobacillus dextrinicus"),
        ("A0A2U9NUF7_dsRBD",    "neg_control", "Euk_dsRBD_NEG",  "afdb", "A0A2U9NUF7", None, (623, 688), True, "Epinephelus malabaricus"),
        ("1HST_HistoneH5",      "bdna_whth",   "LinkerHistone",  "pdb",  "1HST", "A", None, False, "Gallus gallus"),
        ("9T6T_ArsR_CadC",      "bdna_whth",   "ArsR_B_DNA",     "pdb",  "9T6T", "A", (35, 105), False, "Listeria monocytogenes"),
        ("3Q5F_MarR_SlyA",      "bdna_whth",   "MarR_B_DNA",     "pdb",  "3Q5F", "A", (42, 112), False, "Salmonella enterica"),
        ("1H9T_GntR_FadR",      "bdna_whth",   "GntR_B_DNA",     "pdb",  "1H9T", "A", (5, 76),   False, "Escherichia coli"),
        ("1VTN_FoxA3",          "bdna_whth",   "Fox_B_DNA",      "pdb",  "1VTN", "C", (117, 195),False, "Rattus norvegicus"),
        # --- 25 Bacterial / Metagenomic Triad+ Carriers ---
        # ZorC (5)
        ("A0A0K6ILA5_ZorC", "bact_triad", "ZorC", "afdb", "A0A0K6ILA5", None, (502, 571), True,  "Marinomonas fungiae"),
        ("A6VE71_PA7_ZorC", "bact_triad", "ZorC", "afdb", "A6VE71",     None, (588, 662), True,  "Pseudomonas paraeruginosa PA7"),
        ("A0A370UEI2_ZorC", "bact_triad", "ZorC", "afdb", "A0A370UEI2", None, None,       False, "Gammaproteobacteria ZorC"),
        ("A0A5J6QR66_ZorC", "bact_triad", "ZorC", "afdb", "A0A5J6QR66", None, (590, 662), False, "Pseudomonadota ZorC"),
        ("A4VJL8_ZorC",     "bact_triad", "ZorC", "afdb", "A4VJL8",     None, (345, 416), False, "Stutzerimonas stutzeri ZorC"),
        # Dominant 240-270 aa Bacillota PD-(D/E)XK "small nuclease-like" family (5)
        ("A0A3E5GQV8_BacNuc", "bact_triad", "SmallNuclease_PDDEXK", "afdb", "A0A3E5GQV8", None, (1, 65),   False, "Dorea formicigenerans (Bacillota)"),
        ("A0A4R4FBT3_BacNuc", "bact_triad", "SmallNuclease_PDDEXK", "afdb", "A0A4R4FBT3", None, (1, 65),   False, "Extibacter muris (Bacillota)"),
        ("A0A2Y9BEQ0_BacNuc", "bact_triad", "SmallNuclease_PDDEXK", "afdb", "A0A2Y9BEQ0", None, (1, 66),   False, "Faecalicatena orotica (Bacillota)"),
        ("C0C541_BacNuc",     "bact_triad", "SmallNuclease_PDDEXK", "afdb", "C0C541",     None, (28, 94),  False, "Clostridium hylemonae (Bacillota)"),
        ("A0A7C9JJD2_BactNuc","bact_triad", "SmallNuclease_PDDEXK", "afdb", "A0A7C9JJD2", None, (55, 120), False, "Muribaculaceae bacterium"),
        # UvrD / RecD / DNA2 Helicases & Helicase-Nucleases (4)
        ("A0A1V6HV79_RecD",   "bact_triad", "Helicase_RecD_DNA2", "afdb", "A0A1V6HV79", None, (1, 76),   True,  "Acidobacteria bacterium"),
        ("A0A009PSZ3_unchar", "bact_triad", "Other_Za_like", "afdb", "A0A009PSZ3", None, (1, 60),   True,  "Acinetobacter baumannii"),
        ("U7GXZ5_DNA2",       "bact_triad", "Helicase_RecD_DNA2", "afdb", "U7GXZ5",     None, (1, 60),   False, "Acinetobacter DNA2/NAM7"),
        ("A0A368XSM5_UvrD",   "bact_triad", "Helicase_UvrD",      "afdb", "A0A368XSM5", None, None,      False, "Bacterial 3'-5' UvrD helicase"),
        # XPB-like / SF2 DEAD-DEAH Helicases (4)
        ("A0A7M2YU36_Gaiella","bact_triad", "Helicase_SF2_XPB",   "afdb", "A0A7M2YU36", None, (1, 60),   True,  "Gaiella occulta (WP_114797382.1)"),
        ("A0A9W5UQD2_SF2Hel", "bact_triad", "Helicase_SF2_XPB",   "afdb", "A0A9W5UQD2", None, None,      False, "Micromonospora sediminimaris"),
        ("A0A7Y3P8X5_SF2Hel", "bact_triad", "Helicase_SF2_XPB",   "afdb", "A0A7Y3P8X5", None, None,      False, "Actinomycetota DEAD/DEAH helicase"),
        ("A0A930VMK7_SF2Hel", "bact_triad", "Helicase_SF2_XPB",   "afdb", "A0A930VMK7", None, None,      False, "Actinomycetota DEAD/DEAH helicase"),
        # CapK / GHKL Anti-Sigma Kinases (4)
        ("A0A5V6M4A7_CapK",   "bact_triad", "CapK_GHKL_Kinase",   "afdb", "A0A5V6M4A7", None, (1, 62),   False, "Enterobacterales CapK (Chambers2026)"),
        ("Q1LHZ8_CapK_GHKL",  "bact_triad", "CapK_GHKL_Kinase",   "afdb", "Q1LHZ8",     None, (1, 65),   False, "Cupriavidus metallidurans"),
        ("A0A6C2CF84_CapK",   "bact_triad", "CapK_GHKL_Kinase",   "afdb", "A0A6C2CF84", None, (1, 65),   False, "Zoogloea oleivorans"),
        ("A0A0W0IGJ1_CapK",   "bact_triad", "CapK_GHKL_Kinase",   "afdb", "A0A0W0IGJ1", None, (1, 65),   False, "Pseudomonas viridiflava"),
        # Other Cited Bacterial/Metagenomic Carriers (3)
        ("A0A6J6L6F9_YbjN",   "bact_triad", "YbjN_Metagenome",    "afdb", "A0A6J6L6F9", None, (150, 219),True,  "Freshwater metagenome"),
        ("A0A1I0Y641_Unchar", "bact_triad", "Unchar_Cellulomonas","afdb", "A0A1I0Y641", None, (236, 304),True,  "Cellulomonas marina"),
        ("A0A7W4FGZ6_ArsR",   "bact_triad", "ArsR_Regulator",     "afdb", "A0A7W4FGZ6", None, (110, 179),True,  "Psychromonas sp. SR45-3"),
    ]

    # Helper to find triad-centered slice when dom_range is None for multi-domain AFDB
    def locate_triad_slice(full_r):
        seq = "".join(r["aa"] for r in full_r)
        best = None
        for m in re.finditer(r"N...Y.{10,24}W", seq):
            s0 = max(0, m.start() - 42)
            s1 = min(len(full_r), m.end() + 10)
            sub = full_r[s0:s1]
            aln = align_3d(sub, res_1qbj)
            if aln and (best is None or aln["tm_Q"] > best[0]):
                best = (aln["tm_Q"], sub)
        return best[1] if best else full_r[:70]

    records = []
    for sid, grp, ccls, stype, fid, chid, drng, cited, org in cohort:
        path = os.path.join(PDB_DIR, f"{fid}.cif.gz") if stype == "pdb" else os.path.join(AFDB_DIR, f"{fid}.cif")
        full_r = load_chain(path, chid, None)
        if drng is not None:
            dom_r = [r for r in full_r if drng[0] <= r["resnum"] <= drng[1]]
        elif stype == "afdb" and len(full_r) > 95:
            dom_r = locate_triad_slice(full_r)
        else:
            dom_r = full_r

        aln = align_3d(dom_r, res_1qbj)
        R, t = aln["R"], aln["t"]
        q2p = {res_1qbj[q]["resnum"]: p for p, q in aln["all_pairs"]}

        # Map all 9 canonical positions
        sites9 = {}
        n_exact9 = 0
        for pos in CANON9:
            if pos in q2p:
                p = q2p[pos]
                r = dom_r[p]
                d_ca = float(np.linalg.norm(r["ca"] @ R.T + t - qbj_by_r[pos]["ca"]))
                sites9[str(pos)] = {"aa": r["aa"], "resnum": r["resnum"], "ca_disp_A": round(d_ca, 2)}
                if r["aa"] == CANON9_AA[pos]:
                    n_exact9 += 1
            else:
                sites9[str(pos)] = {"aa": "-", "resnum": None, "ca_disp_A": None}

        sig9 = "".join(sites9[str(p)]["aa"] for p in CANON9)
        has_nyw = (sites9["173"]["aa"] == "N" and sites9["177"]["aa"] == "Y" and sites9["195"]["aa"] == "W")
        has_pp = (sites9["192"]["aa"] == "P" and sites9["193"]["aa"] == "P")

        # Basic ladder charge at K169, K170, R174
        q_ladder3 = sum(CHG.get(sites9[str(p)]["aa"], 0) for p in (169, 170, 174))
        n_basic3 = sum(1 for p in (169, 170, 174) if sites9[str(p)]["aa"] in ("K", "R"))

        # Omega dihedrals at P192 & P193
        om192 = om193 = None
        for pos, key in [(192, "om192"), (193, "om193")]:
            if pos in q2p and q2p[pos] > 0:
                p = q2p[pos]
                if dom_r[p - 1]["C"] is not None and dom_r[p]["N"] is not None:
                    val = round(dihedral_deg(dom_r[p - 1]["ca"], dom_r[p - 1]["C"], dom_r[p]["N"], dom_r[p]["ca"]), 1)
                    if key == "om192":
                        om192 = val
                    else:
                        om193 = val
        cis_p192 = (om192 is not None and abs(om192) < 50.0)

        wlen = (
            sites9["195"]["resnum"] - sites9["177"]["resnum"]
            if sites9["195"]["resnum"] is not None and sites9["177"]["resnum"] is not None
            else None
        )
        wing_geom = compute_wing_geometry(dom_r, R, t, qbj_by_r, zdna_xyz, q2p)

        # Steric & electrostatic audit on 1QBJ Z-DNA (domain-only AND full-length!)
        z_dom = clash_audit(dom_r, R, t, zdna_atoms, zdna_xyz, zdna_po4_xyz)
        z_full = clash_audit(full_r, R, t, zdna_atoms, zdna_xyz, zdna_po4_xyz) if len(full_r) > len(dom_r) + 5 else None
        extra_full_bb22 = (z_full["bb_lt22"] - z_dom["bb_lt22"]) if z_full else 0
        extra_full_all22 = (z_full["all_lt22"] - z_dom["all_lt22"]) if z_full else 0

        # Steric audit on 4 canonical B-DNA wHTH complexes
        bdna_aud = {}
        for bkey, (rb, db, db_xyz) in bdna_refs.items():
            ba = align_3d(dom_r, rb)
            bcl = clash_audit(dom_r, ba["R"], ba["t"], db, db_xyz)
            bdna_aud[bkey] = {
                "tm": round(ba["tm_Q"], 3),
                "rmsd": round(ba["rmsd"], 2),
                "bb_lt22": bcl["bb_lt22"],
                "all_lt22": bcl["all_lt22"],
                "all_lt25": bcl["all_lt25"],
                "min_dist_A": bcl["min_dist_A"],
            }

        # Classify wing subtype for bacterial triad+ domains
        wing_subtype = "n/a"
        if grp == "bact_triad":
            if has_pp and cis_p192:
                wing_subtype = "SubtypeA_cisProPro_wing"
            elif has_pp or (sites9["193"]["aa"] == "P"):
                wing_subtype = "SubtypeA2_transPro_wing"
            elif wlen is not None and wlen <= 17 and sites9["193"]["aa"] in ("Y", "F", "W", "H", "N", "R"):
                wing_subtype = "SubtypeB_truncated_aromatic_wing"
            else:
                wing_subtype = "SubtypeC_other_wing"

        rec = {
            "id": sid,
            "group": grp,
            "carrier_class": ccls,
            "source_type": stype,
            "accession": fid,
            "cited_in_278": cited,
            "organism": org,
            "full_length_aa": len(full_r),
            "domain_range": [dom_r[0]["resnum"], dom_r[-1]["resnum"]],
            "domain_len_aa": len(dom_r),
            "mean_pLDDT": round(float(np.mean([r["bfac"] for r in dom_r])), 1) if stype == "afdb" else None,
            "align_1QBJ": {
                "n_aln": aln["n_aln"],
                "ca_rmsd_A": round(aln["rmsd"], 2),
                "tm_norm_1QBJ": round(aln["tm_Q"], 3),
                "tm_norm_query": round(aln["tm_P"], 3),
            },
            "sig9_KKNRYTPPW": sig9,
            "n_exact_canon9": n_exact9,
            "has_NYW_triad": has_nyw,
            "has_PP_wing": has_pp,
            "wing_subtype": wing_subtype,
            "sites9": sites9,
            "electrostatics": {
                "ladder3_net_charge": q_ladder3,
                "ladder3_n_basic": n_basic3,
                "iface_6A_net_charge": z_dom["iface_6A_net_charge"],
                "iface_6A_pos": z_dom["iface_6A_pos"],
                "iface_6A_neg": z_dom["iface_6A_neg"],
                "acidic_near_po4_6A": z_dom["acidic_near_po4_6A"],
            },
            "beta_wing": {
                "wing_span_Y177_to_W195_aa": wlen,
                "omega_P192_deg": om192,
                "omega_P193_deg": om193,
                "is_cis_P192": cis_p192,
                **(wing_geom or {}),
            },
            "zdna_1QBJ_clashes_domain": z_dom,
            "zdna_1QBJ_full_length_extra_clashes": {
                "extra_bb_lt22": extra_full_bb22,
                "extra_all_lt22": extra_full_all22,
                "full_min_dist_A": z_full["min_dist_A"] if z_full else z_dom["min_dist_A"],
            },
            "bdna_whth_superposition": bdna_aud,
        }
        records.append(rec)
        print(
            f"{sid:21s} [{grp:11s}] TM={aln['tm_Q']:.3f} RMSD={aln['rmsd']:.2f} | "
            f"{sig9} ({n_exact9}/9) q3={q_ladder3:+d} q6A={z_dom['iface_6A_net_charge']:+d} | "
            f"wlen={str(wlen):>2s} om192={str(om192):>6s} tipZ={str(wing_geom['min_wing_tip_to_ZDNA_A'] if wing_geom else '-'):>4s} | "
            f"Z_cl={z_dom['bb_lt22']}/{z_dom['all_lt22']}/{z_dom['all_lt25']} (+full_bb={extra_full_bb22}) | "
            f"ArsR_cl={bdna_aud['ArsR_9T6T']['bb_lt22']}/{bdna_aud['ArsR_9T6T']['all_lt22']} "
            f"MarR_cl={bdna_aud['MarR_3Q5F']['bb_lt22']}/{bdna_aud['MarR_3Q5F']['all_lt22']}"
        )

    # Group-level statistical summaries & Mann-Whitney U tests
    pos = [r for r in records if r["group"] == "pos_control"]
    bact = [r for r in records if r["group"] == "bact_triad"]
    bdna_g = [r for r in records if r["group"] == "bdna_whth"]

    def mwu_stat(a, b):
        if not a or not b:
            return None
        u, p = mannwhitneyu(a, b, alternative="two-sided")
        return {
            "n_a": len(a), "median_a": round(float(np.median(a)), 3), "mean_a": round(float(np.mean(a)), 3),
            "n_b": len(b), "median_b": round(float(np.median(b)), 3), "mean_b": round(float(np.mean(b)), 3),
            "U": float(u), "p_value": float(p),
        }

    stats_summary = {
        "cohort_counts": {
            "total": len(records),
            "pos_control": len(pos),
            "bact_triad": len(bact),
            "bdna_whth": len(bdna_g),
            "neg_control": sum(1 for r in records if r["group"] == "neg_control"),
        },
        "bact_triad_wing_subtypes": {
            st: sum(1 for r in bact if r["wing_subtype"] == st)
            for st in sorted(set(r["wing_subtype"] for r in bact))
        },
        "bact_triad_feature_retention": {
            "has_NYW_triad": f"{sum(1 for r in bact if r['has_NYW_triad'])}/{len(bact)}",
            "has_PP_wing": f"{sum(1 for r in bact if r['has_PP_wing'])}/{len(bact)}",
            "has_cis_P192": f"{sum(1 for r in bact if r['beta_wing']['is_cis_P192'])}/{len(bact)}",
            "has_R174_basic_KR": f"{sum(1 for r in bact if r['sites9']['174']['aa'] in ('K','R'))}/{len(bact)}",
            "has_ladder3_ge_plus2": f"{sum(1 for r in bact if r['electrostatics']['ladder3_net_charge'] >= 2)}/{len(bact)}",
            "has_acidic_within_6A_of_ZDNA_PO4": f"{sum(1 for r in bact if len(r['electrostatics']['acidic_near_po4_6A']) > 0)}/{len(bact)}",
            "zero_backbone_clashes_on_1QBJ_ZDNA": f"{sum(1 for r in bact if r['zdna_1QBJ_clashes_domain']['bb_lt22'] == 0)}/{len(bact)}",
            "zero_backbone_clashes_on_9T6T_ArsR_BDNA": f"{sum(1 for r in bact if r['bdna_whth_superposition']['ArsR_9T6T']['bb_lt22'] == 0)}/{len(bact)}",
            "full_length_extra_bb_clashes_gt0": f"{sum(1 for r in bact if r['zdna_1QBJ_full_length_extra_clashes']['extra_bb_lt22'] > 0)}/{len(bact)}",
        },
        "pos_control_feature_retention": {
            "has_NYW_triad": f"{sum(1 for r in pos if r['has_NYW_triad'])}/{len(pos)}",
            "has_PP_wing": f"{sum(1 for r in pos if r['has_PP_wing'])}/{len(pos)}",
            "has_cis_P192": f"{sum(1 for r in pos if r['beta_wing']['is_cis_P192'])}/{len(pos)}",
            "has_R174_basic_KR": f"{sum(1 for r in pos if r['sites9']['174']['aa'] in ('K','R'))}/{len(pos)}",
            "has_ladder3_ge_plus2": f"{sum(1 for r in pos if r['electrostatics']['ladder3_net_charge'] >= 2)}/{len(pos)}",
            "has_acidic_within_6A_of_ZDNA_PO4": f"{sum(1 for r in pos if len(r['electrostatics']['acidic_near_po4_6A']) > 0)}/{len(pos)}",
        },
        "mann_whitney_pos_vs_bact": {
            "tm_norm_1QBJ": mwu_stat([r["align_1QBJ"]["tm_norm_1QBJ"] for r in pos], [r["align_1QBJ"]["tm_norm_1QBJ"] for r in bact]),
            "n_exact_canon9": mwu_stat([r["n_exact_canon9"] for r in pos], [r["n_exact_canon9"] for r in bact]),
            "ladder3_net_charge": mwu_stat([r["electrostatics"]["ladder3_net_charge"] for r in pos], [r["electrostatics"]["ladder3_net_charge"] for r in bact]),
            "iface_6A_net_charge": mwu_stat([r["electrostatics"]["iface_6A_net_charge"] for r in pos], [r["electrostatics"]["iface_6A_net_charge"] for r in bact]),
            "wing_span_aa": mwu_stat([r["beta_wing"]["wing_span_Y177_to_W195_aa"] for r in pos if r["beta_wing"]["wing_span_Y177_to_W195_aa"]], [r["beta_wing"]["wing_span_Y177_to_W195_aa"] for r in bact if r["beta_wing"]["wing_span_Y177_to_W195_aa"]]),
            "min_wing_tip_to_ZDNA_A": mwu_stat([r["beta_wing"]["min_wing_tip_to_ZDNA_A"] for r in pos], [r["beta_wing"]["min_wing_tip_to_ZDNA_A"] for r in bact]),
            "zdna_all_clashes_lt22": mwu_stat([r["zdna_1QBJ_clashes_domain"]["all_lt22"] for r in pos], [r["zdna_1QBJ_clashes_domain"]["all_lt22"] for r in bact]),
            "arsr_bdna_all_clashes_lt22": mwu_stat([r["bdna_whth_superposition"]["ArsR_9T6T"]["all_lt22"] for r in pos], [r["bdna_whth_superposition"]["ArsR_9T6T"]["all_lt22"] for r in bact]),
            "marr_bdna_all_clashes_lt22": mwu_stat([r["bdna_whth_superposition"]["MarR_3Q5F"]["all_lt22"] for r in pos], [r["bdna_whth_superposition"]["MarR_3Q5F"]["all_lt22"] for r in bact]),
        },
        "mann_whitney_bact_vs_bdna_whth": {
            "tm_norm_1QBJ": mwu_stat([r["align_1QBJ"]["tm_norm_1QBJ"] for r in bact], [r["align_1QBJ"]["tm_norm_1QBJ"] for r in bdna_g]),
            "ladder3_net_charge": mwu_stat([r["electrostatics"]["ladder3_net_charge"] for r in bact], [r["electrostatics"]["ladder3_net_charge"] for r in bdna_g]),
            "zdna_all_clashes_lt22": mwu_stat([r["zdna_1QBJ_clashes_domain"]["all_lt22"] for r in bact], [r["zdna_1QBJ_clashes_domain"]["all_lt22"] for r in bdna_g]),
        },
    }

    print("\n=== RUNNING ZORC CRYO-EM (8R68) & DARK-NUCLEASE (8Q41) STRUCTURAL MAPPINGS ===")
    zorc_map = audit_zorc_cryoem()
    dark_nuc = audit_dark_nuclease_active_site()
    foldseek_sum = summarize_foldseek()

    # Save master JSON audit
    master = {
        "conjecture": "Anthropic Claude Conjecture #278 (Bacterial defense proteins may use ADAR1-like domains to sense viral Z-DNA)",
        "pillar": "Pillar 1: 3D Z-DNA Interface, Steric/Electrostatic Audit, ZorC Cryo-EM Mapping & Dark-Nuclease Foldseek",
        "summary_statistics": stats_summary,
        "zorc_cryoem_8R68_mapping": zorc_map,
        "bacillota_250aa_dark_nuclease_resolution": dark_nuc,
        "foldseek_summary": foldseek_sum,
        "per_structure_audit": records,
    }
    out_json = os.path.join(RESULTS_DIR, "structure_interface_audit.json")
    with open(out_json, "w") as f:
        json.dump(master, f, indent=2)

    # Write clean TSV manifest & compact Foldseek summary to data/structures/
    tsv_path = os.path.join(STRUCT_DIR, "cohort_manifest.tsv")
    cols = [
        "id", "group", "carrier_class", "accession", "cited_in_278", "organism",
        "full_len", "dom_start", "dom_end", "pLDDT", "tm_1QBJ", "tm_query", "ca_rmsd",
        "sig9", "n_exact9", "wing_subtype", "q_ladder3", "q_iface6A", "wlen_aa",
        "omega_P192", "is_cis_P192", "tip_to_ZDNA_A", "Z_bb22", "Z_all22", "Z_all25",
        "Z_full_extra_bb22", "ArsR_TM", "ArsR_bb22", "ArsR_all22", "MarR_bb22", "MarR_all22"
    ]
    with open(tsv_path, "w") as tf:
        tf.write("\t".join(cols) + "\n")
        for r in records:
            row = [
                r["id"], r["group"], r["carrier_class"], r["accession"], str(r["cited_in_278"]),
                r["organism"], str(r["full_length_aa"]), str(r["domain_range"][0]), str(r["domain_range"][1]),
                str(r["mean_pLDDT"] or ""), f"{r['align_1QBJ']['tm_norm_1QBJ']:.3f}",
                f"{r['align_1QBJ']['tm_norm_query']:.3f}", f"{r['align_1QBJ']['ca_rmsd_A']:.2f}",
                r["sig9_KKNRYTPPW"], str(r["n_exact_canon9"]), r["wing_subtype"],
                str(r["electrostatics"]["ladder3_net_charge"]), str(r["electrostatics"]["iface_6A_net_charge"]),
                str(r["beta_wing"]["wing_span_Y177_to_W195_aa"] or ""),
                str(r["beta_wing"]["omega_P192_deg"] if r["beta_wing"]["omega_P192_deg"] is not None else ""),
                str(r["beta_wing"]["is_cis_P192"]),
                str(r["beta_wing"].get("min_wing_tip_to_ZDNA_A", "")),
                str(r["zdna_1QBJ_clashes_domain"]["bb_lt22"]),
                str(r["zdna_1QBJ_clashes_domain"]["all_lt22"]),
                str(r["zdna_1QBJ_clashes_domain"]["all_lt25"]),
                str(r["zdna_1QBJ_full_length_extra_clashes"]["extra_bb_lt22"]),
                f"{r['bdna_whth_superposition']['ArsR_9T6T']['tm']:.3f}",
                str(r["bdna_whth_superposition"]["ArsR_9T6T"]["bb_lt22"]),
                str(r["bdna_whth_superposition"]["ArsR_9T6T"]["all_lt22"]),
                str(r["bdna_whth_superposition"]["MarR_3Q5F"]["bb_lt22"]),
                str(r["bdna_whth_superposition"]["MarR_3Q5F"]["all_lt22"]),
            ]
            tf.write("\t".join(row) + "\n")

    fs_out = os.path.join(STRUCT_DIR, "foldseek_summary.json")
    with open(fs_out, "w") as f:
        json.dump(foldseek_sum, f, indent=2)

    # Copy compact focal trimmed domain PDBs (<700 KB total) into data/structures/ for reproducibility
    dom_src = os.path.join(CACHE, "domains")
    for fn in [
        "1QBJ_A.pdb", "A0A0K6ILA5_Za.pdb", "A6VE71_Za.pdb", "A0A7M2YU36_Za.pdb",
        "A0A6J6L6F9_Za.pdb", "A0A3E5GQV8_Za.pdb", "A0A3E5GQV8_Cterm.pdb",
        "A0A0R2BT23_Za.pdb", "A0A5V6M4A7_Za.pdb",
    ]:
        sp = os.path.join(dom_src, fn)
        if os.path.exists(sp):
            shutil.copy2(sp, os.path.join(STRUCT_DIR, fn))

    print("\n=== SUMMARY STATS ===")
    print(json.dumps(stats_summary, indent=2))
    print("\n=== ZORC 8R68 MAPPING ===")
    print(json.dumps(zorc_map, indent=2))
    print("\n=== DARK NUCLEASE 8Q41 RESOLUTION ===")
    print(json.dumps(dark_nuc, indent=2))
    print(f"\nWrote {out_json}, {tsv_path}, {fs_out}")


if __name__ == "__main__":
    main()
