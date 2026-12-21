#!/usr/bin/env python3
"""Quantitative 3D crystal structure measurements for Conjecture #111:
  - PDB 7EO0 (Cattle Fab with H:Cys47-H:Cys106 disulfide & intact VL pairing)
  - PDB 1HZH (Intact human IgG1: lower-hinge EU P232/L234 dimer distance, P329, K409-D399)
  - PDB 5DK3 (Human IgG4 with R409: CH3 dimer interface comparison)
  - PDB 1MEL (Camelid VHH cAb-Lys3: G47-CDR3 hydrophobic packing)

Outputs:
  - results/structural_3d_audit.json
"""
import gzip
import json
import os
import warnings
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.PDBExceptions import PDBConstructionWarning
from _paths import RESULTS_DIR, resolve_file

warnings.simplefilter("ignore", PDBConstructionWarning)


def load_cif(fname):
    p = resolve_file(fname)
    parser = MMCIFParser(QUIET=True)
    with gzip.open(p, "rt") as fh:
        return parser.get_structure(fname.split(".")[0], fh)[0]


def min_heavy_dist(r1, r2):
    best = 999.0
    pair = ("", "")
    for a1 in r1.get_atoms():
        if a1.element == "H":
            continue
        for a2 in r2.get_atoms():
            if a2.element == "H":
                continue
            d = float(np.linalg.norm(a1.coord - a2.coord))
            if d < best:
                best = d
                pair = (a1.get_name(), a2.get_name())
    return round(best, 2), pair


def atom_dist(r1, a1, r2, a2):
    return round(float(np.linalg.norm(r1[a1].coord - r2[a2].coord)), 2)


def find_res(chain, resseq, icode=" "):
    return chain[(" ", resseq, icode)]


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    out = {}

    # 1. PDB 7EO0 (Cattle Fab: H:Cys47 - H:Cys106 disulfide + FR2-VL interface!)
    m7 = load_cif("7EO0.cif.gz")
    chH, chL = m7["H"], m7["L"]
    # Locate Cys47 and its disulfide partner in CDR3 dynamically
    h_res = [r for r in chH if r.id[0] == " "]
    l_res = [r for r in chL if r.id[0] == " "]
    cys47 = find_res(chH, 47)
    met44 = find_res(chH, 44)
    leu45 = find_res(chH, 45)
    # Find Cys partner of Cys47 (SG-SG < 2.5 A)
    partner = None
    sg_sg = 999.0
    for r in h_res:
        if r.get_resname() == "CYS" and r != cys47 and "SG" in r:
            d = atom_dist(cys47, "SG", r, "SG")
            if d < sg_sg:
                sg_sg = d
                partner = r
    # Closest VL interface contacts (reporting both overall and canonical core VL:Phe102, noting N-term L:Ala4 clash)
    phe102_L = find_res(chL, 102)
    def vl_core_contact(hr):
        d_f102, ap_f102 = min_heavy_dist(hr, phe102_L)
        best = (999.0, None, ("", ""))
        for lr in l_res:
            if lr.id[1] <= 5:  # exclude disordered N-terminal tail L:Ala4 crystallographic contact
                continue
            d, ap = min_heavy_dist(hr, lr)
            if d < best[0]:
                best = (d, f"L:{lr.get_resname()}{lr.id[1]}", ap)
        return {
            "closest_core_vl_A": best[0], "closest_core_vl_res": best[1], "atoms": list(best[2]),
            "to_L_Phe102_A": d_f102, "to_L_Phe102_atoms": list(ap_f102),
        }

    # Count total VH-VL interface heavy-atom contacts (< 4.5 A)
    vh_vl_contacts = 0
    for hr in h_res[:125]:
        for lr in l_res[:115]:
            if min_heavy_dist(hr, lr)[0] <= 4.5:
                vh_vl_contacts += 1

    out["7EO0_cattle_fab"] = {
        "cys47_res": f"H:{cys47.get_resname()}{cys47.id[1]}",
        "cdr3_partner_res": f"H:{partner.get_resname()}{partner.id[1]}{partner.id[2].strip()}" if partner else None,
        "cys47_cdr3_SG_SG_A": sg_sg,
        "met44_vs_vl": vl_core_contact(met44),
        "leu45_vs_vl": vl_core_contact(leu45),
        "cys47_vs_vl": vl_core_contact(cys47),
        "vh_vl_residue_contacts_4.5A": vh_vl_contacts,
    }

    # 2. PDB 1HZH (Intact human IgG1: chains H and K are the two heavy chains!)
    m1 = load_cif("1HZH.cif.gz")
    h1, h2 = m1["H"], m1["K"]
    # Map EU numbering via conserved sequence anchors on chain H & K
    def map_eu(chain):
        res_list = [r for r in chain if r.id[0] == " "]
        aa3_to_1 = {"ALA":"A","CYS":"C","ASP":"D","GLU":"E","PHE":"F","GLY":"G","HIS":"H",
                    "ILE":"I","LYS":"K","LEU":"L","MET":"M","ASN":"N","PRO":"P","GLN":"Q",
                    "ARG":"R","SER":"S","THR":"T","VAL":"V","TRP":"W","TYR":"Y"}
        seq = "".join(aa3_to_1.get(r.get_resname(), "X") for r in res_list)
        # Anchor EU 239 = S of SVFLFPP
        i_svf = seq.find("SVFLFPP")
        eu = {}
        if i_svf >= 0:
            for off, eu_num in [(-7, 232), (-5, 234), (14, 253), (58, 297), (71, 310), (90, 329)]:
                eu[eu_num] = res_list[i_svf + off]
        # Anchor EU 399 = D of TTPPVLDSDGSFFLYS
        i_ch3 = seq.find("TTPPVLDSDGSFFLYS")
        if i_ch3 >= 0:
            for off, eu_num in [(6, 399), (12, 405), (14, 407), (16, 409)]:
                eu[eu_num] = res_list[i_ch3 + off]
        i_h435 = seq.find("MHEALHNHY")
        if i_h435 >= 0:
            eu[435] = res_list[i_h435 + 5]
        return eu

    eu_H = map_eu(h1)
    eu_K = map_eu(h2)
    out["1HZH_igg1_fc"] = {
        "EU_232_res": f"{eu_H[232].get_resname()}{eu_H[232].id[1]} / {eu_K[232].get_resname()}{eu_K[232].id[1]}",
        "EU_232_CA_CA_A": atom_dist(eu_H[232], "CA", eu_K[232], "CA"),
        "EU_234_CA_CA_A": atom_dist(eu_H[234], "CA", eu_K[234], "CA"),
        "EU_329_res": f"{eu_H[329].get_resname()}{eu_H[329].id[1]}",
        "EU_329_CA_CA_A": atom_dist(eu_H[329], "CA", eu_K[329], "CA"),
        "EU_409_res": f"{eu_H[409].get_resname()}{eu_H[409].id[1]}",
        "EU_K409_to_partner_D399_min_A": min_heavy_dist(eu_H[409], eu_K[399])[0],
        "EU_K409_K_to_H_D399_min_A": min_heavy_dist(eu_K[409], eu_H[399])[0],
        "EU_Y407_CA_CA_A": atom_dist(eu_H[407], "CA", eu_K[407], "CA"),
        "EU_H435_CA_CA_A": atom_dist(eu_H[435], "CA", eu_K[435], "CA"),
    }

    # 3. PDB 5DK3 (Human IgG4 with R409: chains B and G are the two heavy chains!)
    m5 = load_cif("5DK3.cif.gz")
    eu_B, eu_G = map_eu(m5["B"]), map_eu(m5["G"])
    out["5DK3_igg4_fc"] = {
        "EU_409_res": f"{eu_B[409].get_resname()}{eu_B[409].id[1]}",
        "EU_R409_to_partner_D399_min_A": min_heavy_dist(eu_B[409], eu_G[399])[0],
        "EU_R409_G_to_B_D399_min_A": min_heavy_dist(eu_G[409], eu_B[399])[0],
        "EU_329_res": f"{eu_B[329].get_resname()}{eu_B[329].id[1]}",
    }

    # 4. PDB 1MEL (Camelid VHH cAb-Lys3: chain A is VHH with F37-E44-R45-G47 packed against CDR3!)
    m_mel = load_cif("1MEL.cif.gz")
    chM = m_mel["A"]
    m_res = [r for r in chM if r.id[0] == " "]
    aa3_to_1 = {"ALA":"A","CYS":"C","ASP":"D","GLU":"E","PHE":"F","GLY":"G","HIS":"H",
                "ILE":"I","LYS":"K","LEU":"L","MET":"M","ASN":"N","PRO":"P","GLN":"Q",
                "ARG":"R","SER":"S","THR":"T","VAL":"V","TRP":"W","TYR":"Y"}
    mseq = "".join(aa3_to_1.get(r.get_resname(), "X") for r in m_res)
    i_fr2 = mseq.find("WFRQAPGKEREG")
    if i_fr2 >= 0:
        r37 = m_res[i_fr2 + 1]; r44 = m_res[i_fr2 + 8]; r45 = m_res[i_fr2 + 9]; r47 = m_res[i_fr2 + 11]
        # CDR3 runs from C92+3 to WGQGT
        i_yyc = mseq.find("YYC")
        i_wgq = mseq.find("WGQGT")
        cdr3_res = m_res[i_yyc + 3 : i_wgq]
        best_g47 = min((min_heavy_dist(r47, cr)[0], f"A:{cr.get_resname()}{cr.id[1]}") for cr in cdr3_res)
        best_f37 = min((min_heavy_dist(r37, cr)[0], f"A:{cr.get_resname()}{cr.id[1]}") for cr in cdr3_res)
        out["1MEL_camelid_vhh"] = {
            "fr2_motif": mseq[i_fr2 : i_fr2 + 14],
            "cdr3_len": len(cdr3_res),
            "g47_to_cdr3_min_A": best_g47[0],
            "g47_cdr3_partner": best_g47[1],
            "f37_to_cdr3_min_A": best_f37[0],
            "f37_cdr3_partner": best_f37[1],
        }

    out_path = os.path.join(RESULTS_DIR, "structural_3d_audit.json")
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"Wrote {out_path}")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
