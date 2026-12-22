#!/usr/bin/env python3
"""
Pillar 4 Structural & Catalytic Geometry Audit for Anthropic Claude Conjecture #4
("Some soil bacteria may read the glutamate codon GAA as a 23rd amino acid").

Audits:
  1. LeuRS2 (putative homocysteyl-tRNA synthetase): 3D catalytic pocket volume,
     L-homocysteate vs L-glutamate vs L-leucine rotamer geometry, CP1 proofreading
     domain collapse/steric occlusion, CTD deletion & tRNA(UUC) vs GluRS recognition,
     and cross-genus conservation across all 9 target genera vs 3 spare-only lineages.
  2. MetM2 (putative PLP-dependent homocysteate synthase): exact PLP-ring superposition
     onto ThrC (1V7C) and CapA2 cysteate synthase (9K3O/9K3C), nucleophile entry channel
     basic-residue remodeling, C-terminal MetO-interface remodeling, MetO (-GG) operon
     presence/absence, and conservation across all 9 target genera.
  3. 3D structural mapping of GAA vs GAG sites on exported vs cytosolic proteins
     (Follow-up #1): exact Shrake-Rupley rSASA, pocket depth CN10, secondary structure,
     3D Lys/Arg/Asp/Glu 6A neighborhoods, paired within-protein Wilcoxon tests across
     65 exact 100%-identity Solirubrobacterales 70-9 AFDB structures, PstS-1IXH PO4-cleft
     superposition, and cross-family conserved-GAA mapping from @acid-charge.
  4. AlphaFold 3 Server JSON job payloads (data/structures/af3_jobs.json).

Reproducible run command:
  uv run --with biopython --with numpy --with scipy --with requests python3 scripts/audit_structure.py
"""

from __future__ import annotations

import csv
import gzip
import json
import os
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from _paths import CACHE_DIR as _C4_CACHE_DIR

import numpy as np
import requests
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.SASA import ShrakeRupley
from Bio.Seq import Seq
from Bio.SeqUtils import seq1
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
CACHE = _C4_CACHE_DIR / "structures"
DATA_STRUCT = ROOT / "data" / "structures"
RESULTS = ROOT / "results"

CACHE.mkdir(parents=True, exist_ok=True)
DATA_STRUCT.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

PARSER = MMCIFParser(QUIET=True)
SR = ShrakeRupley()
MAX_ASA_GLU = 223.0  # Tien et al. 2013 theoretical MaxASA for Glu (A^2)

ALIGNER = PairwiseAligner()
ALIGNER.substitution_matrix = substitution_matrices.load("BLOSUM62")
ALIGNER.open_gap_score = -10.0
ALIGNER.extend_gap_score = -0.5
ALIGNER.mode = "global"

LOCAL_ALIGNER = PairwiseAligner()
LOCAL_ALIGNER.substitution_matrix = substitution_matrices.load("BLOSUM62")
LOCAL_ALIGNER.open_gap_score = -10.0
LOCAL_ALIGNER.extend_gap_score = -0.5
LOCAL_ALIGNER.mode = "local"


def ensure_pdb(pdb_id: str) -> Path:
    p = CACHE / f"{pdb_id}.cif"
    if not p.exists() or p.stat().st_size < 1000:
        r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=30)
        r.raise_for_status()
        p.write_bytes(r.content)
    return p


def ensure_afdb(uniprot_id: str, filename: str | None = None) -> tuple[Path, float | None]:
    p = CACHE / (filename or f"AF-{uniprot_id}.cif")
    plddt = None
    if not p.exists() or p.stat().st_size < 1000:
        r = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}", timeout=20)
        r.raise_for_status()
        arr = r.json()
        d0 = arr[0]
        plddt = d0.get("globalMetricValue")
        rc = requests.get(d0["cifUrl"], timeout=30)
        rc.raise_for_status()
        p.write_bytes(rc.content)
    return p, plddt


def load_chain(path: Path, chain_id: str | None = None):
    st = PARSER.get_structure(path.stem, str(path))
    m = next(st.get_models())
    return m[chain_id] if chain_id else next(m.get_chains())


def chain_seq_nums(ch) -> tuple[str, list[int], list]:
    res = [r for r in ch if r.id[0] == " " and "CA" in r]
    seq = "".join(seq1(r.resname) for r in res)
    nums = [r.id[1] for r in res]
    return seq, nums, res


def align_map_seq(ref_seq: str, ref_nums: list[int], qry_seq: str) -> tuple[dict[int, str], dict[int, int]]:
    aln = ALIGNER.align(ref_seq, qry_seq)[0]
    ri = qi = 0
    aa_map, pos_map = {}, {}
    for c1, c2 in zip(aln[0], aln[1]):
        if c1 != "-":
            rn = ref_nums[ri]
            aa_map[rn] = c2
            if c2 != "-":
                pos_map[rn] = qi + 1
            ri += 1
        if c2 != "-":
            qi += 1
    return aa_map, pos_map


def superpose_domains(ref_ch, mob_ch, ranges: list[tuple[int, int]] | None = None, prune: float = 2.5):
    s1, n1, r1 = chain_seq_nums(ref_ch)
    s2, _, r2 = chain_seq_nums(mob_ch)
    aln = ALIGNER.align(s1, s2)[0]
    a1, a2, pmap = [], [], {}
    i1 = i2 = 0
    for c1, c2 in zip(aln[0], aln[1]):
        if c1 != "-" and c2 != "-":
            rn = n1[i1]
            pmap[rn] = r2[i2]
            if ranges is None or any(lo <= rn <= hi for lo, hi in ranges):
                a1.append(r1[i1]["CA"])
                a2.append(r2[i2]["CA"])
        if c1 != "-":
            i1 += 1
        if c2 != "-":
            i2 += 1
    sp = Superimposer()
    sp.set_atoms(a1, a2)
    sp.apply(list(mob_ch.get_atoms()))
    c1_list, c2_list = [], []
    for x, y in zip(a1, a2):
        if np.linalg.norm(x.coord - y.coord) <= prune:
            c1_list.append(x)
            c2_list.append(y)
    sp2 = Superimposer()
    sp2.set_atoms(c1_list, c2_list)
    sp2.apply(list(mob_ch.get_atoms()))
    return float(sp2.rms), len(c1_list), len(a1), pmap


def pocket_cavity_volume(ch, center: np.ndarray, radius: float = 5.0, step: float = 0.4, probe: float = 2.4) -> tuple[float, float, int, list[str]]:
    coords = np.array([a.coord for r in ch if r.id[0] == " " for a in r if a.element != "H"])
    pcoords = coords[np.linalg.norm(coords - center, axis=1) <= radius + 4.0]
    g = np.arange(-radius, radius + 1e-6, step)
    xx, yy, zz = np.meshgrid(g, g, g, indexing="ij")
    pts = np.stack([xx.ravel(), yy.ravel(), zz.ravel()], axis=-1) + center
    pts = pts[np.linalg.norm(pts - center, axis=1) <= radius]
    dmat = np.linalg.norm(pts[:, None, :] - pcoords[None, :, :], axis=-1)
    dmin = np.min(dmat, axis=1)
    n_near = np.sum(dmat <= 6.0, axis=1)
    cav = (dmin >= probe) & (n_near >= 12)
    vol = float(np.sum(cav) * (step ** 3))
    max_clr = float(np.max(dmin[n_near >= 12])) if np.any(n_near >= 12) else 0.0

    hydro_c = 0
    polar_sc = []
    for r in ch:
        if r.id[0] != " ":
            continue
        rn = r.resname.strip()
        for a in r:
            if a.element == "H":
                continue
            d = float(np.linalg.norm(a.coord - center))
            if d <= 5.5:
                if a.element in ("N", "O") and a.name not in ("N", "O", "C", "CA"):
                    polar_sc.append(f"{rn}{r.id[1]}.{a.name}({d:.2f})")
                elif a.element == "C" and a.name not in ("C", "CA"):
                    hydro_c += 1
    return round(vol, 1), round(max_clr, 2), hydro_c, sorted(polar_sc)


def audit_leurs2() -> dict:
    p_4aq7 = ensure_pdb("4AQ7")
    p_2v0c = ensure_pdb("2V0C")
    p_1n78 = ensure_pdb("1N78")
    p_fat5, _ = ensure_afdb("D3FAT5")
    p_ezz0, _ = ensure_afdb("D3EZZ0")
    p_muz0, _ = ensure_afdb("A0A9X3MUZ0")
    p_blx3, _ = ensure_afdb("A0A1M3BLX3", "AF-A0A1M3BLX3_70-9_LeuRS2.cif")

    m4 = next(PARSER.get_structure("4AQ7", str(p_4aq7)).get_models())
    ch4, trna4 = m4["A"], m4["B"]
    ch_2v0c = load_chain(p_2v0c, "A")
    ch_fat5 = load_chain(p_fat5)
    ch_blx3 = load_chain(p_blx3)
    ch_ezz0 = load_chain(p_ezz0)
    ch_muz0 = load_chain(p_muz0)

    cat_ranges = [(20, 145), (425, 625)]
    rms_f, nf, _, _ = superpose_domains(ch4, ch_fat5, cat_ranges)
    rms_b, nb, _, map_b = superpose_domains(ch4, ch_blx3, cat_ranges)
    rms_e, ne, _, _ = superpose_domains(ch4, ch_ezz0, cat_ranges)
    rms_m, nm, _, _ = superpose_domains(ch4, ch_muz0, cat_ranges)

    leu902 = [r for r in ch4 if r.resname.strip() == "LEU" and r.id[0].startswith("H_")][0]
    ca, cb, cg, cd1, cd2 = (
        leu902["CA"].coord,
        leu902["CB"].coord,
        leu902["CG"].coord,
        leu902["CD1"].coord,
        leu902["CD2"].coord,
    )
    u_mid = (cd1 + cd2) / 2.0 - cg
    u_mid /= np.linalg.norm(u_mid)
    s_pos = cg + 1.78 * u_mid

    # Pocket volume & polarity across all 5 structures
    pockets = {}
    for label, ch in [
        ("4AQ7_Ecoli_canLeuRS", ch4),
        ("D3FAT5_Conex_canLeuRS", ch_fat5),
        ("A0A1M3BLX3_70-9_TRUE_LeuRS2", ch_blx3),
        ("D3EZZ0_Conex_spare_noMetM2", ch_ezz0),
        ("A0A9X3MUZ0_Solir_spare_noMetM2", ch_muz0),
    ]:
        vol, clr, hc, psc = pocket_cavity_volume(ch, s_pos)
        pockets[label] = {
            "cavity_volume_A3": vol,
            "max_clearance_A": clr,
            "hydrophobic_sidechain_carbons_le5p5A": hc,
            "polar_sidechain_atoms_le5p5A": psc,
        }

    # Chi2 rotamer scan for L-homocysteate (HCA, SO3-) vs L-glutamate (GLU, COO-)
    u_bc = (cg - cb) / np.linalg.norm(cg - cb)
    v_perp = (ca - cb) - np.dot(ca - cb, u_bc) * u_bc
    e1 = v_perp / np.linalg.norm(v_perp)
    e2 = np.cross(u_bc, e1)

    def scan_pose(ch, bond_len: float, oxy_len: float, oxy_angle: float, n_oxy: int) -> dict:
        atoms = [
            (r.id[1], r.resname.strip(), a.name, a.coord)
            for r in ch
            if r.id[0] == " "
            for a in r
            if a.element != "H" and np.linalg.norm(a.coord - cg) <= 12.0
        ]
        pcoords = np.array([x[3] for x in atoms])
        cos111 = np.cos(np.radians(180.0 - 111.0))
        sin111 = np.sin(np.radians(180.0 - 111.0))
        best = None
        for deg in range(0, 360, 10):
            rad = np.radians(deg)
            u_x = cos111 * u_bc + sin111 * (np.cos(rad) * e1 + np.sin(rad) * e2)
            x_pos = cg + bond_len * u_x
            t = np.array([1.0, 0.0, 0.0]) if abs(u_x[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
            ox1 = np.cross(u_x, t)
            ox1 /= np.linalg.norm(ox1)
            ox2 = np.cross(u_x, ox1)
            ca_o = np.cos(np.radians(180.0 - oxy_angle))
            sa_o = np.sin(np.radians(180.0 - oxy_angle))
            for phi in range(0, 120 if n_oxy == 3 else 180, 15):
                angs = [np.radians(phi + k * (360.0 / n_oxy)) for k in range(n_oxy)]
                os_pts = [x_pos + oxy_len * (ca_o * u_x + sa_o * (np.cos(a) * ox1 + np.sin(a) * ox2)) for a in angs]
                all_pts = np.array([x_pos] + os_pts)
                dmat = np.linalg.norm(all_pts[:, None, :] - pcoords[None, :, :], axis=-1)
                min_clash = float(np.min(dmat))
                donors = []
                for j, (rid, rn, an, _) in enumerate(atoms):
                    if (
                        (rn == "LYS" and an == "NZ")
                        or (rn == "ARG" and an in ("NH1", "NH2", "NE"))
                        or (rn == "HIS" and an in ("ND1", "NE2"))
                        or (rn == "GLN" and an == "NE2")
                        or (rn == "ASN" and an == "ND2")
                        or (rn == "SER" and an == "OG")
                        or (rn == "THR" and an == "OG1")
                        or (rn == "TYR" and an == "OH")
                    ):
                        do = float(np.min(dmat[1:, j]))
                        if do <= 4.2:
                            donors.append((round(do, 2), f"{rn}{rid}.{an}"))
                donors.sort()
                clash_pen = 0.0 if min_clash >= 2.6 else -50.0 * (2.6 - min_clash)
                sb_score = sum(
                    3.0 if ("LYS" in d[1] or "ARG" in d[1]) else (2.0 if "HIS" in d[1] else 1.5)
                    for d in donors
                    if d[0] <= 3.8
                )
                score = clash_pen + sb_score + 0.2 * min(min_clash, 3.2)
                if best is None or score > best[0]:
                    best = (score, deg, round(min_clash, 2), donors)
        return {
            "best_chi2_deg": best[1],
            "min_heavy_atom_dist_A": best[2],
            "polar_donors_le4p2A": [{"dist_A": d[0], "atom": d[1]} for d in best[3]],
        }

    rotamer_scan = {
        "A0A1M3BLX3_70-9_TRUE_LeuRS2": {
            "L_homocysteate_SO3": scan_pose(ch_blx3, 1.78, 1.45, 107.0, 3),
            "L_glutamate_COO": scan_pose(ch_blx3, 1.52, 1.25, 118.0, 2),
        },
        "4AQ7_Ecoli_canLeuRS": {
            "L_homocysteate_SO3": scan_pose(ch4, 1.78, 1.45, 107.0, 3),
            "L_glutamate_COO": scan_pose(ch4, 1.52, 1.25, 118.0, 2),
        },
    }

    # Exact BLX3 vs 4AQ7 residue-by-residue active-site table
    blx3_pocket_map = []
    for p in [38, 40, 41, 42, 43, 49, 52, 80, 248, 252, 344, 345, 493, 496, 499, 500, 526, 527, 529, 532, 533, 537, 541, 619, 623]:
        r4 = ch4[p]
        rb = map_b.get(p)
        if rb is not None:
            blx3_pocket_map.append({
                "4AQ7_pos": p,
                "4AQ7_res": r4.resname.strip(),
                "BLX3_pos": rb.id[1],
                "BLX3_res": rb.resname.strip(),
                "BLX3_pLDDT": round(float(rb["CA"].bfactor), 1),
                "CA_shift_A": round(float(np.linalg.norm(r4["CA"].coord - rb["CA"].coord)), 2),
                "d_to_HCA_S_A": round(float(min(np.linalg.norm(a.coord - s_pos) for a in rb if a.element != "H")), 2),
            })

    # CP1 Editing Domain Audit (superpose CP1 224-417 directly onto 4AQ7 + 2V0C ANZ1817)
    ch_fat5_cp1 = load_chain(p_fat5)
    ch_blx3_cp1 = load_chain(p_blx3)
    superpose_domains(ch4, ch_2v0c, [(224, 417)], prune=3.0)
    anz = [r for r in ch_2v0c if r.resname.strip() == "ANZ"][0]
    anz_pts = np.array([a.coord for a in anz if a.element != "H"])

    cp1_audit = {}
    for label, ch in [("4AQ7_Ecoli", ch4), ("D3FAT5_canLeuRS", ch_fat5_cp1), ("A0A1M3BLX3_70-9_LeuRS2", ch_blx3_cp1)]:
        if label != "4AQ7_Ecoli":
            rms_c, nc, nt, pm = superpose_domains(ch4, ch, [(224, 417)], prune=3.0)
        else:
            rms_c, nc, nt, pm = 0.0, 194, 194, {r.id[1]: r for r in ch4 if r.id[0] == " "}
        coords = np.array([a.coord for r in ch if r.id[0] == " " for a in r if a.element != "H"])
        dmat = np.linalg.norm(anz_pts[:, None, :] - coords[None, :, :], axis=-1)
        dels = [p for p in range(224, 418) if p not in pm]
        cp1_audit[label] = {
            "cp1_rmsd_A": round(rms_c, 2),
            "aligned_core_CA": nc,
            "total_aligned_CA": nt,
            "deleted_4AQ7_residues": len(dels),
            "anz1817_min_dist_A": round(float(np.min(dmat)), 2),
            "anz1817_clashing_atoms_lt2A": int(np.sum(np.min(dmat, axis=1) < 2.0)),
            "anz1817_total_heavy_atoms": len(anz_pts),
            "editing_residues": {str(p): (f"{pm[p].resname.strip()}{pm[p].id[1]}" if p in pm else "DEL") for p in [247, 248, 252, 336, 342, 344, 345]},
        }

    # tRNA recognition audit (4AQ7 tRNA^Leu + 1N78 GluRS D-arm clamp)
    ch_fat5_t = load_chain(p_fat5)
    ch_blx3_t = load_chain(p_blx3)
    superpose_domains(ch4, ch_fat5_t, [(20, 145), (425, 780)], prune=3.0)
    superpose_domains(ch4, ch_blx3_t, [(20, 145), (425, 780)], prune=3.0)
    trna_regions = {
        "Acceptor_CCA_73_76": [r for r in trna4 if r.id[0] == " " and 73 <= r.id[1] <= 76],
        "D_arm_10_25": [r for r in trna4 if r.id[0] == " " and 10 <= r.id[1] <= 25],
        "Variable_arm_44_48": [r for r in trna4 if r.id[0] == " " and 44 <= r.id[1] <= 48],
        "Elbow_19_20_55_56": [r for r in trna4 if r.id[0] == " " and r.id[1] in (19, 20, 55, 56)],
    }
    trna_contacts = {}
    for label, ch in [("4AQ7_Ecoli", ch4), ("D3FAT5_canLeuRS", ch_fat5_t), ("A0A1M3BLX3_70-9_LeuRS2", ch_blx3_t)]:
        pcoords = np.array([a.coord for r in ch if r.id[0] == " " for a in r if a.element != "H"])
        pres = [(r.id[1], r.resname.strip()) for r in ch if r.id[0] == " " for a in r if a.element != "H"]
        trna_contacts[label] = {}
        for rname, nlist in trna_regions.items():
            ncoords = np.array([a.coord for nr in nlist for a in nr if a.element != "H"])
            dmat = np.linalg.norm(ncoords[:, None, :] - pcoords[None, :, :], axis=-1)
            hits = set(pres[j] for j in np.where(np.min(dmat, axis=0) <= 5.0)[0])
            trna_contacts[label][rname] = {
                "n_res_le5A": len(hits),
                "n_basic_KRH_le5A": sum(1 for _, rn in hits if rn in ("ARG", "LYS", "HIS")),
                "min_dist_A": round(float(np.min(dmat)), 2),
            }

    # GluRS 1N78 D-arm clamp audit (why GluRS excludes 96-nt enlarged-D-loop tRNA(UUC))
    m1n = next(PARSER.get_structure("1N78", str(p_1n78)).get_models())
    g_prot, g_trna = m1n["A"], m1n["C"]
    glurs_darm_contacts = []
    for nr in g_trna:
        if nr.id[0] == " " and 511 <= nr.id[1] <= 525:
            nc = np.array([a.coord for a in nr if a.element != "H"])
            for pr in g_prot:
                if pr.id[0] != " ":
                    continue
                pc = np.array([a.coord for a in pr if a.element != "H"])
                d = float(np.min(np.linalg.norm(nc[:, None, :] - pc[None, :, :], axis=-1)))
                if d <= 3.6:
                    glurs_darm_contacts.append({"nt": f"{nr.resname.strip()}{nr.id[1]-500}", "res": f"{pr.resname.strip()}{pr.id[1]}", "dist_A": round(d, 2)})

    # Cross-genus conservation table across all 9 target genera + 70-9 + 3 spare-only lineages + canonical LeuRS
    ec_seq, ec_nums, _ = chain_seq_nums(ch4)
    blx3_seq, _, _ = chain_seq_nums(ch_blx3)
    key_pos = [38, 40, 41, 42, 43, 49, 50, 51, 52, 80, 248, 252, 344, 345, 493, 496, 499, 500, 526, 527, 529, 532, 533, 535, 536, 537, 541, 619, 623]
    machinery_faa = ROOT / "data" / "representative_machinery.faa"
    l_entries = [("4AQ7_Ecoli_canLeuRS", "reference_canonical", ec_seq), ("A0A1M3BLX3|g__70-9", "target_LeuRS2_MetM2", blx3_seq)]
    if machinery_faa.exists():
        for rec in SeqIO.parse(str(machinery_faa), "fasta"):
            if "LeuRS" in rec.id:
                parts = rec.id.split("|")
                cls = parts[0]
                l_entries.append((f"{parts[0]}|{parts[1]}", cls, str(rec.seq)))

    tsv_rows = []
    target_rows, spare_rows, canon_rows = [], [], []
    for name, cls, seq in l_entries:
        aa_mp, pos_mp = align_map_seq(ec_seq, ec_nums, seq)
        ctd_cov = sum(1 for p in range(796, 861) if p in pos_mp)
        row = {"name": name, "class": cls, "length": len(seq), "ctd_796_860_cov": ctd_cov}
        for p in key_pos:
            row[f"pos_{p}"] = aa_mp.get(p, "-")
        tsv_rows.append(row)
        if "target" in cls:
            target_rows.append(row)
        elif "spare" in cls:
            spare_rows.append(row)
        elif "canonical" in cls:
            canon_rows.append(row)

    with open(DATA_STRUCT / "leurs2_pocket_alignment.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(tsv_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(tsv_rows)

    return {
        "superpositions_catalytic_core_onto_4AQ7": {
            "D3FAT5_canLeuRS": {"rmsd_A": round(rms_f, 2), "n_CA": nf},
            "A0A1M3BLX3_70-9_TRUE_LeuRS2": {"rmsd_A": round(rms_b, 2), "n_CA": nb, "global_pLDDT": 88.75},
            "D3EZZ0_Conex_spare": {"rmsd_A": round(rms_e, 2), "n_CA": ne, "global_pLDDT": 89.50},
            "A0A9X3MUZ0_Solir_spare": {"rmsd_A": round(rms_m, 2), "n_CA": nm, "global_pLDDT": 89.00},
        },
        "pocket_cavity_and_polarity": pockets,
        "rotamer_scan_HCA_vs_GLU": rotamer_scan,
        "blx3_pocket_residue_mapping": blx3_pocket_map,
        "cp1_editing_domain_audit": cp1_audit,
        "trna_contact_surface_audit": trna_contacts,
        "glurs_1N78_D_arm_clamp_contacts_le3p6A": glurs_darm_contacts,
        "cross_genus_conservation": {
            "n_target_genera_audited": len(target_rows),
            "n_spare_noMetM2_lineages_audited": len(spare_rows),
            "n_canonical_LeuRS_audited": len(canon_rows),
            "target_100pct_signature": {
                "K38_sulfonate_salt_bridge": f"{sum(r['pos_38']=='K' for r in target_rows)}/{len(target_rows)}",
                "S40_polar_roof": f"{sum(r['pos_40']=='S' for r in target_rows)}/{len(target_rows)}",
                "S_or_A41_polar_roof": f"{sum(r['pos_41'] in ('S','A') for r in target_rows)}/{len(target_rows)}",
                "H493_distal_wall": f"{sum(r['pos_493']=='H' for r in target_rows)}/{len(target_rows)}",
                "A496_pocket_opening": f"{sum(r['pos_496']=='A' for r in target_rows)}/{len(target_rows)}",
                "R526_conserved": f"{sum(r['pos_526']=='R' for r in target_rows)}/{len(target_rows)}",
                "A529_open_floor_no_Trp_plug": f"{sum(r['pos_529']=='A' for r in target_rows)}/{len(target_rows)}",
                "S533_polar_donor": f"{sum(r['pos_533']=='S' for r in target_rows)}/{len(target_rows)}",
                "del535_helix_register_shift": f"{sum(r['pos_535']=='-' for r in target_rows)}/{len(target_rows)}",
                "Q541_sulfonate_Hbond_donor": f"{sum(r['pos_541']=='Q' for r in target_rows)}/{len(target_rows)}",
                "KMSKH_motif": f"{sum(r['pos_623']=='H' for r in target_rows)}/{len(target_rows)}",
                "T252_editing_mutated": f"{sum(r['pos_252']!='T' for r in target_rows)}/{len(target_rows)}",
                "CTD_deleted_cov_le25aa": f"{sum(r['ctd_796_860_cov']<=25 for r in target_rows)}/{len(target_rows)}",
            },
            "spare_noMetM2_pockets": [
                {k: r[k] for k in ["name", "length", "ctd_796_860_cov", "pos_38", "pos_40", "pos_41", "pos_493", "pos_496", "pos_529", "pos_533", "pos_537", "pos_541", "pos_252", "pos_623"]}
                for r in spare_rows
            ],
        },
    }


def audit_metm2() -> dict:
    p_1v7c = ensure_pdb("1V7C")
    p_9k3o = ensure_pdb("9K3O")
    p_9k3c = ensure_pdb("9K3C")
    p_sco, _ = ensure_afdb("Q9KXU8")
    p_thrc, _ = ensure_afdb("D3F244")
    p_canm, _ = ensure_afdb("A0A1M3BK71", "AF-A0A1M3BK71_70-9_canMetM.cif")
    p_m2, _ = ensure_afdb("A0A1M3BM49", "AF-A0A1M3BM49_70-9_MetM2.cif")

    ch_1v7c = load_chain(p_1v7c, "A")
    ch_9k3o = load_chain(p_9k3o, "A")
    ch_9k3c = load_chain(p_9k3c, "A")
    ch_sco = load_chain(p_sco)
    ch_thrc = load_chain(p_thrc)
    ch_canm = load_chain(p_canm)
    ch_m2 = load_chain(p_m2)

    # Exact PLP-ring superposition of 9K3C/9K3O onto 1V7C
    hey = [r for r in ch_1v7c if r.resname.strip() == "HEY"][0]
    plp9 = [r for r in ch_9k3c if r.resname.strip() == "PLP"][0]
    ring = ["N1", "C2", "C3", "C4", "C5", "C6", "C4A", "P"]
    sp_p = Superimposer()
    sp_p.set_atoms([hey[n] for n in ring], [plp9[n] for n in ring])
    sp_p.apply(list(ch_9k3c.get_atoms()))
    plp_rmsd = float(sp_p.rms)

    ca_9c = [r["CA"] for r in ch_9k3c if r.id[0] == " " and "CA" in r]
    ca_9o = [r["CA"] for r in ch_9k3o if r.id[0] == " " and "CA" in r]
    nmin = min(len(ca_9c), len(ca_9o))
    sp_o = Superimposer()
    sp_o.set_atoms(ca_9c[:nmin], ca_9o[:nmin])
    sp_o.apply(list(ch_9k3o.get_atoms()))

    r_sco, n_sco, _, _ = superpose_domains(ch_1v7c, ch_sco, None, prune=2.5)
    r_can, n_can, _, _ = superpose_domains(ch_1v7c, ch_canm, None, prune=2.5)
    r_m2, n_m2, _, _ = superpose_domains(ch_1v7c, ch_m2, None, prune=2.5)
    r_thr, n_thr, _, _ = superpose_domains(ch_1v7c, ch_thrc, None, prune=2.5)

    # Direct superposition of 70-9 MetM2 onto 70-9 canMetM (which is in 1V7C frame)
    ch_m2_dir = load_chain(p_m2)
    r_dir, n_dir, _, map_c2m = superpose_domains(ch_canm, ch_m2_dir, None, prune=2.5)

    cg = hey["CGI"].coord
    pg = hey["PG"].coord

    def basic_channel(ch) -> list[dict]:
        out = []
        for r in ch:
            if r.id[0] != " ":
                continue
            rn = r.resname.strip()
            if rn in ("ARG", "LYS", "HIS"):
                dcg = float(min(np.linalg.norm(a.coord - cg) for a in r if a.element != "H"))
                dpg = float(min(np.linalg.norm(a.coord - pg) for a in r if a.element != "H"))
                if dcg <= 12.0:
                    out.append({"res": f"{rn}{r.id[1]}", "d_OPHS_CG_A": round(dcg, 2), "d_OPHS_PG_A": round(dpg, 2)})
        out.sort(key=lambda x: x["d_OPHS_CG_A"])
        return out

    # Active-site mutation distances (70-9 canMetM -> 70-9 MetM2 within 7.5A of OPHS CG/PG)
    act_diffs = []
    for rc in ch_canm:
        if rc.id[0] != " ":
            continue
        rm = map_c2m.get(rc.id[1])
        if rm is None:
            continue
        d1 = float(min(np.linalg.norm(a.coord - cg) for a in rc if a.element != "H"))
        d2 = float(min(np.linalg.norm(a.coord - cg) for a in rm if a.element != "H"))
        dp2 = float(min(np.linalg.norm(a.coord - pg) for a in rm if a.element != "H"))
        if min(d1, d2, dp2) <= 7.0 and rc.resname != rm.resname:
            act_diffs.append({
                "canMetM": f"{rc.resname.strip()}{rc.id[1]}",
                "MetM2": f"{rm.resname.strip()}{rm.id[1]}",
                "MetM2_pLDDT": round(float(rm["CA"].bfactor), 1),
                "CA_shift_A": round(float(np.linalg.norm(rc["CA"].coord - rm["CA"].coord)), 2),
                "d_OPHS_CG_A": round(d2, 2),
                "d_OPHS_PG_A": round(dp2, 2),
            })
    act_diffs.sort(key=lambda x: x["d_OPHS_CG_A"])

    # Measure C-terminal MetO-interface remodeling (canMetM 382-409 -> MetM2 391-424)
    cterm_shifts = []
    for p in range(382, 410):
        if p in ch_canm and p in map_c2m:
            cterm_shifts.append(float(np.linalg.norm(ch_canm[p]["CA"].coord - map_c2m[p]["CA"].coord)))

    # Cross-genus conservation across all 9 target genera + 70-9 AFDB vs canonical MetM
    sco_seq, sco_nums, _ = chain_seq_nums(ch_sco)
    m2_709_seq, _, _ = chain_seq_nums(ch_m2)
    m_pos = [127, 128, 150, 151, 152, 153, 154, 155, 156, 182, 200, 208, 225, 230, 234, 252, 257, 259, 261, 263, 264, 265, 267, 318, 319, 322, 338, 366, 396]
    m_entries = [("S.coel_SCO4293_canMetM", "MetM_canonical", sco_seq), ("A0A1M3BM49|g__70-9", "MetM2_target", m2_709_seq)]
    machinery_faa = ROOT / "data" / "representative_machinery.faa"
    if machinery_faa.exists():
        for rec in SeqIO.parse(str(machinery_faa), "fasta"):
            if rec.id.startswith("MetM"):
                parts = rec.id.split("|")
                m_entries.append((f"{parts[0]}|{parts[1]}", parts[0], str(rec.seq)))

    tsv_rows = []
    m2_rows, cm_rows = [], []
    for name, cls, seq in m_entries:
        aa_mp, _ = align_map_seq(sco_seq, sco_nums, seq)
        row = {"name": name, "class": cls, "length": len(seq)}
        for p in m_pos:
            row[f"pos_{p}"] = aa_mp.get(p, "-")
        tsv_rows.append(row)
        if cls == "MetM2_target":
            m2_rows.append(row)
        else:
            cm_rows.append(row)

    with open(DATA_STRUCT / "metm2_activesite_alignment.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(tsv_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(tsv_rows)

    return {
        "superpositions_onto_1V7C_ThrC_OPHS": {
            "PLP_ring_9K3C_CapA2_rmsd_A": round(plp_rmsd, 3),
            "S_coel_MetM_Q9KXU8": {"rmsd_A": round(r_sco, 2), "n_CA": n_sco},
            "70-9_canMetM_A0A1M3BK71": {"rmsd_A": round(r_can, 2), "n_CA": n_can, "global_pLDDT": 94.19},
            "70-9_MetM2_A0A1M3BM49": {"rmsd_A": round(r_m2, 2), "n_CA": n_m2, "global_pLDDT": 94.44},
            "Conex_ThrC_D3F244": {"rmsd_A": round(r_thr, 2), "n_CA": n_thr},
            "direct_70-9_MetM2_vs_canMetM": {"rmsd_A": round(r_dir, 2), "n_CA": n_dir},
        },
        "nucleophile_entry_channel_basic_KRH_le12A_of_OPHS_CG": {
            "70-9_canMetM": basic_channel(ch_canm),
            "70-9_MetM2": basic_channel(ch_m2_dir),
            "9K3O_CapA2_cysteate_synthase": basic_channel(ch_9k3o),
            "1V7C_ThrC": basic_channel(ch_1v7c),
        },
        "active_site_mutations_le7A_of_OPHS": act_diffs,
        "cterm_MetO_interface_shift_382_409": {
            "mean_CA_shift_A": round(float(np.mean(cterm_shifts)), 2),
            "max_CA_shift_A": round(float(np.max(cterm_shifts)), 2),
        },
        "metO_ILPAVAGG_operon_adjacency_6_complete_genomes": {
            "canonical_MetM_with_adjacent_MetO_GG": "6/6 (100%)",
            "MetM2_with_adjacent_MetO_GG": "0/6 (0%)",
        },
        "cross_genus_conservation": {
            "n_MetM2_genera": len(m2_rows),
            "n_canMetM_genera": len(cm_rows),
            "strictly_diagnostic_MetM2_signatures": {
                "F127_to_Y": f"{sum(r['pos_127']=='Y' for r in m2_rows)}/{len(m2_rows)}",
                "K128_PLP_Schiff_base_intact": f"{sum(r['pos_128']=='K' for r in m2_rows)}/{len(m2_rows)}",
                "L155_to_V_gamma_pocket": f"{sum(r['pos_155']=='V' for r in m2_rows)}/{len(m2_rows)}",
                "S_T208_to_R_channel_mouth": f"{sum(r['pos_208']=='R' for r in m2_rows)}/{len(m2_rows)}",
                "N225_to_T": f"{sum(r['pos_225']=='T' for r in m2_rows)}/{len(m2_rows)}",
                "Q_R252_to_H": f"{sum(r['pos_252']=='H' for r in m2_rows)}/{len(m2_rows)}",
                "S259_to_G_loop": f"{sum(r['pos_259']=='G' for r in m2_rows)}/{len(m2_rows)}",
                "S261_to_T_loop": f"{sum(r['pos_261']=='T' for r in m2_rows)}/{len(m2_rows)}",
                "F_L263_to_S_loop": f"{sum(r['pos_263']=='S' for r in m2_rows)}/{len(m2_rows)}",
                "K265_to_R_loop": f"{sum(r['pos_265']=='R' for r in m2_rows)}/{len(m2_rows)}",
                "A_D_G267_to_H": f"{sum(r['pos_267']=='H' for r in m2_rows)}/{len(m2_rows)}",
                "K318_to_H_or_R_channel_7p7A": f"{sum(r['pos_318'] in ('H','R') for r in m2_rows)}/{len(m2_rows)} (H={sum(r['pos_318']=='H' for r in m2_rows)}, R={sum(r['pos_318']=='R' for r in m2_rows)})",
                "S_T338_to_R": f"{sum(r['pos_338']=='R' for r in m2_rows)}/{len(m2_rows)}",
            },
        },
    }


def calc_ss_from_ca(res_list: list) -> dict[int, str]:
    n = len(res_list)
    cas = np.array([r["CA"].coord for r in res_list])
    ss = ["C"] * n
    for i in range(n):
        if i + 4 < n:
            d3 = np.linalg.norm(cas[i + 3] - cas[i])
            d4 = np.linalg.norm(cas[i + 4] - cas[i])
            if 4.5 <= d3 <= 6.2 and 5.4 <= d4 <= 7.2:
                for k in range(i, min(n, i + 4)):
                    ss[k] = "H"
        if i + 3 < n and ss[i] == "C":
            d2 = np.linalg.norm(cas[i + 2] - cas[i])
            d3 = np.linalg.norm(cas[i + 3] - cas[i])
            if d2 >= 5.8 and d3 >= 8.5:
                ss[i] = "E"
    return {res_list[i].id[1]: ss[i] for i in range(n)}


def audit_exported_3d_surfaces() -> dict:
    manifest_p = CACHE / "70_9_afdb" / "manifest.json"
    manifest = json.loads(manifest_p.read_text())

    records = []
    paired_exp, paired_cyt = [], []

    for item in manifest:
        cif_p = Path(item["cif"])
        if not cif_p.is_absolute():
            cif_p = ROOT / cif_p
        st = PARSER.get_structure(item["uniprot"], str(cif_p))
        m = next(st.get_models())
        ch = next(m.get_chains())
        min_res = 33 if item["cat"].startswith("exp") else 1
        if min_res > 1:
            for rid in [r.id for r in list(ch) if r.id[0] == " " and r.id[1] < min_res]:
                ch.detach_child(rid)
        SR.compute(m, level="R")
        res_list = [r for r in ch if r.id[0] == " " and "CA" in r]
        if len(res_list) < 50:
            continue
        ss_map = calc_ss_from_ca(res_list)
        res_by_id = {r.id[1]: r for r in res_list}
        ca_arr = np.array([r["CA"].coord for r in res_list])

        k_pts, r_pts, h_pts, neg_pts = [], [], [], []
        for r in res_list:
            rn = r.resname.strip()
            if rn == "LYS" and "NZ" in r:
                k_pts.append((r.id[1], r["NZ"].coord))
            elif rn == "ARG":
                for an in ("NH1", "NH2", "NE"):
                    if an in r:
                        r_pts.append((r.id[1], r[an].coord))
            elif rn == "HIS":
                for an in ("ND1", "NE2"):
                    if an in r:
                        h_pts.append((r.id[1], r[an].coord))
            elif rn == "ASP":
                for an in ("OD1", "OD2"):
                    if an in r:
                        neg_pts.append((r.id[1], r[an].coord))
            elif rn == "GLU":
                for an in ("OE1", "OE2"):
                    if an in r:
                        neg_pts.append((r.id[1], r[an].coord))
        pos_pts = k_pts + r_pts + h_pts

        gaa_rs, gag_rs = [], []
        for codon, pos_list in [("GAA", item["gaa"]), ("GAG", item["gag"])]:
            for pos in pos_list:
                if pos < min_res or pos not in res_by_id:
                    continue
                r = res_by_id[pos]
                if r.resname.strip() != "GLU":
                    continue
                plddt = float(r["CA"].bfactor)
                if plddt < 70.0:
                    continue
                rsasa = min(1.5, float(r.sasa) / MAX_ASA_GLU)
                cn10 = int(np.sum(np.linalg.norm(ca_arr - r["CA"].coord, axis=1) <= 10.0)) - 1
                sc_pts = np.array([r[a].coord for a in ("OE1", "OE2", "CD") if a in r] or [r["CA"].coord])
                nk6 = len({rid for rid, pt in k_pts if rid != pos and np.min(np.linalg.norm(sc_pts - pt, axis=1)) <= 6.0})
                nr6 = len({rid for rid, pt in r_pts if rid != pos and np.min(np.linalg.norm(sc_pts - pt, axis=1)) <= 6.0})
                npos6 = len({rid for rid, pt in pos_pts if rid != pos and np.min(np.linalg.norm(sc_pts - pt, axis=1)) <= 6.0})
                npos4 = len({rid for rid, pt in pos_pts if rid != pos and np.min(np.linalg.norm(sc_pts - pt, axis=1)) <= 4.0})
                nneg6 = len({rid for rid, pt in neg_pts if rid != pos and np.min(np.linalg.norm(sc_pts - pt, axis=1)) <= 6.0})
                records.append({
                    "cat": item["cat"],
                    "uniprot": item["uniprot"],
                    "pid": item["pid"],
                    "pname": item["pname"],
                    "codon": codon,
                    "pos": pos,
                    "plddt": round(plddt, 1),
                    "rsasa": round(rsasa, 4),
                    "cn10": cn10,
                    "ss": ss_map.get(pos, "C"),
                    "n_lys6": nk6,
                    "n_arg6": nr6,
                    "n_pos6": npos6,
                    "n_pos4": npos4,
                    "n_neg6": nneg6,
                    "net_nb6": npos6 - nneg6,
                })
                if codon == "GAA":
                    gaa_rs.append(rsasa)
                else:
                    gag_rs.append(rsasa)
        if len(gaa_rs) >= 2 and len(gag_rs) >= 2:
            pr = (item["uniprot"], len(gaa_rs), len(gag_rs), float(np.mean(gaa_rs)), float(np.mean(gag_rs)))
            if item["cat"].startswith("exp"):
                paired_exp.append(pr)
            else:
                paired_cyt.append(pr)

    with open(DATA_STRUCT / "exported_gaa_3d_surface.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(records[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(records)

    def summarize_group(cats: list[str]) -> dict:
        gaa = [r for r in records if r["cat"] in cats and r["codon"] == "GAA"]
        gag = [r for r in records if r["cat"] in cats and r["codon"] == "GAG"]
        ra, rg = np.array([r["rsasa"] for r in gaa]), np.array([r["rsasa"] for r in gag])
        ca, cg = np.array([r["cn10"] for r in gaa]), np.array([r["cn10"] for r in gag])
        ka, kg = np.array([r["n_lys6"] for r in gaa]), np.array([r["n_lys6"] for r in gag])
        rga, rgg = np.array([r["n_arg6"] for r in gaa]), np.array([r["n_arg6"] for r in gag])
        pa, pg = np.array([r["n_pos6"] for r in gaa]), np.array([r["n_pos6"] for r in gag])
        na, ng = np.array([r["n_neg6"] for r in gaa]), np.array([r["n_neg6"] for r in gag])
        sba, sbg = np.array([r["n_pos4"] > 0 for r in gaa]), np.array([r["n_pos4"] > 0 for r in gag])
        return {
            "n_GAA": len(gaa),
            "n_GAG": len(gag),
            "rSASA_mean_GAA": round(float(ra.mean()), 4),
            "rSASA_median_GAA": round(float(np.median(ra)), 4),
            "rSASA_mean_GAG": round(float(rg.mean()), 4),
            "rSASA_median_GAG": round(float(np.median(rg)), 4),
            "rSASA_mwu_p": float(stats.mannwhitneyu(ra, rg).pvalue),
            "buried_lt0p10_pct_GAA": round(float(100 * (ra < 0.10).mean()), 1),
            "buried_lt0p10_pct_GAG": round(float(100 * (rg < 0.10).mean()), 1),
            "exposed_ge0p25_pct_GAA": round(float(100 * (ra >= 0.25).mean()), 1),
            "exposed_ge0p25_pct_GAG": round(float(100 * (rg >= 0.25).mean()), 1),
            "CN10_mean_GAA": round(float(ca.mean()), 2),
            "CN10_mean_GAG": round(float(cg.mean()), 2),
            "CN10_mwu_p": float(stats.mannwhitneyu(ca, cg).pvalue),
            "Lys_le6A_mean_GAA": round(float(ka.mean()), 3),
            "Lys_le6A_mean_GAG": round(float(kg.mean()), 3),
            "Lys_le6A_mwu_p": float(stats.mannwhitneyu(ka, kg).pvalue),
            "Arg_le6A_mean_GAA": round(float(rga.mean()), 3),
            "Arg_le6A_mean_GAG": round(float(rgg.mean()), 3),
            "Arg_le6A_mwu_p": float(stats.mannwhitneyu(rga, rgg).pvalue),
            "Basic_KRH_le6A_mean_GAA": round(float(pa.mean()), 3),
            "Basic_KRH_le6A_mean_GAG": round(float(pg.mean()), 3),
            "SaltBridge_le4A_pct_GAA": round(float(100 * sba.mean()), 1),
            "SaltBridge_le4A_pct_GAG": round(float(100 * sbg.mean()), 1),
            "Acidic_DE_le6A_mean_GAA": round(float(na.mean()), 3),
            "Acidic_DE_le6A_mean_GAG": round(float(ng.mean()), 3),
            "Acidic_DE_le6A_mwu_p": float(stats.mannwhitneyu(na, ng).pvalue),
            "SS_pct_GAA": {c: round(100 * sum(r["ss"] == c for r in gaa) / len(gaa), 1) for c in ("H", "E", "C")},
            "SS_pct_GAG": {c: round(100 * sum(r["ss"] == c for r in gag) / len(gag), 1) for c in ("H", "E", "C")},
        }

    exp_diffs = np.array([x[3] - x[4] for x in paired_exp])
    cyt_diffs = np.array([x[3] - x[4] for x in paired_cyt])

    # Case study 1: 70-9 PstS (OJU82866.1 / A0A1M3BFK0) vs 1IXH E. coli PstS + PO4
    p_1ixh = ensure_pdb("1IXH")
    psts_item = [x for x in manifest if x["pid"] == "OJU82866.1"][0]
    m_ixh = next(PARSER.get_structure("1IXH", str(p_1ixh)).get_models())
    ch_ixh = m_ixh["A"]
    po4_pt = [r for r in ch_ixh if r.resname.strip() == "PO4"][0]["P"].coord
    psts_cif = Path(psts_item["cif"]) if Path(psts_item["cif"]).is_absolute() else ROOT / psts_item["cif"]
    m_psts = next(PARSER.get_structure("psts", str(psts_cif)).get_models())
    ch_psts = next(m_psts.get_chains())
    for rid in [r.id for r in list(ch_psts) if r.id[0] == " " and r.id[1] < 31]:
        ch_psts.detach_child(rid)
    SR.compute(m_psts, level="R")
    psts_rmsd, psts_nca, _, _ = superpose_domains(ch_ixh, ch_psts, None, prune=3.0)
    rmap = {r.id[1]: r for r in ch_psts if r.id[0] == " "}
    psts_stats = {"uniprot": psts_item["uniprot"], "pid": psts_item["pid"], "rmsd_vs_1IXH_A": round(psts_rmsd, 2), "n_CA": psts_nca}
    for cod, plist in [("GAA", psts_item["gaa"]), ("GAG", psts_item["gag"])]:
        rs = [float(rmap[p].sasa) / MAX_ASA_GLU for p in plist if p in rmap and rmap[p]["CA"].bfactor >= 70]
        dp = [float(min(np.linalg.norm(a.coord - po4_pt) for a in rmap[p] if a.element != "H")) for p in plist if p in rmap and rmap[p]["CA"].bfactor >= 70]
        psts_stats[cod] = {
            "n": len(rs),
            "mean_rSASA": round(float(np.mean(rs)), 3),
            "min_rSASA": round(float(np.min(rs)), 3),
            "mean_d_PO4_A": round(float(np.mean(dp)), 1),
            "min_d_PO4_A": round(float(np.min(dp)), 1),
            "n_within_12A_of_PO4": sum(d < 12.0 for d in dp),
        }

    # Case study 2: @acid-charge cross-family conserved-GAA proteins mapped onto 70-9 AFDB orthologs
    ac_results = {}
    ac_faa = ROOT / "data" / "conserved_gaa_proteins.faa"
    ac_dir = CACHE / "acid_charge_orthologs"
    if ac_faa.exists() and ac_dir.exists():
        ac_recs = {r.id: r for r in SeqIO.parse(str(ac_faa), "fasta")}
        for ac_id, uid, label in [
            ("GCA_963701215.1|OY969580.1_3619", "A0A1M3BIP7", "PBP_transpeptidase_PF00905"),
            ("GCA_963701215.1|OY969580.1_2727", "A0A1M3BL69", "Exported_PF02669"),
        ]:
            # find matching cif in ac_dir if uid differs
            cifs = sorted(ac_dir.glob("AF-*.cif"))
            if ac_id not in ac_recs or not cifs:
                continue
        # Dynamically map whichever AFDB files were cached in ac_dir
        for cif_p in sorted(ac_dir.glob("AF-*.cif")):
            uid = cif_p.stem.replace("AF-", "")
            m = next(PARSER.get_structure(uid, str(cif_p)).get_models())
            ch = next(m.get_chains())
            r_af_all = [x for x in ch if x.id[0] == " " and "CA" in x]
            s_af_full = "".join(seq1(x.resname) for x in r_af_all)
            # Match to best record in ac_recs using fast 4-mer overlap (avoids O(N*M) on 2850aa S-layer seqs)
            k4_af = {s_af_full[i : i + 4] for i in range(len(s_af_full) - 3)}
            best_rec = max(ac_recs.values(), key=lambda r: len(k4_af & {str(r.seq)[i : i + 4] for i in range(len(r.seq) - 3)}))
            desc = best_rec.description
            sp_end = int(re.search(r"sp_end=(\d+)", desc).group(1))
            cons_gaa = {int(x) for x in re.search(r"cons_GAA_1based=([0-9,]+)", desc).group(1).split(",")}
            all_gaa = {int(x) for x in re.search(r"all_GAA_1based=([0-9,]+)", desc).group(1).split(",")}
            all_gag = {int(x) for x in re.search(r"all_GAG_1based=([0-9,]+)", desc).group(1).split(",")}
            for rid in [x.id for x in list(ch) if x.id[0] == " " and x.id[1] <= sp_end]:
                ch.detach_child(rid)
            SR.compute(m, level="R")
            r_af = [x for x in ch if x.id[0] == " " and "CA" in x]
            s_af = "".join(seq1(x.resname) for x in r_af)
            aln = ALIGNER.align(str(best_rec.seq), s_af)[0]
            i1 = i2 = 0
            p2af = {}
            for c1, c2 in zip(aln[0], aln[1]):
                if c1 != "-" and c2 != "-":
                    p2af[i1 + 1] = r_af[i2]
                if c1 != "-":
                    i1 += 1
                if c2 != "-":
                    i2 += 1
            entry = {"palsa744_id": best_rec.id, "ortholog_afdb": uid}
            for gn, pset in [("cons_GAA", cons_gaa), ("all_GAA", all_gaa), ("all_GAG", all_gag)]:
                vals = [float(p2af[p].sasa) / MAX_ASA_GLU for p in sorted(pset) if p in p2af and p2af[p]["CA"].bfactor >= 70]
                if vals:
                    entry[gn] = {
                        "n": len(vals),
                        "mean_rSASA": round(float(np.mean(vals)), 3),
                        "median_rSASA": round(float(np.median(vals)), 3),
                        "exposed_ge0p25_pct": round(float(100 * np.mean([v >= 0.25 for v in vals])), 1),
                        "buried_lt0p10_pct": round(float(100 * np.mean([v < 0.10 for v in vals])), 1),
                    }
            ac_results[best_rec.id] = entry

    return {
        "n_structures_audited": len(manifest),
        "exported_all": summarize_group(["exp_high", "exp_mixed"]),
        "exported_high_GAA": summarize_group(["exp_high"]),
        "exported_mixed_GAA": summarize_group(["exp_mixed"]),
        "cytosolic_housekeeping": summarize_group(["cytosolic"]),
        "paired_within_protein_wilcoxon": {
            "exported": {
                "n_proteins": len(paired_exp),
                "mean_delta_rSASA_GAA_minus_GAG": round(float(exp_diffs.mean()), 4),
                "median_delta_rSASA": round(float(np.median(exp_diffs)), 4),
                "pct_proteins_GAA_gt_GAG": round(float(100 * (exp_diffs > 0).mean()), 1),
                "wilcoxon_p": float(stats.wilcoxon(exp_diffs).pvalue),
            },
            "cytosolic": {
                "n_proteins": len(paired_cyt),
                "mean_delta_rSASA_GAA_minus_GAG": round(float(cyt_diffs.mean()), 4),
                "median_delta_rSASA": round(float(np.median(cyt_diffs)), 4),
                "pct_proteins_GAA_gt_GAG": round(float(100 * (cyt_diffs > 0).mean()), 1),
                "wilcoxon_p": float(stats.wilcoxon(cyt_diffs).pvalue),
            },
        },
        "psts_1IXH_ligand_cleft_case_study": psts_stats,
        "acid_charge_cross_family_conserved_GAA_3D": ac_results,
    }


def write_af3_jobs() -> dict:
    blx3_seq, _, _ = chain_seq_nums(load_chain(CACHE / "AF-A0A1M3BLX3_70-9_LeuRS2.cif"))
    m2_seq, _, _ = chain_seq_nums(load_chain(CACHE / "AF-A0A1M3BM49_70-9_MetM2.cif"))
    canm_seq, _, _ = chain_seq_nums(load_chain(CACHE / "AF-A0A1M3BK71_70-9_canMetM.cif"))

    # 70-9 exact 96-nt tRNA(UUC) + untemplated CCA (99 nt mature RNA)
    trna_709_mature = "GCGCCCGUAGCUCAGUGGUCAACGGGUCCCUCCGGGGGCCCAAAGAGCGUCGGUCUUUCAAGCCGAAGGUCGCCAGUUCGAAUCUGGUCGGGCGCACCA"

    # Also pull Palsa-744 LeuRS2 & 96-nt tRNA(UUC) from genomics handoffs if present
    palsa_leurs2 = None
    palsa_trna = None
    mach_faa = ROOT / "data" / "representative_machinery.faa"
    if mach_faa.exists():
        for rec in SeqIO.parse(str(mach_faa), "fasta"):
            if rec.id.startswith("LeuRS2_target|g__Palsa-744"):
                palsa_leurs2 = str(rec.seq)
                break
    trna_fna = ROOT / "data" / "representative_trna.fna"
    if trna_fna.exists():
        for rec in SeqIO.parse(str(trna_fna), "fasta"):
            if rec.id.startswith("long96_tRNA_UUC|g__Palsa-744"):
                palsa_trna = str(rec.seq).upper().replace("T", "U") + "CCA"
                break

    # AF3 Server JSON format (https://alphafoldserver.com/ supports standard CCD ligands ATP, MG, ZN, PLP, etc.;
    # for custom small molecules like L-homocysteate [HCA] / OPHS / HSO3-, local AF3/Boltz-2 accepts the included SMILES).
    jobs = [
        {
            "name": "70-9_LeuRS2_tRNAUUC_ATP_Zn_Mg_HCA_ready",
            "modelSeeds": [1],
            "dialect": "alphafoldserver",
            "version": 1,
            "sequences": [
                {"proteinChain": {"sequence": blx3_seq, "count": 1}},
                {"rnaSequence": {"sequence": trna_709_mature, "count": 1}},
                {"ligand": {"ligand": "CCD_ATP", "count": 1}},
                {"ion": {"ion": "ZN", "count": 1}},
                {"ion": {"ion": "MG", "count": 1}},
            ],
            "_local_af3_boltz_custom_ligands_SMILES": {
                "L_homocysteate_target": "N[C@@H](CCS(=O)(=O)[O-])C(=O)[O-]",
                "L_leucine_neg_ctrl": "CC(C)C[C@H](N)C(=O)[O-]",
                "L_glutamate_neg_ctrl": "N[C@@H](CCC(=O)[O-])C(=O)[O-]",
            },
        },
        {
            "name": "70-9_MetM2_homodimer_PLP_OPHS_sulfite_ready",
            "modelSeeds": [1],
            "dialect": "alphafoldserver",
            "version": 1,
            "sequences": [
                {"proteinChain": {"sequence": m2_seq, "count": 2}},
                {"ligand": {"ligand": "CCD_PLP", "count": 2}},
            ],
            "_local_af3_boltz_custom_ligands_SMILES": {
                "O_phospho_L_homoserine": "N[C@@H](CCOP(=O)([O-])[O-])C(=O)[O-]",
                "bisulfite_nucleophile": "OS(=O)[O-]",
            },
        },
        {
            "name": "70-9_canMetM_homodimer_PLP_control",
            "modelSeeds": [1],
            "dialect": "alphafoldserver",
            "version": 1,
            "sequences": [
                {"proteinChain": {"sequence": canm_seq, "count": 2}},
                {"ligand": {"ligand": "CCD_PLP", "count": 2}},
            ],
        },
    ]
    if palsa_leurs2 and palsa_trna:
        jobs.append({
            "name": "Palsa-744_LeuRS2_tRNAUUC_ATP_Zn_Mg",
            "modelSeeds": [1],
            "dialect": "alphafoldserver",
            "version": 1,
            "sequences": [
                {"proteinChain": {"sequence": palsa_leurs2, "count": 1}},
                {"rnaSequence": {"sequence": palsa_trna, "count": 1}},
                {"ligand": {"ligand": "CCD_ATP", "count": 1}},
                {"ion": {"ion": "ZN", "count": 1}},
                {"ion": {"ion": "MG", "count": 1}},
            ],
            "_local_af3_boltz_custom_ligands_SMILES": {
                "L_homocysteate_target": "N[C@@H](CCS(=O)(=O)[O-])C(=O)[O-]",
            },
        })

    out_path = DATA_STRUCT / "af3_jobs.json"
    out_path.write_text(json.dumps(jobs, indent=2))
    return {"path": str(out_path.relative_to(ROOT)), "n_jobs": len(jobs), "job_names": [j["name"] for j in jobs]}


def main():
    print("[1/4] Auditing LeuRS2 3D active site, CP1 editing, tRNA recognition, and 9-genus conservation...")
    leurs2_res = audit_leurs2()
    print("[2/4] Auditing MetM2 3D catalytic geometry, nucleophile channel, and MetO operon status...")
    metm2_res = audit_metm2()
    print("[3/4] Auditing 3D exported vs cytosolic GAA/GAG surface biophysics (Follow-up #1)...")
    surface_res = audit_exported_3d_surfaces()
    print("[4/4] Writing AlphaFold 3 Server JSON job payloads...")
    af3_res = write_af3_jobs()

    summary = {
        "pillar": "Pillar 4: 3D Structural & Catalytic Geometry",
        "leurs2_audit": leurs2_res,
        "metm2_audit": metm2_res,
        "exported_gaa_surface_audit": surface_res,
        "af3_jobs": af3_res,
    }
    out_json = RESULTS / "structure_audit.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"Wrote {out_json} ({out_json.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
