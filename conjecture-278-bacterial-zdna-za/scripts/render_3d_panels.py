#!/usr/bin/env python3
"""Render Nature-style, headless PyMOL ray-traced 3D structural panels for Conjecture #278:
  - Panel A (panel_a_zdna_interface_3d.png / .pse):
      Marinomonas fungiae ZorC Z-alpha-like domain (AFDB A0A0K6ILA5, res 502-571, vermilion)
      superposed on Human ADAR1 Z-alpha + Z-DNA (PDB 1QBJ, teal + indigo/slate Z-DNA),
      showing conserved N-Y-W triad vs electrostatic phosphate-ladder loss (K170->S542, R174->S546)
      and beta-wing truncation / cis-Pro192 loss (T191-P192-P193 vs D560-S561-E562-Y563-F564).
  - Panel B (panel_b_bacillota_nuclease_3d.png / .pse):
      Full-length 250-aa Bacillota "small nuclease-like" carrier (AFDB A0A3E5GQV8, Dorea formicigenerans)
      with N-terminal Z-alpha domain (res 1-65, vermilion) + C-terminal PD-(D/E)XK nuclease domain
      (res 66-250, teal) superposed on CRISPR ancillary nuclease Can2 + Mn2+ + ssDNA (PDB 8Q41,
      slate/indigo, 1.01 A 16-CA active-site RMSD; D158.OD2 at 2.28 A to Mn2+, K173.NZ at 3.63 A to Mn2+).
  - Panel C (panel_c_zorc_cryoem_3d.png / .pse):
      Cryo-EM structure of E. coli ZorC (PDB 8R68, 3.6 A, res 58-478, teal, highlighting E400/H443)
      superposed with M. fungiae ZorC (A0A0K6ILA5, C-term Za 502-571 vermilion) and
      P. paraeruginosa PA7 ZorC (A6VE71, C-term Za 588-662 indigo + 87-aa disordered linker),
      demonstrating modular C-terminal appendage outside the conserved ZorC core.

Stages all inputs in /tmp/c278_pymol_stage/ with relative filenames so ZERO local/user paths
appear inside saved .pse binary session files.

Run with:
  C278_CACHE=/tmp/c278_cache/struct python3 scripts/render_3d_panels.py
"""
import gzip
import json
import os
import shutil
import sys
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.Data.PDBData import protein_letters_3to1

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from _paths import FIG_DIR, get_cache_dir

CACHE = get_cache_dir()
PDB_DIR = os.path.join(CACHE, "pdb")
AFDB_DIR = os.path.join(CACHE, "afdb")
STAGE_DIR = "/tmp/c278_pymol_stage"

os.makedirs(FIG_DIR, exist_ok=True)
if os.path.exists(STAGE_DIR):
    shutil.rmtree(STAGE_DIR)
os.makedirs(STAGE_DIR, exist_ok=True)

# Stage all required structure files with clean relative names inside /tmp/
STAGE_MAP = {
    "1QBJ.cif.gz": os.path.join(PDB_DIR, "1QBJ.cif.gz"),
    "8Q41.cif.gz": os.path.join(PDB_DIR, "8Q41.cif.gz"),
    "8R68.cif.gz": os.path.join(PDB_DIR, "8R68.cif.gz"),
    "A0A0K6ILA5.cif": os.path.join(AFDB_DIR, "A0A0K6ILA5.cif"),
    "A0A3E5GQV8.cif": os.path.join(AFDB_DIR, "A0A3E5GQV8.cif"),
    "A6VE71.cif": os.path.join(AFDB_DIR, "A6VE71.cif"),
}
for rel, src in STAGE_MAP.items():
    if not os.path.exists(src):
        print(f"ERROR: missing staged input {src}")
        sys.exit(1)
    shutil.copy2(src, os.path.join(STAGE_DIR, rel))


def kabsch_4x4(P, Q):
    Pm, Qm = P.mean(axis=0), Q.mean(axis=0)
    U, S, Vt = np.linalg.svd((P - Pm).T @ (Q - Qm))
    R = Vt.T @ np.diag([1.0, 1.0, float(np.linalg.det(Vt.T @ U.T))]) @ U.T
    t = Qm - Pm @ R.T
    M = np.eye(4)
    M[:3, :3] = R
    M[:3, 3] = t
    return M


def get_ca_dict(path, chain_id=None):
    parser = MMCIFParser(QUIET=True)
    if path.endswith(".gz"):
        with gzip.open(path, "rt") as fh:
            st = parser.get_structure("S", fh)
    else:
        st = parser.get_structure("S", path)
    ch = st[0][chain_id] if chain_id else list(st[0])[0]
    return {r.id[1]: r["CA"].get_coord().astype(np.float64) for r in ch if r.id[0] == " " and "CA" in r}


# Switch CWD into clean /tmp/ stage BEFORE launching PyMOL so no local paths enter .pse!
os.chdir(STAGE_DIR)

import pymol  # type: ignore
pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()
from pymol import cmd  # type: ignore


def mean_xyz(sel):
    coords = []
    cmd.iterate_state(1, sel, "coords.append((x,y,z))", space={"coords": coords})
    if not coords:
        raise ValueError(f"Empty selection for mean_xyz: {sel}")
    return np.mean(coords, axis=0)


def setup_style():
    cmd.bg_color("white")
    cmd.set("orthoscopic", 1)
    cmd.set("depth_cue", 0)
    cmd.set("ray_shadows", 0)
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.set("ambient", 0.44)
    cmd.set("direct", 0.56)
    cmd.set("spec_reflect", 0.12)
    cmd.set("spec_power", 40)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("cartoon_tube_radius", 0.30)
    cmd.set("cartoon_nucleic_acid_mode", 4)
    cmd.set("cartoon_ring_mode", 3)
    cmd.set("cartoon_ring_transparency", 0.35)
    cmd.set("stick_radius", 0.16)
    cmd.set("dash_gap", 0.28)
    cmd.set("dash_length", 0.22)
    cmd.set("dash_radius", 0.065)
    cmd.set("dash_round_ends", 1)
    cmd.set("label_size", 0)
    cmd.set("float_labels", 0)
    cmd.set_color("fig_teal",      [10 / 255, 138 / 255, 118 / 255])
    cmd.set_color("fig_teal_lt",   [152 / 255, 208 / 255, 198 / 255])
    cmd.set_color("fig_vermilion", [200 / 255, 82 / 255, 40 / 255])
    cmd.set_color("fig_verm_lt",   [232 / 255, 164 / 255, 138 / 255])
    cmd.set_color("fig_indigo",    [76 / 255, 91 / 255, 140 / 255])
    cmd.set_color("fig_indigo_lt", [165 / 255, 176 / 255, 207 / 255])
    cmd.set_color("fig_charcoal",  [62 / 255, 70 / 255, 80 / 255])
    cmd.set_color("fig_slate",     [155 / 255, 165 / 255, 175 / 255])
    cmd.set_color("fig_gold",      [212 / 255, 154 / 255, 22 / 255])
    cmd.set_color("fig_dash",      [35 / 255, 35 / 255, 35 / 255])


def project_anchors(W, H, sel_map):
    view = cmd.get_view()
    rot = np.array(view[0:9]).reshape(3, 3)
    cam_pos = np.array(view[9:12])
    origin = np.array(view[12:15])
    fov = float(cmd.get("field_of_view"))
    half_h = abs(cam_pos[2]) * np.tan(np.deg2rad(fov / 2.0))
    half_w = half_h * (W / H)
    out = {}
    for k, sel in sel_map.items():
        p = mean_xyz(sel)
        pc = (p - origin) @ rot + cam_pos
        u = 0.5 + pc[0] / (2.0 * half_w)
        v = 0.5 + pc[1] / (2.0 * half_h)
        out[k] = [round(float(u), 4), round(float(v), 4)]
    return out


W, H = 1800, 1450
anchors_all = {}

# =========================================================================
# PANEL A: 1QBJ (Human ADAR1 Za + Z-DNA) vs Marinomonas ZorC Za (A0A0K6ILA5)
# =========================================================================
cmd.reinitialize()
setup_style()
cmd.load("1QBJ.cif.gz", "raw_qbj")
cmd.load("A0A0K6ILA5.cif", "raw_zorc")
assert cmd.count_atoms("raw_qbj") > 0 and cmd.count_atoms("raw_zorc") > 0

cmd.create("adar1", "raw_qbj and chain A and polymer.protein")
cmd.create("zdna",  "raw_qbj and (chain D or chain E) and polymer.nucleic")
cmd.create("zorc_za", "raw_zorc and resi 502-571 and polymer.protein")
cmd.delete("raw_qbj")
cmd.delete("raw_zorc")

# Exact superposition of ZorC Za onto ADAR1 Za (alpha1-alpha3 + beta3 core)
cmd.super("zorc_za and name CA", "adar1 and name CA")

# Orient cleanly: Protein on left (-X), Z-DNA duplex on right (+X), DNA helical axis along +Y!
c_prot = mean_xyz("adar1 and resi 140-196")
c_dna  = mean_xyz("zdna")
c_d_top = mean_xyz("zdna and chain D and resi 1-2")
c_d_bot = mean_xyz("zdna and chain D and resi 5-6")
center = 0.5 * (c_prot + c_dna)
x_ax = c_dna - c_prot; x_ax /= np.linalg.norm(x_ax)
y_raw = c_d_top - c_d_bot
y_ax = y_raw - np.dot(y_raw, x_ax) * x_ax; y_ax /= np.linalg.norm(y_ax)
z_ax = np.cross(x_ax, y_ax)
R_cam = np.vstack([x_ax, y_ax, z_ax])
M_cam = np.eye(4); M_cam[:3, :3] = R_cam; M_cam[:3, 3] = -R_cam @ center
cmd.transform_selection("all", M_cam.flatten().tolist(), homogenous=1)

cmd.hide("everything", "all")
cmd.show("cartoon", "adar1 or zorc_za or zdna")
cmd.show("sticks", "zdna and (name P+OP1+OP2+O5'+C5'+C4'+O4'+C3'+O3'+C2'+C1')")
cmd.set("stick_radius", 0.11, "zdna")

cmd.color("fig_teal_lt", "adar1")
cmd.color("fig_teal", "adar1 and resi 168-196")
cmd.set("cartoon_transparency", 0.35, "adar1 and not resi 168-196")
cmd.set("cartoon_transparency", 0.10, "adar1 and resi 168-196")

cmd.color("fig_verm_lt", "zorc_za")
cmd.color("fig_vermilion", "zorc_za and resi 540-567")
cmd.set("cartoon_transparency", 0.35, "zorc_za and not resi 540-567")
cmd.set("cartoon_transparency", 0.05, "zorc_za and resi 540-567")

cmd.color("fig_indigo_lt", "zdna")
cmd.color("fig_indigo", "zdna and chain D")
cmd.color("fig_gold", "zdna and name P")
cmd.util.cnc("zdna and name OP1+OP2+O5'+O3'")

# Highlight key interface sidechains:
# 1) Conserved N-Y-W triad (ADAR1 173,177,195 vs ZorC 545,549,565)
cmd.select("adar_triad", "adar1 and resi 173+177+195 and (sidechain or name CA)")
cmd.select("zorc_triad", "zorc_za and resi 545+549+565 and (sidechain or name CA)")
# 2) Basic phosphate ladder (ADAR1 K169,K170,R174 vs ZorC R541,S542,S546)
cmd.select("adar_ladder", "adar1 and resi 169+170+174 and (sidechain or name CA)")
cmd.select("zorc_ladder", "zorc_za and resi 541+542+546 and (sidechain or name CA)")
# 3) Beta-wing divergence (ADAR1 T191-cisP192-P193 vs ZorC D560-S561-E562-Y563-F564)
cmd.select("adar_wing", "adar1 and resi 191+192+193 and (sidechain or name CA+N+C)")
cmd.select("zorc_wing", "zorc_za and resi 562+563+564 and (sidechain or name CA)")

for s in ("adar_triad", "zorc_triad", "adar_ladder", "zorc_ladder", "adar_wing", "zorc_wing"):
    cmd.show("sticks", s)
cmd.set("stick_radius", 0.20, "adar_triad or zorc_triad")
cmd.color("fig_teal", "adar_triad or adar_ladder or adar_wing")
cmd.color("fig_vermilion", "zorc_triad or zorc_ladder or zorc_wing")
cmd.util.cnc("adar_triad or zorc_triad or adar_ladder or zorc_ladder or adar_wing or zorc_wing")

# Dashed H-bond / salt-bridge contacts in 1QBJ (lost in ZorC at K170/R174!)
d_r174 = cmd.distance("sb_r174", "adar1 and resi 174 and name NE",  "zdna and chain D and resi 5 and name OP1")
d_k170 = cmd.distance("sb_k170", "adar1 and resi 170 and name NZ",  "zdna and chain D and resi 5 and name OP2")
d_n173 = cmd.distance("hb_n173", "adar1 and resi 173 and name ND2", "zdna and chain D and resi 4 and name OP1")
d_y177 = cmd.distance("hb_y177", "adar1 and resi 177 and name OH",  "zdna and chain D and resi 3 and name OP1")
for dobj, dcol in (("sb_r174", "fig_teal"), ("sb_k170", "fig_teal"), ("hb_n173", "fig_dash"), ("hb_y177", "fig_dash")):
    cmd.hide("labels", dobj)
    cmd.color(dcol, dobj)
    cmd.set("dash_color", dcol, dobj)
cmd.hide("labels")

cmd.reset()
cmd.turn("y", -24)
cmd.turn("x", 8)
cmd.zoom("adar1 or zorc_za or zdna", buffer=2.2, complete=0)

cmd.png("panel_a_zdna_interface_3d.png", width=W, height=H, dpi=300, ray=1)
cmd.save("panel_a_zdna_interface.pse")
shutil.copy2("panel_a_zdna_interface_3d.png", os.path.join(FIG_DIR, "panel_a_zdna_interface_3d.png"))
shutil.copy2("panel_a_zdna_interface.pse", os.path.join(FIG_DIR, "panel_a_zdna_interface.pse"))

anchors_all["panel_a_zdna_interface"] = project_anchors(W, H, {
    "N173_N545": "adar1 and resi 173 and name ND2",
    "Y177_Y549": "adar1 and resi 177 and name OH",
    "W195_W565": "adar1 and resi 195 and name NE1",
    "R174_vs_S546": "adar1 and resi 174 and name CZ",
    "K170_vs_S542": "adar1 and resi 170 and name NZ",
    "ADAR1_cisP192_P193": "adar1 and resi 192 and name CA",
    "ZorC_wing_E562_Y563": "zorc_za and resi 562 and name CD",
    "ZDNA_duplex": "zdna and chain D and resi 4 and name P",
})
print(f"Panel A rendered: R174={d_r174:.2f}A, K170={d_k170:.2f}A, N173={d_n173:.2f}A, Y177={d_y177:.2f}A")

# =========================================================================
# PANEL B: Bacillota 250-aa PD-(D/E)XK Nuclease (A0A3E5GQV8) vs Can2 (8Q41)
# =========================================================================
cmd.reinitialize()
setup_style()
cmd.load("8Q41.cif.gz", "raw_can2")
cmd.load("A0A3E5GQV8.cif", "raw_bacnuc")
assert cmd.count_atoms("raw_can2") > 0 and cmd.count_atoms("raw_bacnuc") > 0

cmd.create("can2_nuc", "raw_can2 and chain A and resi 230-437 and polymer.protein")
cmd.create("can2_mn",  "raw_can2 and chain A and resi 501 and resn MN")
cmd.create("can2_dna", "raw_can2 and chain D and polymer.nucleic")
cmd.create("bac_za",   "raw_bacnuc and resi 1-65 and polymer.protein")
cmd.create("bac_nuc",  "raw_bacnuc and resi 66-250 and polymer.protein")
cmd.delete("raw_can2")
cmd.delete("raw_bacnuc")

# Apply exact 16-CA active-site Kabsch transformation to full-length A0A3E5GQV8!
q_ca = get_ca_dict("A0A3E5GQV8.cif")
t_ca = get_ca_dict("8Q41.cif.gz", "A")
anchor_pairs = [
    (154, 339), (155, 340), (156, 341), (157, 342), (158, 343),
    (170, 355), (171, 356), (172, 357), (173, 358), (174, 359), (175, 360),
    (180, 367), (182, 369), (185, 372), (188, 375), (241, 433),
]
M_fit = kabsch_4x4(np.array([q_ca[qp] for qp, _ in anchor_pairs]), np.array([t_ca[tp] for _, tp in anchor_pairs]))
cmd.transform_selection("bac_za or bac_nuc", M_fit.flatten().tolist(), homogenous=1)

# Orient: N-term Za on left (-X), C-term PD-(D/E)XK nuclease on right (+X), catalytic Mn2+ & ssDNA facing front (+Z)
c_za = mean_xyz("bac_za")
c_nc = mean_xyz("bac_nuc")
c_mn = mean_xyz("can2_mn")
center = 0.5 * (c_za + c_nc)
x_ax = c_nc - c_za; x_ax /= np.linalg.norm(x_ax)
z_raw = c_mn - c_nc
z_ax = z_raw - np.dot(z_raw, x_ax) * x_ax; z_ax /= np.linalg.norm(z_ax)
y_ax = np.cross(z_ax, x_ax)
R_cam = np.vstack([x_ax, y_ax, z_ax])
M_cam = np.eye(4); M_cam[:3, :3] = R_cam; M_cam[:3, 3] = -R_cam @ center
cmd.transform_selection("all", M_cam.flatten().tolist(), homogenous=1)

cmd.hide("everything", "all")
cmd.show("cartoon", "bac_za or bac_nuc or can2_nuc or can2_dna")
cmd.show("sticks", "can2_dna")
cmd.set("stick_radius", 0.13, "can2_dna")

cmd.color("fig_vermilion", "bac_za")
cmd.set("cartoon_transparency", 0.08, "bac_za")
cmd.color("fig_teal", "bac_nuc")
cmd.set("cartoon_transparency", 0.12, "bac_nuc")
cmd.color("fig_slate", "can2_nuc")
cmd.set("cartoon_transparency", 0.72, "can2_nuc")
cmd.color("fig_indigo", "can2_dna")
cmd.color("fig_gold", "can2_dna and name P")

# Mn2+ catalytic ion sphere
cmd.show("spheres", "can2_mn")
cmd.set("sphere_scale", 0.95, "can2_mn")
cmd.color("fig_gold", "can2_mn")

# Highlight N-term Za triad (N35, Y39, W56) & C-term PD-(D/E)XK catalytic triad (D158, E171, K173)
cmd.select("bn_triad", "bac_za and resi 35+39+56 and (sidechain or name CA)")
cmd.select("bn_cat",   "bac_nuc and resi 158+171+173 and (sidechain or name CA)")
cmd.select("can2_cat", "can2_nuc and resi 343 and (sidechain or name CA)")
cmd.show("sticks", "bn_triad or bn_cat")
cmd.set("stick_radius", 0.21, "bn_triad or bn_cat")
cmd.color("fig_vermilion", "bn_triad and elem C")
cmd.color("fig_teal", "bn_cat and elem C")
cmd.util.cnc("bn_triad or bn_cat")

d_mn = cmd.distance("d_d158_mn", "bac_nuc and resi 158 and name OD2", "can2_mn")
d_k  = cmd.distance("d_k173_dna", "bac_nuc and resi 173 and name NZ", "can2_dna and resi 3 and name OP2")
d_sp = cmd.distance("d_span", "bac_za and resi 39 and name CA", "bac_nuc and resi 158 and name CA")
for dobj, dcol in (("d_d158_mn", "fig_gold"), ("d_k173_dna", "fig_indigo"), ("d_span", "fig_dash")):
    cmd.hide("labels", dobj)
    cmd.color(dcol, dobj)
    cmd.set("dash_color", dcol, dobj)
cmd.hide("labels")

cmd.reset()
cmd.turn("x", -10)
cmd.turn("y", 14)
cmd.zoom("bac_za or bac_nuc or can2_dna or can2_mn", buffer=2.5, complete=0)

cmd.png("panel_b_bacillota_nuclease_3d.png", width=W, height=H, dpi=300, ray=1)
cmd.save("panel_b_bacillota_nuclease.pse")
shutil.copy2("panel_b_bacillota_nuclease_3d.png", os.path.join(FIG_DIR, "panel_b_bacillota_nuclease_3d.png"))
shutil.copy2("panel_b_bacillota_nuclease.pse", os.path.join(FIG_DIR, "panel_b_bacillota_nuclease.pse"))

anchors_all["panel_b_bacillota_nuclease"] = project_anchors(W, H, {
    "Za_N35": "bac_za and resi 35 and name ND2",
    "Za_Y39": "bac_za and resi 39 and name OH",
    "Za_W56": "bac_za and resi 56 and name NE1",
    "Nuc_D158": "bac_nuc and resi 158 and name OD2",
    "Nuc_E171": "bac_nuc and resi 171 and name OE1",
    "Nuc_K173": "bac_nuc and resi 173 and name NZ",
    "Can2_MN501": "can2_mn",
    "Can2_ssDNA": "can2_dna and resi 3 and name P",
})
print(f"Panel B rendered: D158.OD2-Mn={d_mn:.2f}A, K173.NZ-DA3.OP2={d_k:.2f}A, Y39-D158 span={d_sp:.1f}A")

# =========================================================================
# PANEL C: ZorC Cryo-EM (8R68) + Marinomonas ZorC & PA7 ZorC C-term Za
# =========================================================================
cmd.reinitialize()
setup_style()
cmd.load("8R68.cif.gz", "ec_raw")
cmd.load("A0A0K6ILA5.cif", "mf_raw")
cmd.load("A6VE71.cif", "pa7_raw")
assert cmd.count_atoms("ec_raw") > 0 and cmd.count_atoms("mf_raw") > 0 and cmd.count_atoms("pa7_raw") > 0
cmd.create("ec_zorc", "ec_raw and chain A and polymer.protein")
cmd.create("mf_full", "mf_raw and resi 55-571 and polymer.protein")
cmd.create("pa7_full", "pa7_raw and resi 60-662 and polymer.protein")
cmd.delete("ec_raw"); cmd.delete("mf_raw"); cmd.delete("pa7_raw")

# Compute cealign on core only, then copy matrix to full!
cmd.create("mf_tmp", "mf_full and resi 60-495")
cmd.create("pa7_tmp", "pa7_full and resi 60-495")
r_mf = cmd.cealign("ec_zorc", "mf_tmp")
cmd.matrix_copy("mf_tmp", "mf_full")
r_pa7 = cmd.cealign("ec_zorc", "pa7_tmp")
cmd.matrix_copy("pa7_tmp", "pa7_full")
cmd.delete("mf_tmp"); cmd.delete("pa7_tmp")
print(f"Panel C cealign: Mf RMSD={r_mf['RMSD']:.2f}A ({r_mf['alignment_length']} res), PA7 RMSD={r_pa7['RMSD']:.2f}A ({r_pa7['alignment_length']} res)")

# Orient: 8R68 core centered-left (-X), C-term Za domains separated vertically on right (+X), front-facing
c_core = mean_xyz("ec_zorc")
c_mfz  = mean_xyz("mf_full and resi 502-571")
c_pa7z = mean_xyz("pa7_full and resi 588-662")
c_zas  = 0.5 * (c_mfz + c_pa7z)
x_ax = c_zas - c_core; x_ax /= np.linalg.norm(x_ax)
y_raw = c_pa7z - c_mfz
y_ax = y_raw - np.dot(y_raw, x_ax) * x_ax; y_ax /= np.linalg.norm(y_ax)
z_ax = np.cross(x_ax, y_ax)
R_cam = np.vstack([x_ax, y_ax, z_ax])
M_cam = np.eye(4); M_cam[:3, :3] = R_cam; M_cam[:3, 3] = -R_cam @ c_core
cmd.transform_selection("all", M_cam.flatten().tolist(), homogenous=1)

cmd.hide("everything", "all")
# Show 8R68 E. coli cryo-EM core cleanly; keep aligned homolog cores subtle so both Za domains pop
cmd.show("cartoon", "ec_zorc or (mf_full and resi 485-571) or (pa7_full and resi 501-662)")
cmd.color("fig_teal", "ec_zorc")
cmd.set("cartoon_transparency", 0.12, "ec_zorc")

cmd.color("fig_verm_lt", "mf_full and resi 485-501")
cmd.set("cartoon_transparency", 0.35, "mf_full and resi 485-501")
cmd.color("fig_vermilion", "mf_full and resi 502-571")
cmd.set("cartoon_transparency", 0.0, "mf_full and resi 502-571")

cmd.color("fig_indigo_lt", "pa7_full and resi 501-587")
cmd.set("cartoon_transparency", 0.40, "pa7_full and resi 501-587")
cmd.color("fig_indigo", "pa7_full and resi 588-662")
cmd.set("cartoon_transparency", 0.0, "pa7_full and resi 588-662")

# Highlight 8R68 EH-signature residues E400 & H443 + C-term 478, and both Za triads
cmd.select("eh_site", "ec_zorc and resi 400+443 and (sidechain or name CA)")
cmd.select("mf_triad", "mf_full and resi 545+549+565 and (sidechain or name CA)")
cmd.select("pa7_triad", "pa7_full and resi 631+635+650 and (sidechain or name CA)")
cmd.show("spheres", "ec_zorc and resi 400+443 and name CA")
cmd.set("sphere_scale", 0.85, "ec_zorc and resi 400+443")
cmd.color("fig_gold", "ec_zorc and resi 400+443")
cmd.show("sticks", "eh_site or mf_triad or pa7_triad")
cmd.color("fig_vermilion", "mf_triad and elem C")
cmd.color("fig_indigo", "pa7_triad and elem C")
cmd.util.cnc("mf_triad or pa7_triad")

cmd.hide("labels", "all")
cmd.reset()
cmd.turn("y", -12)
cmd.turn("x", 6)
cmd.zoom("ec_zorc or (mf_full and resi 485-571) or (pa7_full and resi 501-662)", buffer=2.5, complete=0)

cmd.png("panel_c_zorc_cryoem_3d.png", width=W, height=H, dpi=300, ray=1)
cmd.save("panel_c_zorc_cryoem.pse")
shutil.copy2("panel_c_zorc_cryoem_3d.png", os.path.join(FIG_DIR, "panel_c_zorc_cryoem_3d.png"))
shutil.copy2("panel_c_zorc_cryoem.pse", os.path.join(FIG_DIR, "panel_c_zorc_cryoem.pse"))

anchors_all["panel_c_zorc_cryoem"] = project_anchors(W, H, {
    "ZorC_E400": "ec_zorc and resi 400 and name CA",
    "ZorC_H443": "ec_zorc and resi 443 and name CA",
    "ZorC_Cterm478": "ec_zorc and resi 478 and name CA",
    "Mf_Za_triad": "mf_full and resi 549 and name CA",
    "PA7_Za_triad": "pa7_full and resi 635 and name CA",
    "PA7_disordered_linker": "pa7_full and resi 545 and name CA",
})

with open(os.path.join(FIG_DIR, "3d_anchors.json"), "w") as jf:
    json.dump(anchors_all, jf, indent=2)

cmd.quit()
shutil.rmtree(STAGE_DIR, ignore_errors=True)
print("All 3 PyMOL panels + .pse + 3d_anchors.json written cleanly!")
