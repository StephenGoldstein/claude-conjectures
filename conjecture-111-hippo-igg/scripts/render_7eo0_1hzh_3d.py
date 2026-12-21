# /// script
# requires-python = ">=3.10, <3.14"
# dependencies = [
#     "pymol-open-source-whl",
#     "numpy",
# ]
# ///
"""Render Nature-style 3D crystal structure close-ups for Conjecture #111:
  1. PDB: 7EO0 (Cattle Fab VH-VL) — H:Cys47-H:Cys106 (2.04 A covalent disulfide)
     and FR2 (Val37, Met44, Leu45) packing into VL (Phe102, Phe90, Tyr39).
  2. PDB: 1HZH (Intact Human IgG1 Fc + lower hinge) — EU P232 (Hippo H1 Cys232,
     9.90 A inter-heavy-chain bridge), EU P329 (Hippo H1 unique P329Q), and
     EU K409 (Hippo-wide CH3 Arg409).

Run via:
  C111_CACHE=<dir_with_7EO0_1HZH_cif_gz> uv run conjecture-111-hippo-igg/scripts/render_7eo0_1hzh_3d.py
"""
import json
import os
import sys
import numpy as np

os.environ["PYOPENGL_PLATFORM"] = "osmesa"

HERE = os.path.dirname(os.path.abspath(__file__))
CONJ_DIR = os.path.dirname(HERE)
FIG_DIR = os.path.join(CONJ_DIR, "figures")
sys.path.insert(0, HERE)
from _paths import resolve_file

CIF_7EO0 = resolve_file("7EO0.cif.gz")
CIF_1HZH = resolve_file("1HZH.cif.gz")
for p in (CIF_7EO0, CIF_1HZH):
    if not os.path.exists(p):
        print(f"ERROR: missing {p}")
        sys.exit(1)

import pymol  # type: ignore
pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()
from pymol import cmd  # type: ignore


def mean_xyz(sel):
    coords = []
    cmd.iterate_state(1, sel, "coords.append((x,y,z))", space={"coords": coords})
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
    cmd.set("spec_reflect", 0.10)
    cmd.set("spec_power", 40)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("stick_radius", 0.17)
    cmd.set("dash_gap", 0.30)
    cmd.set("dash_length", 0.22)
    cmd.set("dash_radius", 0.065)
    cmd.set("dash_round_ends", 1)
    cmd.set_color("fig_teal",      [10/255, 138/255, 118/255])
    cmd.set_color("fig_teal_lt",   [152/255, 208/255, 198/255])
    cmd.set_color("fig_vermilion", [200/255, 82/255, 40/255])
    cmd.set_color("fig_indigo",    [76/255, 91/255, 140/255])
    cmd.set_color("fig_charcoal",  [62/255, 70/255, 80/255])
    cmd.set_color("fig_slate",     [155/255, 165/255, 175/255])
    cmd.set_color("fig_gold",      [212/255, 154/255, 22/255])
    cmd.set_color("fig_dash",      [35/255, 35/255, 35/255])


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


os.makedirs(FIG_DIR, exist_ok=True)

# =====================================================================
# 1. PDB: 7EO0 — VH-VL FR2 interface + covalent H:Cys47 - H:Cys106 bond
# =====================================================================
cmd.reinitialize()
setup_style()
cmd.load(CIF_7EO0, "fab")
cmd.create("vh", "fab and chain H and resi 1-125 and polymer.protein")
cmd.create("vl", "fab and chain L and resi 1-115 and polymer.protein")
cmd.delete("fab")

# Orient: VH on left (-X), VL on right (+X), CDR3 pointing up (+Y)
c_vh = mean_xyz("vh and resi 36-49")
c_vl = mean_xyz("vl and resi 39+90+102")
c_cdr3 = mean_xyz("vh and resi 100-112")
center = 0.5 * (c_vh + c_vl)
x_ax = c_vl - c_vh; x_ax /= np.linalg.norm(x_ax)
y_raw = c_cdr3 - center
y_ax = y_raw - np.dot(y_raw, x_ax) * x_ax; y_ax /= np.linalg.norm(y_ax)
z_ax = np.cross(x_ax, y_ax)
R = np.vstack([x_ax, y_ax, z_ax])
M = np.eye(4); M[:3, :3] = R; M[:3, 3] = -R @ center
cmd.transform_selection("all", M.flatten().tolist(), homogenous=1)

cmd.hide("everything", "all")
cmd.show("cartoon", "vh or vl")
cmd.color("fig_teal_lt", "vh")
cmd.color("fig_teal", "vh and resi 36-49")
cmd.color("fig_vermilion", "vh and resi 97-116")
cmd.color("fig_slate", "vl")
cmd.set("cartoon_transparency", 0.35, "vl")
cmd.set("cartoon_transparency", 0.55, "vh and not resi 36-49+97-116")
cmd.set("cartoon_transparency", 0.15, "vh and resi 97-116")

# Key sidechains: H:Cys47 & H:Cys106 (disulfide!), H:Met44 & H:Leu45 (FR2), L:Phe102 & L:Phe90 & L:Tyr39
cmd.select("ss_pair", "vh and resi 47+106 and (sidechain or name CA)")
cmd.select("fr2_key", "vh and resi 44+45 and (sidechain or name CA)")
cmd.select("vl_key",  "vl and resi 39+90+102 and (sidechain or name CA)")
cmd.show("sticks", "ss_pair or fr2_key or vl_key")
cmd.set("stick_radius", 0.22, "ss_pair")
cmd.color("fig_vermilion", "ss_pair and elem C")
cmd.color("fig_indigo", "fr2_key and elem C")
cmd.color("fig_charcoal", "vl_key and elem C")
cmd.util.cnc("ss_pair or fr2_key or vl_key")
cmd.color("fig_gold", "ss_pair and elem S")

d_ss = cmd.distance("ss_bond", "vh and resi 47 and name SG", "vh and resi 106 and name SG")
d_45 = cmd.distance("vl_c45", "vh and resi 45 and name CB", "vl and resi 102 and name CD2")
d_44 = cmd.distance("vl_c44", "vh and resi 44 and name CE", "vl and resi 102 and name O")
cmd.hide("labels", "ss_bond")
cmd.hide("labels", "vl_c*")
cmd.color("fig_gold", "ss_bond")
cmd.color("fig_dash", "vl_c*")

cmd.reset()
cmd.turn("y", -58)
cmd.turn("x", 12)
cmd.zoom("ss_pair or fr2_key or vl_key", buffer=5.0, complete=1)

W, H = 1800, 1450
cmd.png(os.path.join(FIG_DIR, "7eo0_cys47_fr2_3d.png"), width=W, height=H, dpi=300, ray=1)
cmd.save(os.path.join(FIG_DIR, "7eo0_cys47_fr2.pse"))
anc7 = project_anchors(W, H, {
    "Cys47":  "vh and resi 47 and name SG",
    "Cys106": "vh and resi 106 and name SG",
    "Met44":  "vh and resi 44 and name CE",
    "Leu45":  "vh and resi 45 and name CG",
    "Phe102": "vl and resi 102 and name CZ",
    "Phe90":  "vl and resi 90 and name CZ",
    "CDR3":   "vh and resi 108 and name CA",
})
print(f"7EO0 distances: SS={d_ss:.2f} A, L45-F102={d_45:.2f} A, M44-F102={d_44:.2f} A")
print("7EO0 anchors:", json.dumps(anc7))

# =====================================================================
# 2. PDB: 1HZH — Intact IgG1 Fc + lower hinge (H1 Cys232, P329Q, R409)
# =====================================================================
cmd.reinitialize()
setup_style()
cmd.load(CIF_1HZH, "igg")
cmd.create("fc_h", "igg and chain H and resi 238-475 and polymer.protein")
cmd.create("fc_k", "igg and chain K and resi 238-475 and polymer.protein")
cmd.delete("igg")

# Orient Fc: Chain H left (-X), Chain K right (+X), Hinge top (+Y), CH3 bottom (-Y)
c_h = mean_xyz("fc_h and resi 255-355")
c_k = mean_xyz("fc_k and resi 255-355")
c_top = mean_xyz("(fc_h or fc_k) and resi 244-248")
c_bot = mean_xyz("(fc_h or fc_k) and resi 425-445")
center = 0.5 * (c_top + c_bot)
y_ax = c_top - c_bot; y_ax /= np.linalg.norm(y_ax)
x_raw = c_k - c_h
x_ax = x_raw - np.dot(x_raw, y_ax) * y_ax; x_ax /= np.linalg.norm(x_ax)
z_ax = np.cross(x_ax, y_ax)
R = np.vstack([x_ax, y_ax, z_ax])
M = np.eye(4); M[:3, :3] = R; M[:3, 3] = -R @ center
cmd.transform_selection("all", M.flatten().tolist(), homogenous=1)

cmd.hide("everything", "all")
cmd.show("cartoon", "fc_h or fc_k")
cmd.color("fig_teal", "fc_h")
cmd.color("fig_slate", "fc_k")
cmd.set("cartoon_transparency", 0.25, "fc_h or fc_k")

# Highlight EU P232 (auth 245, Hippo H1 Cys232!), EU P329 (auth 348, Hippo H1 P329Q!), EU K409 (auth 440, Hippo Arg409!)
cmd.select("p232", "(fc_h or fc_k) and resi 245")
cmd.select("p329", "(fc_h or fc_k) and resi 348")
cmd.select("k409", "(fc_h or fc_k) and resi 440")
cmd.select("c226", "(fc_h or fc_k) and resi 239+242")
cmd.show("spheres", "p232 and name CA")
cmd.set("sphere_scale", 0.72, "p232")
cmd.color("fig_vermilion", "p232")
cmd.show("sticks", "p329 or k409")
cmd.show("spheres", "p329 and name CG")
cmd.set("sphere_scale", 0.55, "p329")
cmd.color("fig_indigo", "p329")
cmd.color("fig_charcoal", "k409 and elem C")
cmd.util.cnc("k409")
cmd.show("sticks", "c226 and (sidechain or name CA)")
cmd.color("fig_gold", "c226 and elem S")

d_232 = cmd.distance("d_p232", "fc_h and resi 245 and name CA", "fc_k and resi 245 and name CA")
cmd.hide("labels", "d_p232")
cmd.color("fig_vermilion", "d_p232")

cmd.reset()
cmd.turn("y", 10)
cmd.zoom("fc_h or fc_k", buffer=3.5, complete=1)

cmd.png(os.path.join(FIG_DIR, "1hzh_h1_fc_3d.png"), width=W, height=H, dpi=300, ray=1)
cmd.save(os.path.join(FIG_DIR, "1hzh_h1_fc.pse"))
anc1 = project_anchors(W, H, {
    "P232_H": "fc_h and resi 245 and name CA",
    "P232_K": "fc_k and resi 245 and name CA",
    "P329_H": "fc_h and resi 348 and name CG",
    "P329_K": "fc_k and resi 348 and name CG",
    "K409_H": "fc_h and resi 440 and name NZ",
    "C226":   "fc_h and resi 239 and name SG",
})
print(f"1HZH P232-P232 CA-CA = {d_232:.2f} A")
print("1HZH anchors:", json.dumps(anc1))

with open(os.path.join(FIG_DIR, "3d_anchors.json"), "w") as jf:
    json.dump({"7EO0": anc7, "1HZH": anc1}, jf, indent=2)
cmd.quit()
