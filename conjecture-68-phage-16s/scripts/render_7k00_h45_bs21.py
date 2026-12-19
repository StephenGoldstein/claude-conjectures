# /// script
# requires-python = ">=3.10, <3.14"
# dependencies = [
#     "pymol-open-source-whl",
#     "numpy",
# ]
# ///
"""Render Nature-style 3D cryo-EM close-up of E. coli 16S h45 <-> bS21 (PDB: 7K00).

Run via:
  C68_CACHE=<dir_with_7K00.cif.gz> uv run conjecture-68-phage-16s/scripts/render_7k00_h45_bs21.py

Outputs:
  - figures/7k00_h45_bs21_3d.png (1800x1450 ray-traced render)
  - figures/7k00_h45_bs21.pse    (PyMOL session for interactive inspection)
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

CIF_PATH = resolve_file("7K00.cif.gz")
if not os.path.exists(CIF_PATH):
    print(f"ERROR: 7K00.cif.gz not found at {CIF_PATH}")
    sys.exit(1)

import pymol  # type: ignore
pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()
from pymol import cmd  # type: ignore

cmd.load(CIF_PATH, "ribosome")
if cmd.count_atoms("all") == 0:
    print("ERROR: failed to load 7K00.cif.gz")
    cmd.quit()
    sys.exit(1)

# Isolate clean h45 hairpin (1506-1531) and bS21 contacting helix (36-52)
cmd.create("h45", "ribosome and chain A and resi 1506-1531 and not resn HOH+MG+ZN+K+NA")
cmd.create("bs21", "ribosome and chain U and resi 36-52 and not resn HOH+MG+ZN+K+NA")
cmd.delete("ribosome")

# Orient using principal axes: put h45 centroid on left (-X), bS21 centroid on right (+X),
# and stem axis (1517 GGAA loop -> 1506/1529 base) vertical (+Y -> -Y)!
def mean_xyz(sel):
    coords = []
    cmd.iterate_state(1, sel, "coords.append((x,y,z))", space={"coords": coords})
    return np.mean(coords, axis=0)

c_h45 = mean_xyz("h45 and resi 1525-1527")
c_bs21 = mean_xyz("bs21 and resi 40+42+46")
c_loop = mean_xyz("h45 and resi 1516-1519")
c_base = mean_xyz("h45 and resi 1506+1529")
center = 0.5 * (c_h45 + c_bs21)

# Build right-handed orthonormal camera frame: x_axis = h45->bS21, y_axis = base->loop, z_axis = x cross y
x_ax = c_bs21 - c_h45
x_ax /= np.linalg.norm(x_ax)
y_raw = c_loop - c_base
y_ax = y_raw - np.dot(y_raw, x_ax) * x_ax
y_ax /= np.linalg.norm(y_ax)
z_ax = np.cross(x_ax, y_ax)

# Rotate all coordinates into this exact clean viewing frame!
R = np.vstack([x_ax, y_ax, z_ax])  # rows = new X, Y, Z axes
M = np.eye(4)
M[:3, :3] = R
M[:3, 3] = -R @ center
cmd.transform_selection("all", M.flatten().tolist(), homogenous=1)

cmd.bg_color("white")
cmd.hide("everything", "all")

# Clean publication matte settings (zero floating detached rings!)
cmd.set("orthoscopic", 1)
cmd.set("depth_cue", 0)
cmd.set("ray_shadows", 0)
cmd.set("ray_opaque_background", 1)
cmd.set("antialias", 2)
cmd.set("ambient", 0.42)
cmd.set("direct", 0.58)
cmd.set("spec_reflect", 0.10)
cmd.set("spec_power", 40)
cmd.set("cartoon_smooth_loops", 1)
cmd.set("cartoon_tube_radius", 0.34)
cmd.set("cartoon_nucleic_acid_mode", 4)
cmd.set("cartoon_ring_mode", 2)
cmd.set("cartoon_ladder_mode", 1)
cmd.set("cartoon_ladder_radius", 0.16)
cmd.set("cartoon_ring_transparency", 0.45)
cmd.set("stick_radius", 0.16)
cmd.set("dash_gap", 0.32)
cmd.set("dash_length", 0.22)
cmd.set("dash_radius", 0.065)
cmd.set("dash_round_ends", 1)

# Unified journal palette
cmd.set_color("fig_teal",      [10/255, 138/255, 118/255])
cmd.set_color("fig_teal_lt",   [152/255, 208/255, 198/255])
cmd.set_color("fig_vermilion", [200/255, 82/255, 40/255])
cmd.set_color("fig_charcoal",  [68/255, 76/255, 86/255])
cmd.set_color("fig_slate",     [136/255, 146/255, 156/255])
cmd.set_color("fig_dash",      [35/255, 35/255, 35/255])

# Show h45 ribbon + clean attached base rungs
cmd.show("cartoon", "h45")
cmd.color("fig_teal", "h45")
cmd.set("cartoon_ring_color", "fig_teal_lt", "h45")
cmd.set("cartoon_ladder_color", "fig_teal_lt", "h45")

# Show bS21 helix
cmd.show("cartoon", "bs21")
cmd.color("fig_slate", "bs21")
cmd.set("cartoon_helix_radius", 1.75, "bs21")
cmd.set("cartoon_transparency", 0.22, "bs21")

# Highlight phage-remodeled nucleobases (G1525, G1526 in vermilion) + shared cellular bases (U1527, G1530 in teal)
cmd.select("h45_remod", "h45 and resi 1525-1526 and not name P+OP1+OP2+O5'+C5'+C4'+O4'+C3'+O3'+C2'")
cmd.select("h45_cell",  "h45 and resi 1527+1530 and not name P+OP1+OP2+O5'+C5'+C4'+O4'+C3'+O3'+C2'")
cmd.show("sticks", "h45_remod or h45_cell")
cmd.set("cartoon_ring_mode", 0, "h45 and resi 1525-1527+1530")
cmd.set("cartoon_ladder_mode", 0, "h45 and resi 1525-1527+1530")
cmd.color("fig_vermilion", "h45_remod and elem C")
cmd.color("fig_teal", "h45_cell and elem C")
cmd.util.cnc("h45_remod or h45_cell")

# Highlight bS21 YEKPTT contacting sidechains (Lys40, Thr42, Lys46)
cmd.select("bs21_key", "bs21 and resi 40+42+46 and (sidechain or name CA)")
cmd.show("sticks", "bs21_key")
cmd.color("fig_charcoal", "bs21_key and elem C")
cmd.util.cnc("bs21_key")

# Exact heavy-atom contact dashes
d1 = cmd.distance("hb_1526_k40", "h45 and resi 1526 and name N7", "bs21 and resi 40 and name NZ")
d2 = cmd.distance("hb_1525_k40", "h45 and resi 1525 and name N7", "bs21 and resi 40 and name NZ")
d3 = cmd.distance("hb_1527_t42", "h45 and resi 1527 and name C5", "bs21 and resi 42 and name OG1")
d4 = cmd.distance("hb_1530_k46", "h45 and resi 1530 and name O6", "bs21 and resi 46 and name NZ")
cmd.hide("labels", "hb_*")
cmd.color("fig_dash", "hb_*")

# Reset to exact identity camera (X=right, Y=up, Z=out of screen) + balanced zoom so top loop isn't clipped
cmd.reset()
cmd.turn("y", -14)
cmd.turn("x", 12)
cmd.zoom("h45_remod or h45_cell or bs21_key", buffer=4.3, complete=1)

W, H = 1800, 1450
os.makedirs(FIG_DIR, exist_ok=True)
png_out = os.path.join(FIG_DIR, "7k00_h45_bs21_3d.png")
pse_out = os.path.join(FIG_DIR, "7k00_h45_bs21.pse")
cmd.png(png_out, width=W, height=H, dpi=300, ray=1)
cmd.save(pse_out)

# Compute exact normalized (0..1) image-plane coordinates for key atoms so matplotlib labels align cleanly
view = cmd.get_view()
rot = np.array(view[0:9]).reshape(3, 3)  # world -> camera rotation (row-major in PyMOL get_view!)
cam_pos = np.array(view[9:12])           # camera translation
origin = np.array(view[12:15])           # rotation origin
fov = cmd.get("field_of_view")
aspect = W / H
# In orthoscopic mode, half_h = abs(cam_pos[2]) * tan(fov/2)
half_h = abs(cam_pos[2]) * np.tan(np.deg2rad(float(fov) / 2.0))
half_w = half_h * aspect

def project(sel):
    p = mean_xyz(sel)
    # PyMOL camera transform: p_cam = (p - origin) @ rot + cam_pos
    pc = (p - origin) @ rot + cam_pos
    u = 0.5 + pc[0] / (2.0 * half_w)
    v = 0.5 + pc[1] / (2.0 * half_h)  # 0=bottom, 1=top
    return [round(float(u), 4), round(float(v), 4)]

anchors = {
    "G1525": project("h45 and resi 1525 and name N7"),
    "G1526": project("h45 and resi 1526 and name N7"),
    "U1527": project("h45 and resi 1527 and name C5"),
    "G1530": project("h45 and resi 1530 and name O6"),
    "Lys40": project("bs21 and resi 40 and name NZ"),
    "Thr42": project("bs21 and resi 42 and name OG1"),
    "Lys46": project("bs21 and resi 46 and name NZ"),
    "GGAA":  project("h45 and resi 1517 and name C1'"),
}
print("Projected anchors (u, v):", json.dumps(anchors))
with open(os.path.join(FIG_DIR, "7k00_h45_bs21_anchors.json"), "w") as jf:
    json.dump(anchors, jf, indent=2)
print(f"Distances: G1526-K40={d1:.2f}, G1525-K40={d2:.2f}, U1527-T42={d3:.2f}, G1530-K46={d4:.2f}")
cmd.quit()
