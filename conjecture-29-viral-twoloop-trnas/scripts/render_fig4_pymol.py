#!/usr/bin/env python3
"""Render clean white-background PyMOL cutaway of the 7K00 decoding center.

Requires `C29_CACHE` populated with `p4_ribosome_3d_and_priorart/pdb/7K00.cif.gz`.
Outputs `figures/panel_fig4_ribosome_pymol.png` (committed so `make_figures.py`
remains clean-checkout runnable without `C29_CACHE`).
"""
from __future__ import annotations

import os
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
from _paths import FIG_DIR, pillar_cache  # noqa: E402


def main() -> None:
    cif = pillar_cache("p4_ribosome_3d_and_priorart") / "pdb" / "7K00.cif.gz"
    if not cif.exists():
        raise FileNotFoundError(f"Missing {cif}")
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_png = FIG_DIR / "panel_fig4_ribosome_pymol.png"

    pml = f"""
load {cif}, r70s
bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
set depth_cue, 0
set spec_reflect, 0.25
set cartoon_fancy_helices, 1
set cartoon_ring_mode, 0
set cartoon_tube_radius, 0.35
set stick_radius, 0.24
set surface_quality, 1

hide everything

# Select mRNA, A/P-site tRNAs, and surrounding decoding-center pocket (30S walls)
select mrna, r70s and chain X and resi 13-24
select acodon, r70s and chain X and resi 19-21
select down_mrna, r70s and chain X and resi 22-24
select tRNA_A, r70s and chain Y
select tRNA_P, r70s and chain Z
select asl1, r70s and chain Y and resi 32-38
select pocket_rna, r70s and chain A and byres (r70s and chain A within 16 of (chain X and resi 19-24))
select pocket_prot, r70s and (chain L or chain C or chain E) and byres ((chain L or chain C or chain E) within 16 of (chain X and resi 19-24))
select dc_bases, r70s and chain A and resi 530+1054+1492+1493

# Duplicate the 7-nt anticodon loop (Y:32-38) and translate to +5 nt (X:23) and +8 nt
python
import numpy as np
cmd.create("loop2_p5", "r70s and chain Y and resi 32-38")
cmd.create("loop2_p8", "r70s and chain Y and resi 32-38")
c_a = np.mean(cmd.get_coords("r70s and chain Y and resi 34-36 and name P"), axis=0)
c_23 = np.mean(cmd.get_coords("r70s and chain X and resi 23 and name P"), axis=0)
c_22 = np.mean(cmd.get_coords("r70s and chain X and resi 22 and name P"), axis=0)
c_24 = np.mean(cmd.get_coords("r70s and chain X and resi 24 and name P"), axis=0)
# Place loop2_p5 at X:23 (+5 nt along channel)
vec_p5 = (c_23 - c_a)
cmd.translate(vec_p5.tolist(), "loop2_p5", camera=0)
# Extrapolate +2 nt past X:24 at 5.5 A/nt along downstream channel vector
u = (c_24 - c_22)
u = u / np.linalg.norm(u)
c_p8 = c_24 + 2.0 * 5.5 * u
vec_p8 = (c_p8 - c_a)
cmd.translate(vec_p8.tolist(), "loop2_p8", camera=0)
# Orient camera perpendicular to P->A->channel plane so all elements separate cleanly
c_p = np.mean(cmd.get_coords("r70s and chain Z and resi 34-36 and name P"), axis=0)
c_cca = np.mean(cmd.get_coords("r70s and chain Y and resi 74-76 and name P"), axis=0)
cmd.create("site_anchor", "r70s and (chain X and resi 16-24)")
python end

# Show translucent 30S pocket walls
create wall_obj, pocket_rna or pocket_prot
show surface, wall_obj
color 0xd8dce0, wall_obj
set transparency, 0.50, wall_obj
set surface_color, 0xd8dce0, wall_obj

# Show rRNA backbone context weakly
show cartoon, pocket_rna
color 0xaeb5bc, pocket_rna
set cartoon_transparency, 0.65, pocket_rna

# Show key decoding bases G530/C1054/A1492/A1493
show sticks, dc_bases
color 0x555c66, dc_bases

# Show P-site and A-site tRNA anticodon arms cleanly (avoid cropping dangling CCA)
show cartoon, tRNA_P and resi 25-45
color 0x4c5b8c, tRNA_P
show cartoon, tRNA_A and resi 25-45
color 0x0a8a76, tRNA_A
show sticks, asl1
color 0x0a8a76, asl1

# Show mRNA
show sticks, mrna
color 0x3e4650, mrna
color 0x1a1a1a, acodon

# Show clashing hypothetical 2nd 7-nt loops in vermilion / dark vermilion
show cartoon, loop2_p5
show sticks, loop2_p5
color 0xc85228, loop2_p5
show spheres, loop2_p5 and name P
set sphere_scale, 0.52, loop2_p5

show cartoon, loop2_p8
show sticks, loop2_p8
color 0x923614, loop2_p8
show spheres, loop2_p8 and name P
set sphere_scale, 0.52, loop2_p8

# Center on A-site + downstream channel with comfortable padding
select focus, acodon or down_mrna or asl1 or loop2_p5 or loop2_p8 or (r70s and chain Z and resi 28-42) or (r70s and chain Y and resi 28-42)
set orthoscopic, 1
turn x, 10
turn y, 35
turn z, -55
zoom focus, 11
clip slab, 50

ray 1800, 1200
png {out_png}, dpi=300
quit
"""
    with tempfile.NamedTemporaryFile("w", suffix=".pml", delete=False) as tf:
        tf.write(pml)
        pml_path = Path(tf.name)
    try:
        r = subprocess.run(["pymol", "-cq", str(pml_path)], capture_output=True, text=True, check=False)
        print("PyMOL rc=", r.returncode)
        if r.returncode != 0:
            print(r.stderr[-1200:])
            print(r.stdout[-1200:])
            raise RuntimeError("PyMOL failed")
        print(f"Wrote {out_png} ({out_png.stat().st_size} bytes)")
    finally:
        pml_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
