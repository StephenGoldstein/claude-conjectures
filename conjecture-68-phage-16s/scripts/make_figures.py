#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "matplotlib",
#     "numpy",
# ]
# ///
"""Generate Nature-quality publication figures (strict >= 9 pt font) for Conjecture #68.

Run via:
  uv run conjecture-68-phage-16s/scripts/make_figures.py
  # or: uv run --with matplotlib --with numpy python3 conjecture-68-phage-16s/scripts/make_figures.py

Prerequisites for Figure 1c (3D cryo-EM inset):
  C68_CACHE=<cache_dir> uv run conjecture-68-phage-16s/scripts/render_7k00_h45_bs21.py

Outputs (300 DPI PNG + editable SVG) under conjecture-68-phage-16s/figures/:
  - fig1_locus_and_h45_structure.{png,svg}
  - fig2_u1498_tiebreaker.{png,svg}
  - fig3_3d_conservation_and_rbs.{png,svg}
"""
import csv
import json
import math
import os
import sys

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.patches import Polygon, PathPatch, Circle, Rectangle
from matplotlib.path import Path
from matplotlib.gridspec import GridSpec

HERE = os.path.dirname(os.path.abspath(__file__))
CONJ_DIR = os.path.dirname(HERE)
REPO_ROOT = os.path.dirname(CONJ_DIR)
DATA_DIR = os.path.join(CONJ_DIR, "data")
FIG_DIR = os.path.join(CONJ_DIR, "figures")
sys.path.insert(0, os.path.join(REPO_ROOT, "style"))

from figure_style import PALETTE as P, apply_style, panel_label, save_figure

apply_style()


def wilson_ci(k, n, z=1.959964):
    """Exact Wilson score 95% confidence interval for a binomial proportion."""
    if n == 0:
        return 0.0, 0.0
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return max(0.0, center - half), min(1.0, center + half)


def draw_gene(ax, x0, x1, y, h, fc, label, sublabel=None, tc=None,
              ec=None, lw=0.75, tip=0.32, fs=9.5, italic=False, break_slash=False):
    """Clean journal gene arrow (flat fill, hairline border, >= 9 pt typography)."""
    tip = min(tip, (x1 - x0) * 0.28)
    pts = [
        (x0, y - h / 2),
        (x1 - tip, y - h / 2),
        (x1, y),
        (x1 - tip, y + h / 2),
        (x0, y + h / 2),
    ]
    ax.add_patch(Polygon(pts, closed=True, facecolor=fc,
                         edgecolor=ec or P["ink2"], linewidth=lw, zorder=3))
    cx = (x0 + x1 - tip * 0.30) / 2
    ax.text(cx, y, label, ha="center", va="center", fontsize=fs,
            fontstyle="italic" if italic else "normal",
            fontweight="bold" if fc in (P["vermilion"], P["teal"], P["teal_dark"], P["charcoal"]) else "normal",
            color=tc or P["paper"], zorder=5)
    if break_slash:
        bx = x0 + 0.36
        for dx in (-0.06, 0.06):
            ax.plot([bx + dx - 0.07, bx + dx + 0.07], [y - h / 2 - 0.06, y + h / 2 + 0.06],
                    color=P["paper"], lw=2.2, zorder=6)
            ax.plot([bx + dx - 0.07, bx + dx + 0.07], [y - h / 2 - 0.06, y + h / 2 + 0.06],
                    color=ec or P["ink2"], lw=0.85, zorder=7)
    if sublabel:
        ax.text(cx, y - h / 2 - 0.13, sublabel, ha="center", va="top",
                fontsize=9.0, color=P["ink2"], zorder=5)


# ============================================================================
# FIGURE 1: Genomic architecture (a), 2D h45 structure (b), 3D 7K00 zoom (c)
# ============================================================================
def make_fig1():
    fig = plt.figure(figsize=(14.6, 10.6), facecolor=P["paper"])
    gs = GridSpec(
        2, 2, figure=fig,
        height_ratios=[1.05, 1.08],
        width_ratios=[1.08, 1.02],
        hspace=0.22, wspace=0.10,
        left=0.03, right=0.98, top=0.955, bottom=0.04,
    )

    # ---- Panel a: Genomic synteny across phage and cellular lineages ----
    axA = fig.add_subplot(gs[0, :])
    axA.set_xlim(0.0, 17.5)
    axA.set_ylim(-0.92, 5.10)
    axA.axis("off")
    panel_label(axA, "a", x=-0.01, y=0.97)
    axA.text(0.32, 4.90, "Genomic locus architecture across freshwater T4-like phages and cellular sister operons",
             fontsize=11.0, fontweight="bold", color=P["ink"], va="bottom")

    tracks = [
        (4.15, "Empty-site T4 phage",     "LR796341.1 (332 kb); TX SRR29492075",  17.30),
        (2.75, "16S-bearing T4 phage",    "TX SRR29492108/075; pond SRR33770517", 15.65),
        (1.28, "Cellular sister operon",  "Raritan PRJNA780327 (4.1 kb Nanopore)", 17.30),
        (0.00, "Short-read MAG chimera",  "CBBGJA010000009.1 (80.3 kb MEGAHIT)",  17.30),
    ]
    for y, title, sub, xmax in tracks:
        axA.plot([4.55, xmax], [y, y], color=P["gray_mid"], lw=0.9, zorder=1)
        axA.text(4.32, y + 0.13, title, ha="right", va="center",
                 fontsize=10.0, fontweight="bold", color=P["ink"])
        axA.text(4.32, y - 0.19, sub, ha="right", va="center",
                 fontsize=9.0, color=P["ink3"])

    # Subtle synteny shading linking bS21 and dnaK/ibpA between empty-site and 16S phages
    axA.add_patch(Polygon([(6.05, 3.92), (7.60, 3.92), (6.50, 2.98), (4.85, 2.98)],
                          closed=True, facecolor=P["gray_wash"], edgecolor="none", zorder=0))
    axA.add_patch(Polygon([(12.55, 3.92), (14.60, 3.92), (15.55, 2.98), (13.45, 2.98)],
                          closed=True, facecolor=P["gray_wash"], edgecolor="none", zorder=0))

    # Track 1: Empty-site phage
    y = 4.15
    draw_gene(axA, 4.70, 5.90, y, 0.44, P["gray_light"], "clpX", tc=P["ink"], italic=True)
    draw_gene(axA, 6.05, 7.60, y, 0.44, P["charcoal"], "bS21", sublabel="74 aa (YEKPTT)", ec=P["ink"])
    draw_gene(axA, 7.80, 12.30, y, 0.44, P["gray_wash"],
              r"$\it{groES}$ / $\it{groEL}$  (or 100 bp)",
              tc=P["ink2"], ec=P["gray_mid"], lw=0.75)
    draw_gene(axA, 12.55, 14.60, y, 0.44, P["gray_light"], "ibpA / dnaK", tc=P["ink"], italic=True)
    draw_gene(axA, 14.80, 16.65, y, 0.44, P["gray_light"], "COG2127", tc=P["ink"])
    axA.text(10.05, y + 0.30, "empty insertion site (no 16S)", ha="center", va="bottom",
             fontsize=9.0, color=P["ink3"])

    # Track 2: 16S-bearing phage
    y = 2.75
    draw_gene(axA, 4.85, 6.50, y, 0.46, P["charcoal"], "bS21", sublabel="73 aa · 0 co-mut.", ec=P["ink"])
    px = 6.95
    axA.plot([px, px, px + 0.48], [y, y + 0.34, y + 0.34], color=P["ink"], lw=1.0, zorder=4)
    axA.annotate("", xy=(px + 0.56, y + 0.34), xytext=(px + 0.35, y + 0.34),
                 arrowprops=dict(arrowstyle="-|>", color=P["ink"], lw=1.0, mutation_scale=8.5), zorder=4)
    axA.text(px + 0.25, y + 0.40, "P1/P2 σ⁷⁰", ha="center", va="bottom", fontsize=9.0, color=P["ink"])
    axA.add_patch(Rectangle((7.85, y - 0.11), 0.38, 0.22, facecolor=P["vermilion_wash"], edgecolor=P["vermilion"], lw=0.85, zorder=3))
    draw_gene(axA, 8.32, 12.25, y, 0.46, P["vermilion"], "Phage 16S rRNA (1,532 bp)",
              sublabel="h45: TAGGG (G1509–C1526, G1510–C1525)", ec=P["vermilion_dark"])
    axA.add_patch(Rectangle((12.35, y - 0.11), 0.50, 0.22, facecolor=P["vermilion_wash"], edgecolor=P["vermilion"], lw=0.85, zorder=3))
    axA.text(12.60, y - 0.24, "+24 nt trailer", ha="center", va="top", fontsize=9.0, color=P["vermilion_dark"])
    arc = Path([(8.04, y + 0.13), (10.32, y + 0.88), (12.60, y + 0.13)],
               [Path.MOVETO, Path.CURVE3, Path.CURVE3])
    axA.add_patch(PathPatch(arc, facecolor="none", edgecolor=P["vermilion"], lw=1.1, ls="--", zorder=4))
    axA.text(10.32, y + 0.54, "29/30-bp RNase III stem", ha="center", va="bottom",
             fontsize=9.0, color=P["vermilion_dark"],
             bbox=dict(boxstyle="square,pad=0.06", facecolor=P["paper"], edgecolor="none"))
    draw_gene(axA, 13.45, 15.55, y, 0.46, P["gray_light"], "dnaK", sublabel="SD: AAGGAG", tc=P["ink"], italic=True)
    axA.text(15.78, y, "no 23S / 5S", ha="left", va="center", fontsize=9.2, color=P["ink2"])

    # Track 3: Cellular sister operon
    y = 1.28
    draw_gene(axA, 5.40, 9.45, y, 0.46, P["teal"], "Cellular 16S (Operon_Cons10)",
              sublabel="TAGCC (10 polished; 0 TAGGG / 135 runs)", ec=P["teal_dark"])
    axA.add_patch(Rectangle((9.62, y - 0.16), 2.15, 0.32, facecolor=P["teal_wash"], edgecolor=P["teal"], lw=0.8, zorder=3))
    axA.text(10.70, y, "ITS (252–263 bp)", ha="center", va="center", fontsize=9.0, color=P["teal_dark"], zorder=4)
    axA.text(10.70, y - 0.28, "tRNA-free", ha="center", va="top", fontsize=9.0, color=P["ink3"])
    draw_gene(axA, 11.95, 16.95, y, 0.46, P["teal_dark"], "Divergent 23S rRNA (~2.9 kb)",
              sublabel="~84–85% identity (matches 16S)", ec=P["teal_dark"], break_slash=True)

    # Track 4: Short-read MAG chimera
    y = 0.00
    draw_gene(axA, 4.70, 8.65, y, 0.44, P["teal_light"],
              r"$\it{P.\,hahnii}$ ZE-4 (0–59.37 kb)",
              tc=P["ink"], ec=P["teal"], break_slash=True)
    draw_gene(axA, 8.75, 12.25, y, 0.44, P["vermilion"], "Phage 16S (49.3% GC)", ec=P["vermilion_dark"])
    draw_gene(axA, 12.35, 16.80, y, 0.44, P["gray_mid"],
              r"$\it{Maltschvirus}$ $\it{ibpA}$–COG2127 (39.0% GC)",
              tc=P["ink"], ec=P["ink2"])
    axA.plot([8.70, 8.70], [y - 0.25, y - 0.52], color=P["ink"], lw=0.95)
    axA.text(8.70, y - 0.58, "MEGAHIT assembly chimera at conserved 5′ 16S end", ha="center", va="top",
             fontsize=9.2, color=P["ink2"])

    # ---- Panel b: Clean side-by-side 2D h45 secondary structures ----
    axB = fig.add_subplot(gs[1, 0])
    axB.set_xlim(-2.4, 15.8)
    axB.set_ylim(-1.6, 13.6)
    axB.axis("off")
    panel_label(axB, "b", x=-0.02, y=0.96)
    axB.text(-1.50, 12.88, "Helix 45 (1506–1530) secondary structure & stem covariation",
             fontsize=11.0, fontweight="bold", color=P["ink"], va="bottom")

    def draw_stem(ax, x_off, title, sub, left_s, right_s, pairs, hi_pairs, g1530_col, var_notes, brackets=()):
        xL, xR = x_off, x_off + 2.30
        dy = 0.85
        y0 = 0.65
        ys = [y0 + i * dy for i in range(10)]

        ax.text(x_off - 1.55, 11.98, title, fontsize=9.8, fontweight="bold", color=P["ink"])
        ax.text(x_off - 1.55, 11.30, sub, fontsize=9.0, color=P["ink3"])

        ax.plot([xL, xL], [ys[0] - 0.35, ys[-1]], color=P["gray_mid"], lw=0.9, zorder=1)
        ax.plot([xR, xR], [ys[0] - 1.05, ys[-1]], color=P["gray_mid"], lw=0.9, zorder=1)
        ax.text(xL, ys[0] - 0.62, "5′", ha="center", va="top", fontsize=9.0, color=P["ink2"])

        y30 = ys[0] - 0.82
        ax.add_patch(Circle((xR, y30), 0.32, facecolor=P["teal_wash"], edgecolor=g1530_col, lw=0.9, zorder=4))
        ax.text(xR, y30, "G", ha="center", va="center", fontsize=9.2, fontweight="bold", color=P["teal_dark"], zorder=5)
        ax.text(xR + 0.52, y30, "1530 (3′)", ha="left", va="center", fontsize=9.0, color=P["ink2"])

        for i in range(10):
            y = ys[i]
            posL, posR = 1506 + i, 1529 - i
            sym = pairs[i]
            hi = hi_pairs.get(i)

            if sym == "=":
                ax.plot([xL + 0.42, xR - 0.42], [y, y],
                        color=hi[2] if hi else P["ink2"], lw=1.35 if hi else 0.95, zorder=2)
            elif sym == "o":
                ax.scatter([(xL + xR) / 2], [y], s=26, facecolor=P["ink2"], edgecolor="none", zorder=3)

            for x, b, pos, side in [(xL, left_s[i], posL, -1), (xR, right_s[i], posR, 1)]:
                if hi:
                    fc, tc, ec = hi
                    ax.add_patch(Circle((x, y), 0.35, facecolor=fc, edgecolor=ec, lw=1.0, zorder=4))
                    ax.text(x, y, b, ha="center", va="center", fontsize=9.2, fontweight="bold", color=tc, zorder=5)
                else:
                    ax.add_patch(Circle((x, y), 0.31, facecolor=P["paper"], edgecolor="none", zorder=3))
                    ax.text(x, y, b, ha="center", va="center", fontsize=9.2, color=P["ink"], zorder=5)

                if pos in (1506, 1509, 1510, 1512, 1514, 1521, 1524, 1525, 1526, 1527, 1529):
                    ax.text(x + side * 0.52, y, str(pos),
                            ha="right" if side < 0 else "left", va="center",
                            fontsize=9.0,
                            fontweight="bold" if hi else "normal",
                            color=hi[2] if hi else P["ink3"])

        loop_xy = [(xL - 0.08, ys[-1] + 0.76), (xL + 0.66, ys[-1] + 1.35),
                   (xR - 0.66, ys[-1] + 1.35), (xR + 0.08, ys[-1] + 0.76)]
        lpts = [(xL, ys[-1])] + loop_xy + [(xR, ys[-1])]
        ax.plot([p[0] for p in lpts], [p[1] for p in lpts], color=P["gray_mid"], lw=0.9, zorder=1)
        for (lx, ly), b in zip(loop_xy, "GGAA"):
            ax.add_patch(Circle((lx, ly), 0.30, facecolor=P["paper"], edgecolor="none", zorder=3))
            ax.text(lx, ly, b, ha="center", va="center", fontsize=9.2, fontweight="bold", color=P["ink2"], zorder=5)
        ax.text((xL + xR) / 2, ys[-1] + 1.80, "GGAA loop", ha="center", va="bottom", fontsize=9.0, color=P["ink3"])

        for y_row, dy_txt, txt, col in var_notes:
            yy = ys[y_row]
            ax.plot([xR + 1.58, xR + 2.02], [yy, yy + dy_txt], color=col, lw=0.9)
            ax.text(xR + 2.15, yy + dy_txt, txt, ha="left", va="center", fontsize=9.0, color=col, linespacing=1.22)

        for r_lo, r_hi, dy_txt, txt, col in brackets:
            ylo, yhi = ys[r_lo] - 0.12, ys[r_hi] + 0.12
            ym = (ylo + yhi) / 2.0
            xb = xR + 1.66
            ax.plot([xb - 0.16, xb, xb, xb - 0.16], [ylo, ylo, yhi, yhi], color=col, lw=1.0)
            ax.plot([xb, xb + 0.38], [ym, ym + dy_txt], color=col, lw=1.0)
            ax.text(xb + 0.50, ym + dy_txt, txt, ha="left", va="center", fontsize=9.0,
                    fontweight="bold", color=col, linespacing=1.22)

    draw_stem(
        axB, x_off=0.05,
        title=r"Cellular h45 ($\it{E.\,coli}$ 7K00)",
        sub=r"8 WC + 2 G•U (TAGCC in $\it{P.\,hahnii}$)",
        left_s="UAACCGUAGG",
        right_s="GUUGGCGUCC",
        pairs=["o", "=", "=", "=", "=", "=", "o", "=", "=", "="],
        hi_pairs={
            2: (P["teal_wash"], P["teal_dark"], P["teal"]),
            3: (P["teal"], P["paper"], P["teal_dark"]),
            4: (P["teal"], P["paper"], P["teal_dark"]),
        },
        g1530_col=P["teal"],
        var_notes=[],
    )

    draw_stem(
        axB, x_off=7.45,
        title="Phage remodeled h45 (TAGGG)",
        sub="8 WC + 2 G•U (Eur.); 7 WC + 3 G•U (TX/611)",
        left_s="UAGGGGUACC",
        right_s="GUCCCCGUGG",
        pairs=["o", "=", "=", "=", "=", "=", "o", "=", "=", "="],
        hi_pairs={
            3: (P["vermilion"], P["paper"], P["vermilion_dark"]),
            4: (P["vermilion"], P["paper"], P["vermilion_dark"]),
        },
        g1530_col=P["teal"],
        var_notes=[
            (8,  0.00, "Pond 611:\nG1514–C1521", P["ink2"]),
            (5,  0.42, "TX & pond 611:\nC1524U (G•U)", P["ink2"]),
        ],
        brackets=[
            (3, 4, -0.58, "G–C, G–C locked;\ndeletes K40 H-bonds", P["vermilion_dark"]),
        ],
    )

    axB.text(-1.50, -1.35,
             r"Note: $\it{P.\,hahnii}$ ZE-4 & Raritan operons share C1509–G1526 / C1510–G1525 (with G1508–C1527).",
             fontsize=9.0, color=P["ink3"], va="top")

    # ---- Panel c: Real PyMOL ray-traced 3D cryo-EM close-up (native 1:1 aspect ratio!) ----
    axC = fig.add_subplot(gs[1, 1])
    panel_label(axC, "c", x=-0.02, y=0.96)
    axC.axis("off")

    img_path = os.path.join(FIG_DIR, "7k00_h45_bs21_3d.png")
    anc_path = os.path.join(FIG_DIR, "7k00_h45_bs21_anchors.json")
    img = mpimg.imread(img_path)
    anchors = json.load(open(anc_path))
    img_aspect = img.shape[1] / img.shape[0]  # 1800 / 1450 = 1.2414 (preserved exactly!)

    axC.set_aspect("equal")
    axC.imshow(img, extent=[0.0, img_aspect, 0.0, 1.0], aspect="equal", zorder=1)
    axC.set_xlim(-0.04, img_aspect + 0.14)
    axC.set_ylim(-0.11, 1.11)
    axC.text(0.02, 1.03, "3D cryo-EM h45–bS21 interface (PDB 7K00, 2.0 Å)",
             fontsize=11.0, fontweight="bold", color=P["ink"], va="bottom")

    def callout_3d(key, tx, ty, txt, col, ha="left", bold=False):
        ux, vy = anchors[key]
        ux_s = ux * img_aspect
        halo = dict(boxstyle="square,pad=0.10", facecolor=P["paper"], edgecolor="none", alpha=0.90)
        axC.annotate(
            txt, xy=(ux_s, vy), xytext=(tx, ty),
            ha=ha, va="center", fontsize=9.3,
            fontweight="bold" if bold else "normal",
            color=col, bbox=halo,
            arrowprops=dict(arrowstyle="-", color=col, lw=1.0, shrinkA=2, shrinkB=5),
            zorder=6,
        )

    # Non-crossing, clean open-space placements in native aspect coordinates [0 .. 1.2414]
    callout_3d("G1525", -0.02, 0.77, "G1525 (→ C)\n3.4 Å to K40", P["vermilion_dark"], ha="left", bold=True)
    callout_3d("G1526", -0.02, 0.45, "G1526 (→ C)\n2.5 Å to K40", P["vermilion_dark"], ha="left", bold=True)
    callout_3d("U1527", -0.02, 0.21, "U1527 (C in β-Proteo.)\n3.6 Å to T42", P["teal_dark"], ha="left", bold=False)
    callout_3d("Lys40",  0.80, 0.90, "bS21 Lys40", P["charcoal"], ha="left")
    callout_3d("Thr42",  0.48, 0.10, "bS21 Thr42", P["charcoal"], ha="center")
    callout_3d("G1530",  1.00, 0.75, "G1530\n2.4 Å to K46", P["teal_dark"], ha="left")
    callout_3d("Lys46",  1.00, 0.39, "bS21 Lys46", P["charcoal"], ha="left")

    axC.text(0.46, 0.95, "16S h45 (teal)", fontsize=9.3, fontweight="bold", color=P["teal_dark"],
             bbox=dict(boxstyle="square,pad=0.08", facecolor=P["paper"], edgecolor="none", alpha=0.90), zorder=6)
    axC.text(0.92, 0.07, "bS21 helix (slate)", fontsize=9.3, fontweight="bold", color=P["charcoal"])
    axC.text(0.02, -0.08, "Texas phage bS21 retains 100% of Y38–K40–P41–T42–R45–K46 (YEKPTT).",
             fontsize=9.0, color=P["ink3"], va="top")

    return save_figure(fig, os.path.join(FIG_DIR, "fig1_locus_and_h45_structure"))


# ============================================================================
# FIGURE 2: U1498 linkage (a), Pond 611 census (b), 3' cliff (c), Mixture (d)
# ============================================================================
def make_fig2():
    fig = plt.figure(figsize=(15.4, 10.6), facecolor=P["paper"])
    gs = GridSpec(
        2, 3, figure=fig,
        height_ratios=[0.96, 1.04],
        width_ratios=[1.12, 1.05, 0.98],
        hspace=0.38, wspace=0.32,
        left=0.05, right=0.98, top=0.95, bottom=0.08,
    )

    # ---- Panel a: Dot-identity Nature alignment (65 nt window, >= 9 pt monospace) ----
    axA = fig.add_subplot(gs[0, :])
    axA.axis("off")

    ref_seq = "GGGTAAAGTCGTAACAAGGTAGGGGTACCGGAAGGTGCCCCTGGATCACCTCCTTTCTAGAGAAT"
    i_u1498 = ref_seq.index("TAACAAGG")                      # idx 11 = 'T' (U1498)
    i_1509  = ref_seq.index("TAGGGG") + 3                    # idx 22..23 = 'GG'
    i_1525  = ref_seq.index("CCCCTGG") + 1                   # idx 38..39 = 'CC'
    i_asd   = ref_seq.index("ATCACCTCCTTT")                  # idx 44..55
    i_tr    = i_asd + len("ATCACCTCCTTT")                    # idx 56..64 = 'CTAGAGAAT'
    assert ref_seq[i_u1498] == "T" and ref_seq[i_1509:i_1509 + 2] == "GG" and ref_seq[i_1525:i_1525 + 2] == "CC"

    # Verified primary sequences (row 5 Operon_Cons10 ends in ATCACCTCCTTT + CTAGAGAAT directly from PRJNA780327_true_operons.fna)
    seqs = [
        ("Pond DNA phage",      "SRR33770517_860146 (ka:f = 7.4)",
         "GGGTAAAGTCGTAACAAGGTAGGGGTACCGGAAGGTGCCCCTGGATCACCTCCTTTCTAGAGAAT", "phage_dna", r"$\rightarrow$ phage $\it{dnaK}$"),
        ("Pond RNA phage 1",    "SRR12063583_55071 (ka:f = 3.7)",
         "GGGTAAAGTCGTAACAAGGTAGGGGTACCGGAAGGTGCCCCTGGATCACCTCCTTTCTAGAAGAT", "phage_rna", "+24 nt uncut trailer"),
        ("Pond RNA phage 2",    "SRR12063611_535088 (ka:f = 4.4)",
         "GGGTAAAGTCGTAACAAGGTAGGGGTAGCGGAAGCTGTCCCTGGATCACCTCCTTTCTAGAGAAT", "phage_rna", "+24 nt uncut trailer"),
        ("Pond RNA (98.1% id)", "SRR12063567_598049 (116 bp, ka:f = 2.0)",
         "GGGTAAAGTCGAAACAAGGTAGC..........................................", "cell_meth", "U1498A · C1509 (TAGC)"),
        ("Cellular operon",     "PRJNA780327 Operon_Cons10 (4.1 kb)",
         "GGGTAAAGTCGTAACAAGGTAGCCGTAGCGGAAGCTGCGGCTGGATCACCTCCTTTCTAGAGAAT", "cell_dna",  "→ ITS (252–263 bp) → 23S"),
    ]
    n_cols = len(ref_seq)
    axA.set_xlim(-22.5, n_cols + 15.5)
    axA.set_ylim(-0.85, 5.95)

    axA.add_patch(Rectangle((i_u1498 - 0.5, -0.35), 1.0, 5.20, facecolor=P["indigo_wash"], edgecolor="none", zorder=1))
    axA.add_patch(Rectangle((i_1509 - 0.5,  -0.35), 2.0, 5.20, facecolor=P["vermilion_wash"], edgecolor="none", zorder=1))
    axA.add_patch(Rectangle((i_1525 - 0.5,  -0.35), 2.0, 5.20, facecolor=P["vermilion_wash"], edgecolor="none", zorder=1))
    axA.add_patch(Rectangle((i_tr - 0.5,    -0.35), n_cols - i_tr, 5.20, facecolor=P["gray_wash"], edgecolor="none", zorder=1))

    axA.plot([-0.5, n_cols - 0.5], [4.95, 4.95], color=P["ink"], lw=0.8)
    for col_i, coord, top_lbl, col_c in [
        (i_u1498,                   "1498",    "RsmE",        P["indigo_dark"]),
        (i_1509 + 0.5,              "1509–10", "h45 (GG/CC)", P["vermilion_dark"]),
        (i_1525 + 0.5,              "1525–26", "bS21 patch",  P["vermilion_dark"]),
        (i_asd + 5.5,               "1531–42", "anti-SD",     P["ink2"]),
        ((i_tr + n_cols - 1) / 2.0, "+1..+9",  "3′ trailer",  P["ink2"]),
    ]:
        axA.plot([col_i, col_i], [4.95, 5.10], color=P["ink"], lw=0.8)
        axA.text(col_i, 5.18, coord, ha="center", va="bottom", fontsize=9.2,
                 fontweight="bold" if col_c != P["ink2"] else "normal", color=col_c)
        axA.text(col_i, 5.62, top_lbl, ha="center", va="bottom", fontsize=9.0, color=col_c)

    key_cols = {i_u1498, i_1509, i_1509 + 1, i_1525, i_1525 + 1}
    for row_i, (name, sub, seq, kind, rnote) in enumerate(seqs):
        y = 4.25 - row_i * 1.00
        is_rna = kind in ("phage_rna", "cell_meth")
        badge_fc = P["vermilion_wash"] if kind == "phage_rna" else (P["indigo_wash"] if kind == "cell_meth" else P["gray_wash"])
        badge_tc = P["vermilion_dark"] if kind == "phage_rna" else (P["indigo_dark"] if kind == "cell_meth" else P["ink2"])
        axA.add_patch(Rectangle((-22.2, y - 0.25), 3.1, 0.50, facecolor=badge_fc, edgecolor="none", zorder=2))
        axA.text(-20.65, y, "RNA" if is_rna else "DNA", ha="center", va="center",
                 fontsize=9.0, fontweight="bold", color=badge_tc, zorder=3)

        axA.text(-1.2, y + 0.16, name, ha="right", va="center", fontsize=9.5, fontweight="bold", color=P["ink"])
        axA.text(-1.2, y - 0.20, sub, ha="right", va="center", fontsize=9.0, color=P["ink3"])

        for ci, ch in enumerate(seq):
            if ch == ".":
                continue
            bg, fg, fw = None, P["ink"], "normal"
            show_ch = ch
            if row_i > 0 and ch == ref_seq[ci] and ci not in key_cols and ci < i_tr:
                show_ch = "·"
                fg = P["gray_mid"]
            elif row_i > 0 and ch != ref_seq[ci] and ci not in key_cols and ci < i_tr:
                fg, fw = P["ink"], "bold"

            if ci == i_u1498:
                if ch == "A":
                    bg, fg, fw = P["indigo"], P["paper"], "bold"
                else:
                    fg, fw = P["ink"], "bold"
            elif ci in (i_1509, i_1509 + 1):
                bg, fg, fw = (P["vermilion"], P["paper"], "bold") if ch == "G" else (P["teal"], P["paper"], "bold")
            elif ci in (i_1525, i_1525 + 1):
                bg, fg, fw = (P["vermilion"], P["paper"], "bold") if kind.startswith("phage") else (P["teal"], P["paper"], "bold")
            elif ci >= i_tr and kind == "phage_rna":
                fg, fw = P["vermilion_dark"], "bold"

            if bg:
                axA.add_patch(Rectangle((ci - 0.45, y - 0.32), 0.90, 0.64, facecolor=bg, edgecolor="none", zorder=2))
            axA.text(ci, y, show_ch, ha="center", va="center", fontsize=9.0, family="monospace", fontweight=fw, color=fg, zorder=3)

        if kind == "cell_meth":
            axA.text(i_1509 + 2.2, y, "unitig terminates at C1509", ha="left", va="center",
                     fontsize=9.0, fontstyle="italic", color=P["ink3"], zorder=3)

        rcol = P["indigo_dark"] if kind == "cell_meth" else (P["vermilion_dark"] if kind == "phage_rna" else P["ink2"])
        axA.text(n_cols + 0.8, y, rnote, ha="left", va="center", fontsize=9.2,
                 fontweight="bold" if kind in ("cell_meth", "phage_rna") else "normal", color=rcol)

    axA.text(-0.5, -0.60, "Dots (·) indicate identity to pond phage DNA (SRR33770517_860146); SRR12063567_598049 shares 102/104 bp (98.1%) identity upstream of U1498.",
             ha="left", va="top", fontsize=9.0, color=P["ink3"])

    # ---- Panel b: Clade-pure U1498 methylation rates in pond SRR12063611 ----
    axB = fig.add_subplot(gs[1, 0])

    # Strictly grid-aligned panel letters a & b on exact same figure left margin!
    fig.text(0.015, 0.955, "a", fontsize=14.0, fontweight="bold", color=P["ink"], va="bottom", ha="left")
    fig.text(0.015, 0.485, "b", fontsize=14.0, fontweight="bold", color=P["ink"], va="bottom", ha="left")

    labels = [
        "Phage TAGGG\n(535088 + 5424699)",
        "Sister TAGCC\n(6060194 clade)",
        "Sister TAGCC\n(GATGACT, C1509)",
        "Top GATGACT\nsub-lineage",
    ]
    pcts = np.array([0.0, 15.5, 27.4, 43.6])
    depths = ["0.0 / 5.9", "4.6 / 29.6", "6.8 / 24.8", "6.5 / 14.9"]
    ypos = np.arange(len(labels))[::-1]

    for i in range(len(labels)):
        if i == 0:
            axB.scatter([0.0], [ypos[i]], s=72, facecolor=P["vermilion"], edgecolor=P["paper"], lw=1.0, zorder=5, clip_on=False)
            axB.text(1.8, ypos[i], f"0.0%  ({depths[i]} ka:f)", va="center", ha="left",
                     fontsize=9.2, fontweight="bold", color=P["vermilion_dark"])
        else:
            axB.barh(ypos[i], pcts[i], height=0.52, color=P["indigo"], edgecolor="none", zorder=3)
            axB.text(pcts[i] + 1.5, ypos[i], f"{pcts[i]:.1f}%  ({depths[i]})", va="center", ha="left",
                     fontsize=9.2, color=P["ink"])

    axB.set_yticks(ypos)
    axB.set_yticklabels(labels, fontsize=9.2)
    axB.set_xlim(0, 68)
    axB.set_xticks([0, 15, 30, 45, 60])
    axB.set_xlabel("U1498 RT-mismatch rate (%)")
    axB.set_title("Same-pond U1498 methylation\n(SRR12063611, clade-pure unitigs)", loc="left", fontsize=10.5, fontweight="bold", pad=8)

    # ---- Panel c: Empirical 3'-end maturation cliff control ----
    axC = fig.add_subplot(gs[1, 1])
    panel_label(axC, "c", x=-0.18, y=1.05)

    offs, k611, k583 = [], [], []
    with open(os.path.join(DATA_DIR, "trailer_maturation_cliff.tsv")) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            off = int(row["offset_nt"])
            if off < -10 or off > 24:
                continue
            offs.append(off)
            k611.append(float(row["SRR12063611_max_ka"]))
            k583.append(float(row["SRR12063583_max_ka"]))
    offs = np.array(offs)
    k611 = np.array(k611)
    k583 = np.array(k583)
    idx0 = int(np.where(offs == 0)[0][0])
    r611 = np.where(k611 > 0, 100.0 * k611 / k611[idx0], 0.011)
    r583 = np.where(k583 > 0, 100.0 * k583 / k583[idx0], 0.011)

    axC.axhspan(0.007, 0.017, facecolor=P["gray_wash"], edgecolor="none", zorder=0)
    axC.text(-9.5, 0.011, "ND (<0.02%)", fontsize=9.0, color=P["ink3"], va="center", ha="left")
    axC.axvline(0, color=P["gray_mid"], lw=0.85, ls=":", zorder=1)
    axC.axvline(24, color=P["vermilion_light"], lw=1.0, ls="--", zorder=1)

    axC.plot(offs, r611, color=P["teal"], lw=2.0, ls="-", label=r"$\it{P.\,hahnii}$ (pond 611)", zorder=3)
    axC.plot(offs, r583, color=P["teal_dark"], lw=1.7, ls="--", label=r"$\it{P.\,hahnii}$ (pond 583)", zorder=3)

    # Plot both phage TAGGG ponds consistently matching solid (611) / dashed (583) line styles!
    axC.plot([0, 24], [100.0, 100.0], color=P["vermilion"], lw=2.0, ls="-", label="Phage TAGGG (pond 611)", zorder=4)
    axC.plot([0, 24], [100.0, 84.6], color=P["vermilion_dark"], lw=1.8, ls="--", label="Phage TAGGG (pond 583)", zorder=4)
    axC.scatter([24, 24], [100.0, 84.6], s=50, facecolor=[P["vermilion"], P["vermilion_dark"]],
                edgecolor=P["paper"], lw=0.9, zorder=5)

    halo = dict(boxstyle="square,pad=0.14", facecolor=P["paper"], edgecolor="none", alpha=0.95)
    axC.annotate("RNase III arrest\n(0 spacer reads)", xy=(24, 84.6), xytext=(16.5, 16.0),
                 fontsize=9.0, fontweight="bold", color=P["vermilion_dark"], ha="center",
                 bbox=halo, arrowprops=dict(arrowstyle="-", color=P["vermilion_dark"], lw=0.9), zorder=6)
    axC.annotate("17–67×\nmaturation cliff", xy=(9, 0.24), xytext=(-4.5, 3.8),
                 fontsize=9.0, color=P["teal_dark"], ha="center",
                 bbox=halo, arrowprops=dict(arrowstyle="-", color=P["teal_dark"], lw=0.9), zorder=6)

    axC.set_yscale("log")
    axC.set_xlim(-10.5, 26.5)
    axC.set_ylim(0.007, 360)
    axC.set_xticks([-10, 0, 8, 16, 24])
    axC.set_xticklabels(["−10", "0\n(3′ end)", "+8", "+16", "+24"])
    axC.set_yticks([0.1, 1, 10, 100])
    axC.set_yticklabels(["0.1", "1", "10", "100"])
    axC.set_xlabel("Position past ATCACCTCCTTT (nt)")
    axC.set_ylabel("Relative 31-mer depth (% of off = 0)")
    axC.set_title("3′-trailer maturation control\n(ponds 611 & 583)", loc="left", fontsize=10.5, fontweight="bold", pad=8)
    legC = axC.legend(loc="lower left", bbox_to_anchor=(0.01, 0.11), handlelength=1.6, fontsize=9.0,
                      frameon=True, facecolor=P["paper"], edgecolor="none", framealpha=0.95)
    legC.set_zorder(7)

    # ---- Panel d: Two-source mixture model (m_phage = 0%, m_cell = 60%) ----
    axD = fig.add_subplot(gs[1, 2])
    panel_label(axD, "d", x=-0.18, y=1.05)

    f_pct = np.logspace(-2, 0.5, 300)
    f = f_pct / 100.0
    for r_ph, col, ls, lw, lbl in [
        (0.0010, P["gray_mid"], "--", 1.3, r"$r_{\mathrm{phage}} = 0.001$"),
        (0.0025, P["teal"],     "-",  2.0, r"$r_{\mathrm{phage}} = 0.0025$"),
        (0.0050, P["ink3"],     ":",  1.4, r"$r_{\mathrm{phage}} = 0.005$"),
    ]:
        r_tot = f * 1.0 + (1.0 - f) * r_ph
        e_tot = 100.0 * (f * 1.0 * 0.60) / r_tot
        axD.plot(f_pct, e_tot, color=col, lw=lw, ls=ls, label=lbl, zorder=3)

    axD.axhline(29.9, color=P["vermilion_light"], lw=1.1, ls="--", zorder=2)
    axD.text(0.0115, 31.8, "Pooled RNA (29.9%)", fontsize=9.0, color=P["vermilion_dark"], ha="left", va="bottom")
    # Crisp vertical dashed drop-line to x = 0.25% (never crosses the dotted r=0.005 curve!)
    axD.plot([0.25, 0.25], [0, 30.0], color=P["gray_mid"], lw=0.95, ls="--", zorder=2)
    axD.scatter([0.25], [30.0], s=60, facecolor=P["vermilion"], edgecolor=P["paper"], lw=1.0, zorder=5)
    axD.text(0.31, 8.5,
             r"$f_{\mathrm{cell}} = 0.25\%$" + "\n" + r"$R_{\mathrm{tot}}$ = 1/200×" + "\n" + r"$E_{\mathrm{tot}}$ = 30.0%",
             fontsize=9.0, color=P["ink"], ha="left", va="bottom", linespacing=1.28)

    axD.set_xscale("log")
    axD.set_xlim(0.01, 3.0)
    axD.set_ylim(0, 65)
    axD.set_xticks([0.01, 0.05, 0.25, 1.0])
    axD.set_xticklabels(["0.01%", "0.05%", "0.25%", "1%"])
    axD.set_yticks([0, 20, 40, 60])
    axD.set_xlabel(r"Cellular DNA share ($f_{\mathrm{cell}}$)")
    axD.set_ylabel("Bulk U1498 mismatch (%)")
    axD.set_title("Two-source mixture model\n" + r"($m_{\mathrm{phage}}$ = 0%, $m_{\mathrm{cell}}$ = 60%)",
                  loc="left", fontsize=10.5, fontweight="bold", pad=8)
    axD.legend(loc="upper left", handlelength=1.6, fontsize=9.0)

    return save_figure(fig, os.path.join(FIG_DIR, "fig2_u1498_tiebreaker"))


# ============================================================================
# FIGURE 3: 3D Nucleobase-Contact Forest Plot (a) & RBS Usage w/ Wilson CIs (b)
# ============================================================================
def make_fig3():
    fig = plt.figure(figsize=(14.8, 6.6), facecolor=P["paper"])
    gs = GridSpec(
        1, 2, figure=fig,
        width_ratios=[1.16, 1.04],
        wspace=0.26,
        left=0.21, right=0.98, top=0.89, bottom=0.17,
    )

    # ---- Panel a: Nature Cleveland dot-and-whisker forest plot w/ clean right-hand table ----
    axA = fig.add_subplot(gs[0, 0])
    panel_label(axA, "a", x=-0.40, y=1.04)

    cats = [
        (r"Conserved ($\it{E.\,coli}$ = $\it{P.\,hahnii}$)",      195, 1162, P["charcoal"],        ""),
        ("All 16S sites (pos 30–1479)",                           214, 1429, P["slate"],           ""),
        (r"Cellular diffs ($\it{P.\,hahnii}$ vs $\it{E.\,coli}$)", 19,  247, P["teal"],            ""),
        (r"All phage diffs (CBBGJA vs $\it{P.\,hahnii}$)",         14,  247, P["vermilion_light"], ""),
        ("Within-clade polymorphic",                                5,   99, P["vermilion"],       r"  ($\it{P}$ = 3.9×10$^{-4}$)"),
        ("Fixed ancestral clade",                                   1,   61, P["vermilion"],       r"  ($\it{P}$ = 2.7×10$^{-4}$)"),
        ("CBBGJA-private (vs 4 crown clones)",                      0,   16, P["vermilion_dark"],  r"  ($\it{P}$ = 0.23)"),
    ]
    y = np.arange(len(cats))[::-1]
    bg_pct = 195 / 1162 * 100.0
    axA.axvline(bg_pct, color=P["gray_mid"], lw=1.0, ls="--", zorder=1)
    axA.text(bg_pct - 0.5, 6.48, "conserved (16.8%)", fontsize=9.0, color=P["ink3"], va="bottom", ha="right")

    # Classic Nature right-aligned value column cleanly past x = 21.5 (ZERO intersection with 16.8% line!)
    x_col = 21.8
    for i, (lbl, k, n, col, ptxt) in enumerate(cats):
        pct = 100.0 * k / n
        lo, hi = wilson_ci(k, n)
        lo_p, hi_p = lo * 100, hi * 100
        axA.axhline(y[i], color=P["gray_wash"], lw=1.0, zorder=0)
        axA.plot([lo_p, hi_p], [y[i], y[i]], color=col, lw=1.7, zorder=3)
        axA.plot([lo_p, lo_p], [y[i] - 0.13, y[i] + 0.13], color=col, lw=1.1, zorder=3)
        axA.plot([hi_p, hi_p], [y[i] - 0.13, y[i] + 0.13], color=col, lw=1.1, zorder=3)
        axA.scatter([pct], [y[i]], s=54, facecolor=col, edgecolor=P["paper"], lw=0.8, zorder=5)

        axA.text(x_col, y[i], f"{pct:4.1f}% ({k}/{n}){ptxt}",
                 va="center", ha="left", fontsize=9.2,
                 fontweight="bold" if i in (4, 5) else "normal",
                 color=P["vermilion_dark"] if i >= 4 else P["ink2"])

    axA.set_yticks(y)
    axA.set_yticklabels([c[0] for c in cats], fontsize=9.5)
    axA.set_ylim(-0.65, 6.90)
    axA.set_xlim(-1.5, 42.5)
    axA.set_xticks([0, 5, 10, 15, 20])
    axA.set_xlabel("Direct 3D nucleobase contacts ≤4.0 Å (% ± 95% Wilson CI)")
    axA.set_title("3D nucleobase-contact depletion (PDB 7K00)", loc="left", fontsize=11.0, fontweight="bold", pad=10)

    # Constrained strictly beneath Panel a (never bleeds under Panel b)
    fig.text(0.21, 0.018,
             "a: 49/49 lethal sites functionally intact (incl. covaried U1409–A1491);\n"
             "1/61 fixed core site (G134A↔bS16) plus remodeled h45 (1525–1527) alter a base contact.",
             ha="left", va="bottom", fontsize=9.0, color=P["ink3"], linespacing=1.28)

    # ---- Panel b: Canonical Shine-Dalgarno RBS usage with Wilson CIs + virion/late subset ----
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "b", x=-0.13, y=1.04)

    # Exact verified counts from scripts/audit_bs21_rbs.py:
    # Host P. hahnii ZE-4 (n=2,289): 3-nt SD = 1,263 (55.2%), 4-5 nt SD = 631 (27.6%)
    # Empty-site phage LR796341.1 (n=431): 3-nt SD = 285 (66.1%), 4-5 nt SD = 179 (41.5%)
    # LR796341.1 virion/late subset (n=10): 4-5 nt SD = 2 (20.0%)
    xs = np.array([0.0, 1.0, 2.05, 3.35, 4.35, 5.35, 6.35])
    xlabels = ["3-nt SD\n(−18..−4)", "4–5 nt\nSD", "Virion/late\n4–5 nt SD", "AAGGA", "AGGAG", "AAAGG", "GGAGA"]

    host_kn  = [(1263, 2289), (631, 2289), None, (195, 2289), (166, 2289), (150, 2289), (146, 2289)]
    phage_kn = [(285,  431),  (179, 431),  (2, 10), (83, 431), (60, 431), (52, 431), (48, 431)]

    w = 0.36
    gap = 0.025
    axB.axvline(2.72, color=P["gray_mid"], lw=0.9, ls="--", zorder=1)
    axB.text(1.0, 74.5, "Summary SD classes", ha="center", va="bottom", fontsize=9.2, color=P["ink3"])
    axB.text(4.85, 74.5, "Top canonical 5-mers (−16..−5)", ha="center", va="bottom", fontsize=9.2, color=P["ink3"])

    for idx, (x0, h_kn, p_kn) in enumerate(zip(xs, host_kn, phage_kn)):
        if h_kn is not None:
            hk, hn = h_kn
            hp = 100.0 * hk / hn
            hlo, hhi = wilson_ci(hk, hn)
            axB.bar(x0 - w / 2 - gap, hp, width=w, color=P["teal"], edgecolor="none",
                    label=r"$\it{P.\,hahnii}$ ZE-4 ($\it{n}$ = 2,289)" if idx == 0 else None, zorder=3)
            axB.errorbar(x0 - w / 2 - gap, hp, yerr=[[hp - hlo * 100], [hhi * 100 - hp]],
                         fmt="none", ecolor=P["teal_dark"], elinewidth=1.1, capsize=2.8, zorder=4)

            pk, pn = p_kn
            pp = 100.0 * pk / pn
            plo, phi = wilson_ci(pk, pn)
            axB.bar(x0 + w / 2 + gap, pp, width=w, color=P["vermilion"], edgecolor="none",
                    label=r"Phage LR796341.1 (empty-site, $\it{n}$ = 431)" if idx == 0 else None, zorder=3)
            axB.errorbar(x0 + w / 2 + gap, pp, yerr=[[pp - plo * 100], [phi * 100 - pp]],
                         fmt="none", ecolor=P["vermilion_dark"], elinewidth=1.1, capsize=2.8, zorder=4)

            if idx >= 3:
                ratio = pp / hp
                axB.text(x0, phi * 100 + 2.2, f"{ratio:.1f}×", ha="center", va="bottom",
                         fontsize=9.2, fontweight="bold", color=P["vermilion_dark"])
        else:
            pk, pn = p_kn
            pp = 100.0 * pk / pn
            plo, phi = wilson_ci(pk, pn)
            axB.bar(x0, pp, width=w * 1.15, color=P["vermilion_wash"], edgecolor=P["vermilion"], lw=1.1,
                    label=r"LR796341.1 virion/late 4–5 nt SD ($\it{n}$ = 10)", zorder=3)
            axB.errorbar(x0, pp, yerr=[[pp - plo * 100], [phi * 100 - pp]],
                         fmt="none", ecolor=P["vermilion_dark"], elinewidth=1.1, capsize=3.0, zorder=4)
            axB.text(x0, phi * 100 + 2.0, "20%", ha="center", va="bottom", fontsize=9.0, color=P["ink2"])

    axB.set_xticks(xs)
    axB.set_xticklabels(xlabels, fontsize=9.2)
    axB.set_xlim(-0.60, 7.05)
    axB.set_ylim(0, 82)
    axB.set_yticks([0, 20, 40, 60, 80])
    axB.set_ylabel("CDSs containing motif (% ± 95% Wilson CI)")
    axB.set_title("Canonical Shine–Dalgarno RBS usage", loc="left", fontsize=11.0, fontweight="bold", pad=10)
    axB.legend(loc="upper right", bbox_to_anchor=(1.02, 0.90), handlelength=1.2, fontsize=9.0)

    return save_figure(fig, os.path.join(FIG_DIR, "fig3_3d_conservation_and_rbs"))


def main():
    outputs = [make_fig1(), make_fig2(), make_fig3()]
    for png, svg in outputs:
        print(f"VERIFIED (>=9.0 pt) & wrote {png} ({os.path.getsize(png)/1024:.1f} KB) and {svg} ({os.path.getsize(svg)/1024:.1f} KB)")


if __name__ == "__main__":
    main()
