#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "matplotlib",
#     "numpy",
# ]
# ///
"""Generate publication-grade 300-DPI PNG and vector SVG Figures 1-3 for Conjecture #68.

Run via:
  uv run --with matplotlib --with numpy --with scipy --with pillow python3 scripts/make_figures.py

Prerequisites for Figure 1C (3D cryo-EM inset):
  figures/7k00_h45_bs21_3d.png and figures/7k00_h45_bs21_anchors.json (already tracked).

Outputs (300 DPI PNG + editable SVG) under conjecture-68-phage-16s/figures/:
  - fig1_locus_and_h45_structure.{png,svg}
  - fig2_u1498_tiebreaker.{png,svg}
  - fig3_3d_conservation_and_rbs.{png,svg}
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Circle, PathPatch, Polygon, Rectangle
from matplotlib.path import Path as MplPath

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from _pub_style import (  # noqa: E402
    BG_WHITE,
    INK,
    INK_BLACK,
    PAL,
    REF_LINE,
    RULE_LINE,
    add_panel_label,
    apply_pub_style,
    clean_ax,
    save_pub_fig,
    set_panel_title,
)

CONJ_DIR = SCRIPT_DIR.parent
DATA_DIR = CONJ_DIR / "data"
FIG_DIR = CONJ_DIR / "figures"

HALO = [pe.withStroke(linewidth=2.2, foreground=BG_WHITE)]


def wilson_ci(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    """Exact Wilson score 95% confidence interval for a binomial proportion."""
    if n == 0:
        return 0.0, 0.0
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return max(0.0, center - half), min(1.0, center + half)


def draw_gene(
    ax, x0: float, x1: float, y: float, h: float, fc: str, label: str,
    sublabel: str | None = None, tc: str | None = None, ec: str | None = None,
    lw: float = 0.85, tip: float = 0.34, fs: float = 11.8, italic: bool = False,
    break_slash: bool = False,
) -> None:
    """Clean journal gene arrow (flat fill, crisp border, >= 11.8 pt typography)."""
    tip = min(tip, (x1 - x0) * 0.28)
    pts = [
        (x0, y - h / 2),
        (x1 - tip, y - h / 2),
        (x1, y),
        (x1 - tip, y + h / 2),
        (x0, y + h / 2),
    ]
    ax.add_patch(Polygon(
        pts, closed=True, facecolor=fc,
        edgecolor=ec or INK_BLACK, linewidth=lw, zorder=3,
    ))
    cx = (x0 + x1 - tip * 0.30) / 2.0
    if break_slash:
        cx += 0.25
    bold_fills = (PAL["vermilion"], PAL["teal"], PAL["teal_dark"], PAL["slate"])
    ax.text(
        cx, y, label, ha="center", va="center", fontsize=fs,
        fontstyle="italic" if italic else "normal",
        fontweight="bold" if fc in bold_fills else "normal",
        color=tc or BG_WHITE, zorder=5,
    )
    if break_slash:
        bx = x0 + 0.38
        for dx in (-0.06, 0.06):
            ax.plot(
                [bx + dx - 0.07, bx + dx + 0.07],
                [y - h / 2 - 0.06, y + h / 2 + 0.06],
                color=BG_WHITE, lw=2.2, zorder=6,
            )
            ax.plot(
                [bx + dx - 0.07, bx + dx + 0.07],
                [y - h / 2 - 0.06, y + h / 2 + 0.06],
                color=ec or INK_BLACK, lw=0.90, zorder=7,
            )
    if sublabel:
        ax.text(
            cx, y - h / 2 - 0.16, sublabel, ha="center", va="top",
            fontsize=11.8, color=INK, zorder=5,
        )


# ============================================================================
# FIGURE 1: Genomic architecture (A), 2D h45 structure (B), 3D 7K00 zoom (C)
# ============================================================================
def make_fig1() -> tuple[str, str]:
    fig = plt.figure(figsize=(16.6, 12.2), facecolor=BG_WHITE)
    gs = GridSpec(
        2, 2, figure=fig,
        height_ratios=[1.05, 1.15],
        width_ratios=[1.08, 1.0],
        hspace=0.28, wspace=0.14,
        left=0.03, right=0.98, top=0.94, bottom=0.05,
    )

    # ---- Panel A: Genomic synteny across phage and cellular lineages ----
    axA = fig.add_subplot(gs[0, :])
    axA.set_xlim(-0.4, 19.6)
    axA.set_ylim(-0.95, 5.15)
    axA.axis("off")
    add_panel_label(axA, "A", x=-0.01, y=1.02)
    set_panel_title(axA, "Genomic locus architecture across freshwater T4-like phages and cellular sister operons", pad=12.0)

    tracks = [
        (4.25, "Empty-site T4 phage",     "LR796341.1 (332 kb); TX SRR29492075",  19.2),
        (2.80, "16S-bearing T4 phage",    "TX SRR29492108/075; pond SRR33770517", 17.5),
        (1.30, "Cellular sister operon",  "Raritan PRJNA780327 (4.1 kb Nanopore)", 19.2),
        (0.00, "Short-read MAG chimera",  "CBBGJA010000009.1 (80.3 kb MEGAHIT)",  19.2),
    ]
    for y, title, sub, xmax in tracks:
        axA.plot([5.15, xmax], [y, y], color=RULE_LINE, lw=0.95, zorder=1)
        axA.text(4.92, y + 0.16, title, ha="right", va="center", fontsize=12.0, fontweight="bold", color=INK)
        axA.text(4.92, y - 0.19, sub, ha="right", va="center", fontsize=11.8, color=INK)

    axA.add_patch(Polygon(
        [(6.75, 4.00), (8.45, 4.00), (7.10, 3.05), (5.35, 3.05)],
        closed=True, facecolor=PAL["gray_wash"], edgecolor="none", zorder=0,
    ))
    axA.add_patch(Polygon(
        [(13.85, 4.00), (16.10, 4.00), (17.25, 3.05), (14.95, 3.05)],
        closed=True, facecolor=PAL["gray_wash"], edgecolor="none", zorder=0,
    ))

    # Track 1: Empty-site phage
    y = 4.25
    draw_gene(axA, 5.25, 6.55, y, 0.46, PAL["gray_fill"], "clpX", tc=INK, italic=True)
    draw_gene(axA, 6.75, 8.45, y, 0.46, PAL["slate"], "bS21", sublabel="74 aa (YEKPTT)", ec=INK_BLACK)
    draw_gene(
        axA, 8.65, 13.65, y, 0.46, PAL["gray_wash"],
        r"$\it{groES}$ / $\it{groEL}$ (or 100 bp)",
        tc=INK, ec=PAL["gray_bar"], lw=0.85,
    )
    draw_gene(axA, 13.85, 16.10, y, 0.46, PAL["gray_fill"], "ibpA / dnaK", tc=INK, italic=True)
    draw_gene(axA, 16.30, 18.45, y, 0.46, PAL["gray_fill"], "COG2127", tc=INK)
    axA.text(11.15, y + 0.34, "empty insertion site (no 16S)", ha="center", va="bottom", fontsize=11.8, color=INK)

    # Track 2: 16S-bearing phage
    y = 2.80
    draw_gene(axA, 5.35, 7.10, y, 0.48, PAL["slate"], "bS21", sublabel="73 aa, 0 co-mut.", ec=INK_BLACK)
    px = 7.60
    axA.plot([px, px, px + 0.55], [y, y + 0.36, y + 0.36], color=INK_BLACK, lw=1.0, zorder=4)
    axA.annotate(
        "", xy=(px + 0.62, y + 0.36), xytext=(px + 0.38, y + 0.36),
        arrowprops=dict(arrowstyle="-|>", color=INK_BLACK, lw=1.0, mutation_scale=8.5), zorder=4,
    )
    axA.text(px + 0.30, y + 0.44, r"P1/P2 $\sigma^{70}$", ha="center", va="bottom", fontsize=11.8, color=INK)
    axA.add_patch(Rectangle((8.55, y - 0.12), 0.42, 0.24, facecolor=PAL["vermilion_wash"], edgecolor=PAL["vermilion"], lw=0.90, zorder=3))
    draw_gene(
        axA, 9.00, 13.35, y, 0.48, PAL["vermilion"], "Phage 16S rRNA (1,532 bp)",
        sublabel="h45: TAGGG (G1509-C1526, G1510-C1525)", ec=PAL["vermilion_dark"],
    )
    axA.add_patch(Rectangle((13.55, y - 0.12), 0.55, 0.24, facecolor=PAL["vermilion_wash"], edgecolor=PAL["vermilion"], lw=0.90, zorder=3))
    axA.text(14.15, y - 0.26, "+24 nt trailer", ha="center", va="top", fontsize=11.8, color=PAL["vermilion_dark"])
    arc = MplPath(
        [(8.76, y + 0.14), (11.35, y + 0.94), (13.95, y + 0.14)],
        [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3],
    )
    axA.add_patch(PathPatch(arc, facecolor="none", edgecolor=PAL["vermilion"], lw=1.15, ls="--", zorder=4))
    axA.text(
        11.35, y + 0.58, "29/30-bp RNase III stem", ha="center", va="bottom",
        fontsize=11.8, color=PAL["vermilion_dark"], path_effects=HALO, zorder=6,
    )
    draw_gene(axA, 14.95, 17.25, y, 0.48, PAL["gray_fill"], "dnaK", sublabel="SD: AAGGAG", tc=INK, italic=True)
    axA.text(17.50, y, "no 23S / 5S", ha="left", va="center", fontsize=11.8, color=INK)

    # Track 3: Cellular sister operon
    y = 1.30
    draw_gene(
        axA, 5.75, 10.65, y, 0.48, PAL["teal"], "Cellular 16S (Operon_Cons10)",
        sublabel="TAGCC (10 polished; 0 TAGGG / 135 runs)", ec=PAL["teal_dark"],
    )
    axA.add_patch(Rectangle((10.85, y - 0.18), 2.75, 0.36, facecolor=PAL["teal_wash"], edgecolor=PAL["teal"], lw=0.85, zorder=3))
    axA.text(12.22, y, "ITS (252-263 bp)", ha="center", va="center", fontsize=11.8, color=PAL["teal_dark"], zorder=4)
    axA.text(12.22, y - 0.30, "tRNA-free", ha="center", va="top", fontsize=11.8, color=INK)
    draw_gene(
        axA, 13.80, 19.05, y, 0.48, PAL["teal_dark"], "Divergent 23S rRNA (~2.9 kb)",
        sublabel="~84-85% identity (matches 16S)", ec=PAL["teal_dark"], break_slash=True,
    )

    # Track 4: Short-read MAG chimera
    y = 0.00
    draw_gene(
        axA, 5.25, 9.65, y, 0.46, PAL["teal_light"],
        r"$\it{P.\,hahnii}$ ZE-4 (0-59.37 kb)",
        tc=INK, ec=PAL["teal"], break_slash=True,
    )
    draw_gene(axA, 9.78, 13.75, y, 0.46, PAL["vermilion"], "Phage 16S (49.3% GC)", ec=PAL["vermilion_dark"])
    draw_gene(
        axA, 13.88, 18.85, y, 0.46, PAL["gray_bar"],
        r"$\it{Maltschvirus}$ $\it{ibpA}$-COG2127 (39.0% GC)",
        tc=INK, ec=INK_BLACK,
    )
    axA.plot([9.72, 9.72], [y - 0.25, y - 0.52], color=INK_BLACK, lw=0.95)
    axA.text(
        9.72, y - 0.60, "MEGAHIT assembly chimera at conserved 5' 16S end",
        ha="center", va="top", fontsize=11.8, color=INK,
    )

    # ---- Panel B: Clean side-by-side 2D h45 secondary structures ----
    axB = fig.add_subplot(gs[1, 0])
    axB.set_xlim(-2.6, 17.6)
    axB.set_ylim(-1.6, 15.2)
    axB.axis("off")
    add_panel_label(axB, "B", x=-0.02, y=1.02)
    set_panel_title(axB, "Helix 45 (1506-1530) secondary structure & stem covariation", pad=12.0)

    def draw_stem(ax, x_off: float, title: str, sub: str, left_s: str, right_s: str, pairs: list[str],
                  hi_pairs: dict, g1530_col: str, var_notes: list, brackets: tuple = ()) -> None:
        xL, xR = x_off, x_off + 2.55
        dy = 0.96
        y0 = 0.75
        ys = [y0 + i * dy for i in range(10)]

        ax.text(x_off - 1.85, 13.80, title, fontsize=12.0, fontweight="bold", color=INK_BLACK)
        ax.text(x_off - 1.85, 12.95, sub, fontsize=11.8, color=INK)

        ax.plot([xL, xL], [ys[0] - 0.38, ys[-1]], color=RULE_LINE, lw=0.95, zorder=1)
        ax.plot([xR, xR], [ys[0] - 1.15, ys[-1]], color=RULE_LINE, lw=0.95, zorder=1)
        ax.text(xL, ys[0] - 0.65, "5'", ha="center", va="top", fontsize=11.8, color=INK)

        y30 = ys[0] - 0.92
        ax.add_patch(Circle((xR, y30), 0.36, facecolor=PAL["teal_wash"], edgecolor=g1530_col, lw=0.95, zorder=4))
        ax.text(xR, y30, "G", ha="center", va="center", fontsize=11.8, fontweight="bold", color=PAL["teal_dark"], zorder=5)
        ax.text(xR + 0.58, y30, "1530 (3')", ha="left", va="center", fontsize=11.8, color=INK)

        for i in range(10):
            y = ys[i]
            posL, posR = 1506 + i, 1529 - i
            sym = pairs[i]
            hi = hi_pairs.get(i)

            if sym == "=":
                ax.plot(
                    [xL + 0.45, xR - 0.45], [y, y],
                    color=hi[2] if hi else INK_BLACK, lw=1.40 if hi else 0.95, zorder=2,
                )
            elif sym == "o":
                ax.scatter([(xL + xR) / 2], [y], s=30, facecolor=INK_BLACK, edgecolor="none", zorder=3)

            for x, b, pos, side in [(xL, left_s[i], posL, -1), (xR, right_s[i], posR, 1)]:
                if hi:
                    fc, tc, ec = hi
                    ax.add_patch(Circle((x, y), 0.38, facecolor=fc, edgecolor=ec, lw=1.0, zorder=4))
                    ax.text(x, y, b, ha="center", va="center", fontsize=11.8, fontweight="bold", color=tc, zorder=5)
                else:
                    ax.add_patch(Circle((x, y), 0.34, facecolor=BG_WHITE, edgecolor="none", zorder=3))
                    ax.text(x, y, b, ha="center", va="center", fontsize=11.8, color=INK, zorder=5)

                if pos in (1506, 1509, 1510, 1512, 1514, 1521, 1524, 1525, 1526, 1527, 1529):
                    ax.text(
                        x + side * 0.56, y, str(pos),
                        ha="right" if side < 0 else "left", va="center",
                        fontsize=11.8,
                        fontweight="bold" if hi else "normal",
                        color=hi[2] if hi else INK,
                    )

        loop_xy = [
            (xL - 0.08, ys[-1] + 0.84), (xL + 0.72, ys[-1] + 1.50),
            (xR - 0.72, ys[-1] + 1.50), (xR + 0.08, ys[-1] + 0.84),
        ]
        lpts = [(xL, ys[-1])] + loop_xy + [(xR, ys[-1])]
        ax.plot([p[0] for p in lpts], [p[1] for p in lpts], color=RULE_LINE, lw=0.95, zorder=1)
        for (lx, ly), b in zip(loop_xy, "GGAA"):
            ax.add_patch(Circle((lx, ly), 0.34, facecolor=BG_WHITE, edgecolor="none", zorder=3))
            ax.text(lx, ly, b, ha="center", va="center", fontsize=11.8, fontweight="bold", color=INK, zorder=5)
        ax.text((xL + xR) / 2, ys[-1] + 2.00, "GGAA loop", ha="center", va="bottom", fontsize=11.8, color=INK)

        for y_row, dy_txt, txt, col in var_notes:
            yy = ys[y_row]
            ax.plot([xR + 1.90, xR + 2.35], [yy, yy + dy_txt], color=col, lw=0.95)
            ax.text(xR + 2.48, yy + dy_txt, txt, ha="left", va="center", fontsize=11.8, color=col, linespacing=1.22)

        for r_lo, r_hi, dy_txt, txt, col in brackets:
            ylo, yhi = ys[r_lo] - 0.14, ys[r_hi] + 0.14
            ym = (ylo + yhi) / 2.0
            xb = xR + 1.95
            ax.plot([xb - 0.16, xb, xb, xb - 0.16], [ylo, ylo, yhi, yhi], color=col, lw=1.05)
            ax.plot([xb, xb + 0.38], [ym, ym + dy_txt], color=col, lw=1.05)
            ax.text(
                xb + 0.50, ym + dy_txt, txt, ha="left", va="center", fontsize=11.8,
                fontweight="bold", color=col, linespacing=1.22,
            )

    draw_stem(
        axB, x_off=0.05,
        title=r"Cellular h45 ($\it{E.\,coli}$ 7K00)",
        sub=r"8 WC + 2 G-U (TAGCC in $\it{P.\,hahnii}$)",
        left_s="UAACCGUAGG",
        right_s="GUUGGCGUCC",
        pairs=["o", "=", "=", "=", "=", "=", "o", "=", "=", "="],
        hi_pairs={
            2: (PAL["teal_wash"], PAL["teal_dark"], PAL["teal"]),
            3: (PAL["teal"], BG_WHITE, PAL["teal_dark"]),
            4: (PAL["teal"], BG_WHITE, PAL["teal_dark"]),
        },
        g1530_col=PAL["teal"],
        var_notes=[],
    )

    draw_stem(
        axB, x_off=8.35,
        title="Phage remodeled h45 (TAGGG)",
        sub="8 WC + 2 G-U (Eur.); 7 WC + 3 G-U (TX)",
        left_s="UAGGGGUACC",
        right_s="GUCCCCGUGG",
        pairs=["o", "=", "=", "=", "=", "=", "o", "=", "=", "="],
        hi_pairs={
            3: (PAL["vermilion"], BG_WHITE, PAL["vermilion_dark"]),
            4: (PAL["vermilion"], BG_WHITE, PAL["vermilion_dark"]),
        },
        g1530_col=PAL["teal"],
        var_notes=[
            (8,  0.00, "Pond 611:\nG1514-C1521", INK),
            (5,  0.55, "TX & pond 611:\nC1524U (G-U)", INK),
        ],
        brackets=[
            (3, 4, -0.78, "G-C, G-C locked;\ndeletes K40 H-bonds", PAL["vermilion_dark"]),
        ],
    )

    # ---- Panel C: Real PyMOL ray-traced 3D cryo-EM close-up (native 1:1 aspect ratio) ----
    axC = fig.add_subplot(gs[1, 1])
    add_panel_label(axC, "C", x=-0.02, y=1.02)
    axC.axis("off")

    img_path = FIG_DIR / "7k00_h45_bs21_3d.png"
    anc_path = FIG_DIR / "7k00_h45_bs21_anchors.json"
    img = mpimg.imread(str(img_path))
    anchors = json.loads(anc_path.read_text(encoding="utf-8"))
    img_aspect = img.shape[1] / img.shape[0]

    axC.set_aspect("equal")
    axC.imshow(img, extent=[0.0, img_aspect, 0.0, 1.0], aspect="equal", zorder=1)
    axC.set_xlim(-0.24, img_aspect + 0.36)
    axC.set_ylim(-0.10, 1.12)
    set_panel_title(axC, "3D cryo-EM h45-bS21 interface (PDB 7K00, 2.0 A)", pad=12.0)

    def callout_3d(key: str, tx: float, ty: float, txt: str, col: str, ha: str = "left", bold: bool = False) -> None:
        ux, vy = anchors[key]
        ux_s = ux * img_aspect
        axC.annotate(
            txt, xy=(ux_s, vy), xytext=(tx, ty),
            ha=ha, va="center", fontsize=11.8,
            fontweight="bold" if bold else "normal",
            color=col, path_effects=HALO,
            arrowprops=dict(arrowstyle="-", color=col, lw=1.0, shrinkA=2, shrinkB=5),
            zorder=6,
        )

    callout_3d("G1525", -0.22, 0.78, "G1525 (-> C)\n3.4 A to K40", PAL["vermilion_dark"], ha="left", bold=True)
    callout_3d("G1526", -0.22, 0.45, "G1526 (-> C)\n2.5 A to K40", PAL["vermilion_dark"], ha="left", bold=True)
    callout_3d("U1527", -0.22, 0.16, "U1527 (C in beta-Pr.)\n3.6 A to T42", PAL["teal_dark"], ha="left", bold=False)
    callout_3d("Lys40",  0.86, 0.96, "bS21 Lys40", PAL["slate"], ha="left")
    callout_3d("Thr42",  0.50, 0.04, "bS21 Thr42", PAL["slate"], ha="center")
    callout_3d("G1530",  1.06, 0.77, "G1530\n2.4 A to K46", PAL["teal_dark"], ha="left")
    callout_3d("Lys46",  1.06, 0.38, "bS21 Lys46", PAL["slate"], ha="left")

    axC.text(0.42, 0.98, "16S h45 (teal)", fontsize=11.8, fontweight="bold", color=PAL["teal_dark"], path_effects=HALO, zorder=6)
    axC.text(0.95, 0.06, "bS21 helix (slate)", fontsize=11.8, fontweight="bold", color=PAL["slate"], path_effects=HALO, zorder=6)

    return save_pub_fig(fig, str(FIG_DIR / "fig1_locus_and_h45_structure"))


# ============================================================================
# FIGURE 2: U1498 linkage (A), Pond 611 census (B), 3' cliff (C), Mixture (D)
# ============================================================================
def make_fig2() -> tuple[str, str]:
    fig = plt.figure(figsize=(17.0, 11.4), facecolor=BG_WHITE)
    gs = GridSpec(
        2, 3, figure=fig,
        height_ratios=[0.95, 1.05],
        width_ratios=[1.08, 1.05, 1.0],
        hspace=0.44, wspace=0.42,
        left=0.05, right=0.98, top=0.93, bottom=0.08,
    )

    # ---- Panel A: Dot-identity alignment ----
    axA = fig.add_subplot(gs[0, :])
    axA.axis("off")

    ref_seq = "GGGTAAAGTCGTAACAAGGTAGGGGTACCGGAAGGTGCCCCTGGATCACCTCCTTTCTAGAGAAT"
    i_u1498 = ref_seq.index("TAACAAGG")
    i_1509 = ref_seq.index("TAGGGG") + 3
    i_1525 = ref_seq.index("CCCCTGG") + 1
    i_asd = ref_seq.index("ATCACCTCCTTT")
    i_tr = i_asd + len("ATCACCTCCTTT")

    seqs = [
        ("Pond DNA phage",      "SRR33770517_860146 (ka:f=7.4)",
         "GGGTAAAGTCGTAACAAGGTAGGGGTACCGGAAGGTGCCCCTGGATCACCTCCTTTCTAGAGAAT", "phage_dna", r"$\rightarrow$ phage $\it{dnaK}$"),
        ("Pond RNA phage 1",    "SRR12063583_55071 (ka:f=3.7)",
         "GGGTAAAGTCGTAACAAGGTAGGGGTACCGGAAGGTGCCCCTGGATCACCTCCTTTCTAGAAGAT", "phage_rna", "+24 nt uncut trailer"),
        ("Pond RNA phage 2",    "SRR12063611_535088 (ka:f=4.4)",
         "GGGTAAAGTCGTAACAAGGTAGGGGTAGCGGAAGCTGTCCCTGGATCACCTCCTTTCTAGAGAAT", "phage_rna", "+24 nt uncut trailer"),
        ("Pond RNA (98.1% id)", "SRR12063567_598049 (116 bp, ka:f=2.0)",
         "GGGTAAAGTCGAAACAAGGTAGC..........................................", "cell_meth", "U1498A, C1509 (TAGC)"),
        ("Cellular operon",     "PRJNA780327 Operon_Cons10 (4.1 kb)",
         "GGGTAAAGTCGTAACAAGGTAGCCGTAGCGGAAGCTGCGGCTGGATCACCTCCTTTCTAGAGAAT", "cell_dna",  "-> ITS (252-263 bp) -> 23S"),
    ]
    n_cols = len(ref_seq)
    axA.set_xlim(-27.5, n_cols + 18.5)
    axA.set_ylim(-0.65, 6.20)
    set_panel_title(axA, "Per-molecule U1498 methylation & h45 linkage across German pond assemblies", pad=12.0)

    axA.add_patch(Rectangle((i_u1498 - 0.5, -0.35), 1.0, 5.20, facecolor=PAL["indigo_wash"], edgecolor="none", zorder=1))
    axA.add_patch(Rectangle((i_1509 - 0.5,  -0.35), 2.0, 5.20, facecolor=PAL["vermilion_wash"], edgecolor="none", zorder=1))
    axA.add_patch(Rectangle((i_1525 - 0.5,  -0.35), 2.0, 5.20, facecolor=PAL["vermilion_wash"], edgecolor="none", zorder=1))
    axA.add_patch(Rectangle((i_tr - 0.5,    -0.35), n_cols - i_tr, 5.20, facecolor=PAL["gray_wash"], edgecolor="none", zorder=1))

    axA.plot([-0.5, n_cols - 0.5], [4.95, 4.95], color=INK_BLACK, lw=0.85)
    for col_i, coord, top_lbl, col_c in [
        (i_u1498,                   "1498",    "RsmE",        PAL["indigo_dark"]),
        (i_1509 + 0.5,              "1509-10", "h45 (GG/CC)", PAL["vermilion_dark"]),
        (i_1525 + 0.5,              "1525-26", "bS21 patch",  PAL["vermilion_dark"]),
        (i_asd + 5.5,               "1531-42", "anti-SD",     INK),
        ((i_tr + n_cols - 1) / 2.0, "+1..+9",  "3' trailer",  INK),
    ]:
        axA.plot([col_i, col_i], [4.95, 5.10], color=INK_BLACK, lw=0.85)
        axA.text(
            col_i, 5.20, coord, ha="center", va="bottom", fontsize=11.8,
            fontweight="bold" if col_c != INK else "normal", color=col_c,
        )
        axA.text(col_i, 5.75, top_lbl, ha="center", va="bottom", fontsize=11.8, color=col_c)

    key_cols = {i_u1498, i_1509, i_1509 + 1, i_1525, i_1525 + 1}
    for row_i, (name, sub, seq, kind, rnote) in enumerate(seqs):
        y = 4.25 - row_i * 1.00
        is_rna = kind in ("phage_rna", "cell_meth")
        badge_fc = PAL["vermilion_wash"] if kind == "phage_rna" else (PAL["indigo_wash"] if kind == "cell_meth" else PAL["gray_wash"])
        badge_tc = PAL["vermilion_dark"] if kind == "phage_rna" else (PAL["indigo_dark"] if kind == "cell_meth" else INK)
        axA.add_patch(Rectangle((-27.2, y - 0.28), 3.6, 0.56, facecolor=badge_fc, edgecolor="none", zorder=2))
        axA.text(
            -25.4, y, "RNA" if is_rna else "DNA", ha="center", va="center",
            fontsize=11.8, fontweight="bold", color=badge_tc, zorder=3,
        )

        axA.text(-1.2, y + 0.18, name, ha="right", va="center", fontsize=11.8, fontweight="bold", color=INK_BLACK)
        axA.text(-1.2, y - 0.22, sub, ha="right", va="center", fontsize=11.8, color=INK)

        for ci, ch in enumerate(seq):
            if ch == ".":
                continue
            bg, fg, fw = None, INK, "normal"
            show_ch = ch
            if row_i > 0 and ch == ref_seq[ci] and ci not in key_cols and ci < i_tr:
                show_ch = "."
                fg = PAL["slate"]
            elif row_i > 0 and ch != ref_seq[ci] and ci not in key_cols and ci < i_tr:
                fg, fw = INK_BLACK, "bold"

            if ci == i_u1498:
                if ch == "A":
                    bg, fg, fw = PAL["indigo"], BG_WHITE, "bold"
                else:
                    fg, fw = INK_BLACK, "bold"
            elif ci in (i_1509, i_1509 + 1):
                bg, fg, fw = (PAL["vermilion"], BG_WHITE, "bold") if ch == "G" else (PAL["teal"], BG_WHITE, "bold")
            elif ci in (i_1525, i_1525 + 1):
                bg, fg, fw = (PAL["vermilion"], BG_WHITE, "bold") if kind.startswith("phage") else (PAL["teal"], BG_WHITE, "bold")
            elif ci >= i_tr and kind == "phage_rna":
                fg, fw = PAL["vermilion_dark"], "bold"

            if bg:
                axA.add_patch(Rectangle((ci - 0.45, y - 0.34), 0.90, 0.68, facecolor=bg, edgecolor="none", zorder=2))
            axA.text(ci, y, show_ch, ha="center", va="center", fontsize=11.8, family="monospace", fontweight=fw, color=fg, zorder=3)

        if kind == "cell_meth":
            axA.text(
                i_1509 + 2.2, y, "unitig terminates at C1509", ha="left", va="center",
                fontsize=11.8, fontstyle="italic", color=INK, zorder=3,
            )

        rcol = PAL["indigo_dark"] if kind == "cell_meth" else (PAL["vermilion_dark"] if kind == "phage_rna" else INK)
        axA.text(
            n_cols + 0.8, y, rnote, ha="left", va="center", fontsize=11.8,
            fontweight="bold" if kind in ("cell_meth", "phage_rna") else "normal", color=rcol,
        )

    # ---- Panel B: Clade-pure U1498 methylation rates in pond SRR12063611 ----
    axB = fig.add_subplot(gs[1, 0])
    clean_ax(axB)

    fig.text(0.015, 0.945, "A", fontsize=18.0, fontweight="bold", color=INK_BLACK, va="bottom", ha="left")
    fig.text(0.015, 0.465, "B", fontsize=18.0, fontweight="bold", color=INK_BLACK, va="bottom", ha="left")

    labels = [
        "Phage TAGGG\n(535088+5424699)",
        "Sister TAGCC\n(6060194 clade)",
        "Sister TAGCC\n(GATGACT, C1509)",
        "Top GATGACT\nsub-lineage",
    ]
    pcts = np.array([0.0, 15.5, 27.4, 43.6])
    depths = ["0.0 / 5.9", "4.6 / 29.6", "6.8 / 24.8", "6.5 / 14.9"]
    ypos = np.arange(len(labels))[::-1]

    for i in range(len(labels)):
        if i == 0:
            axB.scatter([0.0], [ypos[i]], s=80, facecolor=PAL["vermilion"], edgecolor=BG_WHITE, lw=1.0, zorder=5, clip_on=False)
            axB.text(
                2.0, ypos[i], f"0.0% ({depths[i]} ka:f)", va="center", ha="left",
                fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
            )
        else:
            axB.barh(ypos[i], pcts[i], height=0.52, color=PAL["indigo"], edgecolor=INK_BLACK, lw=0.6, zorder=3)
            axB.text(
                pcts[i] + 1.6, ypos[i], f"{pcts[i]:.1f}% ({depths[i]})", va="center", ha="left",
                fontsize=11.8, color=INK,
            )

    axB.set_yticks(ypos)
    axB.set_yticklabels(labels, fontsize=11.8)
    axB.set_xlim(0, 78)
    axB.set_xticks([0, 20, 40, 60])
    axB.set_xlabel("U1498 RT-mismatch rate (%)", fontsize=12.0)
    set_panel_title(axB, "Same-pond U1498 methylation\n(SRR12063611, clade-pure unitigs)", pad=12.0)

    # ---- Panel C: Empirical 3'-end maturation cliff control ----
    axC = fig.add_subplot(gs[1, 1])
    clean_ax(axC)
    add_panel_label(axC, "C", x=-0.18, y=1.05)

    offs, k611, k583 = [], [], []
    with (DATA_DIR / "trailer_maturation_cliff.tsv").open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            off = int(row["offset_nt"])
            if -10 <= off <= 24:
                offs.append(off)
                k611.append(float(row["SRR12063611_max_ka"]))
                k583.append(float(row["SRR12063583_max_ka"]))
    offs_arr = np.array(offs)
    k611_arr = np.array(k611)
    k583_arr = np.array(k583)
    idx0 = int(np.where(offs_arr == 0)[0][0])
    r611 = np.where(k611_arr > 0, 100.0 * k611_arr / k611_arr[idx0], 0.011)
    r583 = np.where(k583_arr > 0, 100.0 * k583_arr / k583_arr[idx0], 0.011)

    axC.axhspan(0.007, 0.018, facecolor=PAL["gray_wash"], edgecolor="none", zorder=0)
    axC.text(-9.5, 0.011, "ND (<0.02%)", fontsize=11.8, color=INK, va="center", ha="left")
    axC.axvline(0, color=REF_LINE, lw=0.90, ls=":", zorder=1)
    axC.axvline(24, color=PAL["vermilion_light"], lw=1.0, ls="--", zorder=1)

    axC.plot(offs_arr, r611, color=PAL["teal"], lw=2.0, ls="-", label=r"$\it{P.\,hahnii}$ (pond 611)", zorder=3)
    axC.plot(offs_arr, r583, color=PAL["teal_dark"], lw=1.7, ls="--", label=r"$\it{P.\,hahnii}$ (pond 583)", zorder=3)
    axC.plot([0, 24], [100.0, 100.0], color=PAL["vermilion"], lw=2.0, ls="-", label="Phage TAGGG (pond 611)", zorder=4)
    axC.plot([0, 24], [100.0, 84.6], color=PAL["vermilion_dark"], lw=1.8, ls="--", label="Phage TAGGG (pond 583)", zorder=4)
    axC.scatter([24, 24], [100.0, 84.6], s=55, facecolor=[PAL["vermilion"], PAL["vermilion_dark"]], edgecolor=BG_WHITE, lw=0.9, zorder=5)

    axC.annotate(
        "RNase III arrest\n(0 spacer reads)", xy=(24, 84.6), xytext=(15.5, 18.0),
        fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"], ha="center",
        path_effects=HALO, arrowprops=dict(arrowstyle="-", color=PAL["vermilion_dark"], lw=0.95), zorder=6,
    )
    axC.annotate(
        "17-67x cliff", xy=(9.5, 0.24), xytext=(16.8, 1.5),
        fontsize=11.8, color=PAL["teal_dark"], ha="center",
        path_effects=HALO, arrowprops=dict(arrowstyle="-", color=PAL["teal_dark"], lw=0.95), zorder=6,
    )

    axC.set_yscale("log")
    axC.set_xlim(-10.5, 27.0)
    axC.set_ylim(0.007, 480)
    axC.set_xticks([-10, 0, 8, 16, 24])
    axC.set_xticklabels(["-10", "0\n(3' end)", "+8", "+16", "+24"], fontsize=11.8)
    axC.set_yticks([0.1, 1, 10, 100])
    axC.set_yticklabels(["0.1", "1", "10", "100"], fontsize=11.8)
    axC.set_xlabel("Position past ATCACCTCCTTT (nt)", fontsize=12.0)
    axC.set_ylabel("Relative 31-mer depth (%)", fontsize=12.0)
    set_panel_title(axC, "3'-trailer maturation control\n(ponds 611 & 583)", pad=12.0)
    axC.legend(loc="lower left", bbox_to_anchor=(0.01, 0.08), handlelength=1.4, fontsize=11.8, frameon=False)

    # ---- Panel D: Two-source mixture model ----
    axD = fig.add_subplot(gs[1, 2])
    clean_ax(axD)
    add_panel_label(axD, "D", x=-0.18, y=1.05)

    f_pct = np.logspace(-2, 0.5, 300)
    f = f_pct / 100.0
    for r_ph, col, ls, lw, lbl in [
        (0.0010, REF_LINE, "--", 1.4, r"$r_{\mathrm{phage}} = 0.001$"),
        (0.0025, PAL["teal"], "-", 2.0, r"$r_{\mathrm{phage}} = 0.0025$"),
        (0.0050, PAL["slate"], ":", 1.5, r"$r_{\mathrm{phage}} = 0.005$"),
    ]:
        r_tot = f * 1.0 + (1.0 - f) * r_ph
        e_tot = 100.0 * (f * 1.0 * 0.60) / r_tot
        axD.plot(f_pct, e_tot, color=col, lw=lw, ls=ls, label=lbl, zorder=3)

    axD.axhline(29.9, color=PAL["vermilion_light"], lw=1.2, ls="--", zorder=2)
    axD.text(0.0115, 32.0, "Pooled RNA (29.9%)", fontsize=11.8, color=PAL["vermilion_dark"], ha="left", va="bottom", path_effects=HALO)
    axD.plot([0.25, 0.25], [0, 30.0], color=REF_LINE, lw=0.95, ls="--", zorder=2)
    axD.scatter([0.25], [30.0], s=65, facecolor=PAL["vermilion"], edgecolor=BG_WHITE, lw=1.0, zorder=5)
    axD.text(
        0.33, 6.0,
        r"$f_{\mathrm{cell}} = 0.25\%$" + "\n" + r"$R_{\mathrm{tot}}$ = 1/200x" + "\n" + r"$E_{\mathrm{tot}}$ = 30.0%",
        fontsize=11.8, color=INK, ha="left", va="bottom", linespacing=1.25, path_effects=HALO,
    )

    axD.set_xscale("log")
    axD.set_xlim(0.01, 3.0)
    axD.set_ylim(0, 68)
    axD.set_xticks([0.01, 0.05, 0.25, 1.0])
    axD.set_xticklabels(["0.01%", "0.05%", "0.25%", "1%"], fontsize=11.8)
    axD.set_yticks([0, 20, 40, 60])
    axD.set_xlabel(r"Cellular DNA share ($f_{\mathrm{cell}}$)", fontsize=12.0)
    axD.set_ylabel("Bulk U1498 mismatch (%)", fontsize=12.0)
    set_panel_title(
        axD, "Two-source mixture model\n" + r"($m_{\mathrm{phage}}$ = 0%, $m_{\mathrm{cell}}$ = 60%)",
        pad=12.0,
    )
    axD.legend(loc="upper left", handlelength=1.5, fontsize=11.8, frameon=False)

    return save_pub_fig(fig, str(FIG_DIR / "fig2_u1498_tiebreaker"))


# ============================================================================
# FIGURE 3: 3D Nucleobase-Contact Forest Plot (A) & RBS Usage w/ Wilson CIs (B)
# ============================================================================
def make_fig3() -> tuple[str, str]:
    fig = plt.figure(figsize=(16.6, 7.6), facecolor=BG_WHITE)
    gs = GridSpec(
        1, 2, figure=fig,
        width_ratios=[1.12, 1.05],
        wspace=0.34,
        left=0.22, right=0.98, top=0.88, bottom=0.14,
    )

    # ---- Panel A: Cleveland dot-and-whisker forest plot ----
    axA = fig.add_subplot(gs[0, 0])
    clean_ax(axA)
    add_panel_label(axA, "A", x=-0.42, y=1.06)

    cats = [
        (r"Conserved ($\it{E.\,coli}$ = $\it{P.\,hahnii}$)",      195, 1162, PAL["slate"],           ""),
        ("All 16S sites (pos 30-1479)",                           214, 1429, PAL["slate"],           ""),
        (r"Cellular diffs ($\it{P.\,hahnii}$ vs $\it{E.\,coli}$)", 19,  247, PAL["teal"],            ""),
        (r"All phage diffs (CBBGJA vs $\it{P.\,hahnii}$)",         14,  247, PAL["vermilion_light"], ""),
        ("Within-clade polymorphic",                                5,   99, PAL["vermilion"],       r"  ($\it{P}$ = $3.9\times 10^{-4}$)"),
        ("Fixed ancestral clade",                                   1,   61, PAL["vermilion"],       r"  ($\it{P}$ = $2.7\times 10^{-4}$)"),
        ("CBBGJA-private (vs 4 clones)",                            0,   16, PAL["vermilion_dark"],  r"  ($\it{P}$ = 0.23)"),
    ]
    y = np.arange(len(cats))[::-1]
    bg_pct = 195 / 1162 * 100.0
    axA.axvline(bg_pct, color=REF_LINE, lw=1.0, ls="--", zorder=1)
    axA.text(bg_pct - 0.6, 6.45, "conserved (16.8%)", fontsize=11.8, color=INK, va="bottom", ha="right")

    x_col = 22.0
    for i, (lbl, k, n, col, ptxt) in enumerate(cats):
        pct = 100.0 * k / n
        lo, hi = wilson_ci(k, n)
        lo_p, hi_p = lo * 100, hi * 100
        axA.axhline(y[i], color=PAL["gray_wash"], lw=1.0, zorder=0)
        axA.plot([lo_p, hi_p], [y[i], y[i]], color=col, lw=1.7, zorder=3)
        axA.plot([lo_p, lo_p], [y[i] - 0.13, y[i] + 0.13], color=col, lw=1.1, zorder=3)
        axA.plot([hi_p, hi_p], [y[i] - 0.13, y[i] + 0.13], color=col, lw=1.1, zorder=3)
        axA.scatter([pct], [y[i]], s=58, facecolor=col, edgecolor=BG_WHITE, lw=0.8, zorder=5)

        axA.text(
            x_col, y[i], f"{pct:4.1f}% ({k}/{n}){ptxt}",
            va="center", ha="left", fontsize=11.8,
            fontweight="bold" if i in (4, 5) else "normal",
            color=PAL["vermilion_dark"] if i >= 4 else INK,
        )

    axA.set_yticks(y)
    axA.set_yticklabels([c[0] for c in cats], fontsize=11.8)
    axA.set_ylim(-0.65, 7.05)
    axA.set_xlim(-1.5, 49.0)
    axA.set_xticks([0, 5, 10, 15, 20])
    axA.set_xlabel("Direct 3D nucleobase contacts <= 4.0 A (% +/- 95% CI)", fontsize=12.0)
    set_panel_title(axA, "3D nucleobase-contact depletion (PDB 7K00)", pad=14.0)

    # ---- Panel B: Canonical Shine-Dalgarno RBS usage ----
    axB = fig.add_subplot(gs[0, 1])
    clean_ax(axB)
    add_panel_label(axB, "B", x=-0.14, y=1.06)

    xs = np.array([0.0, 1.15, 2.35, 3.75, 4.85, 5.95, 7.05])
    xlabels = ["3-nt SD\n(-18..-4)", "4-5 nt\nSD", "Virion/late\n4-5 nt SD", "AAGGA", "AGGAG", "AAAGG", "GGAGA"]

    host_kn = [(1263, 2289), (631, 2289), None, (195, 2289), (166, 2289), (150, 2289), (146, 2289)]
    phage_kn = [(285, 431), (179, 431), (2, 10), (83, 431), (60, 431), (52, 431), (48, 431)]

    w = 0.40
    gap = 0.03
    axB.axvline(3.05, color=REF_LINE, lw=0.95, ls="--", zorder=1)
    axB.text(1.15, 77.5, "Summary SD classes", ha="center", va="bottom", fontsize=11.8, color=INK)
    axB.text(5.40, 77.5, "Top 5-mers (-16..-5)", ha="center", va="bottom", fontsize=11.8, color=INK)

    for idx, (x0, h_kn, p_kn) in enumerate(zip(xs, host_kn, phage_kn)):
        if h_kn is not None:
            hk, hn = h_kn
            hp = 100.0 * hk / hn
            hlo, hhi = wilson_ci(hk, hn)
            axB.bar(
                x0 - w / 2 - gap, hp, width=w, color=PAL["teal"], edgecolor=INK_BLACK, lw=0.5,
                label=r"$\it{P.\,hahnii}$ ZE-4 ($\it{n}$ = 2,289)" if idx == 0 else None, zorder=3,
            )
            axB.errorbar(
                x0 - w / 2 - gap, hp, yerr=[[hp - hlo * 100], [hhi * 100 - hp]],
                fmt="none", ecolor=PAL["teal_dark"], elinewidth=1.1, capsize=2.8, zorder=4,
            )

            pk, pn = p_kn
            pp = 100.0 * pk / pn
            plo, phi = wilson_ci(pk, pn)
            axB.bar(
                x0 + w / 2 + gap, pp, width=w, color=PAL["vermilion"], edgecolor=INK_BLACK, lw=0.5,
                label=r"Phage LR796341.1 ($\it{n}$ = 431)" if idx == 0 else None, zorder=3,
            )
            axB.errorbar(
                x0 + w / 2 + gap, pp, yerr=[[pp - plo * 100], [phi * 100 - pp]],
                fmt="none", ecolor=PAL["vermilion_dark"], elinewidth=1.1, capsize=2.8, zorder=4,
            )

            if idx >= 3:
                ratio = pp / hp
                axB.text(
                    x0, phi * 100 + 2.4, f"{ratio:.1f}x", ha="center", va="bottom",
                    fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
                )
        else:
            pk, pn = p_kn
            pp = 100.0 * pk / pn
            plo, phi = wilson_ci(pk, pn)
            axB.bar(
                x0, pp, width=w * 1.15, color=PAL["vermilion_wash"], edgecolor=PAL["vermilion"], lw=1.1,
                label=r"LR796341.1 virion/late ($\it{n}$ = 10)", zorder=3,
            )
            axB.errorbar(
                x0, pp, yerr=[[pp - plo * 100], [phi * 100 - pp]],
                fmt="none", ecolor=PAL["vermilion_dark"], elinewidth=1.1, capsize=3.0, zorder=4,
            )
            axB.text(x0, phi * 100 + 2.2, "20%", ha="center", va="bottom", fontsize=11.8, color=INK)

    axB.set_xticks(xs)
    axB.set_xticklabels(xlabels, fontsize=11.8)
    axB.set_xlim(-0.65, 7.75)
    axB.set_ylim(0, 86)
    axB.set_yticks([0, 20, 40, 60, 80])
    axB.set_ylabel("CDSs containing motif (% +/- 95% CI)", fontsize=12.0)
    set_panel_title(axB, "Canonical Shine-Dalgarno RBS usage", pad=14.0)
    axB.legend(loc="upper right", bbox_to_anchor=(1.02, 0.90), handlelength=1.2, fontsize=11.8, frameon=False)

    return save_pub_fig(fig, str(FIG_DIR / "fig3_3d_conservation_and_rbs"))


def main() -> None:
    apply_pub_style()
    outputs = [make_fig1(), make_fig2(), make_fig3()]
    for png, svg in outputs:
        print(f"VERIFIED (>=11.8 pt) & wrote {png} ({os.path.getsize(png)/1024:.1f} KB) and {svg} ({os.path.getsize(svg)/1024:.1f} KB)")


if __name__ == "__main__":
    main()
