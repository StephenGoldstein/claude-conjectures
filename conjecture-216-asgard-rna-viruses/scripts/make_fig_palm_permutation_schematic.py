#!/usr/bin/env python3
"""Generate publication-grade schematic of canonical A-B-C vs. circularly permuted C-A-B RdRp palm order."""
from __future__ import annotations

import os
import sys
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from _paths import FIGURES_DIR
from _pub_style import (
    BG_WHITE,
    INK,
    INK_BLACK,
    PAL,
    RULE_LINE,
    add_panel_label,
    apply_pub_style,
    save_pub_fig,
    set_panel_title,
)

apply_pub_style()

OUT_STEM = str(FIGURES_DIR / "fig_palm_permutation_schematic")

fig = plt.figure(figsize=(13.2, 5.4), dpi=300, facecolor=BG_WHITE)
gs = GridSpec(
    1, 2,
    figure=fig,
    left=0.02, right=0.985, top=0.88, bottom=0.06,
    wspace=0.12,
    width_ratios=[1.34, 0.96],
)

# =========================================================================
# Panel A: Linear domain order (A-B-C vs. C-A-B) with sharp rectangles
# =========================================================================
ax_a = fig.add_subplot(gs[0, 0])
ax_a.set_xlim(0, 10.2)
ax_a.set_ylim(0.0, 6.2)
ax_a.axis("off")

add_panel_label(ax_a, "A", x=-0.01, y=1.03, fontsize=18.0)
set_panel_title(ax_a, "Linear palm order: canonical A-B-C vs. permuted C-A-B", pad=12.0, fontsize=13.5)


def draw_gene_bar(ax, y: float, blocks, label_top: str, label_sub: str, labels_below: bool = False):
    if not labels_below:
        ax.text(0.45, y + 0.90, label_top, fontsize=12.2, fontweight="bold", color=INK_BLACK, va="bottom", ha="left")
        ax.text(0.45, y + 0.52, label_sub, fontsize=11.8, fontweight="normal", color=INK, va="bottom", ha="left")
    else:
        ax.text(0.45, y - 0.54, label_top, fontsize=12.2, fontweight="bold", color=INK_BLACK, va="top", ha="left")
        ax.text(0.45, y - 0.94, label_sub, fontsize=11.8, fontweight="normal", color=INK, va="top", ha="left")

    ax.plot([0.38, 9.72], [y, y], color=INK_BLACK, linewidth=1.8, zorder=1)
    ax.text(0.08, y, "N", fontsize=12.0, fontweight="bold", color=INK_BLACK, va="center", ha="left")
    ax.text(9.84, y, "C", fontsize=12.0, fontweight="bold", color=INK_BLACK, va="center", ha="left")
    centers = {}
    for x0, w, txt, sub, col, txt_col in blocks:
        is_motif = col in (PAL["indigo"], PAL["teal"], PAL["vermilion"])
        rect = Rectangle(
            (x0, y - 0.40), w, 0.80,
            facecolor=col,
            edgecolor=INK_BLACK,
            linewidth=1.05 if is_motif else 0.90,
            zorder=3,
        )
        ax.add_patch(rect)
        if sub:
            ax.text(x0 + w / 2, y + 0.14, txt, fontsize=12.0, fontweight="bold", color=txt_col, ha="center", va="center", zorder=4)
            ax.text(x0 + w / 2, y - 0.19, sub, fontsize=11.8, fontweight="normal", color=txt_col, ha="center", va="center", zorder=4)
        else:
            ax.text(x0 + w / 2, y, txt, fontsize=12.0, fontweight="bold", color=txt_col, ha="center", va="center", zorder=4)
        centers[txt] = (x0 + w / 2, y)
    return centers


blocks_abc = [
    (0.45, 1.95, "Fingers", "", PAL["gray_fill"], INK_BLACK),
    (2.65, 1.48, "Motif A", "D-x4-E", PAL["indigo"], BG_WHITE),
    (4.38, 1.48, "Motif B", "SGx3T", PAL["teal"], BG_WHITE),
    (6.11, 1.48, "Motif C", "GDD", PAL["vermilion"], BG_WHITE),
    (7.84, 1.80, "Thumb", "", PAL["gray_fill"], INK_BLACK),
]
c_abc = draw_gene_bar(
    ax_a, 4.72, blocks_abc,
    "Canonical A-B-C (ancestral; ~99% of RNA viruses)",
    "98.1% of anoxic sediment, soil & hot-spring SG025 (L1a/L1b)",
    labels_below=False,
)

blocks_cab = [
    (0.45, 1.95, "Fingers", "", PAL["gray_fill"], INK_BLACK),
    (2.65, 1.48, "Motif C", "GDD", PAL["vermilion"], BG_WHITE),
    (4.38, 1.48, "Motif A", "D-x4-E", PAL["indigo"], BG_WHITE),
    (6.11, 1.48, "Motif B", "SGx3T", PAL["teal"], BG_WHITE),
    (7.84, 1.80, "Thumb", "", PAL["gray_fill"], INK_BLACK),
]
c_cab = draw_gene_bar(
    ax_a, 2.38, blocks_cab,
    "Permuted C-A-B (derived single-origin clade)",
    "96.3% of open-ocean seawater SG025 (GBH21712.1; OR = 1,383)",
    labels_below=True,
)

# Clean arrows in central corridor
arr_c = FancyArrowPatch(
    (c_abc["Motif C"][0], 4.26),
    (c_cab["Motif C"][0], 2.84),
    connectionstyle="arc3,rad=0.16",
    arrowstyle="-|>,head_length=8,head_width=5",
    color=PAL["vermilion"], linewidth=2.1, zorder=5,
)
ax_a.add_patch(arr_c)

for key, col in (("Motif A", PAL["indigo"]), ("Motif B", PAL["teal"])):
    arr = FancyArrowPatch(
        (c_abc[key][0], 4.26),
        (c_cab[key][0], 2.84),
        connectionstyle="arc3,rad=-0.10",
        arrowstyle="-|>,head_length=6.5,head_width=4",
        color=col, linewidth=1.4, linestyle="--", zorder=2,
    )
    ax_a.add_patch(arr)

ax_a.text(
    7.60, 3.55,
    "Single flip\n(SH-aLRT 99.9%)",
    fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"], ha="left", va="center",
)

# Shared-supergroup anchor line at bottom
ax_a.plot([0.45, 9.65], [1.02, 1.02], color=RULE_LINE, linewidth=1.0)
ax_a.text(
    0.45, 0.84,
    "Same Supergroup025: shared novel ORF1 fold, homologous RdRp palm (TM = 0.80),\n"
    "and conserved AGWD ORF_mid (21.5% med. ID in L1b/C-A-B; -4 nt ATGA coupling)",
    fontsize=11.8, fontweight="normal", color=INK, va="top", ha="left", linespacing=1.35,
)

# =========================================================================
# Panel B: Identical 3D Catalytic Pocket (clean open white space, zero boxes)
# =========================================================================
ax_b = fig.add_subplot(gs[0, 1])
ax_b.set_xlim(0, 7.6)
ax_b.set_ylim(0.0, 6.2)
ax_b.axis("off")

add_panel_label(ax_b, "B", x=-0.03, y=1.03, fontsize=18.0)
set_panel_title(ax_b, "Preserved 3D catalytic pocket (triad 0.16 Å)", pad=12.0, fontsize=13.5)

posA = (1.65, 2.75)
posB = (5.95, 3.60)
posC = (3.80, 4.95)

# Canonical A -> B -> C solid black path
w_ab = FancyArrowPatch(
    (2.50, 2.86), (5.08, 3.42),
    connectionstyle="arc3,rad=-0.04",
    arrowstyle="-|>,head_length=7,head_width=4.5",
    color=INK_BLACK, linewidth=1.9, zorder=2,
)
w_bc = FancyArrowPatch(
    (5.55, 4.04), (4.66, 4.82),
    connectionstyle="arc3,rad=0.22",
    arrowstyle="-|>,head_length=7,head_width=4.5",
    color=INK_BLACK, linewidth=1.9, zorder=2,
)
ax_b.add_patch(w_ab)
ax_b.add_patch(w_bc)

# Permuted C -> A -> B dashed vermilion path
w_ca = FancyArrowPatch(
    (2.94, 4.78), (1.84, 3.22),
    connectionstyle="arc3,rad=0.24",
    arrowstyle="-|>,head_length=7,head_width=4.5",
    color=PAL["vermilion"], linewidth=1.9, linestyle="--", zorder=2,
)
w_ab2 = FancyArrowPatch(
    (2.42, 2.44), (5.45, 3.16),
    connectionstyle="arc3,rad=0.25",
    arrowstyle="-|>,head_length=7,head_width=4.5",
    color=PAL["vermilion"], linewidth=1.9, linestyle="--", zorder=2,
)
ax_b.add_patch(w_ca)
ax_b.add_patch(w_ab2)

for (x, y), lbl, sub, col in [
    (posA, "Motif A", "D-x4-E", PAL["indigo"]),
    (posB, "Motif B", "SGx3T", PAL["teal"]),
    (posC, "Motif C", "GDD", PAL["vermilion"]),
]:
    rect = Rectangle(
        (x - 0.80, y - 0.42), 1.60, 0.84,
        facecolor=col, edgecolor=INK_BLACK, linewidth=1.05, zorder=4,
    )
    ax_b.add_patch(rect)
    ax_b.text(x, y + 0.14, lbl, fontsize=12.0, fontweight="bold", color=BG_WHITE, ha="center", va="center", zorder=5)
    ax_b.text(x, y - 0.19, sub, fontsize=11.8, fontweight="normal", color=BG_WHITE, ha="center", va="center", zorder=5)

# Catalytic Mg2+ ions with generous clearance above A->B arrow
for mx, my in ((3.16, 4.08), (3.70, 4.14)):
    mg = Circle((mx, my), 0.18, facecolor=PAL["amber_fill"], edgecolor=INK_BLACK, linewidth=1.0, zorder=5)
    ax_b.add_patch(mg)
ax_b.text(3.43, 3.78, r"$2\times\mathrm{Mg}^{2+}$", fontsize=11.8, fontweight="bold", color=INK_BLACK, ha="center", va="top", zorder=5)

# Clean horizontal legend below pocket
ax_b.plot([0.78, 1.38], [1.62, 1.62], color=INK_BLACK, linewidth=1.9)
ax_b.text(1.50, 1.62, "Canonical A-B-C", fontsize=11.8, fontweight="normal", color=INK_BLACK, va="center", ha="left")
ax_b.plot([4.08, 4.68], [1.62, 1.62], color=PAL["vermilion"], linewidth=1.9, linestyle="--")
ax_b.text(4.80, 1.62, "Permuted C-A-B", fontsize=11.8, fontweight="normal", color=PAL["vermilion_dark"], va="center", ha="left")

# Verified literature citation at bottom right
ax_b.plot([0.45, 7.15], [1.02, 1.02], color=RULE_LINE, linewidth=1.0)
ax_b.text(
    3.80, 0.84,
    "Palm permutation preserves 3D active site\n(Gorbalenya et al. 2002; Pan et al. 2007; Neri et al. 2022)",
    fontsize=11.8, fontweight="normal", color=INK, ha="center", va="top", linespacing=1.35,
)

png_path, svg_path = save_pub_fig(fig, OUT_STEM, dpi=300, min_pt=11.5)
print("SAVED", png_path, svg_path)
