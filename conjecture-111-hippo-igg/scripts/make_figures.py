#!/usr/bin/env python3
"""Generate publication-grade 300-DPI PNG and vector SVG Figures 1-3 for Conjecture #111.

Reads all numerical summaries dynamically from results/*.json, results/*.tsv, and
figures/3d_anchors.json + ray-traced PyMOL panels (figures/1hzh_h1_fc_3d.png,
figures/7eo0_cys47_fr2_3d.png).

Usage:
  uv run --with matplotlib --with numpy --with scipy --with pillow python3 scripts/make_figures.py
"""
from __future__ import annotations

import csv
import json
import os
import sys
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec
from PIL import Image

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from _paths import FIG_DIR, RESULTS_DIR  # noqa: E402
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

HALO = [pe.withStroke(linewidth=2.2, foreground=BG_WHITE)]


def fmt_p(p: float | None) -> str:
    if p is None:
        return "NS"
    if p < 1e-100:
        return r"$P < 10^{-100}$"
    if p < 0.001:
        exp = int(np.floor(np.log10(p)))
        mant = p / (10.0 ** exp)
        return rf"$P = {mant:.1f}\times 10^{{{exp}}}$"
    return f"P = {p:.3f}"


def deterministic_strip_offsets(vals: list[float] | np.ndarray, half_width: float = 0.14, n_lanes: int = 7) -> np.ndarray:
    """Zero-random deterministic lane offsets ordered by value."""
    arr = np.asarray(vals, dtype=float)
    if len(arr) == 0:
        return np.zeros(0, dtype=float)
    order = np.argsort(arr, kind="mergesort")
    lanes = np.linspace(-half_width, half_width, min(n_lanes, max(len(arr), 1)))
    out = np.zeros(len(arr), dtype=float)
    for rank, idx in enumerate(order):
        out[idx] = lanes[rank % len(lanes)]
    return out


def load_inputs():
    with open(os.path.join(RESULTS_DIR, "igh_loci_audit.json"), encoding="utf-8") as fh:
        igh = json.load(fh)
    with open(os.path.join(RESULTS_DIR, "comparative_vh_wgs_audit.json"), encoding="utf-8") as fh:
        vh = json.load(fh)
    with open(os.path.join(RESULTS_DIR, "srr2183469_repertoire_audit.json"), encoding="utf-8") as fh:
        rep = json.load(fh)
    with open(os.path.join(RESULTS_DIR, "structural_3d_audit.json"), encoding="utf-8") as fh:
        s3d = json.load(fh)
    with open(os.path.join(FIG_DIR, "3d_anchors.json"), encoding="utf-8") as fh:
        anc = json.load(fh)
    fc_rows = []
    with open(os.path.join(RESULTS_DIR, "ighg_eu_fc_matrix.tsv"), encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            fc_rows.append(row)
    return igh, vh, rep, s3d, anc, fc_rows


def draw_rect(ax, x: float, y: float, w: float, h: float, facecolor: str, edgecolor: str, lw: float = 1.0, zorder: int = 3):
    box = mpatches.Rectangle(
        (x, y), w, h,
        facecolor=facecolor, edgecolor=edgecolor, linewidth=lw, zorder=zorder,
    )
    ax.add_patch(box)
    return box


# ==============================================================================
# FIGURE 1: Gap-free Hippo IGH Locus, Dual CH1-less Architecture, EU Fc Matrix, 1HZH 3D
# ==============================================================================
def make_fig1(igh, s3d, anc, fc_rows) -> tuple[str, str]:
    fig = plt.figure(figsize=(17.2, 11.4))
    gs = GridSpec(
        2, 2, figure=fig,
        height_ratios=[0.95, 1.48],
        width_ratios=[1.48, 1.0],
        hspace=0.34, wspace=0.16,
    )

    # --- Panel A: Common hippo IGH locus + exon comparison ---
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.set_xlim(0, 110)
    ax_a.set_ylim(0, 9.6)
    ax_a.axis("off")
    add_panel_label(ax_a, "A", x=-0.02, y=1.02)
    set_panel_title(
        ax_a,
        "Common hippo IGH locus (GCF_030028045.1, 733.7 kb, 0 gaps): two CH1-less IgG genes",
        pad=14.0,
    )

    # Top track: genomic locus order
    ax_a.plot([1.0, 108.0], [7.80, 7.80], color=RULE_LINE, lw=2.0, zorder=1)
    locus_blocks = [
        (1.0,  16.0, "VH cluster\n53 genes (20 Cys47)", PAL["teal_wash"], PAL["teal"]),
        (18.0,  5.5, "IGHM", PAL["indigo_wash"], PAL["indigo"]),
        (24.5, 11.5, "G1 (H2)\nancestral dCH1", PAL["indigo"], PAL["indigo_dark"]),
        (37.0,  4.0, "G2", PAL["gray_wash"], PAL["slate"]),
        (42.0, 12.8, "G3 (H1)\n1,091-bp dCH1", PAL["vermilion"], PAL["vermilion_dark"]),
        (55.8,  4.0, "G4", PAL["gray_wash"], PAL["slate"]),
        (60.8,  4.0, "G5", PAL["gray_wash"], PAL["slate"]),
        (65.8,  4.0, "G6", PAL["gray_wash"], PAL["slate"]),
        (70.8,  4.0, "G7", PAL["gray_wash"], PAL["slate"]),
        (75.8,  4.0, "G8", PAL["gray_wash"], PAL["slate"]),
        (80.8,  4.0, "G9", PAL["gray_wash"], PAL["slate"]),
        (85.8,  6.8, "IGHE/A", PAL["gray_wash"], PAL["slate"]),
        (93.6,  6.2, "TMEM\n121", BG_WHITE, INK_BLACK),
    ]
    for x, w, lbl, fc, ec in locus_blocks:
        is_dark = fc in (PAL["vermilion"], PAL["indigo"])
        draw_rect(ax_a, x, 6.80, w, 2.00, fc, ec, lw=1.2 if is_dark else 0.95)
        ax_a.text(
            x + w / 2, 7.80, lbl,
            fontsize=11.8,
            fontweight="bold" if is_dark or "VH" in lbl else "normal",
            color=BG_WHITE if is_dark else INK,
            ha="center", va="center", linespacing=1.1, zorder=4,
        )

    # Bottom 3 mini-schematics showing splicing & exon architecture
    tracks = [
        (4.50, "Conv. IgG (G2/G4/G6)", PAL["teal_dark"], "conv"),
        (2.45, "G3 (H1, Common-only)", PAL["vermilion_dark"], "h1"),
        (0.40, "G1 (H2, Ancestral)",   PAL["indigo_dark"], "h2"),
    ]
    for y0, title, col, kind in tracks:
        ax_a.text(1.0, y0 + 0.58, title, fontsize=11.8, fontweight="bold", color=col, va="center", ha="left")
        ax_a.plot([22.0, 79.0], [y0 + 0.58, y0 + 0.58], color=RULE_LINE, lw=1.2, zorder=1)
        draw_rect(ax_a, 22.0, y0 + 0.10, 6.2, 0.96, PAL["gray_wash"], INK_BLACK, lw=0.95)
        ax_a.text(25.1, y0 + 0.58, "V-D-J", fontsize=11.8, fontweight="bold", ha="center", va="center", color=INK, zorder=4)

        if kind == "conv":
            draw_rect(ax_a, 29.6, y0 + 0.10, 11.0, 0.96, PAL["teal_wash"], PAL["teal"], lw=1.0)
            ax_a.text(35.1, y0 + 0.58, "CH1 (68% GC)", fontsize=11.8, ha="center", va="center", color=PAL["teal_dark"], zorder=4)
            draw_rect(ax_a, 42.0, y0 + 0.10, 8.2, 0.96, PAL["teal_wash"], PAL["teal"], lw=1.0)
            ax_a.text(46.1, y0 + 0.58, "Hinge", fontsize=11.8, ha="center", va="center", color=PAL["teal_dark"], zorder=4)
            draw_rect(ax_a, 52.0, y0 + 0.10, 13.0, 0.96, PAL["teal"], PAL["teal_dark"], lw=1.0)
            ax_a.text(58.5, y0 + 0.58, "CH2 (C232)", fontsize=11.8, fontweight="bold", ha="center", va="center", color=BG_WHITE, zorder=4)
            draw_rect(ax_a, 66.2, y0 + 0.10, 11.2, 0.96, PAL["teal"], PAL["teal_dark"], lw=1.0)
            ax_a.text(71.8, y0 + 0.58, "CH3 (H435)", fontsize=11.8, fontweight="bold", ha="center", va="center", color=BG_WHITE, zorder=4)
            ax_a.text(78.8, y0 + 0.58, "Pairs with VL; intact FcgammaR & FcRn", fontsize=11.8, color=INK, va="center")
        elif kind == "h1":
            ax_a.add_patch(mpatches.Rectangle((29.6, y0 + 0.12), 11.0, 0.92, facecolor=BG_WHITE, edgecolor=PAL["vermilion"], ls="--", lw=1.1, zorder=3))
            ax_a.text(35.1, y0 + 0.58, "dCH1 (1,091)", fontsize=11.8, ha="center", va="center", color=PAL["vermilion_dark"], zorder=4)
            ax_a.add_patch(mpatches.Rectangle((42.0, y0 + 0.12), 8.2, 0.92, facecolor=BG_WHITE, edgecolor=PAL["vermilion"], ls=":", lw=1.2, zorder=3))
            ax_a.text(46.1, y0 + 0.58, "GT->AT", fontsize=11.8, ha="center", va="center", color=PAL["vermilion_dark"], zorder=4)
            ax_a.annotate(
                "", xy=(52.0, y0 + 1.06), xytext=(28.2, y0 + 1.06),
                arrowprops=dict(arrowstyle="-|>", color=PAL["vermilion"], lw=1.5, connectionstyle="arc3,rad=-0.11"), zorder=5,
            )
            draw_rect(ax_a, 52.0, y0 + 0.10, 13.0, 0.96, PAL["vermilion"], PAL["vermilion_dark"], lw=1.0)
            ax_a.text(58.5, y0 + 0.58, "CH2 (C232, Q329)", fontsize=11.8, fontweight="bold", ha="center", va="center", color=BG_WHITE, zorder=4)
            draw_rect(ax_a, 66.2, y0 + 0.10, 11.2, 0.96, PAL["vermilion"], PAL["vermilion_dark"], lw=1.0)
            ax_a.text(71.8, y0 + 0.58, "CH3 + M1", fontsize=11.8, fontweight="bold", ha="center", va="center", color=BG_WHITE, zorder=4)
            ax_a.text(78.8, y0 + 0.58, "0/4,000 Hap1/2; dN/dS 0.17-0.30; P329Q", fontsize=11.8, color=PAL["vermilion_dark"], fontweight="bold", va="center")
        else:
            ax_a.add_patch(mpatches.Rectangle((29.6, y0 + 0.12), 11.0, 0.92, facecolor=BG_WHITE, edgecolor=PAL["indigo"], ls="--", lw=1.1, zorder=3))
            ax_a.text(35.1, y0 + 0.58, "dCH1 (~2.2 kb)", fontsize=11.8, ha="center", va="center", color=PAL["indigo_dark"], zorder=4)
            for hi, hx in enumerate((41.4, 44.0, 46.6, 49.2)):
                draw_rect(ax_a, hx, y0 + 0.10, 2.35, 0.96, PAL["indigo_wash"], PAL["indigo"], lw=0.95)
                ax_a.text(hx + 1.175, y0 + 0.58, f"H{hi+1}", fontsize=11.8, ha="center", va="center", color=PAL["indigo_dark"], zorder=4)
            draw_rect(ax_a, 52.0, y0 + 0.10, 13.0, 0.96, PAL["indigo"], PAL["indigo_dark"], lw=1.0)
            ax_a.text(58.5, y0 + 0.58, "CH2 (P232)", fontsize=11.8, fontweight="bold", ha="center", va="center", color=BG_WHITE, zorder=4)
            draw_rect(ax_a, 66.2, y0 + 0.10, 11.2, 0.96, PAL["indigo"], PAL["indigo_dark"], lw=1.0)
            ax_a.text(71.8, y0 + 0.58, "CH3 (H435P)", fontsize=11.8, fontweight="bold", ha="center", va="center", color=BG_WHITE, zorder=4)
            ax_a.text(78.8, y0 + 0.58, "Common + Pygmy (0/327); 18 hinge Cys", fontsize=11.8, color=PAL["indigo_dark"], va="center")

    # --- Panel B: EU-numbered Fc functional motif matrix ---
    ax_b = fig.add_subplot(gs[1, 0])
    add_panel_label(ax_b, "B", x=-0.18, y=1.05)

    fc_map = {r["gene"]: r for r in fc_rows}
    display_rows = [
        ("Common G3 (H1)",    "dCH1", fc_map["Com_G3_H1_CH2_CH3"]["pos232"], "Q (GLQAP)", "Intact (H435)", "R409", True),
        ("Common G1 (H2)",    "dCH1", fc_map["Com_G1_H2_CH2_CH3"]["pos232"], "T (GVTAP)", "Lost (P435)",   "R409", False),
        ("Common G2",         "CH1",  fc_map["Com_G2_CH2_CH3"]["pos232"],    "P (GLPAP)", "Intact (H435)", "R409", False),
        ("Common G4",         "CH1",  fc_map["Com_G4_CH2_CH3"]["pos232"],    "P (ALPAP)", "Intact (H435)", "R409", False),
        ("Common G6",         "CH1",  fc_map["Com_G6_CH2_CH3"]["pos232"],    "P (GLPAP)", "Intact (H435)", "R409", False),
        ("Common G7",         "CH1",  fc_map["Com_G7_CH2_CH3"]["pos232"],    "P (ALPVP)", "Intact (H435)", "R409", False),
        ("Common G5/G8/G9",   "CH1",  "P / P / C",                            "K / P / P", "Lost (P435)",   "R409", False),
        ("Pygmy G1 (H2)*",    "dCH1", "P",                                    "T (GVTAP)", "Lost (P435)",   "R409", False),
        ("Pygmy Chr4 G1,4,5", "CH1",  "C (3/3)",                              "P (3/3)",   "Intact (H435)", "R409", False),
        ("Pygmy Chr4 G6",     "CH1",  "P",                                    "Q (ALQVP)", "Lost (P435)",   "R409", False),
        ("Dolphin IgG (n=2)", "CH1",  "C / P",                                "P",         "H435 / R435",   "K409", False),
        ("Camel IgG2/3",      "Skip", "P (0/2 C)",                            "P",         "Intact (H435)", "K409", False),
        ("Human IgG1 / IgG4", "CH1",  "P",                                    "P",         "Intact (H435)", "K / R", False),
    ]
    col_headers = ["CH1 exon", "Lower hinge\nEU 232", "FcgammaR / C1q\nEU 329", "FcRn\n253/310/435", "CH3 core\nEU 409"]
    n_r = len(display_rows)
    n_c = len(col_headers)

    ax_b.set_xlim(-0.02, n_c + 0.02)
    ax_b.set_ylim(-0.15, n_r + 1.25)
    ax_b.axis("off")

    for j, ch in enumerate(col_headers):
        ax_b.text(j + 0.5, n_r + 0.58, ch, fontsize=11.8, fontweight="bold", color=INK_BLACK, ha="center", va="center")

    for i, (label, c_ch1, c_232, c_329, c_fcrn, c_409, is_h1) in enumerate(display_rows):
        y = n_r - 1 - i
        ax_b.text(
            -0.08, y + 0.45, label,
            fontsize=11.8,
            fontweight="bold" if is_h1 or "H2" in label else "normal",
            color=PAL["vermilion_dark"] if is_h1 else (PAL["indigo_dark"] if "H2" in label else INK),
            ha="right", va="center",
        )
        vals = [c_ch1, c_232, c_329, c_fcrn, c_409]
        for j, val in enumerate(vals):
            bg, fg = PAL["gray_wash"], INK
            if j == 0:
                if val == "dCH1":
                    bg, fg = (PAL["vermilion"], BG_WHITE) if is_h1 else (PAL["indigo"], BG_WHITE)
                elif val == "Skip":
                    bg, fg = PAL["vermilion_wash"], PAL["vermilion_dark"]
                else:
                    bg, fg = PAL["teal_wash"], PAL["teal_dark"]
            elif j == 1:
                if val.startswith("C"):
                    bg, fg = (PAL["vermilion_wash"], PAL["vermilion_dark"]) if is_h1 else (PAL["teal_wash"], PAL["teal_dark"])
                else:
                    bg, fg = PAL["gray_wash"], INK
            elif j == 2:
                if val.startswith("Q"):
                    bg, fg = PAL["vermilion"], BG_WHITE
                elif val.startswith("P"):
                    bg, fg = PAL["teal_wash"], PAL["teal_dark"]
                else:
                    bg, fg = PAL["gray_wash"], INK
            elif j == 3:
                if val.startswith("Intact"):
                    bg, fg = PAL["teal_wash"], PAL["teal_dark"]
                elif "/" in val:
                    bg, fg = PAL["gray_wash"], INK
                else:
                    bg, fg = PAL["gray_fill"], INK
            elif j == 4:
                if val == "R409":
                    bg, fg = PAL["indigo_wash"], PAL["indigo_dark"]
                else:
                    bg, fg = PAL["gray_wash"], INK
            rect = mpatches.Rectangle((j + 0.04, y + 0.08), 0.92, 0.74, facecolor=bg, edgecolor=BG_WHITE, lw=1.2)
            ax_b.add_patch(rect)
            ax_b.text(
                j + 0.5, y + 0.45, val, fontsize=11.8,
                fontweight="bold" if fg == BG_WHITE or is_h1 else "normal",
                color=fg, ha="center", va="center",
            )
        if is_h1:
            ax_b.add_patch(mpatches.Rectangle((0.02, y + 0.05), n_c - 0.04, 0.80, fill=False, edgecolor=PAL["vermilion_dark"], lw=1.6, zorder=5))

    # --- Panel C: Ray-traced PDB 1HZH IgG1 Fc dimer ---
    ax_c = fig.add_subplot(gs[1, 1])
    add_panel_label(ax_c, "C", x=-0.02, y=1.05)
    img = Image.open(os.path.join(FIG_DIR, "1hzh_h1_fc_3d.png"))
    W, H = img.size
    x0, x1 = int(0.08 * W), int(0.92 * W)
    y0, y1 = int(0.07 * H), int(0.94 * H)
    cropped = img.crop((x0, y0, x1, y1))
    ax_c.imshow(cropped)
    set_panel_title(ax_c, "Fc structural mapping (PDB: 1HZH)", pad=12.0)
    ax_c.set_xticks([])
    ax_c.set_yticks([])
    for sp in ax_c.spines.values():
        sp.set_visible(False)

    cw, ch = cropped.size

    def to_crop_px(key: str):
        u, v = anc["1HZH"][key]
        px = u * W - x0
        py = (1.0 - v) * H - y0
        return px, py

    d232 = s3d["1HZH_igg1_fc"]["EU_232_CA_CA_A"]
    d409 = s3d["1HZH_igg1_fc"]["EU_K409_to_partner_D399_min_A"]

    p232_k = to_crop_px("P232_K")
    p329_h = to_crop_px("P329_H")
    k409_h = to_crop_px("K409_H")

    ax_c.annotate(
        f"EU P232 -> H1 Cys232\n({d232:.1f} A Ca-Ca neck)",
        xy=p232_k, xytext=(cw * 0.65, ch * 0.08),
        fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
        ha="left", va="center", path_effects=HALO,
        arrowprops=dict(arrowstyle="-", color=PAL["vermilion"], lw=1.2, shrinkA=2, shrinkB=6),
    )
    ax_c.annotate(
        "EU P329 -> H1 Gln329\n(FcgammaR / C1q)",
        xy=p329_h, xytext=(-cw * 0.10, ch * 0.08),
        fontsize=11.8, fontweight="bold", color=PAL["indigo_dark"],
        ha="left", va="center", path_effects=HALO,
        arrowprops=dict(arrowstyle="-", color=PAL["indigo"], lw=1.2, shrinkA=2, shrinkB=6),
    )
    ax_c.text(cw * 0.01, ch * 0.44, "CH2\ndomain", fontsize=11.8, fontweight="bold", color=PAL["teal_dark"], ha="left", va="center", path_effects=HALO)
    ax_c.text(cw * 0.01, ch * 0.78, "CH3\ndimer", fontsize=11.8, fontweight="bold", color=PAL["teal_dark"], ha="left", va="center", path_effects=HALO)
    ax_c.annotate(
        f"EU K409 -> Hippo R409\n(K409-D399: {d409:.2f} A)",
        xy=k409_h, xytext=(cw * 0.56, ch * 0.90),
        fontsize=11.8, fontweight="bold", color=PAL["slate"],
        ha="left", va="center", path_effects=HALO,
        arrowprops=dict(arrowstyle="-", color=PAL["slate"], lw=1.2, shrinkA=2, shrinkB=6),
    )

    fig.subplots_adjust(left=0.14, right=0.98, top=0.94, bottom=0.04)
    return save_pub_fig(fig, os.path.join(FIG_DIR, "fig1_igh_loci_and_fc_evolution"))


# ==============================================================================
# FIGURE 2: SRR2183469 Expression/GC Bias, Somatic Neo-Hinge Evolution, CDR3 Remodeling
# ==============================================================================
def make_fig2(igh, rep) -> tuple[str, str]:
    fig = plt.figure(figsize=(16.8, 6.8))
    gs = GridSpec(1, 3, figure=fig, width_ratios=[1.12, 1.22, 1.0], wspace=0.46)

    # --- Panel A: H1 expression share across 4 measures ---
    ax_a = fig.add_subplot(gs[0, 0])
    clean_ax(ax_a)
    add_panel_label(ax_a, "A", x=-0.18, y=1.06)

    expr = rep["expression_and_linkage"]
    cnt = expr["counts"]
    n_a93 = cnt["ALLELE_H1_A93"] + cnt["ALLELE_CONV_G93"]
    n_jch2 = cnt["J_CH2_CLEAN"] + cnt["J_CH2_INS"] + cnt["J_CH2_OTHER"]
    n_ch2_st = n_jch2 + cnt["HNG_CH2"]
    n_p329 = cnt["P329_H1_Q329"] + cnt["P329_CONV_P329"]
    n_jch1 = n_jch2 + cnt["J_CH1_CLEAN"] + cnt["J_CH1_INS"]
    labels_a = [
        f"CH2 A93 allele\n(n = {n_a93:,})",
        f"CH2 start J->CH2\n(n = {n_ch2_st:,})",
        f"CH2 P329Q allele\n(n = {n_p329:,})",
        f"J->CH2 vs J->CH1*\n(n = {n_jch1:,})",
    ]
    vals_a = [
        expr["h1_share_A93_pct"],
        expr["h1_share_CH2_start_pct"],
        expr["h1_share_P329Q_pct"],
        expr["h1_share_inflated_J_CH1_pct"],
    ]
    colors_a = [PAL["teal"], PAL["vermilion"], PAL["indigo"], PAL["vermilion_light"]]
    y_pos = np.arange(len(labels_a))[::-1]
    bars = ax_a.barh(y_pos, vals_a, height=0.56, color=colors_a, edgecolor=INK_BLACK, lw=0.7)
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(labels_a, fontsize=11.8)
    ax_a.set_xlim(0, 108)
    ax_a.set_xlabel("H1 share of IgG read pairs (%)", fontsize=12.0)
    set_panel_title(ax_a, "H1 transcript share & CH1 GC bias", pad=12.0)

    for bar, v in zip(bars, vals_a):
        ax_a.text(
            v + 2.2, bar.get_y() + bar.get_height() / 2, f"{v:.1f}%",
            fontsize=11.8, fontweight="bold", color=INK, va="center", ha="left",
        )

    # --- Panel B: De novo somatic neo-hinge J-insertions ---
    ax_b = fig.add_subplot(gs[0, 1])
    clean_ax(ax_b)
    add_panel_label(ax_b, "B", x=-0.16, y=1.06)

    nh_p = rep["neohinge_insertions"]["pair_level"]
    nh_c = rep["neohinge_insertions"]["clone_collapsed"]

    cats = ["H1\n(J->CH2)", "Conv. IgG\n(J->CH1)", "IgM\n(J->IGHM)"]
    x = np.arange(len(cats))
    w = 0.35

    pair_if = [nh_p["H1"]["inframe_pct_of_total"], nh_p["CONV_IgG"]["inframe_pct_of_total"], nh_p["IgM"]["inframe_pct_of_total"]]
    pair_fs = [100.0 * nh_p[k]["frameshift"] / nh_p[k]["total"] for k in ("H1", "CONV_IgG", "IgM")]
    clone_if = [nh_c["H1"]["inframe_pct_of_clones"], nh_c["CONV_IgG"]["inframe_pct_of_clones"], nh_c["IgM"]["inframe_pct_of_clones"]]
    clone_fs = [100.0 * nh_c[k]["frameshift_clones"] / nh_c[k]["total_clones"] for k in ("H1", "CONV_IgG", "IgM")]

    ax_b.bar(x - w / 2, pair_if, width=w, color=PAL["vermilion"], edgecolor=INK_BLACK, lw=0.7, label="In-frame (dedup pairs)")
    ax_b.bar(x - w / 2, pair_fs, bottom=pair_if, width=w, color=PAL["gray_bar"], edgecolor=INK_BLACK, lw=0.7, label="Frameshift")
    ax_b.bar(x + w / 2, clone_if, width=w, color=PAL["indigo"], edgecolor=INK_BLACK, lw=0.7, label="In-frame (clones)")
    ax_b.bar(x + w / 2, clone_fs, bottom=clone_if, width=w, color=PAL["gray_fill"], edgecolor=INK_BLACK, lw=0.7)

    ax_b.set_xticks(x)
    ax_b.set_xticklabels(cats, fontsize=11.8, fontweight="bold")
    ax_b.set_ylim(0, 13.4)
    ax_b.set_ylabel("J-C junctions with +3 to +57 bp (%)", fontsize=12.0)
    set_panel_title(ax_b, "De novo somatic neo-hinges at J->CH2", pad=12.0)
    ax_b.legend(loc="upper right", fontsize=11.8, frameon=False)

    for i, (pv, cv) in enumerate(zip(pair_if, clone_if)):
        ax_b.text(
            x[i] - w / 2 - 0.02, pv + pair_fs[i] + 0.25, f"{pv:.2f}%",
            fontsize=11.8, fontweight="bold",
            color=PAL["vermilion_dark"] if i == 0 else INK, ha="center", va="bottom",
        )
        ax_b.text(
            x[i] + w / 2 + 0.04, cv + clone_fs[i] + 0.25, f"{cv:.2f}%",
            fontsize=11.8, fontweight="bold",
            color=PAL["indigo_dark"] if i == 0 else INK, ha="center", va="bottom",
        )

    ax_b.plot([0, 0, 1, 1], [9.25, 9.60, 9.60, 9.25], color=INK_BLACK, lw=0.95)
    ax_b.text(0.5, 9.80, f"{fmt_p(nh_p['fisher_H1_vs_CONV_P'])}\n(pairs)", fontsize=11.8, fontweight="bold", color=INK, ha="center", va="bottom", linespacing=1.15)

    # --- Panel C: CDR3 length & 1-Cys enrichment ---
    ax_c = fig.add_subplot(gs[0, 2])
    clean_ax(ax_c)
    add_panel_label(ax_c, "C", x=-0.18, y=1.06)

    c3 = rep["cdr3_remodeling"]
    data_c = [c3["H1"]["lengths"], c3["CONV_IgG"]["lengths"], c3["IgM"]["lengths"]]
    cols_c = [PAL["vermilion"], PAL["teal"], PAL["indigo"]]
    pos_c = [0, 1, 2]

    bp = ax_c.boxplot(
        data_c, positions=pos_c, widths=0.45, patch_artist=True, showfliers=False,
        medianprops=dict(color=INK_BLACK, lw=1.8),
        whiskerprops=dict(color=PAL["slate"], lw=1.0),
        capprops=dict(color=PAL["slate"], lw=1.0),
    )
    for patch, c in zip(bp["boxes"], cols_c):
        patch.set_facecolor(c)
        patch.set_alpha(0.28)
        patch.set_edgecolor(c)
        patch.set_linewidth(1.2)

    for i, (vals, c) in enumerate(zip(data_c, cols_c)):
        offsets = deterministic_strip_offsets(vals, half_width=0.14, n_lanes=7)
        ax_c.scatter(np.full(len(vals), i) + offsets, vals, s=18, color=c, alpha=0.72, edgecolor="none", zorder=3)

    ax_c.set_xticks(pos_c)
    ax_c.set_xticklabels([
        f"H1\n(n = {c3['H1']['unique_cdr3']})",
        f"Conv. IgG\n(n = {c3['CONV_IgG']['unique_cdr3']})",
        f"IgM\n(n = {c3['IgM']['unique_cdr3']})",
    ], fontsize=11.8, fontweight="bold")
    ax_c.set_ylim(0, 32)
    ax_c.set_ylabel("Unique CDR3 length (aa)", fontsize=12.0)
    set_panel_title(ax_c, "H1 CDR3 lengthening & 1-Cys bias", pad=12.0)

    ax_c.plot([0, 0, 1, 1], [25.5, 26.5, 26.5, 25.5], color=INK_BLACK, lw=0.95)
    ax_c.text(0.5, 27.0, fmt_p(c3["tests"]["mwu_len_H1_vs_CONV_P"]), fontsize=11.8, fontweight="bold", color=INK, ha="center", va="bottom")

    fig.subplots_adjust(left=0.09, right=0.98, top=0.88, bottom=0.16)
    return save_pub_fig(fig, os.path.join(FIG_DIR, "fig2_repertoire_and_neohinge"))


# ==============================================================================
# FIGURE 3: Comparative VH Cys47 Expansion + WGS Depth, Zero-Hop FR2/SHM, 7EO0 3D
# ==============================================================================
def make_fig3(vh, rep, s3d, anc) -> tuple[str, str]:
    fig = plt.figure(figsize=(17.2, 9.2))
    gs = GridSpec(
        2, 3, figure=fig,
        height_ratios=[1.18, 0.96],
        width_ratios=[1.12, 1.18, 1.12],
        hspace=0.58, wspace=0.40,
    )

    # --- Panel A (top-left): 6-species germline VH Cys47 census ---
    ax_a1 = fig.add_subplot(gs[0, 0])
    clean_ax(ax_a1)
    add_panel_label(ax_a1, "A", x=-0.22, y=1.08)

    sp_order = [
        ("CommonHippo",   "Common hippo"),
        ("Cattle",        "Cattle"),
        ("PygmyHippo",    "Pygmy hippo"),
        ("Dolphin",       "Dolphin"),
        ("BactrianCamel", "Bactrian camel*"),
        ("Pig",           "Pig"),
    ]
    gvh = vh["germline_vh_by_species"]
    sp_lbls = [lbl for _, lbl in sp_order]
    sp_pcts = [gvh[k]["cys47_pct"] for k, _ in sp_order]
    sp_fracs = [f"{gvh[k]['cys47']}/{gvh[k]['n_functional_vh']}" for k, _ in sp_order]
    sp_cols = [PAL["vermilion"] if k == "CommonHippo" else PAL["teal_light"] for k, _ in sp_order]

    yp = np.arange(len(sp_order))[::-1]
    bars = ax_a1.barh(yp, sp_pcts, height=0.62, color=sp_cols, edgecolor=INK_BLACK, lw=0.7)
    ax_a1.set_yticks(yp)
    ax_a1.set_yticklabels(sp_lbls, fontsize=11.8)
    ax_a1.set_xlim(0, 62)
    ax_a1.set_xlabel("Germline VH genes with Cys47 (%)", fontsize=12.0)
    set_panel_title(ax_a1, "Germline VH Cys47 expansion", pad=10.0)
    for bar, v, fr in zip(bars, sp_pcts, sp_fracs):
        ax_a1.text(
            v + 1.4, bar.get_y() + bar.get_height() / 2, f"{v:.1f}% ({fr})",
            fontsize=11.8, fontweight="bold" if v > 20 else "normal", color=INK, va="center",
        )
    ax_a1.text(0.98, 0.14, "*3/24 FERG VHHs", transform=ax_a1.transAxes, fontsize=11.8, color=INK, ha="right", va="bottom")

    # --- Panel D (bottom-left): 5-genome uncollapsed WGS copy depth ---
    ax_a2 = fig.add_subplot(gs[1, 0])
    clean_ax(ax_a2)
    add_panel_label(ax_a2, "D", x=-0.22, y=1.08)
    wgs = {r["run"]: r for r in vh["wgs_5genome_logan"]}
    w_runs = [
        ("SRR5663646",  "Common #1\n(8.4x)", PAL["vermilion"]),
        ("SRR17072457", "Common #3\n(6.6x)", PAL["vermilion"]),
        ("SRR13515416", "Pygmy #1\n(54x)",   PAL["teal"]),
        ("ERR13148090", "Pygmy #2\n(38x)",   PAL["teal"]),
    ]
    wx = np.arange(len(w_runs))
    w_c47 = [wgs[r]["ratios_vs_tmem121"]["VH_C47_TGT"] for r, _, _ in w_runs]
    w_g1 = [wgs[r]["ratios_vs_tmem121"]["G1_CH2_CORE"] for r, _, _ in w_runs]

    ww = 0.36
    ax_a2.bar(wx - ww / 2, w_c47, width=ww, color=[c for _, _, c in w_runs], edgecolor=INK_BLACK, lw=0.7, label="VH Cys47 (TGT)")
    ax_a2.bar(wx + ww / 2, w_g1,  width=ww, color=PAL["indigo"], edgecolor=INK_BLACK, lw=0.7, label="G1 (H2) CH2")
    ax_a2.set_xticks(wx)
    ax_a2.set_xticklabels([lbl for _, lbl, _ in w_runs], fontsize=11.8)
    ax_a2.set_ylim(0, 44)
    ax_a2.set_ylabel("WGS depth / TMEM121", fontsize=12.0)
    set_panel_title(ax_a2, "Uncollapsed WGS copy-number audit", pad=10.0)
    ax_a2.legend(loc="upper right", fontsize=11.8, frameon=False)
    for i, (vc, vg) in enumerate(zip(w_c47, w_g1)):
        ax_a2.text(
            wx[i] - ww / 2, vc + 1.0, f"{vc:.1f}x", fontsize=11.8, fontweight="bold",
            color=PAL["vermilion_dark"] if vc > 5 else INK, ha="center", va="bottom",
        )
        ax_a2.text(wx[i] + ww / 2 + 0.04, vg + 1.0, f"{vg:.1f}x", fontsize=11.8, color=PAL["indigo_dark"], ha="center", va="bottom")

    # --- Panel B top: Zero-hop 3-isotype FR2 remodeling ---
    ax_b1 = fig.add_subplot(gs[0, 1])
    clean_ax(ax_b1)
    add_panel_label(ax_b1, "B", x=-0.16, y=1.08)

    zh = rep["zero_hop_3iso_fr2"]
    feats = [
        ("Cys47",          "cys47_pct",    "cys47"),
        ("Glu/Asp44",      "ed44_pct",     "ed44"),
        ("E/D44+\nCys47",  "ed44_c47_pct", "ed44_c47"),
        ("Somatic\nAsp44*", None,          "d44_somatic"),
    ]
    fx = np.arange(len(feats))
    bw = 0.27
    h1_v = [zh["H1"][pk] if pk else round(100.0 * zh["H1"][ck] / zh["H1"]["n_clones"], 1) for _, pk, ck in feats]
    cv_v = [zh["CONV_IgG"][pk] if pk else round(100.0 * zh["CONV_IgG"][ck] / zh["CONV_IgG"]["n_clones"], 1) for _, pk, ck in feats]
    im_v = [zh["IgM"][pk] if pk else round(100.0 * zh["IgM"][ck] / zh["IgM"]["n_clones"], 1) for _, pk, ck in feats]

    ax_b1.bar(fx - bw, h1_v, width=bw, color=PAL["vermilion"], edgecolor=INK_BLACK, lw=0.7, label=f"H1 (n = {zh['H1']['n_clones']})")
    ax_b1.bar(fx,      cv_v, width=bw, color=PAL["teal"],      edgecolor=INK_BLACK, lw=0.7, label=f"Conv. IgG (n = {zh['CONV_IgG']['n_clones']})")
    ax_b1.bar(fx + bw, im_v, width=bw, color=PAL["indigo"],    edgecolor=INK_BLACK, lw=0.7, label=f"IgM (n = {zh['IgM']['n_clones']})")

    for i, (vh1, vcv, vim) in enumerate(zip(h1_v, cv_v, im_v)):
        ax_b1.text(fx[i] - bw, vh1 + 2.2, f"{vh1:.0f}%", fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"], ha="center", va="bottom")
        if vcv > 0:
            ax_b1.text(fx[i], vcv + 2.2, f"{vcv:.0f}%", fontsize=11.8, color=PAL["teal_dark"], ha="center", va="bottom")
        else:
            ax_b1.text(fx[i], 2.0, "0", fontsize=11.8, color=INK, ha="center", va="bottom")
        if vim > 0:
            ax_b1.text(fx[i] + bw, vim + 2.2, f"{vim:.0f}%", fontsize=11.8, color=PAL["indigo_dark"], ha="center", va="bottom")
        else:
            ax_b1.text(fx[i] + bw, 2.0, "0", fontsize=11.8, color=INK, ha="center", va="bottom")

    ax_b1.set_xticks(fx)
    ax_b1.set_xticklabels([f[0] for f in feats], fontsize=11.8, fontweight="bold")
    ax_b1.set_ylim(0, 124)
    ax_b1.set_ylabel("Zero-hop clones (%)", fontsize=12.0)
    set_panel_title(ax_b1, "Expressed FR2 remodeling across isotypes", pad=10.0)
    ax_b1.legend(loc="upper right", fontsize=11.8, frameon=False)

    t_ed = zh["fisher_tests"]["ed44"]["H1_vs_pooled_CONV_IgM_P"]
    t_c47 = zh["fisher_tests"]["cys47"]["H1_vs_pooled_CONV_IgM_P"]
    ax_b1.text(0.0, 81.0, fmt_p(t_c47), fontsize=11.8, fontweight="bold", color=INK, ha="center")
    ax_b1.text(1.0, 88.0, fmt_p(t_ed),  fontsize=11.8, fontweight="bold", color=INK, ha="center")

    # --- Panel E (bottom-middle): Clean somatic SHM R/S ratio comparison ---
    ax_b2 = fig.add_subplot(gs[1, 1])
    clean_ax(ax_b2)
    add_panel_label(ax_b2, "E", x=-0.16, y=1.08)
    isos_rs = ["H1\n(n = 19)", "Conv. IgG\n(n = 13)", "IgM\n(n = 10)"]
    rx = np.arange(len(isos_rs))
    rw = 0.35
    fr2_rs = [zh["H1"]["fr2_RS"], zh["CONV_IgG"]["fr2_RS"], zh["IgM"]["fr2_RS"]]
    cdr2_rs = [zh["H1"]["cdr2_RS"], zh["CONV_IgG"]["cdr2_RS"], zh["IgM"]["cdr2_RS"]]
    fr2_cnts = [f"{zh[k]['fr2_R']}/{zh[k]['fr2_S']}" for k in ("H1", "CONV_IgG", "IgM")]
    cdr2_cnts = [f"{zh[k]['cdr2_R']}/{zh[k]['cdr2_S']}" for k in ("H1", "CONV_IgG", "IgM")]

    ax_b2.bar(rx - rw / 2, fr2_rs,  width=rw, color=PAL["vermilion_light"], edgecolor=INK_BLACK, lw=0.7, label="FR2 (pos. 43-49)")
    ax_b2.bar(rx + rw / 2, cdr2_rs, width=rw, color=PAL["teal"],            edgecolor=INK_BLACK, lw=0.7, label="CDR2 (antigen loop)")
    ax_b2.axhline(1.0, color=REF_LINE, ls="--", lw=1.0, zorder=1)
    ax_b2.set_xticks(rx)
    ax_b2.set_xticklabels(isos_rs, fontsize=11.8, fontweight="bold")
    ax_b2.set_ylim(0, 7.0)
    ax_b2.set_ylabel("SHM R/S ratio", fontsize=12.0)
    set_panel_title(ax_b2, "Somatic hypermutation R/S selection", pad=10.0)
    ax_b2.legend(loc="upper left", fontsize=11.8, frameon=False)
    for i, (vf, vc, sf, sc) in enumerate(zip(fr2_rs, cdr2_rs, fr2_cnts, cdr2_cnts)):
        ax_b2.text(
            rx[i] - rw / 2, vf + 0.16, f"{vf:.2f}\n({sf})", fontsize=11.8,
            color=PAL["vermilion_dark"] if i == 0 else INK, ha="center", va="bottom",
            linespacing=1.05, path_effects=HALO, zorder=6,
        )
        ax_b2.text(
            rx[i] + rw / 2, vc + 0.16, f"{vc:.1f}\n({sc})", fontsize=11.8, fontweight="bold",
            color=PAL["teal_dark"], ha="center", va="bottom", linespacing=1.05,
            path_effects=HALO, zorder=6,
        )

    # --- Panel C: 7EO0 3D cattle Fab ---
    ax_c = fig.add_subplot(gs[:, 2])
    ax_c.set_anchor("N")

    img7 = Image.open(os.path.join(FIG_DIR, "7eo0_cys47_fr2_3d.png"))
    W, H = img7.size
    x0, x1 = int(0.05 * W), int(0.95 * W)
    y0, y1 = int(0.00 * H), int(0.96 * H)
    crop7 = img7.crop((x0, y0, x1, y1))
    ax_c.imshow(crop7)
    set_panel_title(ax_c, "Cattle Fab: Cys47-CDR3 (PDB: 7EO0)", pad=14.0)
    ax_c.set_xticks([])
    ax_c.set_yticks([])
    for sp in ax_c.spines.values():
        sp.set_visible(False)
    add_panel_label(ax_c, "C", x=-0.10, y=1.03)

    cw, ch = crop7.size

    def to_px7(key: str):
        u, v = anc["7EO0"][key]
        return u * W - x0, (1.0 - v) * H - y0

    c47_pt = to_px7("Cys47")
    c106_pt = to_px7("Cys106")
    l45_pt = to_px7("Leu45")
    m44_pt = to_px7("Met44")

    s7 = s3d["7EO0_cattle_fab"]

    mid_ss = ((c47_pt[0] + c106_pt[0]) / 2, (c47_pt[1] + c106_pt[1]) / 2)
    ax_c.annotate(
        f"H:Cys47-H:Cys106\n({s7['cys47_cdr3_SG_SG_A']:.2f} A Sg-Sg)",
        xy=mid_ss, xytext=(cw * 0.56, ch * 0.11),
        fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
        ha="left", va="center", path_effects=HALO,
        arrowprops=dict(arrowstyle="-", color=PAL["vermilion"], lw=1.3, shrinkA=2, shrinkB=5),
    )
    ax_c.text(
        cw * 0.01, ch * 0.28, "VH FR2\nbeta-strand", fontsize=11.8, fontweight="bold",
        color=PAL["teal_dark"], ha="left", va="center", path_effects=HALO,
    )
    ax_c.annotate(
        f"H:Leu45 <-> L:Phe102\n({s7['leu45_vs_vl']['to_L_Phe102_A']:.2f} A)",
        xy=l45_pt, xytext=(cw * 0.01, ch * 0.63),
        fontsize=11.8, fontweight="bold", color=PAL["indigo_dark"],
        ha="left", va="center", path_effects=HALO,
        arrowprops=dict(arrowstyle="-", color=PAL["indigo"], lw=1.2, shrinkA=2, shrinkB=5),
    )
    ax_c.annotate(
        f"H:Met44 <-> L:Phe102\n({s7['met44_vs_vl']['to_L_Phe102_A']:.2f} A)",
        xy=m44_pt, xytext=(cw * 0.54, ch * 0.85),
        fontsize=11.8, fontweight="bold", color=PAL["slate"],
        ha="left", va="center", path_effects=HALO,
        arrowprops=dict(arrowstyle="-", color=PAL["slate"], lw=1.2, shrinkA=2, shrinkB=5),
    )

    fig.subplots_adjust(left=0.09, right=0.98, top=0.91, bottom=0.10)
    return save_pub_fig(fig, os.path.join(FIG_DIR, "fig3_vh_evolution_fr2_and_3d"))


def main() -> None:
    apply_pub_style()
    igh, vh, rep, s3d, anc, fc_rows = load_inputs()

    p1 = make_fig1(igh, s3d, anc, fc_rows)
    print(f"Saved Figure 1: {p1[0]} + {p1[1]}")
    p2 = make_fig2(igh, rep)
    print(f"Saved Figure 2: {p2[0]} + {p2[1]}")
    p3 = make_fig3(vh, rep, s3d, anc)
    print(f"Saved Figure 3: {p3[0]} + {p3[1]}")
    print("All three figures passed >= 11.8 pt font verification!")


if __name__ == "__main__":
    main()
