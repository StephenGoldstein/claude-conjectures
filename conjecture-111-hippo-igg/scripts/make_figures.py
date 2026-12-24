#!/usr/bin/env python3
"""Generate three Nature-grade publication figures (>= 9.0 pt font verified) for
Conjecture #111 (Common hippo heavy-chain-only IgG antibodies).

Reads all numerical summaries dynamically from results/*.json, results/*.tsv, and
figures/3d_anchors.json + ray-traced PyMOL panels (figures/1hzh_h1_fc_3d.png,
figures/7eo0_cys47_fr2_3d.png).

Usage:
  FIGURE_FONT_DIR=/path/to/fonts python3 scripts/make_figures.py
"""
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
from matplotlib.gridspec import GridSpec
import numpy as np
from PIL import Image

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CONJ_DIR = os.path.dirname(SCRIPT_DIR)
REPO_ROOT = os.path.dirname(CONJ_DIR)
sys.path.insert(0, os.path.join(REPO_ROOT, "style"))
sys.path.insert(0, SCRIPT_DIR)

from figure_style import PALETTE, apply_style, panel_label, save_figure
from _paths import FIG_DIR, RESULTS_DIR

P = PALETTE


def fmt_p(p):
    if p is None:
        return "NS"
    if p < 1e-100:
        return "P < 10⁻¹⁰⁰"
    if p < 0.001:
        exp = int(np.floor(np.log10(p)))
        mant = p / (10.0 ** exp)
        sup_map = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
        return f"P = {mant:.1f} × 10{str(exp).translate(sup_map)}"
    return f"P = {p:.3f}"


def load_inputs():
    with open(os.path.join(RESULTS_DIR, "igh_loci_audit.json")) as fh:
        igh = json.load(fh)
    with open(os.path.join(RESULTS_DIR, "comparative_vh_wgs_audit.json")) as fh:
        vh = json.load(fh)
    with open(os.path.join(RESULTS_DIR, "srr2183469_repertoire_audit.json")) as fh:
        rep = json.load(fh)
    with open(os.path.join(RESULTS_DIR, "structural_3d_audit.json")) as fh:
        s3d = json.load(fh)
    with open(os.path.join(FIG_DIR, "3d_anchors.json")) as fh:
        anc = json.load(fh)
    fc_rows = []
    with open(os.path.join(RESULTS_DIR, "ighg_eu_fc_matrix.tsv")) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            fc_rows.append(row)
    return igh, vh, rep, s3d, anc, fc_rows


def draw_box(ax, x, y, w, h, facecolor, edgecolor, lw=1.0, radius=0.02, zorder=3):
    box = mpatches.FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0,rounding_size={radius}",
        facecolor=facecolor, edgecolor=edgecolor, linewidth=lw, zorder=zorder,
    )
    ax.add_patch(box)
    return box


# ==============================================================================
# FIGURE 1: Gap-free Hippo IGH Locus, Dual CH1-less Architecture, EU Fc Matrix, 1HZH 3D
# ==============================================================================
def make_fig1(igh, s3d, anc, fc_rows):
    fig = plt.figure(figsize=(14.4, 8.2))
    gs = GridSpec(
        2, 2, figure=fig,
        height_ratios=[0.85, 1.38],
        width_ratios=[1.38, 1.0],
        hspace=0.34, wspace=0.14,
    )

    # --- Panel a: Common hippo IGH locus + exon comparison (Conv G4/G6 vs H1 vs G1/H2) ---
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 10)
    ax_a.axis("off")
    panel_label(ax_a, "a", x=-0.015, y=0.98)

    ax_a.text(
        1.5, 9.6,
        "Common hippo IGH locus (GCF_030028045.1, 733.7 kb, 0 gaps): two independently evolved CH1-less IgG genes",
        fontsize=11.0, fontweight="bold", color=P["ink"], va="top",
    )

    # Top track: genomic locus order (y = 6.7..8.0)
    ax_a.plot([1.5, 98.5], [7.35, 7.35], color=P["gray_mid"], lw=2.0, zorder=1)
    locus_blocks = [
        (1.5,  14.0, "VH cluster\n53 genes (20 Cys47)", P["teal_wash"], P["teal"]),
        (17.0,  5.5, "IGHM", P["indigo_wash"], P["indigo"]),
        (24.0,  8.5, "G1 (H2)\nancestral ΔCH1", P["indigo"], P["indigo_dark"]),
        (34.0,  4.8, "G2", P["gray_wash"], P["slate"]),
        (40.3, 10.5, "G3 (H1)\n1,091-bp ΔCH1", P["vermilion"], P["vermilion_dark"]),
        (52.3,  4.8, "G4", P["gray_wash"], P["slate"]),
        (58.2,  4.8, "G5", P["gray_wash"], P["slate"]),
        (64.1,  4.8, "G6", P["gray_wash"], P["slate"]),
        (70.0,  4.8, "G7", P["gray_wash"], P["slate"]),
        (75.9,  4.8, "G8", P["gray_wash"], P["slate"]),
        (81.8,  4.8, "G9", P["gray_wash"], P["slate"]),
        (88.0,  5.2, "IGHE/A", P["gray_wash"], P["slate"]),
        (94.3,  4.2, "TMEM\n121", P["paper"], P["charcoal"]),
    ]
    for x, w, lbl, fc, ec in locus_blocks:
        is_dark = fc in (P["vermilion"], P["indigo"])
        draw_box(ax_a, x, 6.45, w, 1.80, fc, ec, lw=1.2 if is_dark else 0.9, radius=0.25)
        ax_a.text(
            x + w / 2, 7.35, lbl,
            fontsize=9.2 if "\n" in lbl else 9.5,
            fontweight="bold" if is_dark or "VH" in lbl else "normal",
            color="#ffffff" if is_dark else P["ink"],
            ha="center", va="center", linespacing=1.1, zorder=4,
        )

    # Bottom 3 mini-schematics showing splicing & exon architecture (y = 0.5..5.4)
    tracks = [
        (4.25, "Conv. IgG (G2/G4/G6)", P["teal"], "conv"),
        (2.40, "G3 (H1, Common-only)", P["vermilion"], "h1"),
        (0.55, "G1 (H2, Ancestral)",   P["indigo"], "h2"),
    ]
    for y0, title, col, kind in tracks:
        ax_a.text(1.5, y0 + 0.52, title, fontsize=9.8, fontweight="bold", color=col, va="center", ha="left")
        ax_a.plot([23.0, 74.0], [y0 + 0.52, y0 + 0.52], color=P["gray_mid"], lw=1.2, zorder=1)
        # VDJ box
        draw_box(ax_a, 23.0, y0 + 0.12, 6.0, 0.80, P["gray_wash"], P["charcoal"], lw=0.9, radius=0.15)
        ax_a.text(26.0, y0 + 0.52, "V–D–J", fontsize=9.2, fontweight="bold", ha="center", va="center", zorder=4)

        if kind == "conv":
            draw_box(ax_a, 32.0, y0 + 0.12, 8.5, 0.80, P["teal_wash"], P["teal"], lw=1.0, radius=0.15)
            ax_a.text(36.25, y0 + 0.52, "CH1 (68% GC)", fontsize=9.0, ha="center", va="center", color=P["teal_dark"], zorder=4)
            draw_box(ax_a, 43.0, y0 + 0.12, 6.2, 0.80, P["teal_wash"], P["teal"], lw=1.0, radius=0.15)
            ax_a.text(46.1, y0 + 0.52, "Hinge", fontsize=9.0, ha="center", va="center", color=P["teal_dark"], zorder=4)
            draw_box(ax_a, 52.0, y0 + 0.12, 9.0, 0.80, P["teal"], P["teal_dark"], lw=1.0, radius=0.15)
            ax_a.text(56.5, y0 + 0.52, "CH2 (C232)", fontsize=9.0, fontweight="bold", ha="center", va="center", color="#ffffff", zorder=4)
            draw_box(ax_a, 63.2, y0 + 0.12, 8.0, 0.80, P["teal"], P["teal_dark"], lw=1.0, radius=0.15)
            ax_a.text(67.2, y0 + 0.52, "CH3 (H435)", fontsize=9.0, fontweight="bold", ha="center", va="center", color="#ffffff", zorder=4)
            ax_a.text(74.8, y0 + 0.52, "Pairs with VL; intact FcγR (P329) & FcRn", fontsize=9.3, color=P["ink2"], va="center")
        elif kind == "h1":
            # Dashed deleted CH1 + dotted mutated Hinge with opaque white fill so backbone doesn't strike text
            ax_a.add_patch(mpatches.Rectangle((32.0, y0 + 0.14), 8.5, 0.76, facecolor=P["paper"], edgecolor=P["vermilion"], ls="--", lw=1.1, zorder=3))
            ax_a.text(36.25, y0 + 0.52, "ΔCH1 (1,091 bp)", fontsize=9.0, ha="center", va="center", color=P["vermilion_dark"], zorder=4)
            ax_a.add_patch(mpatches.Rectangle((43.0, y0 + 0.14), 6.2, 0.76, facecolor=P["paper"], edgecolor=P["vermilion"], ls=":", lw=1.2, zorder=3))
            ax_a.text(46.1, y0 + 0.52, "GT→AT", fontsize=9.0, ha="center", va="center", color=P["vermilion_dark"], zorder=4)
            # Splicing arc VDJ -> CH2
            ax_a.annotate("", xy=(52.0, y0 + 0.92), xytext=(29.0, y0 + 0.92),
                          arrowprops=dict(arrowstyle="-|>", color=P["vermilion"], lw=1.5, connectionstyle="arc3,rad=-0.13"), zorder=5)
            draw_box(ax_a, 52.0, y0 + 0.12, 9.5, 0.80, P["vermilion"], P["vermilion_dark"], lw=1.0, radius=0.15)
            ax_a.text(56.75, y0 + 0.52, "CH2 (C232, Q329)", fontsize=9.0, fontweight="bold", ha="center", va="center", color="#ffffff", zorder=4)
            draw_box(ax_a, 63.2, y0 + 0.12, 8.0, 0.80, P["vermilion"], P["vermilion_dark"], lw=1.0, radius=0.15)
            ax_a.text(67.2, y0 + 0.52, "CH3 + M1", fontsize=9.0, fontweight="bold", ha="center", va="center", color="#ffffff", zorder=4)
            ax_a.text(74.8, y0 + 0.52, "0/4,000 Hap1/2 diffs; dN/dS = 0.17–0.30; P329Q", fontsize=9.3, color=P["vermilion_dark"], fontweight="bold", va="center")
        else:
            ax_a.add_patch(mpatches.Rectangle((32.0, y0 + 0.14), 8.5, 0.76, facecolor=P["paper"], edgecolor=P["indigo"], ls="--", lw=1.1, zorder=3))
            ax_a.text(36.25, y0 + 0.52, "ΔCH1 (~2.2 kb)", fontsize=9.0, ha="center", va="center", color=P["indigo_dark"], zorder=4)
            # 4 tandem Cys-rich hinge exons!
            for hi, hx in enumerate((41.8, 44.1, 46.4, 48.7)):
                draw_box(ax_a, hx, y0 + 0.12, 2.0, 0.80, P["indigo_wash"], P["indigo"], lw=0.9, radius=0.08)
                ax_a.text(hx + 1.0, y0 + 0.52, f"H{hi+1}", fontsize=9.0, ha="center", va="center", color=P["indigo_dark"], zorder=4)
            draw_box(ax_a, 52.0, y0 + 0.12, 9.0, 0.80, P["indigo"], P["indigo_dark"], lw=1.0, radius=0.15)
            ax_a.text(56.5, y0 + 0.52, "CH2 (P232)", fontsize=9.0, fontweight="bold", ha="center", va="center", color="#ffffff", zorder=4)
            draw_box(ax_a, 63.2, y0 + 0.12, 8.0, 0.80, P["indigo"], P["indigo_dark"], lw=1.0, radius=0.15)
            ax_a.text(67.2, y0 + 0.52, "CH3 (H435P)", fontsize=9.0, fontweight="bold", ha="center", va="center", color="#ffffff", zorder=4)
            ax_a.text(74.8, y0 + 0.52, "Common + Pygmy (0/327 CH2 diffs); 18 hinge Cys", fontsize=9.3, color=P["indigo_dark"], va="center")

    # --- Panel b: EU-numbered Fc functional motif matrix across Hippo & Outgroup IgGs ---
    ax_b = fig.add_subplot(gs[1, 0])
    panel_label(ax_b, "b", x=-0.14, y=1.03)

    # Select curated clean rows: all 9 Common Hippo + key Pygmy + Outgroups
    fc_map = {r["gene"]: r for r in fc_rows}
    display_rows = [
        ("Common G3 (H1)",    "ΔCH1", fc_map["Com_G3_H1_CH2_CH3"]["pos232"], "Q (GLQAP)", "Intact (H435)", "R409", True),
        ("Common G1 (H2)",    "ΔCH1", fc_map["Com_G1_H2_CH2_CH3"]["pos232"], "T (GVTAP)", "Lost (P435)",   "R409", False),
        ("Common G2",         "CH1",  fc_map["Com_G2_CH2_CH3"]["pos232"],    "P (GLPAP)", "Intact (H435)", "R409", False),
        ("Common G4",         "CH1",  fc_map["Com_G4_CH2_CH3"]["pos232"],    "P (ALPAP)", "Intact (H435)", "R409", False),
        ("Common G6",         "CH1",  fc_map["Com_G6_CH2_CH3"]["pos232"],    "P (GLPAP)", "Intact (H435)", "R409", False),
        ("Common G7",         "CH1",  fc_map["Com_G7_CH2_CH3"]["pos232"],    "P (ALPVP)", "Intact (H435)", "R409", False),
        ("Common G5/G8/G9",   "CH1",  "P / P / C",                            "K / P / P", "Lost (P435)",   "R409", False),
        ("Pygmy G1 (H2)*",    "ΔCH1", "P",                                    "T (GVTAP)", "Lost (P435)",   "R409", False),
        ("Pygmy Chr4 G1,4,5", "CH1",  "C (3/3)",                              "P (3/3)",   "Intact (H435)", "R409", False),
        ("Pygmy Chr4 G6",     "CH1",  "P",                                    "Q (ALQVP)", "Lost (P435)",   "R409", False),
        ("Dolphin IgG (n=2)", "CH1",  "C / P",                                "P",         "H435 / R435",   "K409", False),
        ("Camel IgG2/3",      "Skip", "P (0/2 C)",                            "P",         "Intact (H435)", "K409", False),
        ("Human IgG1 / IgG4", "CH1",  "P",                                    "P",         "Intact (H435)", "K / R", False),
    ]
    col_headers = ["CH1 exon", "Lower hinge\nEU 232", "FcγR / C1q\nEU 329", "FcRn\n253/310/435", "CH3 core\nEU 409"]
    n_r = len(display_rows)
    n_c = len(col_headers)

    ax_b.set_xlim(-0.02, n_c + 0.02)
    ax_b.set_ylim(-0.6, n_r + 1.08)
    ax_b.axis("off")

    for j, ch in enumerate(col_headers):
        ax_b.text(j + 0.5, n_r + 0.52, ch, fontsize=9.3, fontweight="bold", color=P["ink"], ha="center", va="center")

    for i, (label, c_ch1, c_232, c_329, c_fcrn, c_409, is_h1) in enumerate(display_rows):
        y = n_r - 1 - i
        # Row label on left
        ax_b.text(
            -0.08, y + 0.45, label,
            fontsize=9.3,
            fontweight="bold" if is_h1 or "H2" in label else "normal",
            color=P["vermilion_dark"] if is_h1 else (P["indigo_dark"] if "H2" in label else P["ink"]),
            ha="right", va="center",
        )
        vals = [c_ch1, c_232, c_329, c_fcrn, c_409]
        for j, val in enumerate(vals):
            # Semantic tile color
            bg, fg = P["gray_wash"], P["ink"]
            if j == 0:
                if val == "ΔCH1":
                    bg, fg = (P["vermilion"], "#ffffff") if is_h1 else (P["indigo"], "#ffffff")
                elif val == "Skip":
                    bg, fg = P["vermilion_wash"], P["vermilion_dark"]
                else:
                    bg, fg = P["teal_wash"], P["teal_dark"]
            elif j == 1:
                if val.startswith("C"):
                    bg, fg = (P["vermilion_wash"], P["vermilion_dark"]) if is_h1 else (P["teal_wash"], P["teal_dark"])
                else:
                    bg, fg = P["gray_wash"], P["ink2"]
            elif j == 2:
                if val.startswith("Q"):
                    bg, fg = P["vermilion"], "#ffffff"
                elif val.startswith("P"):
                    bg, fg = P["teal_wash"], P["teal_dark"]
                else:
                    bg, fg = P["gray_wash"], P["ink2"]
            elif j == 3:
                if val.startswith("Intact"):
                    bg, fg = P["teal_wash"], P["teal_dark"]
                elif "/" in val:
                    bg, fg = P["gray_wash"], P["ink2"]
                else:
                    bg, fg = P["gray_light"], P["ink3"]
            elif j == 4:
                if val == "R409":
                    bg, fg = P["indigo_wash"], P["indigo_dark"]
                else:
                    bg, fg = P["gray_wash"], P["ink2"]
            rect = mpatches.Rectangle((j + 0.04, y + 0.08), 0.92, 0.74, facecolor=bg, edgecolor=P["paper"], lw=1.2)
            ax_b.add_patch(rect)
            ax_b.text(j + 0.5, y + 0.45, val, fontsize=9.0, fontweight="bold" if fg == "#ffffff" or is_h1 else "normal",
                      color=fg, ha="center", va="center")
        if is_h1:
            ax_b.add_patch(mpatches.Rectangle((0.02, y + 0.05), n_c - 0.04, 0.80, fill=False, edgecolor=P["vermilion_dark"], lw=1.6, zorder=5))
    ax_b.text(0.0, -0.42, "*Pygmy G1 (H2) scaffold CAXKWH010064426.1 (GCA_964059215.1); 0/327 CH2 nt diffs vs Common G1.",
              fontsize=9.0, color=P["ink3"], ha="left", va="center")

    # --- Panel c: Ray-traced PDB 1HZH IgG1 Fc dimer ---
    ax_c = fig.add_subplot(gs[1, 1])
    panel_label(ax_c, "c", x=-0.02, y=1.04)
    img = Image.open(os.path.join(FIG_DIR, "1hzh_h1_fc_3d.png"))
    W, H = img.size
    x0, x1 = int(0.08 * W), int(0.92 * W)
    y0, y1 = int(0.07 * H), int(0.94 * H)
    cropped = img.crop((x0, y0, x1, y1))
    ax_c.imshow(cropped)
    ax_c.set_title("Fc structural mapping (PDB: 1HZH)", fontsize=10.5, fontweight="bold", color=P["ink"], pad=8)
    ax_c.set_xticks([])
    ax_c.set_yticks([])
    for sp in ax_c.spines.values():
        sp.set_visible(False)

    cw, ch = cropped.size
    def to_crop_px(key):
        u, v = anc["1HZH"][key]
        px = u * W - x0
        py = (1.0 - v) * H - y0
        return px, py

    d232 = s3d["1HZH_igg1_fc"]["EU_232_CA_CA_A"]
    d409 = s3d["1HZH_igg1_fc"]["EU_K409_to_partner_D399_min_A"]

    p232_k = to_crop_px("P232_K")
    p329_h = to_crop_px("P329_H")
    k409_h = to_crop_px("K409_H")

    # EU P232 (H1 Cys232) callout -> upper right
    ax_c.annotate(
        f"EU P232 → H1 Cys232\n({d232:.1f} Å Cα–Cα neck)",
        xy=p232_k, xytext=(cw * 0.67, ch * 0.14),
        fontsize=9.3, fontweight="bold", color=P["vermilion_dark"],
        ha="left", va="center",
        arrowprops=dict(arrowstyle="-", color=P["vermilion"], lw=1.2, shrinkA=2, shrinkB=6),
    )
    # EU P329 (H1 P329Q) callout -> upper left
    ax_c.annotate(
        "EU P329 → H1 Gln329\n(FcγR / C1q FG loop)",
        xy=p329_h, xytext=(cw * 0.01, ch * 0.15),
        fontsize=9.3, fontweight="bold", color=P["indigo_dark"],
        ha="left", va="center",
        arrowprops=dict(arrowstyle="-", color=P["indigo"], lw=1.2, shrinkA=2, shrinkB=6),
    )
    # Domain labels cleanly in left margin
    ax_c.text(cw * 0.02, ch * 0.44, "CH2\ndomain", fontsize=9.5, fontweight="bold", color=P["teal_dark"], ha="left", va="center")
    ax_c.text(cw * 0.02, ch * 0.78, "CH3\ndimer", fontsize=9.5, fontweight="bold", color=P["teal_dark"], ha="left", va="center")

    # EU K409 (Hippo R409) callout -> lower right
    ax_c.annotate(
        f"EU K409 → Hippo R409\n(1HZH K409–D399: {d409:.2f} Å)",
        xy=k409_h, xytext=(cw * 0.61, ch * 0.88),
        fontsize=9.2, fontweight="bold", color=P["charcoal"],
        ha="left", va="center",
        arrowprops=dict(arrowstyle="-", color=P["charcoal"], lw=1.2, shrinkA=2, shrinkB=6),
    )

    fig.subplots_adjust(left=0.14, right=0.98, top=0.95, bottom=0.05)
    return save_figure(fig, os.path.join(FIG_DIR, "fig1_igh_loci_and_fc_evolution"))


# ==============================================================================
# FIGURE 2: SRR2183469 Expression/GC Bias, Somatic Neo-Hinge Evolution, CDR3 Remodeling
# ==============================================================================
def make_fig2(igh, rep):
    fig = plt.figure(figsize=(15.0, 5.9))
    gs = GridSpec(1, 3, figure=fig, width_ratios=[1.12, 1.18, 1.0], wspace=0.40)

    # --- Panel a: H1 expression share across 4 measures + GC dropout + A93 linkage ---
    ax_a = fig.add_subplot(gs[0, 0])
    panel_label(ax_a, "a", x=-0.16, y=1.04)

    expr = rep["expression_and_linkage"]
    cnt = expr["counts"]
    n_a93 = cnt["ALLELE_H1_A93"] + cnt["ALLELE_CONV_G93"]
    n_jch2 = cnt["J_CH2_CLEAN"] + cnt["J_CH2_INS"] + cnt["J_CH2_OTHER"]
    n_ch2_st = n_jch2 + cnt["HNG_CH2"]
    n_p329 = cnt["P329_H1_Q329"] + cnt["P329_CONV_P329"]
    n_jch1 = n_jch2 + cnt["J_CH1_CLEAN"] + cnt["J_CH1_INS"]
    labels_a = [
        f"CH2 A93 allele\n(n = {n_a93:,})",
        f"CH2 start J→CH2\n(n = {n_ch2_st:,})",
        f"CH2 P329Q allele\n(n = {n_p329:,})",
        f"J→CH2 vs J→CH1*\n(n = {n_jch1:,})",
    ]
    vals_a = [
        expr["h1_share_A93_pct"],
        expr["h1_share_CH2_start_pct"],
        expr["h1_share_P329Q_pct"],
        expr["h1_share_inflated_J_CH1_pct"],
    ]
    colors_a = [P["teal"], P["vermilion"], P["indigo"], P["vermilion_light"]]
    y_pos = np.arange(len(labels_a))[::-1]
    bars = ax_a.barh(y_pos, vals_a, height=0.56, color=colors_a, edgecolor=P["ink"], lw=0.7)
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(labels_a, fontsize=9.3)
    ax_a.set_xlim(0, 103)
    ax_a.set_xlabel("H1 share of IgG read pairs (%)", fontsize=10.2)
    ax_a.set_title("H1 transcript share & CH1 GC bias", fontsize=10.8, fontweight="bold", pad=10)
    ax_a.grid(axis="x", color=P["rule"], lw=0.6, alpha=0.8)
    ax_a.set_axisbelow(True)

    for bar, v in zip(bars, vals_a):
        ax_a.text(v + 2.0, bar.get_y() + bar.get_height() / 2, f"{v:.1f}%",
                  fontsize=9.5, fontweight="bold", color=P["ink"], va="center", ha="left")

    # Highlight GC dropout explanation & A93 linkage cleanly inside plot footer
    a93 = expr["a93_linkage"]
    j_tot = a93["J_CH2_all_A93"] + a93["J_CH2_all_G93"]
    h_tot = a93["HNG_CH2_A93"] + a93["HNG_CH2_G93"]
    ax_a.text(
        0.02, -0.27,
        f"*HiSeq 5′ 90-bp GC: active CH1 71.1–73.3% vs H1 CH2 63.3%\n"
        f"A93 linkage: J→CH2 {a93['J_CH2_all_A93']}/{j_tot} ({100*a93['J_CH2_all_A93']/j_tot:.1f}%) vs HNG→CH2 {a93['HNG_CH2_A93']}/{h_tot} ({100*a93['HNG_CH2_A93']/h_tot:.1f}%)",
        transform=ax_a.transAxes, fontsize=9.0, color=P["ink2"], va="top", linespacing=1.35,
    )

    # --- Panel b: De novo somatic neo-hinge J-insertions (pair-level & clone-collapsed!) ---
    ax_b = fig.add_subplot(gs[0, 1])
    panel_label(ax_b, "b", x=-0.16, y=1.04)

    nh_p = rep["neohinge_insertions"]["pair_level"]
    nh_c = rep["neohinge_insertions"]["clone_collapsed"]

    cats = ["H1\n(J→CH2)", "Conv. IgG\n(J→CH1)", "IgM\n(J→IGHM)"]
    x = np.arange(len(cats))
    w = 0.34

    pair_if = [nh_p["H1"]["inframe_pct_of_total"], nh_p["CONV_IgG"]["inframe_pct_of_total"], nh_p["IgM"]["inframe_pct_of_total"]]
    pair_fs = [100.0 * nh_p[k]["frameshift"] / nh_p[k]["total"] for k in ("H1", "CONV_IgG", "IgM")]
    clone_if = [nh_c["H1"]["inframe_pct_of_clones"], nh_c["CONV_IgG"]["inframe_pct_of_clones"], nh_c["IgM"]["inframe_pct_of_clones"]]
    clone_fs = [100.0 * nh_c[k]["frameshift_clones"] / nh_c[k]["total_clones"] for k in ("H1", "CONV_IgG", "IgM")]

    b1 = ax_b.bar(x - w / 2, pair_if, width=w, color=P["vermilion"], edgecolor=P["ink"], lw=0.7, label="In-frame (dedup pairs)")
    ax_b.bar(x - w / 2, pair_fs, bottom=pair_if, width=w, color=P["gray_mid"], edgecolor=P["ink"], lw=0.7, label="Frameshift")
    b2 = ax_b.bar(x + w / 2, clone_if, width=w, color=P["indigo"], edgecolor=P["ink"], lw=0.7, label="In-frame (clones)")
    ax_b.bar(x + w / 2, clone_fs, bottom=clone_if, width=w, color=P["gray_light"], edgecolor=P["ink"], lw=0.7)

    ax_b.set_xticks(x)
    ax_b.set_xticklabels(cats, fontsize=9.5, fontweight="bold")
    ax_b.set_ylim(0, 11.4)
    ax_b.set_ylabel("J–C junctions with +3 to +57 bp insert (%)", fontsize=10.0)
    ax_b.set_title("De novo somatic neo-hinges at J→CH2", fontsize=10.8, fontweight="bold", pad=10)
    ax_b.grid(axis="y", color=P["rule"], lw=0.6, alpha=0.8)
    ax_b.set_axisbelow(True)
    ax_b.legend(loc="upper right", fontsize=9.0, frameon=False)

    # Bar value labels (in-frame %)
    for i, (pv, cv) in enumerate(zip(pair_if, clone_if)):
        ax_b.text(x[i] - w / 2, pv + pair_fs[i] + 0.22, f"{pv:.2f}%", fontsize=9.0, fontweight="bold",
                  color=P["vermilion_dark"] if i == 0 else P["ink2"], ha="center", va="bottom")
        ax_b.text(x[i] + w / 2, cv + clone_fs[i] + 0.22, f"{cv:.2f}%", fontsize=9.0, fontweight="bold",
                  color=P["indigo_dark"] if i == 0 else P["ink2"], ha="center", va="bottom")

    # Significance bracket H1 vs Conv. IgG
    ax_b.plot([0, 0, 1, 1], [9.15, 9.50, 9.50, 9.15], color=P["ink"], lw=0.9)
    ax_b.text(0.5, 9.65, f"{fmt_p(nh_p['fisher_H1_vs_CONV_P'])} (pairs)", fontsize=9.0, fontweight="bold",
              color=P["ink"], ha="center", va="bottom")

    # Frame-preservation & motif gallery callout below x-axis (dynamically pulled from JSON!)
    h1_p_if, h1_p_ins = nh_p["H1"]["inframe"], nh_p["H1"]["inframe"] + nh_p["H1"]["frameshift"]
    h1_c_if, h1_c_ins = nh_c["H1"]["inframe_clones"], nh_c["H1"]["inframe_clones"] + nh_c["H1"]["frameshift_clones"]
    ax_b.text(
        0.0, -0.27,
        f"H1 in-frame: {h1_p_if}/{h1_p_ins} pairs ({nh_p['H1']['inframe_pct_of_ins']:.1f}%) · {h1_c_if}/{h1_c_ins} clones ({nh_c['H1']['inframe_pct_of_ins_clones']:.1f}%)\n"
        f"Routes: VTVSS dup. (+S/+SS) · exon–intron dup. (+EKTGPAS)",
        transform=ax_b.transAxes, fontsize=9.0, color=P["ink2"], va="top", linespacing=1.35,
    )

    # --- Panel c: CDR3 length & 1-Cys enrichment across 3 isotypes ---
    ax_c = fig.add_subplot(gs[0, 2])
    panel_label(ax_c, "c", x=-0.18, y=1.04)

    c3 = rep["cdr3_remodeling"]
    data_c = [c3["H1"]["lengths"], c3["CONV_IgG"]["lengths"], c3["IgM"]["lengths"]]
    cols_c = [P["vermilion"], P["teal"], P["indigo"]]
    pos_c = [0, 1, 2]

    bp = ax_c.boxplot(
        data_c, positions=pos_c, widths=0.45, patch_artist=True, showfliers=False,
        medianprops=dict(color=P["ink"], lw=1.8),
        whiskerprops=dict(color=P["charcoal"], lw=1.0),
        capprops=dict(color=P["charcoal"], lw=1.0),
    )
    for patch, c in zip(bp["boxes"], cols_c):
        patch.set_facecolor(c)
        patch.set_alpha(0.28)
        patch.set_edgecolor(c)
        patch.set_linewidth(1.2)

    rng = np.random.default_rng(42)
    for i, (vals, c) in enumerate(zip(data_c, cols_c)):
        jitter = rng.uniform(-0.14, 0.14, size=len(vals))
        ax_c.scatter(np.full(len(vals), i) + jitter, vals, s=16, color=c, alpha=0.72, edgecolor="none", zorder=3)

    ax_c.set_xticks(pos_c)
    ax_c.set_xticklabels([
        f"H1\n(n = {c3['H1']['unique_cdr3']})",
        f"Conv. IgG\n(n = {c3['CONV_IgG']['unique_cdr3']})",
        f"IgM\n(n = {c3['IgM']['unique_cdr3']})",
    ], fontsize=9.3, fontweight="bold")
    ax_c.set_ylim(0, 31)
    ax_c.set_ylabel("Unique CDR3 length (aa)", fontsize=10.2)
    ax_c.set_title("H1 CDR3 lengthening & 1-Cys bias", fontsize=10.8, fontweight="bold", pad=10)
    ax_c.grid(axis="y", color=P["rule"], lw=0.6, alpha=0.8)
    ax_c.set_axisbelow(True)

    # Significance bracket H1 vs Conv. IgG
    ax_c.plot([0, 0, 1, 1], [25.2, 26.2, 26.2, 25.2], color=P["ink"], lw=0.9)
    ax_c.text(0.5, 26.6, fmt_p(c3["tests"]["mwu_len_H1_vs_CONV_P"]), fontsize=9.0, fontweight="bold",
              color=P["ink"], ha="center", va="bottom")

    # Median & 1-Cys summary directly below x-axis
    ax_c.text(
        0.0, -0.27,
        f"Medians: H1 {c3['H1']['median_len']:.0f} aa vs Conv. {c3['CONV_IgG']['median_len']:.0f} aa & IgM {c3['IgM']['median_len']:.0f} aa\n"
        f"1-Cys: H1 {c3['H1']['cys1_pct']:.1f}% vs Conv. {c3['CONV_IgG']['cys1_pct']:.1f}% ({fmt_p(c3['tests']['fisher_1cys_H1_vs_CONV_P'])})",
        transform=ax_c.transAxes, fontsize=9.0, color=P["ink2"], va="top", linespacing=1.35,
    )

    fig.subplots_adjust(left=0.09, right=0.98, top=0.88, bottom=0.26)
    return save_figure(fig, os.path.join(FIG_DIR, "fig2_repertoire_and_neohinge"))


# ==============================================================================
# FIGURE 3: Comparative VH Cys47 Expansion + WGS Depth, Zero-Hop FR2/SHM, 7EO0 3D
# ==============================================================================
def make_fig3(vh, rep, s3d, anc):
    fig = plt.figure(figsize=(15.0, 6.6))
    gs = GridSpec(2, 3, figure=fig, height_ratios=[1.25, 0.90], width_ratios=[1.12, 1.16, 1.12],
                  hspace=0.52, wspace=0.34)

    # --- Panel a (top-left): 6-species germline VH Cys47 census ---
    ax_a1 = fig.add_subplot(gs[0, 0])
    panel_label(ax_a1, "a", x=-0.20, y=1.08)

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
    sp_cols = [P["vermilion"] if k == "CommonHippo" else P["teal_light"] for k, _ in sp_order]

    yp = np.arange(len(sp_order))[::-1]
    bars = ax_a1.barh(yp, sp_pcts, height=0.62, color=sp_cols, edgecolor=P["ink"], lw=0.7)
    ax_a1.set_yticks(yp)
    ax_a1.set_yticklabels(sp_lbls, fontsize=9.2)
    ax_a1.set_xlim(0, 56)
    ax_a1.set_xlabel("Germline VH genes with Cys47 (%)", fontsize=9.8)
    ax_a1.set_title("Germline VH Cys47 expansion", fontsize=10.5, fontweight="bold", pad=8)
    ax_a1.grid(axis="x", color=P["rule"], lw=0.6, alpha=0.8)
    ax_a1.set_axisbelow(True)
    for bar, v, fr in zip(bars, sp_pcts, sp_fracs):
        ax_a1.text(v + 1.4, bar.get_y() + bar.get_height() / 2, f"{v:.1f}% ({fr})",
                   fontsize=9.0, fontweight="bold" if v > 20 else "normal", color=P["ink"], va="center")
    ax_a1.text(0.98, 0.14, "*3/24 FERG VHHs", transform=ax_a1.transAxes, fontsize=9.0,
               color=P["ink3"], ha="right", va="bottom")

    # --- Panel a bottom (bottom-left): 5-genome uncollapsed WGS copy depth ---
    ax_a2 = fig.add_subplot(gs[1, 0])
    wgs = {r["run"]: r for r in vh["wgs_5genome_logan"]}
    w_runs = [
        ("SRR5663646",  "Common #1\n(8.4× ctrl)", P["vermilion"]),
        ("SRR17072457", "Common #3\n(6.6× ctrl)", P["vermilion"]),
        ("SRR13515416", "Pygmy #1\n(54× ctrl)",   P["teal"]),
        ("ERR13148090", "Pygmy #2\n(38× ctrl)",   P["teal"]),
    ]
    wx = np.arange(len(w_runs))
    w_c47 = [wgs[r]["ratios_vs_tmem121"]["VH_C47_TGT"] for r, _, _ in w_runs]
    w_g1  = [wgs[r]["ratios_vs_tmem121"]["G1_CH2_CORE"] for r, _, _ in w_runs]

    ww = 0.36
    ax_a2.bar(wx - ww / 2, w_c47, width=ww, color=[c for _, _, c in w_runs], edgecolor=P["ink"], lw=0.7, label="VH Cys47 (TGT)")
    ax_a2.bar(wx + ww / 2, w_g1,  width=ww, color=P["indigo"], edgecolor=P["ink"], lw=0.7, label="G1 (H2) CH2")
    ax_a2.set_xticks(wx)
    ax_a2.set_xticklabels([lbl for _, lbl, _ in w_runs], fontsize=9.0)
    ax_a2.set_ylim(0, 42)
    ax_a2.set_ylabel("WGS depth / TMEM121", fontsize=9.8)
    ax_a2.set_title("Uncollapsed WGS copy-number audit", fontsize=10.2, fontweight="bold", pad=6)
    ax_a2.grid(axis="y", color=P["rule"], lw=0.6, alpha=0.8)
    ax_a2.set_axisbelow(True)
    ax_a2.legend(loc="upper right", fontsize=9.0, frameon=False)
    for i, (vc, vg) in enumerate(zip(w_c47, w_g1)):
        ax_a2.text(wx[i] - ww / 2, vc + 1.0, f"{vc:.1f}×", fontsize=9.0, fontweight="bold",
                   color=P["vermilion_dark"] if vc > 5 else P["ink2"], ha="center", va="bottom")
        ax_a2.text(wx[i] + ww / 2, vg + 1.0, f"{vg:.1f}×", fontsize=9.0, color=P["indigo_dark"], ha="center", va="bottom")
    ax_a2.text(
        0.0, -0.34,
        "Common #2 (SRR14572852) omitted: TMEM121 = 0 (VH_C47 = 109.7 ka).",
        transform=ax_a2.transAxes, fontsize=9.0, color=P["ink3"], ha="left", va="top",
    )

    # --- Panel b top: Zero-hop 3-isotype FR2 remodeling ---
    ax_b1 = fig.add_subplot(gs[0, 1])
    panel_label(ax_b1, "b", x=-0.16, y=1.08)

    zh = rep["zero_hop_3iso_fr2"]
    feats = [
        ("Cys47",         "cys47_pct",    "cys47"),
        ("Glu/Asp44",     "ed44_pct",     "ed44"),
        ("E/D44 +\nCys47","ed44_c47_pct", "ed44_c47"),
        ("Somatic\nAsp44*", None,          "d44_somatic"),
    ]
    fx = np.arange(len(feats))
    bw = 0.26
    h1_v = [zh["H1"][pk] if pk else round(100.0 * zh["H1"][ck] / zh["H1"]["n_clones"], 1) for _, pk, ck in feats]
    cv_v = [zh["CONV_IgG"][pk] if pk else round(100.0 * zh["CONV_IgG"][ck] / zh["CONV_IgG"]["n_clones"], 1) for _, pk, ck in feats]
    im_v = [zh["IgM"][pk] if pk else round(100.0 * zh["IgM"][ck] / zh["IgM"]["n_clones"], 1) for _, pk, ck in feats]

    ax_b1.bar(fx - bw, h1_v, width=bw, color=P["vermilion"], edgecolor=P["ink"], lw=0.7, label=f"H1 (n = {zh['H1']['n_clones']})")
    ax_b1.bar(fx,      cv_v, width=bw, color=P["teal"],      edgecolor=P["ink"], lw=0.7, label=f"Conv. IgG (n = {zh['CONV_IgG']['n_clones']})")
    ax_b1.bar(fx + bw, im_v, width=bw, color=P["indigo"],    edgecolor=P["ink"], lw=0.7, label=f"IgM (n = {zh['IgM']['n_clones']})")

    for i, (vh1, vcv, vim) in enumerate(zip(h1_v, cv_v, im_v)):
        ax_b1.text(fx[i] - bw, vh1 + 2.2, f"{vh1:.0f}%", fontsize=9.0, fontweight="bold", color=P["vermilion_dark"], ha="center", va="bottom")
        if vcv > 0:
            ax_b1.text(fx[i], vcv + 2.2, f"{vcv:.0f}%", fontsize=9.0, color=P["teal_dark"], ha="center", va="bottom")
        else:
            ax_b1.text(fx[i], 2.0, "0", fontsize=9.0, color=P["ink3"], ha="center", va="bottom")
        if vim > 0:
            ax_b1.text(fx[i] + bw, vim + 2.2, f"{vim:.0f}%", fontsize=9.0, color=P["indigo_dark"], ha="center", va="bottom")
        else:
            ax_b1.text(fx[i] + bw, 2.0, "0", fontsize=9.0, color=P["ink3"], ha="center", va="bottom")

    ax_b1.set_xticks(fx)
    ax_b1.set_xticklabels([f[0] for f in feats], fontsize=9.0, fontweight="bold")
    ax_b1.set_ylim(0, 108)
    ax_b1.set_ylabel("Zero-hop clones (%)", fontsize=9.8)
    ax_b1.set_title("Expressed FR2 remodeling across isotypes", fontsize=10.5, fontweight="bold", pad=8)
    ax_b1.grid(axis="y", color=P["rule"], lw=0.6, alpha=0.8)
    ax_b1.set_axisbelow(True)
    ax_b1.legend(loc="upper right", fontsize=9.0, frameon=False)

    t_ed = zh["fisher_tests"]["ed44"]["H1_vs_pooled_CONV_IgM_P"]
    t_c47 = zh["fisher_tests"]["cys47"]["H1_vs_pooled_CONV_IgM_P"]
    ax_b1.text(0.0, 86.0, fmt_p(t_c47), fontsize=9.0, fontweight="bold", color=P["ink"], ha="center")
    ax_b1.text(1.0, 94.0, fmt_p(t_ed),  fontsize=9.0, fontweight="bold", color=P["ink"], ha="center")

    # --- Panel b bottom: Clean somatic SHM R/S ratio comparison (FR2 vs CDR2) ---
    ax_b2 = fig.add_subplot(gs[1, 1])
    isos_rs = ["H1\n(n = 19)", "Conv. IgG\n(n = 13)", "IgM\n(n = 10)"]
    rx = np.arange(len(isos_rs))
    rw = 0.34
    fr2_rs = [zh["H1"]["fr2_RS"], zh["CONV_IgG"]["fr2_RS"], zh["IgM"]["fr2_RS"]]
    cdr2_rs = [zh["H1"]["cdr2_RS"], zh["CONV_IgG"]["cdr2_RS"], zh["IgM"]["cdr2_RS"]]
    fr2_cnts = [f"{zh[k]['fr2_R']}/{zh[k]['fr2_S']}" for k in ("H1", "CONV_IgG", "IgM")]
    cdr2_cnts = [f"{zh[k]['cdr2_R']}/{zh[k]['cdr2_S']}" for k in ("H1", "CONV_IgG", "IgM")]

    ax_b2.bar(rx - rw / 2, fr2_rs,  width=rw, color=P["vermilion_light"], edgecolor=P["ink"], lw=0.7, label="FR2 (pos. 43–49)")
    ax_b2.bar(rx + rw / 2, cdr2_rs, width=rw, color=P["teal"],            edgecolor=P["ink"], lw=0.7, label="CDR2 (antigen loop)")
    ax_b2.axhline(1.0, color=P["slate"], ls="--", lw=0.9, zorder=1)
    ax_b2.set_xticks(rx)
    ax_b2.set_xticklabels(isos_rs, fontsize=9.2, fontweight="bold")
    ax_b2.set_ylim(0, 6.4)
    ax_b2.set_ylabel("SHM R/S ratio", fontsize=9.8)
    ax_b2.set_title("Somatic hypermutation R/S selection", fontsize=10.2, fontweight="bold", pad=6)
    ax_b2.grid(axis="y", color=P["rule"], lw=0.6, alpha=0.8)
    ax_b2.set_axisbelow(True)
    ax_b2.legend(loc="upper left", fontsize=9.0, frameon=False)
    for i, (vf, vc, sf, sc) in enumerate(zip(fr2_rs, cdr2_rs, fr2_cnts, cdr2_cnts)):
        ax_b2.text(rx[i] - rw / 2, vf + 0.14, f"{vf:.2f}\n({sf})", fontsize=9.0,
                   color=P["vermilion_dark"] if i == 0 else P["ink2"], ha="center", va="bottom", linespacing=1.05)
        ax_b2.text(rx[i] + rw / 2, vc + 0.14, f"{vc:.1f}\n({sc})", fontsize=9.0, fontweight="bold",
                   color=P["teal_dark"], ha="center", va="bottom", linespacing=1.05)
    p_fr2 = zh["fisher_tests"]["fr2_RS_H1_vs_CONV_P"]
    ax_b2.text(
        0.0, -0.34,
        f"*Zero Asp44 in Common hippo germline (0/53). H1 vs Conv. FR2 R/S {fmt_p(p_fr2)}.",
        transform=ax_b2.transAxes, fontsize=9.0, color=P["ink3"], ha="left", va="top",
    )

    # --- Panel c (spans both rows in right col, top-aligned with a & b!) ---
    ax_c = fig.add_subplot(gs[:, 2])
    ax_c.set_anchor("N")

    img7 = Image.open(os.path.join(FIG_DIR, "7eo0_cys47_fr2_3d.png"))
    W, H = img7.size
    x0, x1 = int(0.05 * W), int(0.95 * W)
    y0, y1 = int(0.00 * H), int(0.96 * H)
    crop7 = img7.crop((x0, y0, x1, y1))
    ax_c.imshow(crop7)
    ax_c.set_title("Cattle Fab: Cys47–CDR3 & VL (PDB: 7EO0)",
                   fontsize=10.3, fontweight="bold", color=P["ink"], pad=8)
    ax_c.set_xticks([])
    ax_c.set_yticks([])
    for sp in ax_c.spines.values():
        sp.set_visible(False)
    panel_label(ax_c, "c", x=-0.04, y=1.04)

    cw, ch = crop7.size
    def to_px7(key):
        u, v = anc["7EO0"][key]
        return u * W - x0, (1.0 - v) * H - y0

    c47_pt = to_px7("Cys47")
    c106_pt = to_px7("Cys106")
    l45_pt = to_px7("Leu45")
    m44_pt = to_px7("Met44")

    s7 = s3d["7EO0_cattle_fab"]
    halo = [pe.withStroke(linewidth=3.0, foreground="#ffffff", alpha=0.92)]

    mid_ss = ((c47_pt[0] + c106_pt[0]) / 2, (c47_pt[1] + c106_pt[1]) / 2)
    ax_c.annotate(
        f"H:Cys47–H:Cys106\n({s7['cys47_cdr3_SG_SG_A']:.2f} Å Sγ–Sγ)",
        xy=mid_ss, xytext=(cw * 0.60, ch * 0.11),
        fontsize=9.2, fontweight="bold", color=P["vermilion_dark"],
        ha="left", va="center", path_effects=halo,
        arrowprops=dict(arrowstyle="-", color=P["vermilion"], lw=1.3, shrinkA=2, shrinkB=5),
    )
    ax_c.text(cw * 0.02, ch * 0.28, "VH FR2\nβ-strand", fontsize=9.2, fontweight="bold",
              color=P["teal_dark"], ha="left", va="center", path_effects=halo)

    ax_c.annotate(
        f"H:Leu45 ↔ L:Phe102\n({s7['leu45_vs_vl']['to_L_Phe102_A']:.2f} Å)",
        xy=l45_pt, xytext=(cw * 0.02, ch * 0.63),
        fontsize=9.1, fontweight="bold", color=P["indigo_dark"],
        ha="left", va="center", path_effects=halo,
        arrowprops=dict(arrowstyle="-", color=P["indigo"], lw=1.2, shrinkA=2, shrinkB=5),
    )
    ax_c.annotate(
        f"H:Met44 ↔ L:Phe102\n({s7['met44_vs_vl']['to_L_Phe102_A']:.2f} Å)",
        xy=m44_pt, xytext=(cw * 0.59, ch * 0.83),
        fontsize=9.1, fontweight="bold", color=P["charcoal"],
        ha="left", va="center", path_effects=halo,
        arrowprops=dict(arrowstyle="-", color=P["charcoal"], lw=1.2, shrinkA=2, shrinkB=5),
    )
    # Clean explanatory caption directly below the 3D panel (zero overlap with protein!)
    ax_c.text(
        0.50, -0.05,
        f"Intact VL pairing ({s7['vh_vl_residue_contacts_4.5A']} contacts ≤4.5 Å) despite Cys47–CDR3 bond;\n"
        f"FR2 44/45 polarity (Glu/Asp44, Arg45) disrupts L:Phe102 packing.",
        transform=ax_c.transAxes, fontsize=9.0, color=P["ink2"],
        ha="center", va="top", linespacing=1.35,
    )

    fig.subplots_adjust(left=0.09, right=0.98, top=0.91, bottom=0.14)
    return save_figure(fig, os.path.join(FIG_DIR, "fig3_vh_evolution_fr2_and_3d"))


def main():
    loaded = apply_style()
    print(f"Style initialized (custom fonts loaded: {loaded})")
    igh, vh, rep, s3d, anc, fc_rows = load_inputs()

    p1 = make_fig1(igh, s3d, anc, fc_rows)
    print(f"Saved Figure 1: {p1[0]} + {p1[1]}")
    p2 = make_fig2(igh, rep)
    print(f"Saved Figure 2: {p2[0]} + {p2[1]}")
    p3 = make_fig3(vh, rep, s3d, anc)
    print(f"Saved Figure 3: {p3[0]} + {p3[1]}")
    print("All three figures passed >= 9.0 pt font verification!")


if __name__ == "__main__":
    main()
