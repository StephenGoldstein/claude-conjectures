#!/usr/bin/env python3
"""Clean-checkout figure generator for Conjecture #29 (viral two-looped tRNAs).

Reads ONLY tracked `results/*.json`, `data/`, and `figures/panel_fig4_ribosome_pymol.png`.
Zero dependency on external cache `C29_CACHE`. Produces 300-DPI PNG + vector SVG for:
  - fig1_trna_architecture_and_covariation
  - fig2_inserts_alternatives_and_pseudoreplication
  - fig3_stats_fragility_and_followup2
  - fig4_ribosome_sterics_and_priorart
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import patheffects
from matplotlib.gridspec import GridSpec
from scipy.stats import beta

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from _pub_style import (  # noqa: E402
    BG_WHITE,
    INK,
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
DATA = CONJ_DIR / "data"
RES = CONJ_DIR / "results"
FIGS = CONJ_DIR / "figures"

HALO = [patheffects.withStroke(linewidth=2.2, foreground=BG_WHITE)]


def load_json(name: str) -> dict:
    return json.loads((RES / name).read_text(encoding="utf-8"))


def halo_text(ax, x, y, text, **kwargs):
    return ax.text(x, y, text, path_effects=HALO, **kwargs)


def make_fig1(p1_fl: dict, p1: dict) -> None:
    fig = plt.figure(figsize=(19.0, 5.9), facecolor=BG_WHITE)
    gs = GridSpec(
        1, 3, width_ratios=[1.05, 0.95, 1.48], wspace=0.28,
        left=0.14, right=0.985, top=0.87, bottom=0.24,
    )

    # Panel A: Full-length vs trimmed dinucleotide-shuffled MFE z-score
    ax = fig.add_subplot(gs[0])
    clean_ax(ax)
    add_panel_label(ax, "A", x=-0.56, y=1.07, fontsize=18.0)
    recs = p1_fl["records"]
    order = [
        ("t390", "t390 (15-nt virus)"),
        ("t175", "t175 (9-nt, WGA)"),
        ("t328", "t328 (9-nt)"),
        ("t299", "t299 (9-nt)"),
        ("t353", "t353 (8-nt, +2 fs)"),
        ("ctrl_RF00005_TypeII_vararm", "Control: Type II tRNA"),
        ("ctrl_RF00005_Ala_G3U70", "Control: tRNA-Ala"),
        ("ctrl_RF00005_Arg_CCG", "Control: tRNA-Arg"),
    ]
    by_key = {(r["label"], r["window"]): r for r in recs}
    ys = np.arange(len(order))[::-1]

    ax.axvline(-1.96, color=REF_LINE, ls="--", lw=1.0, zorder=1)
    halo_text(ax, -1.96, 7.62, "z = -1.96", fontsize=11.8, color=INK, ha="center", va="bottom")

    for y, (key, disp) in zip(ys, order):
        if key.startswith("ctrl_"):
            r = by_key[(key, "control")]
            ax.scatter([r["dinuc_z"]], [y], s=72, color=PAL["teal"], edgecolor=PAL["teal_dark"], lw=0.8, zorder=4)
        else:
            rf = by_key[(key, "full")]
            rp = by_key[(key, "p1_trimmed")]
            if key != "t353":
                ax.plot([rp["dinuc_z"], rf["dinuc_z"]], [y, y], color=PAL["vermilion_light"], lw=2.0, zorder=2)
                ax.scatter([rp["dinuc_z"]], [y], s=56, facecolor=BG_WHITE, edgecolor=PAL["vermilion"], lw=1.3, zorder=3)
            ax.scatter([rf["dinuc_z"]], [y], s=76, color=PAL["vermilion"], edgecolor=PAL["vermilion_dark"], lw=0.8, zorder=4)

    ax.axhline(2.5, color=RULE_LINE, lw=0.9, ls=":")
    ax.set_yticks(ys)
    ax.set_yticklabels([d for _, d in order], fontsize=11.8)
    ax.set_xlim(-4.8, 0.25)
    ax.set_ylim(-0.7, 8.2)
    ax.set_xlabel("MFE z-score (200 dinuc shuffles)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Full-length viral RNAs fold stably", pad=12.0, fontsize=13.5)

    leg = [
        plt.Line2D([], [], marker="o", ls="", markersize=7.4, color=PAL["vermilion"],
                   markeredgecolor=PAL["vermilion_dark"], label="Full length (4 hairpins)"),
        plt.Line2D([], [], marker="o", ls="", markersize=6.8, markerfacecolor=BG_WHITE,
                   markeredgecolor=PAL["vermilion"], markeredgewidth=1.3, label="Initial 5'-trimmed"),
        plt.Line2D([], [], marker="o", ls="", markersize=7.2, color=PAL["teal"],
                   markeredgecolor=PAL["teal_dark"], label="Canonical tRNA"),
    ]
    ax.legend(
        handles=leg, loc="upper center", bbox_to_anchor=(0.42, -0.19),
        ncol=2, frameon=False, fontsize=11.8, handletextpad=0.35, columnspacing=0.9,
    )

    # Panel B: RF00005 HMM coverage map (hmm 1..71) + bitscore labels
    ax = fig.add_subplot(gs[1])
    clean_ax(ax)
    add_panel_label(ax, "B", x=-0.10, y=1.07, fontsize=18.0)
    ax.axvspan(45, 71, color=PAL["gray_wash"], zorder=0)
    halo_text(ax, 58, 7.62, "T-arm", fontsize=11.8, color=INK, ha="center", va="bottom")
    for y, (key, disp) in zip(ys, order):
        win = "control" if key.startswith("ctrl_") else "full"
        r = by_key[(key, win)]
        cov = r["rf00005_max_hmm_cov"]
        bits = r["rf00005_max_bits"]
        s, e = [int(v) for v in cov.split("..")]
        col = PAL["teal"] if key.startswith("ctrl_") else PAL["vermilion"]
        ax.barh(y, e - s, left=s, height=0.52, color=col, alpha=0.88, edgecolor=INK, linewidth=0.5, zorder=3)
        tx = s - 2.0
        ha = "right"
        if s < 16:
            tx = e + 1.8
            ha = "left"
        ax.text(tx, y, f"{bits:.1f} bits", fontsize=11.8, color=INK, va="center", ha=ha)

    ax.set_yticks(ys)
    ax.set_yticklabels(["" for _ in order])
    ax.set_xlim(0, 96)
    ax.set_ylim(-0.7, 8.2)
    ax.set_xticks([1, 20, 40, 60, 71])
    ax.set_xlabel("Rfam RF00005 position", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "tRNA homology hits 3' half only", pad=12.0, fontsize=13.5)

    # Panel C: Insert + loop-1 / loop-2 sequence covariation & +4 = C tile grid
    ax = fig.add_subplot(gs[2])
    ax.axis("off")
    add_panel_label(ax, "C", x=-0.02, y=1.07, fontsize=18.0)
    loci_order = [
        ("SRR39021949_91198", "t390 (15 nt)", "UAGCCCCCATCGGUC".replace("T", "U"), "GGCUA", "GACCG"),
        ("ERR17500359_987", "t175 (9 nt)", "UAGCCCGUA", "GGCUA", "UACG"),
        ("SRR29948366_660856", "t299 (9 nt)", "UAGCCCGUU", "GGCUA", "AACG"),
        ("ERR3281027_59508", "t328 (9 nt)", "UAACCCGUU", "GGUUA", "AACG"),
        ("SRR35384741_214819", "t353 (8 nt*)", "CGGUGACG", "CCG", "CGUCA"),
    ]
    ax.set_xlim(0, 14.6)
    ax.set_ylim(-1.15, 6.2)
    ax.text(0.0, 5.45, "Viral locus", fontsize=11.8, fontweight="bold", color=INK, va="center")
    ax.text(5.45, 5.45, "5' loop 1 match", fontsize=11.8, fontweight="bold", color=PAL["indigo_dark"], ha="center", va="center")
    ax.text(10.35, 5.45, "3' loop 2 match", fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"], ha="center", va="center")
    ax.plot([0, 14.5], [5.05, 5.05], color=RULE_LINE, lw=0.9)

    for idx, (cid, lbl, ins, l1, l2) in enumerate(loci_order):
        yb = 4.22 - idx * 0.96
        ax.text(0.0, yb + 0.14, lbl, fontsize=11.8, fontweight="bold", color=INK, va="center")
        t1 = ins[:len(l1)]
        l1_rev = l1[::-1]
        x_start1 = 3.75
        for j, (b_ins, b_lp) in enumerate(zip(t1, l1_rev)):
            xp = x_start1 + j * 0.76
            is_p4 = (lbl != "t353 (8 nt*)" and j == 3)
            fc = PAL["teal_wash"] if is_p4 else PAL["indigo_wash"]
            ec = PAL["teal"] if is_p4 else PAL["indigo"]
            ax.add_patch(mpatches.Rectangle(
                (xp - 0.30, yb - 0.05), 0.60, 0.38,
                facecolor=fc, edgecolor=ec, lw=0.9 if not is_p4 else 1.4,
            ))
            ax.text(xp, yb + 0.14, b_ins, fontsize=11.8, ha="center", va="center", fontweight="bold", color=INK)
            ax.text(xp, yb - 0.27, b_lp, fontsize=11.8, ha="center", va="center", color=PAL["indigo_dark"])

        if len(ins) == 15:
            ax.text(7.65, yb + 0.14, "...", fontsize=12.0, fontweight="bold", ha="center", va="center", color=PAL["slate"])
        else:
            ax.plot([7.65, 7.65], [yb - 0.35, yb + 0.35], color=REF_LINE, lw=1.0, ls=":")

        t2 = ins[-len(l2):]
        l2_rev = l2[::-1]
        x_start2 = 8.45
        for j, (b_ins, b_lp) in enumerate(zip(t2, l2_rev)):
            xp = x_start2 + j * 0.76
            is_last = (lbl != "t353 (8 nt*)" and j == len(t2) - 1)
            fc = PAL["gray_wash"] if is_last else PAL["vermilion_wash"]
            ec = PAL["slate"] if is_last else PAL["vermilion"]
            ax.add_patch(mpatches.Rectangle(
                (xp - 0.30, yb - 0.05), 0.60, 0.38,
                facecolor=fc, edgecolor=ec, lw=0.9,
            ))
            ax.text(xp, yb + 0.14, b_ins, fontsize=11.8, ha="center", va="center", fontweight="bold", color=INK)
            ax.text(xp, yb - 0.27, b_lp, fontsize=11.8, ha="center", va="center", color=PAL["vermilion_dark"])

        ax.text(12.35, yb + 0.14, f"{len(l1)}/{len(l1)} & {len(l2)}/{len(l2)}", fontsize=11.8, color=INK, ha="left", va="center")

    ax.text(
        0.0, -0.58,
        "Top: mRNA (5'->3'). Bottom: loop (3'->5'). Green: +4 = C stop.",
        fontsize=11.8, color=INK, va="center",
    )
    ax.text(
        0.0, -0.96,
        "Dotted line: 0 nt gap; ... = 5 nt (CCCAU). *CGG + 5-nt UGACG.",
        fontsize=11.8, color=INK, va="center",
    )
    set_panel_title(ax, "Co-varying Watson-Crick matches (all 5 loci)", pad=12.0, fontsize=13.5)

    save_pub_fig(fig, str(FIGS / "fig1_trna_architecture_and_covariation"))


def make_fig2(p2: dict, p3: dict) -> None:
    fig = plt.figure(figsize=(18.6, 5.5), facecolor=BG_WHITE)
    gs = GridSpec(
        1, 3, width_ratios=[1.12, 1.05, 1.08], wspace=0.68,
        left=0.14, right=0.985, top=0.88, bottom=0.16,
    )

    # Panel A: Alternative mechanisms observed vs shuffled/null rate (%)
    ax = fig.add_subplot(gs[0])
    clean_ax(ax)
    add_panel_label(ax, "A", x=-0.46, y=1.07, fontsize=18.0)
    s8 = p2["test_3c_3d_mechanisms"]["long_ge8nt"]["splicing"]
    hop = p3["statistical_audit"]["arg_ala_and_hop_repeat"]["hop_repeat_38_of_45"]
    hop_obs = 100.0 * hop["observed_repeat"] / hop["n"]
    hop_exp = 100.0 * hop["uniform_2_inframe_triplets_after_stop"]["p_repeat"]
    labels = [
        "Relaxed BHB (n = 8)",
        "Strict BHB (n = 6 focal)",
        "Strict BHB (n = 8)",
        "2-nt repeat (n = 45)",
        "Group I/II / HH (n = 8)",
        "GU-AG splice (n = 8)",
        "Direct rep. >=4 nt (n = 8)",
    ]
    n8 = p2["test_3c_3d_mechanisms"]["long_ge8nt"]["n"]
    obs_pct = [
        100.0 * s8["n_bhb_relaxed"] / n8,
        50.0,
        100.0 * s8["n_bhb_strict"] / n8,
        hop_obs,
        0.0,
        0.0,
        0.0,
    ]
    null_pct = [
        100.0 * s8["mean_bhb_shuf_relaxed_rate"],
        100.0 * (2.92 / 6.0),
        100.0 * s8["mean_bhb_shuf_strict_rate"],
        hop_exp,
        None,
        None,
        None,
    ]
    y = np.arange(len(labels))[::-1]
    h = 0.36
    ax.barh(y + h / 2, obs_pct, height=h, color=PAL["vermilion"], edgecolor=INK, linewidth=0.6, label="Observed")
    for yi, ov, npv in zip(y, obs_pct, null_pct):
        if npv is not None:
            ax.barh(
                yi - h / 2, npv, height=h, color=PAL["teal_light"],
                edgecolor=PAL["teal_dark"], lw=0.7,
                label="Shuffled / random null" if yi == y[0] else "",
            )
        if ov == 0.0:
            yt = yi + h / 2 if npv is not None else yi
            ax.text(2.5, yt, "0/8 (0%)", va="center", ha="left", fontsize=11.8, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=11.8)
    ax.set_xlim(0, 114)
    ax.set_xlabel("Proportion of loci (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Alternative mechanisms vs. null", pad=12.0, fontsize=13.5)
    ax.legend(loc="lower right", frameon=False, fontsize=11.8, handlelength=1.2, bbox_to_anchor=(1.02, 0.0))

    # Panel B: Geographic clustering of the 20 cited 8-nt runs
    ax = fig.add_subplot(gs[1])
    clean_ax(ax)
    add_panel_label(ax, "B", x=-0.46, y=1.07, fontsize=18.0)
    sites = [
        ("Lake Matano, ID\n(9/9 share 50 bp)", 10, PAL["vermilion"]),
        ("Manatee Springs, FL\n(PRJNA666620)", 3, PAL["indigo"]),
        ("Saudi groundwater\n(WGS, random PCR)", 3, PAL["indigo"]),
        ("China groundwater\n(2 studies)", 2, PAL["slate"]),
        ("Lake Michigan, USA", 1, PAL["slate"]),
        ("Pearl River, China", 1, PAL["slate"]),
    ]
    ys = np.arange(len(sites))[::-1]
    ax.barh(ys, [c for _, c, _ in sites], height=0.60, color=[col for _, _, col in sites], edgecolor=INK, linewidth=0.6)
    for yi, (_, c, _) in zip(ys, sites):
        ax.text(c + 0.3, yi, f"{c}/20", va="center", ha="left", fontsize=11.8, fontweight="bold", color=INK)
    ax.set_yticks(ys)
    ax.set_yticklabels([nm for nm, _, _ in sites], fontsize=11.8)
    ax.set_xlim(0, 13.0)
    ax.set_xticks([0, 2, 4, 6, 8, 10])
    ax.set_xlabel("Cited 8-nt runs (count)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Clonal clustering of 8-nt runs", pad=12.0, fontsize=13.5)

    # Panel C: MCP vs DEC amino-acid identity
    ax = fig.add_subplot(gs[2])
    clean_ax(ax)
    add_panel_label(ax, "C", x=-0.20, y=1.07, fontsize=18.0)
    cp = p3["part_b_recovered_contig_audit"]["capsid_phylogeny_and_independence"]
    mcp_map = {(d["a"], d["b"]): d["aa_id"] * 100.0 for d in cp["mcp_phylogeny"]["focal_pairs"]}
    dec_map = {(d["a"], d["b"]): d["aa_id"] * 100.0 for d in cp["dec_phylogeny"]["focal_pairs"]}

    shared_keys = [k for k in mcp_map if k in dec_map]
    ax.plot([25, 95], [25, 95], ls=":", color=REF_LINE, lw=1.0, zorder=1)
    ax.axvline(75, color=REF_LINE, ls="--", lw=0.9, zorder=1)
    halo_text(ax, 76.5, 90, "75% capsid\ncluster ->", fontsize=11.8, color=INK, va="top", ha="left")

    short_names = {
        ("SRR39021949_91198", "ERR17500359_987"): ("t390 vs. t175\n(15 vs. 9 nt)", (-14, 18), "center", PAL["vermilion"]),
        ("SRR39021949_91198", "SRR35384741_214819"): ("t390 vs. t353", (8, -4), "left", PAL["indigo"]),
        ("SRR39021949_91198", "SRR29948366_18817"): ("t390 vs. sister", (4, 16), "center", PAL["teal"]),
        ("SRR39021949_91198", "ERR3281027_59508"): ("t390 vs. t328", (0, -28), "center", PAL["slate"]),
    }
    for k in shared_keys:
        xv, yv = mcp_map[k], dec_map[k]
        if k in short_names:
            lbl, ofs, ha, col = short_names[k]
            ax.scatter([xv], [yv], s=86, color=col, edgecolor=INK, lw=0.8, zorder=5)
            ax.annotate(
                lbl, (xv, yv), xytext=ofs, textcoords="offset points",
                fontsize=11.8, color=INK, ha=ha, va="center", path_effects=HALO,
            )
        else:
            ax.scatter([xv], [yv], s=44, color=PAL["gray_bar"], edgecolor="none", alpha=0.55, zorder=2)

    x_dist = mcp_map[("SRR39021949_91198", "SRR39021949_6922")]
    ax.scatter([x_dist], [24.0], marker="^", s=72, color=PAL["teal"], edgecolor=PAL["teal_dark"], clip_on=False, zorder=6)
    ax.annotate(
        "MCP only (no DEC): 28.4%", (x_dist, 24.0), xytext=(12, 6),
        textcoords="offset points", fontsize=11.8, color=PAL["teal_dark"], va="bottom", ha="left",
    )

    ax.set_xlim(24, 98)
    ax.set_ylim(24, 94)
    ax.set_xlabel("Capsid (MCP) identity (%)", fontsize=12.0, fontweight="bold")
    ax.set_ylabel("Decoration (DEC) identity (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Lineage relatedness and mosaicism", pad=12.0, fontsize=13.5)

    save_pub_fig(fig, str(FIGS / "fig2_inserts_alternatives_and_pseudoreplication"))


def make_fig3(p3: dict) -> None:
    fig = plt.figure(figsize=(18.8, 5.6), facecolor=BG_WHITE)
    gs = GridSpec(
        1, 3, width_ratios=[1.0, 1.0, 1.30], wspace=0.68,
        left=0.06, right=0.985, top=0.88, bottom=0.17,
    )

    # Panel A: Sidak-adjusted p-values vs effective number of tests M
    ax = fig.add_subplot(gs[0])
    clean_ax(ax)
    add_panel_label(ax, "A", x=-0.20, y=1.07, fontsize=18.0)
    ms = np.arange(1, 51)
    curves = [
        ("Loop 2 match (P = 0.03)", 0.03, PAL["vermilion"], "-"),
        ("Sister 9/55 vs. 0/35 (P = 0.011)", 0.01094, PAL["indigo"], "-"),
        ("Exploratory 8/9 (P = 0.009)", 0.009, PAL["slate"], "--"),
        ("GGCUA 3/3 vs. 0/15 (P = 0.0012)", 0.001225, PAL["teal"], "-"),
    ]
    ax.axhline(0.05, color=REF_LINE, ls=":", lw=1.1, zorder=1)
    halo_text(ax, 48, 0.065, r"$\alpha = 0.05$", fontsize=11.8, color=INK, ha="right", va="bottom")
    for lbl, p0, col, ls in curves:
        padj = 1.0 - (1.0 - p0) ** ms
        ax.plot(ms, padj, color=col, ls=ls, lw=2.0, label=lbl)
    ax.set_yscale("log")
    ax.set_ylim(0.0008, 1.05)
    ax.set_xlim(1, 50)
    ax.set_xlabel("Effective independent tests (M)", fontsize=12.0, fontweight="bold")
    ax.set_ylabel("Sidak-adjusted P-value", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Sensitivity to loop-search tuning", pad=12.0, fontsize=13.5)
    ax.legend(loc="lower right", frameon=False, fontsize=11.8, handlelength=1.4, labelspacing=0.22)

    # Panel B: Clopper-Pearson 95% CIs for discovery vs validation & manual curation
    ax = fig.add_subplot(gs[1])
    clean_ax(ax)
    add_panel_label(ax, "B", x=-0.56, y=1.07, fontsize=18.0)

    def cp_ci(k: int, n: int) -> tuple[float, float]:
        lo = 0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1))
        hi = 1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k))
        return 100.0 * lo, 100.0 * hi

    items = [
        (r"Discovery ($\geq 8$ nt): 9/9", 9, 9, PAL["teal"]),
        ("Excl. 3 manual: 6/6", 6, 6, PAL["teal"]),
        ("9/15 nt excl. manual: 2/2", 2, 2, PAL["indigo"]),
        ("8 nt excl. manual: 1/1", 1, 1, PAL["indigo"]),
        ("If 3 manual fail: 3/6", 3, 6, PAL["slate"]),
        ("Validation (preset): 1/6", 1, 6, PAL["vermilion"]),
        ("Sister linked: 9/55", 9, 55, PAL["indigo"]),
        ("Sister control: 0/35", 0, 35, PAL["slate_mid"]),
    ]
    ys = np.arange(len(items))[::-1]
    for y, (lbl, k, n, col) in zip(ys, items):
        est = 100.0 * k / n
        lo, hi = cp_ci(k, n)
        ax.plot([lo, hi], [y, y], color=col, lw=2.2, solid_capstyle="round", zorder=2)
        ax.scatter([est], [y], s=72, color=col, edgecolor=INK, lw=0.7, zorder=4)
    ax.axvline(50, color=RULE_LINE, lw=0.9, ls=":")
    ax.set_yticks(ys)
    ax.set_yticklabels([i[0] for i in items], fontsize=11.8)
    ax.set_xlim(-4, 105)
    ax.set_xlabel("Proportion (%) with 95% exact CI", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Discovery vs. preset validation", pad=12.0, fontsize=13.5)

    # Panel C: Follow-up #2 locus synteny aligned at MCP insert site (0 kb)
    ax = fig.add_subplot(gs[2])
    clean_ax(ax)
    add_panel_label(ax, "C", x=-0.34, y=1.07, fontsize=18.0)
    ax.set_xlim(-9.0, 5.2)
    ax.set_ylim(-0.78, 3.40)
    ax.set_yticks([2.38, 1.25, 0.12])
    ax.set_yticklabels([
        "t390 (9.4 kb)\n15-nt insert",
        "t353 (10.9 kb)\n8-nt insert",
        "Uninterrupted\nsister (4.6 kb)",
    ], fontsize=11.8)
    ax.set_xlabel("Position relative to MCP insert (kb)", fontsize=12.0, fontweight="bold")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.axvline(0.0, color=PAL["vermilion"], ls=":", lw=1.1, zorder=1)

    def draw_arrow(ax_i, x0, x1, y, strand, color, height=0.34, label=None, label_y=0.27, va="bottom", x_shift=0.0):
        dx = x1 - x0
        head = min(abs(dx) * 0.45, 0.28)
        if strand == "+":
            pts = [(x0, y - height / 2), (x1 - head, y - height / 2), (x1, y),
                   (x1 - head, y + height / 2), (x0, y + height / 2)]
        else:
            pts = [(x1, y - height / 2), (x0 + head, y - height / 2), (x0, y),
                   (x0 + head, y + height / 2), (x1, y + height / 2)]
        ax_i.add_patch(mpatches.Polygon(pts, closed=True, facecolor=color, edgecolor=INK, lw=0.7, zorder=3))
        if label:
            ax_i.text((x0 + x1) / 2 + x_shift, y + label_y, label, fontsize=11.8, ha="center", va=va, color=INK, path_effects=HALO)

    # Row 1: SRR39021949_91198
    ref1 = 5482.0
    y1 = 2.38
    ax.plot([-ref1 / 1000, (9407 - ref1) / 1000], [y1, y1], color=PAL["gray_bar"], lw=1.6, zorder=1)
    draw_arrow(ax, (4236 - ref1) / 1000, (4344 - ref1) / 1000, y1, "+", PAL["indigo"], label="tRNA", label_y=-0.28, va="top", x_shift=-0.75)
    draw_arrow(ax, (4364 - ref1) / 1000, (4810 - ref1) / 1000, y1, "+", PAL["slate"], label="DEC", label_y=0.28, x_shift=-0.65)
    draw_arrow(ax, (5031 - ref1) / 1000, (5897 - ref1) / 1000, y1, "+", PAL["teal"], label="MCP", label_y=0.28, x_shift=0.55)
    draw_arrow(ax, (9216 - ref1) / 1000, (9407 - ref1) / 1000, y1, "-", PAL["vermilion"], label="HNH*", label_y=0.28)
    ax.scatter([0.0], [y1], s=44, color=PAL["vermilion"], marker="v", zorder=5, edgecolor=BG_WHITE, lw=0.4)

    # Row 2: SRR35384741_214819
    ref2 = 8847.5
    y2 = 1.25
    ax.plot([-ref2 / 1000, (10930 - ref2) / 1000], [y2, y2], color=PAL["gray_bar"], lw=1.6, zorder=1)
    draw_arrow(ax, (1278 - ref2) / 1000, (1532 - ref2) / 1000, y2, "-", PAL["vermilion"], label="HNH", label_y=0.28)
    draw_arrow(ax, (7588 - ref2) / 1000, (7685 - ref2) / 1000, y2, "+", PAL["indigo"], label="tRNA", label_y=-0.28, va="top", x_shift=-0.75)
    draw_arrow(ax, (7719 - ref2) / 1000, (8180 - ref2) / 1000, y2, "+", PAL["slate"], label="DEC", label_y=0.28, x_shift=-0.65)
    draw_arrow(ax, (8370 - ref2) / 1000, (9262 - ref2) / 1000, y2, "+", PAL["teal"], label="MCP", label_y=0.28, x_shift=0.55)
    ax.scatter([0.0], [y2], s=44, color=PAL["vermilion"], marker="v", zorder=5, edgecolor=BG_WHITE, lw=0.4)

    # Row 3: ERR3281021_164686
    ref3 = 954.0
    y3 = 0.12
    ax.plot([-ref3 / 1000, (4560 - ref3) / 1000], [y3, y3], color=PAL["gray_bar"], lw=1.6, zorder=1)
    draw_arrow(ax, (0 - ref3) / 1000, (200 - ref3) / 1000, y3, "+", PAL["slate"], label="DEC", label_y=-0.28, va="top", x_shift=-0.45)
    draw_arrow(ax, (491 - ref3) / 1000, (1360 - ref3) / 1000, y3, "+", PAL["teal"], label="MCP (intact)", label_y=0.28)
    draw_arrow(ax, (3616 - ref3) / 1000, (3876 - ref3) / 1000, y3, "-", PAL["vermilion"], label="HNH", label_y=0.28)

    ax.text(
        -8.8, -0.58, "*Truncated; HNH 34.7-53.7% AA ID across all 3.",
        fontsize=11.8, color=INK, va="center",
    )
    set_panel_title(ax, "Conserved HNH across inserts and sister", pad=12.0, fontsize=13.5)

    save_pub_fig(fig, str(FIGS / "fig3_stats_fragility_and_followup2"))


def make_fig4(p4: dict) -> None:
    fig = plt.figure(figsize=(18.6, 5.8), facecolor=BG_WHITE)
    gs = GridSpec(
        1, 3, width_ratios=[1.12, 1.05, 1.08], wspace=0.58,
        left=0.04, right=0.985, top=0.88, bottom=0.24,
    )

    # Panel A: PyMOL cutaway of 7K00 decoding center (compositing untouched PyMOL PNG)
    ax = fig.add_subplot(gs[0])
    img_path = FIGS / "panel_fig4_ribosome_pymol.png"
    img = mpimg.imread(img_path)
    gray = img[..., :3].mean(axis=2)
    mask = gray < 0.985
    rr, cc = np.where(mask)
    pad = 24
    r0, r1 = max(0, rr.min() - pad), min(img.shape[0], rr.max() + pad)
    c0, c1 = max(0, cc.min() - pad), min(img.shape[1], cc.max() + pad)
    ax.imshow(img[r0:r1, c0:c1])
    ax.axis("off")
    add_panel_label(ax, "A", x=-0.06, y=1.07, fontsize=18.0)
    set_panel_title(ax, "70S pocket cutaway (PDB: 7K00)", pad=12.0, fontsize=13.5)
    leg = [
        mpatches.Patch(facecolor=PAL["teal"], edgecolor=INK, linewidth=0.5, label="A-site tRNA (Loop 1)"),
        mpatches.Patch(facecolor=PAL["indigo"], edgecolor=INK, linewidth=0.5, label="P-site tRNA"),
        mpatches.Patch(facecolor=PAL["vermilion"], edgecolor=INK, linewidth=0.5, label="+5 nt loop (22 clashes)"),
        mpatches.Patch(facecolor=PAL["vermilion_dark"], edgecolor=INK, linewidth=0.5, label="+8 nt loop (46 clashes)"),
    ]
    ax.legend(
        handles=leg, loc="upper center", bbox_to_anchor=(0.50, -0.02),
        ncol=2, frameon=False, fontsize=11.8, handlelength=1.1, columnspacing=0.8,
    )

    # Panel B: Steric clashes (<2.2 A) along 7K00 mRNA channel
    ax = fig.add_subplot(gs[1])
    clean_ax(ax)
    add_panel_label(ax, "B", x=-0.20, y=1.07, fontsize=18.0)
    rows = list(csv.DictReader((DATA / "p4_steric_clashes.tsv").open(), delimiter="\t"))
    offsets = ["+4nt", "+5nt", "+6nt", "+8nt", "+9nt", "+11nt", "+12nt", "+15nt"]
    x_pos = np.array([4, 5, 6, 8, 9, 11, 12, 15], dtype=float)
    series = [
        ("loop_7nt", "7-nt loop", PAL["vermilion"], "o", "-"),
        ("mini_ASL_11nt", "11-nt mini-ASL", PAL["indigo"], "s", "-"),
        ("full_ASL_17nt", "17-nt full ASL", PAL["slate"], "^", "--"),
    ]
    for motif, lbl, col, mk, ls in series:
        vals = []
        for off in offsets:
            hit = next(
                r for r in rows if r["test_type"] == "mrna_channel_placement"
                and r["motif"] == motif and r["offset_or_dist"].startswith(off)
            )
            vals.append(int(hit["n_lt_2_2"]))
        ax.plot(x_pos, vals, color=col, marker=mk, ls=ls, lw=1.9, markersize=6.2, label=lbl)

    ax.axhline(1, color=PAL["teal"], ls=":", lw=1.1)
    halo_text(ax, 10.4, 5.5, "Native SufA6 = 1; 7K00 = 0", fontsize=11.8, color=PAL["teal_dark"], ha="center", va="bottom")
    halo_text(ax, 12.6, 26, "8.6 \u00c5 outside\nribosome", fontsize=11.8, color=INK, ha="right", va="bottom")
    ax.annotate("", xy=(14.92, 2.5), xytext=(12.75, 28.0), arrowprops=dict(arrowstyle="->", color=INK, lw=1.0))

    ax.set_xticks(x_pos)
    ax.set_xticklabels(["+4", "+5", "+6", "+8", "+9", "+11", "+12", "+15"], fontsize=11.8)
    ax.set_xlim(3.5, 15.6)
    ax.set_xlabel("2nd loop position along mRNA (nt)", fontsize=12.0, fontweight="bold")
    ax.set_ylabel(r"Heavy-atom clashes $< 2.2\ \mathrm{\AA}$", fontsize=12.0, fontweight="bold")
    ax.set_ylim(-5, 156)
    set_panel_title(ax, "Severe clashes block a 2nd loop", pad=12.0, fontsize=13.5)
    ax.legend(loc="upper left", frameon=False, fontsize=11.8, handlelength=1.4)

    # Panel C: Prior-art self-citation audit (OpenAlex)
    ax = fig.add_subplot(gs[2])
    clean_ax(ax)
    add_panel_label(ax, "C", x=-0.50, y=1.07, fontsize=18.0)
    sbr = p4["literature_audit"]["seligmann_and_chloroplast_citation_audit"]["summary_by_ref"]
    refs = [
        ("ref07_seligmann2016", "Seligmann 2016\n(expanded codons)", PAL["vermilion"]),
        ("ref13_seligmann2014", "Seligmann 2014\n(pocketknife tRNA)", PAL["vermilion"]),
        ("ref12_seligmann2013", "Seligmann 2013*\n(pocketknife tRNA)", PAL["vermilion"]),
        ("ref16_zhong2021", "Zhong 2021\n(chloroplast tRNA)", PAL["indigo"]),
        ("ref08_seligmann_warthi2020", "Seligmann 2020\n(stop codons)", PAL["vermilion"]),
        ("ref15_mohanta2019", "Mohanta 2019\n(chloroplast tRNA)", PAL["indigo"]),
        ("ref14_hirose2015", "Hirose 2015\n(cites lack of proof)", PAL["teal"]),
    ]
    ys = np.arange(len(refs))[::-1]
    for y, (rk, lbl, col) in zip(ys, refs):
        d = sbr[rk]
        frac = 100.0 * d["self_citation_frac"]
        ax.barh(y, frac, height=0.60, color=col, alpha=0.90, edgecolor=INK, linewidth=0.6)
        ax.text(frac + 2.2, y, f"{d['self_citations']}/{d['fetched_citing_count']}", va="center", ha="left", fontsize=11.8, color=INK)

    ax.set_yticks(ys)
    ax.set_yticklabels([r[1] for r in refs], fontsize=11.8)
    ax.set_xlim(0, 118)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Self-citations among citing works (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Zero wet-lab support in prior art", pad=12.0, fontsize=13.5)
    ax.text(
        -0.12, -0.25, "*18 of 30 independent cites are 2024 abstracts.",
        transform=ax.transAxes, fontsize=11.8, color=INK, va="top", ha="left",
    )

    save_pub_fig(fig, str(FIGS / "fig4_ribosome_sterics_and_priorart"))


def main() -> None:
    apply_pub_style()
    p1 = load_json("p1_contigs_trna_structure.json")
    p1_fl = load_json("p1_fulllength_reconcile.json")
    p2 = load_json("p2_inserts_splicing_bypass.json")
    p3 = load_json("p3_stats_complementarity_validation.json")
    p4 = load_json("p4_ribosome_3d_and_priorart.json")

    make_fig1(p1_fl, p1)
    make_fig2(p2, p3)
    make_fig3(p3)
    make_fig4(p4)
    print("Generated all 4 Conjecture #29 figures (PNG + SVG).")


if __name__ == "__main__":
    main()
