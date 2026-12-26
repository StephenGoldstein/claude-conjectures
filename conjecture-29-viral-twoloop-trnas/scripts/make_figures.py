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
import math
import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import patheffects
from matplotlib.gridspec import GridSpec

SCRIPT_DIR = Path(__file__).resolve().parent
CONJ_DIR = SCRIPT_DIR.parent
REPO_ROOT = CONJ_DIR.parent
sys.path.insert(0, str(REPO_ROOT / "style"))
import figure_style as fs  # noqa: E402

DATA = CONJ_DIR / "data"
RES = CONJ_DIR / "results"
FIGS = CONJ_DIR / "figures"
P = fs.PALETTE


def load_json(name: str) -> dict:
    return json.loads((RES / name).read_text(encoding="utf-8"))


def halo_text(ax, x, y, text, **kwargs):
    pe = [patheffects.withStroke(linewidth=2.8, foreground=P["paper"])]
    return ax.text(x, y, text, path_effects=pe, **kwargs)


def make_fig1(p1_fl: dict, p1: dict) -> None:
    fig = plt.figure(figsize=(13.8, 5.1))
    gs = GridSpec(1, 3, width_ratios=[1.12, 1.05, 1.30], wspace=0.33,
                  left=0.095, right=0.985, top=0.81, bottom=0.24)

    # Panel a: Full-length vs trimmed dinucleotide-shuffled MFE z-score
    ax = fig.add_subplot(gs[0])
    recs = p1_fl["records"]
    order = [
        ("t390", "t390 (15-nt virus)"),
        ("t175", "t175 (9-nt, WGA)"),
        ("t328", "t328 (9-nt)"),
        ("t299", "t299 (9-nt)"),
        ("t353", "t353 (8-nt, +2 frameshift)"),
        ("ctrl_RF00005_TypeII_vararm", "Control: Type II tRNA"),
        ("ctrl_RF00005_Ala_G3U70", "Control: tRNA-Ala"),
        ("ctrl_RF00005_Arg_CCG", "Control: tRNA-Arg"),
    ]
    by_key = {(r["label"], r["window"]): r for r in recs}
    ys = np.arange(len(order))[::-1]

    ax.axvline(-1.96, color=P["slate"], ls="--", lw=1.0, zorder=1)
    halo_text(ax, -1.96, 7.62, "z = −1.96", fontsize=9.0, color=P["slate"],
              ha="center", va="bottom")

    for y, (key, disp) in zip(ys, order):
        if key.startswith("ctrl_"):
            r = by_key[(key, "control")]
            ax.scatter([r["dinuc_z"]], [y], s=68, color=P["teal"], edgecolor=P["teal_dark"],
                       lw=0.8, zorder=4)
        else:
            rf = by_key[(key, "full")]
            rp = by_key[(key, "p1_trimmed")]
            if key != "t353":
                ax.plot([rp["dinuc_z"], rf["dinuc_z"]], [y, y], color=P["vermilion_light"],
                        lw=2.0, zorder=2)
                ax.scatter([rp["dinuc_z"]], [y], s=52, facecolor=P["paper"],
                           edgecolor=P["vermilion"], lw=1.3, zorder=3)
            ax.scatter([rf["dinuc_z"]], [y], s=72, color=P["vermilion"],
                       edgecolor=P["vermilion_dark"], lw=0.8, zorder=4)

    ax.axhline(2.5, color=P["gray_light"], lw=0.9, ls=":")
    ax.set_yticks(ys)
    ax.set_yticklabels([d for _, d in order], fontsize=9.2)
    ax.set_xlim(-4.8, 0.2)
    ax.set_ylim(-0.7, 7.9)
    ax.set_xlabel("MFE z-score vs. 200 dinucleotide shuffles")
    ax.set_title("Full-length viral RNAs fold stably", fontweight="bold", loc="left", pad=16)

    leg = [
        plt.Line2D([], [], marker="o", ls="", markersize=7.2, color=P["vermilion"],
                   markeredgecolor=P["vermilion_dark"], label="Full length (4 hairpins)"),
        plt.Line2D([], [], marker="o", ls="", markersize=6.4, markerfacecolor=P["paper"],
                   markeredgecolor=P["vermilion"], markeredgewidth=1.3, label="Initial 5'-trimmed"),
        plt.Line2D([], [], marker="o", ls="", markersize=7.0, color=P["teal"],
                   markeredgecolor=P["teal_dark"], label="Canonical tRNA"),
    ]
    ax.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.45, -0.20),
              ncol=2, fontsize=9.0, handletextpad=0.35, columnspacing=0.9)
    fs.panel_label(ax, "a", x=-0.50, y=1.06)

    # Panel b: RF00005 HMM coverage map (hmm 1..71) + bitscore labels
    ax = fig.add_subplot(gs[1])
    ax.axvspan(45, 71, color=P["gray_wash"], zorder=0)
    halo_text(ax, 58, 7.58, "T-arm", fontsize=9.0, color=P["ink2"], ha="center", va="bottom")
    for y, (key, disp) in zip(ys, order):
        win = "control" if key.startswith("ctrl_") else "full"
        r = by_key[(key, win)]
        cov = r["rf00005_max_hmm_cov"]
        bits = r["rf00005_max_bits"]
        s, e = [int(v) for v in cov.split("..")]
        col = P["teal"] if key.startswith("ctrl_") else P["vermilion"]
        ax.barh(y, e - s, left=s, height=0.52, color=col, alpha=0.88, edgecolor="none", zorder=3)
        # place bitscore cleanly to left of bar
        tx = s - 1.8
        ha = "right"
        if s < 14:
            tx = e + 1.5
            ha = "left"
        ax.text(tx, y, f"{bits:.1f} bits", fontsize=9.0, color=P["ink"], va="center", ha=ha)

    ax.set_yticks(ys)
    ax.set_yticklabels(["" for _ in order])
    ax.set_xlim(0, 88)
    ax.set_ylim(-0.7, 7.9)
    ax.set_xticks([1, 20, 40, 60, 71])
    ax.set_xlabel("Rfam RF00005 tRNA model position")
    ax.set_title("tRNA homology hits 3' half only", fontweight="bold", loc="left", pad=16)
    fs.panel_label(ax, "b", x=-0.10, y=1.06)

    # Panel c: Insert + loop-1 / loop-2 sequence covariation & +4 = C tile grid
    ax = fig.add_subplot(gs[2])
    ax.axis("off")
    loci_order = [
        ("SRR39021949_91198", "t390 (15 nt)", "UAGCCCCCATCGGUC".replace("T", "U"), "GGCUA", "GACCG", "5+0/5", "5+0/5"),
        ("ERR17500359_987",   "t175 (9 nt)",  "UAGCCCGUA",       "GGCUA", "UACG",  "5+0/5", "4+0/4"),
        ("SRR29948366_660856","t299 (9 nt)",  "UAGCCCGUU",       "GGCUA", "AACG",  "5+0/5", "4+0/4"),
        ("ERR3281027_59508",  "t328 (9 nt)",  "UAACCCGUU",       "GGUUA", "AACG",  "5+0/5", "4+0/4"),
        ("SRR35384741_214819","t353 (8 nt*)", "CGGUGACG",        "CCG",   "CGUCA", "3+0/3", "5+0/5"),
    ]
    # Header row
    ax.set_xlim(0, 12.2)
    ax.set_ylim(-0.8, 6.2)
    ax.text(0.0, 5.45, "Viral locus", fontsize=9.2, fontweight="bold", color=P["ink"], va="center")
    ax.text(4.85, 5.45, "5' loop 1 match", fontsize=9.2, fontweight="bold", color=P["indigo_dark"], ha="center", va="center")
    ax.text(8.95, 5.45, "3' loop 2 match", fontsize=9.2, fontweight="bold", color=P["vermilion_dark"], ha="center", va="center")
    ax.plot([0, 12.1], [5.10, 5.10], color=P["gray_light"], lw=0.9)

    for idx, (cid, lbl, ins, l1, l2, s1, s2) in enumerate(loci_order):
        yb = 4.25 - idx * 0.96
        ax.text(0.0, yb + 0.14, lbl, fontsize=9.2, fontweight="bold", color=P["ink"], va="center")
        # 5' target (up to 5 nt) and loop 1 (3'->5')
        t1 = ins[:len(l1)]
        l1_rev = l1[::-1]
        x_start1 = 3.25
        for j, (b_ins, b_lp) in enumerate(zip(t1, l1_rev)):
            xp = x_start1 + j * 0.62
            is_p4 = (lbl != "t353 (8 nt*)" and j == 3)
            fc = P["teal_wash"] if is_p4 else P["indigo_wash"]
            ec = P["teal"] if is_p4 else P["indigo"]
            ax.add_patch(mpatches.Rectangle((xp - 0.25, yb - 0.04), 0.50, 0.36,
                                            facecolor=fc, edgecolor=ec, lw=0.9 if not is_p4 else 1.4))
            ax.text(xp, yb + 0.14, b_ins, fontsize=9.2, ha="center", va="center", fontweight="bold", color=P["ink"])
            ax.text(xp, yb - 0.25, b_lp, fontsize=9.0, ha="center", va="center", color=P["indigo_dark"])

        if len(ins) == 15:
            ax.text(6.65, yb + 0.14, "···", fontsize=11.0, ha="center", va="center", color=P["slate"])
        else:
            ax.plot([6.65, 6.65], [yb - 0.34, yb + 0.34], color=P["gray_mid"], lw=1.0, ls=":")

        # 3' target and loop 2 (3'->5')
        t2 = ins[-len(l2):]
        l2_rev = l2[::-1]
        x_start2 = 7.35
        for j, (b_ins, b_lp) in enumerate(zip(t2, l2_rev)):
            xp = x_start2 + j * 0.62
            # highlight variable last base on 9/15-nt
            is_last = (lbl != "t353 (8 nt*)" and j == len(t2) - 1)
            fc = P["gray_wash"] if is_last else P["vermilion_wash"]
            ec = P["slate"] if is_last else P["vermilion"]
            ax.add_patch(mpatches.Rectangle((xp - 0.25, yb - 0.04), 0.50, 0.36,
                                            facecolor=fc, edgecolor=ec, lw=0.9))
            ax.text(xp, yb + 0.14, b_ins, fontsize=9.2, ha="center", va="center", fontweight="bold", color=P["ink"])
            ax.text(xp, yb - 0.25, b_lp, fontsize=9.0, ha="center", va="center", color=P["vermilion_dark"])

        ax.text(10.85, yb + 0.14, f"{len(l1)}/{len(l1)} & {len(l2)}/{len(l2)}",
                fontsize=9.0, color=P["ink2"], ha="left", va="center")

    ax.text(0.0, -0.58,
            "Top: mRNA (5'→3'). Bottom: loop (3'→5'). Green: +4=C stop. ⋮ = 0 nt gap; ··· = 5 nt (CCCAU). *CGG + 5-nt UGACG.",
            fontsize=9.0, color=P["ink2"], va="center")
    ax.set_title("Co-varying Watson-Crick matches (all 5 loci)", fontweight="bold", loc="left", pad=16)
    fs.panel_label(ax, "c", x=-0.04, y=1.06)

    fig.suptitle("Viral two-looped RNAs form stable 5-arm folds with co-varying end complementarity",
                 fontsize=12.5, fontweight="bold", y=0.955, x=0.52)
    fs.save_figure(fig, str(FIGS / "fig1_trna_architecture_and_covariation"))


def make_fig2(p2: dict, p3: dict) -> None:
    fig = plt.figure(figsize=(14.4, 4.7))
    gs = GridSpec(1, 3, width_ratios=[1.08, 1.0, 1.08], wspace=0.52,
                  left=0.105, right=0.985, top=0.80, bottom=0.19)

    # Panel a: Alternative mechanisms observed vs shuffled/null rate (%)
    ax = fig.add_subplot(gs[0])
    s8 = p2["test_3c_3d_mechanisms"]["long_ge8nt"]["splicing"]
    b8 = p2["test_3c_3d_mechanisms"]["long_ge8nt"]["bypassing"]
    hop = p3["statistical_audit"]["arg_ala_and_hop_repeat"]["hop_repeat_38_of_45"]
    hop_obs = 100.0 * hop["observed_repeat"] / hop["n"]
    hop_exp = 100.0 * hop["uniform_2_inframe_triplets_after_stop"]["p_repeat"]
    labels = [
        "Relaxed BHB motif\n(n = 8 long)",
        "Strict BHB motif\n(n = 6 focal 9/15 nt)",
        "Strict BHB motif\n(n = 8 long)",
        "2-nt in-frame repeat\n(n = 45, Conjecture #29)",
        "Group I/II or\nhammerhead (n = 8)",
        "GU-AG canonical\nsplice (n = 8)",
        "Direct repeat ≥4 nt\n(n = 8 long)",
    ]
    n8 = p2["test_3c_3d_mechanisms"]["long_ge8nt"]["n"]
    obs_pct = [
        100.0 * s8["n_bhb_relaxed"] / n8,
        50.0,  # focal 3/6 = 50.0%
        100.0 * s8["n_bhb_strict"] / n8,
        hop_obs,
        0.0,
        0.0,
        0.0,
    ]
    # Exact null rates from P2 & P3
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
    h = 0.34
    ax.barh(y + h / 2, obs_pct, height=h, color=P["vermilion"], label="Observed")
    for yi, ov, npv in zip(y, obs_pct, null_pct):
        if npv is not None:
            ax.barh(yi - h / 2, npv, height=h, color=P["teal_light"], edgecolor=P["teal_dark"],
                    lw=0.7, label="Dinuc-shuffled / random null" if yi == y[0] else "")
        if ov == 0.0:
            yt = yi + h / 2 if npv is not None else yi
            ax.text(2.0, yt, "0/8 (0%)", va="center", ha="left", fontsize=9.0, color=P["ink2"])
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.0)
    ax.set_xlim(0, 112)
    ax.set_xlabel("Proportion of loci (%)")
    ax.set_title("Alternative mechanisms vs. null", fontweight="bold", loc="left", pad=16)
    ax.legend(loc="lower right", fontsize=9.0, handlelength=1.1, bbox_to_anchor=(1.02, 0.02))
    fs.panel_label(ax, "a", x=-0.38, y=1.06)

    # Panel b: Geographic clustering of the 20 cited 8-nt runs (from P2 metadata)
    ax = fig.add_subplot(gs[1])
    sites = [
        ("Lake Matano, Indonesia\n(9/9 recovered share 50 bp)", 10, P["vermilion"]),
        ("Manatee Springs, Florida\n(PRJNA666620)", 3, P["indigo"]),
        ("Saudi groundwater\n(WGS, random PCR)", 3, P["indigo"]),
        ("China groundwater\n(2 studies)", 2, P["slate"]),
        ("Lake Michigan, USA", 1, P["slate"]),
        ("Pearl River estuary, China", 1, P["slate"]),
    ]
    ys = np.arange(len(sites))[::-1]
    ax.barh(ys, [c for _, c, _ in sites], height=0.60, color=[col for _, _, col in sites])
    for yi, (_, c, _) in zip(ys, sites):
        ax.text(c + 0.25, yi, f"{c}/20", va="center", ha="left", fontsize=9.2, color=P["ink"])
    ax.set_yticks(ys)
    ax.set_yticklabels([nm for nm, _, _ in sites], fontsize=9.0)
    ax.set_xlim(0, 12.6)
    ax.set_xticks([0, 2, 4, 6, 8, 10])
    ax.set_xlabel("Cited 8-nt metagenome runs (count)")
    ax.set_title("Clonal clustering of 8-nt runs", fontweight="bold", loc="left", pad=16)
    fs.panel_label(ax, "b", x=-0.35, y=1.06)

    # Panel c: MCP vs DEC amino-acid identity (non-independence & mosaicism)
    ax = fig.add_subplot(gs[2])
    cp = p3["part_b_recovered_contig_audit"]["capsid_phylogeny_and_independence"]
    mcp_map = {(d["a"], d["b"]): d["aa_id"] * 100.0 for d in cp["mcp_phylogeny"]["focal_pairs"]}
    dec_map = {(d["a"], d["b"]): d["aa_id"] * 100.0 for d in cp["dec_phylogeny"]["focal_pairs"]}

    shared_keys = [k for k in mcp_map if k in dec_map]
    xs = [mcp_map[k] for k in shared_keys]
    ys_id = [dec_map[k] for k in shared_keys]
    ax.plot([25, 95], [25, 95], ls=":", color=P["gray_mid"], lw=1.0, zorder=1)
    ax.axvline(75, color=P["slate"], ls="--", lw=0.9, zorder=1)
    halo_text(ax, 76.6, 89, "75% capsid\ncluster →", fontsize=9.0, color=P["slate"], va="top", ha="left")

    short_names = {
        ("SRR39021949_91198", "ERR17500359_987"): ("t390 vs. t175\n(15 vs. 9 nt)", (-4, 15), "center", P["vermilion"]),
        ("SRR39021949_91198", "SRR35384741_214819"): ("t390 vs. t353", (6, -3), "left", P["indigo"]),
        ("SRR39021949_91198", "SRR29948366_18817"): ("t390 vs. sister", (2, 16), "center", P["teal"]),
        ("SRR39021949_91198", "ERR3281027_59508"): ("t390 vs. t328", (-4, -15), "right", P["charcoal"]),
    }
    for k in shared_keys:
        xv, yv = mcp_map[k], dec_map[k]
        if k in short_names:
            lbl, ofs, ha, col = short_names[k]
            ax.scatter([xv], [yv], s=82, color=col, edgecolor=P["ink"], lw=0.8, zorder=5)
            ax.annotate(lbl, (xv, yv), xytext=ofs, textcoords="offset points",
                        fontsize=9.0, color=P["ink"], ha=ha, va="center")
        else:
            ax.scatter([xv], [yv], s=42, color=P["gray_mid"], edgecolor="none", alpha=0.55, zorder=2)

    # Mark distant same-run SRR39021949_6922 on bottom x-axis margin (MCP only; no DEC homolog)
    x_dist = mcp_map[("SRR39021949_91198", "SRR39021949_6922")]
    ax.scatter([x_dist], [24.0], marker="^", s=66, color=P["teal"], edgecolor=P["teal_dark"],
               clip_on=False, zorder=6)
    ax.annotate("MCP only (no DEC): 28.4%", (x_dist, 24.0), xytext=(12, 5),
                textcoords="offset points", fontsize=9.0, color=P["teal_dark"], va="bottom",
                ha="left")

    ax.set_xlim(24, 96)
    ax.set_ylim(24, 94)
    ax.set_xlabel("Capsid (MCP) amino-acid identity (%)")
    ax.set_ylabel("Decoration (DEC) identity (%)")
    ax.set_title("Lineage relatedness & mosaicism", fontweight="bold", loc="left", pad=16)
    fs.panel_label(ax, "c", x=-0.19, y=1.06)

    fig.suptitle("Alternatives fail shuffled nulls, while 8-nt runs and two long-insert lineages cluster closely",
                 fontsize=12.5, fontweight="bold", y=0.955, x=0.52)
    fs.save_figure(fig, str(FIGS / "fig2_inserts_alternatives_and_pseudoreplication"))


def make_fig3(p3: dict) -> None:
    fig = plt.figure(figsize=(14.6, 4.8))
    gs = GridSpec(1, 3, width_ratios=[1.0, 1.05, 1.25], wspace=0.58,
                  left=0.06, right=0.985, top=0.80, bottom=0.17)

    # Panel a: Sidak-adjusted p-values vs effective number of tests M
    ax = fig.add_subplot(gs[0])
    ms = np.arange(1, 51)
    curves = [
        ("Loop 2 match (P = 0.03)", 0.03, P["vermilion"], "-"),
        ("Sister 9/55 vs. 0/35 (P = 0.011)", 0.01094, P["indigo"], "-"),
        ("Exploratory 8/9 (P = 0.009)", 0.009, P["charcoal"], "--"),
        ("GGCUA 3/3 vs. 0/15 (P = 0.0012)", 0.001225, P["teal"], "-"),
    ]
    ax.axhline(0.05, color=P["slate"], ls=":", lw=1.1, zorder=1)
    halo_text(ax, 48, 0.062, "α = 0.05", fontsize=9.0, color=P["slate"], ha="right", va="bottom")
    for lbl, p0, col, ls in curves:
        padj = 1.0 - (1.0 - p0) ** ms
        ax.plot(ms, padj, color=col, ls=ls, lw=2.0, label=lbl)
    ax.set_yscale("log")
    ax.set_ylim(0.0008, 1.05)
    ax.set_xlim(1, 50)
    ax.set_xlabel("Effective independent tests (M)")
    ax.set_ylabel("Šidák-adjusted p-value")
    ax.set_title("Sensitivity to loop-search tuning", fontweight="bold", loc="left", pad=16)
    ax.legend(loc="lower right", fontsize=9.0, handlelength=1.4)
    fs.panel_label(ax, "a", x=-0.20, y=1.06)

    # Panel b: Clopper-Pearson 95% CIs for discovery vs validation & manual curation
    ax = fig.add_subplot(gs[1])
    # Exact Clopper-Pearson via scipy if available or exact JSON values
    def cp_ci(k: int, n: int) -> tuple[float, float]:
        from scipy.stats import beta
        lo = 0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1))
        hi = 1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k))
        return 100.0 * lo, 100.0 * hi

    items = [
        ("Discovery (≥8 nt): 9/9", 9, 9, P["teal"]),
        ("Excl. 3 manual: 6/6", 6, 6, P["teal"]),
        ("9/15 nt excl. 3 manual: 2/2", 2, 2, P["indigo"]),
        ("8 nt excl. 3 manual: 1/1", 1, 1, P["indigo"]),
        ("If 3 manual fail: 3/6", 3, 6, P["charcoal"]),
        ("Validation (preset): 1/6", 1, 6, P["vermilion"]),
        ("Sister linked: 9/55", 9, 55, P["indigo"]),
        ("Sister control: 0/35", 0, 35, P["slate"]),
    ]
    ys = np.arange(len(items))[::-1]
    for y, (lbl, k, n, col) in zip(ys, items):
        est = 100.0 * k / n
        lo, hi = cp_ci(k, n)
        ax.plot([lo, hi], [y, y], color=col, lw=2.2, solid_capstyle="round", zorder=2)
        ax.scatter([est], [y], s=66, color=col, edgecolor=P["ink"], lw=0.7, zorder=4)
    ax.axvline(50, color=P["gray_light"], lw=0.9, ls=":")
    ax.set_yticks(ys)
    ax.set_yticklabels([i[0] for i in items], fontsize=9.0)
    ax.set_xlim(-3, 104)
    ax.set_xlabel("Proportion (%) with 95% exact CI")
    ax.set_title("Discovery vs. preset validation", fontweight="bold", loc="left", pad=16)
    fs.panel_label(ax, "b", x=-0.52, y=1.06)

    # Panel c: Follow-up #2 locus synteny aligned at MCP insert site (0 kb)
    ax = fig.add_subplot(gs[2])
    ax.set_xlim(-8.8, 5.2)
    ax.set_ylim(-0.68, 3.35)
    ax.set_yticks([2.35, 1.25, 0.15])
    ax.set_yticklabels([
        "t390 (9.4 kb)\n15-nt insert",
        "t353 (10.9 kb)\n8-nt insert",
        "Uninterrupted\nsister (4.6 kb)",
    ], fontsize=9.0)
    ax.set_xlabel("Position relative to MCP insert site (kb)")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.axvline(0.0, color=P["vermilion"], ls=":", lw=1.0, zorder=1)

    def draw_arrow(ax, x0, x1, y, strand, color, height=0.34, label=None, label_y=0.26, va="bottom", x_shift=0.0):
        dx = x1 - x0
        head = min(abs(dx) * 0.45, 0.28)
        if strand == "+":
            pts = [(x0, y - height / 2), (x1 - head, y - height / 2), (x1, y),
                   (x1 - head, y + height / 2), (x0, y + height / 2)]
        else:
            pts = [(x1, y - height / 2), (x0 + head, y - height / 2), (x0, y),
                   (x0 + head, y + height / 2), (x1, y + height / 2)]
        ax.add_patch(mpatches.Polygon(pts, closed=True, facecolor=color, edgecolor=P["ink"], lw=0.65, zorder=3))
        if label:
            ax.text((x0 + x1) / 2 + x_shift, y + label_y, label, fontsize=9.0, ha="center", va=va, color=P["ink"])

    # Row 1: SRR39021949_91198 (9407 bp, +, insert at 5475..5489 -> 0 kb)
    ref1 = 5482.0
    y1 = 2.35
    ax.plot([-ref1 / 1000, (9407 - ref1) / 1000], [y1, y1], color=P["gray_mid"], lw=1.6, zorder=1)
    draw_arrow(ax, (4236 - ref1) / 1000, (4344 - ref1) / 1000, y1, "+", P["indigo"], label="tRNA", label_y=-0.26, va="top", x_shift=-0.55)
    draw_arrow(ax, (4364 - ref1) / 1000, (4810 - ref1) / 1000, y1, "+", P["slate"], label="DEC", label_y=0.26, x_shift=-0.45)
    draw_arrow(ax, (5031 - ref1) / 1000, (5897 - ref1) / 1000, y1, "+", P["teal"], label="MCP", label_y=0.26, x_shift=0.35)
    draw_arrow(ax, (9216 - ref1) / 1000, (9407 - ref1) / 1000, y1, "-", P["vermilion"], label="HNH*", label_y=0.26)
    ax.scatter([0.0], [y1], s=42, color=P["vermilion"], marker="v", zorder=5, edgecolor=P["paper"], lw=0.4)

    # Row 2: SRR35384741_214819 (10930 bp, flipped x = 10930 - c, insert 2079..2086 -> 8844..8851 -> 0 kb)
    ref2 = 8847.5
    y2 = 1.25
    ax.plot([-ref2 / 1000, (10930 - ref2) / 1000], [y2, y2], color=P["gray_mid"], lw=1.6, zorder=1)
    draw_arrow(ax, (1278 - ref2) / 1000, (1532 - ref2) / 1000, y2, "-", P["vermilion"], label="HNH", label_y=0.26)
    draw_arrow(ax, (7588 - ref2) / 1000, (7685 - ref2) / 1000, y2, "+", P["indigo"], label="tRNA", label_y=-0.26, va="top", x_shift=-0.55)
    draw_arrow(ax, (7719 - ref2) / 1000, (8180 - ref2) / 1000, y2, "+", P["slate"], label="DEC", label_y=0.26, x_shift=-0.45)
    draw_arrow(ax, (8370 - ref2) / 1000, (9262 - ref2) / 1000, y2, "+", P["teal"], label="MCP", label_y=0.26, x_shift=0.35)
    ax.scatter([0.0], [y2], s=42, color=P["vermilion"], marker="v", zorder=5, edgecolor=P["paper"], lw=0.4)

    # Row 3: ERR3281021_164686 (4560 bp, flipped x = 4560 - c, intact site ~954 -> 0 kb)
    ref3 = 954.0
    y3 = 0.15
    ax.plot([-ref3 / 1000, (4560 - ref3) / 1000], [y3, y3], color=P["gray_mid"], lw=1.6, zorder=1)
    draw_arrow(ax, (0 - ref3) / 1000, (200 - ref3) / 1000, y3, "+", P["slate"], label="DEC", label_y=-0.26, va="top", x_shift=-0.35)
    draw_arrow(ax, (491 - ref3) / 1000, (1360 - ref3) / 1000, y3, "+", P["teal"], label="MCP (intact)", label_y=0.26)
    draw_arrow(ax, (3616 - ref3) / 1000, (3876 - ref3) / 1000, y3, "-", P["vermilion"], label="HNH", label_y=0.26)

    ax.text(-8.6, -0.52, "*Truncated at edge; HNH is 34.7–53.7% AA identical across all 3.",
            fontsize=9.0, color=P["ink2"], va="center")
    ax.set_title("Conserved HNH nuclease across inserts & sister", fontweight="bold", loc="left", pad=16)
    fs.panel_label(ax, "c", x=-0.28, y=1.06)

    fig.suptitle("Statistical claims erode under multiple testing and validation, while HNH sits on an intact sister too",
                 fontsize=12.5, fontweight="bold", y=0.955, x=0.52)
    fs.save_figure(fig, str(FIGS / "fig3_stats_fragility_and_followup2"))


def make_fig4(p4: dict) -> None:
    fig = plt.figure(figsize=(14.6, 5.1))
    gs = GridSpec(1, 3, width_ratios=[1.12, 1.05, 1.08], wspace=0.52,
                  left=0.055, right=0.985, top=0.80, bottom=0.22)

    # Panel a: PyMOL cutaway of 7K00 decoding center
    ax = fig.add_subplot(gs[0])
    img_path = FIGS / "panel_fig4_ribosome_pymol.png"
    img = mpimg.imread(img_path)
    # Trim excess white margin cleanly
    gray = img[..., :3].mean(axis=2)
    mask = gray < 0.985
    rr, cc = np.where(mask)
    pad = 24
    r0, r1 = max(0, rr.min() - pad), min(img.shape[0], rr.max() + pad)
    c0, c1 = max(0, cc.min() - pad), min(img.shape[1], cc.max() + pad)
    ax.imshow(img[r0:r1, c0:c1])
    ax.axis("off")
    ax.set_title("70S pocket cutaway (PDB: 7K00)", fontweight="bold", loc="left", pad=16)
    # Clean legend strip below panel (no floating box inside image)
    leg = [
        mpatches.Patch(color=P["teal"], label="A-site tRNA (Loop 1)"),
        mpatches.Patch(color=P["indigo"], label="P-site tRNA"),
        mpatches.Patch(color=P["vermilion"], label="+5 nt loop (22 clashes)"),
        mpatches.Patch(color=P["vermilion_dark"], label="+8 nt loop (46 clashes)"),
    ]
    ax.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5, -0.02),
              ncol=2, fontsize=9.0, handlelength=1.1, columnspacing=0.9)
    fs.panel_label(ax, "a", x=-0.10, y=1.06)

    # Panel b: Steric clashes (<2.2 A) along 7K00 mRNA channel
    ax = fig.add_subplot(gs[1])
    rows = list(csv.DictReader((DATA / "p4_steric_clashes.tsv").open(), delimiter="\t"))
    offsets = ["+4nt", "+5nt", "+6nt", "+8nt", "+9nt", "+11nt", "+12nt", "+15nt"]
    x_pos = np.array([4, 5, 6, 8, 9, 11, 12, 15], dtype=float)
    series = [
        ("loop_7nt", "7-nt loop", P["vermilion"], "o", "-"),
        ("mini_ASL_11nt", "11-nt mini-ASL", P["indigo"], "s", "-"),
        ("full_ASL_17nt", "17-nt full ASL", P["charcoal"], "^", "--"),
    ]
    for motif, lbl, col, mk, ls in series:
        vals = []
        for off in offsets:
            hit = next(r for r in rows if r["test_type"] == "mrna_channel_placement"
                       and r["motif"] == motif and r["offset_or_dist"].startswith(off))
            vals.append(int(hit["n_lt_2_2"]))
        ax.plot(x_pos, vals, color=col, marker=mk, ls=ls, lw=1.9, markersize=5.8, label=lbl)

    ax.axhline(1, color=P["teal"], ls=":", lw=1.1)
    halo_text(ax, 4.1, 4.5, "Native SufA6 = 1; 7K00 = 0", fontsize=9.0, color=P["teal_dark"],
              ha="left", va="bottom")
    halo_text(ax, 12.6, 20, "8.6 Å outside\nribosome", fontsize=9.0, color=P["slate"],
              ha="right", va="bottom")
    ax.annotate("", xy=(14.92, 2.5), xytext=(12.75, 22.0),
                arrowprops=dict(arrowstyle="->", color=P["slate"], lw=0.9))

    ax.set_xticks(x_pos)
    ax.set_xticklabels(["+4", "+5", "+6", "+8", "+9", "+11", "+12", "+15"], fontsize=9.2)
    ax.set_xlim(3.5, 15.6)
    ax.set_xlabel("2nd loop position along mRNA (nt)")
    ax.set_ylabel("Heavy-atom clashes < 2.2 Å (best of 48 rot.)")
    ax.set_ylim(-5, 154)
    ax.set_title("Severe clashes block a 2nd loop", fontweight="bold", loc="left", pad=16)
    ax.legend(loc="upper left", fontsize=9.0, handlelength=1.4)
    fs.panel_label(ax, "b", x=-0.20, y=1.06)

    # Panel c: Prior-art self-citation audit (OpenAlex)
    ax = fig.add_subplot(gs[2])
    sbr = p4["literature_audit"]["seligmann_and_chloroplast_citation_audit"]["summary_by_ref"]
    refs = [
        ("ref07_seligmann2016", "Seligmann 2016\n(expanded codons)", P["vermilion"]),
        ("ref13_seligmann2014", "Seligmann 2014\n(pocketknife tRNA)", P["vermilion"]),
        ("ref12_seligmann2013", "Seligmann 2013*\n(pocketknife tRNA)", P["vermilion"]),
        ("ref16_zhong2021",     "Zhong 2021\n(chloroplast tRNA)", P["indigo"]),
        ("ref08_seligmann_warthi2020", "Seligmann 2020\n(stop codons)", P["vermilion"]),
        ("ref15_mohanta2019",   "Mohanta 2019\n(chloroplast tRNA)", P["indigo"]),
        ("ref14_hirose2015",    "Hirose 2015\n(cites lack of proof)", P["teal"]),
    ]
    ys = np.arange(len(refs))[::-1]
    for y, (rk, lbl, col) in zip(ys, refs):
        d = sbr[rk]
        frac = 100.0 * d["self_citation_frac"]
        ax.barh(y, frac, height=0.60, color=col, alpha=0.90)
        ax.text(frac + 1.8, y, f"{d['self_citations']}/{d['fetched_citing_count']}",
                va="center", ha="left", fontsize=9.0, color=P["ink"])

    ax.set_yticks(ys)
    ax.set_yticklabels([r[1] for r in refs], fontsize=9.0)
    ax.set_xlim(0, 112)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Self-citations among citing works (%)")
    ax.set_title("Zero wet-lab support in prior art", fontweight="bold", loc="left", pad=16)
    ax.text(0.0, -0.26, "*18 of 30 independent cites are unrelated 2024 conference abstracts.",
            transform=ax.transAxes, fontsize=9.0, color=P["ink2"], va="top", ha="left")
    fs.panel_label(ax, "c", x=-0.46, y=1.06)

    fig.suptitle("Ribosomal decoding-center geometry excludes rigid double reading, and cited precedent is unvalidated",
                 fontsize=12.5, fontweight="bold", y=0.955, x=0.52)
    fs.save_figure(fig, str(FIGS / "fig4_ribosome_sterics_and_priorart"))


def main() -> None:
    fs.apply_style()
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
