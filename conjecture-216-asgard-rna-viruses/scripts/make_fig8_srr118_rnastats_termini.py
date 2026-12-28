#!/usr/bin/env python3
"""Generate publication-grade Figure 8 for Conjecture #216:
Full-run SRR11829260 (61.7M read pairs) strand parity, 12-channel RNA-strand
substitution spectrum, PCR-deduplicated ORF1:RdRp depth ratio, and 5'/3'
terminal coverage anatomy.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from _paths import DATA_DIR, FIGURES_DIR  # noqa: E402
from _pub_style import (  # noqa: E402
    BG_WHITE,
    INK,
    INK_BLACK,
    PAL,
    REF_LINE,
    add_panel_label,
    apply_pub_style,
    clean_ax,
    save_pub_fig,
    set_panel_title,
)

HALO = [pe.withStroke(linewidth=2.2, foreground=BG_WHITE)]


def load_tsv(name: str) -> list[dict[str, str]]:
    with (DATA_DIR / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> None:
    apply_pub_style()

    sm_rows = load_tsv("p9_srr118_rnastats_strand_and_mismatch.tsv")
    cov_rows = load_tsv("p9_srr118_orf1_rdrp_coverage.tsv")
    prof_rows = load_tsv("p9_srr118_terminal_profiles_summary.tsv")
    sm_by_gs = {(r["group"], r["rna_strand"]): r for r in sm_rows}

    fig = plt.figure(figsize=(15.4, 11.0), facecolor=BG_WHITE)
    outer = GridSpec(
        2, 2,
        figure=fig,
        left=0.145, right=0.985, top=0.94, bottom=0.068,
        wspace=0.36, hspace=0.40,
        width_ratios=[1.0, 1.15],
        height_ratios=[1.0, 1.12],
    )

    # =========================================================================
    # PANEL A: Full-run SRR11829260 (61.7M pairs) RF-stranded parity
    # =========================================================================
    ax_a = fig.add_subplot(outer[0, 0])
    clean_ax(ax_a)
    add_panel_label(ax_a, "A", x=-0.30, y=1.06, fontsize=18.0)
    set_panel_title(ax_a, "Full-run SRR11829260 strand parity (61.7M pairs)", pad=12.0, fontsize=13.5)

    strand_items = [
        ("Arch./euk. mRNA\n(6 contigs)", sm_by_gs[("CTRL_mRNA_ARC_EUK", "+")]),
        ("Bacterial mRNA\n(9 contigs)", sm_by_gs[("CTRL_mRNA_BAC", "+")]),
        ("Lineage 1 dsRNA\n(36 contigs)", sm_by_gs[("L1_both20", "+")]),
        ("Durnavirales\n(17 contigs)", sm_by_gs[("Durnavirales_both20", "+")]),
    ]
    ya = np.arange(len(strand_items))[::-1]
    ax_a.axvline(50.0, color=REF_LINE, linestyle="--", linewidth=1.1, zorder=1)
    ax_a.text(48.0, 3.68, "1:1 parity", fontsize=11.8, fontweight="normal", color=INK, ha="right", va="top", path_effects=HALO)

    for idx, (lbl, row) in enumerate(strand_items):
        y = ya[idx]
        r2_p, r2_m = int(row["r2_plus"]), int(row["r2_minus"])
        pct_m = float(row["r2_minus_pct"])
        pct_p = 100.0 - pct_m
        ax_a.barh(y, pct_p, height=0.58, color=PAL["teal"], edgecolor=BG_WHITE, linewidth=0.9, zorder=2)
        ax_a.barh(y, pct_m, left=pct_p, height=0.58, color=PAL["vermilion"], edgecolor=BG_WHITE, linewidth=0.9, zorder=2)

        if pct_m < 10:
            ax_a.text(pct_p * 0.5, y, f"+ {pct_p:.2f}% ({r2_p:,}+ / {r2_m:,}-)",
                      ha="center", va="center", fontsize=11.8, fontweight="bold", color=BG_WHITE)
        else:
            ax_a.text(pct_p * 0.5, y, f"+ {pct_p:.1f}%\n({r2_p:,})", ha="center", va="center",
                      fontsize=11.8, fontweight="bold", color=BG_WHITE)
            ax_a.text(pct_p + pct_m * 0.5, y, f"- {pct_m:.1f}%\n({r2_m:,})", ha="center", va="center",
                      fontsize=11.8, fontweight="bold", color=BG_WHITE)

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([s[0] for s in strand_items], fontsize=11.8)
    ax_a.set_xlim(0, 102)
    ax_a.set_ylim(-0.55, 4.15)
    ax_a.set_xlabel("Read 2 strand assignment (%)", fontsize=12.0, fontweight="bold")
    ax_a.legend(
        handles=[
            Patch(facecolor=PAL["teal"], label="Sense (+ RNA)"),
            Patch(facecolor=PAL["vermilion"], label="Antisense (- RNA)"),
        ],
        loc="upper right",
        bbox_to_anchor=(1.0, 1.03),
        ncol=2,
        fontsize=11.8,
        frameon=False,
        handlelength=1.0,
        columnspacing=0.9,
    )

    # =========================================================================
    # PANEL B: 12-channel Q >= 30 RNA-strand substitution spectrum
    # =========================================================================
    ax_b = fig.add_subplot(outer[0, 1])
    clean_ax(ax_b)
    add_panel_label(ax_b, "B", x=-0.12, y=1.06, fontsize=18.0)
    set_panel_title(ax_b, r"12-channel Q $\geq$ 30 RNA substitution spectrum", pad=12.0, fontsize=13.5)

    channels = ["A>G", "C>T", "G>A", "T>C", "A>C", "A>T", "C>A", "C>G", "G>C", "G>T", "T>A", "T>G"]
    chan_labels = ["A>G", "C>U", "G>A", "U>C", "A>C", "A>U", "C>A", "C>G", "G>C", "G>U", "U>A", "U>G"]
    xb = np.arange(len(channels))

    ax_b.axvspan(-0.5, 3.5, color=PAL["gray_wash"], alpha=0.95, zorder=0)
    ax_b.axvline(3.5, color=REF_LINE, linestyle="--", linewidth=0.95, zorder=1)
    ax_b.text(1.5, 7.25, "Transitions\n(A>G; C>U)", ha="center", va="top",
              fontsize=11.8, fontweight="bold", color=INK_BLACK)
    ax_b.text(7.5, 7.25, "Transversions", ha="center", va="top",
              fontsize=11.8, fontweight="bold", color=INK_BLACK)

    series_b = [
        ("L1 (+ RNA)", ("L1_both20", "+"), PAL["vermilion"], "o", -0.26),
        ("L1 (- RNA)", ("L1_both20", "-"), PAL["vermilion_light"], "o", -0.13),
        ("Durnavirales (+)", ("Durnavirales_both20", "+"), PAL["indigo"], "s", 0.00),
        ("Arch./euk. mRNA", ("CTRL_mRNA_ARC_EUK", "+"), PAL["teal"], "D", 0.13),
        ("Bacterial mRNA", ("CTRL_mRNA_BAC", "+"), PAL["slate"], "^", 0.26),
    ]

    for lbl, key, col, mk, dx in series_b:
        row = sm_by_gs[key]
        vals = [float(row[f"{ch}_per1k"]) for ch in channels]
        xs = xb + dx
        ax_b.vlines(xs, 0, vals, color=col, linewidth=1.4, alpha=0.72, zorder=2)
        ec = PAL["vermilion_dark"] if lbl == "L1 (- RNA)" else BG_WHITE
        ax_b.scatter(xs, vals, color=col, edgecolor=ec, marker=mk, s=46, linewidth=0.8, zorder=4, label=lbl)

    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(chan_labels, fontsize=11.8, rotation=30, ha="right")
    ax_b.set_xlim(-0.55, len(channels) - 0.45)
    ax_b.set_ylim(0, 7.5)
    ax_b.set_ylabel(r"Mismatches / 1,000 Q$\geq$30 bp", fontsize=12.0, fontweight="bold")
    ax_b.legend(
        loc="upper right",
        bbox_to_anchor=(1.0, 0.88),
        ncol=2,
        fontsize=11.8,
        frameon=False,
        handletextpad=0.25,
        columnspacing=0.8,
    )

    # =========================================================================
    # PANEL C: PCR-deduplicated ORF1 : RdRp depth ratio across complete L1 genomes
    # =========================================================================
    ax_c = fig.add_subplot(outer[1, 0])
    clean_ax(ax_c)
    add_panel_label(ax_c, "C", x=-0.30, y=1.06, fontsize=18.0)
    set_panel_title(ax_c, "Deduplicated ORF1:RdRp depth ratio", pad=12.0, fontsize=13.5)

    l1_cov = [r for r in cov_rows if r.get("group", "L1_complete4ORF") == "L1_complete4ORF"]
    durna_cov = [r for r in cov_rows if r.get("group") == "Durnavirales_2kb_5p3p_ctrl"]
    cov_sorted = sorted(l1_cov, key=lambda r: float(r["dedup_fpk_ratio"]), reverse=True)
    med_tot = float(np.median([float(r["dedup_fpk_ratio"]) for r in cov_sorted]))
    n_c = len(cov_sorted)
    yc = np.arange(n_c + 1)[::-1]

    ax_c.axvline(1.0, color=REF_LINE, linestyle="--", linewidth=1.05, zorder=1)
    ax_c.axvline(med_tot, color=PAL["vermilion_dark"], linestyle="-", linewidth=1.45, alpha=0.85, zorder=1)
    ax_c.axhline(0.5, color=REF_LINE, linestyle=":", linewidth=0.95, zorder=1)

    ax_c.text(med_tot - 0.03, n_c + 0.52, f"Med. {med_tot:.3f}", ha="right", va="top",
              fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"], path_effects=HALO)
    ax_c.text(1.04, n_c + 0.52, "1:1 parity", ha="left", va="top",
              fontsize=11.8, fontweight="normal", color=INK, path_effects=HALO)

    y_labels_c = []
    for i, r in enumerate(cov_sorted):
        y = yc[i]
        y_labels_c.append(r["contig_id"].replace("SRR11829260_", "L1 "))
        rp = float(r["dedup_fpk_ratio_plus"])
        rm = float(r["dedup_fpk_ratio_minus"])
        rt = float(r["dedup_fpk_ratio"])
        ax_c.plot([min(rp, rm, rt), max(rp, rm, rt)], [y, y], color=PAL["gray_bar"], linewidth=1.5, zorder=2)
        ax_c.scatter([rp], [y], color=PAL["teal"], edgecolor=BG_WHITE, marker="^", s=54, linewidth=0.6, zorder=4)
        ax_c.scatter([rm], [y], color=PAL["indigo"], edgecolor=BG_WHITE, marker="s", s=48, linewidth=0.6, zorder=4)
        ax_c.scatter([rt], [y], color=PAL["vermilion"], edgecolor=BG_WHITE, marker="o", s=70, linewidth=0.8, zorder=5)

    d_p = float(np.median([float(r["dedup_fpk_ratio_plus"]) for r in durna_cov]))
    d_m = float(np.median([float(r["dedup_fpk_ratio_minus"]) for r in durna_cov]))
    d_t = float(np.median([float(r["dedup_fpk_ratio"]) for r in durna_cov]))
    y_ctrl = yc[-1]
    y_labels_c.append(f"Durnavirales\n(5'/3'-half, n={len(durna_cov)})")
    ax_c.plot([min(d_p, d_m, d_t), max(d_p, d_m, d_t)], [y_ctrl, y_ctrl], color=PAL["gray_bar"], linewidth=1.8, zorder=2)
    ax_c.scatter([d_p], [y_ctrl], color=PAL["teal"], edgecolor=BG_WHITE, marker="^", s=54, zorder=4)
    ax_c.scatter([d_m], [y_ctrl], color=PAL["indigo"], edgecolor=BG_WHITE, marker="s", s=48, zorder=4)
    ax_c.scatter([d_t], [y_ctrl], color=PAL["slate"], edgecolor=BG_WHITE, marker="D", s=64, zorder=5)

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(y_labels_c, fontsize=11.8)
    ax_c.set_xlim(0.48, 2.08)
    ax_c.set_ylim(-0.65, n_c + 0.78)
    ax_c.set_xlabel("ORF1 / RdRp deduplicated depth ratio", fontsize=12.0, fontweight="bold")
    ax_c.legend(
        handles=[
            Line2D([0], [0], marker="o", color="none", markerfacecolor=PAL["vermilion"], markersize=8, label="Total (L1)"),
            Line2D([0], [0], marker="^", color="none", markerfacecolor=PAL["teal"], markersize=7.5, label="+ strand"),
            Line2D([0], [0], marker="s", color="none", markerfacecolor=PAL["indigo"], markersize=7.2, label="- strand"),
            Line2D([0], [0], marker="D", color="none", markerfacecolor=PAL["slate"], markersize=7.2, label="Durna. med."),
        ],
        loc="center right",
        bbox_to_anchor=(0.99, 0.36),
        fontsize=11.8,
        frameon=False,
        handletextpad=0.3,
    )

    # =========================================================================
    # PANEL D: 5' and 3' terminal coverage profiles & assembly audit
    # =========================================================================
    gs_d = GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1, 1], height_ratios=[1.12, 0.90], hspace=0.56)
    gs_d_top = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_d[0, 0], wspace=0.16)
    ax_d5 = fig.add_subplot(gs_d_top[0, 0])
    ax_d3 = fig.add_subplot(gs_d_top[0, 1], sharey=ax_d5)
    ax_da = fig.add_subplot(gs_d[1, 0])

    add_panel_label(ax_d5, "D", x=-0.28, y=1.15, fontsize=18.0)
    fig.text(
        0.745, 0.486,
        "Terminal coverage profiles and assembly audit",
        fontsize=13.5, fontweight="bold", color=INK_BLACK, ha="center", va="bottom",
    )

    p5 = [r for r in prof_rows if r["end"] == "5p"]
    p3 = [r for r in prof_rows if r["end"] == "3p"]

    off5 = np.array([int(r["offset_1based"]) for r in p5])
    m5p = np.array([float(r["med_norm_plus"]) for r in p5])
    q25_5p = np.array([float(r["q25_norm_plus"]) for r in p5])
    q75_5p = np.array([float(r["q75_norm_plus"]) for r in p5])
    m5m = np.array([float(r["med_norm_minus"]) for r in p5])
    q25_5m = np.array([float(r["q25_norm_minus"]) for r in p5])
    q75_5m = np.array([float(r["q75_norm_minus"]) for r in p5])

    off3 = -np.array([int(r["offset_1based"]) for r in p3]) + 1
    order3 = np.argsort(off3)
    off3 = off3[order3]
    m3p = np.array([float(r["med_norm_plus"]) for r in p3])[order3]
    q25_3p = np.array([float(r["q25_norm_plus"]) for r in p3])[order3]
    q75_3p = np.array([float(r["q75_norm_plus"]) for r in p3])[order3]
    m3m = np.array([float(r["med_norm_minus"]) for r in p3])[order3]
    q25_3m = np.array([float(r["q25_norm_minus"]) for r in p3])[order3]
    q75_3m = np.array([float(r["q75_norm_minus"]) for r in p3])[order3]

    clean_ax(ax_d5)
    ax_d5.fill_between(off5, q25_5p, q75_5p, color=PAL["vermilion"], alpha=0.14, zorder=1)
    ax_d5.fill_between(off5, q25_5m, q75_5m, color=PAL["teal"], alpha=0.14, zorder=1)
    ax_d5.plot(off5, m5p, color=PAL["vermilion"], linewidth=2.0, zorder=3)
    ax_d5.plot(off5, m5m, color=PAL["teal"], linewidth=2.0, zorder=3)
    ax_d5.scatter([15, 15], [0.84, 0.42], color=[PAL["vermilion"], PAL["teal"]],
                  edgecolor=INK_BLACK, marker="D", s=44, linewidth=0.9, zorder=5)
    ax_d5.set_xlim(1, 100)
    ax_d5.set_ylim(0, 1.65)
    ax_d5.set_xlabel("From 5' end (nt)", fontsize=11.8, fontweight="bold")
    ax_d5.set_ylabel("Norm. depth", fontsize=11.8, fontweight="bold")
    ax_d5.legend(
        handles=[
            Line2D([0], [0], color=PAL["vermilion"], lw=2.0, label="L1 +"),
            Line2D([0], [0], color=PAL["teal"], lw=2.0, label="L1 -"),
            Line2D([0], [0], marker="D", color="none", markerfacecolor=BG_WHITE, markeredgecolor=INK_BLACK, markersize=6, label="Durna."),
        ],
        loc="upper left",
        ncol=2,
        fontsize=11.8,
        frameon=False,
        handlelength=1.0,
        handletextpad=0.25,
        columnspacing=0.6,
        labelspacing=0.2,
    )

    clean_ax(ax_d3)
    ax_d3.fill_between(off3, q25_3p, q75_3p, color=PAL["vermilion"], alpha=0.14, zorder=1)
    ax_d3.fill_between(off3, q25_3m, q75_3m, color=PAL["teal"], alpha=0.14, zorder=1)
    ax_d3.plot(off3, m3p, color=PAL["vermilion"], linewidth=2.0, zorder=3)
    ax_d3.plot(off3, m3m, color=PAL["teal"], linewidth=2.0, zorder=3)
    ax_d3.scatter([-14, -14], [0.20, 0.82], color=[PAL["vermilion"], PAL["teal"]],
                  edgecolor=INK_BLACK, marker="D", s=44, linewidth=0.9, zorder=5)
    ax_d3.annotate(
        "+ tip = 0.00",
        xy=(0, 0.01),
        xytext=(-44, 1.18),
        ha="center", va="bottom",
        fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
        arrowprops=dict(arrowstyle="->", color=PAL["vermilion_dark"], lw=1.0, connectionstyle="arc3,rad=-0.12"),
        path_effects=HALO,
    )
    ax_d3.set_xlim(-99, 0)
    ax_d3.set_xticks([-99, -50, 0])
    ax_d3.set_xticklabels(["-100", "-50", "3' tip"], fontsize=11.8)
    ax_d3.set_xlabel("To 3' tip (nt)", fontsize=11.8, fontweight="bold")
    plt.setp(ax_d3.get_yticklabels(), visible=False)

    clean_ax(ax_da)
    audit_items = [
        ("5' read extensions", 5, 10, PAL["indigo"]),
        ("TruSeq adapters", 7, 53, PAL["vermilion"]),
        ("3' poly(A) tails", 0, 12, PAL["slate"]),
        ("Circular split mates", 0, 12, PAL["slate"]),
        ("5'-3' ITR panhandles", 0, 14, PAL["slate"]),
    ]
    yda = np.arange(len(audit_items))[::-1]
    for i, (lbl, k, n, col) in enumerate(audit_items):
        y = yda[i]
        pct = 100.0 * k / n
        ax_da.barh(y, pct, height=0.58, color=col, edgecolor="none", zorder=2)
        ax_da.text(
            pct + 2.0, y,
            f"{k}/{n} ({pct:.1f}%)" if k > 0 else f"0/{n} (none)",
            va="center", ha="left", fontsize=11.8,
            fontweight="bold" if k > 0 else "normal",
            color=col if k > 0 else INK,
        )

    ax_da.set_yticks(yda)
    ax_da.set_yticklabels([a[0] for a in audit_items], fontsize=11.8)
    ax_da.set_xlim(0, 96)
    ax_da.set_ylim(-0.6, len(audit_items) - 0.4)
    ax_da.set_xlabel("Contigs / genomes (%)", fontsize=12.0, fontweight="bold")

    out_stem = str(FIGURES_DIR / "fig8_srr118_rnastats_termini")
    png_path, svg_path = save_pub_fig(fig, out_stem, dpi=300, min_pt=11.5)
    print(f"Saved {png_path} and {svg_path}")


if __name__ == "__main__":
    main()
