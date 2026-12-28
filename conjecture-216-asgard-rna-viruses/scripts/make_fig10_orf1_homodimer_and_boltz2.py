#!/usr/bin/env python3
"""Generate publication-grade Figure 10 for Conjecture #216:
Cross-architecture AF2 vs. Boltz-2 monomer validation, transparent-core L1a
homodimer interface, full multimer QC scorecard (ipTM/ipSAE/pDockQ2), and
Boltz-2 replication (Batches 1 & 2, incl. 100%-disjoint CAB_MGYP & pure
C-A-B CAB_alt N=114) + MSA depth titration.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib.image as mpimg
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


def tight_crop(img: np.ndarray, pad: int = 12) -> np.ndarray:
    mask = (img[:, :, :3] < 0.985).any(axis=2)
    ys, xs = np.nonzero(mask)
    return img[
        max(0, int(ys.min()) - pad):min(img.shape[0], int(ys.max()) + pad),
        max(0, int(xs.min()) - pad):min(img.shape[1], int(xs.max()) + pad),
    ]


def fmt_half_up_2(val: float) -> str:
    return f"{val + 1e-9:.2f}" if round(val * 1000) % 10 != 5 else f"{(int(val * 100) + 1) / 100:.2f}"


def main() -> None:
    apply_pub_style()

    multimers: dict[str, dict[str, str]] = {}
    with (DATA_DIR / "p10_orf1_gpu_monomers_and_multimers.tsv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            multimers[r["job"]] = r

    boltz_rows: dict[str, dict[str, str]] = {}
    with (DATA_DIR / "p10_orf1_boltz2_replication.tsv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            boltz_rows[r["target"]] = r

    boltz_cross: dict[str, dict[str, str]] = {}
    with (DATA_DIR / "p10_orf1_boltz2_crossclade.tsv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            boltz_cross[r["pair"]] = r

    fig = plt.figure(figsize=(15.6, 11.4), facecolor=BG_WHITE)
    outer = GridSpec(
        2, 2,
        figure=fig,
        left=0.14, right=0.985, top=0.935, bottom=0.068,
        wspace=0.34, hspace=0.40,
        width_ratios=[1.02, 1.08],
        height_ratios=[1.0, 1.04],
    )

    # =========================================================================
    # PANEL A: Cross-architecture AF2 vs. Boltz-2 monomer superposition (1.01 A)
    # =========================================================================
    ax_a_frame = fig.add_subplot(outer[0, 0])
    ax_a_frame.axis("off")
    add_panel_label(ax_a_frame, "A", x=-0.10, y=1.06, fontsize=18.0)
    set_panel_title(ax_a_frame, "AF2 vs. Boltz-2 monomer core (1.01 Å RMSD)", pad=14.0, fontsize=13.5)
    ax_a_frame.legend(
        handles=[
            Patch(facecolor=PAL["teal"], label="Boltz-2 diffusion"),
            Patch(facecolor=PAL["vermilion"], alpha=0.65, label="AlphaFold 2"),
            Patch(facecolor=PAL["amber_fill"], label="PIGIG strand"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.50, 1.03),
        ncol=3,
        fontsize=11.8,
        frameon=False,
        handlelength=1.0,
        columnspacing=0.9,
    )
    ax_a = ax_a_frame.inset_axes([0.04, 0.08, 0.92, 0.84])
    img_a = tight_crop(mpimg.imread(str(DATA_DIR / "colabfold_models" / "orf1_l1a_af2_vs_boltz2.png")), pad=12)
    ax_a.imshow(img_a)
    ax_a.axis("off")
    ax_a_frame.text(
        0.50, 0.02,
        "L1a 22760 ORF1 (pLDDT >= 70 core): TM = 0.84 / 0.94 (templates OFF)",
        transform=ax_a_frame.transAxes, ha="center", va="top",
        fontsize=11.8, fontweight="normal", color=INK,
    )

    # =========================================================================
    # PANEL B: Preliminary L1a homodimer (transparent cores + opaque interface)
    # =========================================================================
    ax_b_frame = fig.add_subplot(outer[0, 1])
    ax_b_frame.axis("off")
    add_panel_label(ax_b_frame, "B", x=-0.06, y=1.06, fontsize=18.0)
    set_panel_title(ax_b_frame, "Preliminary L1a C2 dimer interface (faded cores)", pad=14.0, fontsize=13.5)
    ax_b_frame.legend(
        handles=[
            Patch(facecolor=PAL["indigo"], label="Chain A interface"),
            Patch(facecolor=PAL["vermilion"], label="Chain B interface"),
            Patch(facecolor=PAL["gray_fill"], edgecolor=INK_BLACK, linewidth=0.5, label="Faded cores"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.50, 1.03),
        ncol=3,
        fontsize=11.8,
        frameon=False,
        handlelength=1.0,
        columnspacing=0.9,
    )
    ax_b = ax_b_frame.inset_axes([0.02, 0.08, 0.96, 0.84])
    img_b = tight_crop(mpimg.imread(str(DATA_DIR / "colabfold_models" / "orf1_l1a_c2_homodimer.png")), pad=12)
    ax_b.imshow(img_b)
    ax_b.axis("off")
    ax_b_frame.text(
        0.50, 0.02,
        "Non-swapped N-term embrace: ipTM 0.70, ipSAE 0.52, pDockQ2 0.12 (< 0.23)",
        transform=ax_b_frame.transAxes, ha="center", va="top",
        fontsize=11.8, fontweight="normal", color=INK,
    )

    # =========================================================================
    # PANEL C: Full Multimer QC scorecard (ipTM + ipSAE + pDockQ2)
    # =========================================================================
    ax_c = fig.add_subplot(outer[1, 0])
    clean_ax(ax_c)
    add_panel_label(ax_c, "C", x=-0.34, y=1.06, fontsize=18.0)
    set_panel_title(ax_c, "Multimer QC: ipTM vs. pDockQ2 (< 0.23 cutoff)", pad=12.0, fontsize=13.5)

    bars_c = [
        ("L1a ORF1 dimer", "L1a_22760_ORF1_homodimer", PAL["teal"]),
        ("L1b dimer (shared)", "L1b_104685_ORF1_homodimer", PAL["teal_dark"]),
        ("CAB_alt (44-aa swap)", "CAB_alt_BDQE_ORF1_homodimer", PAL["amber"]),
        ("L1b ORF_mid+RdRp", "L1b_ORF_mid_plus_RdRp", PAL["slate_mid"]),
        ("CAB_MGYP (N=47)", "CAB_MGYP_ORF1_homodimer", PAL["vermilion"]),
        ("L1a ORF1+RdRp (ctrl)", "L1a_ORF1_plus_RdRp", PAL["vermilion"]),
        ("CAB ORF_mid (ctrl)", "CAB_ORF_mid_homodimer", PAL["vermilion"]),
        ("L1b ORF_mid (ctrl)", "L1b_ORF_mid_homodimer", PAL["vermilion"]),
    ]

    yc = np.arange(len(bars_c))[::-1]
    iptm_vals = [float(multimers[k]["iptm"]) for _, k, _ in bars_c]
    ipsae_vals = [float(multimers[k]["ipsae_15A"]) for _, k, _ in bars_c]
    pdq_vals = [float(multimers[k]["pdockq2"]) for _, k, _ in bars_c]
    cols_c = [c for _, _, c in bars_c]

    ax_c.axvline(0.23, color=PAL["vermilion_dark"], linestyle=":", linewidth=1.1, zorder=1)
    ax_c.text(0.24, len(bars_c) - 0.10, "pDQ2 0.23", fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"], va="top", path_effects=HALO)
    ax_c.axvline(0.50, color=REF_LINE, linestyle="--", linewidth=1.0, zorder=1)
    ax_c.text(0.515, len(bars_c) - 0.10, "0.50", fontsize=11.8, fontweight="normal", color=INK, va="top", path_effects=HALO)

    ax_c.barh(yc, iptm_vals, height=0.58, color=cols_c, alpha=0.86, edgecolor="none", zorder=2, label="ipTM")
    ax_c.scatter(pdq_vals, yc, marker="D", s=48, color=INK_BLACK, edgecolor=BG_WHITE, linewidth=0.8, zorder=4, clip_on=False, label="pDockQ2")

    for y, iv, sv, pv in zip(yc, iptm_vals, ipsae_vals, pdq_vals):
        ax_c.text(iv + 0.02, y, f"{iv:.2f} (SAE {sv:.2f}; DQ2 {pv:.2f})",
                  va="center", ha="left", fontsize=11.8, fontweight="normal", color=INK, path_effects=HALO, zorder=3)

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([lbl for lbl, _, _ in bars_c], fontsize=11.8)
    ax_c.set_xlim(-0.03, 1.62)
    ax_c.set_ylim(-0.6, len(bars_c) + 0.25)
    ax_c.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_c.set_xlabel("Multimer score (ipTM bars; pDockQ2 diamonds)", fontsize=12.0, fontweight="bold")

    # =========================================================================
    # PANEL D: Cross-architecture Boltz-2 monomer replication + MSA titration
    # =========================================================================
    gs_d = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 1], width_ratios=[1.22, 0.88], wspace=0.52)
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[0, 1])

    clean_ax(ax_d1)
    add_panel_label(ax_d1, "D", x=-0.46, y=1.06, fontsize=18.0)
    fig.text(
        0.745, 0.465,
        "Boltz-2 monomer replication & MSA titration",
        fontsize=13.5, fontweight="bold", color=INK_BLACK, ha="center", va="bottom",
    )

    def tm_minmax(key: str) -> tuple[float, float]:
        t1 = float(boltz_rows[key]["af2_vs_boltz2_pl70_tm1"])
        t2 = float(boltz_rows[key]["af2_vs_boltz2_pl70_tm2"])
        return min(t1, t2), max(t1, t2)

    def cross_tm_minmax(key: str) -> tuple[float, float]:
        t1 = float(boltz_cross[key]["pl70_tm1"])
        t2 = float(boltz_cross[key]["pl70_tm2"])
        return min(t1, t2), max(t1, t2)

    b_items = [
        ("L1a (AF2-B2)", *tm_minmax("l1_22760_orf1"), f"{float(boltz_rows['l1_22760_orf1']['af2_vs_boltz2_pl70_rmsd']):.2f} Å", PAL["indigo"]),
        ("L1b (AF2-B2)", *tm_minmax("l1b_104685_orf1"), f"{float(boltz_rows['l1b_104685_orf1']['af2_vs_boltz2_pl70_rmsd']):.2f} Å", PAL["indigo"]),
        ("CAB_MGYP (AF2-B2)", *tm_minmax("cab_mgyp7677450631_orf1"), f"{float(boltz_rows['cab_mgyp7677450631_orf1']['af2_vs_boltz2_pl70_rmsd']):.2f} Å", PAL["indigo"]),
        ("CAB_pure (AF2-B2)", *tm_minmax("cab_alt_pure_orf1"), f"{float(boltz_rows['cab_alt_pure_orf1']['af2_vs_boltz2_pl70_rmsd']):.2f} Å", PAL["indigo"]),
        ("B2: L1a-CAB_pure", *cross_tm_minmax("B2_L1a_vs_CAB_alt_pure"), f"{float(boltz_cross['B2_L1a_vs_CAB_alt_pure']['pl70_seqid_pct']):.1f}% ID", PAL["teal"]),
        ("B2: L1a-CAB_MGYP", *cross_tm_minmax("B2_L1a_vs_CAB_MGYP"), f"{float(boltz_cross['B2_L1a_vs_CAB_MGYP']['pl70_seqid_pct']):.1f}% ID", PAL["teal"]),
        ("B2: L1a-L1b", *cross_tm_minmax("B2_L1a_vs_L1b"), "shared", PAL["slate_mid"]),
    ]
    yb = np.arange(len(b_items))[::-1]
    ax_d1.axvline(0.50, color=REF_LINE, linestyle="--", linewidth=1.0, zorder=1)
    for y, (_, tmin, tmax, note, col) in zip(yb, b_items):
        ax_d1.barh(y, tmax, height=0.58, color=col, alpha=0.88, zorder=2)
        ax_d1.scatter([tmin], [y], color=BG_WHITE, edgecolor=INK_BLACK, s=40, linewidth=1.0, zorder=4)
        ax_d1.text(tmax + 0.07, y, f"{fmt_half_up_2(tmin)}/{fmt_half_up_2(tmax)} ({note})",
                   va="center", ha="left", fontsize=11.8, fontweight="normal", color=INK, path_effects=HALO)
    ax_d1.set_yticks(yb)
    ax_d1.set_yticklabels([x[0] for x in b_items], fontsize=11.8)
    ax_d1.set_xlim(0.0, 2.12)
    ax_d1.set_xticks([0.0, 0.5, 1.0])
    ax_d1.set_xlabel("Seq. TM (circle=min)", fontsize=12.0, fontweight="bold")

    clean_ax(ax_d2)
    # Full-length mean pLDDT throughout: N=1 AF3 Server (30.7 full-length; 27.5 core 1-544) separated visually from N=5..46 AF2
    ns_af2 = np.array([5, 10, 20, 46])
    plddts_af2 = np.array([49.2, 67.4, 82.6, 87.6])
    ptms_af2 = np.array([47.4, 71.9, 82.3, 85.0])

    ax_d2.plot([1, 5], [30.7, 49.2], ":", color=PAL["gray_bar"], linewidth=1.4, zorder=1)
    ax_d2.plot([1, 5], [15.0, 47.4], ":", color=PAL["gray_bar"], linewidth=1.4, zorder=1)
    ax_d2.scatter([1], [30.7], marker="o", s=56, facecolor=BG_WHITE, edgecolor=PAL["teal_dark"], linewidth=1.6, zorder=4)
    ax_d2.scatter([1], [15.0], marker="s", s=50, facecolor=BG_WHITE, edgecolor=PAL["indigo_dark"], linewidth=1.6, zorder=4)
    ax_d2.plot(ns_af2, plddts_af2, "-o", color=PAL["teal"], linewidth=2.0, markersize=6.5, label="pLDDT (AF2)")
    ax_d2.plot(ns_af2, ptms_af2, "--s", color=PAL["indigo"], linewidth=1.9, markersize=6.0, label="pTM x 100")
    ax_d2.axhline(70, color=REF_LINE, linestyle=":", linewidth=1.0)
    ax_d2.text(46, 72.5, "70", fontsize=11.8, fontweight="normal", color=INK, ha="right")
    ax_d2.set_xscale("log")
    ax_d2.set_xticks([1, 5, 10, 20, 46])
    ax_d2.set_xticklabels(["1\n(AF3)", "5", "10", "20", "46"], fontsize=11.8)
    ax_d2.set_ylim(10, 102)
    ax_d2.set_xlabel("L1a MSA depth (N)", fontsize=12.0, fontweight="bold")
    ax_d2.set_ylabel("Full-length score", fontsize=12.0, fontweight="bold")
    ax_d2.legend(frameon=False, loc="lower right", fontsize=11.8, handlelength=1.2)

    out_stem = str(FIGURES_DIR / "fig10_orf1_homodimer_and_boltz2")
    png_path, svg_path = save_pub_fig(fig, out_stem, dpi=300, min_pt=11.5)
    print(f"SAVED {png_path} and {svg_path}")


if __name__ == "__main__":
    main()
