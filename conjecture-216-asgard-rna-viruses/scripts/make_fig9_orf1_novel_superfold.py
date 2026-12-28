#!/usr/bin/env python3
"""Generate publication-grade Figure 9 for Conjecture #216:
Matched-camera side-by-side novel ORF1 3D superfold, 200-decoy PDB null,
AlphaFold-free HHalign & Ridge-DCA validation, and purifying selection (dN/dS).
"""
from __future__ import annotations

import csv
import os
import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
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


def deterministic_strip_offsets(vals: np.ndarray, half_width: float = 0.17, n_lanes: int = 9) -> np.ndarray:
    order = np.argsort(vals, kind="mergesort")
    lanes = np.linspace(-half_width, half_width, n_lanes)
    out = np.zeros(len(vals), dtype=float)
    for rank, idx in enumerate(order):
        out[idx] = lanes[rank % n_lanes]
    return out


def main() -> None:
    apply_pub_style()

    decoy_vals: dict[tuple[str, str], list[float]] = {}
    with (DATA_DIR / "p10_orf1_200decoy_null.tsv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            decoy_vals.setdefault((r["query"], r["mode"]), []).append(float(r["tm_q"]))

    hh_matched: dict[str, dict[str, str]] = {}
    with (DATA_DIR / "p10_orf1_hhalign_dca_summary.tsv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["section"] == "hhalign_matched_Mfirst":
                hh_matched[r["comparison"]] = r

    dnds_paired: dict[str, tuple[float, float, str]] = {}
    dnds_cab_slac: dict[str, tuple[float, str]] = {}
    with (DATA_DIR / "p10_orf1_dnds_summary.tsv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["analysis_type"] == "paired_same_genome":
                dnds_paired[r["cohort"]] = (float(r["omega"]), float(r["rdrp_omega"]), r["n_pairs_or_edges"])
            elif r["analysis_type"] == "domain_slac" and r["cohort"] == "CAB_SG025_Clstr006":
                dnds_cab_slac[r["region"].split()[0]] = (float(r["omega"]), r["p_value"])

    fig = plt.figure(figsize=(15.6, 11.4), facecolor=BG_WHITE)
    outer = GridSpec(
        2, 2,
        figure=fig,
        left=0.075, right=0.985, top=0.935, bottom=0.068,
        wspace=0.28, hspace=0.40,
        width_ratios=[1.08, 1.0],
        height_ratios=[1.02, 1.0],
    )

    # =========================================================================
    # PANEL A: Matched-camera SIDE-BY-SIDE L1a vs. 100%-disjoint CAB_MGYP ORF1
    # =========================================================================
    ax_a_frame = fig.add_subplot(outer[0, 0])
    ax_a_frame.axis("off")
    add_panel_label(ax_a_frame, "A", x=-0.06, y=1.06, fontsize=18.0)
    set_panel_title(ax_a_frame, "Conserved ORF1 3D fold (7-10% ID; matched camera)", pad=12.0, fontsize=13.5)

    gs_a = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0, 0], width_ratios=[1.08, 1.0], wspace=0.06)
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a2 = fig.add_subplot(gs_a[0, 1])

    img_l1 = tight_crop(mpimg.imread(str(DATA_DIR / "colabfold_models" / "l1_orf1_matched_view.png")), pad=10)
    img_cab = tight_crop(mpimg.imread(str(DATA_DIR / "colabfold_models" / "cab_mgyp_orf1_matched_view.png")), pad=10)

    ax_a1.imshow(img_l1)
    ax_a1.axis("off")

    ax_a2.imshow(img_cab)
    ax_a2.axis("off")

    ax_a_frame.text(0.26, 0.02, "Lineage 1a ORF1 (A-B-C)\npLDDT 87.6; C2HC ZnF",
                    transform=ax_a_frame.transAxes, ha="center", va="top",
                    fontsize=11.8, fontweight="bold", color=INK_BLACK)
    ax_a_frame.text(0.76, 0.02, "Marine C-A-B ORF1 (disjoint)\nmed. pLDDT 78.3; 9/9 ladders",
                    transform=ax_a_frame.transAxes, ha="center", va="top",
                    fontsize=11.8, fontweight="bold", color=INK_BLACK)

    ax_a_frame.legend(
        handles=[
            Patch(facecolor=PAL["indigo"], label=r"Conserved $\beta$-sheet"),
            Patch(facecolor=PAL["teal"], label="Core"),
            Patch(facecolor=PAL["amber_fill"], label="PIGIG/PIGLG"),
            Patch(facecolor=PAL["plum"], label="C2HC ZnF"),
            Patch(facecolor=PAL["gray_fill"], edgecolor=INK_BLACK, linewidth=0.5, label="Peripheral"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.50, 1.03),
        ncol=5,
        fontsize=11.8,
        frameon=False,
        handlelength=0.9,
        columnspacing=0.75,
        handletextpad=0.3,
    )

    # =========================================================================
    # PANEL B: Empirical 200-decoy PDB alpha/beta null (strict sequential vs -mm 6)
    # =========================================================================
    ax_b = fig.add_subplot(outer[0, 1])
    clean_ax(ax_b)
    add_panel_label(ax_b, "B", x=-0.28, y=1.06, fontsize=18.0)
    set_panel_title(ax_b, "Empirical 200-decoy PDB null rejects coincidence", pad=12.0, fontsize=13.5)

    def z_all200(dist_vals: list[float], obs: float) -> str:
        a = np.asarray(dist_vals, dtype=float)
        z = (obs - float(np.mean(a))) / float(np.std(a, ddof=1))
        n_ge = int(np.sum(a >= obs))
        return f"Z=+{z:.1f} ({n_ge}/{len(a)})"

    rows_b = [
        ("L1 central (241 aa)\nvs C-A-B (seq)", decoy_vals[("L1_M_120_360", "seq")], 0.7361, z_all200(decoy_vals[("L1_M_120_360", "seq")], 0.7361), PAL["teal"]),
        ("L1 core (544 aa)\nvs hi-conf (seq)", decoy_vals[("L1_core_1_544", "seq")], 0.5159, z_all200(decoy_vals[("L1_core_1_544", "seq")], 0.5159), PAL["teal"]),
        ("L1 core (544 aa)\nvs core (seq)", decoy_vals[("L1_core_1_544", "seq")], 0.4817, z_all200(decoy_vals[("L1_core_1_544", "seq")], 0.4817), PAL["teal_dark"]),
        ("L1 core (544 aa)\nvs core (non-seq)", decoy_vals[("L1_core_1_544", "mm6")], 0.5389, z_all200(decoy_vals[("L1_core_1_544", "mm6")], 0.5389), PAL["vermilion"]),
    ]

    ypos = np.arange(len(rows_b))[::-1]
    for y, (lbl, dist, obs, stat_txt, col) in zip(ypos, rows_b):
        arr = np.asarray(dist, dtype=float)
        offs = deterministic_strip_offsets(arr, half_width=0.17, n_lanes=9)
        ax_b.scatter(arr, y + offs, s=16, color=PAL["gray_bar"], alpha=0.60, linewidths=0, zorder=1)
        p50, p95, mx = float(np.median(arr)), float(np.percentile(arr, 95)), float(np.max(arr))
        ax_b.plot([p50, p95], [y, y], color=INK_BLACK, lw=2.0, zorder=2)
        ax_b.plot(mx, y, marker="|", markersize=13, color=INK_BLACK, mew=1.6, zorder=3)
        ax_b.scatter([obs], [y], s=125, color=col, edgecolor=INK_BLACK, linewidth=1.0, zorder=5)
        if "4/200" in stat_txt:
            ax_b.text(obs, y + 0.27, stat_txt, va="bottom", ha="center",
                      fontsize=11.8, fontweight="bold", color=col, path_effects=HALO)
        else:
            ax_b.text(obs + 0.018, y, stat_txt, va="center", ha="left",
                      fontsize=11.8, fontweight="bold", color=col, path_effects=HALO)

    ax_b.axvline(0.50, color=REF_LINE, linestyle="--", lw=1.0, zorder=0)
    ax_b.text(0.50, 3.62, "TM = 0.50", ha="center", va="bottom",
              fontsize=11.8, fontweight="normal", color=INK, path_effects=HALO)
    ax_b.set_yticks(ypos)
    ax_b.set_yticklabels([r[0] for r in rows_b], fontsize=11.8)
    ax_b.set_xlim(0.16, 0.99)
    ax_b.set_ylim(-0.55, 3.92)
    ax_b.set_xlabel("US-align TM-score (query-normalized)", fontsize=12.0, fontweight="bold")
    ax_b.scatter([], [], s=24, color=PAL["gray_bar"], label="200 PDB decoys")
    ax_b.scatter([], [], s=90, color=PAL["teal"], edgecolor=INK_BLACK, lw=0.9, label="L1 vs C-A-B (seq)")
    ax_b.scatter([], [], s=90, color=PAL["vermilion"], edgecolor=INK_BLACK, lw=0.9, label="Non-seq. null")
    ax_b.legend(loc="lower right", fontsize=11.8, frameon=False, handletextpad=0.3)

    # =========================================================================
    # PANEL C: AlphaFold-free validation (0D HHalign & Ridge-DCA contacts)
    # =========================================================================
    gs_c = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 0], width_ratios=[1.08, 1.0], wspace=0.66)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    add_panel_label(ax_c1, "C", x=-0.26, y=1.08, fontsize=18.0)
    fig.text(
        0.315, 0.456,
        "AlphaFold-free profile-profile & coevolution checks",
        fontsize=13.5, fontweight="bold", color=INK_BLACK, ha="center", va="bottom",
    )

    clean_ax(ax_c1)
    hh_keys = [
        ("L1-CAB\n(core)", "core_L1_vs_CAB_Mfirst"),
        ("L1-CAB\n(full)", "full_L1_vs_CAB_Mfirst"),
        ("CAB-L1\n(full)", "full_CAB_vs_L1_Mfirst"),
    ]
    hh_obs, hh_col_mean, hh_col_max, hh_blk_max, hh_zcol = [], [], [], [], []
    for _, key in hh_keys:
        row = hh_matched[key]
        hh_obs.append(float(row["value"].split(";")[0]))
        parts = row["baseline_or_null"].split(";")
        hh_col_mean.append(float(parts[1].split("=")[1]))
        hh_col_max.append(float(parts[2].split("=")[1]))
        hh_blk_max.append(float(parts[4].split("=")[1]))
        hh_zcol.append(float(row["z_or_enrichment"].split(";")[0].split("=")[1]))

    x_c1 = np.arange(len(hh_keys))
    ax_c1.bar(x_c1 - 0.18, hh_col_mean, width=0.33, color=PAL["gray_bar"], label="Col-shuf mean")
    ax_c1.bar(x_c1 + 0.18, hh_obs, width=0.33, color=PAL["indigo"], label="Observed (0D)")
    for i in range(len(hh_keys)):
        ax_c1.plot([i - 0.33, i - 0.03], [hh_col_max[i], hh_col_max[i]], color=INK_BLACK, lw=1.8)
        ax_c1.plot([i - 0.33, i - 0.03], [hh_blk_max[i], hh_blk_max[i]], color=PAL["vermilion"], lw=1.5, ls="--")
        ax_c1.text(i + 0.18, hh_obs[i] + 0.8, f"+{hh_zcol[i]:.1f}", ha="center", va="bottom",
                   fontsize=11.8, fontweight="bold", color=PAL["indigo_dark"])
    ax_c1.plot([], [], color=INK_BLACK, lw=1.8, label="Col max (0/300)")
    ax_c1.plot([], [], color=PAL["vermilion"], lw=1.5, ls="--", label="Blk-5 max (2/300)")
    ax_c1.set_xticks(x_c1)
    ax_c1.set_xticklabels([k[0] for k in hh_keys], fontsize=11.8)
    ax_c1.set_ylim(0, 48)
    ax_c1.set_ylabel("HHalign score (-M first)", fontsize=12.0, fontweight="bold")
    ax_c1.legend(loc="upper left", ncol=1, fontsize=11.8, frameon=False, handlelength=1.2, labelspacing=0.18)

    clean_ax(ax_c2)
    dca_items = [
        ("C-A-B core", 13.86, PAL["teal"], r"$5.7\times10^{-7}$"),
        ("L1 core", 4.80, PAL["indigo"], r"$9.9\times10^{-3}$"),
        ("C-A-B->L1 (0D)", 3.33, PAL["gray_bar"], "NS"),
        ("L1->C-A-B (0D)", 1.44, PAL["gray_bar"], "NS"),
        ("Pool->L1 (0D)", 0.00, PAL["vermilion"], "NS"),
    ]
    y_c2 = np.arange(len(dca_items))[::-1]
    ax_c2.barh(y_c2, [d[1] for d in dca_items], height=0.62, color=[d[2] for d in dca_items])
    ax_c2.axvline(1.0, color=INK_BLACK, ls="--", lw=1.0, zorder=1)
    for y, (_, val, _, ptxt) in zip(y_c2, dca_items):
        x_txt = max(val, 1.0) + 0.55 if val < 1.0 else val + 0.45
        ax_c2.text(x_txt, y, f"{val:.1f}x ({ptxt})", va="center", ha="left",
                   fontsize=11.8, fontweight="normal", color=INK, path_effects=HALO, zorder=4)
    ax_c2.set_yticks(y_c2)
    ax_c2.set_yticklabels([d[0] for d in dca_items], fontsize=11.8)
    ax_c2.set_xlim(0, 26.5)
    ax_c2.set_xlabel(r"DCA enrichment (C$\beta$<8 Å)", fontsize=12.0, fontweight="bold")

    # =========================================================================
    # PANEL D: Purifying selection (dN/dS) paired ORF1 vs RdRp & C-A-B domains
    # =========================================================================
    gs_d = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 1], width_ratios=[1.0, 1.05], wspace=0.58)
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[0, 1])

    add_panel_label(ax_d1, "D", x=-0.34, y=1.08, fontsize=18.0)
    fig.text(
        0.775, 0.456,
        "Purifying selection (dN/dS) supports scaffold",
        fontsize=13.5, fontweight="bold", color=INK_BLACK, ha="center", va="bottom",
    )

    clean_ax(ax_d1)
    cohorts = [
        ("L1a\n451", "SG025_ABC_Clstr451"),
        ("A-B-C\n099", "SG025_ABC_Clstr099"),
        ("C-A-B\n099", "SG025_CAB_Clstr099"),
        ("C-A-B\n006", "SG025_CAB_Clstr006"),
    ]
    xc = np.arange(len(cohorts))
    w_o1 = [dnds_paired[k][0] for _, k in cohorts]
    w_rd = [dnds_paired[k][1] for _, k in cohorts]
    ax_d1.bar(xc - 0.18, w_o1, width=0.34, color=PAL["vermilion"], label="ORF1")
    ax_d1.bar(xc + 0.18, w_rd, width=0.34, color=PAL["teal"], label="RdRp")
    for i in range(len(cohorts)):
        if w_rd[i] > 0 and w_o1[i] > 0:
            ax_d1.text(i - 0.18, w_o1[i] + 0.004, f"{w_o1[i]/w_rd[i]:.1f}x", ha="center", va="bottom",
                       fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"])
        else:
            ax_d1.text(i - 0.18, 0.004, "0.0", ha="center", va="bottom",
                       fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"])
    ax_d1.set_xticks(xc)
    ax_d1.set_xticklabels([c[0] for c in cohorts], fontsize=11.8)
    ax_d1.set_ylim(0, 0.155)
    ax_d1.set_ylabel("Pairwise dN/dS (NG86)", fontsize=12.0, fontweight="bold")
    ax_d1.legend(loc="upper left", fontsize=11.8, frameon=False, handlelength=1.0)

    clean_ax(ax_d2)
    dom_items = [
        ("N-tail", dnds_cab_slac["N_tail_1_56"][0], PAL["teal"]),
        ("Linker", dnds_cab_slac["Linker_556_599"][0], PAL["teal_dark"]),
        ("PIGLG", dnds_cab_slac["PIGLG_239_243"][0], PAL["indigo"]),
        ("Core", dnds_cab_slac["ALIGNED_CORE_BLOCKS"][0], PAL["slate"]),
        ("C-ext", dnds_cab_slac["C_ext_600_740"][0], PAL["slate_mid"]),
        ("Inserts", dnds_cab_slac["INS_ALL_120aa"][0], PAL["vermilion"]),
        ("Loop 4", dnds_cab_slac["INS_4_418_446"][0], PAL["vermilion_dark"]),
    ]
    yd = np.arange(len(dom_items))[::-1]
    ax_d2.barh(yd, [d[1] for d in dom_items], height=0.64, color=[d[2] for d in dom_items])
    for y, (_, v, _) in zip(yd, dom_items):
        ax_d2.text(v + 0.010, y, f"{v:.3f}", va="center", ha="left",
                   fontsize=11.8, fontweight="normal", color=INK)
    ax_d2.set_yticks(yd)
    ax_d2.set_yticklabels([d[0] for d in dom_items], fontsize=11.8)
    ax_d2.set_xlim(0, 0.42)
    ax_d2.set_xlabel("SLAC dN/dS (Clstr006)", fontsize=12.0, fontweight="bold")

    out_stem = str(FIGURES_DIR / "fig9_orf1_novel_superfold")
    png_path, svg_path = save_pub_fig(fig, out_stem, dpi=300, min_pt=11.5)
    print(f"Saved {png_path} and {svg_path}")


if __name__ == "__main__":
    main()
