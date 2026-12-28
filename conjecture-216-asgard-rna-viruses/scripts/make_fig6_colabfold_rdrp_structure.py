#!/usr/bin/env python3
"""Generate publication-grade Figure 6 for Conjecture #216:
Custom-MSA ColabFold RdRp rescue, transparent-scaffold PyMOL superposition &
catalytic triad, strict sequential 5-phylum US-align benchmark, and
intra-Supergroup025 structural similarity.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from _paths import DATA_DIR, FIGURES_DIR, RESULTS_DIR  # noqa: E402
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


def crop_white(img_path: Path, pad: int = 12) -> np.ndarray:
    im = Image.open(img_path).convert("RGB")
    arr = np.array(im)
    mask = (arr < 248).any(axis=2)
    ys, xs = np.where(mask)
    y0 = max(0, int(ys.min()) - pad)
    y1 = min(arr.shape[0], int(ys.max()) + pad)
    x0 = max(0, int(xs.min()) - pad)
    x1 = min(arr.shape[1], int(xs.max()) + pad)
    return arr[y0:y1, x0:x1]


def deterministic_strip_offsets(vals: list[float], half_width: float = 0.16, n_lanes: int = 7) -> np.ndarray:
    """Zero-random deterministic lane offsets ordered by value."""
    arr = np.asarray(vals, dtype=float)
    order = np.argsort(arr, kind="mergesort")
    lanes = np.linspace(-half_width, half_width, n_lanes)
    out = np.zeros(len(arr), dtype=float)
    for rank, idx in enumerate(order):
        out[idx] = lanes[rank % n_lanes]
    return out


def main() -> None:
    apply_pub_style()

    usalign_rows = load_tsv("p7_colabfold_rdrp_usalign.tsv")
    triad_json = json.loads((DATA_DIR / "p7_colabfold_triad_geometry.json").read_text(encoding="utf-8"))
    af3_json = json.loads((RESULTS_DIR / "p7_af3_structure_audit.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(15.6, 11.4), facecolor=BG_WHITE)
    outer = GridSpec(
        2, 2,
        figure=fig,
        left=0.14, right=0.985, top=0.94, bottom=0.068,
        wspace=0.28, hspace=0.38,
        width_ratios=[1.08, 1.0],
        height_ratios=[1.0, 1.15],
    )

    # =========================================================================
    # PANEL A: Custom-MSA ColabFold rescues Lineage 1 folding & catalytic triad
    # =========================================================================
    gs_a = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0, 0], width_ratios=[1.48, 1.0], wspace=0.52)
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a2 = fig.add_subplot(gs_a[0, 1])

    af3_qc = af3_json["af3_models_qc_monttinen_2026"]
    af3_22760_rdrp = af3_qc["l1_22760_rdrp"]["full_length_plddt"]["mean_plddt"]
    af3_17168_rdrp = af3_qc["l1_17168_rdrp"]["full_length_plddt"]["mean_plddt"]
    af3_46916_rdrp = af3_qc["l1_46916_rdrp"]["full_length_plddt"]["mean_plddt"]
    af3_22760_orf1 = 27.52

    models_a1 = [
        ("L1a RdRp\n(22760)", af3_22760_rdrp, 95.56),
        ("L1b RdRp\n(104685)", None, 94.96),
        ("L1a ORF1\n(core)", af3_22760_orf1, 87.58),
        ("Marine C-A-B\nORF1 (med.)", None, 78.28),
    ]
    y_pos = np.arange(len(models_a1))[::-1]

    clean_ax(ax_a1)
    ax_a1.axvline(50, color=REF_LINE, linestyle=":", linewidth=1.0, zorder=1)
    ax_a1.axvline(70, color=PAL["teal_dark"], linestyle="--", linewidth=1.0, zorder=1)
    ax_a1.text(48.0, 3.60, "50", fontsize=11.8, fontweight="normal", color=INK, ha="right", va="top")
    ax_a1.text(72.0, 3.60, "70", fontsize=11.8, fontweight="bold", color=PAL["teal_dark"], ha="left", va="top")
    ax_a1.axvspan(af3_17168_rdrp, af3_46916_rdrp, color=PAL["vermilion_wash"], alpha=0.90, zorder=0)

    for idx, (label, af3_v, cf_v) in enumerate(models_a1):
        y = y_pos[idx]
        if af3_v is not None:
            ax_a1.plot([af3_v, cf_v], [y, y], color=PAL["gray_bar"], linewidth=2.0, zorder=2)
            ax_a1.scatter([af3_v], [y], color=PAL["vermilion"], edgecolor=BG_WHITE, s=86, linewidth=0.9, zorder=4)
            ax_a1.text(af3_v - 3.0, y, f"{af3_v:.1f}", ha="right", va="center",
                       fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"])
        elif idx == 1:
            ax_a1.plot([af3_17168_rdrp, af3_46916_rdrp], [y, y], color=PAL["vermilion_light"],
                       linewidth=2.2, solid_capstyle="round", zorder=2)
            ax_a1.plot([af3_46916_rdrp, cf_v], [y, y], color=PAL["gray_bar"], linewidth=1.6,
                       linestyle="--", zorder=2)
            ax_a1.text(24.0, y, "27-33", ha="right", va="center",
                       fontsize=11.8, fontweight="normal", color=PAL["vermilion_dark"])
        ax_a1.scatter([cf_v], [y], color=PAL["teal"], edgecolor=BG_WHITE,
                      s=96, marker="o" if idx < 3 else "D", linewidth=0.9, zorder=5)
        ax_a1.text(cf_v + 2.8, y, f"{cf_v:.1f}", ha="left", va="center",
                   fontsize=11.8, fontweight="bold", color=PAL["teal_dark"])

    ax_a1.set_yticks(y_pos)
    ax_a1.set_yticklabels([m[0] for m in models_a1], fontsize=11.8)
    ax_a1.set_xlim(0, 118)
    ax_a1.set_ylim(-0.62, 4.18)
    ax_a1.set_xlabel("Confidence (pLDDT)", fontsize=12.0, fontweight="bold")
    ax_a1.legend(
        handles=[
            Line2D([0], [0], marker="o", color="none", markerfacecolor=PAL["vermilion"], markersize=8, label="Default AF3"),
            Line2D([0], [0], marker="o", color="none", markerfacecolor=PAL["teal"], markersize=8, label="Custom CF"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.48, 1.03),
        ncol=2,
        fontsize=11.8,
        frameon=False,
        handletextpad=0.2,
        columnspacing=0.8,
    )

    def get_triad_rmsd(k1: str, k2: str) -> float:
        p = triad_json["triad_4atom_kabsch_rmsd_A"]
        return float(p.get(f"{k1}__vs__{k2}", p.get(f"{k2}__vs__{k1}")))

    rmsd_l1a_gbh = get_triad_rmsd("l1_22760_rdrp_custom", "AF_A0A2V0RJW6_F1_v6")
    rmsd_l1b_3zed = get_triad_rmsd("l1_104685_rdrp_custom", "PDB_3ZED_A_IPNV")
    rmsd_l1a_3zed = get_triad_rmsd("l1_22760_rdrp_custom", "PDB_3ZED_A_IPNV")

    rmsd_rows = [
        ("Default AF3\n(3 L1 RdRps)", [3.13, 3.85, 4.65, 7.69], 7.69, PAL["vermilion"], "3.1-7.7"),
        ("L1a vs\nIPNV 3ZED", [rmsd_l1a_3zed], rmsd_l1a_3zed, PAL["teal"], f"{rmsd_l1a_3zed:.2f}"),
        ("L1b vs\nIPNV 3ZED", [rmsd_l1b_3zed], rmsd_l1b_3zed, PAL["teal"], f"{rmsd_l1b_3zed:.2f}"),
        ("L1a vs\nGBH21712", [rmsd_l1a_gbh], rmsd_l1a_gbh, PAL["indigo"], f"{rmsd_l1a_gbh:.2f}"),
    ]
    y_r = np.arange(len(rmsd_rows))[::-1]
    clean_ax(ax_a2)
    ax_a2.axvline(1.5, color=REF_LINE, linestyle="--", linewidth=1.0, zorder=1)
    ax_a2.text(1.75, 3.60, "1.5 Å", fontsize=11.8, fontweight="normal", color=INK, va="top", path_effects=HALO)

    for idx, (lbl, pts, bar_v, col, txt) in enumerate(rmsd_rows):
        y = y_r[idx]
        if idx == 0:
            ax_a2.barh(y, max(pts), height=0.50, color=PAL["vermilion_light"], edgecolor=col, linewidth=1.0, zorder=2)
            ax_a2.scatter(pts, [y] * len(pts), color=col, edgecolor=BG_WHITE, s=46, zorder=4)
            ax_a2.text(max(pts) + 0.35, y, txt, va="center", ha="left",
                       fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"])
        else:
            ax_a2.barh(y, bar_v, height=0.50, color=col, edgecolor="none", zorder=2)
            ax_a2.text(bar_v + 0.35, y, txt, va="center", ha="left",
                       fontsize=11.8, fontweight="bold", color=col, path_effects=HALO, zorder=4)

    ax_a2.set_yticks(y_r)
    ax_a2.set_yticklabels([r[0] for r in rmsd_rows], fontsize=11.8)
    ax_a2.set_xlim(0, 11.4)
    ax_a2.set_ylim(-0.62, 4.18)
    ax_a2.set_xlabel("Triad RMSD (Å)", fontsize=12.0, fontweight="bold")

    add_panel_label(ax_a1, "A", x=-0.34, y=1.06, fontsize=18.0)
    fig.text(
        0.345, 0.955,
        "Custom-MSA ColabFold rescues RdRp folding and triad",
        fontsize=13.5, fontweight="bold", color=INK_BLACK, ha="center", va="bottom",
    )

    # =========================================================================
    # PANEL B: Clean transparent-scaffold PyMOL overlay + zoomed triad
    # =========================================================================
    ax_b_frame = fig.add_subplot(outer[0, 1])
    ax_b_frame.axis("off")
    add_panel_label(ax_b_frame, "B", x=-0.04, y=1.06, fontsize=18.0)
    set_panel_title(ax_b_frame, "Superposed RdRp fold & catalytic triad (0.16 Å)", pad=12.0, fontsize=13.5)

    gs_b = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0, 1], width_ratios=[1.12, 1.0], wspace=0.08)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[0, 1])

    im_ov = crop_white(DATA_DIR / "colabfold_models" / "l1_rdrp_vs_gbh21712_overview.png", pad=12)
    im_tr = crop_white(DATA_DIR / "colabfold_models" / "l1_rdrp_active_site_triad.png", pad=12)

    ax_b1.imshow(im_ov)
    ax_b1.axis("off")
    ax_b1.text(0.5, -0.04, "Faded scaffolds\n(L1a vs. GBH21712.1)",
               transform=ax_b1.transAxes, ha="center", va="top",
               fontsize=11.8, fontweight="normal", color=INK)

    ax_b2.imshow(im_tr)
    ax_b2.axis("off")
    ax_b2.text(0.5, -0.04, "Zoomed triad (0.16 Å)\nD338, S376, D409/D410",
               transform=ax_b2.transAxes, ha="center", va="top",
               fontsize=11.8, fontweight="normal", color=INK)

    ax_b_frame.legend(
        handles=[
            Patch(facecolor=PAL["indigo"], label="Motif A (D-x4-E)"),
            Patch(facecolor=PAL["teal"], label="Motif B (SGx3T)"),
            Patch(facecolor=PAL["vermilion"], label="Motif C (GDD)"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.50, 1.03),
        ncol=3,
        fontsize=11.8,
        frameon=False,
        handlelength=1.0,
        columnspacing=0.9,
    )

    # =========================================================================
    # PANEL C: Strict sequential US-align structural phylum benchmark
    # =========================================================================
    ax_c = fig.add_subplot(outer[1, 0])
    clean_ax(ax_c)
    add_panel_label(ax_c, "C", x=-0.28, y=1.05, fontsize=18.0)
    set_panel_title(ax_c, "Strict sequential RdRp benchmark across phyla", pad=12.0, fontsize=13.5)

    by_qt = {(r["query"], r["target"]): r for r in usalign_rows}

    def seq_tm(q: str, t: str) -> float:
        return float(by_qt[(q, t)]["seq_tm_max"])

    pdb60_rows = load_tsv("p7_rdrp_60pair_pdb_baseline.tsv")
    nearest_inter_trim = [float(r["nn_value"]) for r in pdb60_rows if r["record_type"] == "nearest_neighbor_inter_trimmed"]
    inter_pdb_60_trim = [float(r["tm_shorter_trimmed"]) for r in pdb60_rows if r["record_type"] == "inter_phylum"]
    inter_med = float(np.median(inter_pdb_60_trim))
    inter_q25, inter_q75 = float(np.percentile(inter_pdb_60_trim, 25)), float(np.percentile(inter_pdb_60_trim, 75))

    c_groups = [
        ("Inter-phylum NN\n(RdRp core, 12)", nearest_inter_trim, None, "ctrl_nearest"),
        ("60 inter-phylum\nPDB cores", inter_pdb_60_trim, None, "ctrl_pdb60"),
        ("Pisuviricota", [seq_tm("l1_22760_rdrp", t) for t in ("Picobirnaviridae_hPBV_5I61_A", "Picornavirales_CVB3_3Dpol_4K4Z_A", "Picornavirales_Polio_3Dpol_1RA6_A", "Pisuviricota_SARSCoV2_nsp12_6M71_A")],
         [seq_tm("l1_104685_rdrp", t) for t in ("Picobirnaviridae_hPBV_5I61_A", "Picornavirales_CVB3_3Dpol_4K4Z_A", "Picornavirales_Polio_3Dpol_1RA6_A", "Pisuviricota_SARSCoV2_nsp12_6M71_A")], "phylum"),
        ("Duplornaviricota", [seq_tm("l1_22760_rdrp", t) for t in ("Reovirales_lambda3_elong_1N35_A", "Reovirales_Rotavirus_VP1_2R7R_A", "Reovirales_BmCPV_6TY8_A", "Cystoviridae_phi6_P2_1HHS_A")],
         [seq_tm("l1_104685_rdrp", t) for t in ("Reovirales_lambda3_elong_1N35_A", "Reovirales_Rotavirus_VP1_2R7R_A", "Reovirales_BmCPV_6TY8_A", "Cystoviridae_phi6_P2_1HHS_A")], "phylum"),
        ("Birnaviridae\n(permuted C-A-B)", [seq_tm("l1_22760_rdrp", t) for t in ("Birnaviridae_IPNV_VP1_3ZED_A", "Birnaviridae_IBDV_VP1_2PGG_A", "Birnaviridae_IPNV_VP1_2YIA_A")],
         [seq_tm("l1_104685_rdrp", t) for t in ("Birnaviridae_IPNV_VP1_3ZED_A", "Birnaviridae_IBDV_VP1_2PGG_A", "Birnaviridae_IPNV_VP1_2YIA_A")], "permuted"),
        ("Kitrinoviricota", [seq_tm("l1_22760_rdrp", t) for t in ("Kitrinoviricota_HCV_NS5B_1C2P_A", "Kitrinoviricota_DENV_NS5_2J7U_A")],
         [seq_tm("l1_104685_rdrp", t) for t in ("Kitrinoviricota_HCV_NS5B_1C2P_A", "Kitrinoviricota_DENV_NS5_2J7U_A")], "phylum"),
        ("Permutotetravir.\n(permuted C-A-B)", [seq_tm("l1_22760_rdrp", t) for t in ("Permutotetraviridae_TaV_4XHI_A", "Permutotetraviridae_TaV_RNA_7OM6_A")],
         [seq_tm("l1_104685_rdrp", t) for t in ("Permutotetraviridae_TaV_4XHI_A", "Permutotetraviridae_TaV_RNA_7OM6_A")], "permuted"),
        ("Lenarviricota\n(phage Q-beta)", [seq_tm("l1_22760_rdrp", "Lenarviricota_Qbeta_3MMP_F")],
         [seq_tm("l1_104685_rdrp", "Lenarviricota_Qbeta_3MMP_F")], "phylum"),
        ("Negarnaviricota", [seq_tm("l1_22760_rdrp", t) for t in ("Negarnaviricota_VSV_L_6U1X_A", "Negarnaviricota_BatIAV_PB1_4WSB_B", "Negarnaviricota_H5N1_PB1_6QPF_B")],
         [seq_tm("l1_104685_rdrp", t) for t in ("Negarnaviricota_VSV_L_6U1X_A", "Negarnaviricota_BatIAV_PB1_4WSB_B", "Negarnaviricota_H5N1_PB1_6QPF_B")], "phylum"),
    ]

    yc = np.arange(len(c_groups))[::-1]
    ax_c.axvspan(0.50, 0.605, color=PAL["vermilion_wash"], alpha=0.80, zorder=0)
    ax_c.axvspan(min(nearest_inter_trim), max(nearest_inter_trim), color=PAL["teal_wash"], alpha=0.85, zorder=0)
    ax_c.axvline(inter_med, color=REF_LINE, linestyle=":", linewidth=1.1, zorder=1)
    ax_c.axhline(6.5, color=REF_LINE, linestyle="--", linewidth=0.9, zorder=1)

    ax_c.text(0.545, 8.65, "L1 max\n(0.57-0.60)", ha="center", va="top",
              fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"], path_effects=HALO)
    ax_c.text(0.715, 6.20, f"Inter-phylum\ncore NN\n({min(nearest_inter_trim):.2f}-{max(nearest_inter_trim):.2f})", ha="center", va="top",
              fontsize=11.8, fontweight="bold", color=PAL["teal_dark"], path_effects=HALO)

    for i, (lbl, vals1, vals2, kind) in enumerate(c_groups):
        y = yc[i]
        all_v = vals1 + (vals2 or [])
        if kind == "ctrl_nearest":
            ax_c.plot([min(all_v), max(all_v)], [y, y], color=PAL["gray_bar"], linewidth=2.0, zorder=2)
            ax_c.scatter(vals1, [y] * len(vals1), color=PAL["teal"], edgecolor=BG_WHITE,
                         marker="D", s=60, linewidth=0.7, zorder=4)
        elif kind == "ctrl_pdb60":
            offs = deterministic_strip_offsets(vals1, half_width=0.16, n_lanes=7)
            ax_c.scatter(vals1, y + offs, color=PAL["indigo_light"], edgecolor="none",
                         s=22, alpha=0.78, zorder=2)
            ax_c.plot([inter_q25, inter_q75], [y, y], color=PAL["indigo_dark"], linewidth=2.2, zorder=3)
            ax_c.scatter([inter_med], [y], color=PAL["indigo_dark"], edgecolor=BG_WHITE,
                         marker="s", s=66, linewidth=0.8, zorder=5)
        else:
            ax_c.plot([min(all_v), max(all_v)], [y, y], color=PAL["gray_bar"], linewidth=2.0, zorder=2)
            ax_c.scatter(vals1, [y + 0.13] * len(vals1), color=PAL["vermilion"], edgecolor=BG_WHITE,
                         marker="o", s=56, linewidth=0.7, zorder=4)
            ax_c.scatter(vals2, [y - 0.13] * len(vals2), color=PAL["slate"], edgecolor=BG_WHITE,
                         marker="^", s=56, linewidth=0.7, zorder=4)

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([g[0] for g in c_groups], fontsize=11.8)
    ax_c.set_xlim(0.28, 0.85)
    ax_c.set_ylim(-0.6, 8.85)
    ax_c.set_xlabel("Sequential US-align TM-score (shorter-length)", fontsize=12.0, fontweight="bold")
    ax_c.legend(
        handles=[
            Line2D([0], [0], marker="o", color="none", markerfacecolor=PAL["vermilion"], markersize=7.5, label="L1a (22760)"),
            Line2D([0], [0], marker="^", color="none", markerfacecolor=PAL["slate"], markersize=7.5, label="L1b (104685)"),
            Line2D([0], [0], marker="D", color="none", markerfacecolor=PAL["teal"], markersize=7.0, label="12 PDB reps"),
            Line2D([0], [0], marker="s", color="none", markerfacecolor=PAL["indigo_dark"], markersize=7.0, label="60-pair med/IQR"),
        ],
        loc="lower right",
        fontsize=11.8,
        frameon=False,
        handletextpad=0.25,
    )

    # =========================================================================
    # PANEL D: Intra-Supergroup025 structural similarity vs best phylum match
    # =========================================================================
    ax_d = fig.add_subplot(outer[1, 1])
    clean_ax(ax_d)
    add_panel_label(ax_d, "D", x=-0.28, y=1.05, fontsize=18.0)
    set_panel_title(ax_d, "Intra-Supergroup025 vs. best phylum match", pad=12.0, fontsize=13.5)

    l1a_vs_l1b_full = seq_tm("l1_22760_rdrp", "l1_104685_rdrp")
    l1a_vs_l1b_palm = float(by_qt[("l1_22760_palm", "l1_104685_rdrp")]["seq_tm_q"])
    l1a_vs_gbh_palm_seq = float(by_qt[("l1_22760_palm", "AF_A0A2V0RJW6_GBH21712")]["seq_tm_q"])
    l1b_vs_gbh_palm_seq = float(by_qt[("l1_104685_palm", "AF_A0A2V0RJW6_GBH21712")]["seq_tm_q"])
    l1a_vs_gbh_palm_rot = float(by_qt[("l1_22760_palm", "AF_A0A2V0RJW6_GBH21712")]["sns_tm_q"])
    l1b_vs_gbh_palm_rot = float(by_qt[("l1_104685_palm", "AF_A0A2V0RJW6_GBH21712")]["sns_tm_q"])
    l1a_vs_rh22_full = seq_tm("l1_22760_rdrp", "AF_A0A2V0RH22_GBH21828")
    l1b_vs_rh22_full = seq_tm("l1_104685_rdrp", "AF_A0A2V0RH22_GBH21828")
    l1a_vs_gbh_full = seq_tm("l1_22760_rdrp", "AF_A0A2V0RJW6_GBH21712")
    l1b_vs_gbh_full = seq_tm("l1_104685_rdrp", "AF_A0A2V0RJW6_GBH21712")

    excl_lineages = {"Lineage1_ABC", "Lineage1_ABC_deperm", "SG025_CAB_AFDB", "Calibration_PDB_PDB", "Calibration_AF2_ctrl", "SG025_CAB_vs_PDB"}
    max_phylum_l1a = max(float(r["seq_tm_max"]) for r in usalign_rows if r["query"] == "l1_22760_rdrp" and r["lineage"] not in excl_lineages)
    max_phylum_l1b = max(float(r["seq_tm_max"]) for r in usalign_rows if r["query"] == "l1_104685_rdrp" and r["lineage"] not in excl_lineages)

    d_rows = [
        ("L1a vs L1b\n(palm; shared MSA)", l1a_vs_l1b_palm, None, PAL["teal_dark"], f"{l1a_vs_l1b_palm:.3f}"),
        ("L1a vs L1b\n(full; shared MSA)", l1a_vs_l1b_full, None, PAL["teal"], f"{l1a_vs_l1b_full:.3f}"),
        ("L1 vs GBH21712\n(palm, C-aligned)", l1a_vs_gbh_palm_rot, l1b_vs_gbh_palm_rot, PAL["indigo"], f"{l1b_vs_gbh_palm_rot:.2f}-{l1a_vs_gbh_palm_rot:.2f}"),
        ("L1 vs GBH21712\n(palm, sequential)", l1a_vs_gbh_palm_seq, l1b_vs_gbh_palm_seq, PAL["indigo_light"], f"{l1a_vs_gbh_palm_seq:.2f}-{l1b_vs_gbh_palm_seq:.2f}"),
        ("L1 vs A0A2V0RH22\n(C-A-B full)", l1a_vs_rh22_full, l1b_vs_rh22_full, PAL["vermilion"], f"{l1a_vs_rh22_full:.2f}-{l1b_vs_rh22_full:.2f}"),
        ("L1 vs GBH21712\n(C-A-B full)", l1a_vs_gbh_full, l1b_vs_gbh_full, PAL["vermilion_light"], f"{l1a_vs_gbh_full:.2f}-{l1b_vs_gbh_full:.2f}"),
        ("Best known phylum\n(21 PDB RdRps)", max_phylum_l1a, max_phylum_l1b, PAL["slate_mid"], f"{max_phylum_l1a:.2f}-{max_phylum_l1b:.2f}"),
    ]

    yd = np.arange(len(d_rows))[::-1]
    ax_d.axvline(max_phylum_l1b, color=REF_LINE, linestyle="--", linewidth=1.1, zorder=1)
    ax_d.text(max_phylum_l1b - 0.014, 6.72, f"Phylum max ({max_phylum_l1b:.2f})",
              ha="right", va="top", fontsize=11.8, fontweight="normal", color=INK, path_effects=HALO)

    for i, (lbl, v1, v2, col, txt) in enumerate(d_rows):
        y = yd[i]
        top_v = max(v1, v2) if v2 is not None else v1
        ax_d.barh(y, top_v, height=0.56, color=col, edgecolor="none", alpha=0.90, zorder=2)
        if v2 is not None:
            ax_d.scatter([v1], [y + 0.10], color=BG_WHITE, edgecolor=INK_BLACK, s=44, zorder=4)
            ax_d.scatter([v2], [y - 0.10], color=INK_BLACK, edgecolor=BG_WHITE, marker="^", s=48, zorder=4)
        ax_d.text(top_v + 0.016, y, txt, va="center", ha="left", fontsize=11.8, fontweight="bold", color=INK_BLACK)

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([r[0] for r in d_rows], fontsize=11.8)
    ax_d.set_xlim(0.35, 1.05)
    ax_d.set_ylim(-0.6, 6.95)
    ax_d.set_xlabel("US-align TM-score", fontsize=12.0, fontweight="bold")
    ax_d.legend(
        handles=[
            Line2D([0], [0], marker="o", color="none", markerfacecolor=BG_WHITE, markeredgecolor=INK_BLACK, markersize=7.2, label="L1a"),
            Line2D([0], [0], marker="^", color="none", markerfacecolor=INK_BLACK, markeredgecolor=BG_WHITE, markersize=7.5, label="L1b"),
        ],
        loc="lower right",
        fontsize=11.8,
        frameon=False,
        handletextpad=0.25,
    )

    out_stem = str(FIGURES_DIR / "fig6_colabfold_rdrp_structure")
    png_path, svg_path = save_pub_fig(fig, out_stem, dpi=300, min_pt=11.5)
    print(f"Saved {png_path} and {svg_path}")


if __name__ == "__main__":
    main()
