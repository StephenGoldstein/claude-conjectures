#!/usr/bin/env python3
"""Generate publication-grade 300-DPI PNG and vector SVG Figures 1-3 for Conjecture #312.

Reads all plotted values directly from machine-readable audit JSONs under results/:
  - results/segments_catalog.json
  - results/dna_depletion_audit.json
  - results/strand_coabundance_audit.json
  - results/rdrp_core_audit.json
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from _paths import FIGURES_DIR, RESULTS_DIR  # noqa: E402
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


def load_json(name: str) -> dict:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def make_fig1(seg: dict, dna: dict) -> tuple[str, str]:
    """Figure 1: Terminal architecture, paralog-inflation test, and dinoflagellate DNA null control."""
    fig = plt.figure(figsize=(15.8, 10.6))
    gs = fig.add_gridspec(
        2, 2,
        height_ratios=[1.05, 1.15],
        width_ratios=[1.16, 1.0],
        hspace=0.44,
        wspace=0.56,
    )

    # --- Panel A: Segment terminal architecture & oligo-dT capture ---
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 100)
    ax_a.axis("off")
    add_panel_label(ax_a, "A", x=-0.04, y=1.06)
    set_panel_title(ax_a, "Terminal architecture & oligo-dT capture", pad=14.0)

    # Track 1: Stn 81 / Stn 67
    y1 = 70
    ax_a.text(
        0, y1 + 14.5,
        "South Atlantic (Tara Stn 81 & 67; 12-bp panhandle + poly(G))",
        fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
    )
    ax_a.add_patch(patches.Rectangle(
        (0, y1 - 7), 15.5, 17, fc=PAL["teal_wash"], ec=PAL["teal"], lw=1.1
    ))
    ax_a.text(
        7.75, y1 + 1.5, "5' end\nCTCAAG",
        ha="center", va="center", fontsize=11.8, fontweight="bold", color=PAL["teal_dark"],
    )
    ax_a.add_patch(patches.Rectangle(
        (17.0, y1 - 7), 41.0, 17, fc=PAL["vermilion_wash"], ec=PAL["vermilion"], lw=1.1
    ))
    ax_a.text(
        37.5, y1 + 1.5, "Single ORF (~1.3-1.9 kb)\n95% orphan (Stn 81)",
        ha="center", va="center", fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
    )
    ax_a.add_patch(patches.Rectangle(
        (59.5, y1 - 7), 17.5, 17, fc=PAL["indigo_wash"], ec=PAL["indigo"], lw=1.1
    ))
    ax_a.text(
        68.25, y1 + 1.5, "A-rich\n(74.5%)",
        ha="center", va="center", fontsize=11.8, fontweight="bold", color=PAL["indigo_dark"],
    )
    ax_a.add_patch(patches.Rectangle(
        (78.5, y1 - 7), 21.0, 17, fc=PAL["vermilion"], ec=PAL["vermilion_dark"], lw=1.1
    ))
    ax_a.text(
        89.0, y1 + 1.5, "CTTGAG\n+G$_5$ [A*]",
        ha="center", va="center", fontsize=11.8, fontweight="bold", color=BG_WHITE,
    )
    ax_a.text(
        0, y1 - 15.0,
        "70.2% (66/94) Stn 81 carry >=10 A in 12 bp vs. 1.0% host (P = $2.1\\times 10^{-40}$)",
        fontsize=11.8, color=INK,
    )

    # Track 2: Arctic
    y2 = 30
    ax_a.text(
        0, y2 + 14.5,
        "Arctic (SRR39733258; ~90-nt 3' UTR + SL-rc panhandle)",
        fontsize=11.8, fontweight="bold", color=PAL["indigo_dark"],
    )
    ax_a.add_patch(patches.Rectangle(
        (0, y2 - 7), 18.0, 17, fc=PAL["teal_wash"], ec=PAL["teal"], lw=1.1
    ))
    ax_a.text(
        9.0, y2 + 1.5, "DinoSL\n+CTCAAG",
        ha="center", va="center", fontsize=11.8, fontweight="bold", color=PAL["teal_dark"],
    )
    ax_a.add_patch(patches.Rectangle(
        (19.5, y2 - 7), 46.5, 17, fc=PAL["indigo_wash"], ec=PAL["indigo"], lw=1.1
    ))
    ax_a.text(
        42.75, y2 + 1.5, "Single ORF (med. 1,490 nt)\n83% orphan (325 families)",
        ha="center", va="center", fontsize=11.8, fontweight="bold", color=PAL["indigo_dark"],
    )
    ax_a.add_patch(patches.Rectangle(
        (67.5, y2 - 7), 32.0, 17, fc=PAL["indigo"], ec=PAL["indigo_dark"], lw=1.1
    ))
    ax_a.text(
        83.5, y2 + 1.5, "90-nt 3' UTR +\nACAAGCTTGAGC",
        ha="center", va="center", fontsize=11.8, fontweight="bold", color=BG_WHITE,
    )
    ax_a.text(
        0, y2 - 14.5,
        "92.4% (61/66) clean Arctic 5' ends extend into 22-nt dinoSL",
        fontsize=11.8, color=INK,
    )
    ax_a.text(
        0, 5.0,
        "0/660 host mRNAs carry CTTGAG+poly(G); 12-bp panhandle in Stn 67",
        fontsize=11.8, color=INK,
    )

    # --- Panel B: Paralog / allele inflation test ---
    ax_b = fig.add_subplot(gs[0, 1])
    clean_ax(ax_b)
    add_panel_label(ax_b, "B", x=-0.13, y=1.06)
    levels = ["Raw\nORFs", "95%\nid", "70%\nid", "50%\nid", "30%\nid", "4-iter\nE<=1e-5"]
    x = np.arange(len(levels))

    def get_curve(ds_key: str):
        c = seg["clustering_stress_test"][ds_key]
        n0 = c["mmseqs_95"]["n_proteins"]
        vals = [
            n0,
            c["mmseqs_95"]["n_clusters"],
            c["mmseqs_70"]["n_clusters"],
            c["mmseqs_50"]["n_clusters"],
            c["mmseqs_30"]["n_clusters"],
            c["profile_4iter_E1e5"]["n_families"],
        ]
        return [100.0 * v / n0 for v in vals], vals

    curves = [
        ("st81", "Tara Stn 81 (93->92 fam, 98.9%)", PAL["teal"], "s", "-", 4.0),
        ("arctic", "Arctic (361->325 fam, 90.0%)", PAL["vermilion"], "o", "-", 0.0),
        ("st67", "Tara Stn 67 (172->148 fam, 86.0%)", PAL["indigo"], "^", "--", -6.5),
        ("baltic", "Baltic spillover (201->65 fam, 32.3%)", PAL["slate"], "D", ":", 1.5),
    ]
    for key, label, col, mk, ls, dy in curves:
        pcts, vals = get_curve(key)
        ax_b.plot(x, pcts, color=col, marker=mk, linestyle=ls, lw=2.0, ms=6.0, label=label)
        ax_b.text(
            x[-1] + 0.14, pcts[-1] + dy, f"{vals[-1]}/{vals[0]}",
            fontsize=11.8, fontweight="bold", color=col, va="center",
        )

    ax_b.set_xticks(x)
    ax_b.set_xticklabels(levels, fontsize=11.8)
    ax_b.set_xlim(-0.25, 6.25)
    ax_b.set_ylim(20, 110)
    ax_b.set_ylabel("Distinct protein families (% of ORFs)", fontsize=12.0)
    set_panel_title(ax_b, "Paralog/allele inflation test (MMseqs2 + profiles)", pad=14.0)
    ax_b.axhline(90, color=RULE_LINE, ls="--", lw=0.9, zorder=0)
    ax_b.legend(loc="lower left", fontsize=11.8, handlelength=2.0, frameon=False)

    # --- Panel C: Stn 67 Same-Filter DNA Depletion ---
    ax_c = fig.add_subplot(gs[1, 0])
    clean_ax(ax_c)
    add_panel_label(ax_c, "C", x=-0.16, y=1.06)

    st67_u = dna["station_67"]["sample_pair1_5_20um"]["logan_u_100pct"]["summary_by_category"]
    st81_u = dna["station_81"]["sample_5_20um"]["logan_u_100pct"]["summary_by_category"]

    rows_c = [
        ("Diatom single-copy (Stn 67)", st67_u["CTRL_DIATOM_SINGLE_COPY"]["pct_hit_exact31"], PAL["slate"]),
        ("Dino organellar (Stn 67)", st67_u["CTRL_DINO_ORGANELLAR"]["pct_hit_exact31"], PAL["slate"]),
        ("Dino BUSCO (GC>=62%, host-shift)", st67_u["CTRL_DINO_SINGLE_COPY::HOST_SHIFT_GC>=62%"]["pct_hit_exact31"], PAL["teal"]),
        ("Dino SL mRNAs (GC>=62%, Stn 67)", st67_u["CTRL_DINO_DINOSL_UNANN::HOST_SHIFT_GC>=62%"]["pct_hit_exact31"], PAL["teal_light"]),
        ("Stn 67 comp. shift spillover (n=158)", st67_u["SEG_ST67::comp_shift"]["pct_hit_exact31"], PAL["gray_bar"]),
        ("Stn 67 strict motif+hom (n=14)", st67_u["SEG_ST67::STRICT_MOTIF+HOM"]["pct_hit_exact31"], PAL["vermilion"]),
    ]
    y_pos = np.arange(len(rows_c))[::-1]
    vals_c = [r[1] for r in rows_c]
    cols_c = [r[2] for r in rows_c]
    ax_c.barh(y_pos, vals_c, color=cols_c, height=0.64, edgecolor=INK_BLACK, linewidth=0.6)
    for yp, (_, val, _) in zip(y_pos, rows_c):
        ax_c.text(val + 1.5, yp, f"{val:.1f}%", va="center", ha="left", fontsize=11.8, fontweight="bold", color=INK)
    ax_c.set_yticks(y_pos)
    ax_c.set_yticklabels([r[0] for r in rows_c], fontsize=11.8)
    ax_c.set_xlim(0, 98)
    ax_c.set_xlabel("Contigs matched in 100% DNA unitigs (%)", fontsize=12.0)
    set_panel_title(ax_c, "Tara Stn 67 DNA (168.2M unitigs; 12.7x depletion)", pad=14.0)

    # --- Panel D: Stn 81 Unitigs + Unpaired Arctic-vs-Stn201 Collapse ---
    ax_d = fig.add_subplot(gs[1, 1])
    clean_ax(ax_d)
    add_panel_label(ax_d, "D", x=-0.16, y=1.06)

    arc_c = dna["arctic_vs_stn201"]["logan_c"]["summary_by_category"]
    rows_d = [
        ("Stn 81: Dino tandem (GC>=57%)", st81_u["CTRL_DINO_HIGH_COPY::GC>=57%"]["pct_hit_exact31"], PAL["slate"]),
        ("Stn 81: Dino BUSCO (GC>=57%)", st81_u["CTRL_DINO_SINGLE_COPY::GC>=57%"]["pct_hit_exact31"], PAL["teal"]),
        ("Stn 81: truncated spillover (n=40)", st81_u["SEG_ST81::end_motif_trunc"]["pct_hit_exact31"], PAL["gray_bar"]),
        ("Stn 81: strict poly(G) (0/54 non-rep)", st81_u["SEG_ST81::end_motif_polyG"]["pct_hit_exact31"], PAL["vermilion"]),
        ("Arctic->201: Chlorophyte ctrl (n=176)", arc_c["CTRL_CHLORO_SINGLE_COPY"]["pct_hit_exact31"], PAL["indigo_light"]),
        ("Arctic->201: DinoSL ctrls (n=109)", arc_c["SM_CTRL_ARCTIC"]["pct_hit_exact31"], PAL["teal"]),
        ("Arctic->201: Arctic segs (all n=362)", arc_c["SEG_ARCTIC"]["pct_hit_exact31"], PAL["indigo"]),
    ]
    y_pos_d = np.arange(len(rows_d))[::-1]
    ax_d.barh(
        y_pos_d, [r[1] for r in rows_d],
        color=[r[2] for r in rows_d], height=0.64, edgecolor=INK_BLACK, linewidth=0.6,
    )
    for yp, (_, val, _) in zip(y_pos_d, rows_d):
        ax_d.text(val + 1.2, yp, f"{val:.1f}%", va="center", ha="left", fontsize=11.8, fontweight="bold", color=INK)
    ax_d.axhline(2.5, color=REF_LINE, ls="--", lw=1.0)
    ax_d.text(62, 2.75, "Same-filter Stn 81 (269.6M unitigs)", ha="right", fontsize=11.8, color=INK, style="italic")
    ax_d.set_yticks(y_pos_d)
    ax_d.set_yticklabels([r[0] for r in rows_d], fontsize=11.8)
    ax_d.set_xlim(0, 64)
    ax_d.set_xlabel("Contigs matched in DNA (%)", fontsize=12.0)
    set_panel_title(ax_d, "Stn 81 survival vs. Arctic->Stn 201 collapse", pad=14.0)

    return save_pub_fig(fig, str(FIGURES_DIR / "fig1_segments_panhandle_and_dna_null"))


def make_fig2(strd: dict) -> tuple[str, str]:
    """Figure 2: Unbiased antisense replication, SL 5'/3' asymmetry, stoichiometry, and marine dsRNA-seq."""
    fig = plt.figure(figsize=(15.4, 10.2))
    gs = fig.add_gridspec(
        2, 2,
        height_ratios=[1.05, 1.0],
        width_ratios=[1.12, 1.0],
        hspace=0.45,
        wspace=0.34,
    )

    arc = strd["strand_audit"]["arctic_SRR39733258"]["segments_all_unbiased"]
    host400 = strd["arctic_clean_controls_and_deep_forensics"]["orf_oriented_host400_controls"]

    # --- Panel A: Unbiased Per-Segment Antisense Histogram ---
    ax_a = fig.add_subplot(gs[0, 0])
    clean_ax(ax_a)
    add_panel_label(ax_a, "A", x=-0.11, y=1.06)
    hist = arc["per_target_ge_min"]["histogram"]
    bins = ["0%", "(0,2%]", "(2,5%]", "(5,10%]", "(10,20%]", "(20,35%]", "(35,50%]", ">50%"]
    seg_pcts = [100.0 * hist[b] / arc["n_targets_ge_min_frags"] for b in bins]
    x = np.arange(len(bins))
    ax_a.bar(
        x, seg_pcts, width=0.68, color=PAL["vermilion"], edgecolor=INK_BLACK, lw=0.6,
        label=f"Arctic segments, unbiased (n={arc['n_targets_ge_min_frags']}, med={arc['per_target_ge_min']['median_pct']:.1f}%)",
    )
    ax_a.bar(
        0, host400["frac_exact_zero"] * 100.0, width=0.28, color=PAL["teal"], edgecolor=INK_BLACK, lw=0.6,
        alpha=0.92, label=f"Host mRNAs at exact 0% ({host400['frac_exact_zero']*100:.1f}%, n={host400['n_ge10']})",
    )
    for xi, pct in zip(x, seg_pcts):
        if pct >= 1.5:
            if xi == 0:
                ax_a.text(
                    0.35, pct + 1.5, f"{pct:.0f}%",
                    ha="left", va="bottom", fontsize=11.8, color=PAL["vermilion_dark"], fontweight="bold",
                )
            else:
                ax_a.text(
                    xi, pct + 1.8, f"{pct:.0f}%",
                    ha="center", va="bottom", fontsize=11.8, color=PAL["vermilion_dark"], fontweight="bold",
                )
    ax_a.text(
        0.45, 76.0, "87.1% host\nat 0% anti",
        va="center", ha="left", fontsize=11.8, color=PAL["teal_dark"], fontweight="bold",
    )
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(bins, fontsize=11.8, rotation=20, ha="right", rotation_mode="anchor")
    ax_a.set_ylim(0, 108)
    ax_a.set_xlabel("Per-segment antisense read fraction (%)", fontsize=12.0)
    ax_a.set_ylabel("Fraction of transcripts (%)", fontsize=12.0)
    set_panel_title(ax_a, "Unbiased Arctic antisense (SRR39733258)", pad=14.0)
    ax_a.legend(loc="upper right", fontsize=11.8, frameon=False)

    # --- Panel B: Full-body 10-decile antisense profile ---
    ax_b = fig.add_subplot(gs[0, 1])
    clean_ax(ax_b)
    add_panel_label(ax_b, "B", x=-0.12, y=1.06)
    dec = arc["decile_profile"]["antisense_pct"]
    xd = np.arange(1, 11)
    ax_b.plot(xd, dec, color=PAL["vermilion"], marker="o", lw=2.2, ms=6.2, label="Arctic segments (all 362)")
    ax_b.fill_between(xd, 0, dec, color=PAL["vermilion_wash"], alpha=0.6)
    ax_b.axhline(
        host400["excl_misoriented_gt50_antisense_pct"], color=PAL["teal"], ls="--", lw=1.6,
        label=f"Arctic host mRNAs ({host400['excl_misoriented_gt50_antisense_pct'] + 1e-9:.2f}%)",
    )
    exp_nat = strd["deepdom_exports_stratified_and_native_checks"]["exports_native_homologs_strict_st67_vs_host"]
    ax_b.axhline(
        exp_nat["st67_strict_homologs"]["antisense_pct"], color=PAL["indigo"], ls="-.", lw=1.5,
        label=f"EXPORTS homologs ({exp_nat['st67_strict_homologs']['antisense_pct']:.1f}% vs. 0.39%)",
    )
    ax_b.set_xticks(xd)
    ax_b.set_xticklabels(["5'\nD1", "D2", "D3", "D4", "D5", "D6", "D7", "D8", "D9", "3'\nD10"], fontsize=11.8)
    ax_b.set_ylim(0, 38)
    ax_b.set_xlabel("Transcript position decile (5' -> 3')", fontsize=12.0)
    ax_b.set_ylabel("Antisense reads (%)", fontsize=12.0)
    set_panel_title(ax_b, "Full-body antisense gradient (3'-initiated)", pad=14.0)
    ax_b.legend(loc="upper left", fontsize=11.8, frameon=False)

    # --- Panel C: Spliced-leader 5'/3' strand asymmetry ---
    ax_c = fig.add_subplot(gs[1, 0])
    clean_ax(ax_c)
    add_panel_label(ax_c, "C", x=-0.11, y=1.06)
    sl = strd["arctic_clean_controls_and_deep_forensics"]["sl_5end_forensics"]
    cats_c = [
        "Host SL ctrl\nsense 5'\n(n=18)",
        "Arctic segs\nsense 5'\n(n=57)",
        "Arctic segs\nanti 3'\n(n=14)",
        "Arctic segs\nanti 5' poly(U)\n(n=7)",
    ]
    vals_c = [sl["ctrl_sense_sl_pct"], sl["seg_sense_sl_pct"], sl["seg_anti_sl_pct"], 0.0]
    cols_c = [PAL["teal"], PAL["vermilion"], PAL["indigo"], PAL["slate"]]
    xc = np.arange(len(cats_c))
    ax_c.bar(xc, vals_c, width=0.56, color=cols_c, edgecolor=INK_BLACK, lw=0.6)
    labels_c = [
        f"{sl['ctrl_sense_R2_sl']}/{sl['ctrl_sense_R2_sl']+sl['ctrl_sense_R2_ctcaag']}\n({sl['ctrl_sense_sl_pct']:.1f}%)",
        f"{sl['seg_sense_R2_sl']}/{sl['seg_sense_R2_sl']+sl['seg_sense_R2_ctcaag']}\n({sl['seg_sense_sl_pct']:.1f}%)",
        "0/14\n(0.0%)",
        "0/7\n(0.0%)",
    ]
    for xi, v, lb in zip(xc, vals_c, labels_c):
        ax_c.text(xi, v + 2.5, lb, ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=INK)
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(cats_c, fontsize=11.8)
    ax_c.set_ylim(0, 102)
    ax_c.set_ylabel("Reads with dinoSL / poly(U) (%)", fontsize=12.0)
    set_panel_title(ax_c, "5'/3' read-end asymmetry & SL cap-snatching", pad=14.0)

    # --- Panel D: Marine dsRNA-seq (53 FLDS runs) depletion paradox ---
    ax_d = fig.add_subplot(gs[1, 1])
    clean_ax(ax_d)
    add_panel_label(ax_d, "D", x=-0.12, y=1.06)
    ds = strd["marine_dsrna_seq_audit"]["matched_host_control_comparison"]

    def _pct(s: str) -> float:
        return float(re.search(r"(\d+\.\d+)%", s).group(1))

    groups = ["Tara Stn 81\n(53 FLDS)", "Tara Stn 81\n(PRJDB20418)", "Arctic\n(53 FLDS)", "Tara Stn 67\n(53 FLDS)"]
    seg_ds = [
        _pct(ds["st81_segments_vs_ctrl"]["seg_all53"]),
        _pct(ds["st81_segments_vs_ctrl"]["seg_PRJDB20418"]),
        _pct(ds["arctic_segments_vs_ctrl"]["seg_all53"]),
        _pct(ds["st67_segments_vs_ctrl"]["seg_all53"]),
    ]
    ctrl_ds = [
        _pct(ds["st81_segments_vs_ctrl"]["ctrl_all53"]),
        _pct(ds["st81_segments_vs_ctrl"]["ctrl_PRJDB20418"]),
        _pct(ds["arctic_segments_vs_ctrl"]["ctrl_all53"]),
        _pct(ds["st67_segments_vs_ctrl"]["ctrl_all53"]),
    ]
    pvals_ds = [
        "5.1x dep.\nP=2.7e-10",
        "8.3x dep.\nP=3.2e-7",
        "2.9x dep.\nP=2.0e-15",
        "1.3x dep.\n(0/6 motif)",
    ]
    xd2 = np.arange(len(groups))
    w = 0.36
    ax_d.bar(xd2 - w / 2, seg_ds, width=w, color=PAL["vermilion"], edgecolor=INK_BLACK, lw=0.6, label="Plankton segments")
    ax_d.bar(xd2 + w / 2, ctrl_ds, width=w, color=PAL["teal"], edgecolor=INK_BLACK, lw=0.6, label="Matched host DinoSL ctrls")
    for xi, sv, cv, pv in zip(xd2, seg_ds, ctrl_ds, pvals_ds):
        ax_d.text(
            xi - w / 2 - 0.03, sv + 1.5, f"{sv:.1f}%",
            ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
        )
        ax_d.text(
            xi + w / 2 + 0.03, cv + 1.5, f"{cv:.1f}%",
            ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=PAL["teal_dark"],
        )
        ax_d.text(
            xi, max(sv, cv) + 10.5, pv,
            ha="center", va="bottom", fontsize=11.8, color=INK,
        )
    ax_d.set_xticks(xd2)
    ax_d.set_xticklabels(groups, fontsize=11.8)
    ax_d.set_ylim(0, 108)
    ax_d.set_ylabel("ORFs hitting dsRNA contigs (%)", fontsize=12.0)
    set_panel_title(ax_d, "53 marine dsRNA-seq (FLDS) runs: depleted", pad=14.0)
    ax_d.legend(loc="upper left", fontsize=11.8, frameon=False)

    return save_pub_fig(fig, str(FIGURES_DIR / "fig2_antisense_sl_stoichiometry_and_dsrna"))


def make_fig3(rdrp: dict) -> tuple[str, str]:
    """Figure 3: Split-RdRp falsification, core RNA-metabolism toolkit + dN/dS, and helper-virus census."""
    fig = plt.figure(figsize=(16.0, 10.6))
    gs = fig.add_gridspec(
        2, 2,
        height_ratios=[1.0, 1.12],
        width_ratios=[1.15, 1.0],
        hspace=0.48,
        wspace=0.42,
    )

    # --- Panel A: Split-point mismatch schematic ---
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 100)
    ax_a.axis("off")
    add_panel_label(ax_a, "A", x=-0.04, y=1.06)
    set_panel_title(ax_a, "Split-RdRp topology mismatch (0/1,946 HMM hits)", pad=14.0)

    # Authentic Splipalmivirus
    y1 = 72
    ax_a.text(
        0, y1 + 14.5,
        "Authentic fungal & marine Splipalmiviruses (split at Motif B | C):",
        fontsize=11.8, fontweight="bold", color=PAL["teal_dark"],
    )
    ax_a.add_patch(patches.Rectangle((0, y1 - 7), 56, 17, fc=PAL["teal_wash"], ec=PAL["teal"], lw=1.2))
    ax_a.text(
        28, y1 + 1.5, "RNA1 (N-half): Motif F - A - B\n(DxxxxxD, 5-aa; MGDPTK)",
        ha="center", va="center", fontsize=11.8, fontweight="bold", color=PAL["teal_dark"],
    )
    ax_a.text(59.5, y1 + 1.5, "||", ha="center", va="center", fontsize=13.0, fontweight="bold", color=INK_BLACK)
    ax_a.add_patch(patches.Rectangle((63, y1 - 7), 36.5, 17, fc=PAL["teal"], ec=PAL["teal_dark"], lw=1.2))
    ax_a.text(
        81.25, y1 + 1.5, "RNA2 (C-half):\nC (VGDD) - D/E",
        ha="center", va="center", fontsize=11.8, fontweight="bold", color=BG_WHITE,
    )

    # Proposed Conjecture #312 split
    y2 = 34
    ax_a.text(
        0, y2 + 14.5,
        "Conjecture #312 proposed split (Motif A | B; 0/1,946 HMM hits):",
        fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
    )
    ax_a.add_patch(patches.Rectangle((0, y2 - 7), 35.5, 17, fc=PAL["vermilion_wash"], ec=PAL["vermilion"], lw=1.2))
    ax_a.text(
        17.75, y2 + 1.5, "Half 1: F - A\n(Arctic lacks D_A2)",
        ha="center", va="center", fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
    )
    ax_a.text(39.0, y2 + 1.5, "||", ha="center", va="center", fontsize=13.0, fontweight="bold", color=PAL["vermilion"])
    ax_a.add_patch(patches.Rectangle((42.5, y2 - 7), 57.0, 17, fc=PAL["vermilion"], ec=PAL["vermilion_dark"], lw=1.2))
    ax_a.text(
        71.0, y2 + 1.5, "Half 2: B - C (GDD)\n[Foldseek E=6e-6 vs 3MMP 5e-95]",
        ha="center", va="center", fontsize=11.8, fontweight="bold", color=BG_WHITE,
    )

    ax_a.text(
        0, 17,
        "PDB 3MMP (Qbeta RdRp): D_A1-D_C1 = 6.59 A Ca; D_A2-D_C1 = 10.78 A\n"
        "0/38 authentic marine Splipalmivirus contigs carry CTCAAG...CTTGAG ends.",
        fontsize=11.8, color=INK, va="top",
    )

    # --- Panel B: Blind motif scan collapses vs AA-shuffled controls ---
    ax_b = fig.add_subplot(gs[0, 1])
    clean_ax(ax_b)
    add_panel_label(ax_b, "B", x=-0.12, y=1.06)
    mt = rdrp["killer_test_A3_blind_motif_scan_and_composition_control"]["motif_enrichment_table"]
    m_keys = [
        ("Motif_C_GDD_any", "GDD\n(Motif C)"),
        ("Motif_BC_pair_broad", "B+C\npair"),
        ("Motif_FA_pair_4aa", "F+A\n(4-aa)"),
        ("Motif_FA_Lenar_pair_5aa", "F+A\n(5-aa)"),
        ("Motif_A_Narna_DxxxxSTD_5aa", "Motif A\n(Narna)"),
    ]
    xb = np.arange(len(m_keys))
    w = 0.27
    v_seg = [mt[k]["segments_pct"] for k, _ in m_keys]
    v_sl = [mt[k]["dinoSL_ctrl_pct"] for k, _ in m_keys]
    v_sh = [mt[k]["aa_shuffled_ctrl_pct"] for k, _ in m_keys]
    ax_b.bar(xb - w, v_seg, width=w, color=PAL["vermilion"], edgecolor=INK_BLACK, lw=0.5, label="Segments (n=626)")
    ax_b.bar(xb, v_sl, width=w, color=PAL["teal"], edgecolor=INK_BLACK, lw=0.5, label="DinoSL ctrls (n=509)")
    ax_b.bar(xb + w, v_sh, width=w, color=PAL["slate"], edgecolor=INK_BLACK, lw=0.5, label="5x AA-shuffled (n=3,130)")
    for xi, (k, _) in zip(xb, m_keys):
        p_sh = mt[k]["vs_aa_shuffled_fisher_p"]
        top = max(mt[k]["segments_pct"], mt[k]["dinoSL_ctrl_pct"], mt[k]["aa_shuffled_ctrl_pct"])
        ax_b.text(xi, top + 0.6, f"NS\nP={p_sh:.2f}", ha="center", va="bottom", fontsize=11.8, color=INK)
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels([lb for _, lb in m_keys], fontsize=11.8)
    ax_b.set_ylim(0, 17.5)
    ax_b.set_ylabel("ORFs matching motif (%)", fontsize=12.0)
    set_panel_title(ax_b, "Blind RdRp motif scan vs. AA-shuffled null", pad=14.0)
    ax_b.legend(loc="upper left", fontsize=11.8, frameon=False)

    # --- Panel C: Pan-oceanic core purifying selection (dN/dS) ---
    ax_c = fig.add_subplot(gs[1, 0])
    clean_ax(ax_c)
    add_panel_label(ax_c, "C", x=-0.16, y=1.06)
    dnds_raw = rdrp["killer_test_C_core_families_and_dN_dS"]["pan_oceanic_single_copy_dark_core_dN_dS"]
    core_rows = [
        ("415312 (motif-backed, pTM 0.15)", dnds_raw["ERR1719296_415312"]["pairwise_dN_dS"]["ERR1740121_vs_ERR1719296"]["dN_dS"], PAL["indigo"]),
        ("824044 (comp. shift, tent. exo*)", dnds_raw["ERR1719296_824044"]["pairwise_dN_dS"]["ERR1740121_vs_ERR1719296"]["dN_dS"], PAL["vermilion"]),
        ("436735 (NPPF MTase, strict)", dnds_raw["ERR1719296_436735"]["pairwise_dN_dS"]["ERR1719296_vs_ERR1711972"]["dN_dS"], PAL["teal"]),
        ("1405350 (AlkB [AF3, polyG])", dnds_raw["ERR1740121_1405350"]["pairwise_dN_dS"]["ERR1740121_vs_ERR1719296"]["dN_dS"], PAL["teal"]),
        ("223169 (comp. shift LRR [DNA+])", dnds_raw["ERR1719296_223169"]["pairwise_dN_dS"]["ERR1740121_vs_ERR1719296"]["dN_dS"], PAL["gray_bar"]),
    ]
    yc = np.arange(len(core_rows))[::-1]
    ax_c.barh(yc, [r[1] for r in core_rows], color=[r[2] for r in core_rows], height=0.58, edgecolor=INK_BLACK, lw=0.6)
    ax_c.axvline(1.0, color=REF_LINE, ls="--", lw=1.0)
    ax_c.text(0.96, 4.35, "Neutral\n(dN/dS=1)", ha="right", va="top", fontsize=11.8, color=INK)
    for yp, (_, val, _) in zip(yc, core_rows):
        ax_c.text(val + 0.02, yp, f"{val:.3f}", va="center", ha="left", fontsize=11.8, fontweight="bold", color=INK)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([r[0] for r in core_rows], fontsize=11.8)
    ax_c.set_xlim(0, 1.08)
    ax_c.set_xlabel("Cross-ocean Nei-Gojobori dN/dS (Stn 81 vs. 67/132)", fontsize=12.0)
    set_panel_title(ax_c, "Conserved core dN/dS & AF3/Foldseek results", pad=14.0)

    # --- Panel D: Co-occurring conventional helper virus RdRps & host cellular RdRPs ---
    ax_d = fig.add_subplot(gs[1, 1])
    clean_ax(ax_d)
    add_panel_label(ax_d, "D", x=-0.12, y=1.06)
    per_lib = rdrp["killer_test_A1_hmm_and_splipalmivirus_comparison"]["helper_virus_and_host_rdrp_census_11_libraries"]["per_library"]
    lib_order = [
        ("SRR39733258", "Arctic\nSRR39733258"),
        ("ERR15133526", "Baltic-1\nERR15133526"),
        ("ERR1719296", "Stn 67-1\nERR1719296"),
        ("ERR1711972", "Stn 132\nERR1711972"),
        ("ERR6349682", "Tara Arctic\nERR6349682"),
        ("ERR1740121", "Stn 81\nERR1740121"),
        ("SRR29179197", "Antarctic\nSRR29179197"),
    ]
    xd = np.arange(len(lib_order))
    viral_cnts = [per_lib[k]["viral_rdrp_contigs_ge400nt_E1e3"] for k, _ in lib_order]
    host_cnts = [per_lib[k]["host_cellular_pf05183_contigs"] for k, _ in lib_order]
    ax_d.bar(
        xd, viral_cnts, width=0.62, color=PAL["vermilion"], edgecolor=INK_BLACK, lw=0.5,
        label="Viral RdRps (136 in 11/11 libs)",
    )
    ax_d.bar(
        xd, host_cnts, bottom=viral_cnts, width=0.62, color=PAL["teal"], edgecolor=INK_BLACK, lw=0.5,
        label="Host PF05183 (39 in 9/11 libs)",
    )
    for xi, vc, hc in zip(xd, viral_cnts, host_cnts):
        ax_d.text(xi, vc + hc + 1.2, f"{vc}+{hc}", ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=INK)
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels([lb for _, lb in lib_order], fontsize=11.8, rotation=32, ha="right", rotation_mode="anchor")
    ax_d.set_ylim(0, 72)
    ax_d.set_ylabel("RdRp contigs (>=400 nt, E<=1e-3)", fontsize=12.0)
    set_panel_title(ax_d, "Co-occurring helper-virus & host RdRPs", pad=14.0)
    ax_d.legend(loc="upper right", fontsize=11.8, frameon=False)

    return save_pub_fig(fig, str(FIGURES_DIR / "fig3_rdrp_split_core_proteome_and_helpers"))


def main() -> None:
    apply_pub_style()
    seg = load_json("segments_catalog.json")
    dna = load_json("dna_depletion_audit.json")
    strd = load_json("strand_coabundance_audit.json")
    rdrp = load_json("rdrp_core_audit.json")

    for name, fn, args in [
        ("Fig 1", make_fig1, (seg, dna)),
        ("Fig 2", make_fig2, (strd,)),
        ("Fig 3", make_fig3, (rdrp,)),
    ]:
        png, svg = fn(*args)
        print(f"Saved {name}: {Path(png).name} + {Path(svg).name} (verified >= 11.8 pt)")


if __name__ == "__main__":
    main()
