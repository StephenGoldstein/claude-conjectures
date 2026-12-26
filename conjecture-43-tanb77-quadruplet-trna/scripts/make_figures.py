#!/usr/bin/env python3
"""Generate publication-grade figures (300 DPI PNG + vector SVG) for Conjecture #43 (TANB77).

Clean-checkout runnable: reads ONLY tracked results/*.json and data/*.tsv.
Zero dependency on C43_CACHE or external files.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
CONJ_DIR = SCRIPT_DIR.parent
REPO_ROOT = CONJ_DIR.parent
RESULTS_DIR = CONJ_DIR / "results"
FIG_DIR = CONJ_DIR / "figures"

sys.path.insert(0, str(REPO_ROOT / "style"))
from figure_style import PALETTE, apply_style, panel_label, save_figure


def load_json(name: str) -> dict:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def make_fig1(p1: dict) -> None:
    """Fig 1: G37 loss in CAG-465 branch, anticodon-stem remodeling, and unmodified ViennaRNA energetics."""
    fig, axes = plt.subplots(1, 3, figsize=(16.4, 4.65), gridspec_kw={"width_ratios": [1.18, 1.05, 1.0]})
    fig.subplots_adjust(wspace=0.44)

    # Panel a: G37 tRNA-Gly(UCC) and tRNA-Arg(CCG) prevalence across all 9 audited groups (n=145)
    ax = axes[0]
    panel_label(ax, "a", x=-0.24, y=1.06)
    gs = p1["group_summary_stats"]
    groups = [
        ("CAG-465 branch\n(n = 16)", "CAG-465_branch16"),
        ("Other CAG-465\n(n = 34)", "CAG-465_other_gCAG465"),
        ("Other CAG-465\ngenera (n = 29)", "CAG-465_other_genera"),
        ("CAG-508 mouse\n(n = 15)", "CAG-508_mouse"),
        ("CAG-508 diverse\n(n = 20)", "CAG-508_diverse"),
        ("UBA1234 (n = 12)", "UBA1234"),
        ("SIG350 (n = 4)", "SIG350"),
        ("RGIG9151\noutgroup (n = 9)", "RGIG9151_outgroup"),
        ("Oscillospirales\ncontrol (n = 6)", "Oscillospirales_control"),
    ]
    y = np.arange(len(groups))[::-1]
    h = 0.36
    g37_pct = [gs[k]["g37_present"]["pct"] for _, k in groups]
    arg_pct = [gs[k]["arg_ccg_present"]["pct"] for _, k in groups]
    ax.barh(y + h / 2, g37_pct, height=h, color=PALETTE["vermilion"], label="G37 tRNA-Gly(UCC)")
    ax.barh(y - h / 2, arg_pct, height=h, color=PALETTE["teal"], label="tRNA-Arg(CCG)")
    ax.set_yticks(y)
    ax.set_yticklabels([lbl for lbl, _ in groups], fontsize=9.0)
    ax.set_xlim(0, 114)
    ax.set_ylim(-0.6, 9.95)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Genomes carrying tRNA gene (%)")
    ax.set_title("Secondary G37 loss in CAG-465 branch\n(18/20 vs 17/20 median standard tRNAs)", fontsize=10.0, pad=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, 1.00), ncol=2, fontsize=9.0, columnspacing=0.8, handletextpad=0.35, handlelength=1.2)

    # Panel b: Anticodon stem (29:41 | 30:40 | 31:39) composition across G37 tRNA-Gly(UCC) (n=102)
    ax = axes[1]
    panel_label(ax, "b", x=-0.20, y=1.06)
    stem = p1["trna_gly_anatomy_and_phylogeny"]["g37_stem_29_30_31_by_family"]
    fams = ["CAG-508", "UBA1234", "SIG350", "CAG-465"]
    uc_gc = [
        stem.get("f__CAG-508|A:U|U:C|G:C", 0) + stem.get("f__CAG-508|G:C|U:C|G:C", 0),
        stem.get("f__UBA1234|G:C|U:C|G:C", 0),
        stem.get("f__SIG350|G:C|U:C|G:C", 0) + stem.get("f__SIG350|A:U|U:C|G:C", 0),
        stem.get("f__CAG-465|A:U|U:C|G:C", 0),
    ]
    gc_gu = [
        0,
        0,
        0,
        stem.get("f__CAG-465|A:U|G:C|G:U", 0),
    ]
    totals = np.array(uc_gc) + np.array(gc_gu)
    xf = np.arange(len(fams))
    ax.bar(xf, uc_gc, width=0.58, color=PALETTE["vermilion"], label="U30:C40 mismatch + G31:C39")
    ax.bar(xf, gc_gu, width=0.58, bottom=uc_gc, color=PALETTE["indigo"], label="G30:C40 + G31:U39 wobble")
    for xi, tot in zip(xf, totals):
        ax.text(xi, tot + 1.5, f"{tot}", ha="center", va="bottom", fontsize=9.2, color=PALETTE["ink"])
    ax.set_xticks(xf)
    ax.set_xticklabels(fams, fontsize=9.2)
    ax.set_ylim(0, 72)
    ax.set_ylabel("Recovered G37 tRNA-Gly(UCC) genes")
    ax.set_title("100% fixed C31→G31 in G37 clade\n(ancestral U30:C40 mismatch; n = 102)", fontsize=10.0, pad=10)
    ax.legend(loc="upper left", fontsize=9.0, handlelength=1.2)

    # Panel c: Unmodified ViennaRNA base-pairing & unpaired probabilities (G37 n=102 vs A37 n=125)
    ax = axes[2]
    panel_label(ax, "c", x=-0.18, y=1.06)
    mwu = p1["trna_gly_anatomy_and_phylogeny"]["g37_vs_a37_mwu"]
    metrics = [
        ("Pair prob 30:40", "bpp_30_40"),
        ("Pair prob 31:39", "bpp_31_39"),
        ("Unpaired U34", "p_unp_34"),
        ("Unpaired C35", "p_unp_35"),
        ("Unpaired C36", "p_unp_36"),
        ("Unpaired pos 37", "p_unp_37"),
    ]
    xm = np.arange(len(metrics))
    w = 0.36
    g_med = [mwu[k]["g37_median"] for _, k in metrics]
    a_med = [mwu[k]["a37_median"] for _, k in metrics]
    ax.bar(xm - w / 2, a_med, width=w, color=PALETTE["teal"], label="Canonical A37 (n = 125)")
    ax.bar(xm + w / 2, g_med, width=w, color=PALETTE["vermilion"], label="Second G37 (n = 102)")
    ax.set_xticks(xm)
    ax.set_xticklabels([lbl for lbl, _ in metrics], fontsize=9.0, rotation=32, ha="right")
    ax.set_ylim(0, 1.24)
    ax.set_yticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax.set_ylabel("Median probability (unmodified RNA)")
    ax.set_title("Anticodon-stem destabilization in G37\n(all 6 tests p ≤ 1.1e-11; single origin)", fontsize=10.0, pad=10)
    ax.legend(loc="upper center", ncol=1, fontsize=9.0, handlelength=1.2, labelspacing=0.22)

    save_figure(fig, str(FIG_DIR / "fig1_trna_census_and_anatomy"))


def make_fig2(p2: dict) -> None:
    """Fig 2: Direct in vivo m1G37 modification test (LIME-seq & DM-tRNA-seq ± AlkB) and RNA C-retention."""
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 4.6), gridspec_kw={"width_ratios": [1.12, 1.12, 0.96]})
    fig.subplots_adjust(wspace=0.40)

    # Panel a: Position-37 RT misincorporation rate (%) — LIME-seq & DM-tRNA-seq ± AlkB
    ax = axes[0]
    panel_label(ax, "a", x=-0.16, y=1.06)
    lime = p2["part_a_lime_seq"]["pooled"]
    dm_m = p2["part_a_dm_trna_seq"]["pooled_minus_dm"]
    dm_p = p2["part_a_dm_trna_seq"]["pooled_plus_dm"]

    labels = ["LIME-seq\n(dedup)", "DM-tRNA-seq\n(untreated)", "DM-tRNA-seq\n(+AlkB)"]
    x = np.arange(len(labels))
    w = 0.25
    g37_vals = [
        lime["TANB77_Gly_UCC_G37"]["p37_mut_rate_dedup"] * 100.0,
        dm_m["TANB77_Gly_UCC_G37"]["p37_mut_rate_raw"] * 100.0,
        dm_p["TANB77_Gly_UCC_G37"]["p37_mut_rate_raw"] * 100.0,
    ]
    g37_hi = [
        lime["TANB77_Gly_UCC_G37"]["p37_mut_ci95_dedup"][1] * 100.0,
        dm_m["TANB77_Gly_UCC_G37"]["p37_mut_ci95_raw"][1] * 100.0,
        dm_p["TANB77_Gly_UCC_G37"]["p37_mut_ci95_raw"][1] * 100.0,
    ]
    a37_vals = [
        lime["TANB77_Gly_UCC_A37"]["p37_mut_rate_dedup"] * 100.0,
        dm_m["TANB77_Gly_UCC_A37"]["p37_mut_rate_raw"] * 100.0,
        dm_p["TANB77_Gly_UCC_A37"]["p37_mut_rate_raw"] * 100.0,
    ]
    pro_vals = [
        lime["TANB77_Pro_UGG"]["p37_mut_rate_dedup"] * 100.0,
        dm_m["TANB77_Pro_UGG"]["p37_mut_rate_raw"] * 100.0,
        dm_p["TANB77_Pro_UGG"]["p37_mut_rate_raw"] * 100.0,
    ]
    pro_lo = [
        lime["TANB77_Pro_UGG"]["p37_mut_ci95_dedup"][0] * 100.0,
        dm_m["TANB77_Pro_UGG"]["p37_mut_ci95_raw"][0] * 100.0,
        dm_p["TANB77_Pro_UGG"]["p37_mut_ci95_raw"][0] * 100.0,
    ]
    pro_hi = [
        lime["TANB77_Pro_UGG"]["p37_mut_ci95_dedup"][1] * 100.0,
        dm_m["TANB77_Pro_UGG"]["p37_mut_ci95_raw"][1] * 100.0,
        dm_p["TANB77_Pro_UGG"]["p37_mut_ci95_raw"][1] * 100.0,
    ]
    ax.bar(x - w, g37_vals, width=w, color=PALETTE["vermilion"], label="TANB77 G37 tRNA-Gly")
    ax.errorbar(x - w, g37_vals, yerr=[[0, 0, 0], [h - v for h, v in zip(g37_hi, g37_vals)]],
                fmt="none", ecolor=PALETTE["ink"], elinewidth=0.95, capsize=2.8)
    ax.bar(x, a37_vals, width=w, color=PALETTE["teal"], label="TANB77 A37 tRNA-Gly")
    ax.bar(x + w, pro_vals, width=w, color=PALETTE["indigo"], label="TANB77 Pro(UGG) m1G37")
    ax.errorbar(x + w, pro_vals, yerr=[[v - l for v, l in zip(pro_vals, pro_lo)], [h - v for h, v in zip(pro_hi, pro_vals)]],
                fmt="none", ecolor=PALETTE["ink"], elinewidth=0.95, capsize=2.8)
    for xi, txt in zip(x - w, ["0/48", "0/7", "0/20"]):
        ax.text(xi, g37_hi[int(xi + w)] + 2.0, txt, ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=PALETTE["vermilion_dark"])
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9.2)
    ax.set_ylim(0, 92)
    ax.set_yticks([0, 20, 40, 60, 80])
    ax.set_ylabel("Position-37 RT misincorporation (%)")
    ax.set_title("G37 escapes TrmD m1G37 in vivo\n(0/55 untreated reads; p = 5.2e-15)", fontsize=10.0, pad=10)
    ax.legend(loc="upper right", fontsize=9.0, handlelength=1.2)

    # Panel b: Position-37 RT-stop rate (%) — confirms TGIRT truncation signature collapses with AlkB
    ax = axes[1]
    panel_label(ax, "b", x=-0.16, y=1.06)
    g37_st = [
        lime["TANB77_Gly_UCC_G37"]["stop_frac_dedup"] * 100.0,
        dm_m["TANB77_Gly_UCC_G37"]["stop_frac_raw"] * 100.0,
        dm_p["TANB77_Gly_UCC_G37"]["stop_frac_raw"] * 100.0,
    ]
    g37_st_lo = [
        lime["TANB77_Gly_UCC_G37"]["stop_ci95_dedup"][0] * 100.0,
        dm_m["TANB77_Gly_UCC_G37"]["stop_ci95_raw"][0] * 100.0,
        dm_p["TANB77_Gly_UCC_G37"]["stop_ci95_raw"][0] * 100.0,
    ]
    g37_st_hi = [
        lime["TANB77_Gly_UCC_G37"]["stop_ci95_dedup"][1] * 100.0,
        dm_m["TANB77_Gly_UCC_G37"]["stop_ci95_raw"][1] * 100.0,
        dm_p["TANB77_Gly_UCC_G37"]["stop_ci95_raw"][1] * 100.0,
    ]
    a37_st = [
        lime["TANB77_Gly_UCC_A37"]["stop_frac_dedup"] * 100.0,
        dm_m["TANB77_Gly_UCC_A37"]["stop_frac_raw"] * 100.0,
        dm_p["TANB77_Gly_UCC_A37"]["stop_frac_raw"] * 100.0,
    ]
    pro_st = [
        lime["TANB77_Pro_UGG"]["stop_frac_dedup"] * 100.0,
        dm_m["TANB77_Pro_UGG"]["stop_frac_raw"] * 100.0,
        dm_p["TANB77_Pro_UGG"]["stop_frac_raw"] * 100.0,
    ]
    ax.bar(x - w, g37_st, width=w, color=PALETTE["vermilion"], label="TANB77 G37 tRNA-Gly")
    ax.errorbar(x - w, g37_st, yerr=[[v - l for v, l in zip(g37_st, g37_st_lo)], [h - v for h, v in zip(g37_st_hi, g37_st)]],
                fmt="none", ecolor=PALETTE["ink"], elinewidth=0.95, capsize=2.8)
    ax.bar(x, a37_st, width=w, color=PALETTE["teal"], label="TANB77 A37 tRNA-Gly")
    ax.bar(x + w, pro_st, width=w, color=PALETTE["indigo"], label="TANB77 Pro(UGG) m1G37")
    ax.text(1 + w, 97.5, "96.0%", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=PALETTE["indigo_dark"])
    ax.text(1 - w, g37_st_hi[1] + 2.0, "0/7", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=PALETTE["vermilion_dark"])
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9.2)
    ax.set_ylim(0, 114)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("Position-37 RT-stop fraction (%)")
    ax.set_title("RT-stops confirm unmodified G37 in DM-tRNA-seq\n(TGIRT m1G37 stop 96.0% → 10.1% with AlkB)", fontsize=10.0, pad=10)

    # Panel c: 3'-CCA maturation (%) & mouse fecal mRNA intact C-retention (%)
    ax = axes[2]
    panel_label(ax, "c", x=-0.18, y=1.06)
    bar_labels = [
        "G37 3'-CCA\n(DM untreated)",
        "G37 3'-CCA\n(DM +AlkB)",
        "G37 3'-CCA\n(LIME-seq)",
        "mRNA C-GGN\nintact (reads)",
        "mRNA C-GGN\nintact (contigs)",
    ]
    bar_vals = [
        dm_m["TANB77_Gly_UCC_G37"]["cca_frac"] * 100.0,
        dm_p["TANB77_Gly_UCC_G37"]["cca_frac"] * 100.0,
        lime["TANB77_Gly_UCC_G37"]["cca_frac"] * 100.0,
        100.0,
        14.0 / 15.0 * 100.0,
    ]
    bar_notes = ["7/7", "19/20", "26/39", "16/16", "14/15*"]
    bar_cols = [PALETTE["vermilion"], PALETTE["vermilion_light"], PALETTE["vermilion_light"], PALETTE["teal"], PALETTE["teal_light"]]
    yc = np.arange(len(bar_labels))[::-1]
    ax.barh(yc, bar_vals, height=0.58, color=bar_cols)
    for yi, v, nt in zip(yc, bar_vals, bar_notes):
        ax.text(v + 2.0, yi, nt, va="center", ha="left", fontsize=9.2, color=PALETTE["ink"])
    ax.set_yticks(yc)
    ax.set_yticklabels(bar_labels, fontsize=9.0)
    ax.set_xlim(0, 126)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Mature / intact fraction (%)")
    ax.set_title("Mature 3'-CCA & intact C-GGN mRNA\n(*1 C→T retains break; 0 delC)", fontsize=10.0, pad=10)

    save_figure(fig, str(FIG_DIR / "fig2_invivo_m1g37_and_mrna"))


def make_fig3(p3: dict) -> None:
    """Fig 3: Two-regime decoding mechanism (C-GGN rate, CGGA vs CGGG, classic xxC slippage & TCN/CTN/CCN)."""
    fig, axes = plt.subplots(1, 3, figsize=(16.4, 4.65), gridspec_kw={"width_ratios": [1.05, 1.05, 1.15]})
    fig.subplots_adjust(wspace=0.40)

    # Panel a: C-GGN break density (% of conserved GGN) across clades (24.5x collapse in CAG-465 G37-)
    ax = axes[0]
    panel_label(ax, "a", x=-0.16, y=1.06)
    rc = p3["cggn_rate_by_clade"]
    cl_labels = ["TANB77\nG37+ (44)", "Other no-G37\nMAGs (4)", "CAG-465\nG37- (16)", "RGIG9151\noutgroup (9)", "Oscillospirales\nctrl (7)"]
    cl_keys = ["TANB77_G37plus", "TANB77_other_noG37_found", "CAG465_G37minus", "RGIG9151", "Oscillospirales_ctrl"]
    cl_vals = [rc[k]["pooled_pct_of_ggn"] for k in cl_keys]
    cl_cols = [PALETTE["vermilion"], PALETTE["vermilion_light"], PALETTE["indigo"], PALETTE["teal"], PALETTE["gray_mid"]]
    xc = np.arange(len(cl_labels))
    ax.bar(xc, cl_vals, width=0.62, color=cl_cols)
    for xi, k, v in zip(xc, cl_keys, cl_vals):
        lbl = f"{rc[k]['total_cggn']:,}"
        ax.text(xi, v + 0.008, lbl, ha="center", va="bottom", fontsize=9.2, fontweight="bold", color=PALETTE["ink"])
    ax.set_xticks(xc)
    ax.set_xticklabels(cl_labels, fontsize=9.0, rotation=24, ha="right")
    ax.set_ylim(0, 0.295)
    ax.set_ylabel("C-GGN breaks (% of conserved GGN)")
    ax.set_title("24.5× collapse without G37\n(pooled break counts above bars)", fontsize=10.0, pad=10)

    # Panel b: 4th-base (CGGA vs CGGG/T/C) relative to unbroken GGN
    ax = axes[1]
    panel_label(ax, "b", x=-0.16, y=1.06)
    st = p3["subset_tests_4thbase_and_psite"]
    bases = ["A", "T", "C", "G"]
    g37p_b = [st["G37plus_all_breaks"]["fourth_base_brk_frac"][b] * 100.0 for b in bases]
    g37p_c = [st["G37plus_all_breaks"]["fourth_base_ctrl_frac"][b] * 100.0 for b in bases]
    g37m_b = [st["CAG465_G37minus_pm6_anchor_sens"]["fourth_base_brk_frac"][b] * 100.0 for b in bases]
    xb = np.arange(4)
    w = 0.26
    ax.bar(xb - w, g37p_c, width=w, color=PALETTE["teal"], label="Unbroken GGN ctrl (G37+)")
    ax.bar(xb, g37p_b, width=w, color=PALETTE["vermilion"], label="G37+ C-GGN (n = 1,399)")
    ax.bar(xb + w, g37m_b, width=w, color=PALETTE["indigo"], label="CAG-465 G37- (n = 42)*")
    ax.set_xticks(xb)
    ax.set_xticklabels(["CGGA", "CGGT", "CGGC", "CGGG"], fontsize=9.5)
    ax.set_ylim(0, 88)
    ax.set_yticks([0, 20, 40, 60, 80])
    ax.set_ylabel("Share of sites (%)")
    ax.set_title("Strict CGGA (not CGGG) enrichment\n(*±6-codon anchor; CGGG OR = 0.65)", fontsize=10.0, pad=10)
    ax.legend(loc="upper right", fontsize=9.0, handlelength=1.2)

    # Panel c: Two distinct -1 P-site signals — classic xxC slippage vs TCN/CTN/CCN 4-fold box motif
    ax = axes[2]
    panel_label(ax, "c", x=-0.16, y=1.06)
    tc_all = p3["deep_mechanistic_extensions"]["tc_ct_cc_box_tests"]
    sh = p3["deep_mechanistic_extensions"]["shared_ge2_vs_singleton_G37p"]
    items = [
        ("Classic -1 xxC\n(CAG-465 G37+)", st["G37plus_CAG465_breaks"]["psite_ends_C"]["frac_row0"] * 100.0, PALETTE["vermilion_light"]),
        ("Classic -1 xxC\n(CAG-465 G37-)*", st["CAG465_G37minus_pm6_anchor_sens"]["psite_ends_C"]["frac_row0"] * 100.0, PALETTE["indigo"]),
        ("TCN/CTN/CCN\n(unbroken ctrl)", tc_all["G37p_sites__TC_CT_CC_all"]["frac_row1"] * 100.0, PALETTE["teal"]),
        ("TCN/CTN/CCN\n(CAG-465 G37-)*", tc_all["CAG465_G37p_vs_G37m_pm6__TC_CT_CC_all"]["frac_row1"] * 100.0, PALETTE["indigo"]),
        ("TCN/CTN/CCN\n(CAG-465 G37+)", tc_all["CAG465_G37p_vs_G37m_pm6__TC_CT_CC_all"]["frac_row0"] * 100.0, PALETTE["vermilion"]),
        ("TCN/CTN/CCN\n(shared ≥2 spp.)", sh["TC_CT_CC"]["frac_row0"] * 100.0, PALETTE["vermilion_dark"]),
    ]
    yi = np.arange(len(items))[::-1]
    ax.barh(yi, [it[1] for it in items], height=0.58, color=[it[2] for it in items])
    for yk, (_, v, _) in zip(yi, items):
        ax.text(v + 1.2, yk, f"{v:.1f}%", va="center", ha="left", fontsize=9.0, color=PALETTE["ink"])
    ax.set_yticks(yi)
    ax.set_yticklabels([it[0] for it in items], fontsize=9.0)
    ax.set_xlim(0, 60)
    ax.set_xlabel("Share of sites (%)")
    ax.set_title("Equal xxC slippage; G37-linked TCN/CTN/CCN\n(synonymous AGY/TTR flat, OR = 1.01–1.04)", fontsize=10.0, pad=10)

    save_figure(fig, str(FIG_DIR / "fig3_two_regime_mechanism"))


def make_fig4(p4: dict) -> None:
    """Fig 4: Follow-up #2 MGE/prophage burden, co-adapted MGE C-GGN breaks, and OLS firewall test."""
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.55), gridspec_kw={"width_ratios": [1.12, 1.05, 1.05]})
    fig.subplots_adjust(wspace=0.42)

    s = p4["part_a2_and_b_summary"]
    mg = s["part_b_mge_by_group"]

    # Panel a: MGE hallmark density per Mb (median + IQR across 103 genomes)
    ax = axes[0]
    panel_label(ax, "a", x=-0.16, y=1.06)
    order = [
        ("TANB77 G37+\n(n = 50)", "TANB77_G37plus", PALETTE["vermilion"]),
        ("CAG-465 G37-\n(n = 16)", "CAG465_branch_G37minus", PALETTE["indigo"]),
        ("Rare Arg carriers\n(n = 6)", "TANB77_rare_Arg_carrier", PALETTE["indigo_light"]),
        ("RGIG9151\noutgroup (n = 9)", "RGIG9151_outgroup", PALETTE["teal"]),
        ("Oscillospirales\nsisters (n = 20)", "Sister_Oscillospirales", PALETTE["gray_mid"]),
    ]
    xg = np.arange(len(order))
    meds = [mg[k]["mge_per_mb"]["median"] for _, k, _ in order]
    lo = [mg[k]["mge_per_mb"]["median"] - mg[k]["mge_per_mb"]["iqr_lo"] for _, k, _ in order]
    hi = [mg[k]["mge_per_mb"]["iqr_hi"] - mg[k]["mge_per_mb"]["median"] for _, k, _ in order]
    cols = [c for _, _, c in order]
    ax.bar(xg, meds, width=0.60, color=cols)
    ax.errorbar(xg, meds, yerr=[lo, hi], fmt="none", ecolor=PALETTE["ink"], elinewidth=1.0, capsize=3.0)
    ax.set_xticks(xg)
    ax.set_xticklabels([lbl for lbl, _, _ in order], fontsize=9.0, rotation=22, ha="right")
    ax.set_ylim(0, 30)
    ax.set_ylabel("MGE hallmarks per Mb (median, IQR)")
    ax.set_title("No blanket MGE firewall (Follow-up #2)\n(main vs RGIG9151 MWU p = 0.86)", fontsize=10.0, pad=10)

    # Panel b: Controlled OLS fold-effect of main-clade TANB77 vs outgroups (log1p, HC3 SEs, n = 97)
    ax = axes[1]
    panel_label(ax, "b", x=-0.24, y=1.06)
    ols = s["part_b_test1_ols_controlled"]
    feats = [
        ("Total MGEs", "mge_per_mb"),
        ("Phage structural", "phage_structural_per_mb"),
        ("Integrases", "integrase_per_mb"),
        ("Plasmid Mob/Rep", "plasmid_mob_rep_per_mb"),
        ("Conjugative T4SS", "conjugative_t4ss_per_mb"),
        ("IS transposases", "transposase_is_per_mb"),
        ("Prophage regions", "prophage_per_mb"),
    ]
    yo = np.arange(len(feats))[::-1]
    coefs = [ols[k]["coef_is_main_tanb77"] for _, k in feats]
    ses = [ols[k]["se_hc3"] for _, k in feats]
    ax.axvline(0.0, color=PALETTE["slate"], linestyle="--", linewidth=1.0)
    ax.errorbar(coefs, yo, xerr=[1.96 * se for se in ses], fmt="o", color=PALETTE["vermilion"],
                ecolor=PALETTE["charcoal"], elinewidth=1.2, capsize=3.0, markersize=6.5)
    for yi, (_, k) in zip(yo, feats):
        ax.text(ols[k]["coef_is_main_tanb77"] + 1.96 * ols[k]["se_hc3"] + 0.05, yi, f"p={ols[k]['p_hc3']:.2f}",
                va="center", ha="left", fontsize=9.0, color=PALETTE["ink2"])
    ax.set_yticks(yo)
    ax.set_yticklabels([lbl for lbl, _ in feats], fontsize=9.0)
    ax.set_xlim(-0.85, 1.38)
    ax.set_xlabel("Controlled log(1 + rate) effect (main TANB77, 95% CI)")
    ax.set_title("GC/N50/completeness-adjusted OLS\n(every class crosses zero, n = 97)", fontsize=10.0, pad=10)

    # Panel c: Skip-signature CGG share in MGE islands & core genes (Fisher p = 6.4e-127)
    ax = axes[2]
    panel_label(ax, "c", x=-0.16, y=1.06)
    t2 = s["part_b_test2_mge_cgg_comparison"]
    def _skip_pct(entry: dict) -> float:
        return entry["skip"] / entry["cgg"] * 100.0

    cat_lbls = ["Main TANB77\nMGE islands", "Main TANB77\ncore genes", "Outgroup + sister\nMGE islands"]
    cat_vals = [
        _skip_pct(t2["main_TANB77_mge_islands"]),
        _skip_pct(t2["main_TANB77_core"]),
        _skip_pct(t2["outgroup_and_sister_mge_islands"]),
    ]
    cat_notes = ["35 C-GGN\nMGE breaks", "Core\nbaseline", "0 C-GGN\nMGE breaks"]
    cat_cols = [PALETTE["vermilion"], PALETTE["teal"], PALETTE["gray_mid"]]
    xk = np.arange(3)
    ax.bar(xk, cat_vals, width=0.56, color=cat_cols)
    for xi, v, nt in zip(xk, cat_vals, cat_notes):
        ax.text(xi, v + 0.9, f"{v:.1f}%\n({nt})", ha="center", va="bottom", fontsize=9.0, color=PALETTE["ink"])
    ax.set_xticks(xk)
    ax.set_xticklabels(cat_lbls, fontsize=9.0)
    ax.set_ylim(0, 32)
    ax.set_ylabel("CGG codons in C-GGN skip context (%)")
    ax.set_title("MGEs adapt to host C-GGN code\n(Fisher p = 6.4e-127 vs outgroups)", fontsize=10.0, pad=10)

    save_figure(fig, str(FIG_DIR / "fig4_mge_firewall_and_adaptation"))


def main() -> None:
    apply_style()
    p1 = load_json("p1_trna_cag465_trmd_audit.json")
    p2 = load_json("p2_trnaseq_rnaseq_audit.json")
    p3 = load_json("p3_frameshift_mechanism_audit.json")
    p4 = load_json("p4_ont_mge_priorart_audit.json")

    make_fig1(p1)
    make_fig2(p2)
    make_fig3(p3)
    make_fig4(p4)
    print("Generated all 4 publication figures for Conjecture #43.")


if __name__ == "__main__":
    main()
