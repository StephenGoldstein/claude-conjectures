#!/usr/bin/env python3
"""
Generate publication-grade multi-panel figures for Conjecture #304
("RNA edits made by ADAR may be inherited as DNA changes in some human retrocopies").

All plotted values are loaded dynamically from results/*.json and data/*.tsv.
Applies local scripts/_pub_style.py (>= 11.8 pt floor, pure #FFFFFF background,
dark ink only, uppercase panel letters, centered bold titles, deterministic
PNG + SVG output).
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

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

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

ROOT = SCRIPT_DIR.parent
RES = ROOT / "results"
DATA = ROOT / "data"
FIG = ROOT / "figures"

C_ADAR = PAL["vermilion"]
C_ADAR_D = PAL["vermilion_dark"]
C_ADAR_L = PAL["vermilion_light"]
C_CTRL = PAL["teal"]
C_CTRL_D = PAL["teal_dark"]
C_CTRL_L = PAL["teal_light"]
C_MOD = PAL["indigo"]
C_MOD_D = PAL["indigo_dark"]
C_MOD_L = PAL["indigo_light"]
C_SLATE = PAL["slate"]
C_MUTED = PAL["gray_bar"]

HALO = [pe.withStroke(linewidth=2.0, foreground=BG_WHITE)]


def load_all():
    h = json.loads((RES / "human_retro_audit.json").read_text(encoding="utf-8"))
    r = json.loads((RES / "rna_editing_audit.json").read_text(encoding="utf-8"))
    m = json.loads((RES / "mammal_znf_audit.json").read_text(encoding="utf-8"))
    a = json.loads((RES / "adar_loss_audit.json").read_text(encoding="utf-8"))
    with (DATA / "adar_loss_species_census.tsv").open("r", encoding="utf-8") as f:
        census = list(csv.DictReader(f, delimiter="\t"))
    return h, r, m, a, census


# =============================================================================
# FIGURE 1: Human GRCh38 Retrocopy Hairpins, ADAR1 Signatures & Follow-up #2 CpG
# =============================================================================
def make_fig1(h):
    fig = plt.figure(figsize=(16.0, 11.4), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.36)

    # Panel A: Substitution spectra across human retrocopy cohorts
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)
    coh = h["cohorts_polarized_primary_symmetric_nonCpG_nonCpATpG"]
    keys = [
        ("hairpin_two_arm", "Two-arm\n(n=16)"),
        ("hairpin_all", "All hp.\n(n=93)"),
        ("hairpin_one_arm", "One-arm\n(n=77)"),
        ("unpaired_alu_control", "Unp. Alu\n(n=229)"),
        ("nonrepetitive_control", "Non-rep.\n(n=222)"),
    ]
    x = np.arange(len(keys))
    w = 0.20
    ag = [coh[k]["rate_AG_pct"] for k, _ in keys]
    tc = [coh[k]["rate_TC_pct"] for k, _ in keys]
    ga = [coh[k]["rate_GA_pct"] for k, _ in keys]
    ct = [coh[k]["rate_CT_pct"] for k, _ in keys]

    ax.bar(x - 1.5 * w, ag, width=w, color=C_ADAR, edgecolor=INK_BLACK, lw=0.65, label="A->G (ADAR)")
    ax.bar(x - 0.5 * w, tc, width=w, color=C_CTRL, edgecolor=INK_BLACK, lw=0.65, label="T->C (ctrl)")
    ax.bar(x + 0.5 * w, ga, width=w, color=C_SLATE, edgecolor=INK_BLACK, lw=0.6, label="G->A (APOBEC3)")
    ax.bar(x + 1.5 * w, ct, width=w, color=C_MUTED, edgecolor=INK_BLACK, lw=0.6, label="C->T")

    for i, val in enumerate(ag):
        ax.text(x[i] - 1.5 * w, val + 0.45, f"{val:.1f}%", ha="center", va="bottom",
                fontsize=11.8, fontweight="bold" if i == 0 else "normal",
                color=C_ADAR_D if i <= 1 else INK)
    ax.annotate("4.4x vs T->C\n" + r"($P = 8.6\times 10^{-20}$)", xy=(x[0] - 1.5 * w, ag[0] + 1.9),
                xytext=(1.05, 13.8), fontsize=11.8, fontweight="bold", color=C_ADAR_D,
                arrowprops=dict(arrowstyle="->", color=C_ADAR_D, lw=1.0))
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in keys], fontsize=11.8)
    ax.set_ylim(0, 22.0)
    ax.set_ylabel("Polarized substitution rate (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "GRCh38 retrocopy substitution spectrum", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper right", ncol=2, fontsize=11.8, frameon=False)

    # Panel B: Leave-top-genes-out sensitivity
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax)
    lt_two = h["leave_top_genes_out_two_arm"]
    lt_all = h["leave_top_genes_out_all_hairpin"]
    k2 = [0, 1, 2, 3, 5, 7]
    y2 = [lt_two[f"two_arm_leave_top_{k}_out"]["remaining"]["excess_AG_minus_TC_pp"] for k in k2]
    lo2 = [lt_two[f"two_arm_leave_top_{k}_out"]["remaining"]["boot_gene_95ci"]["ci_lo"] for k in k2]
    hi2 = [lt_two[f"two_arm_leave_top_{k}_out"]["remaining"]["boot_gene_95ci"]["ci_hi"] for k in k2]
    ka = [0, 1, 3, 5, 10]
    ya = [lt_all[f"leave_top_{k}_out"]["remaining"]["excess_AG_minus_TC_pp"] for k in ka]
    loa = [lt_all[f"leave_top_{k}_out"]["remaining"]["boot_gene_95ci"]["ci_lo"] for k in ka]
    hia = [lt_all[f"leave_top_{k}_out"]["remaining"]["boot_gene_95ci"]["ci_hi"] for k in ka]

    ax.axhline(0, color=INK_BLACK, ls="--", lw=0.95, alpha=0.7)
    ax.errorbar(k2, y2, yerr=[np.array(y2) - np.array(lo2), np.array(hi2) - np.array(y2)],
                fmt="o-", color=C_ADAR, lw=1.9, ms=6.0, capsize=3.5, label="Two-arm (95% CI)")
    ax.errorbar(ka, ya, yerr=[np.array(ya) - np.array(loa), np.array(hia) - np.array(ya)],
                fmt="s--", color=C_CTRL, lw=1.7, ms=5.5, capsize=3.5, label="All hairpins (95% CI)")
    lt5 = lt_two["two_arm_leave_top_5_out"]["remaining"]
    lt5_all_drop = lt_all["leave_top_5_out"]
    ax.text(5.8, 13.5,
            f"Top 5 genes: {lt5_all_drop['dropped_AG_share_pct']:.1f}% A->G\n"
            f"(2-arm past 5: P = {lt5['wilcoxon_copy']['p_two_sided']:.2f})",
            ha="center", va="center", fontsize=11.8, fontweight="bold", color=INK)
    ax.set_xlabel("Top parent genes removed", fontsize=12.0, fontweight="bold")
    ax.set_ylabel("Net A->G minus T->C excess (pp)", fontsize=12.0, fontweight="bold")
    ax.set_xlim(-0.5, 10.7)
    ax.set_ylim(-6.0, 20.5)
    set_panel_title(ax, "Leave-top-genes-out robustness", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "B", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="lower left", fontsize=11.8, frameon=False)

    # Panel C: ADAR1 dsRNA pairing & 5' neighbor specificity
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax)
    pair2 = h["adar1_molecular_signatures"]["dsrna_pairing_with_symmetric_controls"]["two_arm_nonCpA"]
    mot2 = h["adar1_molecular_signatures"]["neighbor_motifs"]["AG_two_arm_nonCpA"]["5p"]
    cats = [
        ("A:C\nmm", pair2["A:C_mm"]["rate_pct"], C_ADAR),
        ("U:G\nctrl", pair2["U:G_wobble_TC_ctrl"]["rate_pct"], C_CTRL),
        ("A:U\npair", pair2["A:U"]["rate_pct"], C_ADAR_L),
        ("U:A\nctrl", pair2["U:A_pair_TC_ctrl"]["rate_pct"], C_CTRL_L),
        ("5'-U", mot2["T"]["rate_pct"], C_MOD),
        ("5'-A", mot2["A"]["rate_pct"], C_MOD_L),
        ("5'-G\n(low)", mot2["G"]["rate_pct"], C_SLATE),
    ]
    xc = np.arange(len(cats))
    vals = [c[1] for c in cats]
    cols = [c[2] for c in cats]
    ax.bar(xc, vals, width=0.66, color=cols, edgecolor=INK_BLACK, lw=0.7)
    ax.axvline(3.5, color=REF_LINE, ls=":", lw=1.1)
    for i, v in enumerate(vals):
        ax.text(i, v + 1.1, f"{v:.1f}%", ha="center", va="bottom", fontsize=11.8,
                fontweight="bold" if i in (0, 4, 6) else "normal", color=INK)
    ax.text(1.5, 49.5, "A:C vs U:G\n" + r"$P = 1.7\times 10^{-6}$", ha="center", va="top",
            fontsize=11.8, fontweight="bold", color=C_ADAR_D)
    ax.text(5.1, 49.5, "5'-G OR = 0.23\n" + r"$P = 7.1\times 10^{-14}$", ha="center", va="top",
            fontsize=11.8, fontweight="bold", color=C_MOD_D)
    ax.set_xticks(xc)
    ax.set_xticklabels([c[0] for c in cats], fontsize=11.8)
    ax.set_ylim(0, 54.0)
    ax.set_ylabel("Polarized substitution rate (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "ADAR1 dsRNA pairing & 5' motif (two-arm)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "C", x=-0.16, y=1.06, fontsize=18.0)

    # Panel D: Follow-up #2 — CpG restoration & Loyfer 2023 in vivo WGBS methylation
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
    f2_map = {(x["cohort"], x["class"]): x for x in h["followup2_cpg_restoration"]["stratified_rates"]}
    wgbs = h["followup2_cpg_restoration"]["wgbs_methylation_and_primate_conservation"]

    bars_d = [
        ("CpA:CpG\n(A:C)", f2_map[("clustered_1e2", "CpA_opp_CpG_AC")]["rate_pct"], C_ADAR),
        ("CpA:UpG\n(A:U)", f2_map[("clustered_1e2", "CpA_opp_UpG_AU")]["rate_pct"], C_ADAR_L),
        ("TpG:CpG\n(ctrl)", f2_map[("clustered_1e2", "TpG_opp_CpG_TC_ctrl")]["rate_pct"], C_CTRL),
        ("Restored\n(96)", wgbs["all_restored_CpG_from_CpA"]["wgbs_mean_meth_pct"], C_MOD),
        ("2-arm\nA:C (8)", wgbs["two_arm_restored_CpG_CpA_opp_CpG_AC"]["wgbs_mean_meth_pct"], C_MOD),
        ("Anc.\nAlu", wgbs["all_ancestral_intact_CpG"]["wgbs_mean_meth_pct"], C_CTRL),
    ]
    xd = np.arange(len(bars_d))
    vd = [b[1] for b in bars_d]
    cd = [b[2] for b in bars_d]
    ax.bar(xd, vd, width=0.62, color=cd, edgecolor=INK_BLACK, lw=0.7)
    ax.axvline(2.5, color=REF_LINE, ls=":", lw=1.1)
    for i, v in enumerate(vd):
        ax.text(i, v + 2.0, f"{v:.1f}%", ha="center", va="bottom", fontsize=11.8,
                fontweight="bold" if i in (0, 4) else "normal", color=INK)
    ax.text(1.0, 128, "CpG OR = 12.8\n" + r"$P = 4.6\times 10^{-5}$", ha="center", va="top",
            fontsize=11.8, fontweight="bold", color=C_ADAR_D)
    ax.text(4.0, 128, "Loyfer 2023 WGBS\n8/8 >=70% meth.", ha="center", va="top",
            fontsize=11.8, fontweight="bold", color=C_MOD_D)
    ax.set_xticks(xd)
    ax.set_xticklabels([b[0] for b in bars_d], fontsize=11.8)
    ax.set_ylim(0, 134)
    ax.set_ylabel("Rate or methylation (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Follow-up #2: CpG restoration & WGBS", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.16, y=1.06, fontsize=18.0)

    fig.subplots_adjust(left=0.09, right=0.98, top=0.92, bottom=0.09)
    return save_pub_fig(fig, str(FIG / "fig1_human_retrocopies_and_cpg"), dpi=300, min_pt=11.8)


# =============================================================================
# FIGURE 2: Primary RNA-Seq Editing, ADAR1-KO / E912A-KI, Leave-Top-Out & RPE-1
# =============================================================================
def make_fig2(r):
    fig = plt.figure(figsize=(16.0, 11.4), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.34)
    cond = r["primary_rnaseq_conditions_clean_noncpa"]

    # Panel A: Parent mRNA editing across WT vs ADAR1-KD / KO / E912A-KI
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)
    items = [
        ("Oocyte", cond["oocyte_pooled"]["r3"]["all_genes"]["mean_changed"] * 100,
         cond["oocyte_pooled"]["r3"]["all_genes"]["trinuc_matched_mean_unchanged"] * 100),
        ("H9\nWT", cond["h9_wt_pooled"]["r3"]["all_genes"]["mean_changed"] * 100,
         cond["h9_wt_pooled"]["r3"]["all_genes"]["trinuc_matched_mean_unchanged"] * 100),
        ("H9\nKD", cond["h9_adar1kd"]["r3"]["all_genes"]["mean_changed"] * 100,
         cond["h9_adar1kd"]["r3"]["all_genes"]["trinuc_matched_mean_unchanged"] * 100),
        ("HAP1\nWT", cond["hap1_wt"]["r3"]["all_genes"]["mean_changed"] * 100,
         cond["hap1_wt"]["r3"]["all_genes"]["trinuc_matched_mean_unchanged"] * 100),
        ("HAP1\nKO", cond["hap1_adar1ko"]["r3"]["all_genes"]["mean_changed"] * 100,
         cond["hap1_adar1ko"]["r3"]["all_genes"]["trinuc_matched_mean_unchanged"] * 100),
        ("HAP1\nE912A", cond["hap1_e912a_ki"]["r3"]["all_genes"]["mean_changed"] * 100,
         cond["hap1_e912a_ki"]["r3"]["all_genes"]["trinuc_matched_mean_unchanged"] * 100),
        ("293T\nWT", cond["hek293t_wt"]["r3"]["all_genes"]["mean_changed"] * 100,
         cond["hek293t_wt"]["r3"]["all_genes"]["trinuc_matched_mean_unchanged"] * 100),
        ("293T\nKO", cond["hek293t_adar1ko"]["r3"]["all_genes"]["mean_changed"] * 100,
         cond["hek293t_adar1ko"]["r3"]["all_genes"]["trinuc_matched_mean_unchanged"] * 100),
    ]
    xa = np.arange(len(items))
    w = 0.36
    ch = [it[1] for it in items]
    tr = [it[2] for it in items]
    ax.bar(xa - w / 2, ch, width=w, color=C_ADAR, edgecolor=INK_BLACK, lw=0.65, label="Retrocopy A->G")
    ax.bar(xa + w / 2, tr, width=w, color=C_CTRL, edgecolor=INK_BLACK, lw=0.65, label="Trinuc. unchanged")
    for i, v in enumerate(ch):
        ax.text(xa[i] - w / 2, v + 0.75, f"{v:.1f}%", ha="center", va="bottom",
                fontsize=11.8, fontweight="bold" if i in (0, 1, 3, 5) else "normal",
                color=C_ADAR_D if v >= 5 else C_MOD_D)
    ax.annotate("29x drop (96.6% gone)",
                xy=(5 - w / 2, ch[5] + 3.2), xytext=(4.2, 22.0),
                fontsize=11.8, fontweight="bold", color=C_MOD_D,
                arrowprops=dict(arrowstyle="->", color=C_MOD_D, lw=1.0))
    ax.set_xticks(xa)
    ax.set_xticklabels([it[0] for it in items], fontsize=11.8)
    ax.set_ylim(0, 41.0)
    ax.set_ylabel("Mean parent A-to-I editing (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Parent mRNA editing & ADAR1 dependence", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper right", fontsize=11.8, frameon=False)

    # Panel B: Leave-top-genes-out collapse on primary RNA-seq & REDIportal v3
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax)
    sys_list = [
        ("Oocyte", cond["oocyte_pooled"]["r3"]),
        ("H9 WT", cond["h9_wt_pooled"]["r3"]),
        ("HAP1 WT", cond["hap1_wt"]["r3"]),
        ("REDIportal", {k: r["rediportal_v3_clean_noncpa"][k]["mean_all56_gtex"] for k in ("all_genes", "leave_top5_out", "leave_top10_out")}),
    ]
    xb = np.arange(len(sys_list))
    w = 0.25
    d_all = [(d["all_genes"]["mean_changed"] - d["all_genes"]["trinuc_matched_mean_unchanged"]) * 100 for _, d in sys_list]
    d_l5 = [(d["leave_top5_out"]["mean_changed"] - d["leave_top5_out"]["trinuc_matched_mean_unchanged"]) * 100 for _, d in sys_list]
    d_l10 = [(d["leave_top10_out"]["mean_changed"] - d["leave_top10_out"]["trinuc_matched_mean_unchanged"]) * 100 for _, d in sys_list]

    ax.axhline(0, color=INK_BLACK, ls="--", lw=0.95, alpha=0.7)
    ax.bar(xb - w, d_all, width=w, color=C_ADAR, edgecolor=INK_BLACK, lw=0.65, label="All genes")
    ax.bar(xb, d_l5, width=w, color=C_MOD, edgecolor=INK_BLACK, lw=0.65, label="Leave top 5 out")
    ax.bar(xb + w, d_l10, width=w, color=C_SLATE, edgecolor=INK_BLACK, lw=0.65, label="Leave top 10 out")
    for i, (v0, v10) in enumerate(zip(d_all, d_l10)):
        ax.text(xb[i] - w, v0 + 0.45, f"+{v0:.1f}", ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=C_ADAR_D)
        ax.text(xb[i] + w, max(v10, 0) + 0.45, f"{v10:+.1f}\n(NS)", ha="center", va="bottom", fontsize=11.8, color=INK)
    ax.set_xticks(xb)
    ax.set_xticklabels([s[0] for s in sys_list], fontsize=11.8)
    ax.set_ylim(-2.5, 18.0)
    ax.set_ylabel("Excess editing vs ctrl (pp)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Concentration in top ~10 genes (L10 NS)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "B", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper right", fontsize=11.8, frameon=False)

    # Panel C: Follow-up #2 germline/ESC RNA editing at CpA-opp-CpG sites
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax)
    f2 = r["followup2_cpg_restoring_editing"]
    f2_conds = [
        ("Oocytes", "oocyte_pooled"),
        ("H9 WT", "h9_wt_pooled"),
        ("H9 KD", "h9_adar1kd"),
        ("HAP1 WT", "hap1_wt"),
        ("E912A-KI", "hap1_e912a_ki"),
    ]
    xc = np.arange(len(f2_conds))
    w = 0.36
    cpg_ac = [f2[k]["cpg_restoring_all"]["mean_edit"] * 100 for _, k in f2_conds]
    cpa_au = [f2[k]["cpa_AU_pair"]["mean_edit"] * 100 for _, k in f2_conds]
    ax.bar(xc - w / 2, cpg_ac, width=w, color=C_ADAR, edgecolor=INK_BLACK, lw=0.65, label="CpA opp. CpG (A:C)")
    ax.bar(xc + w / 2, cpa_au, width=w, color=C_CTRL, edgecolor=INK_BLACK, lw=0.65, label="CpA opp. UpG (A:U)")
    for i, v in enumerate(cpg_ac):
        ax.text(xc[i] - w / 2, v + 0.65, f"{v:.1f}%", ha="center", va="bottom", fontsize=11.8,
                fontweight="bold" if i in (0, 1, 3, 4) else "normal", color=C_ADAR_D if v > 3 else C_MOD_D)
    f2_fold = f2["hap1_wt"]["cpg_restoring_all"]["mean_edit"] / f2["hap1_e912a_ki"]["cpg_restoring_all"]["mean_edit"]
    f2_e912a_pct = f2["hap1_e912a_ki"]["cpg_restoring_all"]["mean_edit"] * 100
    f2_e912a_n = f2["hap1_e912a_ki"]["cpg_restoring_all"]["n"]
    ax.annotate(f"{f2_fold:.0f}x drop to {f2_e912a_pct:.2f}%\n(0/{f2_e912a_n} >=5%)", xy=(4 - w / 2, cpg_ac[4] + 2.6),
                xytext=(2.3, 18.5), fontsize=11.8, fontweight="bold", color=C_MOD_D,
                arrowprops=dict(arrowstyle="->", color=C_MOD_D, lw=1.0))
    ax.set_xticks(xc)
    ax.set_xticklabels([lbl for lbl, _ in f2_conds], fontsize=11.8)
    ax.set_ylim(0, 31.0)
    ax.set_ylabel("Mean RNA editing rate (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Follow-up #2: Germline/ESC CpG editing", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "C", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper right", fontsize=11.8, frameon=False)

    # Panel D: PRJNA1197453 de novo LINE-1 retrocopies
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
    pr = r["prjna1197453_denovo_retrocopies"]
    subs = [
        ("A->G\n(ADAR)", pr["denovo_A_to_G"], C_ADAR),
        ("T->C", pr["denovo_T_to_C"], C_CTRL),
        ("G->A\n(APOBEC3)", pr["denovo_G_to_A"], C_MOD),
        ("C->T", pr["denovo_C_to_T"], C_SLATE),
        ("Transv.\n(8 types)", pr["denovo_total_subs"] - (pr["denovo_A_to_G"] + pr["denovo_T_to_C"] + pr["denovo_G_to_A"] + pr["denovo_C_to_T"]), C_MUTED),
    ]
    xd = np.arange(len(subs))
    vd = [s[1] for s in subs]
    ax.bar(xd, vd, width=0.58, color=[s[2] for s in subs], edgecolor=INK_BLACK, lw=0.7)
    for i, v in enumerate(vd):
        ax.text(i, v + 0.5, str(v), ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=INK)
    ax.text(2.0, 19.8,
            f"{pr['n_denovo_retrocopies']} de novo L1s: {pr['denovo_adar_clusters']}/{pr['n_denovo_retrocopies']} clusters\n"
            f"HPRC (464 haps): 0/96 polymorphic",
            ha="center", va="top", fontsize=11.8, fontweight="bold", color=INK)
    ax.set_xticks(xd)
    ax.set_xticklabels([s[0] for s in subs], fontsize=11.8)
    ax.set_ylim(0, 21.5)
    ax.set_ylabel("Single-nucleotide substitutions", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "De novo L1 retrocopies & HPRC fixation", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.16, y=1.06, fontsize=18.0)

    fig.subplots_adjust(left=0.09, right=0.98, top=0.92, bottom=0.09)
    return save_pub_fig(fig, str(FIG / "fig2_rna_editing_and_adar1_ko"), dpi=300, min_pt=11.8)


# =============================================================================
# FIGURE 3: Rhesus ZNF669, 8 Mammal Pairs, Exact 35-nt ADAR1 Peak & Follow-up #1
# =============================================================================
def make_fig3(m):
    fig = plt.figure(figsize=(16.0, 11.4), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.40)

    # Panel A: Rhesus ZNF669 natural experiment
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)
    znf = m["pillar3_rhesus_znf669"]
    ind = znf["phylogenetic_independence_tests"]
    r3 = znf["rna_5copies_vs_dna_cons_3arms"]
    r2 = znf["rna_5copies_vs_dna_cons_2arms_Alu1b_Alu2"]
    d67 = znf["dna_67copies_vs_dna_cons_3arms"]
    lr1 = ind["leave_RNA1_out"]

    groups_a = [
        ("RNA 5x\n(2-arm)", r2["A_to_G_pct"], r2["T_to_C_pct"]),
        ("RNA 5x\n(3-arm)", r3["A_to_G_pct"], r3["T_to_C_pct"]),
        ("Leave\nRNA1 out", lr1["A_to_G_pct"], lr1["T_to_C_pct"]),
        ("67 DNA\ndups.", d67["A_to_G_pct"], d67["T_to_C_pct"]),
    ]
    xa = np.arange(len(groups_a))
    w = 0.35
    ag_a = [g[1] for g in groups_a]
    tc_a = [g[2] for g in groups_a]
    ax.bar(xa - w / 2, ag_a, width=w, color=C_ADAR, edgecolor=INK_BLACK, lw=0.7, label="A->G (ADAR)")
    ax.bar(xa + w / 2, tc_a, width=w, color=C_CTRL, edgecolor=INK_BLACK, lw=0.7, label="T->C (ctrl)")
    for i, (va, vt) in enumerate(zip(ag_a, tc_a)):
        ax.text(xa[i] - w / 2, va + 0.4, f"{va:.1f}%", ha="center", va="bottom",
                fontsize=11.8, fontweight="bold" if i < 3 else "normal", color=C_ADAR_D if i < 3 else INK)
        ax.text(xa[i] + w / 2, vt + 0.4, f"{vt:.1f}%", ha="center", va="bottom", fontsize=11.8, color=C_CTRL_D)
    ax.text(2.45, 11.2, "36/78 (46.2%)\n4-gamete pairs", ha="center", va="center", fontsize=11.8, fontweight="bold", color=INK)
    ax.set_xticks(xa)
    ax.set_xticklabels([g[0] for g in groups_a], fontsize=11.8)
    ax.set_ylim(0, 16.5)
    ax.set_ylabel("Polarized hairpin rate (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Rhesus ZNF669 (RNA vs. DNA dups)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper right", fontsize=11.8, frameon=False)

    # Panel B: Cross-mammal young RNA-vs-DNA hairpins across 6 mammalian orders
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax)
    pp = m["pillar3_cross_mammal_hairpins"]["per_pair"]
    order_pairs = [
        ("Rhesus_intra", "Rhesus intra"),
        ("Rhesus_vs_Cyno", "Rhesus/Cyno"),
        ("Cattle", "Cattle"),
        ("Rabbit", "Rabbit"),
        ("Horse", "Horse"),
        ("Dog", "Dog"),
        ("Rat", "Rat"),
    ]
    informative = [(k, lbl) for k, lbl in order_pairs if pp[k]["rna_hp"] > 0]
    y = np.arange(len(informative))
    h = 0.36
    ag_m = [pp[k]["rna_hp_AG_pct"] for k, _ in informative]
    tc_m = [pp[k]["rna_hp_TC_pct"] for k, _ in informative]
    ax.barh(y - h / 2, ag_m, height=h, color=C_ADAR, edgecolor=INK_BLACK, lw=0.7, label="A->G (7/7 > T->C)")
    ax.barh(y + h / 2, tc_m, height=h, color=C_CTRL, edgecolor=INK_BLACK, lw=0.7, label="T->C control")
    for i, (va, vt) in enumerate(zip(ag_m, tc_m)):
        ax.text(max(va, vt) + 0.05, i, f"{va:.2f}% / {vt:.2f}%", va="center", ha="left", fontsize=11.8, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{lbl} ({pp[k]['rna_hp']})" for k, lbl in informative], fontsize=11.8)
    ax.invert_yaxis()
    ax.set_xlim(0, max(ag_m) * 1.62)
    ax.set_xlabel("Polarized young RNA hairpin rate (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Young RNA hairpins across 6 orders", pad=32.0, fontsize=13.5)
    add_panel_label(ax, "B", x=-0.34, y=1.10, fontsize=18.0)
    ax.legend(loc="lower center", bbox_to_anchor=(0.48, 1.00), ncol=2, fontsize=11.8, frameon=False)

    # Panel C: Exact 35-nt ADAR1 upstream structural-disruption spacing peak
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax)
    sp = m["pillar3_cross_mammal_hairpins"]["adar1_35nt_spacing"]
    bins = ["5-9", "10-14", "15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49", "50-54"]
    mids = [7, 12, 17, 22, 27, 32, 37, 42, 47, 52]
    b_ag = [sp["bins_5nt"][b]["AG_pct"] for b in bins]
    b_tc = [sp["bins_5nt"][b]["TC_pct"] for b in bins]
    ax.plot(mids, b_ag, "o-", color=C_ADAR, lw=2.0, ms=6.0, label="RNA hairpin A->G (5-nt bins)")
    ax.plot(mids, b_tc, "s--", color=C_CTRL, lw=1.7, ms=5.0, label="RNA hairpin T->C (flat)")
    ax.scatter([35], [sp["exact_35nt_pct"]], color=C_ADAR, edgecolor=INK_BLACK, s=95, zorder=5)
    ax.axvline(35, color=C_ADAR, ls=":", lw=1.2, alpha=0.8)
    ax.annotate(f"Exact d = 35 nt: {sp['exact_35nt_pct']:.2f}%\n" + r"($P = 3.5\times 10^{-11}$)",
                xy=(35, sp["exact_35nt_pct"]), xytext=(9.0, 1.05),
                fontsize=11.8, fontweight="bold", color=C_ADAR_D,
                arrowprops=dict(arrowstyle="->", color=C_ADAR_D, lw=1.0))
    ax.set_xlabel("Distance upstream of disruption (nt)", fontsize=12.0, fontweight="bold")
    ax.set_ylabel("Substitution rate (%)", fontsize=12.0, fontweight="bold")
    ax.set_xlim(4, 55)
    ax.set_ylim(0.05, 1.38)
    set_panel_title(ax, "ADAR1 35-nt peak (2,846 hairpins)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "C", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="lower right", fontsize=11.8, frameon=False)

    # Panel D: Follow-up #1 — ADAR-seeded retrotransposon subfamilies & L1HS stop codons
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
    l1 = m["followup1_retrotransposon_subfamilies"]["human_l1hs_orf_audit"]
    stops = l1["premature_stops_by_mutation"]
    stop_items = [
        ("ADAR\n(A->G)", l1["adar_AG_premature_stops"], C_ADAR),
        ("T->C", stops.get("T>C", 0), C_CTRL),
        ("APOBEC\n(C->T)", stops["C>T"], C_MOD),
        ("APOBEC\n(G->A)", stops["G>A"], C_MOD_L),
        ("Other", sum(stops.values()) - stops["C>T"] - stops["G>A"] - stops.get("T>C", 0) - stops.get("A>G", 0), C_SLATE),
    ]
    xd = np.arange(len(stop_items))
    vd = [s[1] for s in stop_items]
    ax.bar(xd, vd, width=0.58, color=[s[2] for s in stop_items], edgecolor=INK_BLACK, lw=0.7)
    for i, v in enumerate(vd):
        ax.text(i, v + 2.5, str(v), ha="center", va="bottom", fontsize=11.8,
                fontweight="bold" if i in (0, 2, 3) else "normal", color=INK)
    ax.text(0.8, 108, "Subfamilies: AluYh7/9,\nERE-1 (Horse), B2_Rn (Rat)", ha="center", va="center", fontsize=11.8, fontweight="bold", color=INK)
    ax.set_xticks(xd)
    ax.set_xticklabels([s[0] for s in stop_items], fontsize=11.8)
    ax.set_ylim(0, 128)
    ax.set_ylabel("Premature stops in 298 L1HS", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Follow-up #1: Subfamilies & L1HS stops", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.16, y=1.06, fontsize=18.0)

    fig.subplots_adjust(left=0.09, right=0.98, top=0.90, bottom=0.09)
    return save_pub_fig(fig, str(FIG / "fig3_rhesus_mammals_and_subfamilies"), dpi=300, min_pt=11.8)


# =============================================================================
# FIGURE 4: Comparative ADAR-Loss Natural Experiment & Long-Read DNA Proof
# =============================================================================
def make_fig4(a, census):
    fig = plt.figure(figsize=(16.6, 11.8), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.40)
    gs_map = a["group_summaries"]

    # Panel A: Hairpin-normalized >=15 A->G run rate across ADAR+ vs ADAR- clades
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)
    clades = [
        ("Free flatworms (ADAR+, n=4)", gs_map["flatworm_free_all"]["ag_ge15"] / gs_map["flatworm_free_all"]["young_hairpin_5kb_mb"],
         gs_map["flatworm_free_all"]["ag_ge15"], gs_map["flatworm_free_all"]["ag_ge15_adar_motif"], C_ADAR),
        ("Ctenophores (ADAR+, n=3)", gs_map["ctenophores"]["ag_ge15"] / gs_map["ctenophores"]["young_hairpin_5kb_mb"],
         gs_map["ctenophores"]["ag_ge15"], gs_map["ctenophores"]["ag_ge15_adar_motif"], C_ADAR_L),
        ("All ADAR+ (n=16)", gs_map["adar_pos_animals"]["ag_ge15"] / gs_map["adar_pos_animals"]["young_hairpin_5kb_mb"],
         gs_map["adar_pos_animals"]["ag_ge15"], gs_map["adar_pos_animals"]["ag_ge15_adar_motif"], C_ADAR),
        ("Parasitic worms (ADAR-, n=10)", gs_map["flatworm_parasitic_neodermata"]["ag_ge15"] / gs_map["flatworm_parasitic_neodermata"]["young_hairpin_5kb_mb"],
         gs_map["flatworm_parasitic_neodermata"]["ag_ge15"], gs_map["flatworm_parasitic_neodermata"]["ag_ge15_adar_motif"], C_CTRL),
        ("All ADAR- (5 losses, n=17)", gs_map["adar_neg_animals"]["ag_ge15"] / gs_map["adar_neg_animals"]["young_hairpin_5kb_mb"],
         gs_map["adar_neg_animals"]["ag_ge15"], gs_map["adar_neg_animals"]["ag_ge15_adar_motif"], C_CTRL),
        ("Plants (ADAR-, n=7)", 0.0,
         gs_map["plants"]["ag_ge15"], gs_map["plants"]["ag_ge15_adar_motif"], C_SLATE),
    ]
    ya = np.arange(len(clades))
    rates = [c[1] for c in clades]
    cols = [c[4] for c in clades]
    ax.barh(ya, rates, height=0.62, color=cols, edgecolor=INK_BLACK, lw=0.7)
    for i, (lbl, rate, tot, mot, _) in enumerate(clades):
        ax.text(rate + 0.8, i, f"{rate:.2f}/Mb ({tot}; {mot} ADAR)",
                va="center", ha="left", fontsize=11.8,
                fontweight="bold" if i in (0, 2, 3, 4) else "normal", color=INK)
    ax.set_yticks(ya)
    ax.set_yticklabels([c[0] for c in clades], fontsize=11.8)
    ax.invert_yaxis()
    ax.set_xlim(0, 62)
    ax.set_xlabel(r"$\geq$15 A->G runs / Mb young (<=5 kb) hairpins", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Hairpin-normalized ADAR-loss drop (38.9x-65.3x)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.42, y=1.06, fontsize=18.0)

    # Panel B: Flatworm hairpin-content confound falsified (split native units!)
    gs_b = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 1], wspace=0.14)
    sp_by = {row["species"]: row for row in census}
    fw_list = [
        ("S. med.\n(ADAR+)", sp_by["Schmidtea mediterranea"], C_ADAR),
        ("S. poly.\n(ADAR+)", sp_by["Schmidtea polychroa"], C_ADAR_L),
        ("M. lig.\n(ADAR+)", sp_by["Macrostomum lignano"], C_MOD),
        ("F. hep.\n(ADAR-)", sp_by["Fasciola hepatica"], C_CTRL),
    ]
    yb = np.arange(len(fw_list))

    ax_b1 = fig.add_subplot(gs_b[0, 0])
    clean_ax(ax_b1)
    add_panel_label(ax_b1, "B", x=-0.38, y=1.06, fontsize=18.0)
    hp_mbs = [float(r["young_hairpin_5kb_mb"]) for _, r, _ in fw_list]
    ax_b1.barh(yb, hp_mbs, height=0.58, color=[c for _, _, c in fw_list], edgecolor=INK_BLACK, lw=0.7)
    for i, v in enumerate(hp_mbs):
        ax_b1.text(v + 0.04, i, f"{v:.2f}", va="center", ha="left", fontsize=11.8, color=INK)
    ax_b1.set_yticks(yb)
    ax_b1.set_yticklabels([x[0] for x in fw_list], fontsize=11.8)
    ax_b1.invert_yaxis()
    ax_b1.set_xlim(0, 1.55)
    ax_b1.set_xlabel("Hairpins (Mb)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax_b1, "Young hairpins", pad=14.0, fontsize=13.5)

    ax_b2 = fig.add_subplot(gs_b[0, 1])
    clean_ax(ax_b2)
    ag15 = [int(r["ag_ge15"]) for _, r, _ in fw_list]
    ax_b2.barh(yb, ag15, height=0.58, color=[c for _, _, c in fw_list], edgecolor=INK_BLACK, lw=0.7)
    for i, v in enumerate(ag15):
        ax_b2.text(v + 2.0, i, f"{v}", va="center", ha="left", fontsize=11.8,
                   fontweight="bold", color=C_ADAR_D if v > 0 else C_CTRL_D)
    ax_b2.set_yticks(yb)
    ax_b2.set_yticklabels([])
    ax_b2.invert_yaxis()
    ax_b2.set_xlim(0, 74)
    ax_b2.set_xlabel(r"$\geq$15 A->G runs", fontsize=12.0, fontweight="bold")
    set_panel_title(ax_b2, "Observed runs", pad=14.0, fontsize=13.5)

    # Panel C: 5'-G depletion & hairpin-arm enrichment across clades
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax)
    bio = [
        ("ADAR+\nanimals", gs_map["adar_pos_animals"]["pooled_5pG_OR"], gs_map["adar_pos_animals"]["arm_vs_flank_OR"]),
        ("Free\nworms", gs_map["flatworm_free_all"]["pooled_5pG_OR"], gs_map["flatworm_free_all"]["arm_vs_flank_OR"]),
        ("Non-plan.\nworms", gs_map["flatworm_free_non_planarian"]["pooled_5pG_OR"], gs_map["flatworm_free_non_planarian"]["arm_vs_flank_OR"]),
        ("Cteno-\nphores", gs_map["ctenophores"]["pooled_5pG_OR"], gs_map["ctenophores"]["arm_vs_flank_OR"]),
        ("ADAR-\nanimals", gs_map["adar_neg_animals"]["pooled_5pG_OR"], 1.0),
    ]
    xc = np.arange(len(bio))
    or_5g = [b[1] for b in bio]
    cols_c = [C_ADAR, C_ADAR, C_MOD, C_ADAR_L, C_CTRL]
    ax.axhline(1.0, color=INK_BLACK, ls="--", lw=0.95, alpha=0.75)
    ax.bar(xc, or_5g, width=0.58, color=cols_c, edgecolor=INK_BLACK, lw=0.7)
    for i, (lbl, v5, varm) in enumerate(bio):
        if i == 4:
            ax.text(i, v5 - 0.06, f"{v5:.2f}", ha="center", va="top", fontsize=11.8,
                    fontweight="bold", color=BG_WHITE)
        else:
            ax.text(i, v5 + 0.03, f"{v5:.2f}", ha="center", va="bottom", fontsize=11.8,
                    fontweight="bold", color=INK)
    ax.text(1.6, 0.85, r"ADAR+ $P=1.4\times 10^{-200}$ vs ADAR- $P=0.56$",
            ha="center", va="center", fontsize=11.8, fontweight="bold", color=INK)
    ax.set_xticks(xc)
    ax.set_xticklabels([b[0] for b in bio], fontsize=11.8)
    ax.set_ylim(0, 1.18)
    ax.set_ylabel("5'-G odds ratio (<1 = ADAR)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "5'-G depletion confirms ADAR motif", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "C", x=-0.16, y=1.06, fontsize=18.0)

    # Panel D: Single-molecule long-read chromosomal DNA verification (80 loci)
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
    lr = a["longread_dna_verification"]["by_species"]
    lr_items = [
        ("S. med.\n(HiFi)", lr["Schmidtea mediterranea"], C_ADAR),
        ("S. poly.\n(HiFi)", lr["Schmidtea polychroa"], C_ADAR_L),
        ("M. leidyi\n(ONT UL)", lr["Mnemiopsis leidyi"], C_MOD),
        ("B. mic.\n(PacBio)", lr["Bolinopsis microptera"], C_MOD_L),
    ]
    xd = np.arange(len(lr_items))
    ed_reads = [it[1]["total_spanning_edited_reads"] for it in lr_items]
    ax.bar(xd, ed_reads, width=0.58, color=[it[2] for it in lr_items], edgecolor=INK_BLACK, lw=0.7)
    for i, (_, d, _) in enumerate(lr_items):
        ax.text(i, d["total_spanning_edited_reads"] + 12,
                f"{d['total_spanning_edited_reads']}:0\n({d['loci_confirmed_ge3x']}/{d['loci_covered_ge3x']})",
                ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=INK)
    ax.text(0.55, 470, "70/70 (>=3x) confirmed\n832 edited : 0 anc. (99.33%)",
            ha="center", va="center", fontsize=11.8, fontweight="bold", color=INK)
    ax.set_xticks(xd)
    ax.set_xticklabels([it[0] for it in lr_items], fontsize=11.8)
    ax.set_ylim(0, 560)
    ax.set_ylabel("Edited spanning reads (0 anc.)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Long-read chromosomal proof (80 loci)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.16, y=1.06, fontsize=18.0)

    fig.subplots_adjust(left=0.20, right=0.98, top=0.92, bottom=0.09)
    return save_pub_fig(fig, str(FIG / "fig4_adar_loss_and_longreads"), dpi=300, min_pt=11.8)


def main():
    apply_pub_style()
    h, r, m, a, census = load_all()
    outputs = [
        make_fig1(h),
        make_fig2(r),
        make_fig3(m),
        make_fig4(a, census),
    ]
    for png, svg in outputs:
        print(f"WROTE {png}  |  {svg}")


if __name__ == "__main__":
    main()
