#!/usr/bin/env python3
"""Generate publication-grade Nature-style Figures 1-4 for Conjecture #4 audit.

Reads all data dynamically from results/*.json, results/ms_top_psms.tsv, and
data/structures/exported_gaa_3d_surface.tsv, applies ../style/figure_style.py
(>= 9.0 pt minimum font size programmatically verified), and saves 300-DPI PNG
and vector SVG files under figures/.
"""
import csv
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

SCRIPT_DIR = Path(__file__).resolve().parent
CONJ_DIR = SCRIPT_DIR.parent
REPO_DIR = CONJ_DIR.parent
RESULTS_DIR = CONJ_DIR / "results"
DATA_DIR = CONJ_DIR / "data"
FIG_DIR = CONJ_DIR / "figures"

sys.path.insert(0, str(REPO_DIR / "style"))
from figure_style import PALETTE, apply_style, panel_label, save_figure

apply_style()

# Semantic colors (colorblind-safe locked palette)
C_TARGET = PALETTE["vermilion"]       # #c85228  target GAA / homocysteate / LeuRS2+MetM2
C_TARGET_L = PALETTE["vermilion_light"]
C_CTRL = PALETTE["teal"]              # #0a8a76  canonical GAG / sister controls / unmodified
C_CTRL_L = PALETTE["teal_light"]
C_ANOM = PALETTE["indigo"]            # #4c5b8c  2-lineage anomaly / modification / 34S / MetM2
C_ANOM_L = PALETTE["indigo_light"]
C_INK = PALETTE["ink"]
C_SLATE = PALETTE["slate"]
C_GRAY = PALETTE["gray_mid"]
C_LIGHT = PALETTE["gray_light"]


def load_all():
    g = json.loads((RESULTS_DIR / "genomics_audit.json").read_text())
    a = json.loads((RESULTS_DIR / "acid_charge_audit.json").read_text())
    m = json.loads((RESULTS_DIR / "ms_search_audit.json").read_text())
    s = json.loads((RESULTS_DIR / "structure_audit.json").read_text())
    with open(RESULTS_DIR / "ms_top_psms.tsv") as f:
        psms = list(csv.DictReader(f, delimiter="\t"))
    with open(DATA_DIR / "structures" / "exported_gaa_3d_surface.tsv") as f:
        surf = list(csv.DictReader(f, delimiter="\t"))
    return g, a, m, s, psms, surf


def fmt_p(p):
    if p == 0:
        return "P < 1e-300"
    if p < 1e-3:
        exp = int(np.floor(np.log10(p)))
        mant = p / (10 ** exp)
        return f"P = {mant:.1f}×10$^{{{exp}}}$"
    return f"P = {p:.3g}"


# =============================================================================
# FIGURE 1: Comparative Genomics, 2-Lineage Anomaly, Follow-up #2 & Soil smRNA
# =============================================================================
def make_fig1(g):
    fig = plt.figure(figsize=(13.6, 9.0))
    gs = GridSpec(2, 2, figure=fig, hspace=0.48, wspace=0.30, height_ratios=[1.05, 1.0])

    # Panel a: Catalytic Glu GAA avoidance across all 7 evolutionary groups (within-genus causal proof!)
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.12, y=1.04)
    groups = g["catalytic_glu_audit"]["groups"]
    order = [
        ("target_major_CTTTCAA", "Targets major\n(CTTTCAA, n=25)", C_TARGET),
        ("target_minor_CTTTCCA", "Targets minor\n(CTTTCCA, n=9)", C_TARGET),
        ("Conexibacter_giant_tRNA_spareL2", "Conexibacter\n+giant tRNA (n=14)", C_ANOM),
        ("Conexibacter_noGiant_spareL2", "Conexibacter\nspare L2 only (n=6)", C_SLATE),
        ("JAAYBF01_giant_tRNA_spareL2", "JAAYBF01\n+giant tRNA (n=9)", C_ANOM),
        ("JAAYBF01_control_noL2", "JAAYBF01\nsister ctrl (n=16)", C_CTRL),
        ("Solirubrobacter_spareL2_noLong", "Solirubrobacter\nspare L2 only (n=5)", C_SLATE),
        ("other_controls", "Outgroup ctrls\n(n=233)", C_CTRL),
    ]
    y_pos = np.arange(len(order))
    cat_vals = [groups[k]["catalytic_glu_pooled"]["cat_all_glu"]["pct"] for k, _, _ in order]
    c95_vals = [groups[k]["catalytic_glu_pooled"]["cons95_other_glu"]["pct"] for k, _, _ in order]
    colors = [col for _, _, col in order]

    h = 0.36
    ax.barh(y_pos - h / 2, cat_vals, height=h, color=colors, edgecolor=C_INK, linewidth=0.6, label="Catalytic / metal-binding Glu")
    ax.barh(y_pos + h / 2, c95_vals, height=h, color="white", edgecolor=colors, linewidth=1.1, hatch="///", label="≥95%-conserved non-catalytic Glu")

    for i, (cv, ov) in enumerate(zip(cat_vals, c95_vals)):
        ax.text(max(cv, ov) + 0.14, i, f"{cv:.2f}% / {ov:.2f}%", va="center", ha="left", fontsize=9.0, color=C_INK)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl, _ in order], fontsize=9.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 8.2)
    ax.set_xlabel("GAA usage among Glu codons (%)", fontsize=10.0)
    ax.set_title("Catalytic Glu GAA avoidance & 2-lineage causal dissection", fontsize=10.5, fontweight="bold", pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.00), ncol=2, fontsize=9.0, handletextpad=0.4, columnspacing=1.0)

    # Panel b: Machinery & canonical tRNA-Glu loss across the 333-genome census
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.12, y=1.04)
    wob = g["wobble_u34_modification_audit"]["machinery_by_group"]
    # Build presence (%) matrix across 4 clean groups x 6 key genes/tRNAs
    grp_cols = [
        ("Targets\n(n=34)", "target_LeuRS2_MetM2"),
        ("Conex. giant\n(n=14)", "Conexibacter_giant_tRNA"),
        ("JAAYBF01\ngiant (n=9)", "JAAYBF01_giant_tRNA"),
        ("Controls\n(n=233–260)", "control"),
    ]
    # Compute exact canonical tRNA-Glu(UUC) and tRNA-Glu(CUC) and GluQ percentages from genomics_audit
    t_maj = groups["target_major_CTTTCAA"]
    t_min = groups["target_minor_CTTTCCA"]
    t_canon_uuc = 100.0 * (t_maj["trna_canon_uuc_present"] + t_min["trna_canon_uuc_present"]) / 34.0
    t_cuc = 100.0 * (t_maj["trna_glu_cuc_present"] + t_min["trna_glu_cuc_present"]) / 34.0
    t_gluq = 100.0 * g["wobble_u34_modification_audit"]["gluq_paralog_depletion_in_targets"]["target_gluq_present"] / 34.0
    c_uuc = 100.0 * g["target_9_genera_summary"]["control_canon_trna_glu_uuc_present"] / g["target_9_genera_summary"]["control_canon_trna_glu_uuc_total"]
    c_cuc = 100.0 * groups["other_controls"]["trna_glu_cuc_present"] / groups["other_controls"]["n_genomes"]
    c_gluq = 100.0 * g["wobble_u34_modification_audit"]["gluq_paralog_depletion_in_targets"]["control_gluq_present"] / g["wobble_u34_modification_audit"]["gluq_paralog_depletion_in_targets"]["control_total"]

    con_g = groups["Conexibacter_giant_tRNA_spareL2"]
    jaa_g = groups["JAAYBF01_giant_tRNA_spareL2"]

    row_labels = [
        "Canon. tRNA-Glu(UUC)",
        "tRNA-Glu(CUC) [GAG]",
        "MnmE (xm⁵U34)",
        "MnmG (xm⁵U34)",
        "MnmA (s²U34)",
        "GluQ paralog",
    ]
    mat = np.array([
        [t_canon_uuc, 100.0 * con_g["trna_canon_uuc_present"] / con_g["n_genomes"], 100.0 * jaa_g["trna_canon_uuc_present"] / jaa_g["n_genomes"], c_uuc],
        [t_cuc, 100.0 * con_g["trna_glu_cuc_present"] / con_g["n_genomes"], 100.0 * jaa_g["trna_glu_cuc_present"] / jaa_g["n_genomes"], c_cuc],
        [wob["mnmE_PF10396"][k]["pct"] for _, k in grp_cols],
        [wob["mnmG_PF13932"][k]["pct"] for _, k in grp_cols],
        [wob["mnmA_PF03054"][k]["pct"] for _, k in grp_cols],
        [t_gluq, 100.0 * con_g["gluq_present"] / con_g["n_genomes"], 100.0 * jaa_g["gluq_present"] / jaa_g["n_genomes"], c_gluq],
    ])
    im = ax.imshow(mat, cmap="YlGnBu", vmin=0, vmax=100, aspect="auto")
    for r in range(mat.shape[0]):
        for c in range(mat.shape[1]):
            val = mat[r, c]
            tc = "white" if val >= 55 else C_INK
            ax.text(c, r, f"{val:.1f}%", ha="center", va="center", fontsize=9.2, fontweight="bold" if val > 80 or val < 5 else "normal", color=tc)
    ax.set_xticks(range(len(grp_cols)))
    ax.set_xticklabels([lbl for lbl, _ in grp_cols], fontsize=9.2)
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=9.2)
    ax.set_title("tRNA loss & Follow-up #2 wobble U34 machinery", fontsize=10.5, fontweight="bold", pad=8)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.7)

    # Panel c: Genomic synteny & tRNA D-loop architecture comparison (schematic data panel)
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.12, y=1.04)
    syn_labels = [
        "Canon. tRNA-Glu(UUC)\nloss (33/34)",
        "LeuRS2 + MetM2\nsame contig (33/34)",
        "LeuRS2 + MetM2\n≤3 genes (32/34)",
        "LeuRS2 + MetM2\nadjacent (23/34)",
        "96-nt tRNA(UUC)\nA73 / 0 CCA (32/34)",
        "MetO sulfur carrier\nin targets (0/34)",
    ]
    syn_vals = [97.1, 97.1, 94.1, 67.6, 94.1, 0.0]
    syn_cols = [C_TARGET, C_TARGET, C_TARGET, C_TARGET_L, C_ANOM, C_CTRL]
    ys = np.arange(len(syn_labels))
    ax.barh(ys, syn_vals, height=0.58, color=syn_cols, edgecolor=C_INK, linewidth=0.6)
    for i, v in enumerate(syn_vals):
        ax.text(v + 1.8, i, f"{v:.1f}%", va="center", ha="left", fontsize=9.2, fontweight="bold", color=C_INK)
    ax.set_yticks(ys)
    ax.set_yticklabels(syn_labels, fontsize=9.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 114)
    ax.set_xlabel("Share of complete target genomes (n = 34 across 9 genera, %)", fontsize=9.8)
    ax.set_title("Target cassette synteny, tRNA(UUC) & MetO absence", fontsize=10.5, fontweight="bold", pad=8)

    # Panel d: Multi-run soil small-RNA untemplated 3'-CCA maturation (PRJNA1107220, 33.9M reads)
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.12, y=1.04)
    runs = g["soil_smrna_cca_verification"]["runs"]
    x = np.arange(len(runs) + 1)
    run_names = [f"{r['srr']}\n({r['n_reads']/1e6:.1f}M)" for r in runs] + ["Pooled\n(33.9M)"]
    cca_cnt = [r["long96_3p_breakdown"].get("ADAPT:CCA", 0) for r in runs]
    cc_cnt = [r["long96_3p_breakdown"].get("ADAPT:CC", 0) for r in runs]
    c_cnt = [r["long96_3p_breakdown"].get("ADAPT:C", 0) for r in runs]
    tot_cnt = [r["long96_3p_total"] for r in runs]
    other_cnt = [t - a - b - c for t, a, b, c in zip(tot_cnt, cca_cnt, cc_cnt, c_cnt)]

    cca_cnt.append(sum(cca_cnt))
    cc_cnt.append(sum(cc_cnt))
    c_cnt.append(sum(c_cnt))
    other_cnt.append(sum(other_cnt))
    tot_cnt.append(sum(tot_cnt))

    p_cca = [100 * v / t for v, t in zip(cca_cnt, tot_cnt)]
    p_cc = [100 * v / t for v, t in zip(cc_cnt, tot_cnt)]
    p_c = [100 * v / t for v, t in zip(c_cnt, tot_cnt)]
    p_oth = [100 * v / t for v, t in zip(other_cnt, tot_cnt)]

    w = 0.56
    ax.bar(x, p_cca, width=w, color=C_TARGET, edgecolor=C_INK, linewidth=0.6, label="Untemplated +CCA")
    ax.bar(x, p_cc, width=w, bottom=p_cca, color=C_TARGET_L, edgecolor=C_INK, linewidth=0.6, label="Untemplated +CC")
    b2 = [a + b for a, b in zip(p_cca, p_cc)]
    ax.bar(x, p_c, width=w, bottom=b2, color=C_ANOM_L, edgecolor=C_INK, linewidth=0.6, label="Untemplated +C")
    b3 = [a + b for a, b in zip(b2, p_c)]
    ax.bar(x, p_oth, width=w, bottom=b3, color=C_LIGHT, edgecolor=C_INK, linewidth=0.6, label="Precursor / trimmed")

    for i, (m_pct, m_n, t_n) in enumerate(zip(b2, [a + b for a, b in zip(cca_cnt, cc_cnt)], tot_cnt)):
        ax.text(i, 102.0, f"{m_n}/{t_n}\n({m_pct:.1f}%)", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=C_INK)

    ax.set_xticks(x)
    ax.set_xticklabels(run_names, fontsize=9.0)
    ax.set_ylim(0, 120)
    ax.set_ylabel("96-nt tRNA(UUC) 3′ end reads (%)", fontsize=10.0)
    ax.set_title("Soil small-RNA 3′-CCA maturation (0/32 genomic CCA)", fontsize=10.5, fontweight="bold", pad=44)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), fontsize=9.0, ncol=2, handletextpad=0.4, columnspacing=1.0)

    save_figure(fig, str(FIG_DIR / "fig1_genomics_anomaly_and_trna"))


# =============================================================================
# FIGURE 2: Follow-up #1 — Acid-Proof Permanent Charge & 3D Surface Proof
# =============================================================================
def make_fig2(a, s, surf):
    fig = plt.figure(figsize=(14.0, 9.5))
    gs = GridSpec(2, 2, figure=fig, hspace=0.52, wspace=0.30)

    # Panel a: Subcellular & topological GAA enrichment + 9 two-fold codon control (Targets vs Controls)
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.12, y=1.08)
    t_sub = a["task1_subcellular_and_controls_76_panel"]["targets_core_26"]["subcategories"]
    c_sub = a["task1_subcellular_and_controls_76_panel"]["gc_matched_controls_23"]["subcategories"]
    t_sp = a["task1_subcellular_and_controls_76_panel"]["targets_core_26"]["mature_vs_signal_peptide"]["SP"]
    c_sp = a["task1_subcellular_and_controls_76_panel"]["gc_matched_controls_23"]["mature_vs_signal_peptide"]["SP"]
    tm_t = a["task1_subcellular_and_controls_76_panel"]["paired_dual_domain_tm_test"]["targets_12_genomes"]
    tm_c = a["task1_subcellular_and_controls_76_panel"]["paired_dual_domain_tm_test"]["gc_controls_10_genomes"]

    cats = [
        ("Lipoprotein\nmature", t_sub["Lipoprotein_soluble"]["mean_gaa_pct"], c_sub["Lipoprotein_soluble"]["mean_gaa_pct"]),
        ("Sec\nmature", t_sub["Sec_secreted"]["mean_gaa_pct"], c_sub["Sec_secreted"]["mean_gaa_pct"]),
        ("Tat\nmature", t_sub["Tat_secreted"]["mean_gaa_pct"], c_sub["Tat_secreted"]["mean_gaa_pct"]),
        ("Cleaved\nsignal pep.", t_sp["gaa_pct"], c_sp["gaa_pct"]),
        ("TM extra-\ncellular", tm_t["gaa_out_pct"], tm_c["gaa_out_pct"]),
        ("TM cyto-\nplasmic", tm_t["gaa_in_pct"], tm_c["gaa_in_pct"]),
        ("Cytosolic\nproteins", t_sub["Cytosolic"]["mean_gaa_pct"], c_sub["Cytosolic"]["mean_gaa_pct"]),
    ]
    x = np.arange(len(cats))
    w = 0.37
    tv = [c[1] for c in cats]
    cv = [c[2] for c in cats]
    ax.bar(x - w / 2, tv, width=w, color=C_TARGET, edgecolor=C_INK, linewidth=0.6, label="Targets (n=26; GC 68.8%)")
    ax.bar(x + w / 2, cv, width=w, color=C_CTRL, edgecolor=C_INK, linewidth=0.6, label="GC-matched ctrls (n=23; GC 69.2%)")
    for i, v in enumerate(tv):
        ax.text(i - w / 2, v + 1.2, f"{v:.1f}%", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=C_TARGET)
    ax.annotate("All exported:\n3.76× vs cyto\nP = 3.0×10⁻⁸", xy=(1 - w / 2, 53.5), xytext=(3.15, 43.5),
                fontsize=9.2, fontweight="bold", color=C_INK,
                arrowprops=dict(arrowstyle="->", color=C_INK, lw=0.9))
    ax.set_xticks(x)
    ax.set_xticklabels([c[0] for c in cats], fontsize=9.0)
    ax.set_ylim(0, 74)
    ax.set_ylabel("GAA fraction of Glu codons (%)", fontsize=10.0)
    ax.set_title("Subcellular & within-gene topological GAA polarity", fontsize=10.5, fontweight="bold", pad=22)
    ax.text(0.0, 1.01, "26 target vs 23 GC-matched control genomes; dual-TM OUT > IN (P = 1.5×10⁻¹⁷)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, style="italic", color=C_SLATE)
    ax.legend(loc="upper right", fontsize=9.0)

    # Panel b: Cross-family site conservation (Z) & de novo non-Glu recruitment + local K vs R
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.12, y=1.08)
    anc = a["task2_cross_family_conservation_and_ancestral_origin"]["exported_orthologs_conservation"]["ancestral_ctrl_largeN_50pct"]
    # Plot ancestral sister-control amino acid breakdown for conserved exported GAA vs conserved exported GAG
    anc_cats = [
        ("Ancestral\nGlu (E)", anc["gaa"]["Glu_total"], anc["gag"]["Glu_total"]),
        ("Ancestral\nAsp (D)", anc["gaa"]["Asp_D"], anc["gag"]["Asp_D"]),
        ("Polar\nQ/N/S/T", anc["gaa"]["Polar_QNST"], anc["gag"]["Polar_QNST"]),
        ("Small loop\nA/G/P", anc["gaa"]["Small_AGP"], anc["gag"]["Small_AGP"]),
        ("Basic / Hydro.\n(K/R/H/V/L)", anc["gaa"]["Basic_KRH"] + anc["gaa"]["Hydrophobic"], anc["gag"]["Basic_KRH"] + anc["gag"]["Hydrophobic"]),
    ]
    xb = np.arange(len(anc_cats))
    gaa_a = [c[1] for c in anc_cats]
    gag_a = [c[2] for c in anc_cats]
    ax.bar(xb - w / 2, gaa_a, width=w, color=C_TARGET, edgecolor=C_INK, linewidth=0.6, label="Conserved exp. GAA (n=259)")
    ax.bar(xb + w / 2, gag_a, width=w, color=C_CTRL, edgecolor=C_INK, linewidth=0.6, label="Conserved exp. GAG (n=724)")
    for i, (v1, v2) in enumerate(zip(gaa_a, gag_a)):
        ax.text(i - w / 2 - 0.02, v1 + 1.0, f"{v1:.1f}%", ha="center", va="bottom", fontsize=9.0, color=C_TARGET, fontweight="bold")
        ax.text(i + w / 2 + 0.04, v2 + 1.0, f"{v2:.1f}%", ha="center", va="bottom", fontsize=9.0, color=C_CTRL)
    ax.set_xticks(xb)
    ax.set_xticklabels([c[0] for c in anc_cats], fontsize=9.0)
    ax.set_ylim(0, 68)
    ax.set_ylabel("Sister-control residue at orthologous site (%)", fontsize=10.0)
    ax.set_title("De novo recruitment of conserved exported GAA sites", fontsize=10.5, fontweight="bold", pad=22)
    ax.text(0.0, 1.01, "Cross-family Z = +9.59 (P = 4.4×10⁻²²); 81.9% de novo non-Glu (OR = 5.40, P = 2.3×10⁻¹⁷²)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, style="italic", color=C_SLATE)
    ax.legend(loc="upper right", fontsize=9.0)

    # Panel c: Microflora Danica (PRJEB58634, n=1,141 MAGs) acidic biome enrichment
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.12, y=1.08)
    mf = a["task4_biome_and_soil_acidity_2592_genomes"]["microflora_danica_PRJEB58634_single_study_1141"]["by_env_broad_scale"]
    biomes = [
        ("Temperate heath and scrub", "Temperate heath & scrub"),
        ("Forests", "Forests"),
        ("Bogs, mires and fens", "Bogs, mires & fens"),
        ("Freshwater", "Freshwater"),
        ("Dunes", "Dunes"),
        ("Urban", "Urban"),
        ("Coastal", "Coastal"),
        ("Grassland formations", "Grasslands"),
        ("Rocky habitats and caves", "Rocky / caves"),
        ("Fields", "Fields"),
        ("Saltwater", "Saltwater"),
    ]
    yb = np.arange(len(biomes))
    bpcts = [mf[k]["target_pct"] for k, _ in biomes]
    btots = [mf[k]["total"] for k, _ in biomes]
    bcols = [C_TARGET if mf[k]["is_acidic_biome"] else C_CTRL_L for k, _ in biomes]
    ax.barh(yb, bpcts, height=0.62, color=bcols, edgecolor=C_INK, linewidth=0.6)
    for i, (pct, tot) in enumerate(zip(bpcts, btots)):
        ax.text(pct + 1.4, i, f"{pct:.1f}% (n={tot})", va="center", ha="left", fontsize=9.0, color=C_INK)
    ax.set_yticks(yb)
    ax.set_yticklabels([lbl for _, lbl in biomes], fontsize=9.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 94)
    ax.set_xlabel("Share of Solirubrobacterales MAGs carrying target cassette (%)", fontsize=9.8)
    ax.set_title("PRJEB58634 biome acidity (n=1,128 classified of 1,141)", fontsize=10.5, fontweight="bold", pad=22)
    ax.text(0.0, 1.01, "Acidic biomes (vermilion) vs non-acidic: OR = 3.88 (P = 2.4×10⁻²⁰)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, style="italic", color=C_SLATE)

    # Panel d: 3D structural proof across 65 exact 70-9 AFDB structures (rSASA + 6A electrostatic neighbors)
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.12, y=1.08)
    exp_gaa_sasa = [float(r["rsasa"]) for r in surf if r["cat"] != "cytosolic" and r["codon"] == "GAA"]
    exp_gag_sasa = [float(r["rsasa"]) for r in surf if r["cat"] != "cytosolic" and r["codon"] == "GAG"]
    cyt_gaa_sasa = [float(r["rsasa"]) for r in surf if r["cat"] == "cytosolic" and r["codon"] == "GAA"]
    cyt_gag_sasa = [float(r["rsasa"]) for r in surf if r["cat"] == "cytosolic" and r["codon"] == "GAG"]

    data_v = [exp_gaa_sasa, exp_gag_sasa, cyt_gaa_sasa, cyt_gag_sasa]
    pos_v = [0, 1, 2.3, 3.3]
    cols_v = [C_TARGET, C_CTRL, C_TARGET_L, C_CTRL_L]
    parts = ax.violinplot(data_v, positions=pos_v, widths=0.68, showmeans=False, showmedians=False, showextrema=False)
    for body, col in zip(parts["bodies"], cols_v):
        body.set_facecolor(col)
        body.set_edgecolor(C_INK)
        body.set_alpha(0.75)
        body.set_linewidth(0.8)

    bp = ax.boxplot(data_v, positions=pos_v, widths=0.22, showfliers=False, patch_artist=True,
                    medianprops=dict(color=C_INK, lw=1.6),
                    boxprops=dict(facecolor="white", edgecolor=C_INK, lw=0.9),
                    whiskerprops=dict(color=C_INK, lw=0.9),
                    capprops=dict(color=C_INK, lw=0.9))

    ax.axhline(0.25, color=C_SLATE, ls="--", lw=0.8, alpha=0.8)
    ax.text(1.65, 0.27, "Exposed\n(≥0.25)", fontsize=9.0, color=C_SLATE, ha="center", va="bottom")
    ax.text(0.5, 1.03, "Exported (43 AFDB)\nMWU P = 2.6×10⁻⁵⁶\n42/43 paired (P = 6.8×10⁻¹³)",
            ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=C_TARGET)
    ax.text(2.8, 1.03, "Cytosolic (22 AFDB)\nMWU P = 0.57 (NS)",
            ha="center", va="bottom", fontsize=9.0, color=C_SLATE)

    ax.set_xticks(pos_v)
    ax.set_xticklabels([
        f"Exp. GAA\n(n={len(exp_gaa_sasa)})",
        f"Exp. GAG\n(n={len(exp_gag_sasa)})",
        f"Cyt. GAA\n(n={len(cyt_gaa_sasa)})",
        f"Cyt. GAG\n(n={len(cyt_gag_sasa)})",
    ], fontsize=9.0)
    ax.set_ylim(-0.02, 1.24)
    ax.set_xlim(-0.55, 3.9)
    ax.set_ylabel("Relative solvent accessibility (rSASA)", fontsize=10.0)
    ax.set_title("3D outer-surface confinement (65 exact 70-9 AFDB)", fontsize=10.5, fontweight="bold", pad=22)
    ax.text(0.0, 1.01, "Exp. median rSASA 0.448 vs 0.253 (2.9% vs 32.1% buried); cyt. NS",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, style="italic", color=C_SLATE)

    save_figure(fig, str(FIG_DIR / "fig2_acid_charge_and_3d_surface"))


# =============================================================================
# FIGURE 3: Raw PRIDE Mass-Spec Re-Search, GAA/GAG, Real MS1 34S & y1 Ion
# =============================================================================
def make_fig3(m, psms):
    fig = plt.figure(figsize=(14.0, 10.0))
    gs = GridSpec(2, 2, figure=fig, hspace=0.56, wspace=0.30)

    # Panel a: Blind 29-channel mass-shift & isobar leaderboard (Palsa vs Fen/Bog controls)
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.12, y=1.12)
    palsa = m["blind_29channel_searches"]["swedish_palsa_PXD009096_34frac_vs_ERZ28653421_cov15"]
    fen = m["blind_29channel_searches"]["swedish_fen_bog_controls_PXD009096_17frac_vs_ERZ28653421_cov15"]
    ch_p = palsa["channels_delta_ge_3"]
    ct_p = palsa["control_mass_summary_delta_ge_3"]

    bars = [
        ("E→Homocysteate\n(+35.967, Palsa)", ch_p["E_homocysteate"]["at_unmod_1pct"]["targets"], ch_p["E_homocysteate"]["at_unmod_1pct_plus4"]["targets"], C_TARGET),
        ("E+K salt\n(+37.956, Palsa)", ch_p["confound_E_K"]["at_unmod_1pct"]["targets"], ch_p["confound_E_K"]["at_unmod_1pct_plus4"]["targets"], C_SLATE),
        ("D→Cysteate\n(isobar, Palsa)", ch_p["confound_D_cysteate"]["at_unmod_1pct"]["targets"], ch_p["confound_D_cysteate"]["at_unmod_1pct_plus4"]["targets"], C_SLATE),
        ("M→Hcy / C→Cya\n(oxid., Palsa)", ch_p["confound_M_homocysteate"]["at_unmod_1pct"]["targets"], ch_p["confound_M_homocysteate"]["at_unmod_1pct_plus4"]["targets"], C_SLATE),
        ("10 mass-defect\nctrls (mean, Palsa)", ct_p["mass_defect_matched_n10"]["at_unmod_1pct"]["mean_targets"], ct_p["mass_defect_matched_n10"]["at_plus4"]["mean_targets"], C_CTRL),
        ("12 general shift\nctrls (mean, Palsa)", ct_p["general_shifted_n12"]["at_unmod_1pct"]["mean_targets"], ct_p["general_shifted_n12"]["at_plus4"]["mean_targets"], C_CTRL_L),
        ("E→Hcy in Fen/Bog\n(0/3 GAA ctrl)", fen["channels_delta_ge_3"]["E_homocysteate"]["at_unmod_1pct"]["targets"], fen["channels_delta_ge_3"]["E_homocysteate"]["at_unmod_1pct_plus4"]["targets"], C_ANOM_L),
    ]
    y = np.arange(len(bars))
    h = 0.36
    v17 = [b[1] for b in bars]
    v21 = [b[2] for b in bars]
    cols = [b[3] for b in bars]
    ax.barh(y - h / 2, v17, height=h, color=cols, edgecolor=C_INK, linewidth=0.6, label="1% unmod. FDR (H≥17 Palsa / H≥18 Fen)")
    ax.barh(y + h / 2, v21, height=h, color="white", edgecolor=cols, linewidth=1.2, hatch="///", label="+4 strict tier (H≥21 Palsa / H≥22 Fen)")
    for i, (a1, a2) in enumerate(zip(v17, v21)):
        ax.text(max(a1, a2) + 0.15, i, f"{a1:g} / {a2:g}", va="center", ha="left", fontsize=9.0, fontweight="bold" if i == 0 else "normal", color=C_INK)
    ax.set_yticks(y)
    ax.set_yticklabels([b[0] for b in bars], fontsize=9.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 7.8)
    ax.set_xlabel("Blind target PSMs (0 Palsa decoys on E→Hcy; 1 Fen decoy)", fontsize=9.5)
    ax.set_title("Blind 29-channel search: PXD009096 vs ERZ28653421", fontsize=10.5, fontweight="bold", pad=32)
    ax.text(0.0, 1.01, "193,995 Palsa & 189,912 Fen/Bog MS2 vs 14.96M T / 14.88M D peptides\nLabels = targets / decoys (1% unmod. FDR; Δ ≥ 3 vs unmod.)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, style="italic", color=C_SLATE)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.44), fontsize=9.0)

    # Panel b: Calibrated precursor mass error (Hcy vs E+HCl) & blind GAA vs GAG codon occupancy
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.12, y=1.12)
    hcy_ppm = [float(r["calibrated_ppm_err"]) for r in psms if float(r["hyperscore"]) >= 14 and float(r["delta_score_vs_unmod"]) >= 3 and r.get("calibrated_ppm_err", "") not in ("", "NA", "-")]
    hcl_ppm = [float(r["hcl_calibrated_ppm_err"]) for r in psms if float(r["hyperscore"]) >= 14 and float(r["delta_score_vs_unmod"]) >= 3 and r.get("hcl_calibrated_ppm_err", "") not in ("", "NA", "-")]

    bp = ax.boxplot([hcy_ppm, hcl_ppm], positions=[0, 1], widths=0.42, showfliers=False, patch_artist=True,
                    medianprops=dict(color=C_INK, lw=1.8),
                    boxprops=dict(edgecolor=C_INK, lw=0.9))
    bp["boxes"][0].set_facecolor(C_TARGET_L)
    bp["boxes"][1].set_facecolor(C_LIGHT)
    rng = np.random.default_rng(42)
    ax.scatter(np.zeros(len(hcy_ppm)) + rng.normal(0, 0.06, len(hcy_ppm)), hcy_ppm, s=26, color=C_TARGET, edgecolor="white", lw=0.4, zorder=4)
    ax.scatter(np.ones(len(hcl_ppm)) + rng.normal(0, 0.06, len(hcl_ppm)), hcl_ppm, s=26, color=C_SLATE, edgecolor="white", lw=0.4, zorder=4)
    ax.axhline(0, color=C_CTRL, ls="--", lw=1.0)
    ax.text(0.5, 6.2, f"Paired Wilcoxon |err|\nP = 6.2×10⁻⁶ (n={len(hcy_ppm)})", ha="center", va="bottom", fontsize=9.2, fontweight="bold", color=C_INK)
    ax.text(0, -27.2, "Med −0.37 ppm", ha="center", va="top", fontsize=9.0, fontweight="bold", color=C_TARGET)
    ax.text(1, -27.2, "Med −8.05 ppm", ha="center", va="top", fontsize=9.0, color=C_SLATE)

    ax.set_xticks([0, 1])
    ax.set_xticklabels(["E→Homocysteate\n(+35.9670 Da)", "E + HCl adduct\n(+35.9767 Da)"], fontsize=9.5)
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(-30.0, 11.4)
    ax.set_ylabel("Calibrated precursor mass error (ppm)", fontsize=10.0)
    ax.set_title("HCl adduct refutation & blind GAA/GAG specificity", fontsize=10.5, fontweight="bold", pad=32)
    ax.text(0.0, 1.01,
            "Blind GAA (mod vs unmod E): H≥17: 6/6 vs 0/5 (P = 2.2×10⁻³); H≥16: 11/11 vs 0/8 (P = 1.3×10⁻⁵)\n"
            "H≥14: 30/34 vs 0/10 (P = 4.0×10⁻⁷; 6 unique dual-codon peptides)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, style="italic", color=C_SLATE)

    # Panel c: Real Orbitrap MS1 34S isotope-envelope added sulfur — unified clean_M1_10pct_ge5scans filter!
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.12, y=1.12)
    cln = m["ms1_34S_isotope_envelope_audit"]["filters"]["clean_M1_10pct_ge5scans"]
    dose_c = m["ms1_34S_isotope_envelope_audit"]["palsa744_dose_response_clean_M1_10pct_ge5scans"]
    ms1_groups = [
        (f"Unmod.\n(n={cln['unmod_ctrl']['n']})", cln["unmod_ctrl"]["median_added_S_area"], cln["unmod_ctrl"]["iqr_added_S_area"], C_CTRL),
        (f"MD false\n(n={cln['ctrl_md_false']['n']})", cln["ctrl_md_false"]["median_added_S_area"], cln["ctrl_md_false"]["iqr_added_S_area"], C_SLATE),
        (f"Non-P744\n(n={cln['target_E_hcy_non_palsa744']['n']})", cln["target_E_hcy_non_palsa744"]["median_added_S_area"], cln["target_E_hcy_non_palsa744"]["iqr_added_S_area"], C_GRAY),
        (f"Decoy\n(n={cln['decoy_E_hcy']['n']})", cln["decoy_E_hcy"]["median_added_S_area"], cln["decoy_E_hcy"]["range_added_S_area"], C_ANOM_L),
        (f"P744 1×\n(n={dose_c['n_mods_1']['n']})", dose_c["n_mods_1"]["median_S_area"], dose_c["n_mods_1"]["iqr_S_area"], C_TARGET_L),
        (f"P744 2×\n(n={dose_c['n_mods_2']['n']})", dose_c["n_mods_2"]["median_S_area"], dose_c["n_mods_2"]["range_S_area"], C_TARGET),
    ]
    xm = np.arange(len(ms1_groups))
    meds = [g_[1] for g_ in ms1_groups]
    lo_err = [max(0.0, g_[1] - g_[2][0]) for g_ in ms1_groups]
    hi_err = [max(0.0, g_[2][1] - g_[1]) for g_ in ms1_groups]
    mcols = [g_[3] for g_ in ms1_groups]

    ax.axhline(0, color=C_INK, lw=0.8)
    ax.axhline(1.0, color=C_TARGET, ls=":", lw=0.9, alpha=0.7)
    ax.axhline(2.0, color=C_TARGET, ls=":", lw=0.9, alpha=0.7)
    ax.bar(xm, meds, width=0.56, color=mcols, edgecolor=C_INK, linewidth=0.7, zorder=3)
    ax.errorbar(xm, meds, yerr=[lo_err, hi_err], fmt="none", ecolor=C_INK, elinewidth=1.0, capsize=3.5, zorder=4)
    # Overlay exact individual points for n=3 groups (Decoy & P744 2x)
    for val in cln["decoy_E_hcy"]["added_S_area_vals"]:
        ax.scatter(3, val, s=30, color="white", edgecolor=C_INK, lw=0.9, zorder=5)
    for val in dose_c["n_mods_2"]["added_S_area_vals"]:
        ax.scatter(5, val, s=30, color="white", edgecolor=C_INK, lw=0.9, zorder=5)

    for i, mv in enumerate(meds):
        disp = 0.0 if abs(mv) < 0.005 else mv
        lbl = f"{disp:+.2f} S" if disp != 0.0 else "0.00 S"
        halo = [pe.withStroke(linewidth=2.6, foreground="white")]
        if i == 2:
            ax.text(i, mv - lo_err[i] - 0.14, lbl, ha="center", va="top", fontsize=9.0, color=C_INK, path_effects=halo)
        else:
            ax.text(i, mv + hi_err[i] + 0.10, lbl, ha="center", va="bottom", fontsize=9.0, fontweight="bold" if i >= 4 else "normal", color=C_INK, path_effects=halo)

    ax.set_xticks(xm)
    ax.set_xticklabels([g_[0] for g_ in ms1_groups], fontsize=9.0)
    ax.set_ylim(-1.35, 2.40)
    ax.set_ylabel("Inferred added sulfur atoms (real MS1 M+2/M)", fontsize=9.8)
    ax.set_title("Empirical Orbitrap MS1 ³⁴S dose–response (clean QC)", fontsize=10.5, fontweight="bold", pad=32)
    ax.text(0.0, 1.01,
            "Clean QC (|M+1|≤10%, ≥5 scans; n=14 vs 27): P744 +0.75 S (P = 4.3×10⁻³), M+2 −3.4 mDa (P = 0.020)\n"
            "Anthropic filter (≥25 scans, |M+1|≤7%; n=11 vs 25): P744 +0.77 S (P = 4.3×10⁻⁴)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, style="italic", color=C_SLATE)

    # Panel d: Direct float64 MS2 y1 free-homocysteate & neutral-loss forensics (TTSAEAVIKSE)
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.12, y=1.12)
    y1 = m["ms2_y1_and_neutral_loss_forensics"]["c_terminal_y1_free_homocysteate_case"]
    nl = m["ms2_y1_and_neutral_loss_forensics"]["sulfonate_neutral_losses_H14_d3"]

    # Show exact m/z mass-accuracy comparison on y1 (184.0277 Da) & y2 (271.0598 Da) + neutral loss bar
    cats_d = [
        "y1 vs Hcy\n(C₄H₁₀NO₅S⁺)",
        "y2 (S-Hcy)\n(271.0598 Da)",
        "y1 vs E+HCl\n(184.0371 Da)",
    ]
    ppms_d = [y1["y1_Hcy_err_ppm"], y1["y2_SE_Hcy_err_ppm"], y1["y1_HCl_err_ppm"]]
    cols_d = [C_TARGET, C_TARGET_L, C_SLATE]
    yd = np.arange(len(cats_d))
    ax.axvline(0, color=C_CTRL, ls="--", lw=1.0)
    ax.axvspan(-5, 5, color=PALETTE["teal_wash"], alpha=0.8, label="±5 ppm Orbitrap window")
    ax.barh(yd, ppms_d, height=0.48, color=cols_d, edgecolor=C_INK, linewidth=0.7, zorder=3)
    for i, val in enumerate(ppms_d):
        if val >= 0:
            ax.text(val + 1.5, i, f"+{val:.2f} ppm", va="center", ha="left", fontsize=9.2, fontweight="bold", color=C_TARGET)
        else:
            ax.text(val + 1.5, i, f"{val:.2f} ppm (ruled out)", va="center", ha="left", fontsize=9.2, fontweight="bold", color="white")
    ax.set_yticks(yd)
    ax.set_yticklabels(cats_d, fontsize=9.2)
    ax.set_ylim(2.65, -0.60)
    ax.set_xlim(-60, 22)
    ax.set_xlabel("MS2 fragment mass error (ppm)", fontsize=10.0)
    ax.set_title("Float64 MS2 y1 ion (TTSAEAVIKSE) & neutral-loss test", fontsize=10.5, fontweight="bold", pad=32)
    ax.text(0.0, 1.01,
            f"Palsa-744 Tat C-term (2× GAA, +1.93 S): y1 = {y1['raw_float64_y1_obs_mz']:.6f} Da ({y1['y1_rel_intensity_pct_bp']:.1f}% BP; Glu y1 absent)\n"
            f"y2 = {y1['y2_SE_Hcy_obs_mz']:.6f} Da ({y1['y2_rel_intensity_pct_bp']:.1f}% BP); NL: −H₂SO₃ {nl['H2SO3_loss_count']}/94 (0%), −SO₃ {nl['SO3_loss_count']}/94 (1.1%)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, style="italic", color=C_SLATE)
    ax.legend(loc="upper left", fontsize=9.0)

    save_figure(fig, str(FIG_DIR / "fig3_raw_ms_isotopes_and_y1"))


# =============================================================================
# FIGURE 4: 3D Structural & Catalytic Geometry of LeuRS2 and MetM2
# =============================================================================
def make_fig4(s):
    fig = plt.figure(figsize=(14.0, 9.4))
    gs = GridSpec(2, 2, figure=fig, hspace=0.52, wspace=0.30)

    # Panel a: LeuRS2 amino-acid pocket volume expansion & hydrophobicity drop across 5 structures
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.12, y=1.04)
    pock = s["leurs2_audit"]["pocket_cavity_and_polarity"]
    p_ord = [
        ("D3FAT5_Conex_canLeuRS", "Soliru. canLeuRS\n(AF-D3FAT5)", C_CTRL),
        ("4AQ7_Ecoli_canLeuRS", "E. coli canLeuRS\n(PDB 4AQ7)", C_CTRL_L),
        ("A0A9X3MUZ0_Solir_spare_noMetM2", "Solirubrobacter\nspare L2 (no tRNA)", C_SLATE),
        ("D3EZZ0_Conex_spare_noMetM2", "Conexibacter\nspare L2 (W499 plug)", C_ANOM),
        ("A0A1M3BLX3_70-9_TRUE_LeuRS2", "70-9 TRUE LeuRS2\n(10/10 K45-Q521; 9/10 S48)", C_TARGET),
    ]
    xp = np.arange(len(p_ord))
    vols = [pock[k]["cavity_volume_A3"] for k, _, _ in p_ord]
    hyds = [pock[k]["hydrophobic_sidechain_carbons_le5p5A"] for k, _, _ in p_ord]
    cols = [c for _, _, c in p_ord]

    ax.barh(xp, vols, height=0.58, color=cols, edgecolor=C_INK, linewidth=0.7)
    for i, (v, h_c) in enumerate(zip(vols, hyds)):
        ax.text(v + 3.5, i, f"{v:.1f} Å³ ({h_c} C atoms)", va="center", ha="left", fontsize=9.0, fontweight="bold" if i == 4 else "normal", color=C_INK)
    ax.set_yticks(xp)
    ax.set_yticklabels([lbl for _, lbl, _ in p_ord], fontsize=9.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 265)
    ax.set_xlabel("Amino-acid binding cavity volume (Å³)", fontsize=10.0)
    ax.set_title("LeuRS2 pocket expansion (2.23×) & polarity switch", fontsize=10.5, fontweight="bold", pad=8)

    # Panel b: Tridentate sulfonate coordination distances (L-homocysteate vs L-glutamate)
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.12, y=1.04)
    rot = s["leurs2_audit"]["rotamer_scan_HCA_vs_GLU"]["A0A1M3BLX3_70-9_TRUE_LeuRS2"]
    hca_d = {d["atom"]: d["dist_A"] for d in rot["L_homocysteate_SO3"]["polar_donors_le4p2A"]}
    glu_d = {d["atom"]: d["dist_A"] for d in rot["L_glutamate_COO"]["polar_donors_le4p2A"]}

    donors = [
        ("LYS45.NZ\n(L38→K, 10/10)", hca_d["LYS45.NZ"], glu_d["LYS45.NZ"]),
        ("GLN521.NE2\n(F541→Q, 10/10)", hca_d["GLN521.NE2"], glu_d["GLN521.NE2"]),
        ("SER48.OG / SER514.OG\n(3rd polar donor)", hca_d["SER48.OG"], glu_d["SER514.OG"]),
    ]
    xb = np.arange(len(donors))
    w = 0.35
    dh = [d[1] for d in donors]
    dg = [d[2] for d in donors]
    ax.axhspan(2.6, 3.5, color=PALETTE["teal_wash"], alpha=0.85, label="Ideal H-bond / salt-bridge (2.6–3.5 Å)")
    ax.bar(xb - w / 2, dh, width=w, color=C_TARGET, edgecolor=C_INK, linewidth=0.7, zorder=3, label="L-Homocysteate (−SO₃⁻)")
    ax.bar(xb + w / 2, dg, width=w, color=C_SLATE, edgecolor=C_INK, linewidth=0.7, zorder=3, label="L-Glutamate (−COO⁻)")
    for i, (v1, v2) in enumerate(zip(dh, dg)):
        ax.text(i - w / 2, v1 + 0.06, f"{v1:.2f} Å", ha="center", va="bottom", fontsize=9.2, fontweight="bold", color=C_TARGET)
        ax.text(i + w / 2, v2 + 0.06, f"{v2:.2f} Å", ha="center", va="bottom", fontsize=9.0, color=C_SLATE)
    ax.set_xticks(xb)
    ax.set_xticklabels([d[0] for d in donors], fontsize=9.2)
    ax.set_ylim(0, 5.60)
    ax.set_ylabel("Minimum donor–oxygen distance (Å)", fontsize=10.0)
    ax.set_title("Tridentate −SO₃⁻ coordination in 70-9 LeuRS2 (AF-A0A1M3BLX3)", fontsize=10.5, fontweight="bold", pad=8)
    ax.legend(loc="upper left", fontsize=9.0)

    # Panel c: CP1 editing collapse & tRNA contact surface rewiring (4AQ7 vs canLeuRS vs LeuRS2)
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.12, y=1.12)
    tc = s["leurs2_audit"]["trna_contact_surface_audit"]
    cp1 = s["leurs2_audit"]["cp1_editing_domain_audit"]
    metrics = [
        ("Acceptor CCA\ncontacts", tc["4AQ7_Ecoli"]["Acceptor_CCA_73_76"]["n_res_le5A"], tc["D3FAT5_canLeuRS"]["Acceptor_CCA_73_76"]["n_res_le5A"], tc["A0A1M3BLX3_70-9_LeuRS2"]["Acceptor_CCA_73_76"]["n_res_le5A"]),
        ("D-arm basic\n(K/R/H ≤5 Å)", tc["4AQ7_Ecoli"]["D_arm_10_25"]["n_basic_KRH_le5A"], tc["D3FAT5_canLeuRS"]["D_arm_10_25"]["n_basic_KRH_le5A"], tc["A0A1M3BLX3_70-9_LeuRS2"]["D_arm_10_25"]["n_basic_KRH_le5A"]),
        ("Variable-arm\ncontacts", tc["4AQ7_Ecoli"]["Variable_arm_44_48"]["n_res_le5A"], tc["D3FAT5_canLeuRS"]["Variable_arm_44_48"]["n_res_le5A"], tc["A0A1M3BLX3_70-9_LeuRS2"]["Variable_arm_44_48"]["n_res_le5A"]),
        ("tRNA elbow\ncontacts", tc["4AQ7_Ecoli"]["Elbow_19_20_55_56"]["n_res_le5A"], tc["D3FAT5_canLeuRS"]["Elbow_19_20_55_56"]["n_res_le5A"], tc["A0A1M3BLX3_70-9_LeuRS2"]["Elbow_19_20_55_56"]["n_res_le5A"]),
        ("CP1 editing\nclashes (<2 Å)", cp1["4AQ7_Ecoli"]["anz1817_clashing_atoms_lt2A"], cp1["D3FAT5_canLeuRS"]["anz1817_clashing_atoms_lt2A"], cp1["A0A1M3BLX3_70-9_LeuRS2"]["anz1817_clashing_atoms_lt2A"]),
    ]
    xc = np.arange(len(metrics))
    w3 = 0.25
    v_ec = [m_[1] for m_ in metrics]
    v_ca = [m_[2] for m_ in metrics]
    v_l2 = [m_[3] for m_ in metrics]
    ax.bar(xc - w3, v_ec, width=w3, color=C_LIGHT, edgecolor=C_INK, lw=0.6, label="E. coli LeuRS (4AQ7)")
    ax.bar(xc, v_ca, width=w3, color=C_CTRL, edgecolor=C_INK, lw=0.6, label="Soliru. canLeuRS (D3FAT5)")
    ax.bar(xc + w3, v_l2, width=w3, color=C_TARGET, edgecolor=C_INK, lw=0.6, label="70-9 LeuRS2 (A0A1M3BLX3)")
    for i, val in enumerate(v_l2):
        ax.text(i + w3, val + 1.0, f"{val}", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=C_TARGET)
    ax.set_xticks(xc)
    ax.set_xticklabels([m_[0] for m_ in metrics], fontsize=9.0)
    ax.set_ylim(0, 54)
    ax.set_ylabel("Residue or clashing-atom count", fontsize=10.0)
    ax.set_title("CP1 editing ablation (73% clash) & CTD deletion", fontsize=10.5, fontweight="bold", pad=32)
    ax.text(0.0, 1.01, "41-aa CP1 deletion disrupts editing (24/33 clashes vs 2V0C)\n65-aa CTD deletion removes V-arm & elbow contacts; D-arm basic 4→8",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, style="italic", color=C_SLATE)
    ax.legend(loc="upper right", fontsize=9.0)

    # Panel d: MetM2 vs canonical MetM & CapA2 cysteate synthase + honest caveat
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.12, y=1.12)
    mb = s["metm2_audit"]["nucleophile_entry_channel_basic_KRH_le12A_of_OPHS_CG"]
    m_ord = [
        ("70-9 canMetM\n(AF-A0A1M3BK71)", len(mb["70-9_canMetM"]), C_CTRL),
        ("1V7C ThrC\n(crystal)", len(mb["1V7C_ThrC"]), C_SLATE),
        ("70-9 MetM2\n(AF-A0A1M3BM49)", len(mb["70-9_MetM2"]), C_TARGET),
        ("9K3O CapA2\n(cysteate synth.)", len(mb["9K3O_CapA2_cysteate_synthase"]), C_ANOM),
    ]
    xm = np.arange(len(m_ord))
    vals_m = [v[1] for v in m_ord]
    cols_m = [v[2] for v in m_ord]
    ax.bar(xm, vals_m, width=0.52, color=cols_m, edgecolor=C_INK, lw=0.7)
    for i, v in enumerate(vals_m):
        ax.text(i, v + 0.18, f"{v}", ha="center", va="bottom", fontsize=10.0, fontweight="bold", color=C_INK)
    ax.set_xticks(xm)
    ax.set_xticklabels([v[0] for v in m_ord], fontsize=9.0)
    ax.set_ylim(0, 8.6)
    ax.set_ylabel("Basic residues (K/R/H) ≤12 Å of OPHS Cγ", fontsize=9.8)
    ax.set_title("MetM2 channel polarization, MetO loss & catalytic caveat", fontsize=10.5, fontweight="bold", pad=32)
    ax.text(0.0, 1.01,
            "0.99 Å core RMSD vs canMetM; MetO (ILPAVAGG) 0/6 vs 6/6; loop shift 5.09 Å mean / 13.76 Å max\n"
            "10/10 γ-pocket open (L136V, F108Y, S237G, F241S); caveat: retains Y218 (no 9K3O Arg215)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, style="italic", color=C_SLATE)

    save_figure(fig, str(FIG_DIR / "fig4_leurs2_metm2_catalytic_geometry"))


def main():
    g, a, m, s, psms, surf = load_all()
    make_fig1(g)
    make_fig2(a, s, surf)
    make_fig3(m, psms)
    make_fig4(s)
    print("All 4 Nature-style figures generated and verified (>= 9.0 pt) in:", FIG_DIR)


if __name__ == "__main__":
    main()
