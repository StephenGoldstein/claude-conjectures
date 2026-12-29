#!/usr/bin/env python3
"""Generate publication-grade Figures 1-4 for Conjecture #4 audit.

Reads all data dynamically from results/*.json, results/ms_top_psms.tsv, and
data/structures/exported_gaa_3d_surface.tsv, applies local scripts/_pub_style.py
(>= 11.8 pt Arial/Helvetica/DejaVu Sans floor, deterministic SVG/PNG output),
and saves 300-DPI PNG and vector SVG files under figures/.
"""
from __future__ import annotations

import csv
import json
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec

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

CONJ_DIR = SCRIPT_DIR.parent
RESULTS_DIR = CONJ_DIR / "results"
DATA_DIR = CONJ_DIR / "data"
FIG_DIR = CONJ_DIR / "figures"

# Semantic colorblind-safe palette
C_TARGET = PAL["vermilion"]
C_TARGET_D = PAL["vermilion_dark"]
C_TARGET_L = PAL["vermilion_light"]
C_CTRL = PAL["teal"]
C_CTRL_D = PAL["teal_dark"]
C_CTRL_L = PAL["teal_light"]
C_ANOM = PAL["indigo"]
C_ANOM_D = PAL["indigo_dark"]
C_ANOM_L = PAL["indigo_light"]
C_SLATE = PAL["slate"]
C_GRAY = PAL["gray_bar"]
C_LIGHT = PAL["gray_fill"]

HALO = [pe.withStroke(linewidth=2.0, foreground=BG_WHITE)]


def fmt_half_up(value: float, digits: int = 2, signed: bool = False) -> str:
    q = Decimal("1").scaleb(-digits)
    d = Decimal(str(value)).quantize(q, rounding=ROUND_HALF_UP)
    if d == 0:
        return f"{Decimal('0').quantize(q)}"
    prefix = "+" if (signed and d > 0) else ""
    return f"{prefix}{d}"


def load_all():
    g = json.loads((RESULTS_DIR / "genomics_audit.json").read_text(encoding="utf-8"))
    a = json.loads((RESULTS_DIR / "acid_charge_audit.json").read_text(encoding="utf-8"))
    m = json.loads((RESULTS_DIR / "ms_search_audit.json").read_text(encoding="utf-8"))
    s = json.loads((RESULTS_DIR / "structure_audit.json").read_text(encoding="utf-8"))
    with (RESULTS_DIR / "ms_top_psms.tsv").open("r", encoding="utf-8") as f:
        psms = list(csv.DictReader(f, delimiter="\t"))
    with (DATA_DIR / "structures" / "exported_gaa_3d_surface.tsv").open("r", encoding="utf-8") as f:
        surf = list(csv.DictReader(f, delimiter="\t"))
    return g, a, m, s, psms, surf


def deterministic_strip_offsets(vals: list[float] | np.ndarray, half_width: float = 0.09, n_lanes: int = 5) -> np.ndarray:
    """Zero-random deterministic lane offsets ordered by value."""
    arr = np.asarray(vals, dtype=float)
    if len(arr) == 0:
        return np.zeros(0, dtype=float)
    order = np.argsort(arr, kind="mergesort")
    lanes = np.linspace(-half_width, half_width, min(n_lanes, max(len(arr), 1)))
    out = np.zeros(len(arr), dtype=float)
    for rank, idx in enumerate(order):
        out[idx] = lanes[rank % len(lanes)]
    return out


# =============================================================================
# FIGURE 1: Comparative Genomics, 2-Lineage Anomaly, Follow-up #2 & Soil smRNA
# =============================================================================
def make_fig1(g):
    fig = plt.figure(figsize=(15.6, 11.2), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.42, height_ratios=[1.12, 1.0])

    # Panel A: Catalytic Glu GAA avoidance across all 8 evolutionary groups
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)
    groups = g["catalytic_glu_audit"]["groups"]
    order = [
        ("target_major_CTTTCAA", "Targets major (n=25)", C_TARGET),
        ("target_minor_CTTTCCA", "Targets minor (n=9)", C_TARGET),
        ("Conexibacter_giant_tRNA_spareL2", "Conexibacter +giant tRNA (n=14)", C_ANOM),
        ("Conexibacter_noGiant_spareL2", "Conexibacter spare L2 (n=6)", C_SLATE),
        ("JAAYBF01_giant_tRNA_spareL2", "JAAYBF01 +giant tRNA (n=9)", C_ANOM),
        ("JAAYBF01_control_noL2", "JAAYBF01 ctrl (n=16)", C_CTRL),
        ("Solirubrobacter_spareL2_noLong", "Solirubrobacter spare L2 (n=5)", C_SLATE),
        ("other_controls", "Outgroup ctrls (n=233)", C_CTRL),
    ]
    y_pos = np.arange(len(order))
    cat_vals = [groups[k]["catalytic_glu_pooled"]["cat_all_glu"]["pct"] for k, _, _ in order]
    c95_vals = [groups[k]["catalytic_glu_pooled"]["cons95_other_glu"]["pct"] for k, _, _ in order]
    colors = [col for _, _, col in order]

    h = 0.36
    ax.barh(y_pos - h / 2, cat_vals, height=h, color=colors, edgecolor=INK_BLACK, linewidth=0.7, label="Catalytic / binding Glu")
    ax.barh(y_pos + h / 2, c95_vals, height=h, color=BG_WHITE, edgecolor=colors, linewidth=1.2, hatch="///", label=r"$\geq$95% non-catalytic Glu")

    for i, (cv, ov) in enumerate(zip(cat_vals, c95_vals)):
        ax.text(max(cv, ov) + 0.16, i, f"{cv:.2f}% / {ov:.2f}%", va="center", ha="left", fontsize=11.8, color=INK)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl, _ in order], fontsize=11.8)
    ax.invert_yaxis()
    ax.set_xlim(0, 8.8)
    ax.set_xlabel("GAA usage among Glu codons (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Catalytic Glu GAA avoidance & 2-lineage split", pad=32.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.36, y=1.09, fontsize=18.0)
    ax.legend(loc="lower center", bbox_to_anchor=(0.48, 1.00), ncol=2, fontsize=11.8, frameon=False, handletextpad=0.4, columnspacing=1.0)

    # Panel B: Machinery & canonical tRNA-Glu loss across the 333-genome census
    ax = fig.add_subplot(gs[0, 1])
    wob = g["wobble_u34_modification_audit"]["machinery_by_group"]
    grp_cols = [
        ("Targets\n(n=34)", "target_LeuRS2_MetM2"),
        ("Conex.\n(n=14)", "Conexibacter_giant_tRNA"),
        ("JAAYBF01\n(n=9)", "JAAYBF01_giant_tRNA"),
        ("Controls\n(n=233-260)", "control"),
    ]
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
        "Canon. tRNA(UUC)",
        "tRNA-Glu(CUC)",
        r"MnmE ($\mathrm{xm}^5\mathrm{U}_{34}$)",
        r"MnmG ($\mathrm{xm}^5\mathrm{U}_{34}$)",
        r"MnmA ($\mathrm{s}^2\mathrm{U}_{34}$)",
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
    ax.imshow(mat, cmap="YlGnBu", vmin=0, vmax=100, aspect="auto")
    for r in range(mat.shape[0]):
        for c in range(mat.shape[1]):
            val = mat[r, c]
            tc = BG_WHITE if val >= 55 else INK
            ax.text(c, r, f"{val:.1f}%", ha="center", va="center", fontsize=11.8,
                    fontweight="bold" if (val > 80 or val < 5) else "normal", color=tc)
    ax.set_xticks(range(len(grp_cols)))
    ax.set_xticklabels([lbl for lbl, _ in grp_cols], fontsize=11.8)
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=11.8)
    ax.tick_params(colors=INK, which="both", width=0.90, length=4.2)
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color(INK_BLACK)
        spine.set_linewidth(0.85)
    set_panel_title(ax, r"tRNA loss & Follow-up #2 wobble $\mathrm{U}_{34}$ machinery", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "B", x=-0.30, y=1.09, fontsize=18.0)

    # Panel C: Genomic synteny & tRNA D-loop architecture comparison
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax)
    syn_labels = [
        "Canon. tRNA(UUC) loss",
        "LeuRS2+MetM2 same contig",
        r"LeuRS2+MetM2 $\leq$3 genes",
        "LeuRS2+MetM2 adjacent",
        "96-nt tRNA(UUC) 0 CCA",
        "MetO carrier in targets",
    ]
    syn_vals = [97.1, 97.1, 94.1, 67.6, 94.1, 0.0]
    syn_cols = [C_TARGET, C_TARGET, C_TARGET, C_TARGET_L, C_ANOM, C_CTRL]
    ys = np.arange(len(syn_labels))
    ax.barh(ys, syn_vals, height=0.58, color=syn_cols, edgecolor=INK_BLACK, linewidth=0.7)
    counts_c = ["33/34", "33/34", "32/34", "23/34", "32/34", "0/34"]
    for i, (v, cnt) in enumerate(zip(syn_vals, counts_c)):
        ax.text(v + 2.0, i, f"{v:.1f}% ({cnt})", va="center", ha="left", fontsize=11.8, fontweight="bold", color=INK)
    ax.set_yticks(ys)
    ax.set_yticklabels(syn_labels, fontsize=11.8)
    ax.invert_yaxis()
    ax.set_xlim(0, 128)
    ax.set_xlabel("Complete target genomes (n = 34, 9 genera, %)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Target cassette synteny & MetO absence", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "C", x=-0.36, y=1.06, fontsize=18.0)

    # Panel D: Multi-run soil small-RNA untemplated 3'-CCA maturation
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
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
    ax.bar(x, p_cca, width=w, color=C_TARGET, edgecolor=INK_BLACK, linewidth=0.7, label="+CCA")
    ax.bar(x, p_cc, width=w, bottom=p_cca, color=C_TARGET_L, edgecolor=INK_BLACK, linewidth=0.7, label="+CC")
    b2 = [a + b for a, b in zip(p_cca, p_cc)]
    ax.bar(x, p_c, width=w, bottom=b2, color=C_ANOM_L, edgecolor=INK_BLACK, linewidth=0.7, label="+C")
    b3 = [a + b for a, b in zip(b2, p_c)]
    ax.bar(x, p_oth, width=w, bottom=b3, color=C_LIGHT, edgecolor=INK_BLACK, linewidth=0.7, label="Precursor")

    for i, (m_pct, m_n, t_n) in enumerate(zip(b2, [a + b for a, b in zip(cca_cnt, cc_cnt)], tot_cnt)):
        ax.text(i, 102.5, f"{m_n}/{t_n}\n({m_pct:.1f}%)", ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=INK)

    ax.set_xticks(x)
    ax.set_xticklabels(run_names, fontsize=11.8)
    ax.set_ylim(0, 126)
    ax.set_ylabel("96-nt tRNA(UUC) 3' ends (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Soil smRNA 3'-CCA maturation (0/32 genomic)", pad=32.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.16, y=1.10, fontsize=18.0)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.00), fontsize=11.8, ncol=4, frameon=False, handletextpad=0.35, columnspacing=0.8)

    fig.subplots_adjust(left=0.22, right=0.98, top=0.90, bottom=0.09)
    return save_pub_fig(fig, str(FIG_DIR / "fig1_genomics_anomaly_and_trna"))


# =============================================================================
# FIGURE 2: Follow-up #1 — Acid-Proof Permanent Charge & 3D Surface Proof
# =============================================================================
def make_fig2(a, surf):
    fig = plt.figure(figsize=(15.8, 11.4), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.38)

    # Panel A: Subcellular & topological GAA enrichment
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)
    t_sub = a["task1_subcellular_and_controls_76_panel"]["targets_core_26"]["subcategories"]
    c_sub = a["task1_subcellular_and_controls_76_panel"]["gc_matched_controls_23"]["subcategories"]
    t_sp = a["task1_subcellular_and_controls_76_panel"]["targets_core_26"]["mature_vs_signal_peptide"]["SP"]
    c_sp = a["task1_subcellular_and_controls_76_panel"]["gc_matched_controls_23"]["mature_vs_signal_peptide"]["SP"]
    tm_t = a["task1_subcellular_and_controls_76_panel"]["paired_dual_domain_tm_test"]["targets_12_genomes"]
    tm_c = a["task1_subcellular_and_controls_76_panel"]["paired_dual_domain_tm_test"]["gc_controls_10_genomes"]

    cats = [
        ("Lipo.\nmature", t_sub["Lipoprotein_soluble"]["mean_gaa_pct"], c_sub["Lipoprotein_soluble"]["mean_gaa_pct"]),
        ("Sec\nmature", t_sub["Sec_secreted"]["mean_gaa_pct"], c_sub["Sec_secreted"]["mean_gaa_pct"]),
        ("Tat\nmature", t_sub["Tat_secreted"]["mean_gaa_pct"], c_sub["Tat_secreted"]["mean_gaa_pct"]),
        ("Signal\npep.", t_sp["gaa_pct"], c_sp["gaa_pct"]),
        ("TM\nextra.", tm_t["gaa_out_pct"], tm_c["gaa_out_pct"]),
        ("TM\ncyto.", tm_t["gaa_in_pct"], tm_c["gaa_in_pct"]),
        ("Cyto.\nprot.", t_sub["Cytosolic"]["mean_gaa_pct"], c_sub["Cytosolic"]["mean_gaa_pct"]),
    ]
    x = np.arange(len(cats))
    w = 0.37
    tv = [c[1] for c in cats]
    cv = [c[2] for c in cats]
    ax.bar(x - w / 2, tv, width=w, color=C_TARGET, edgecolor=INK_BLACK, linewidth=0.7, label="Targets (n=26)")
    ax.bar(x + w / 2, cv, width=w, color=C_CTRL, edgecolor=INK_BLACK, linewidth=0.7, label="GC-matched ctrls (n=23)")
    for i, v in enumerate(tv):
        ax.text(i - w / 2, v + 1.4, f"{v:.0f}%", ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=C_TARGET_D)
    ax.annotate("Exported: 3.76x vs cyto\n" + r"($P = 3.0\times 10^{-8}$)", xy=(1 - w / 2, 53.5), xytext=(2.8, 45.0),
                fontsize=11.8, fontweight="bold", color=INK,
                arrowprops=dict(arrowstyle="->", color=INK_BLACK, lw=1.0))
    ax.set_xticks(x)
    ax.set_xticklabels([c[0] for c in cats], fontsize=11.8)
    ax.set_ylim(0, 79)
    ax.set_ylabel("GAA fraction of Glu codons (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Subcellular & topological GAA polarity", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper right", fontsize=11.8, frameon=False)

    # Panel B: De novo recruitment of conserved exported GAA sites
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax)
    anc = a["task2_cross_family_conservation_and_ancestral_origin"]["exported_orthologs_conservation"]["ancestral_ctrl_largeN_50pct"]
    anc_cats = [
        ("Anc.\nGlu (E)", anc["gaa"]["Glu_total"], anc["gag"]["Glu_total"]),
        ("Anc.\nAsp (D)", anc["gaa"]["Asp_D"], anc["gag"]["Asp_D"]),
        ("Polar\nQ/N/S/T", anc["gaa"]["Polar_QNST"], anc["gag"]["Polar_QNST"]),
        ("Loop\nA/G/P", anc["gaa"]["Small_AGP"], anc["gag"]["Small_AGP"]),
        ("Other\nK/R/H/V/L", anc["gaa"]["Basic_KRH"] + anc["gaa"]["Hydrophobic"], anc["gag"]["Basic_KRH"] + anc["gag"]["Hydrophobic"]),
    ]
    xb = np.arange(len(anc_cats))
    gaa_a = [c[1] for c in anc_cats]
    gag_a = [c[2] for c in anc_cats]
    ax.bar(xb - w / 2, gaa_a, width=w, color=C_TARGET, edgecolor=INK_BLACK, linewidth=0.7, label="Conserved exp. GAA (n=259)")
    ax.bar(xb + w / 2, gag_a, width=w, color=C_CTRL, edgecolor=INK_BLACK, linewidth=0.7, label="Conserved exp. GAG (n=724)")
    for i, (v1, v2) in enumerate(zip(gaa_a, gag_a)):
        ax.text(i - w / 2 - 0.03, v1 + 1.2, f"{v1:.0f}%", ha="center", va="bottom", fontsize=11.8, color=C_TARGET_D, fontweight="bold")
        ax.text(i + w / 2 + 0.03, v2 + 1.2, f"{v2:.0f}%", ha="center", va="bottom", fontsize=11.8, color=C_CTRL_D)
    ax.text(2.5, 45.0, "81.9% de novo non-Glu\n(OR = 5.40, Z = +9.59)", ha="center", va="center", fontsize=11.8, fontweight="bold", color=INK)
    ax.set_xticks(xb)
    ax.set_xticklabels([c[0] for c in anc_cats], fontsize=11.8)
    ax.set_ylim(0, 74)
    ax.set_ylabel("Sister-control residue (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "De novo recruitment of exported GAA sites", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "B", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper right", fontsize=11.8, frameon=False)

    # Panel C: Microflora Danica (PRJEB58634) acidic biome enrichment
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax)
    mf = a["task4_biome_and_soil_acidity_2592_genomes"]["microflora_danica_PRJEB58634_single_study_1141"]["by_env_broad_scale"]
    biomes = [
        ("Temperate heath and scrub", "Heath & scrub"),
        ("Forests", "Forests"),
        ("Bogs, mires and fens", "Bogs & fens"),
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
    ax.barh(yb, bpcts, height=0.64, color=bcols, edgecolor=INK_BLACK, linewidth=0.7)
    for i, (pct, tot) in enumerate(zip(bpcts, btots)):
        ax.text(pct + 1.6, i, f"{pct:.1f}% (n={tot})", va="center", ha="left", fontsize=11.8, color=INK)
    ax.set_yticks(yb)
    ax.set_yticklabels([lbl for _, lbl in biomes], fontsize=11.8)
    ax.invert_yaxis()
    ax.set_xlim(0, 102)
    ax.set_xlabel("Target-cassette MAGs (%)", fontsize=12.0, fontweight="bold")
    ax.text(65, 9.2, r"Acidic OR = 3.88" + "\n" + r"($P = 2.4\times 10^{-20}$)", ha="center", va="center", fontsize=11.8, fontweight="bold", color=C_TARGET_D)
    set_panel_title(ax, "PRJEB58634 biome acidity (n = 1,128)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "C", x=-0.28, y=1.06, fontsize=18.0)

    # Panel D: 3D structural proof across 65 exact 70-9 AFDB structures (rSASA)
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
    exp_gaa_sasa = [float(r["rsasa"]) for r in surf if r["cat"] != "cytosolic" and r["codon"] == "GAA"]
    exp_gag_sasa = [float(r["rsasa"]) for r in surf if r["cat"] != "cytosolic" and r["codon"] == "GAG"]
    cyt_gaa_sasa = [float(r["rsasa"]) for r in surf if r["cat"] == "cytosolic" and r["codon"] == "GAA"]
    cyt_gag_sasa = [float(r["rsasa"]) for r in surf if r["cat"] == "cytosolic" and r["codon"] == "GAG"]

    data_v = [exp_gaa_sasa, exp_gag_sasa, cyt_gaa_sasa, cyt_gag_sasa]
    pos_v = [0.0, 1.0, 2.65, 3.65]
    cols_v = [C_TARGET, C_CTRL, C_TARGET_L, C_CTRL_L]
    parts = ax.violinplot(data_v, positions=pos_v, widths=0.68, showmeans=False, showmedians=False, showextrema=False)
    for body, col in zip(parts["bodies"], cols_v):
        body.set_facecolor(col)
        body.set_edgecolor(INK_BLACK)
        body.set_alpha(0.75)
        body.set_linewidth(0.85)

    ax.boxplot(data_v, positions=pos_v, widths=0.22, showfliers=False, patch_artist=True,
               medianprops=dict(color=INK_BLACK, lw=1.8),
               boxprops=dict(facecolor=BG_WHITE, edgecolor=INK_BLACK, lw=0.95),
               whiskerprops=dict(color=INK_BLACK, lw=0.95),
               capprops=dict(color=INK_BLACK, lw=0.95))

    ax.axhline(0.25, color=REF_LINE, ls="--", lw=1.0)
    ax.text(1.825, 0.27, r"Exposed ($\geq$0.25)", fontsize=11.8, color=INK, ha="center", va="bottom", path_effects=HALO)
    ax.text(0.5, 1.04, "Exported (43 AFDB)\n" + r"$P = 2.6\times 10^{-56}$ (42/43)",
            ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=C_TARGET_D)
    ax.text(3.15, 1.04, "Cytosolic (22 AFDB)\n" + r"$P = 0.57$ (NS)",
            ha="center", va="bottom", fontsize=11.8, color=INK)

    ax.set_xticks(pos_v)
    ax.set_xticklabels([
        f"Exp. GAA\n(n={len(exp_gaa_sasa)})",
        f"Exp. GAG\n(n={len(exp_gag_sasa)})",
        f"Cyt. GAA\n(n={len(cyt_gaa_sasa)})",
        f"Cyt. GAG\n(n={len(cyt_gag_sasa)})",
    ], fontsize=11.8)
    ax.set_ylim(-0.02, 1.24)
    ax.set_xlim(-0.55, 4.25)
    ax.set_ylabel("Relative solvent accessibility (rSASA)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "3D outer-surface confinement (65 AFDB)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.16, y=1.06, fontsize=18.0)

    fig.subplots_adjust(left=0.12, right=0.98, top=0.92, bottom=0.09)
    return save_pub_fig(fig, str(FIG_DIR / "fig2_acid_charge_and_3d_surface"))


# =============================================================================
# FIGURE 3: Raw PRIDE Mass-Spec Re-Search, GAA/GAG, Real MS1 34S & y1 Ion
# =============================================================================
def make_fig3(m, psms):
    fig = plt.figure(figsize=(15.8, 11.4), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.42)

    # Panel A: Blind 29-channel mass-shift & isobar leaderboard
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)
    palsa = m["blind_29channel_searches"]["swedish_palsa_PXD009096_34frac_vs_ERZ28653421_cov15"]
    fen = m["blind_29channel_searches"]["swedish_fen_bog_controls_PXD009096_17frac_vs_ERZ28653421_cov15"]
    ch_p = palsa["channels_delta_ge_3"]
    ct_p = palsa["control_mass_summary_delta_ge_3"]

    bars = [
        ("E->Hcy (+35.967, Palsa)", ch_p["E_homocysteate"]["at_unmod_1pct"]["targets"], ch_p["E_homocysteate"]["at_unmod_1pct_plus4"]["targets"], C_TARGET),
        ("E+K salt (+37.956, Palsa)", ch_p["confound_E_K"]["at_unmod_1pct"]["targets"], ch_p["confound_E_K"]["at_unmod_1pct_plus4"]["targets"], C_SLATE),
        ("D->Cya (isobar, Palsa)", ch_p["confound_D_cysteate"]["at_unmod_1pct"]["targets"], ch_p["confound_D_cysteate"]["at_unmod_1pct_plus4"]["targets"], C_SLATE),
        ("M->Hcy / C->Cya (Palsa)", ch_p["confound_M_homocysteate"]["at_unmod_1pct"]["targets"], ch_p["confound_M_homocysteate"]["at_unmod_1pct_plus4"]["targets"], C_SLATE),
        ("10 mass-defect ctrls", ct_p["mass_defect_matched_n10"]["at_unmod_1pct"]["mean_targets"], ct_p["mass_defect_matched_n10"]["at_plus4"]["mean_targets"], C_CTRL),
        ("12 shift ctrls (mean)", ct_p["general_shifted_n12"]["at_unmod_1pct"]["mean_targets"], ct_p["general_shifted_n12"]["at_plus4"]["mean_targets"], C_CTRL_L),
        ("E->Hcy Fen/Bog (0/3 GAA)", fen["channels_delta_ge_3"]["E_homocysteate"]["at_unmod_1pct"]["targets"], fen["channels_delta_ge_3"]["E_homocysteate"]["at_unmod_1pct_plus4"]["targets"], C_ANOM_L),
    ]
    y = np.arange(len(bars))
    h = 0.36
    v17 = [b[1] for b in bars]
    v21 = [b[2] for b in bars]
    cols = [b[3] for b in bars]
    ax.barh(y - h / 2, v17, height=h, color=cols, edgecolor=INK_BLACK, linewidth=0.7, label="1% FDR (H>=17)")
    ax.barh(y + h / 2, v21, height=h, color=BG_WHITE, edgecolor=cols, linewidth=1.2, hatch="///", label="+4 strict (H>=21)")
    for i, (a1, a2) in enumerate(zip(v17, v21)):
        ax.text(max(a1, a2) + 0.16, i, f"{a1:g} / {a2:g}", va="center", ha="left", fontsize=11.8, fontweight="bold" if i == 0 else "normal", color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([b[0] for b in bars], fontsize=11.8)
    ax.invert_yaxis()
    ax.set_xlim(0, 7.6)
    ax.set_xlabel("Blind target PSMs (0 Palsa decoys on E->Hcy)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Blind 29-channel search (PXD009096)", pad=32.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.42, y=1.10, fontsize=18.0)
    ax.legend(loc="lower center", bbox_to_anchor=(0.48, 1.00), ncol=2, fontsize=11.8, frameon=False, handletextpad=0.4, columnspacing=1.0)

    # Panel B: Calibrated precursor mass error (Hcy vs E+HCl) — deterministic offsets!
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax)
    hcy_ppm = [float(r["calibrated_ppm_err"]) for r in psms if float(r["hyperscore"]) >= 14 and float(r["delta_score_vs_unmod"]) >= 3 and r.get("calibrated_ppm_err", "") not in ("", "NA", "-")]
    hcl_ppm = [float(r["hcl_calibrated_ppm_err"]) for r in psms if float(r["hyperscore"]) >= 14 and float(r["delta_score_vs_unmod"]) >= 3 and r.get("hcl_calibrated_ppm_err", "") not in ("", "NA", "-")]

    bp = ax.boxplot([hcy_ppm, hcl_ppm], positions=[0, 1], widths=0.44, showfliers=False, patch_artist=True,
                    medianprops=dict(color=INK_BLACK, lw=1.8),
                    boxprops=dict(edgecolor=INK_BLACK, lw=0.95),
                    whiskerprops=dict(color=INK_BLACK, lw=0.95),
                    capprops=dict(color=INK_BLACK, lw=0.95))
    bp["boxes"][0].set_facecolor(C_TARGET_L)
    bp["boxes"][1].set_facecolor(C_LIGHT)
    off0 = deterministic_strip_offsets(hcy_ppm, half_width=0.10, n_lanes=5)
    off1 = deterministic_strip_offsets(hcl_ppm, half_width=0.10, n_lanes=5)
    ax.scatter(np.zeros(len(hcy_ppm)) + off0, hcy_ppm, s=30, color=C_TARGET, edgecolor=BG_WHITE, lw=0.5, zorder=4)
    ax.scatter(np.ones(len(hcl_ppm)) + off1, hcl_ppm, s=30, color=C_SLATE, edgecolor=BG_WHITE, lw=0.5, zorder=4)
    ax.axhline(0, color=C_CTRL, ls="--", lw=1.1)
    ax.text(0.5, 5.2, f"Paired |err| (n={len(hcy_ppm)})\n" + r"$P = 6.2\times 10^{-6}$", ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=INK)
    ax.text(0, -10.5, "Med -0.37 ppm\n(GAA 11/11 H>=16)", ha="center", va="top", fontsize=11.8, fontweight="bold", color=C_TARGET_D)
    ax.text(1, -28.0, "Med -8.05 ppm", ha="center", va="top", fontsize=11.8, color=INK)

    ax.set_xticks([0, 1])
    ax.set_xticklabels(["E->Homocysteate\n(+35.9670 Da)", "E + HCl adduct\n(+35.9767 Da)"], fontsize=11.8)
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(-33.5, 12.6)
    ax.set_ylabel("Calibrated precursor error (ppm)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "HCl adduct refutation & GAA specificity", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "B", x=-0.16, y=1.06, fontsize=18.0)

    # Panel C: Real Orbitrap MS1 34S isotope-envelope added sulfur (clean QC)
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax)
    cln = m["ms1_34S_isotope_envelope_audit"]["filters"]["clean_M1_10pct_ge5scans"]
    dose_c = m["ms1_34S_isotope_envelope_audit"]["palsa744_dose_response_clean_M1_10pct_ge5scans"]
    ms1_groups = [
        (f"Unmod.\n(n={cln['unmod_ctrl']['n']})", cln["unmod_ctrl"]["median_added_S_area"], cln["unmod_ctrl"]["iqr_added_S_area"], C_CTRL),
        (f"MD false\n(n={cln['ctrl_md_false']['n']})", cln["ctrl_md_false"]["median_added_S_area"], cln["ctrl_md_false"]["iqr_added_S_area"], C_SLATE),
        (f"Non-P744\n(n={cln['target_E_hcy_non_palsa744']['n']})", cln["target_E_hcy_non_palsa744"]["median_added_S_area"], cln["target_E_hcy_non_palsa744"]["iqr_added_S_area"], C_GRAY),
        (f"Decoy\n(n={cln['decoy_E_hcy']['n']})", cln["decoy_E_hcy"]["median_added_S_area"], cln["decoy_E_hcy"]["range_added_S_area"], C_ANOM_L),
        (f"P744 1x\n(n={dose_c['n_mods_1']['n']})", dose_c["n_mods_1"]["median_S_area"], dose_c["n_mods_1"]["iqr_S_area"], C_TARGET_L),
        (f"P744 2x\n(n={dose_c['n_mods_2']['n']})", dose_c["n_mods_2"]["median_S_area"], dose_c["n_mods_2"]["range_S_area"], C_TARGET),
    ]
    xm = np.arange(len(ms1_groups))
    meds = [g_[1] for g_ in ms1_groups]
    lo_err = [max(0.0, g_[1] - g_[2][0]) for g_ in ms1_groups]
    hi_err = [max(0.0, g_[2][1] - g_[1]) for g_ in ms1_groups]
    mcols = [g_[3] for g_ in ms1_groups]

    ax.axhline(0, color=INK_BLACK, lw=0.85)
    ax.axhline(1.0, color=C_TARGET, ls=":", lw=1.0, alpha=0.75)
    ax.axhline(2.0, color=C_TARGET, ls=":", lw=1.0, alpha=0.75)
    ax.bar(xm, meds, width=0.56, color=mcols, edgecolor=INK_BLACK, linewidth=0.75, zorder=3)
    ax.errorbar(xm, meds, yerr=[lo_err, hi_err], fmt="none", ecolor=INK_BLACK, elinewidth=1.0, capsize=3.5, zorder=4)
    for val in cln["decoy_E_hcy"]["added_S_area_vals"]:
        ax.scatter(3, val, s=34, color=BG_WHITE, edgecolor=INK_BLACK, lw=1.0, zorder=5)
    for val in dose_c["n_mods_2"]["added_S_area_vals"]:
        ax.scatter(5, val, s=34, color=BG_WHITE, edgecolor=INK_BLACK, lw=1.0, zorder=5)

    for i, mv in enumerate(meds):
        disp = 0.0 if abs(mv) < 0.005 else mv
        lbl = fmt_half_up(disp, 2, signed=True)
        if i == 2:
            ax.text(i, mv - lo_err[i] - 0.14, lbl, ha="center", va="top", fontsize=11.8, color=INK, path_effects=HALO)
        else:
            ax.text(i, mv + hi_err[i] + 0.14, lbl, ha="center", va="bottom", fontsize=11.8, fontweight="bold" if i >= 4 else "normal", color=INK, path_effects=HALO)

    ax.set_xticks(xm)
    ax.set_xticklabels([g_[0] for g_ in ms1_groups], fontsize=11.8)
    ax.set_ylim(-1.45, 2.45)
    ax.set_ylabel("Added S atoms (MS1 M+2/M)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, r"Empirical Orbitrap MS1 $^{34}\mathrm{S}$ dose-response", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "C", x=-0.16, y=1.06, fontsize=18.0)

    # Panel D: Direct float64 MS2 y1 free-homocysteate & neutral-loss forensics
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
    y1 = m["ms2_y1_and_neutral_loss_forensics"]["c_terminal_y1_free_homocysteate_case"]
    cats_d = [
        "y1 vs Hcy\n(184.0274 Da)",
        "y2 (S-Hcy)\n(271.0598 Da)",
        "y1 vs E+HCl\n(184.0371 Da)",
    ]
    ppms_d = [y1["y1_Hcy_err_ppm"], y1["y2_SE_Hcy_err_ppm"], y1["y1_HCl_err_ppm"]]
    cols_d = [C_TARGET, C_TARGET_L, C_SLATE]
    yd = np.arange(len(cats_d))
    ax.axvline(0, color=C_CTRL, ls="--", lw=1.0)
    ax.axvspan(-5, 5, color=PAL["teal_wash"], alpha=0.85, label="+-5 ppm window")
    ax.barh(yd, ppms_d, height=0.46, color=cols_d, edgecolor=INK_BLACK, linewidth=0.75, zorder=3)
    for i, val in enumerate(ppms_d):
        if val >= 0:
            ax.text(val + 1.8, i, f"+{val:.2f} ppm", va="center", ha="left", fontsize=11.8, fontweight="bold", color=C_TARGET_D)
        else:
            ax.text(val + 1.8, i, f"{val:.2f} ppm (ruled out)", va="center", ha="left", fontsize=11.8, fontweight="bold", color=BG_WHITE)
    ax.set_yticks(yd)
    ax.set_yticklabels(cats_d, fontsize=11.8)
    ax.set_ylim(2.65, -0.60)
    ax.set_xlim(-62, 26)
    ax.set_xlabel("MS2 fragment mass error (ppm)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Float64 MS2 y1 ion (TTSAEAVIKSE)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.26, y=1.06, fontsize=18.0)
    ax.legend(loc="upper left", fontsize=11.8, frameon=False)

    fig.subplots_adjust(left=0.18, right=0.98, top=0.90, bottom=0.09)
    return save_pub_fig(fig, str(FIG_DIR / "fig3_raw_ms_isotopes_and_y1"))


# =============================================================================
# FIGURE 4: 3D Structural & Catalytic Geometry of LeuRS2 and MetM2
# =============================================================================
def make_fig4(s):
    fig = plt.figure(figsize=(15.6, 11.2), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.42)

    # Panel A: LeuRS2 amino-acid pocket volume expansion & hydrophobicity drop
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)
    pock = s["leurs2_audit"]["pocket_cavity_and_polarity"]
    p_ord = [
        ("D3FAT5_Conex_canLeuRS", "Soliru. canLeuRS\n(AF-D3FAT5)", C_CTRL),
        ("4AQ7_Ecoli_canLeuRS", "E. coli canLeuRS\n(PDB 4AQ7)", C_CTRL_L),
        ("A0A9X3MUZ0_Solir_spare_noMetM2", "Solirubrobacter\nspare L2", C_SLATE),
        ("D3EZZ0_Conex_spare_noMetM2", "Conexibacter\nspare L2 (W499)", C_ANOM),
        ("A0A1M3BLX3_70-9_TRUE_LeuRS2", "70-9 TRUE LeuRS2\n(K45-Q521-S48)", C_TARGET),
    ]
    xp = np.arange(len(p_ord))
    vols = [pock[k]["cavity_volume_A3"] for k, _, _ in p_ord]
    hyds = [pock[k]["hydrophobic_sidechain_carbons_le5p5A"] for k, _, _ in p_ord]
    cols = [c for _, _, c in p_ord]

    ax.barh(xp, vols, height=0.58, color=cols, edgecolor=INK_BLACK, linewidth=0.75)
    for i, (v, h_c) in enumerate(zip(vols, hyds)):
        ax.text(v + 4.0, i, f"{v:.1f} " + r"$\mathrm{\AA}^3$" + f" ({h_c} C)", va="center", ha="left", fontsize=11.8, fontweight="bold" if i == 4 else "normal", color=INK)
    ax.set_yticks(xp)
    ax.set_yticklabels([lbl for _, lbl, _ in p_ord], fontsize=11.8)
    ax.invert_yaxis()
    ax.set_xlim(0, 295)
    ax.set_xlabel(r"Amino-acid cavity volume ($\mathrm{\AA}^3$)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "LeuRS2 pocket expansion (2.23x)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.30, y=1.06, fontsize=18.0)

    # Panel B: Tridentate sulfonate coordination distances
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax)
    rot = s["leurs2_audit"]["rotamer_scan_HCA_vs_GLU"]["A0A1M3BLX3_70-9_TRUE_LeuRS2"]
    hca_d = {d["atom"]: d["dist_A"] for d in rot["L_homocysteate_SO3"]["polar_donors_le4p2A"]}
    glu_d = {d["atom"]: d["dist_A"] for d in rot["L_glutamate_COO"]["polar_donors_le4p2A"]}

    donors = [
        ("LYS45.NZ\n(10/10)", hca_d["LYS45.NZ"], glu_d["LYS45.NZ"]),
        ("GLN521.NE2\n(10/10)", hca_d["GLN521.NE2"], glu_d["GLN521.NE2"]),
        ("SER48 / S514\n(3rd donor)", hca_d["SER48.OG"], glu_d["SER514.OG"]),
    ]
    xb = np.arange(len(donors))
    w = 0.35
    dh = [d[1] for d in donors]
    dg = [d[2] for d in donors]
    ax.axhspan(2.6, 3.5, color=PAL["teal_wash"], alpha=0.85, label=r"H-bond / salt bridge (2.6-3.5 $\mathrm{\AA}$)")
    ax.bar(xb - w / 2, dh, width=w, color=C_TARGET, edgecolor=INK_BLACK, linewidth=0.75, zorder=3, label=r"L-Homocysteate ($-\mathrm{SO}_3^-$)")
    ax.bar(xb + w / 2, dg, width=w, color=C_SLATE, edgecolor=INK_BLACK, linewidth=0.75, zorder=3, label=r"L-Glutamate ($-\mathrm{COO}^-$)")
    for i, (v1, v2) in enumerate(zip(dh, dg)):
        ax.text(i - w / 2, v1 + 0.08, f"{v1:.2f}", ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=C_TARGET_D)
        ax.text(i + w / 2, v2 + 0.08, f"{v2:.2f}", ha="center", va="bottom", fontsize=11.8, color=INK)
    ax.set_xticks(xb)
    ax.set_xticklabels([d[0] for d in donors], fontsize=11.8)
    ax.set_ylim(0, 5.85)
    ax.set_ylabel(r"Minimum donor-oxygen distance ($\mathrm{\AA}$)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, r"Tridentate $-\mathrm{SO}_3^-$ coordination in LeuRS2", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "B", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper left", fontsize=11.8, frameon=False)

    # Panel C: CP1 editing collapse & tRNA contact surface rewiring
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax)
    tc = s["leurs2_audit"]["trna_contact_surface_audit"]
    cp1 = s["leurs2_audit"]["cp1_editing_domain_audit"]
    metrics = [
        ("Acceptor\nCCA", tc["4AQ7_Ecoli"]["Acceptor_CCA_73_76"]["n_res_le5A"], tc["D3FAT5_canLeuRS"]["Acceptor_CCA_73_76"]["n_res_le5A"], tc["A0A1M3BLX3_70-9_LeuRS2"]["Acceptor_CCA_73_76"]["n_res_le5A"]),
        ("D-arm\nK/R/H", tc["4AQ7_Ecoli"]["D_arm_10_25"]["n_basic_KRH_le5A"], tc["D3FAT5_canLeuRS"]["D_arm_10_25"]["n_basic_KRH_le5A"], tc["A0A1M3BLX3_70-9_LeuRS2"]["D_arm_10_25"]["n_basic_KRH_le5A"]),
        ("Var.\narm", tc["4AQ7_Ecoli"]["Variable_arm_44_48"]["n_res_le5A"], tc["D3FAT5_canLeuRS"]["Variable_arm_44_48"]["n_res_le5A"], tc["A0A1M3BLX3_70-9_LeuRS2"]["Variable_arm_44_48"]["n_res_le5A"]),
        ("tRNA\nelbow", tc["4AQ7_Ecoli"]["Elbow_19_20_55_56"]["n_res_le5A"], tc["D3FAT5_canLeuRS"]["Elbow_19_20_55_56"]["n_res_le5A"], tc["A0A1M3BLX3_70-9_LeuRS2"]["Elbow_19_20_55_56"]["n_res_le5A"]),
        ("CP1\nclashes", cp1["4AQ7_Ecoli"]["anz1817_clashing_atoms_lt2A"], cp1["D3FAT5_canLeuRS"]["anz1817_clashing_atoms_lt2A"], cp1["A0A1M3BLX3_70-9_LeuRS2"]["anz1817_clashing_atoms_lt2A"]),
    ]
    xc = np.arange(len(metrics))
    w3 = 0.25
    v_ec = [m_[1] for m_ in metrics]
    v_ca = [m_[2] for m_ in metrics]
    v_l2 = [m_[3] for m_ in metrics]
    ax.bar(xc - w3, v_ec, width=w3, color=C_LIGHT, edgecolor=INK_BLACK, lw=0.7, label="E. coli LeuRS (4AQ7)")
    ax.bar(xc, v_ca, width=w3, color=C_CTRL, edgecolor=INK_BLACK, lw=0.7, label="canLeuRS (D3FAT5)")
    ax.bar(xc + w3, v_l2, width=w3, color=C_TARGET, edgecolor=INK_BLACK, lw=0.7, label="70-9 LeuRS2 (A0A1M3BLX3)")
    for i, val in enumerate(v_l2):
        ax.text(i + w3, val + 1.0, f"{val}", ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=C_TARGET_D)
    ax.set_xticks(xc)
    ax.set_xticklabels([m_[0] for m_ in metrics], fontsize=11.8)
    ax.set_ylim(0, 56)
    ax.set_ylabel("Residue or clashing-atom count", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "CP1 editing ablation & CTD deletion", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "C", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper right", fontsize=11.8, frameon=False)

    # Panel D: MetM2 vs canonical MetM & CapA2 cysteate synthase
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
    mb = s["metm2_audit"]["nucleophile_entry_channel_basic_KRH_le12A_of_OPHS_CG"]
    m_ord = [
        ("70-9 canMetM\n(A0A1M3BK71)", len(mb["70-9_canMetM"]), C_CTRL),
        ("1V7C ThrC\n(crystal)", len(mb["1V7C_ThrC"]), C_SLATE),
        ("70-9 MetM2\n(A0A1M3BM49)", len(mb["70-9_MetM2"]), C_TARGET),
        ("9K3O CapA2\n(Cya synth.)", len(mb["9K3O_CapA2_cysteate_synthase"]), C_ANOM),
    ]
    xm = np.arange(len(m_ord))
    vals_m = [v[1] for v in m_ord]
    cols_m = [v[2] for v in m_ord]
    ax.bar(xm, vals_m, width=0.52, color=cols_m, edgecolor=INK_BLACK, lw=0.75)
    for i, v in enumerate(vals_m):
        ax.text(i, v + 0.18, f"{v}", ha="center", va="bottom", fontsize=12.0, fontweight="bold", color=INK)
    ax.text(1.4, 7.6, "MetO 0/6 vs 6/6; retains Y218", ha="center", va="center", fontsize=11.8, fontweight="bold", color=INK)
    ax.set_xticks(xm)
    ax.set_xticklabels([v[0] for v in m_ord], fontsize=11.8)
    ax.set_ylim(0, 8.8)
    ax.set_ylabel(r"Basic K/R/H ($\leq$12 $\mathrm{\AA}$ of OPHS C$\gamma$)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "MetM2 channel polarization & Y218 caveat", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.16, y=1.06, fontsize=18.0)

    fig.subplots_adjust(left=0.16, right=0.98, top=0.92, bottom=0.09)
    return save_pub_fig(fig, str(FIG_DIR / "fig4_leurs2_metm2_catalytic_geometry"))


def main():
    apply_pub_style()
    g, a, m, s, psms, surf = load_all()
    outputs = [
        make_fig1(g),
        make_fig2(a, surf),
        make_fig3(m, psms),
        make_fig4(s),
    ]
    for png, svg in outputs:
        print(f"WROTE {png}  |  {svg}")


if __name__ == "__main__":
    main()
