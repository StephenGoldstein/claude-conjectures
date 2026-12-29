#!/usr/bin/env python3
"""
Generate publication-grade multi-panel figures for Conjecture #278
("Bacterial defense proteins may use ADAR1-like domains to sense viral Z-DNA").

Reads dynamically from results/*.json and composites the untouched PyMOL PNGs
for Figure 0. Applies local scripts/_pub_style.py (>= 11.8 pt floor, pure #FFFFFF
background, dark ink only, uppercase panel letters, centered bold titles,
deterministic PNG + SVG output).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.image as mpimg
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
    RULE_LINE,
    add_panel_label,
    apply_pub_style,
    clean_ax,
    save_pub_fig,
    set_panel_title,
)

ROOT = SCRIPT_DIR.parent
RES = ROOT / "results"
FIG = ROOT / "figures"

C_FOCAL = PAL["vermilion"]
C_FOCAL_D = PAL["vermilion_dark"]
C_FOCAL_L = PAL["vermilion_light"]
C_CTRL = PAL["teal"]
C_CTRL_D = PAL["teal_dark"]
C_CTRL_L = PAL["teal_light"]
C_SEC = PAL["indigo"]
C_SEC_D = PAL["indigo_dark"]
C_SEC_L = PAL["indigo_light"]
C_SLATE = PAL["slate"]
C_MUTED = PAL["gray_bar"]

HALO = [pe.withStroke(linewidth=2.0, foreground=BG_WHITE)]


def frac_pct(s: str) -> tuple[int, int, float]:
    a, b = s.split("/")
    ai, bi = int(a), int(b)
    return ai, bi, (100.0 * ai / bi if bi else 0.0)


def load_all():
    s = json.loads((RES / "structure_interface_audit.json").read_text(encoding="utf-8"))
    h = json.loads((RES / "hmm_convergence_audit.json").read_text(encoding="utf-8"))
    d = json.loads((RES / "defense_island_audit.json").read_text(encoding="utf-8"))
    f = json.loads((RES / "followups_audit.json").read_text(encoding="utf-8"))
    abc = json.loads((RES / "review_checks_abc.json").read_text(encoding="utf-8"))
    de = json.loads((RES / "review_checks_de.json").read_text(encoding="utf-8"))
    fg = json.loads((RES / "review_checks_fg.json").read_text(encoding="utf-8"))
    return s, h, d, f, abc, de, fg


# =============================================================================
# FIGURE 0: Composite of the 3 Untouched Ray-Traced PyMOL 3D Structural Panels
# =============================================================================
def make_fig0_3d():
    panels = [
        (
            FIG / "panel_a_zdna_interface_3d.png",
            "A",
            "Bacterial Z\u03b1-like vs. ADAR1 (1QBJ)",
            "Orange: M. fungiae ZorC (A0A0K6ILA5)\nTeal: ADAR1 1QBJ (shorter wing D560-W565)",
        ),
        (
            FIG / "panel_b_bacillota_nuclease_3d.png",
            "B",
            "Bacillota carrier is PD-(D/E)XK nuclease",
            "Orange: Z\u03b1-like (1-65)  |  Teal: nuclease (66-250)\nWhite/gold: Can2 8Q41 (1.01 A active site)",
        ),
        (
            FIG / "panel_c_zorc_cryoem_3d.png",
            "C",
            "Modular Z\u03b1-like tail on ZorC (8R68)",
            "Teal: E. coli 8R68  |  Orange: M. fungiae (+21 aa)\nIndigo: PA7 (+87-aa disordered linker)",
        ),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 6.2), gridspec_kw={"wspace": 0.06}, facecolor=BG_WHITE)
    for ax, (path, letter, title, sub) in zip(axes, panels):
        img = mpimg.imread(path)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_edgecolor(RULE_LINE)
            sp.set_linewidth(0.85)
        add_panel_label(ax, letter, x=0.0, y=1.03, fontsize=18.0)
        set_panel_title(ax, title, pad=12.0, fontsize=13.5)
        ax.text(
            0.5, -0.04, sub,
            transform=ax.transAxes,
            ha="center", va="top",
            fontsize=11.8, color=INK, linespacing=1.35,
        )
    fig.subplots_adjust(left=0.02, right=0.98, top=0.88, bottom=0.16)
    return save_pub_fig(fig, str(FIG / "fig0_3d_structures"), dpi=300, min_pt=11.8)


# =============================================================================
# FIGURE 1: Pillar 1 — Non-self Controls, K/R Patch, 165-Domain Ladder & TM Tree
# =============================================================================
def make_fig1(s, abc):
    fig = plt.figure(figsize=(16.0, 11.4), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.44)

    c1 = abc["check_c_electrostatics"]["c1_3d_kr_phosphate_patch"]
    c2 = abc["check_c_electrostatics"]["c2_full_sequence_ladder3"]
    ca = abc["check_a_structural_distance_upgma"]
    per = s["per_structure_audit"]
    pos_n7 = [r for r in per if r["group"] == "pos_control" and r["id"] != "1QBJ_ADAR1_Za"]
    bac_25 = [r for r in per if r["group"] == "bact_triad"]

    # Panel A: Feature retention (non-self pos_n7 vs bact_triad n=25)
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)

    def pct_of(grp, fn):
        return 100.0 * sum(1 for r in grp if fn(r)) / len(grp)

    feats = [
        ("N-Y-W\ntriad", lambda r: r["has_NYW_triad"]),
        ("Ladder\n>= +2", lambda r: r["electrostatics"]["ladder3_net_charge"] >= 2),
        ("cis-P192", lambda r: r["beta_wing"].get("is_cis_P192", False)),
        ("P192-P193", lambda r: r["has_PP_wing"]),
        ("R174\n(K/R)", lambda r: r["sites9"]["174"]["aa"] in ("K", "R")),
        ("Acidic\n<6 A", lambda r: bool(r["electrostatics"].get("acidic_near_po4_6A"))),
    ]
    x = np.arange(len(feats))
    w = 0.36
    vp = [pct_of(pos_n7, fn) for _, fn in feats]
    vb = [pct_of(bac_25, fn) for _, fn in feats]
    ax.bar(x - w / 2, vp, width=w, color=C_CTRL, edgecolor=INK_BLACK, lw=0.7, label="Non-self Z\u03b1 ctrl (n=7)")
    ax.bar(x + w / 2, vb, width=w, color=C_FOCAL, edgecolor=INK_BLACK, lw=0.7, label="Bacterial Triad+ (n=25)")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for lbl, _ in feats], fontsize=11.8)
    ax.set_ylim(0, 124)
    ax.set_ylabel("Structures retaining feature (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Canonical Z-DNA contacts beyond N-Y-W", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper right", fontsize=11.8, frameon=False)

    # Panel B: Canonical vs shifted K/R count within 6 A of DNA PO4
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax)
    gs_map = c1["group_summaries"]
    g_defs = [
        ("pos_n7_on_1QBJ_ZDNA", "Known Z\u03b1\n(Z-DNA, n=7)"),
        ("bact_triad_n25_on_1QBJ_ZDNA", "Bact. Triad+\n(Z-DNA, n=25)"),
        ("bdna_cognate_primary_n4", "B-DNA wHTH\n(own DNA, n=4)"),
    ]
    xg = np.arange(len(g_defs))
    canon_m = [gs_map[k]["po4_6A_canonical_KR"]["median"] for k, _ in g_defs]
    noncan_m = [gs_map[k]["po4_6A_non_canonical_KR"]["median"] for k, _ in g_defs]
    wb = 0.34
    ax.bar(xg - wb / 2, canon_m, width=wb, color=C_CTRL, edgecolor=INK_BLACK, lw=0.7, label="Canonical (K169/K170/R174)")
    ax.bar(xg + wb / 2, noncan_m, width=wb, color=C_SEC_L, edgecolor=INK_BLACK, lw=0.7, label=r"Other K/R (<6 $\mathrm{\AA}$ of $\mathrm{PO}_4$)")
    ax.set_xticks(xg)
    ax.set_xticklabels([lbl for _, lbl in g_defs], fontsize=11.8)
    ax.set_ylim(0, 5.4)
    ax.set_ylabel(r"Median K/R (<6 $\mathrm{\AA}$ of $\mathrm{PO}_4$)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "B-DNA winged helices pack more nearby K/R", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "B", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper left", fontsize=11.8, frameon=False)

    # Panel C: Full 165-domain ladder3 >= +2 by carrier family
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax)
    by_fam = c2["bacterial_triad_pos_by_carrier"]
    ev = c2["euk_vir_controls"]
    fam_rows = [
        ("Euk/Vir Z\u03b1 Triad+ (n=39)*", 100.0 * ev["triad_pos_only"]["frac_ge_plus2"], C_CTRL),
        ("Small nuclease (n=28)", 100.0 * by_fam["Small_nuclease_like"]["frac_ge_plus2"], C_FOCAL),
        ("Helicase-nuclease (n=38)", 100.0 * by_fam["Helicase_nuclease"]["frac_ge_plus2"], C_FOCAL),
        ("Other Z\u03b1-like (n=19)", 100.0 * by_fam["Other_Za_like"]["frac_ge_plus2"], C_FOCAL_L),
        ("CapK kinase (n=21)", 100.0 * by_fam["CapK_kinase"]["frac_ge_plus2"], C_SEC),
        ("XPB helicase (n=17)", 100.0 * by_fam["XPB_SF2_helicase"]["frac_ge_plus2"], C_SEC),
        ("UvrD helicase (n=10)", 100.0 * by_fam["UvrD_helicase"]["frac_ge_plus2"], C_SEC_L),
        ("Euk Z\u03b2 ctrl (n=6)", 100.0 * ev["zbeta_only"]["frac_ge_plus2"], C_MUTED),
        ("ZorC (n=28)", 100.0 * by_fam["ZorC"]["frac_ge_plus2"], C_SLATE),
        ("GHKL ATPase (n=4)", 100.0 * by_fam["GHKL_ATPase"]["frac_ge_plus2"], C_SLATE),
    ]
    yc = np.arange(len(fam_rows))[::-1]
    ax.barh(yc, [r[1] for r in fam_rows], height=0.64, color=[r[2] for r in fam_rows], edgecolor=INK_BLACK, lw=0.65)
    for yi, (_, pct, _) in zip(yc, fam_rows):
        ax.text(pct + 1.8, yi, f"{pct:.1f}%", va="center", ha="left", fontsize=11.8, color=INK)
    ax.set_yticks(yc)
    ax.set_yticklabels([r[0] for r in fam_rows], fontsize=11.8)
    ax.set_xlim(0, 118)
    ax.set_xlabel(r"Basic ladder (K169/K170/R174) $\geq$ +2 (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Phosphate ladder splits by family (n = 165)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "C", x=-0.34, y=1.06, fontsize=18.0)

    # Panel D: 45x45 pairwise TM-score distance to natural Z-alpha
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
    tm = ca["pairwise_block_stats_tm_mean"]
    tm_rows = [
        ("Within natural Z\u03b1 (n=6)", tm["within_Za_pos_n6_nat"]["mean"], C_CTRL),
        ("Lactobacillus neg. ctrl", tm["LactoNEG_vs_Za_n6_nat"]["mean"], C_MUTED),
        ("Bact. IclR wHTH (Triad-)", tm["Za_n6_nat_vs_iclr_n2"]["mean"], C_SLATE),
        ("Bact. cis-Pro-Pro (n=3)", tm["bact_cisPP_vs_Za_n6_nat"]["mean"], C_SEC),
        ("Bact. XPB helicase (n=4)", tm["bact_XPB_vs_Za_n6_nat"]["mean"], C_SEC_L),
        ("All bact. Triad+ (n=25)", tm["bact_triad_vs_Za_n6_nat"]["mean"], C_FOCAL),
        ("Bact. aromatic wing (n=18)", tm["bact_arom_vs_Za_n6_nat"]["mean"], C_FOCAL_L),
        ("All non-Z\u03b1 wHTH (n=11)", tm["Za_n6_nat_vs_nonza_whth_n11"]["mean"], C_SLATE),
    ]
    yd = np.arange(len(tm_rows))[::-1]
    ax.axvline(0.50, color=REF_LINE, ls=":", lw=1.1)
    ax.barh(yd, [r[1] for r in tm_rows], height=0.62, color=[r[2] for r in tm_rows], edgecolor=INK_BLACK, lw=0.65)
    for yi, (_, val, _) in zip(yd, tm_rows):
        ax.text(val + 0.012, yi, f"{val:.3f}", va="center", ha="left", fontsize=11.8, color=INK)
    ax.set_yticks(yd)
    ax.set_yticklabels([r[0] for r in tm_rows], fontsize=11.8)
    ax.set_xlim(0.35, 0.94)
    ax.set_xlabel("Mean TM-score vs. natural Z\u03b1 (45 domains)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Backbone similarity mixes Z\u03b1 with IclR", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.34, y=1.06, fontsize=18.0)

    fig.subplots_adjust(left=0.20, right=0.98, top=0.92, bottom=0.09)
    return save_pub_fig(fig, str(FIG / "fig1_structure_interface_audit"), dpi=300, min_pt=11.8)


# =============================================================================
# FIGURE 2: Pillar 2 — Triad-Masked CL0123 HMMs & IQ-TREE 3 Phylogeny
# =============================================================================
def make_fig2(h):
    fig = plt.figure(figsize=(16.0, 11.4), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.48)
    comp = h["cl0123_hmm_competition"]

    # Panel A: PF02295 #1 hit rate under unmasked -> masked3 -> masked9
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)
    conds = ["unmasked", "masked3", "masked9"]
    cond_lbls = ["Unmasked\n(full)", "Hide N-Y-W\n(3 sites)", "Hide all 9\ncontacts"]
    x = np.arange(len(conds))
    series = [
        ("Euk/Vir Z\u03b1 ctrl (n=47)", [comp["eukvir_za_positive_ctrl"][c]["pf02295_best_by_evalue_pct"] for c in conds], C_CTRL, "o-"),
        ("Bact. Triad+ NR90 (n=106)", [comp["triad_pos_nr90"][c]["pf02295_best_by_evalue_pct"] for c in conds], C_SEC, "s--"),
        ("Bact. Triad+ all (n=165)", [comp["triad_pos_all"][c]["pf02295_best_by_evalue_pct"] for c in conds], C_FOCAL, "^-"),
        ("Lactobacillus neg. ctrl", [100.0 if comp["lactobacillus_A0A0R2BT23_ctrl"][c]["pf02295_rank"] == 1 else 0.0 for c in conds], C_SLATE, "D:"),
    ]
    for lbl, ys, col, fmt in series:
        ax.plot(x, ys, fmt, color=col, lw=2.0, ms=6.5, label=lbl)
    ax.text(0.06, 33.0, "29.2%", ha="left", va="bottom", fontsize=11.8, color=C_SEC_D, fontweight="bold")
    ax.text(0.06, 18.0, "25.5%", ha="left", va="top", fontsize=11.8, color=C_FOCAL_D, fontweight="bold")
    ax.text(1.0, 5.5, "0/165", ha="center", va="bottom", fontsize=11.8, color=C_FOCAL_D, fontweight="bold")
    ax.text(1.94, 5.5, "0/165", ha="right", va="bottom", fontsize=11.8, color=C_FOCAL_D, fontweight="bold")
    ax.text(1.96, 70.0, "76.6% (36/47)", ha="right", va="top", fontsize=11.8, color=C_CTRL_D, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(cond_lbls, fontsize=11.8)
    ax.set_ylim(-6, 114)
    ax.set_xlim(-0.25, 2.25)
    ax.set_ylabel("Queries ranking PF02295 #1 (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Triad-masked competition (832 CL0123 HMMs)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="center", bbox_to_anchor=(0.50, 0.49), fontsize=11.8, frameon=False)

    # Panel B: Top competing Pfam winners after triad masking
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax)
    winners = comp["triad_pos_all"]["masked3"]["top20_winners_by_evalue"][:8]
    pfam_desc = {
        "NO_HIT": "No match (E > 10)",
        "PF21476 (PF0610-like_N)": "PF0610-like N-term",
        "PF13412 (HTH_24)": "Winged HTH",
        "PF19187 (HTH_PafC)": "PafC HTH",
        "PF08279 (HTH_11)": "HTH domain",
        "PF21128 (WHD_MCM4)": "MCM4 winged helix",
        "PF04703 (FaeA)": "FaeA-like",
        "PF13560 (HTH_31)": "HTH_31 domain",
    }
    wlabels = ["No hit" if w["family"] == "NO_HIT" else w["family"].split(" (")[0] for w in winners]
    wdescs = [pfam_desc.get(w["family"], w["family"]) for w in winners]
    wcnt = [w["count"] for w in winners]
    wpct = [w["pct"] for w in winners]
    y = np.arange(len(wlabels))[::-1]
    wcols = [C_MUTED if l == "No hit" else (C_FOCAL if i == 1 else C_SEC) for i, l in enumerate(wlabels)]
    ax.barh(y, wpct, height=0.64, color=wcols, edgecolor=INK_BLACK, lw=0.7)
    for yi, c, p, desc in zip(y, wcnt, wpct, wdescs):
        ax.text(p + 0.8, yi, f"{c} ({p:.1f}%) {desc}", va="center", ha="left", fontsize=11.8, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels(wlabels, fontsize=11.8)
    ax.set_xlim(0, 62)
    ax.set_xlabel("Share of 165 bacterial Triad+ queries (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Top competing profiles after masking N-Y-W", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "B", x=-0.24, y=1.06, fontsize=18.0)

    # Panel C: Site-wise interface conservation across 6 named carrier families
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax)
    pf = h["sitewise_conservation_all_curated"]["per_family"]
    fam_keys = [
        ("XPB_SF2_helicase", "XPB"),
        ("Small_nuclease_like", "Small\nnuc"),
        ("Helicase_nuclease", "Hel-\nnuc"),
        ("UvrD_helicase", "UvrD"),
        ("CapK_kinase", "CapK"),
        ("ZorC", "ZorC"),
    ]
    fams = [(k, f"{short}\n(n={pf[k]['n']})") for k, short in fam_keys]
    n_six = sum(pf[k]["n"] for k, _ in fam_keys)
    xf = np.arange(len(fams))
    bw = 0.20
    pp = [pf[k]["pct_P192_P193"] for k, _ in fams]
    arom = [pf[k]["pct_arom_wing"] for k, _ in fams]
    lad = [pf[k]["pct_KKR_ge2_KR"] for k, _ in fams]
    r174 = [pf[k]["pct_R174_KR"] for k, _ in fams]

    ax.bar(xf - 1.5 * bw, pp, width=bw, color=C_CTRL, edgecolor=INK_BLACK, lw=0.6, label="P192-P193")
    ax.bar(xf - 0.5 * bw, arom, width=bw, color=C_FOCAL, edgecolor=INK_BLACK, lw=0.6, label="Y/F-X-W wing")
    ax.bar(xf + 0.5 * bw, lad, width=bw, color=C_SEC, edgecolor=INK_BLACK, lw=0.6, label=r"$\geq$2/3 ladder")
    ax.bar(xf + 1.5 * bw, r174, width=bw, color=C_MUTED, edgecolor=INK_BLACK, lw=0.6, label="R174 (K/R)")
    ax.set_xticks(xf)
    ax.set_xticklabels([lbl for _, lbl in fams], fontsize=11.8)
    ax.set_ylim(0, 126)
    ax.set_ylabel("Domains retaining feature (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, f"Motif retention across 6 families (n = {n_six})", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "C", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper center", ncol=2, fontsize=11.8, frameon=False)

    # Panel D: IQ-TREE 3 mean patristic distances
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
    pd = h["phylogeny_mafft_iqtree3"]["unmasked_tree"]["mean_patristic_distances"]
    pairs = [
        ("within_EUK_VIR_Za", "Within Euk/Vir Z\u03b1", C_CTRL),
        ("within_BACT_triad_pos", "Within Bact. Triad+", C_FOCAL_L),
        ("BACT_triad_pos__vs__OUT_IclR", "Bact. Triad+ vs. IclR", C_SLATE),
        ("BACT_triad_pos__vs__BACT_triad_neg", "Bact. Triad+ vs. Triad-", C_SEC),
        ("EUK_VIR_Za__vs__BACT_triad_pos", "Euk/Vir Z\u03b1 vs. Triad+", C_FOCAL),
        ("EUK_VIR_Za__vs__BACT_triad_neg", "Euk/Vir Z\u03b1 vs. Triad-", C_FOCAL),
    ]
    yp = np.arange(len(pairs))[::-1]
    vals = [pd[k] for k, _, _ in pairs]
    cols = [c for _, _, c in pairs]
    ax.barh(yp, vals, height=0.60, color=cols, edgecolor=INK_BLACK, lw=0.7)
    for yi, v in zip(yp, vals):
        ax.text(v + 0.08, yi, f"{v:.2f}", va="center", ha="left", fontsize=11.8, color=INK)
    ax.text(3.25, 4.5, "AU tests:\ntriad-only " + r"$P = 1.4\times 10^{-7}$" + "\ndeep " + r"$P = 0.38$",
            ha="left", va="center", fontsize=11.8, fontweight="bold", color=INK)
    ax.set_yticks(yp)
    ax.set_yticklabels([lbl for _, lbl, _ in pairs], fontsize=11.8)
    ax.set_xlim(0, 5.45)
    ax.set_xlabel("Mean patristic distance (128 domains)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Phylogeny leaves deep origin unresolved", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.34, y=1.06, fontsize=18.0)

    fig.subplots_adjust(left=0.14, right=0.98, top=0.92, bottom=0.10)
    return save_pub_fig(fig, str(FIG / "fig2_hmm_and_phylogeny"), dpi=300, min_pt=11.8)


# =============================================================================
# FIGURE 3: Pillar 3 — Per-Family ORs, Base Rates, ZorC & Small Nuc
# =============================================================================
def make_fig3(d, de):
    fig = plt.figure(figsize=(16.8, 11.8), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.48, wspace=0.58)
    enr = d["enrichment_analyses"]
    prim = enr["primary_defense_pm10_orfs_excl_self"]
    pf = prim["per_family"]

    # Panel A: Per-family defense-island rate + known-defense & random base rates
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)
    fams = [
        ("ZorC", "ZorC"),
        ("Small_UvrD_helicase", "UvrD"),
        ("CapK_kinase", "CapK"),
        ("Other_carrier", "Other"),
        ("Helicase_nuclease", "Hel-\nnuc"),
        ("XPB_like_helicase", "XPB"),
        ("Small_nuclease_like_240_270", "Small\nnuc*"),
    ]
    x = np.arange(len(fams))
    w = 0.26
    tp = [100.0 * pf[k]["vs_all_Triad_neg"]["rate_case"] for k, _ in fams]
    tm = [frac_pct(pf[k]["counts"]["Triad-_mutated"])[2] if not pf[k]["counts"]["Triad-_mutated"].endswith("/0") else np.nan for k, _ in fams]
    tn = [frac_pct(pf[k]["counts"]["Triad-_noZa"])[2] if not pf[k]["counts"]["Triad-_noZa"].endswith("/0") else np.nan for k, _ in fams]
    ctrl_rate = 100.0 * prim["Triad_pos_vs_CTRL_fisher"]["rate_ctrl"]

    ax.axhline(ctrl_rate, color=INK_BLACK, ls="--", lw=1.0, alpha=0.8, label=f"Bg ({ctrl_rate:.1f}%)")
    ax.axhline(25.0, color=REF_LINE, ls=":", lw=1.1, label="CRISPR (25%)")
    ax.axhline(78.6, color=C_CTRL, ls=":", lw=1.1, label="Zorya (79%)")
    ax.bar(x - w, tp, width=w, color=C_FOCAL, edgecolor=INK_BLACK, lw=0.65, label="Triad+")
    ax.bar(x, [0 if np.isnan(v) else v for v in tm], width=w, color=C_SEC, edgecolor=INK_BLACK, lw=0.65, label="Broken triad")
    ax.bar(x + w, tn, width=w, color=C_CTRL, edgecolor=INK_BLACK, lw=0.65, label="No Z\u03b1")
    for i, v in enumerate(tm):
        if np.isnan(v):
            ax.text(x[i], 3.0, "n/a", ha="center", va="bottom", fontsize=11.8, color=INK, rotation=90)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in fams], fontsize=11.8)
    ax.set_ylim(0, 146)
    ax.set_ylabel("Loci near defense gene (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Defense-island rate by family (excl. self)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.01), ncol=2, fontsize=11.8, frameon=False, handlelength=1.2, columnspacing=0.8)

    # Panel B: Per-family Triad+ vs. Triad- odds ratios + pooled CMH
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax)
    fb = de["fig3b_per_family_stats"]
    rows_pf = {(r["family_key"], r["is_length_matched_variant"]): r for r in fb["per_family_rows"]}
    order_keys = [
        (("ZorC", False), "ZorC (18/18 vs 48/55)", C_FOCAL),
        (("Small_UvrD_helicase", False), "UvrD (5/6 vs 36/45)", C_FOCAL),
        (("CapK_kinase", False), "CapK (15/26 vs 55/87)", C_FOCAL),
        (("Other_carrier", False), "Other (10/22 vs 12/50)", C_FOCAL),
        (("Helicase_nuclease", False), "Hel-nuc (9/21 vs 20/52)", C_FOCAL),
        (("XPB_like_helicase", False), "XPB (2/7 vs 25/46)", C_FOCAL),
        (("Cyano_250_unchar", False), "Cyano 250 aa (2/9 vs 1/1)", C_FOCAL_L),
        (("Small_nuclease_like_240_270", True), "Small nuc (0/10 vs 0/4)", C_SEC),
    ]
    plot_rows = []
    for key_tup, lbl, col in order_keys:
        r = rows_pf[key_tup]
        comp_blk = r["triad_pos_vs_comparator"]
        plot_rows.append((lbl, comp_blk["odds_ratio_haldane"], comp_blk["ci95_low"], comp_blk["ci95_high"], comp_blk["fisher_p"], col))

    p_all = prim["cmh_Triad_pos_vs_all_Triad_neg"]
    p_clean = prim["cmh_clean_excl_smallnuc_noZa"]
    p_db = prim["cmh_clean_by_family_and_source_db"]
    plot_rows.extend([
        ("Pooled (8 families)", p_all["cmh_or"], p_all["ci95_low"], p_all["ci95_high"], p_all["cmh_p_cc"], INK_BLACK),
        ("Pooled (len-matched)", p_clean["cmh_or"], p_clean["ci95_low"], p_clean["ci95_high"], p_clean["cmh_p_cc"], C_CTRL),
        ("Pooled (fam x DB)", p_db["cmh_or"], p_db["ci95_low"], p_db["ci95_high"], p_db["cmh_p_cc"], C_CTRL_L),
    ])

    yr = np.arange(len(plot_rows))[::-1]
    ax.axvline(1.0, color=INK_BLACK, ls="--", lw=1.0, alpha=0.8)
    ax.axhline(2.5, color=REF_LINE, ls=":", lw=1.0)
    for yi, (lbl, orv, lo, hi, pval, col) in zip(yr, plot_rows):
        lo_c = max(lo, 0.04)
        hi_c = min(hi, 60.0)
        ax.plot([lo_c, hi_c], [yi, yi], color=col, lw=1.9)
        ax.scatter([orv], [yi], color=col, edgecolor=INK_BLACK, lw=0.7, s=46, zorder=3)
        ptxt = f"P={pval:.2f}" if pval >= 0.01 else f"P={pval:.3f}"
        ax.text(72.0, yi, f"{orv:.2f} ({ptxt})", va="center", ha="left", fontsize=11.8, color=INK)
    ax.set_xscale("log")
    ax.set_xlim(0.035, 850)
    ax.set_xticks([0.1, 0.5, 1, 2, 5, 10, 50])
    ax.set_xticklabels(["0.1", "0.5", "1", "2", "5", "10", "50"], fontsize=11.8)
    ax.set_yticks(yr)
    ax.set_yticklabels([r[0] for r in plot_rows], fontsize=11.8)
    ax.set_xlabel("Odds ratio, Triad+ vs. Triad- (95% CI)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Triad+ vs. Triad- ORs cross 1.0 in every family", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "B", x=-0.42, y=1.06, fontsize=18.0)

    # Panel C: Zorya / ZorC modular C-terminal cassette survey
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax)
    ls = d["deep_dive_zorya"]["large_scale_cterm_survey"]
    pgap = ls["RefSeq_PGAP_ZorC"]
    ds_rows = [
        ("RefSeq Type II ZorE\n(n=200; no ZorC)", [0.0, 0.0, 0.0, 0.0, 100.0]),
        (f"RefSeq PGAP ZorC\n(n={pgap['n_full']})", [
            100.0 * pgap["counts"].get("Cterm_wHTH_Za_Triad+(NYW)", 0) / pgap["n_full"],
            100.0 * pgap["counts"].get("Cterm_wHTH_Za_Triad-(mutated)", 0) / pgap["n_full"],
            100.0 * pgap["counts"].get("Cterm_Ecoli_8R68_globular", 0) / pgap["n_full"],
            100.0 * pgap["counts"].get("Cterm_other_nonZa(>=40aa)", 0) / pgap["n_full"],
            100.0 * pgap["counts"].get("Core_only_no_Cterm(<40aa)", 0) / pgap["n_full"],
        ]),
        ("RefSeq EH_Sign.\n(n=559)", [
            100.0 * ls["RefSeq_EH_Signature"]["counts"].get("Cterm_wHTH_Za_Triad+(NYW)", 0) / ls["RefSeq_EH_Signature"]["n_full"],
            100.0 * ls["RefSeq_EH_Signature"]["counts"].get("Cterm_wHTH_Za_Triad-(mutated)", 0) / ls["RefSeq_EH_Signature"]["n_full"],
            100.0 * ls["RefSeq_EH_Signature"]["counts"].get("Cterm_Ecoli_8R68_globular", 0) / ls["RefSeq_EH_Signature"]["n_full"],
            100.0 * ls["RefSeq_EH_Signature"]["counts"].get("Cterm_other_nonZa(>=40aa)", 0) / ls["RefSeq_EH_Signature"]["n_full"],
            100.0 * ls["RefSeq_EH_Signature"]["counts"].get("Core_only_no_Cterm(<40aa)", 0) / ls["RefSeq_EH_Signature"]["n_full"],
        ]),
        ("UniProt PF15611\n(n=525)", [
            100.0 * ls["UniProtKB_PF15611"]["counts"].get("Cterm_wHTH_Za_Triad+(NYW)", 0) / ls["UniProtKB_PF15611"]["n_full"],
            100.0 * ls["UniProtKB_PF15611"]["counts"].get("Cterm_wHTH_Za_Triad-(mutated)", 0) / ls["UniProtKB_PF15611"]["n_full"],
            100.0 * ls["UniProtKB_PF15611"]["counts"].get("Cterm_Ecoli_8R68_globular", 0) / ls["UniProtKB_PF15611"]["n_full"],
            100.0 * ls["UniProtKB_PF15611"]["counts"].get("Cterm_other_nonZa(>=40aa)", 0) / ls["UniProtKB_PF15611"]["n_full"],
            100.0 * ls["UniProtKB_PF15611"]["counts"].get("Core_only_no_Cterm(<40aa)", 0) / ls["UniProtKB_PF15611"]["n_full"],
        ]),
    ]
    cat_meta = [
        ("Z\u03b1 Triad+", C_FOCAL),
        ("Z\u03b1 mutated", C_FOCAL_L),
        ("8R68 globular", C_CTRL),
        ("Other (>=40 aa)", C_SEC_L),
        ("Core only", C_MUTED),
    ]
    ys = np.arange(len(ds_rows))
    lefts = np.zeros(len(ds_rows))
    for ci, (cname, ccol) in enumerate(cat_meta):
        vals = np.array([r[1][ci] for r in ds_rows])
        ax.barh(ys, vals, left=lefts, height=0.58, color=ccol, edgecolor=INK_BLACK, lw=0.55, label=cname)
        lefts += vals
    for yi, txt, col in [(3, "1.9%", C_FOCAL_D), (2, "5.5%", C_FOCAL_D), (1, "0.0%", INK), (0, "0.0%", INK)]:
        ax.text(101.6, yi, txt, va="center", ha="left", fontsize=11.8,
                fontweight="bold" if col == C_FOCAL_D else "normal", color=col)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in ds_rows], fontsize=11.8)
    ax.set_xlim(0, 118)
    ax.set_xlabel("Share of homologs (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Zorya / ZorC C-terminal architecture", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "C", x=-0.30, y=1.06, fontsize=18.0)
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.20), ncol=3, fontsize=11.8, frameon=False)

    # Panel D: CapK & Bacillota small-nuclease defense rates
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
    capk = d["deep_dive_capk"]["cohort_summary_by_status"]
    bars = [
        ("CapK Triad+ (n=26)", capk["Triad+"]["ext_def_island_pct"], f"15/26 ({capk['Triad+']['ext_def_island_pct']:.1f}%)", C_FOCAL),
        ("CapK broken (n=44)", capk["Triad-_mutated"]["ext_def_island_pct"], f"30/44 ({capk['Triad-_mutated']['ext_def_island_pct']:.1f}%)", C_SEC),
        ("CapK no Z\u03b1 (n=43)", capk["Triad-_noZa"]["ext_def_island_pct"], f"25/43 ({capk['Triad-_noZa']['ext_def_island_pct']:.1f}%)", C_CTRL),
        ("Small nuc P3 (n=10)", 0.0, "0/10 (0/9 untr.)", C_FOCAL),
        ("Small nuc P4 all (n=45)", 100.0 * 4 / 45, "4/45 (8.9%)", C_FOCAL_L),
        ("Small nuc P4 >=10 fl.", 100.0 * 4 / 31, "4/31 (12.9%)", C_SEC_L),
        ("Small nuc housekeep.", 50.0, "5/10 (PDF, ProRS)", C_CTRL_L),
    ]
    yb = np.arange(len(bars))[::-1]
    ax.axvline(ctrl_rate, color=INK_BLACK, ls="--", lw=1.0, alpha=0.7, zorder=1)
    ax.barh(yb, [b[1] for b in bars], height=0.58, color=[b[3] for b in bars], edgecolor=INK_BLACK, lw=0.7, zorder=2)
    ax.axhline(3.5, color=REF_LINE, ls=":", lw=0.95, zorder=1)
    for yi, (_, val, txt, _) in zip(yb, bars):
        ax.text(val + 1.8, yi, txt, va="center", ha="left", fontsize=11.8, color=INK, path_effects=HALO, zorder=4)
    ax.set_yticks(yb)
    ax.set_yticklabels([b[0] for b in bars], fontsize=11.8)
    ax.set_xlim(0, 114)
    ax.set_xlabel("Fraction of loci (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "CapK & small-nuclease defense rates", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.38, y=1.06, fontsize=18.0)

    fig.subplots_adjust(left=0.14, right=0.98, top=0.92, bottom=0.14)
    return save_pub_fig(fig, str(FIG / "fig3_defense_islands_and_operons"), dpi=300, min_pt=11.8)


# =============================================================================
# SUPPLEMENTARY FIGURE 3S: Full 9-row CMH Sensitivity Forest Plot
# =============================================================================
def make_fig3s(d):
    fig, ax = plt.subplots(figsize=(11.6, 7.0), facecolor=BG_WHITE)
    clean_ax(ax)
    enr = d["enrichment_analyses"]
    prim = enr["primary_defense_pm10_orfs_excl_self"]
    rows = [
        ("Triad+ vs. random bg (15.5%)", prim["Triad_pos_vs_CTRL_fisher"]["odds_ratio_raw"],
         prim["Triad_pos_vs_CTRL_fisher"]["ci95_low"], prim["Triad_pos_vs_CTRL_fisher"]["ci95_high"],
         prim["Triad_pos_vs_CTRL_fisher"]["fisher_p"], C_CTRL),
        ("Triad- vs. random bg (15.5%)", prim["all_Triad_neg_vs_CTRL_fisher"]["odds_ratio_raw"],
         prim["all_Triad_neg_vs_CTRL_fisher"]["ci95_low"], prim["all_Triad_neg_vs_CTRL_fisher"]["ci95_high"],
         prim["all_Triad_neg_vs_CTRL_fisher"]["fisher_p"], C_CTRL_L),
        ("CMH: Primary (+-10 ORFs)", prim["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         prim["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"], prim["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         prim["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_FOCAL),
        ("CMH: Length-matched", prim["cmh_clean_excl_smallnuc_noZa"]["cmh_or"],
         prim["cmh_clean_excl_smallnuc_noZa"]["ci95_low"], prim["cmh_clean_excl_smallnuc_noZa"]["ci95_high"],
         prim["cmh_clean_excl_smallnuc_noZa"]["cmh_p_cc"], C_FOCAL),
        ("CMH: Family x RefSeq/INSDC", prim["cmh_clean_by_family_and_source_db"]["cmh_or"],
         prim["cmh_clean_by_family_and_source_db"]["ci95_low"], prim["cmh_clean_by_family_and_source_db"]["ci95_high"],
         prim["cmh_clean_by_family_and_source_db"]["cmh_p_cc"], C_FOCAL_L),
        ("CMH: vs. broken-triad Z\u03b1", prim["cmh_Triad_pos_vs_mutated"]["cmh_or"],
         prim["cmh_Triad_pos_vs_mutated"]["ci95_low"], prim["cmh_Triad_pos_vs_mutated"]["ci95_high"],
         prim["cmh_Triad_pos_vs_mutated"]["cmh_p_cc"], C_SEC),
        ("CMH: +-5 ORFs", enr["sens_defense_pm5_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         enr["sens_defense_pm5_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"],
         enr["sens_defense_pm5_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         enr["sens_defense_pm5_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_SLATE),
        ("CMH: +-15 kb window", enr["sens_defense_pm15kb"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         enr["sens_defense_pm15kb"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"],
         enr["sens_defense_pm15kb"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         enr["sens_defense_pm15kb"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_SLATE),
        ("CMH: HMM-only (+-10 ORFs)", enr["sens_defense_hmm_only_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         enr["sens_defense_hmm_only_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"],
         enr["sens_defense_hmm_only_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         enr["sens_defense_hmm_only_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_SLATE),
        ("CMH: Strict Z\u03b1 >=40 bits", enr["sens_defense_strict_za40_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         enr["sens_defense_strict_za40_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"],
         enr["sens_defense_strict_za40_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         enr["sens_defense_strict_za40_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_SLATE),
        ("CMH: Excl. TA systems", enr["primary_defense_non_ta_pm10_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         enr["primary_defense_non_ta_pm10_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"],
         enr["primary_defense_non_ta_pm10_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         enr["primary_defense_non_ta_pm10_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_SLATE),
    ]
    yr = np.arange(len(rows))[::-1]
    ax.axvline(1.0, color=INK_BLACK, ls="--", lw=1.0, alpha=0.8)
    ax.axhline(8.5, color=REF_LINE, ls=":", lw=1.0)
    for yi, (lbl, orv, lo, hi, pval, col) in zip(yr, rows):
        ax.plot([lo, hi], [yi, yi], color=col, lw=2.0)
        ax.scatter([orv], [yi], color=col, edgecolor=INK_BLACK, lw=0.7, s=48, zorder=3)
        ptxt = f"P={pval:.1e}" if pval < 0.001 else f"P={pval:.2f}"
        ax.text(17.5, yi, f"{orv:.2f} ({ptxt})", va="center", ha="left", fontsize=11.8, color=INK)
    ax.set_xscale("log")
    ax.set_xlim(0.32, 175)
    ax.set_xticks([0.5, 1, 2, 5, 10])
    ax.set_xticklabels(["0.5", "1.0", "2", "5", "10"], fontsize=11.8)
    ax.set_yticks(yr)
    ax.set_yticklabels([r[0] for r in rows], fontsize=11.8)
    ax.set_xlabel("Odds ratio (95% CI, log scale; 498 loci + 84 ctrls)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Supplementary Figure 3S: Full CMH sensitivity sweep", pad=12.0, fontsize=13.5)
    fig.subplots_adjust(left=0.33, right=0.97, top=0.90, bottom=0.13)
    return save_pub_fig(fig, str(FIG / "fig3s_cmh_sensitivity"), dpi=300, min_pt=11.8)


# =============================================================================
# FIGURE 4: Pillar 4 — Phages, Promoter Orientation, Real-Unit F#2 & MAG Quality
# =============================================================================
def make_fig4(f, fg):
    fig = plt.figure(figsize=(16.8, 12.2), facecolor=BG_WHITE)
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.42)
    f1 = f["followup_1_zdna_substrates_and_avoidance"]
    ph = f1["phages"]
    hg = ph["by_host_group"]
    f2 = f["followup_2_biofilm_extracellular_nuclease"]
    tax = f["taxonomic_breadth_and_assembly_quality"]

    # Panel A: Phage Z-DNA propensity (z15 O/E) across 7 host groups
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax)
    lbl_map = {
        "Paenibacillus_phage": "Paenibacillus",
        "Pseudomonas_phage": "Pseudomonas",
        "Acinetobacter_phage": "Acinetobacter",
        "Escherichia_phage": "Escherichia",
        "Marinomonas_marine_phage": "Marinomonas",
        "Bacillus_phage": "Bacillus",
        "Clostridium_phage": "Clostridium",
    }
    order = sorted([(k, lbl_map[k]) for k in lbl_map], key=lambda kv: hg[kv[0]]["z15_OE"])
    y = np.arange(len(order))[::-1]
    oes = [hg[k]["z15_OE"] for k, _ in order]
    ns = [hg[k]["n"] for k, _ in order]
    z15m = ph["metrics_vs_dinuc_shuffle"]["z15_dG_le_15"]
    pooled = z15m["pooled_OE"]
    ax.axvline(1.0, color=INK_BLACK, ls="--", lw=1.0, alpha=0.8, label="Dinuc. null (1.0)")
    ax.axvline(pooled, color=C_FOCAL, ls=":", lw=1.5, label=f"Pooled = {pooled:.2f}")
    ax.barh(y, oes, height=0.60, color=C_FOCAL, edgecolor=INK_BLACK, lw=0.7)
    for yi, oe, n in zip(y, oes, ns):
        ax.text(oe + 0.02, yi, f"{oe:.2f} (n={n})", va="center", ha="left", fontsize=11.8, color=INK, path_effects=HALO)
    ax.set_yticks(y)
    ax.set_yticklabels([lbl for _, lbl in order], fontsize=11.8)
    ax.set_xlim(0, 1.30)
    ax.set_xlabel(r"Observed / expected Z-tracts ($\Delta$G $\leq$ 15)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Phage Z-DNA propensity (144 phages)", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "A", x=-0.26, y=1.06, fontsize=18.0)
    ax.legend(loc="lower right", bbox_to_anchor=(0.98, 0.04), fontsize=11.8, frameon=False)

    # Panel B: Divergent vs Tandem vs Convergent intergenic O/E
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax)
    fp = fg["check_F1_divergent_tandem_convergent"]["phages_144"]["by_orientation"]
    fh = fg["check_F1_divergent_tandem_convergent"]["host_pairs_21"]["pooled_all_42_genomes"]["by_orientation"]
    orients = [("divergent", "Divergent\n(<- | ->)"), ("tandem", "Tandem\n(-> | ->)"), ("convergent", "Convergent\n(-> | <-)")]
    xo = np.arange(len(orients))
    wo = 0.20
    pv_18 = [fp[k]["z18_pooled_OE"] for k, _ in orients]
    hv_18 = [fh[k]["z18_pooled_OE"] for k, _ in orients]
    pv_15 = [fp[k]["z15_pooled_OE"] for k, _ in orients]
    hv_15 = [fh[k]["z15_pooled_OE"] for k, _ in orients]
    ax.axhline(1.0, color=INK_BLACK, ls="--", lw=1.0, alpha=0.8)
    ax.bar(xo - 1.5 * wo, pv_18, width=wo, color=C_FOCAL, edgecolor=INK_BLACK, lw=0.65, label=r"Phages ($\Delta$G $\leq$ 18)")
    ax.bar(xo - 0.5 * wo, hv_18, width=wo, color=C_CTRL, edgecolor=INK_BLACK, lw=0.65, label=r"Hosts ($\Delta$G $\leq$ 18)")
    ax.bar(xo + 0.5 * wo, pv_15, width=wo, color=C_FOCAL_L, edgecolor=INK_BLACK, lw=0.65, label=r"Phages ($\Delta$G $\leq$ 15)")
    ax.bar(xo + 1.5 * wo, hv_15, width=wo, color=C_CTRL_L, edgecolor=INK_BLACK, lw=0.65, label=r"Hosts ($\Delta$G $\leq$ 15)")
    ax.set_xticks(xo)
    ax.set_xticklabels([lbl for _, lbl in orients], fontsize=11.8)
    ax.set_ylim(0, 2.55)
    ax.set_ylabel("Per-interval dinuc-norm. O/E", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "No Z-tract depletion at divergent promoters", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "B", x=-0.16, y=1.06, fontsize=18.0)
    ax.legend(loc="upper right", ncol=1, fontsize=11.8, frameon=False)

    # Panel C: 4 native-unit mini-panels
    gs_c = GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[1, 0], hspace=0.65, wspace=0.58)
    sn = f2["smallnuc_strict_240_270"]
    ext = f2["extracellular_secreted_subset_12"]
    cyt = f2["cytoplasmic_nuclease_benchmarks_15"]
    lbls3 = ["Sec.", "Small", "Cyto."]
    cols3 = [C_CTRL, C_FOCAL, C_SLATE]

    ax1 = fig.add_subplot(gs_c[0, 0])
    clean_ax(ax1)
    add_panel_label(ax1, "C", x=-0.42, y=1.20, fontsize=18.0)
    vals1 = [ext["any_signal_pct"], sn["any_signal_pct"], cyt["any_signal_pct"]]
    ax1.bar([0, 1, 2], vals1, width=0.62, color=cols3, edgecolor=INK_BLACK, lw=0.65)
    for xi, v in enumerate(vals1):
        ax1.text(xi, v + 3.5, f"{v:.1f}%" if v < 10 else f"{v:.0f}%", ha="center", va="bottom", fontsize=11.8, color=INK)
    ax1.set_xticks([0, 1, 2]); ax1.set_xticklabels(lbls3, fontsize=11.8)
    ax1.set_ylim(0, 108); ax1.set_ylabel("%", fontsize=12.0, fontweight="bold")
    set_panel_title(ax1, "Signal peptide", pad=8.0, fontsize=13.5)

    ax2 = fig.add_subplot(gs_c[0, 1])
    clean_ax(ax2)
    vals2 = [ext["cys_pct_median"], sn["cys_pct_median"], cyt["cys_pct_median"]]
    ax2.bar([0, 1, 2], vals2, width=0.62, color=cols3, edgecolor=INK_BLACK, lw=0.65)
    for xi, v in enumerate(vals2):
        ax2.text(xi, v + 0.14, f"{v:.2f}%", ha="center", va="bottom", fontsize=11.8, color=INK)
    ax2.set_xticks([0, 1, 2]); ax2.set_xticklabels(lbls3, fontsize=11.8)
    ax2.set_ylim(0, 4.1); ax2.set_ylabel("Cys (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax2, "Cys content", pad=8.0, fontsize=13.5)

    ax3 = fig.add_subplot(gs_c[1, 0])
    clean_ax(ax3)
    vals3 = [ext["charge_pH55_median"], sn["charge_pH55_median"], cyt["charge_pH55_median"]]
    ax3.axhline(0, color=INK_BLACK, lw=0.85)
    ax3.bar([0, 1, 2], vals3, width=0.62, color=cols3, edgecolor=INK_BLACK, lw=0.65)
    for xi, v in enumerate(vals3):
        va = "bottom" if v >= 0 else "top"
        off = 0.5 if v >= 0 else -0.5
        ax3.text(xi, v + off, f"{v:+.1f}", ha="center", va=va, fontsize=11.8, color=INK)
    ax3.set_xticks([0, 1, 2]); ax3.set_xticklabels(lbls3, fontsize=11.8)
    ax3.set_ylim(-7.5, 7.8); ax3.set_ylabel("Charge", fontsize=12.0, fontweight="bold")
    set_panel_title(ax3, "Net charge pH 5.5", pad=8.0, fontsize=13.5)

    ax4 = fig.add_subplot(gs_c[1, 1])
    clean_ax(ax4)
    nb_rows = [
        ("Holin", 0, C_SLATE),
        ("DNase", 0, C_SLATE),
        ("Operon", 2, C_SEC),
        ("Def. P3", 4, C_FOCAL),
        ("Repair", 13, C_CTRL_L),
    ]
    yn = np.arange(len(nb_rows))
    ax4.barh(yn, [r[1] for r in nb_rows], height=0.60, color=[r[2] for r in nb_rows], edgecolor=INK_BLACK, lw=0.6)
    for yi, (_, v, _) in zip(yn, nb_rows):
        ax4.text(v + 0.6, yi, f"{v}/45", va="center", ha="left", fontsize=11.8, color=INK)
    ax4.set_yticks(yn); ax4.set_yticklabels([r[0] for r in nb_rows], fontsize=11.8)
    ax4.set_xlim(0, 22.0); ax4.set_xlabel("Loci (/45)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax4, "Follow-up #2 loci", pad=8.0, fontsize=13.5)

    # Panel D: Taxonomic & MAG assembly-quality audit
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax)
    nu = tax["ncbi_union_triad_census"]
    sm = tax["smallnuc_172_assembly_quality"]
    st_rows = [
        ("NCBI phyla: all (n=425)", 100.0, f"{nu['phyla_total']} phyla", C_SEC),
        ("NCBI phyla: >=100 kb", 100.0 * nu["phyla_ge_100kb_or_complete"] / nu["phyla_total"], f"{nu['phyla_ge_100kb_or_complete']}/{nu['phyla_total']} (+1 uncl.)", C_SEC_L),
        ("NCBI phyla: chr >=500 kb", 100.0 * nu["phyla_complete_chrom_ge500kb"] / nu["phyla_total"], f"{nu['phyla_complete_chrom_ge500kb']}/{nu['phyla_total']}", C_FOCAL),
        ("Small nuc: MAG (n=168)", sm["mag_pct"], f"{sm['mag_derived_from_metagenome']}/168 ({sm['mag_pct']:.1f}%)", C_FOCAL),
        ("Small nuc: Contig-level", 100.0 * sm["assembly_status"]["Contig"] / sm["assemblies_matched"], f"{sm['assembly_status']['Contig']}/168 ({100.0 * sm['assembly_status']['Contig'] / sm['assemblies_matched']:.1f}%)", C_FOCAL_L),
        ("Small nuc: Complete", 100.0 * sm["assembly_status"]["Complete Genome"] / sm["assemblies_matched"], f"{sm['assembly_status']['Complete Genome']}/168 ({100.0 * sm['assembly_status']['Complete Genome'] / sm['assemblies_matched']:.1f}%)", C_CTRL),
    ]
    yt = np.arange(len(st_rows))[::-1]
    ax.barh(yt, [r[1] for r in st_rows], height=0.58, color=[r[3] for r in st_rows], edgecolor=INK_BLACK, lw=0.7)
    ax.axhline(2.5, color=REF_LINE, ls="--", lw=0.95)
    for yi, (_, v, lbl, _) in zip(yt, st_rows):
        ax.text(v + 2.0, yi, lbl, va="center", ha="left", fontsize=11.8, color=INK)
    ax.set_yticks(yt)
    ax.set_yticklabels([r[0] for r in st_rows], fontsize=11.8)
    ax.set_xlim(0, 152)
    ax.set_xlabel("Fraction retained (%)", fontsize=12.0, fontweight="bold")
    set_panel_title(ax, "Taxonomic breadth & MAG quality", pad=14.0, fontsize=13.5)
    add_panel_label(ax, "D", x=-0.38, y=1.06, fontsize=18.0)

    fig.subplots_adjust(left=0.14, right=0.98, top=0.92, bottom=0.09)
    return save_pub_fig(fig, str(FIG / "fig4_followups_and_taxonomy"), dpi=300, min_pt=11.8)


def main():
    apply_pub_style()
    s, h, d, f, abc, de, fg = load_all()
    outputs = [
        make_fig0_3d(),
        make_fig1(s, abc),
        make_fig2(h),
        make_fig3(d, de),
        make_fig3s(d),
        make_fig4(f, fg),
    ]
    for png, svg in outputs:
        print(f"WROTE {png}  |  {svg}")


if __name__ == "__main__":
    main()
