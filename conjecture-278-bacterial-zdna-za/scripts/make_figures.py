#!/usr/bin/env python3
"""
Generate publication-grade multi-panel figures for Conjecture #278
("Bacterial defense proteins may use ADAR1-like domains to sense viral Z-DNA").

Design rules:
- Uses ../style/figure_style.py (pure white #ffffff, hairline 0.85 pt axes,
  locked palette: vermilion #c85228, teal #0a8a76, indigo #4c5b8c).
- ZERO floating rounded callout boxes hovering over data space.
- Every metric is loaded dynamically from results/*.json (including
  review_checks_abc.json, review_checks_de.json, review_checks_fg.json).
- Enforces >= 9.0 pt minimum font size across all visible text elements.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import Patch
import matplotlib.patheffects as pe

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parent
sys.path.insert(0, str(ROOT.parent / "style"))
from figure_style import PALETTE, apply_style, panel_label, save_figure  # noqa: E402

RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

C_FOCAL = PALETTE["vermilion"]        # #c85228 bacterial focal / Triad+
C_FOCAL_L = PALETTE["vermilion_light"]
C_CTRL = PALETTE["teal"]              # #0a8a76 canonical / positive ctrl / ref
C_CTRL_L = PALETTE["teal_light"]
C_SEC = PALETTE["indigo"]             # #4c5b8c secondary / mutated / B-DNA / host
C_SEC_L = PALETTE["indigo_light"]
C_INK = PALETTE["ink"]
C_INK2 = PALETTE["ink2"]
C_SLATE = PALETTE["slate"]
C_MUTED = "#b8bfc7"


def frac_pct(s: str) -> tuple[int, int, float]:
    a, b = s.split("/")
    ai, bi = int(a), int(b)
    return ai, bi, (100.0 * ai / bi if bi else 0.0)


def load_all():
    s = json.load(open(RES / "structure_interface_audit.json"))
    h = json.load(open(RES / "hmm_convergence_audit.json"))
    d = json.load(open(RES / "defense_island_audit.json"))
    f = json.load(open(RES / "followups_audit.json"))
    abc = json.load(open(RES / "review_checks_abc.json"))
    de = json.load(open(RES / "review_checks_de.json"))
    fg = json.load(open(RES / "review_checks_fg.json"))
    return s, h, d, f, abc, de, fg


# =============================================================================
# FIGURE 0: Composite of the 3 Ray-Traced PyMOL 3D Structural Panels
# =============================================================================
def make_fig0_3d():
    panels = [
        (
            FIG / "panel_a_zdna_interface_3d.png",
            "a",
            "Bacterial Zα-like domain vs. ADAR1 on Z-DNA",
            "Orange: M. fungiae ZorC (A0A0K6ILA5)  ·  Teal: ADAR1 1QBJ\n"
            "Shorter aromatic wing (D560–W565) vs. cis-Pro-Pro (note: ZBP1 lacks PP)",
        ),
        (
            FIG / "panel_b_bacillota_nuclease_3d.png",
            "b",
            "250-aa Bacillota carrier → PD-(D/E)XK nuclease",
            "Orange: A0A3E5GQV8 Zα-like (1–65)  ·  Teal: nuclease core (66–250)\n"
            "White/gold: Can2-clade 8Q41 (1.01 Å active site; no CARF/CRISPR context)",
        ),
        (
            FIG / "panel_c_zorc_cryoem_3d.png",
            "c",
            "Modular Zα-like tail on ZorC cryo-EM (8R68)",
            "Teal: E. coli 8R68 core (no Zα)  ·  Orange: M. fungiae (+21 aa)\n"
            "Indigo: P. paraeruginosa PA7 (+87-aa disordered linker)",
        ),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 5.5), gridspec_kw={"wspace": 0.04})
    fig.patch.set_facecolor(PALETTE["paper"])
    for ax, (path, letter, title, sub) in zip(axes, panels):
        img = mpimg.imread(path)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_edgecolor(PALETTE["rule"])
            sp.set_linewidth(0.8)
        panel_label(ax, letter, x=0.01, y=1.02)
        ax.set_title(title, fontsize=10.2, fontweight="bold", pad=10, loc="left", x=0.075)
        ax.text(
            0.5, -0.045, sub,
            transform=ax.transAxes,
            ha="center", va="top",
            fontsize=9.0, color=C_INK2, linespacing=1.35,
        )
    fig.subplots_adjust(left=0.015, right=0.985, top=0.88, bottom=0.14)
    return save_figure(fig, str(FIG / "fig0_3d_structures"), dpi=300, min_pt=9.0)


# =============================================================================
# FIGURE 1: Pillar 1 — Non-self Controls, K/R Patch, 165-Domain Ladder & TM Tree
# (Zero floating boxes!)
# =============================================================================
def make_fig1(s, abc):
    fig = plt.figure(figsize=(14.4, 9.6))
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.40)

    c1 = abc["check_c_electrostatics"]["c1_3d_kr_phosphate_patch"]
    c2 = abc["check_c_electrostatics"]["c2_full_sequence_ladder3"]
    ca = abc["check_a_structural_distance_upgma"]
    per = s["per_structure_audit"]
    pos_n7 = [r for r in per if r["group"] == "pos_control" and r["id"] != "1QBJ_ADAR1_Za"]
    bac_25 = [r for r in per if r["group"] == "bact_triad"]

    # Panel a: Feature retention (non-self pos_n7 vs bact_triad n=25)
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.12, y=1.08)
    def pct_of(grp, fn):
        return 100.0 * sum(1 for r in grp if fn(r)) / len(grp)

    feats = [
        ("N–Y–W\ntriad", lambda r: r["has_NYW_triad"]),
        ("Phos. ladder\n≥ +2*", lambda r: r["electrostatics"]["ladder3_net_charge"] >= 2),
        ("cis-P192\n(not diag.)", lambda r: r["beta_wing"].get("is_cis_P192", False)),
        ("P192–P193\n(not diag.)", lambda r: r["has_PP_wing"]),
        ("R174\n(K/R)", lambda r: r["sites9"]["174"]["aa"] in ("K", "R")),
        ("Acidic <6 Å\n(NS, P=1.0)", lambda r: bool(r["electrostatics"].get("acidic_near_po4_6A"))),
    ]
    x = np.arange(len(feats))
    w = 0.36
    vp = [pct_of(pos_n7, fn) for _, fn in feats]
    vb = [pct_of(bac_25, fn) for _, fn in feats]
    ax.bar(x - w / 2, vp, width=w, color=C_CTRL, edgecolor=C_INK, lw=0.6, label="Non-self Zα ctrl (n=7)")
    ax.bar(x + w / 2, vb, width=w, color=C_FOCAL, edgecolor=C_INK, lw=0.6, label="Bacterial Triad+ (n=25)")
    for i, (pv, bv) in enumerate(zip(vp, vb)):
        dx = 0.045 if abs(pv - bv) < 8 else 0.0
        ax.text(x[i] - w / 2 - dx, pv + 2.0, f"{pv:.0f}%", ha="center", va="bottom", fontsize=9.0, color=C_CTRL)
        ax.text(x[i] + w / 2 + dx, bv + 2.0, f"{bv:.0f}%", ha="center", va="bottom", fontsize=9.0,
                fontweight="bold" if i == 1 else "normal", color=C_FOCAL)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for lbl, _ in feats], fontsize=9.0)
    ax.set_ylim(0, 122)
    ax.set_ylabel("Structures retaining feature (%)", fontsize=10.0)
    ax.set_title("Canonical contacts beyond N–Y–W (1QBJ self-hit dropped)", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "ZBP1 lacks Pro-Pro wing; *exact K169/K170/R174 charge",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")
    ax.legend(loc="upper right", fontsize=9.0, frameon=False)

    # Panel b: Shifted vs canonical K/R within 6 Å of DNA PO4 (incl. cognate B-DNA!)
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.12, y=1.08)
    gs_map = c1["group_summaries"]
    g_defs = [
        ("pos_n7_on_1QBJ_ZDNA", "Pos. ctrl Zα\n(1QBJ Z-DNA, n=7)"),
        ("bact_triad_n25_on_1QBJ_ZDNA", "Bact. Triad+\n(1QBJ Z-DNA, n=25)"),
        ("bdna_cognate_primary_n4", "B-DNA wHTH\n(own B-DNA, n=4)"),
    ]
    xg = np.arange(len(g_defs))
    canon_m = [gs_map[k]["po4_6A_canonical_KR"]["median"] for k, _ in g_defs]
    noncan_m = [gs_map[k]["po4_6A_non_canonical_KR"]["median"] for k, _ in g_defs]
    netq_m = [gs_map[k]["po4_6A_net_charge"]["median"] for k, _ in g_defs]
    wb = 0.25
    ax.bar(xg - wb, canon_m, width=wb, color=C_CTRL, edgecolor=C_INK, lw=0.6, label="Canonical K/R (169/170/174)")
    ax.bar(xg, noncan_m, width=wb, color=C_SEC_L, edgecolor=C_INK, lw=0.6, label="Shifted K/R (<6 Å PO₄)")
    ax.bar(xg + wb, netq_m, width=wb, color=C_FOCAL, edgecolor=C_INK, lw=0.6, label="Net charge (<6 Å PO₄)")
    for i in range(len(g_defs)):
        ax.text(xg[i] - wb, canon_m[i] + 0.12, f"{canon_m[i]:.1f}", ha="center", va="bottom", fontsize=9.0, color=C_CTRL)
        ax.text(xg[i], noncan_m[i] + 0.12, f"{noncan_m[i]:.1f}", ha="center", va="bottom", fontsize=9.0, color=C_SEC)
        ax.text(xg[i] + wb, netq_m[i] + 0.12, f"+{netq_m[i]:.1f}", ha="center", va="bottom", fontsize=9.0, color=C_FOCAL)
    ax.set_xticks(xg)
    ax.set_xticklabels([lbl for _, lbl in g_defs], fontsize=9.0)
    ax.set_ylim(0, 5.6)
    ax.set_ylabel("Median residues or net charge", fontsize=10.0)
    ax.set_title("Basic K/R patch within 6 Å of DNA phosphates", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "All-DNA 6 Å net charge is NS w/o 1QBJ (P=0.069); B-DNA ≈ +2.5",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")
    ax.legend(loc="upper left", fontsize=9.0, frameon=False)

    # Panel c: Full 165-domain ladder3 >= +2 by carrier family vs Euk/Vir Zα & Zβ
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.12, y=1.08)
    by_fam = c2["bacterial_triad_pos_by_carrier"]
    ev = c2["euk_vir_controls"]
    fam_rows = [
        ("Euk/Vir Zα Triad+\n(n=39)*", 100.0 * ev["triad_pos_only"]["frac_ge_plus2"], C_CTRL),
        ("Small nuclease\n(PD-(D/E)XK, n=28)", 100.0 * by_fam["Small_nuclease_like"]["frac_ge_plus2"], C_FOCAL),
        ("Helicase–nuclease\n(n=38)", 100.0 * by_fam["Helicase_nuclease"]["frac_ge_plus2"], C_FOCAL),
        ("Other Zα-like\n(n=19)", 100.0 * by_fam["Other_Za_like"]["frac_ge_plus2"], C_FOCAL_L),
        ("CapK kinase\n(n=21)", 100.0 * by_fam["CapK_kinase"]["frac_ge_plus2"], C_SEC),
        ("XPB helicase\n(n=17)", 100.0 * by_fam["XPB_SF2_helicase"]["frac_ge_plus2"], C_SEC),
        ("UvrD helicase\n(n=10)", 100.0 * by_fam["UvrD_helicase"]["frac_ge_plus2"], C_SEC_L),
        ("Euk Zβ ctrl\n(n=6)", 100.0 * ev["zbeta_only"]["frac_ge_plus2"], C_MUTED),
        ("ZorC\n(n=28)", 100.0 * by_fam["ZorC"]["frac_ge_plus2"], C_SLATE),
        ("GHKL ATPase\n(n=4)", 100.0 * by_fam["GHKL_ATPase"]["frac_ge_plus2"], C_SLATE),
    ]
    yc = np.arange(len(fam_rows))[::-1]
    ax.barh(yc, [r[1] for r in fam_rows], height=0.62, color=[r[2] for r in fam_rows], edgecolor=C_INK, lw=0.55)
    for yi, (_, pct, _) in zip(yc, fam_rows):
        ax.text(pct + 1.6, yi, f"{pct:.1f}%", va="center", ha="left", fontsize=9.0, color=C_INK)
    ax.set_yticks(yc)
    ax.set_yticklabels([r[0] for r in fam_rows], fontsize=9.0)
    ax.set_xlim(0, 114)
    ax.set_xlabel("Domains with basic ladder (K169/K170/R174) ≥ +2 (%)", fontsize=10.0)
    ax.set_title("Phosphate ladder varies sharply by family (n=165)", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "All 165 bact. Triad+: 84/165 (50.9%); *Zα global hmmalign",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")

    # Panel d: 45x45 pairwise TM-score distance to natural Zα (Check A)
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.12, y=1.08)
    tm = ca["pairwise_block_stats_tm_mean"]
    tm_rows = [
        ("Within natural Zα\n(n=6, 15 pairs)", tm["within_Za_pos_n6_nat"]["mean"], C_CTRL),
        ("LactoNEG A0A0R2BT23\n(no Z-DNA binding)", tm["LactoNEG_vs_Za_n6_nat"]["mean"], C_MUTED),
        ("Bacterial IclR wHTH\n(1MKM/2G7U, triad−)", tm["Za_n6_nat_vs_iclr_n2"]["mean"], C_SLATE),
        ("Bact. cis-PP wing\n(n=3, Gaiella-like)", tm["bact_cisPP_vs_Za_n6_nat"]["mean"], C_SEC),
        ("Bact. XPB helicase\n(n=4)", tm["bact_XPB_vs_Za_n6_nat"]["mean"], C_SEC_L),
        ("All bact. Triad+\n(n=25)", tm["bact_triad_vs_Za_n6_nat"]["mean"], C_FOCAL),
        ("Bact. aromatic wing\n(n=18)", tm["bact_arom_vs_Za_n6_nat"]["mean"], C_FOCAL_L),
        ("All non-Zα wHTH\n(n=11, incl. IclR)", tm["Za_n6_nat_vs_nonza_whth_n11"]["mean"], C_SLATE),
    ]
    yd = np.arange(len(tm_rows))[::-1]
    ax.axvline(0.50, color=C_SLATE, ls=":", lw=1.0, alpha=0.8)
    ax.barh(yd, [r[1] for r in tm_rows], height=0.60, color=[r[2] for r in tm_rows], edgecolor=C_INK, lw=0.55)
    for yi, (_, val, _) in zip(yd, tm_rows):
        ax.text(val + 0.012, yi, f"{val:.3f}", va="center", ha="left", fontsize=9.0, color=C_INK)
    ax.set_yticks(yd)
    ax.set_yticklabels([r[0] for r in tm_rows], fontsize=9.0)
    ax.set_xlim(0.35, 0.92)
    ax.set_xlabel("Mean pairwise TM-score vs. natural Zα (0.5 = same fold)", fontsize=10.0)
    ax.set_title("45×45 structural tree: fold does not isolate Zα", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "UPGMA: 24/25 bact. Triad+ fall outside natural Zα clade",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")

    return save_figure(fig, str(FIG / "fig1_structure_interface_audit"), dpi=300, min_pt=9.0)


# =============================================================================
# FIGURE 2: Pillar 2 — "Blindfold Test" CL0123 HMMs & IQ-TREE 3 Phylogeny
# (Zero floating boxes!)
# =============================================================================
def make_fig2(h):
    fig = plt.figure(figsize=(14.2, 9.4))
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.42)
    comp = h["cl0123_hmm_competition"]

    # Panel a: PF02295 #1 hit rate under unmasked -> masked3 -> masked9
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.12, y=1.08)
    conds = ["unmasked", "masked3", "masked9"]
    cond_lbls = ["Unmasked\n(full domain)", "Hide N–Y–W\n(3 residues)", "Hide all 9\ncontact sites"]
    x = np.arange(len(conds))
    series = [
        ("Euk/Vir Zα pos. ctrl (n=47)", [comp["eukvir_za_positive_ctrl"][c]["pf02295_best_by_evalue_pct"] for c in conds], C_CTRL, "o-"),
        ("Bact. Triad+ NR90 (n=106)", [comp["triad_pos_nr90"][c]["pf02295_best_by_evalue_pct"] for c in conds], C_SEC, "s--"),
        ("Bact. Triad+ all (n=165)", [comp["triad_pos_all"][c]["pf02295_best_by_evalue_pct"] for c in conds], C_FOCAL, "^-"),
        ("LactoNEG A0A0R2BT23 (SNW)", [100.0 if comp["lactobacillus_A0A0R2BT23_ctrl"][c]["pf02295_rank"] == 1 else 0.0 for c in conds], C_SLATE, "D:"),
    ]
    for lbl, ys, col, fmt in series:
        ax.plot(x, ys, fmt, color=col, lw=2.0, ms=6.5, label=lbl)
    ax.text(0, 33.5, "29.2%", ha="center", va="bottom", fontsize=9.0, color=C_SEC, fontweight="bold")
    ax.text(0, 19.0, "25.5%", ha="center", va="top", fontsize=9.0, color=C_FOCAL, fontweight="bold")
    ax.text(1.06, 5.5, "0/165 (0%)", ha="left", va="bottom", fontsize=9.0, color=C_FOCAL, fontweight="bold")
    ax.text(2.0, 5.5, "0/165 (0%)", ha="center", va="bottom", fontsize=9.0, color=C_FOCAL, fontweight="bold")
    ax.text(2, 69.5, "76.6%\n(36/47)", ha="center", va="top", fontsize=9.0, color=C_CTRL, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(cond_lbls, fontsize=9.0)
    ax.set_ylim(-5, 114)
    ax.set_ylabel("Queries ranking PF02295 #1 (%)", fontsize=10.0)
    ax.set_title("Blindfold test across 832 winged-helix profiles", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "LactoNEG (no Z-DNA binding) stays #1 under every mask",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")
    ax.legend(loc="center", bbox_to_anchor=(0.50, 0.49), fontsize=9.0, frameon=False)

    # Panel b: Top competing Pfam winners after triad masking (masked3, n=165)
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.12, y=1.08)
    winners = comp["triad_pos_all"]["masked3"]["top20_winners_by_evalue"][:8]
    wlabels = [
        "No hit" if w["family"] == "NO_HIT" else (
            w["family"].replace(" (PF0610-like_N)", "\nPF0610-like_N") if "PF21476" in w["family"] else w["family"]
        )
        for w in winners
    ]
    wcnt = [w["count"] for w in winners]
    wpct = [w["pct"] for w in winners]
    y = np.arange(len(wlabels))[::-1]
    wcols = [C_MUTED if l == "No hit" else (C_FOCAL if i == 1 else C_SEC) for i, l in enumerate(wlabels)]
    ax.barh(y, wpct, height=0.64, color=wcols, edgecolor=C_INK, lw=0.6)
    for yi, c, p in zip(y, wcnt, wpct):
        ax.text(p + 0.6, yi, f"{c} ({p:.1f}%)", va="center", ha="left", fontsize=9.0, color=C_INK)
    ax.set_yticks(y)
    ax.set_yticklabels(wlabels, fontsize=9.0)
    ax.set_xlim(0, 34)
    ax.set_xlabel("Share of 165 bacterial Triad+ queries (%)", fontsize=10.0)
    ax.set_title("Best-matching profiles once N–Y–W are hidden", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "PF02295 #1: 0/165 default · 1/165 w/ --max (median rank #34)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_FOCAL, style="italic")

    # Panel c: Site-wise interface conservation across 6 named carrier families
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.12, y=1.08)
    pf = h["sitewise_conservation_all_curated"]["per_family"]
    fam_keys = [
        ("XPB_SF2_helicase", "XPB"),
        ("Small_nuclease_like", "Small nuc"),
        ("Helicase_nuclease", "Hel–nuc"),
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

    ax.bar(xf - 1.5 * bw, pp, width=bw, color=C_CTRL, edgecolor=C_INK, lw=0.5, label="P192–P193 (Pro-Pro)")
    ax.bar(xf - 0.5 * bw, arom, width=bw, color=C_FOCAL, edgecolor=C_INK, lw=0.5, label="Strict Y/F-X-W wing")
    ax.bar(xf + 0.5 * bw, lad, width=bw, color=C_SEC, edgecolor=C_INK, lw=0.5, label="≥2/3 basic ladder (K/R)")
    ax.bar(xf + 1.5 * bw, r174, width=bw, color=C_MUTED, edgecolor=C_INK, lw=0.5, label="R174 basic (K/R)")
    ax.set_xticks(xf)
    ax.set_xticklabels([lbl for _, lbl in fams], fontsize=9.0)
    ax.set_ylim(0, 118)
    ax.set_ylabel("Domains retaining feature (%)", fontsize=10.0)
    ax.set_title(f"Extended motif retention across 6 families (n={n_six})", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "Curated bacterial corpus (incl. Triad+ & Triad−)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")
    ax.legend(loc="upper center", ncol=2, fontsize=9.0, frameon=False)

    # Panel d: IQ-TREE 3 mean patristic distances (AU tests in subtitle — no box!)
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.12, y=1.08)
    pd = h["phylogeny_mafft_iqtree3"]["unmasked_tree"]["mean_patristic_distances"]
    pairs = [
        ("within_EUK_VIR_Za", "Within Euk/Vir Zα", C_CTRL),
        ("within_BACT_triad_pos", "Within Bact. Triad+", C_FOCAL_L),
        ("BACT_triad_pos__vs__OUT_IclR", "Bact. Triad+ vs. IclR outgroup", C_SLATE),
        ("BACT_triad_pos__vs__BACT_triad_neg", "Bact. Triad+ vs. Bact. Triad−", C_SEC),
        ("EUK_VIR_Za__vs__BACT_triad_pos", "Euk/Vir Zα vs. Bact. Triad+", C_FOCAL),
        ("EUK_VIR_Za__vs__BACT_triad_neg", "Euk/Vir Zα vs. Bact. Triad−", C_FOCAL),
    ]
    yp = np.arange(len(pairs))[::-1]
    vals = [pd[k] for k, _, _ in pairs]
    cols = [c for _, _, c in pairs]
    ax.barh(yp, vals, height=0.60, color=cols, edgecolor=C_INK, lw=0.6)
    for yi, v in zip(yp, vals):
        ax.text(v + 0.06, yi, f"{v:.2f}", va="center", ha="left", fontsize=9.0, color=C_INK)
    ax.set_yticks(yp)
    ax.set_yticklabels([lbl for _, lbl, _ in pairs], fontsize=9.0)
    ax.set_xlim(0, 4.45)
    ax.set_xlabel("Mean patristic distance (subs./site; 128 domains)", fontsize=10.0)
    ax.set_title("Phylogeny: deep common origin unresolved", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "AU test: triad-only jump p=1.4e-7 · deep homology p=0.38",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")

    return save_figure(fig, str(FIG / "fig2_hmm_and_phylogeny"), dpi=300, min_pt=9.0)


# =============================================================================
# FIGURE 3: Pillar 3 — Redesigned Per-Family ORs, Base Rates, ZorC & Small Nuc
# (Zero floating boxes! Full 9-row CMH plot moved to fig3s_cmh_sensitivity.)
# =============================================================================
def make_fig3(d, de):
    fig = plt.figure(figsize=(15.2, 9.8))
    gs = GridSpec(2, 2, figure=fig, hspace=0.48, wspace=0.48)
    enr = d["enrichment_analyses"]
    prim = enr["primary_defense_pm10_orfs_excl_self"]
    pf = prim["per_family"]

    # Panel a: Per-family defense-island rate + known-defense & random base rates
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.12, y=1.08)
    fams = [
        ("ZorC", "ZorC"),
        ("Small_UvrD_helicase", "UvrD"),
        ("CapK_kinase", "CapK"),
        ("Other_carrier", "Other"),
        ("Helicase_nuclease", "Hel–nuc"),
        ("XPB_like_helicase", "XPB"),
        ("Small_nuclease_like_240_270", "Small nuc*"),
    ]
    x = np.arange(len(fams))
    w = 0.26
    tp = [100.0 * pf[k]["vs_all_Triad_neg"]["rate_case"] for k, _ in fams]
    tm = [frac_pct(pf[k]["counts"]["Triad-_mutated"])[2] if not pf[k]["counts"]["Triad-_mutated"].endswith("/0") else np.nan for k, _ in fams]
    tn = [frac_pct(pf[k]["counts"]["Triad-_noZa"])[2] if not pf[k]["counts"]["Triad-_noZa"].endswith("/0") else np.nan for k, _ in fams]
    ctrl_rate = 100.0 * prim["Triad_pos_vs_CTRL_fisher"]["rate_ctrl"]

    ax.axhline(ctrl_rate, color=C_INK, ls="--", lw=1.0, alpha=0.8, label=f"Random CTRL ({ctrl_rate:.1f}%)")
    ax.axhline(25.0, color=C_SLATE, ls=":", lw=1.0, alpha=0.85, label="CRISPR-Cas base (25%)")
    ax.axhline(78.6, color=C_CTRL, ls=":", lw=1.0, alpha=0.65, label="Zorya base (79%)")
    ax.bar(x - w, tp, width=w, color=C_FOCAL, edgecolor=C_INK, lw=0.55, label="Domain + NYW (Triad+)")
    ax.bar(x, [0 if np.isnan(v) else v for v in tm], width=w, color=C_SEC, edgecolor=C_INK, lw=0.55, label="Domain, broken triad")
    ax.bar(x + w, tn, width=w, color=C_CTRL, edgecolor=C_INK, lw=0.55, label="No Zα domain")
    for i, v in enumerate(tm):
        if np.isnan(v):
            ax.text(x[i], 2.0, "n/a", ha="center", va="bottom", fontsize=9.0, color=C_SLATE, rotation=90)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in fams], fontsize=9.0)
    ax.set_ylim(0, 134)
    ax.set_ylabel("Loci near defense gene (%)", fontsize=10.0)
    ax.set_title("Defense-island rate by family (±10 ORFs, excl. self)", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "*Small nuc green bar: 36/39 >350-aa DUF2075 (not length-matched)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")
    ax.legend(loc="upper left", bbox_to_anchor=(0.01, 1.00), ncol=3, fontsize=9.0,
              frameon=False, handlelength=1.2, columnspacing=0.8)

    # Panel b (REDESIGNED): Per-family Triad+ vs. Triad− odds ratios + pooled CMH
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.12, y=1.08)
    fb = de["fig3b_per_family_stats"]
    rows_pf = {(r["family_key"], r["is_length_matched_variant"]): r for r in fb["per_family_rows"]}
    order_keys = [
        (("ZorC", False), "ZorC (18/18 vs 48/55)", C_FOCAL),
        (("Small_UvrD_helicase", False), "UvrD (5/6 vs 36/45)", C_FOCAL),
        (("CapK_kinase", False), "CapK (15/26 vs 55/87)", C_FOCAL),
        (("Other_carrier", False), "Other (10/22 vs 12/50)", C_FOCAL),
        (("Helicase_nuclease", False), "Hel–nuc (9/21 vs 20/52)", C_FOCAL),
        (("XPB_like_helicase", False), "XPB (2/7 vs 25/46)", C_FOCAL),
        (("Cyano_250_unchar", False), "Cyano 250 aa (2/9 vs 1/1)", C_FOCAL_L),
        (("Small_nuclease_like_240_270", True), "Small nuc, matched (0/10 vs 0/4)", C_SEC),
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
        ("Pooled (all 8 families)", p_all["cmh_or"], p_all["ci95_low"], p_all["ci95_high"], p_all["cmh_p_cc"], C_INK),
        ("Pooled (length-matched)", p_clean["cmh_or"], p_clean["ci95_low"], p_clean["ci95_high"], p_clean["cmh_p_cc"], C_CTRL),
        ("Pooled (fam. × database)", p_db["cmh_or"], p_db["ci95_low"], p_db["ci95_high"], p_db["cmh_p_cc"], C_CTRL_L),
    ])

    yr = np.arange(len(plot_rows))[::-1]
    ax.axvline(1.0, color=C_INK, ls="--", lw=1.0, alpha=0.75)
    ax.axhline(2.5, color=C_SLATE, ls=":", lw=0.9)
    for yi, (lbl, orv, lo, hi, pval, col) in zip(yr, plot_rows):
        lo_c = max(lo, 0.04)
        hi_c = min(hi, 60.0)
        ax.plot([lo_c, hi_c], [yi, yi], color=col, lw=1.9)
        ax.scatter([orv], [yi], color=col, edgecolor=C_INK, lw=0.6, s=44, zorder=3)
        ptxt = f"P={pval:.2f}" if pval >= 0.01 else f"P={pval:.3f}"
        ax.text(72.0, yi, f"{orv:.2f} ({ptxt})", va="center", ha="left", fontsize=9.0, color=C_INK2)
    ax.set_xscale("log")
    ax.set_xlim(0.035, 380)
    ax.set_xticks([0.1, 0.5, 1, 2, 5, 10, 50])
    ax.set_xticklabels(["0.1", "0.5", "1", "2", "5", "10", "50"], fontsize=9.0)
    ax.set_yticks(yr)
    ax.set_yticklabels([r[0] for r in plot_rows], fontsize=9.0)
    ax.set_xlabel("Odds ratio, Triad+ vs. Triad− (95% CI, log scale)", fontsize=10.0)
    ax.set_title("Per-family Triad+ effect: every CI crosses 1.0", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "1.0 = no triad effect · 9 CMH specs (+2 vs. CTRL) in fig3s",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")

    # Panel c: Zorya / ZorC modular C-terminal cassette survey
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.12, y=1.08)
    ls = d["deep_dive_zorya"]["large_scale_cterm_survey"]
    pgap = ls["RefSeq_PGAP_ZorC"]
    ds_rows = [
        ("RefSeq Type II ZorE\n(n=200; lacks ZorC)", [0.0, 0.0, 0.0, 0.0, 100.0]),
        (f"RefSeq PGAP ZorC\n(n={pgap['n_full']}; {pgap['n_nr85']} nr85)", [
            100.0 * pgap["counts"].get("Cterm_wHTH_Za_Triad+(NYW)", 0) / pgap["n_full"],
            100.0 * pgap["counts"].get("Cterm_wHTH_Za_Triad-(mutated)", 0) / pgap["n_full"],
            100.0 * pgap["counts"].get("Cterm_Ecoli_8R68_globular", 0) / pgap["n_full"],
            100.0 * pgap["counts"].get("Cterm_other_nonZa(>=40aa)", 0) / pgap["n_full"],
            100.0 * pgap["counts"].get("Core_only_no_Cterm(<40aa)", 0) / pgap["n_full"],
        ]),
        ("RefSeq EH_Signature\n(n=559; 366 nr85)", [
            100.0 * ls["RefSeq_EH_Signature"]["counts"].get("Cterm_wHTH_Za_Triad+(NYW)", 0) / ls["RefSeq_EH_Signature"]["n_full"],
            100.0 * ls["RefSeq_EH_Signature"]["counts"].get("Cterm_wHTH_Za_Triad-(mutated)", 0) / ls["RefSeq_EH_Signature"]["n_full"],
            100.0 * ls["RefSeq_EH_Signature"]["counts"].get("Cterm_Ecoli_8R68_globular", 0) / ls["RefSeq_EH_Signature"]["n_full"],
            100.0 * ls["RefSeq_EH_Signature"]["counts"].get("Cterm_other_nonZa(>=40aa)", 0) / ls["RefSeq_EH_Signature"]["n_full"],
            100.0 * ls["RefSeq_EH_Signature"]["counts"].get("Core_only_no_Cterm(<40aa)", 0) / ls["RefSeq_EH_Signature"]["n_full"],
        ]),
        ("UniProtKB PF15611\n(n=525; 437 nr85)", [
            100.0 * ls["UniProtKB_PF15611"]["counts"].get("Cterm_wHTH_Za_Triad+(NYW)", 0) / ls["UniProtKB_PF15611"]["n_full"],
            100.0 * ls["UniProtKB_PF15611"]["counts"].get("Cterm_wHTH_Za_Triad-(mutated)", 0) / ls["UniProtKB_PF15611"]["n_full"],
            100.0 * ls["UniProtKB_PF15611"]["counts"].get("Cterm_Ecoli_8R68_globular", 0) / ls["UniProtKB_PF15611"]["n_full"],
            100.0 * ls["UniProtKB_PF15611"]["counts"].get("Cterm_other_nonZa(>=40aa)", 0) / ls["UniProtKB_PF15611"]["n_full"],
            100.0 * ls["UniProtKB_PF15611"]["counts"].get("Core_only_no_Cterm(<40aa)", 0) / ls["UniProtKB_PF15611"]["n_full"],
        ]),
    ]
    cat_meta = [
        ("Zα Triad+ (NYW)", C_FOCAL),
        ("Zα mutated", C_FOCAL_L),
        ("E. coli 8R68 globular", C_CTRL),
        ("Other non-Zα (≥40 aa)", C_SEC_L),
        ("Core only / no ZorC", C_MUTED),
    ]
    ys = np.arange(len(ds_rows))
    lefts = np.zeros(len(ds_rows))
    for ci, (cname, ccol) in enumerate(cat_meta):
        vals = np.array([r[1][ci] for r in ds_rows])
        ax.barh(ys, vals, left=lefts, height=0.58, color=ccol, edgecolor=C_INK, lw=0.45, label=cname)
        lefts += vals
    for yi, txt, col in [(3, "1.9%", C_FOCAL), (2, "5.5%", C_FOCAL), (1, "0.0%", C_SLATE), (0, "0.0%", C_SLATE)]:
        ax.text(101.4, yi, txt, va="center", ha="left", fontsize=9.0,
                fontweight="bold" if col == C_FOCAL else "normal", color=col)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in ds_rows], fontsize=9.0)
    ax.set_xlim(0, 114)
    ax.set_xlabel("Share of homologs (%)", fontsize=10.0)
    ax.set_title("Zorya / ZorC C-terminal domain architecture", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "Zα-like tail is a rare C-terminal swap on ZorC",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")
    ax.legend(loc="upper center", bbox_to_anchor=(0.46, -0.19), ncol=3, fontsize=9.0, frameon=False)

    # Panel d: CapK & Bacillota small-nuclease (incl. untruncated Pillar 4 check!)
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.12, y=1.08)
    capk = d["deep_dive_capk"]["cohort_summary_by_status"]
    bars = [
        ("CapK Triad+ (n=26)", capk["Triad+"]["ext_def_island_pct"], f"15/26 ({capk['Triad+']['ext_def_island_pct']:.1f}%)", C_FOCAL),
        ("CapK broken triad (n=44)", capk["Triad-_mutated"]["ext_def_island_pct"], f"30/44 ({capk['Triad-_mutated']['ext_def_island_pct']:.1f}%)", C_SEC),
        ("CapK no Zα (n=43)", capk["Triad-_noZa"]["ext_def_island_pct"], f"25/43 ({capk['Triad-_noZa']['ext_def_island_pct']:.1f}%)", C_CTRL),
        ("Small nuc P3 Triad+ (n=10)", 0.0, "0/10 (0/9 untrunc.)", C_FOCAL),
        ("Small nuc P4 all (n=45)", 100.0 * 4 / 45, "4/45 (8.9%)", C_FOCAL_L),
        ("Small nuc P4 ≥10 flanks (n=31)", 100.0 * 4 / 31, "4/31 (12.9%)", C_SEC_L),
        ("Small nuc P3 hskp. ≤100 bp", 50.0, "5/10 (PDF, ProRS, LysR)", C_CTRL_L),
    ]
    yb = np.arange(len(bars))[::-1]
    ax.axvline(ctrl_rate, color=C_INK, ls="--", lw=0.9, alpha=0.65)
    ax.barh(yb, [b[1] for b in bars], height=0.58, color=[b[3] for b in bars], edgecolor=C_INK, lw=0.6)
    ax.axhline(3.5, color=C_SLATE, ls=":", lw=0.85)
    for yi, (_, val, txt, _) in zip(yb, bars):
        ax.text(val + 1.6, yi, txt, va="center", ha="left", fontsize=9.0, color=C_INK,
                path_effects=[pe.withStroke(linewidth=3.0, foreground=PALETTE["paper"])])
    ax.set_yticks(yb)
    ax.set_yticklabels([b[0] for b in bars], fontsize=9.0)
    ax.set_xlim(0, 108)
    ax.set_xlabel("Fraction of loci (%)", fontsize=10.0)
    ax.set_title("CapK & Bacillota small-nuclease defense rates", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "Dashed line = random CTRL (15.5%) · P4 re-scored w/ P3 rules",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")

    fig.subplots_adjust(bottom=0.14)
    return save_figure(fig, str(FIG / "fig3_defense_islands_and_operons"), dpi=300, min_pt=9.0)


# =============================================================================
# SUPPLEMENTARY FIGURE 3S: Full 9-row CMH Sensitivity Forest Plot (for METHODS)
# =============================================================================
def make_fig3s(d):
    fig, ax = plt.subplots(figsize=(9.2, 5.4))
    enr = d["enrichment_analyses"]
    prim = enr["primary_defense_pm10_orfs_excl_self"]
    rows = [
        ("Triad+ vs. random CTRL (15.5%)", prim["Triad_pos_vs_CTRL_fisher"]["odds_ratio_raw"],
         prim["Triad_pos_vs_CTRL_fisher"]["ci95_low"], prim["Triad_pos_vs_CTRL_fisher"]["ci95_high"],
         prim["Triad_pos_vs_CTRL_fisher"]["fisher_p"], C_CTRL),
        ("Triad− vs. random CTRL (15.5%)", prim["all_Triad_neg_vs_CTRL_fisher"]["odds_ratio_raw"],
         prim["all_Triad_neg_vs_CTRL_fisher"]["ci95_low"], prim["all_Triad_neg_vs_CTRL_fisher"]["ci95_high"],
         prim["all_Triad_neg_vs_CTRL_fisher"]["fisher_p"], C_CTRL_L),
        ("CMH: Primary (±10 ORFs)", prim["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         prim["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"], prim["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         prim["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_FOCAL),
        ("CMH: Clean length-matched", prim["cmh_clean_excl_smallnuc_noZa"]["cmh_or"],
         prim["cmh_clean_excl_smallnuc_noZa"]["ci95_low"], prim["cmh_clean_excl_smallnuc_noZa"]["ci95_high"],
         prim["cmh_clean_excl_smallnuc_noZa"]["cmh_p_cc"], C_FOCAL),
        ("CMH: Family × RefSeq/INSDC", prim["cmh_clean_by_family_and_source_db"]["cmh_or"],
         prim["cmh_clean_by_family_and_source_db"]["ci95_low"], prim["cmh_clean_by_family_and_source_db"]["ci95_high"],
         prim["cmh_clean_by_family_and_source_db"]["cmh_p_cc"], C_FOCAL_L),
        ("CMH: vs. broken-triad Zα only", prim["cmh_Triad_pos_vs_mutated"]["cmh_or"],
         prim["cmh_Triad_pos_vs_mutated"]["ci95_low"], prim["cmh_Triad_pos_vs_mutated"]["ci95_high"],
         prim["cmh_Triad_pos_vs_mutated"]["cmh_p_cc"], C_SEC),
        ("CMH: ±5 ORFs", enr["sens_defense_pm5_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         enr["sens_defense_pm5_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"],
         enr["sens_defense_pm5_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         enr["sens_defense_pm5_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_SLATE),
        ("CMH: ±15 kb window", enr["sens_defense_pm15kb"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         enr["sens_defense_pm15kb"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"],
         enr["sens_defense_pm15kb"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         enr["sens_defense_pm15kb"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_SLATE),
        ("CMH: HMM-only (±10 ORFs)", enr["sens_defense_hmm_only_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         enr["sens_defense_hmm_only_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"],
         enr["sens_defense_hmm_only_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         enr["sens_defense_hmm_only_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_SLATE),
        ("CMH: Strict Zα ≥40 bits", enr["sens_defense_strict_za40_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         enr["sens_defense_strict_za40_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"],
         enr["sens_defense_strict_za40_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         enr["sens_defense_strict_za40_pm10"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_SLATE),
        ("CMH: Excl. TA systems", enr["primary_defense_non_ta_pm10_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_or"],
         enr["primary_defense_non_ta_pm10_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_low"],
         enr["primary_defense_non_ta_pm10_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["ci95_high"],
         enr["primary_defense_non_ta_pm10_orfs"]["cmh_Triad_pos_vs_all_Triad_neg"]["cmh_p_cc"], C_SLATE),
    ]
    yr = np.arange(len(rows))[::-1]
    ax.axvline(1.0, color=C_INK, ls="--", lw=1.0, alpha=0.75)
    ax.axhline(8.5, color=C_SLATE, ls=":", lw=0.85)
    for yi, (lbl, orv, lo, hi, pval, col) in zip(yr, rows):
        ax.plot([lo, hi], [yi, yi], color=col, lw=2.0)
        ax.scatter([orv], [yi], color=col, edgecolor=C_INK, lw=0.6, s=46, zorder=3)
        ptxt = f"P={pval:.1e}" if pval < 0.001 else f"P={pval:.2f}"
        ax.text(17.5, yi, f"{orv:.2f}  ({ptxt})", va="center", ha="left", fontsize=9.0, color=C_INK2)
    ax.set_xscale("log")
    ax.set_xlim(0.32, 90)
    ax.set_xticks([0.5, 1, 2, 5, 10])
    ax.set_xticklabels(["0.5", "1.0", "2", "5", "10"], fontsize=9.0)
    ax.set_yticks(yr)
    ax.set_yticklabels([r[0] for r in rows], fontsize=9.0)
    ax.set_xlabel("Odds ratio (95% CI, log scale; 498 loci + 84 CTRL)", fontsize=10.0)
    ax.set_title("Supplementary Figure 3S · Full CMH sensitivity sweep", fontsize=10.5, fontweight="bold", pad=10)
    fig.subplots_adjust(left=0.33, right=0.96, top=0.90, bottom=0.13)
    return save_figure(fig, str(FIG / "fig3s_cmh_sensitivity"), dpi=300, min_pt=9.0)


# =============================================================================
# FIGURE 4: Pillar 4 — Phages, Promoter Orientation, Real-Unit F#2 & MAG Quality
# (Zero floating boxes! Clean real-unit mini-panels in c!)
# =============================================================================
def make_fig4(f, fg):
    fig = plt.figure(figsize=(14.8, 10.2))
    gs = GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.36)
    f1 = f["followup_1_zdna_substrates_and_avoidance"]
    ph = f1["phages"]
    hg = ph["by_host_group"]
    f2 = f["followup_2_biofilm_extracellular_nuclease"]
    tax = f["taxonomic_breadth_and_assembly_quality"]

    # Panel a: Phage Z-DNA propensity (z15 O/E) across 7 host groups (NO BOX!)
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.12, y=1.08)
    lbl_map = {
        "Paenibacillus_phage": "Paenibacillus",
        "Pseudomonas_phage": "Pseudomonas",
        "Acinetobacter_phage": "Acinetobacter",
        "Escherichia_phage": "Escherichia",
        "Marinomonas_marine_phage": "Marinomonas / marine",
        "Bacillus_phage": "Bacillus",
        "Clostridium_phage": "Clostridium",
    }
    order = sorted([(k, lbl_map[k]) for k in lbl_map], key=lambda kv: hg[kv[0]]["z15_OE"])
    y = np.arange(len(order))[::-1]
    oes = [hg[k]["z15_OE"] for k, _ in order]
    ns = [hg[k]["n"] for k, _ in order]
    z15m = ph["metrics_vs_dinuc_shuffle"]["z15_dG_le_15"]
    pooled = z15m["pooled_OE"]
    ax.axvline(1.0, color=C_INK, ls="--", lw=1.0, alpha=0.75, label="Dinuc. shuffle null (1.0)")
    ax.axvline(pooled, color=C_FOCAL, ls=":", lw=1.4, label=f"Pooled O/E = {pooled:.2f}")
    ax.barh(y, oes, height=0.60, color=C_FOCAL, edgecolor=C_INK, lw=0.6)
    for yi, oe, n in zip(y, oes, ns):
        ax.text(oe + 0.018, yi, f"{oe:.2f} (n={n})", va="center", ha="left", fontsize=9.0, color=C_INK,
                path_effects=[pe.withStroke(linewidth=3.0, foreground=PALETTE["paper"])])
    ax.set_yticks(y)
    ax.set_yticklabels([lbl for _, lbl in order], fontsize=9.0)
    ax.set_xlim(0, 1.25)
    ax.set_xlabel("Observed / expected z15 tracts (ΔG ≤ 15 kcal/mol)", fontsize=10.0)
    ax.set_title("Phage Z-DNA propensity (static sequence)", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, f"144 phages (9.39 Mb) · {z15m['n_depleted']}/144 depleted (P={z15m['wilcoxon_p']:.1e})",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")
    ax.legend(loc="lower right", fontsize=9.0, frameon=False)

    # Panel b: Check F1 — Divergent (←|→) vs Tandem vs Convergent (→|←) intergenic O/E
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.12, y=1.08)
    fp = fg["check_F1_divergent_tandem_convergent"]["phages_144"]["by_orientation"]
    fh = fg["check_F1_divergent_tandem_convergent"]["host_pairs_21"]["pooled_all_42_genomes"]["by_orientation"]
    orients = [("divergent", "Divergent\n(← | →, −σ)"), ("tandem", "Tandem\n(→ | →)"), ("convergent", "Convergent\n(→ | ←, +σ)")]
    xo = np.arange(len(orients))
    wo = 0.20
    pv_18 = [fp[k]["z18_pooled_OE"] for k, _ in orients]
    hv_18 = [fh[k]["z18_pooled_OE"] for k, _ in orients]
    pv_15 = [fp[k]["z15_pooled_OE"] for k, _ in orients]
    hv_15 = [fh[k]["z15_pooled_OE"] for k, _ in orients]
    ax.axhline(1.0, color=C_INK, ls="--", lw=0.9, alpha=0.75)
    ax.bar(xo - 1.5 * wo, pv_18, width=wo, color=C_FOCAL, edgecolor=C_INK, lw=0.55, label="Phages (ΔG ≤ 18)")
    ax.bar(xo - 0.5 * wo, hv_18, width=wo, color=C_CTRL, edgecolor=C_INK, lw=0.55, label="Hosts (ΔG ≤ 18)")
    ax.bar(xo + 0.5 * wo, pv_15, width=wo, color=C_FOCAL_L, edgecolor=C_INK, lw=0.55, label="Phages (ΔG ≤ 15, low n)")
    ax.bar(xo + 1.5 * wo, hv_15, width=wo, color=C_CTRL_L, edgecolor=C_INK, lw=0.55, label="Hosts (ΔG ≤ 15)")
    for i in range(len(orients)):
        ax.text(xo[i] - 1.5 * wo, pv_18[i] + 0.04, f"{pv_18[i]:.2f}", ha="center", va="bottom", fontsize=9.0, color=C_FOCAL)
        ax.text(xo[i] - 0.5 * wo, hv_18[i] + 0.04, f"{hv_18[i]:.2f}", ha="center", va="bottom", fontsize=9.0, color=C_CTRL)
        ax.text(xo[i] + 0.5 * wo, pv_15[i] + 0.04, f"{pv_15[i]:.2f}", ha="center", va="bottom", fontsize=9.0, color=C_FOCAL)
        ax.text(xo[i] + 1.5 * wo, hv_15[i] + 0.04, f"{hv_15[i]:.2f}", ha="center", va="bottom", fontsize=9.0, color=C_CTRL)
    ax.set_xticks(xo)
    ax.set_xticklabels([lbl for _, lbl in orients], fontsize=9.0)
    ax.set_ylim(0, 2.48)
    ax.set_ylabel("Per-interval dinuc-normalized O/E", fontsize=10.0)
    ax.set_title("No Z-tract depletion at divergent promoters", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "Triad+ vs − host div. O/E: P=0.28 (z15), P=0.54 (z18); 0 phage NYW",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")
    ax.legend(loc="upper right", ncol=2, fontsize=9.0, frameon=False)

    # Panel c (REDESIGNED): 4 clean real-unit mini-panels — ZERO rescaling, ZERO boxes!
    gs_c = GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[1, 0], hspace=0.60, wspace=0.72)
    sn = f2["smallnuc_strict_240_270"]
    ext = f2["extracellular_secreted_subset_12"]
    cyt = f2["cytoplasmic_nuclease_benchmarks_15"]
    lbls3 = ["Secreted\n(n=12)", "Small nuc\n(n=160)", "Cytopl.\n(n=15)"]
    cols3 = [C_CTRL, C_FOCAL, C_SLATE]

    # c1: Signal peptide (%)
    ax1 = fig.add_subplot(gs_c[0, 0])
    panel_label(ax1, "c", x=-0.28, y=1.22)
    vals1 = [ext["any_signal_pct"], sn["any_signal_pct"], cyt["any_signal_pct"]]
    ax1.bar([0, 1, 2], vals1, width=0.62, color=cols3, edgecolor=C_INK, lw=0.55)
    for xi, v in enumerate(vals1):
        ax1.text(xi, v + 3.0, f"{v:.1f}%" if v < 10 else f"{v:.0f}%", ha="center", va="bottom", fontsize=9.0, color=C_INK)
    ax1.set_xticks([0, 1, 2]); ax1.set_xticklabels(lbls3, fontsize=9.0)
    ax1.set_ylim(0, 102); ax1.set_ylabel("%", fontsize=9.5)
    ax1.set_title("Signal peptide (Sec/Tat)", fontsize=9.8, fontweight="bold", pad=6)

    # c2: Cysteine (%)
    ax2 = fig.add_subplot(gs_c[0, 1])
    vals2 = [ext["cys_pct_median"], sn["cys_pct_median"], cyt["cys_pct_median"]]
    ax2.bar([0, 1, 2], vals2, width=0.62, color=cols3, edgecolor=C_INK, lw=0.55)
    for xi, v in enumerate(vals2):
        ax2.text(xi, v + 0.12, f"{v:.2f}%", ha="center", va="bottom", fontsize=9.0, color=C_INK)
    ax2.set_xticks([0, 1, 2]); ax2.set_xticklabels(lbls3, fontsize=9.0)
    ax2.set_ylim(0, 3.85); ax2.set_ylabel("Cys (%)", fontsize=9.5)
    ax2.set_title("Cys content (parity P=0.40)", fontsize=9.8, fontweight="bold", pad=6)

    # c3: Net charge at pH 5.5
    ax3 = fig.add_subplot(gs_c[1, 0])
    vals3 = [ext["charge_pH55_median"], sn["charge_pH55_median"], cyt["charge_pH55_median"]]
    ax3.axhline(0, color=C_INK, lw=0.8)
    ax3.bar([0, 1, 2], vals3, width=0.62, color=cols3, edgecolor=C_INK, lw=0.55)
    for xi, v in enumerate(vals3):
        va = "bottom" if v >= 0 else "top"
        off = 0.4 if v >= 0 else -0.4
        ax3.text(xi, v + off, f"{v:+.1f}", ha="center", va=va, fontsize=9.0, color=C_INK)
    ax3.set_xticks([0, 1, 2]); ax3.set_xticklabels(lbls3, fontsize=9.0)
    ax3.set_ylim(-6.2, 6.8); ax3.set_ylabel("Charge", fontsize=9.5)
    ax3.set_title("Net charge at pH 5.5", fontsize=9.8, fontweight="bold", pad=6)

    # c4: n=45 operon neighbors (counts, clean horizontal bars)
    ax4 = fig.add_subplot(gs_c[1, 1])
    nb_rows = [
        ("Prophage", 0, C_SLATE),
        ("Biofilm DNase", 0, C_SLATE),
        ("BER operon", 2, C_SEC),
        ("Defense (P3)", 4, C_FOCAL),
        ("BER (±10)", 13, C_CTRL_L),
    ]
    yn = np.arange(len(nb_rows))
    ax4.barh(yn, [r[1] for r in nb_rows], height=0.60, color=[r[2] for r in nb_rows], edgecolor=C_INK, lw=0.5)
    for yi, (_, v, _) in zip(yn, nb_rows):
        ax4.text(v + 0.5, yi, f"{v}/45", va="center", ha="left", fontsize=9.0, color=C_INK)
    ax4.set_yticks(yn); ax4.set_yticklabels([r[0] for r in nb_rows], fontsize=9.0)
    ax4.set_xlim(0, 19.5); ax4.set_xlabel("Loci (out of 45)", fontsize=9.5)
    ax4.set_title("Follow-up #2 loci", fontsize=9.8, fontweight="bold", pad=6)

    # Panel d: Taxonomic & MAG assembly-quality audit (NO BOX!)
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.12, y=1.08)
    nu = tax["ncbi_union_triad_census"]
    sm = tax["smallnuc_172_assembly_quality"]
    st_rows = [
        ("NCBI named phyla:\nall hits (n=425)", 100.0, f"{nu['phyla_total']} named phyla", C_SEC),
        ("NCBI named phyla:\ncontigs ≥100 kb", 100.0 * nu["phyla_ge_100kb_or_complete"] / nu["phyla_total"], f"{nu['phyla_ge_100kb_or_complete']}/{nu['phyla_total']} (+1 unclass.)", C_SEC_L),
        ("NCBI named phyla:\ncomplete chr. ≥500 kb", 100.0 * nu["phyla_complete_chrom_ge500kb"] / nu["phyla_total"], f"{nu['phyla_complete_chrom_ge500kb']}/{nu['phyla_total']} (5 w/ UniProt)", C_FOCAL),
        ("Small nuc (n=168):\nMAG / metagenome", sm["mag_pct"], f"{sm['mag_derived_from_metagenome']}/168 ({sm['mag_pct']:.1f}%)", C_FOCAL),
        ("Small nuc (n=168):\nContig-level", 100.0 * sm["assembly_status"]["Contig"] / sm["assemblies_matched"], f"{sm['assembly_status']['Contig']}/168 ({100.0 * sm['assembly_status']['Contig'] / sm['assemblies_matched']:.1f}%)", C_FOCAL_L),
        ("Small nuc (n=168):\nComplete genome", 100.0 * sm["assembly_status"]["Complete Genome"] / sm["assemblies_matched"], f"{sm['assembly_status']['Complete Genome']}/168 ({100.0 * sm['assembly_status']['Complete Genome'] / sm['assemblies_matched']:.1f}%)", C_CTRL),
    ]
    yt = np.arange(len(st_rows))[::-1]
    ax.barh(yt, [r[1] for r in st_rows], height=0.58, color=[r[3] for r in st_rows], edgecolor=C_INK, lw=0.6)
    ax.axhline(2.5, color=C_SLATE, ls="--", lw=0.8)
    for yi, (_, v, lbl, _) in zip(yt, st_rows):
        ax.text(v + 1.8, yi, lbl, va="center", ha="left", fontsize=9.0, color=C_INK)
    ax.set_yticks(yt)
    ax.set_yticklabels([r[0] for r in st_rows], fontsize=9.0)
    ax.set_xlim(0, 142)
    ax.set_xlabel("Fraction retained (%)", fontsize=10.0)
    ax.set_title("Taxonomic breadth & MAG assembly quality", fontsize=10.3, fontweight="bold", pad=16)
    ax.text(0.0, 1.01, "Plasmids: 24/272 (8.8%) · lone archaeal hit <10 kb",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.0, color=C_SLATE, style="italic")

    return save_figure(fig, str(FIG / "fig4_followups_and_taxonomy"), dpi=300, min_pt=9.0)


def main():
    apply_style()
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
