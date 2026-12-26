#!/usr/bin/env python3
"""Generate publication-grade figures (300 DPI PNG + vector SVG) for Conjecture #31 (FRIDGE).

Clean-checkout runnable: reads ONLY tracked results/*.json and data/*.tsv.
Zero dependency on C31_CACHE or external files.
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

from matplotlib.patches import Patch
import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
CONJ_DIR = SCRIPT_DIR.parent
REPO_ROOT = CONJ_DIR.parent
RESULTS_DIR = CONJ_DIR / "results"
DATA_DIR = CONJ_DIR / "data"
FIG_DIR = CONJ_DIR / "figures"

sys.path.insert(0, str(REPO_ROOT / "style"))
from figure_style import PALETTE, apply_style, panel_label, save_figure


def load_json(name: str) -> dict:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def load_tsv(name: str) -> list[dict[str, str]]:
    with (DATA_DIR / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def make_fig1(p1: dict) -> None:
    """Fig 1: Structural domains, charge polarity, host context, and phylogenetic clade support."""
    fig, axes = plt.subplots(1, 3, figsize=(16.8, 4.7), gridspec_kw={"width_ratios": [1.0, 1.0, 1.1]})
    fig.subplots_adjust(wspace=0.72)

    # Panel a: Domain-resolved TM-score vs TasR (9MTY) and IS621 (8WT6) + N/C charge polarity
    ax = axes[0]
    panel_label(ax, "a", x=-0.24, y=1.06)
    doms = {(r["query"], r["target"]): r for r in p1["structural_alignment_pymol"]["domain_alignments"]}
    labels = ["N-term RuvC\nvs IS621 (8WT6)", "N-term RuvC\nvs TasR (9MTY)", "C-term helical\nvs TasR (9MTY)", "C-term helical\nvs IS621 (8WT6)"]
    vals = [
        doms[("FRIDGE_N_1-135", "8WT6_A_N_1-145")]["tm_score_query"],
        doms[("FRIDGE_N_1-135", "9MTY_A_N_1-135")]["tm_score_query"],
        doms[("FRIDGE_C_136-264", "9MTY_A_C_136-331")]["tm_score_query"],
        doms[("FRIDGE_C_136-264", "8WT6_A_C_146-328")]["tm_score_query"],
    ]
    rmsds = [
        doms[("FRIDGE_N_1-135", "8WT6_A_N_1-145")]["rmsd_A"],
        doms[("FRIDGE_N_1-135", "9MTY_A_N_1-135")]["rmsd_A"],
        doms[("FRIDGE_C_136-264", "9MTY_A_C_136-331")]["rmsd_A"],
        doms[("FRIDGE_C_136-264", "8WT6_A_C_146-328")]["rmsd_A"],
    ]
    colors = [PALETTE["teal"], PALETTE["teal"], PALETTE["vermilion"], PALETTE["vermilion"]]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, height=0.55, color=colors, edgecolor="none")
    ax.axvline(0.50, color=PALETTE["slate"], linestyle="--", linewidth=1.0)
    halo = [path_effects.withStroke(linewidth=2.5, foreground="white")]
    ax.text(0.52, 0.42, "Same-fold\nTM = 0.50", fontsize=9.0, color=PALETTE["ink2"], va="bottom", path_effects=halo)
    for yi, v, rm in zip(y, vals, rmsds):
        ax.text(v + 0.018, yi, f"{v:.3f} ({rm:.1f} Å)", va="center", ha="left", fontsize=9.0, color=PALETTE["ink"], path_effects=halo)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("TM-score (normalized to FRIDGE domain)")
    ax.set_title("Domain structure vs IS621 and TasR\n(DEDD Cα dRMSD 0.33 Å / 0.71 Å; C-term +12)", fontsize=10.0, pad=10)

    # Panel b: Public INSD host/context breakdown (n=11 genomic records across 9 sequence lineages)
    ax = axes[1]
    panel_label(ax, "b", x=-0.26, y=1.06)
    hc = p1["cohort_census"]["ncbi_ena_host_context_breakdown"]
    cats = [
        ("Complete phage\n(1 GD1 clade)", hc["phage_complete"], PALETTE["vermilion"]),
        ("Circular bacterial\nMAG chromosomes", hc["bacterial_mag_chromosome"], PALETTE["teal"]),
        ("Short bacterial\nMAG contigs (2–5 kb)", hc["short_mag_contig_partial"], PALETTE["gray_mid"]),
        ("Integrase-linked\nMGE contig (56 kb)", hc["prophage_or_mge_contig"], PALETTE["indigo"]),
        ("Defense-like MAG\ncontig (28 kb)", hc["cellular_or_mag_contig"], PALETTE["teal_light"]),
        ("Archaeal MAG\ncontig (312 kb)", hc["archaeal_mag_contig"], PALETTE["charcoal"]),
    ]
    y2 = np.arange(len(cats))[::-1]
    pcts = [c[1]["p"] * 100.0 for c in cats]
    lo = [(c[1]["p"] - c[1]["ci95_low"]) * 100.0 for c in cats]
    hi = [(c[1]["ci95_high"] - c[1]["p"]) * 100.0 for c in cats]
    bar_cols = [c[2] for c in cats]
    ax.barh(y2, pcts, height=0.56, color=bar_cols)
    ax.errorbar(pcts, y2, xerr=[lo, hi], fmt="none", ecolor=PALETTE["ink"], elinewidth=1.0, capsize=2.8)
    for yi, (_, d, _) in zip(y2, cats):
        ax.text(d["ci95_high"] * 100.0 + 1.8, yi, f"{d['k']}/{d['n']}", va="center", ha="left", fontsize=9.2, color=PALETTE["ink"])
    ax.set_yticks(y2)
    ax.set_yticklabels([c[0] for c in cats], fontsize=9.0)
    ax.set_xlim(0, 72)
    ax.set_xlabel("Share of public INSD FRIDGE loci (%)")
    ax.set_title("Genomic contexts of public FRIDGE\n(n = 11 INSD loci; 95% Wilson CIs)", fontsize=10.0, pad=10)

    # Panel c: ML Phylogeny exact unrooted bipartitions (full trimmed 33 taxa, 273 cols, IQ-TREE 3)
    ax = axes[2]
    panel_label(ax, "c", x=-0.28, y=1.06)
    bp = p1["phylogeny_iqtree3"]["full_trimmed"]["unrooted_bipartitions"]
    clades = [
        ("TIGR-TasR (6/6)", bp["TIGR_TasR_6"], PALETTE["teal"]),
        ("IS110 / IS621 (8/8)", bp["IS110_IS621_8"], PALETTE["indigo"]),
        ("FRIDGE (17) vs others (16)", bp["FRIDGE_17_vs_nonFRIDGE_16"], PALETTE["charcoal"]),
        ("FRIDGE: Chloroflexota (5)", bp["FRIDGE_Chloroflexota_MGE_5"], PALETTE["vermilion"]),
        ("FRIDGE: Acidotherm./GW (2)", bp["FRIDGE_Acidothermaceae_GW_2"], PALETTE["vermilion"]),
        ("FRIDGE: Acidobact. (4)", bp["FRIDGE_Acidobacteriota_Fusions_4"], PALETTE["vermilion"]),
        ("FRIDGE: Phage + Soil (3)", bp["FRIDGE_Phage_Soil_3"], PALETTE["vermilion"]),
        ("FRIDGE: Archaeal/Ext. (3)", bp["FRIDGE_Archaeal_Ext_3"], PALETTE["vermilion"]),
        ("FRIDGE backbone (15 vs 2)", bp["FRIDGE_backbone_15_vs_2"], PALETTE["gray_mid"]),
    ]
    y3 = np.arange(len(clades))[::-1]
    h = 0.36
    sh_vals = [float(c[1]["sh_alrt"]) for c in clades]
    uf_vals = [float(c[1]["ufboot2"]) for c in clades]
    cols_c = [c[2] for c in clades]
    ax.barh(y3 + h / 2, uf_vals, height=h, color=cols_c)
    ax.barh(y3 - h / 2, sh_vals, height=h, color=cols_c, alpha=0.45, hatch="///", edgecolor=PALETTE["ink"], linewidth=0.4)
    ax.axvline(80.0, color=PALETTE["slate"], linestyle="--", linewidth=0.9)
    ax.set_yticks(y3)
    ax.set_yticklabels([c[0] for c in clades], fontsize=9.0)
    ax.set_xlim(0, 118)
    ax.set_xlabel("Unrooted bipartition support (%)")
    ax.set_title("ML phylogeny support (33 taxa, 273 aa)\n(17 FRIDGE separated at 85.9/84)", fontsize=10.0, pad=10)
    leg_handles = [
        Patch(facecolor=PALETTE["charcoal"], edgecolor="none", label="UFBoot2 (%)"),
        Patch(facecolor=PALETTE["gray_mid"], edgecolor=PALETTE["ink"], hatch="///", linewidth=0.4, label="SH-aLRT (%)"),
    ]
    ax.legend(handles=leg_handles, loc="lower right", fontsize=9.0)

    save_figure(fig, str(FIG_DIR / "fig1_family_structure_and_phylogeny"))


def make_fig2(p2: dict, rule_rows: list[dict[str, str]]) -> None:
    """Fig 2: Repeat entropy, DNA-overlap vs RNA-facing covariation, and 1,936-rule scan."""
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 4.65), gridspec_kw={"width_ratios": [1.08, 1.05, 1.08]})
    fig.subplots_adjust(wspace=0.52)

    # Panel a: Per-position Shannon entropy across 59-nt aligned cassette (n=9 unique loci)
    ax = axes[0]
    panel_label(ax, "a", x=-0.16, y=1.06)
    ent = p2["shannon_entropy_profile"]["per_position"]
    pos = np.array([r["pos_0based"] + 1 for r in ent])
    h_u9 = np.array([r["H_uniq9_gp_bits"] for r in ent])
    bar_cols = []
    for r in ent:
        p0 = r["pos_0based"]
        if 17 <= p0 <= 21 or 38 <= p0 <= 42:
            bar_cols.append(PALETTE["vermilion"])
        elif 11 <= p0 <= 15 or 23 <= p0 <= 35 or 44 <= p0 <= 47:
            bar_cols.append(PALETTE["teal"])
        else:
            bar_cols.append(PALETTE["gray_mid"])
    ax.bar(pos, h_u9, width=0.82, color=bar_cols, edgecolor="none")
    ax.axhline(1.0, color=PALETTE["slate"], linestyle="--", linewidth=0.9)
    # Region annotations above bars
    ax.text(12.2, 2.04, "GGGCA", ha="center", va="bottom", fontsize=9.0, color=PALETTE["teal_dark"], fontweight="bold")
    ax.text(20.5, 2.04, "Left", ha="center", va="bottom", fontsize=9.0, color=PALETTE["vermilion_dark"], fontweight="bold")
    ax.text(30.0, 2.04, "Core", ha="center", va="bottom", fontsize=9.0, color=PALETTE["teal_dark"], fontweight="bold")
    ax.text(41.0, 2.04, "Right", ha="center", va="bottom", fontsize=9.0, color=PALETTE["vermilion_dark"], fontweight="bold")
    ax.set_xlim(0, 60)
    ax.set_ylim(0, 2.32)
    ax.set_xlabel("Aligned repeat position (nt, 1–59)")
    ax.set_ylabel("Shannon entropy (bits, n = 9 unique loci)")
    ax.set_title("Variable flanks span 6–7 nt plus outer stems\n(canonical 5+5 guides in vermilion)", fontsize=10.0, pad=10)

    # Panel b: DNA-overlap crossing vs RNA-hairpin-facing covariation (1-based coordinates matching Panel a)
    ax = axes[1]
    panel_label(ax, "b", x=-0.16, y=1.06)
    cov = p2["guide_complementarity_and_nulls"]["covariation_geometry_test"]
    nulls = p2["guide_complementarity_and_nulls"]
    rna_pairs = cov["rna_hairpin_facing_pairs"]
    best_rna = max(rna_pairs, key=lambda r: r["wc_frac"])
    rna_p_min = min(r["perm_p_wc"] for r in rna_pairs)
    rna_p_max = max(r["perm_p_wc"] for r in rna_pairs)
    p_dna1 = cov["dna_overlap_crossing_pairs"][0]
    p_dna2 = cov["dna_overlap_crossing_pairs"][1]
    items = [
        (f"DNA crossing ({p_dna1['i_left']+1},{p_dna1['j_right']+1})", p_dna1["wc_frac"] * 100.0, PALETTE["vermilion"], f"p = {p_dna1['perm_p_wc']:.4f}"),
        (f"DNA crossing ({p_dna2['i_left']+1},{p_dna2['j_right']+1})", p_dna2["wc_frac"] * 100.0, PALETTE["vermilion"], f"p = {p_dna2['perm_p_wc']:.4f}"),
        (f"Best RNA-facing ({best_rna['i_left']+1},{best_rna['j_right']+1})", best_rna["wc_frac"] * 100.0, PALETTE["gray_mid"], f"p = {best_rna['perm_p_wc']:.2f}"),
        ("Mean 7 RNA-facing pairs", float(np.mean([r["wc_frac"] for r in rna_pairs])) * 100.0, PALETTE["gray_mid"], f"p = {rna_p_min:.2f}–{rna_p_max:.2f}"),
        ("Exact 9! permutation null", nulls["null_4_exact_cross_repeat_permutation"]["ov2_wc"]["null_mean_frac"] * 100.0, PALETTE["indigo"], "p = 6.6e-5"),
        ("10-nt dinuc shuffle null", nulls["null_3_dinucleotide"]["altschul_erickson_10nt_concat_mean_ov2_wc"] * 100.0, PALETTE["indigo_light"], "p = 1.0e-4"),
        ("Genome-GC chance null", nulls["null_2a_mn908685_genome_composition"]["ov2_wc"] * 100.0, PALETTE["teal_light"], "p = 3.0e-11"),
    ]
    yb = np.arange(len(items))[::-1]
    ax.barh(yb, [it[1] for it in items], height=0.58, color=[it[2] for it in items])
    for yi, (_, val, _, note) in zip(yb, items):
        ax.text(val + 1.8, yi, f"{val:.1f}% ({note})", va="center", ha="left", fontsize=9.0, color=PALETTE["ink"])
    ax.set_yticks(yb)
    ax.set_yticklabels([it[0] for it in items], fontsize=9.0)
    ax.set_xlim(0, 155)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Exact Watson-Crick match rate (%)")
    ax.set_title("2-nt DNA-overlap covariation (1-based)\n(all 7 RNA-hairpin-facing pairs null)", fontsize=10.0, pad=10)

    # Panel c: 1,936-rule scan filtered to site_len >= 7 (matched 5th-order Markov regime)
    ax = axes[2]
    panel_label(ax, "c", x=-0.16, y=1.06)
    ge7 = [r for r in rule_rows if int(r["site_len"]) >= 7]
    oes = []
    nlogp = []
    is_canon = []
    for r in ge7:
        oe = float(r["obs_exp_ratio_uncond"])
        pv = max(float(r["poisson_p_depl_uncond"]), 1e-300)
        oes.append(oe)
        nlogp.append(-math.log10(pv))
        k_val = int(r["kL"])
        l0 = int(r["l0"])
        r0 = int(r["r0"])
        ov = int(r["ov"])
        pol = r["polarity"]
        is_canon.append((k_val == 5 and l0 == 17 and r0 == 38 and ov == 2 and pol == "L+rc(R)"))
    oes = np.array(oes)
    nlogp = np.array(nlogp)
    is_canon = np.array(is_canon)
    is_alg_dup = np.array([
        (int(r["kL"]) == 4 and int(r["l0"]) == 17 and int(r["r0"]) == 38 and int(r["ov"]) == 0 and r["polarity"] == "L+rc(R)")
        for r in ge7
    ])
    other = (~is_canon) & (~is_alg_dup)
    ax.scatter(oes[other], nlogp[other], s=14, color=PALETTE["gray_mid"], alpha=0.55, edgecolor="none", label=f"Other rules (n = {int(other.sum())})")
    ax.scatter(oes[is_canon], nlogp[is_canon], s=78, color=PALETTE["vermilion"], edgecolor=PALETTE["ink"], linewidth=0.9, zorder=5, label="5+5 nt, 2-nt overlap (9/9 match)")
    bonf_y = -math.log10(0.05 / len(rule_rows))
    ax.axhline(bonf_y, color=PALETTE["indigo"], linestyle="--", linewidth=1.0)
    halo = [path_effects.withStroke(linewidth=2.5, foreground="white")]
    ax.text(1.50, bonf_y - 0.25, "Bonferroni 0.05 (1,936 rules)", fontsize=9.0, color=PALETTE["indigo_dark"], ha="right", va="top", path_effects=halo)
    ax.annotate(
        "Canonical 8-bp rule\n0/23.43 (p = 6.7e-11)\nHeld-out dispersed: 0/12.14",
        xy=(0.0, float(nlogp[is_canon][0])),
        xytext=(0.24, 6.4),
        fontsize=9.0,
        color=PALETTE["vermilion_dark"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["vermilion_dark"], lw=1.0),
    )
    ax.set_xlim(-0.08, 1.55)
    ax.set_ylim(-0.3, 12.2)
    ax.set_xlabel("Observed / expected site density (Markov-5)")
    ax.set_ylabel("-log10 Poisson depletion p-value")
    ax.set_title("Out-of-sample rule scan (site >= 7 bp)\n(6-order gap to next distinct rule)", fontsize=10.0, pad=10)
    ax.legend(loc="upper right", fontsize=9.0)

    save_figure(fig, str(FIG_DIR / "fig2_repeats_covariation_and_rules"))


def make_fig3(p3: dict) -> None:
    """Fig 3: Self-target depletion, single-mismatch step, sister-phage ANI IBD resolution, and Follow-up #1."""
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.55), gridspec_kw={"width_ratios": [1.18, 1.1, 1.05]})
    fig.subplots_adjust(wspace=0.34)

    # Panel a: Exact 8-bp vs all 8 single-mismatch positions and controls (Cluster GD1 + sisters + hosts)
    ax = axes[0]
    panel_label(ax, "a", x=-0.14, y=1.06)
    gs = p3["group_summaries"]
    mm = p3["one_mismatch_controls"]["GD1_18_owner_pooled"]
    x_labels = ["Exact\n8 bp", "MM1", "MM2", "MM3", "MM4", "MM5", "MM6", "MM7", "MM8", "Rev.", "GD2–4\nFRIDGE-", "4 Hosts"]
    vals = [gs["GD1_ALL18_OWNER_REPEATS_dedup"]["oe_m5"]]
    ci_lo = [gs["GD1_ALL18_OWNER_REPEATS_dedup"]["oe_ci95"][0]]
    ci_hi = [gs["GD1_ALL18_OWNER_REPEATS_dedup"]["oe_ci95"][1]]
    cols = [PALETTE["vermilion"]]
    for pos_i in range(1, 9):
        d = mm[f"pos_{pos_i}"]
        vals.append(d["oe_m5"])
        ci_lo.append(d["oe_ci95"][0])
        ci_hi.append(d["oe_ci95"][1])
        cols.append(PALETTE["gray_mid"])
    # Reversed
    rev_oe = gs["GD1_ALL18_OWNER_REPEATS_dedup"]["rev_oe_m5"]
    rev_ci = gs["GD1_ALL18_OWNER_REPEATS_dedup"]["rev_oe_ci95"]
    vals.append(rev_oe)
    ci_lo.append(rev_ci[0])
    ci_hi.append(rev_ci[1])
    cols.append(PALETTE["indigo_light"])
    # GD2-4 FRIDGE-
    vals.append(gs["All_GD2_GD4_FRIDGE_minus_ALL9"]["oe_m5"])
    ci_lo.append(gs["All_GD2_GD4_FRIDGE_minus_ALL9"]["oe_ci95"][0])
    ci_hi.append(gs["All_GD2_GD4_FRIDGE_minus_ALL9"]["oe_ci95"][1])
    cols.append(PALETTE["teal"])
    # 4 hosts
    vals.append(gs["Hosts_4_Microb_ALL9"]["oe_m5"])
    ci_lo.append(gs["Hosts_4_Microb_ALL9"]["oe_ci95"][0])
    ci_hi.append(gs["Hosts_4_Microb_ALL9"]["oe_ci95"][1])
    cols.append(PALETTE["teal_dark"])

    x = np.arange(len(x_labels))
    ax.bar(x, vals, width=0.68, color=cols)
    yerr_lo = [max(0.0, v - l) for v, l in zip(vals, ci_lo)]
    yerr_hi = [max(0.0, h - v) for v, h in zip(vals, ci_hi)]
    ax.errorbar(x, vals, yerr=[yerr_lo, yerr_hi], fmt="none", ecolor=PALETTE["ink"], elinewidth=0.9, capsize=2.2)
    ax.axhline(1.0, color=PALETTE["slate"], linestyle="--", linewidth=0.9)
    ax.text(0.0, 0.14, "0/43.4", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=PALETTE["vermilion_dark"])
    ax.set_xticks(x)
    ax.set_xticklabels(x_labels, fontsize=9.0, rotation=45, ha="right")
    ax.set_ylim(0, 1.42)
    ax.set_ylabel("Observed / expected (Markov-5)")
    ax.set_title("Sharp 8-bp depletion in GD1 phages\n(1-mismatch, sister & host controls ~1.0)", fontsize=10.0, pad=10)

    # Panel b: Sister-phage paradox resolved via ANI identity-by-descent null curve
    ax = axes[1]
    panel_label(ax, "b", x=-0.15, y=1.06)
    syn = p3["synthetic_ani_null_curve"]
    syn_ani = [r["ani_pct"] for r in syn]
    syn_all = [r["abs_all_oe_mean"] for r in syn]
    syn_gc34 = [r["abs_gc34_oe_mean"] for r in syn]
    ax.plot(syn_ani, syn_all, "-o", color=PALETTE["charcoal"], linewidth=1.6, markersize=4.5, label="Synthetic IBD null (all 0-ct)")
    ax.plot(syn_ani, syn_gc34, "--s", color=PALETTE["indigo"], linewidth=1.4, markersize=4.0, label="Synthetic IBD null (GC 3–4/8)")

    # Plot empirical real pairs
    rp = p3["real_pair_ani_null_curve"]
    rp_ani = [r["weighted_ani_pct"] for r in rp]
    rp_oe = [r["abs_gc34_oe_whole"] for r in rp]
    ax.scatter(rp_ani, rp_oe, s=30, color=PALETTE["teal"], edgecolor=PALETTE["ink"], linewidth=0.6, zorder=4, label="Real phage pairs (0-ct null)")

    # Plot empirical DISP5 non-owner 98%-ANI siblings and GD2-4 FRIDGE- sisters
    disp_non = gs["GD1_DISP5_NON_OWNER_SIBLINGS_98ANI"]
    gd24 = gs["All_GD2_GD4_FRIDGE_minus_ALL9"]
    ax.errorbar([97.7], [disp_non["oe_m5"]], yerr=[[disp_non["oe_m5"] - disp_non["oe_ci95"][0]], [disp_non["oe_ci95"][1] - disp_non["oe_m5"]]],
                fmt="D", color=PALETTE["vermilion"], markersize=7.5, capsize=3, zorder=6, label="Dispersed non-owner GD1 (~98%)")
    ax.errorbar([74.0], [gd24["oe_m5"]], yerr=[[gd24["oe_m5"] - gd24["oe_ci95"][0]], [gd24["oe_ci95"][1] - gd24["oe_m5"]]],
                fmt="^", color=PALETTE["teal_dark"], markersize=8.0, capsize=3, zorder=6, label="GD2–4 sisters (71–76%)")
    ax.axhline(0.35, color=PALETTE["vermilion"], linestyle=":", linewidth=1.2)
    halo = [path_effects.withStroke(linewidth=2.5, foreground="white")]
    ax.text(69.8, 0.375, "Anthropic FRIDGE- relatives (0.35)", fontsize=9.0, color=PALETTE["vermilion_dark"], va="bottom", path_effects=halo)
    ax.set_xlim(68.5, 100.5)
    ax.set_ylim(-0.02, 1.25)
    ax.set_xlabel("Pairwise genome ANI (%)")
    ax.set_ylabel("Site density O/E in non-owner relative")
    ax.set_title("Sister-phage 0.35 O/E matches 97–98% IBD\n(distant GD2–4 sisters undepleted)", fontsize=10.0, pad=10)
    ax.legend(loc="lower left", bbox_to_anchor=(0.02, 0.03), fontsize=9.0, handlelength=1.2, labelspacing=0.20, borderpad=0.2)

    # Panel c: Follow-up #1 — GC-skewed 8-mer absence in 177-kb PauloDiaboli vs uniform expectation
    ax = axes[2]
    panel_label(ax, "c", x=-0.15, y=1.06)
    by_gc = p3["pd_absent_canon8_by_gc"]
    gcs = list(range(9))
    abs_pcts = [by_gc[f"gc_{g}_of_8"]["absent_pct"] for g in gcs]
    ax.bar(gcs, abs_pcts, width=0.68, color=[PALETTE["vermilion"] if g in (2, 3, 4) else PALETTE["teal_light"] for g in gcs])
    ax.axhline(p3["pd_absent_canon8_total"]["absent_pct"], color=PALETTE["ink"], linestyle="--", linewidth=1.0)
    ax.axhline(0.46, color=PALETTE["indigo"], linestyle=":", linewidth=1.2)
    ax.text(8.35, 36.5, "Empirical mean 16.6%\n(36x uniform 0.46%)", ha="right", va="bottom", fontsize=9.0, color=PALETTE["ink"], path_effects=halo)
    ax.annotate("", xy=(5.5, 16.6), xytext=(6.2, 35.0), arrowprops=dict(arrowstyle="->", color=PALETTE["ink"], lw=0.9))
    ax.set_xticks(gcs)
    ax.set_xticklabels([f"{g}/8" for g in gcs], fontsize=9.0)
    ax.set_ylim(0, 102)
    ax.set_xlabel("GC count in canonical 8-mer")
    ax.set_ylabel("8-mers absent in PauloDiaboli (%)")
    ax.set_title("Follow-up #1: GC skew supplies 8-mers\n(vermilion: 8/9 GD1 sites; host 95.8%)", fontsize=10.0, pad=10)

    save_figure(fig, str(FIG_DIR / "fig3_depletion_sisters_and_evolution"))


def make_fig4(p4: dict, dens_rows: list[dict[str, str]]) -> None:
    """Fig 4: Environmental metatranscriptome profile, gel densitometry/doublet audit, and control gaps."""
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.55), gridspec_kw={"width_ratios": [1.15, 1.15, 1.0]})
    fig.subplots_adjust(wspace=0.35)

    # Panel a: Sense-strand read-depth profile across sole expressed environmental FRIDGE locus SRR29193657_180196
    ax = axes[0]
    panel_label(ax, "a", x=-0.15, y=1.06)
    fp = p4["part_a_environmental_rnaseq"]["srr29193657_180196_expressed_locus"]["rnaseq_mapping_3M_pairs"]["feature_profile"]
    feat_order = [
        ("tRNA_5p", "5' tRNA", PALETTE["gray_mid"]),
        ("repeat1", "Rep 1", PALETTE["vermilion"]),
        ("repeat2", "Rep 2", PALETTE["vermilion"]),
        ("repeat3", "Rep 3", PALETTE["vermilion"]),
        ("FRIDGE_CDS", "FRIDGE\nCDS", PALETTE["teal"]),
        ("repeat4", "Rep 4", PALETTE["vermilion"]),
        ("intergenic", "Intergenic", PALETTE["gray_mid"]),
        ("orf2", "ORF2", PALETTE["indigo_light"]),
        ("orf3", "ORF3", PALETTE["indigo_light"]),
        ("repeat5_like", "Repeat-like 5", PALETTE["vermilion_light"]),
        ("orf4", "ORF4", PALETTE["indigo"]),
    ]
    mapped_feats = [(lbl, fp[key]["mean_depth_3M"], col) for key, lbl, col in feat_order]
    xf = np.arange(len(mapped_feats))
    depths = [m[1] for m in mapped_feats]
    fcols = [m[2] for m in mapped_feats]
    ax.bar(xf, depths, width=0.68, color=fcols)
    for xi, d in zip(xf, depths):
        if xi in (2, 4, 8, 10):
            lbl_d = "5.1–6.7x" if xi == 2 else f"{d:.1f}x"
            y_off = 3.2 if xi == 2 else 2.2
            ax.text(xi, d + y_off, lbl_d, ha="center", va="bottom", fontsize=9.0, color=PALETTE["ink"])
    ax.set_xticks(xf)
    ax.set_xticklabels([m[0] for m in mapped_feats], fontsize=9.0, rotation=45, ha="right")
    ax.set_ylim(0, 108)
    ax.set_ylabel("Mean read depth (3M-pair subsample)")
    ax.set_title("Sole expressed locus (1/154 runs)\nSRR29193657_180196 (99.5% + strand)", fontsize=10.0, pad=10)

    # Panel b: Gel densitometry audit — reported vs measured % cut
    ax = axes[1]
    panel_label(ax, "b", x=-0.16, y=1.06)
    orths = ["T7", "S08", "N18", "T1"]
    lookup = {(r["panel"], r["ortholog"]): r for r in dens_rows}
    x4 = np.arange(len(orths))
    w = 0.20
    top_meas = [float(lookup[("Fig3e_top_target", o)]["measured_pct_cut"]) for o in orths]
    top_rep = [float(lookup[("Fig3e_top_target", o)]["reported_pct_cut"]) for o in orths]
    bot_meas = [float(lookup[("Fig3e_bot_target", o)]["measured_pct_cut"]) for o in orths]
    mut_top = [float(lookup[("SF4f_top_RuvC_mut", o)]["measured_pct_cut"]) for o in orths]
    ax.bar(x4 - 1.5 * w, top_rep, width=w, color=PALETTE["vermilion_light"], label="Top (reported)")
    ax.bar(x4 - 0.5 * w, top_meas, width=w, color=PALETTE["vermilion"], label="Top (measured)")
    ax.bar(x4 + 0.5 * w, bot_meas, width=w, color=PALETTE["teal"], label="Bottom (measured)")
    ax.bar(x4 + 1.5 * w, mut_top, width=w, color=PALETTE["charcoal"], label="RuvC mut. (top)")
    ax.set_xticks(x4)
    ax.set_xticklabels(orths, fontsize=9.5)
    ax.set_ylim(0, 128)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("Cleaved DNA fraction (%)")
    ax.set_title("Gel densitometry confirms RuvC cleavage\n(4/24 active, 1/24 omitted weak, 19/24 none)", fontsize=10.0, pad=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.54, 1.0), ncol=2, fontsize=9.0, columnspacing=0.7, handletextpad=0.35, handlelength=1.2)

    # Panel c: Bottom-strand uncut doublet anomaly (upper band share of uncut signal, %)
    ax = axes[2]
    panel_label(ax, "c", x=-0.16, y=1.06)
    dbl = p4["part_b_wetlab_gel_control_audit"]["bottom_strand_doublet_summary"]
    g_labels = ["Target WT\n(S08, N18, T1)", "RuvC mutants\n(all 4 lanes)", "Non-target\n(separate gel, 4)"]
    g_vals = [
        dbl["target_S08_N18_T1_upper_frac_pct"],
        dbl["ruvc_mut_all4_upper_frac_pct"],
        dbl["nontarget_all4_upper_frac_pct"],
    ]
    g_means = [float(np.mean(v)) for v in g_vals]
    g_cols = [PALETTE["vermilion"], PALETTE["indigo"], PALETTE["teal"]]
    xg = np.arange(3)
    ax.bar(xg, g_means, width=0.52, color=g_cols, alpha=0.85)
    for xi, vals_g in zip(xg, g_vals):
        jitter = np.linspace(-0.12, 0.12, len(vals_g))
        ax.scatter(np.full(len(vals_g), xi) + jitter, vals_g, s=34, color=PALETTE["paper"], edgecolor=PALETTE["ink"], linewidth=1.0, zorder=5)
    for xi, m, vals_g in zip(xg, g_means, g_vals):
        ax.text(xi, max(vals_g) + 2.2, f"mean {m:.1f}%", ha="center", va="bottom", fontsize=9.2, fontweight="bold", color=PALETTE["ink"])
    ax.set_xticks(xg)
    ax.set_xticklabels(g_labels, fontsize=9.0)
    ax.set_xlim(-0.60, 2.60)
    ax.set_ylim(0, 48)
    ax.set_ylabel("Upper-band share of uncut doublet (%)")
    ax.set_title("Bottom-strand uncut doublet artifact\n(missing 6 controls; separate gels)", fontsize=10.0, pad=10)

    save_figure(fig, str(FIG_DIR / "fig4_metatranscriptome_and_wetlab"))


def main() -> None:
    apply_style()
    p1 = load_json("p1_family_structure_audit.json")
    p2 = load_json("p2_repeats_guides_audit.json")
    p3 = load_json("p3_depletion_evolution_audit.json")
    p4 = load_json("p4_rnaseq_and_wetlab_audit.json")
    rule_rows = load_tsv("p2_complementarity_and_rule_scan.tsv")
    dens_rows = load_tsv("p4_gel_densitometry.tsv")

    make_fig1(p1)
    make_fig2(p2, rule_rows)
    make_fig3(p3)
    make_fig4(p4, dens_rows)
    print("Generated all 4 publication figures for Conjecture #31.")


if __name__ == "__main__":
    main()
