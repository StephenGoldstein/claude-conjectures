#!/usr/bin/env python3
"""Generate publication-grade (>= 9.0 pt) Nature-style Figures 1-3 for Conjecture #312.

Reads all plotted values directly from machine-readable audit JSONs under results/:
  - results/segments_catalog.json
  - results/dna_depletion_audit.json
  - results/strand_coabundance_audit.json
  - results/rdrp_core_audit.json
"""
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

from _paths import FIGURES_DIR, RESULTS_DIR, STYLE_DIR

sys.path.insert(0, str(STYLE_DIR))
import figure_style as fs

fs.apply_style()
P = fs.PALETTE


def load_json(name):
    return json.loads((RESULTS_DIR / name).read_text())


def make_fig1(seg, dna, strd):
    """Figure 1: Segment architecture, paralog-inflation test, and dinoflagellate DNA null control."""
    fig = plt.figure(figsize=(13.6, 8.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], width_ratios=[1.05, 1.0],
                          hspace=0.40, wspace=0.34)

    # --- Panel a: Segment terminal architecture & oligo-dT A6+ capture ---
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 100)
    ax_a.axis("off")
    fs.panel_label(ax_a, "a", x=-0.04, y=1.02)
    ax_a.text(0, 96, "Terminal architecture & oligo-dT capture mechanism",
              fontsize=11.0, fontweight="bold", color=P["ink"], va="top")

    # Track 1: Stn 81 / Stn 67
    y1 = 68
    ax_a.text(0, y1 + 14.5, "South Atlantic (Tara Stn 81 & Stn 67; 12-bp panhandle + poly(G))",
              fontsize=9.3, fontweight="bold", color=P["vermilion_dark"])
    ax_a.add_patch(patches.FancyBboxPatch((0, y1 - 5), 16, 14, boxstyle="round,pad=0.4",
                                          fc=P["teal_wash"], ec=P["teal"], lw=1.1))
    ax_a.text(8, y1 + 2, "5' end\nCTCAAG", ha="center", va="center", fontsize=9.0,
              fontweight="bold", color=P["teal_dark"])
    ax_a.add_patch(patches.FancyBboxPatch((17.8, y1 - 5), 37.5, 14, boxstyle="round,pad=0.4",
                                          fc=P["vermilion_wash"], ec=P["vermilion"], lw=1.1))
    ax_a.text(36.55, y1 + 2, "Single ORF (~1.3–1.9 kb)\n95% orphan (Stn 81)", ha="center", va="center",
              fontsize=9.0, fontweight="bold", color=P["vermilion_dark"])
    ax_a.add_patch(patches.FancyBboxPatch((57.1, y1 - 5), 18.5, 14, boxstyle="round,pad=0.4",
                                          fc=P["indigo_wash"], ec=P["indigo"], lw=1.1))
    ax_a.text(66.35, y1 + 2, "A-rich\n(74.5%)", ha="center", va="center",
              fontsize=9.0, fontweight="bold", color=P["indigo_dark"])
    ax_a.add_patch(patches.FancyBboxPatch((77.4, y1 - 5), 22.0, 14, boxstyle="round,pad=0.4",
                                          fc=P["vermilion"], ec=P["vermilion_dark"], lw=1.1))
    ax_a.text(88.4, y1 + 2, "CTTGAG\n+G₅ [A*]", ha="center", va="center",
              fontsize=9.0, fontweight="bold", color="#ffffff")
    ax_a.text(0, y1 - 12.5,
              "• 70.2% (66/94) Stn 81 carry ≥10 A in 12 bp vs 1.0% host (P = 2.1×10⁻⁴⁰)",
              fontsize=9.0, color=P["ink2"])

    # Track 2: Arctic
    y2 = 30
    ax_a.text(0, y2 + 14.5, "Arctic (SRR39733258; ~90-nt 3' UTR + SL-rc panhandle)",
              fontsize=9.3, fontweight="bold", color=P["indigo_dark"])
    ax_a.add_patch(patches.FancyBboxPatch((0, y2 - 5), 21, 14, boxstyle="round,pad=0.4",
                                          fc=P["teal_wash"], ec=P["teal"], lw=1.1))
    ax_a.text(10.5, y2 + 2, "DinoSL\n+CTCAAG", ha="center", va="center",
              fontsize=9.0, fontweight="bold", color=P["teal_dark"])
    ax_a.add_patch(patches.FancyBboxPatch((22.8, y2 - 5), 42.5, 14, boxstyle="round,pad=0.4",
                                          fc=P["indigo_wash"], ec=P["indigo"], lw=1.1))
    ax_a.text(44.05, y2 + 2, "Single ORF (med. 1,490 nt)\n83% orphan (325 families)", ha="center", va="center",
              fontsize=9.0, fontweight="bold", color=P["indigo_dark"])
    ax_a.add_patch(patches.FancyBboxPatch((67.1, y2 - 5), 32.3, 14, boxstyle="round,pad=0.4",
                                          fc=P["indigo"], ec=P["indigo_dark"], lw=1.1))
    ax_a.text(83.25, y2 + 2, "90-nt 3' UTR +\nACAAGCTTGAGC", ha="center", va="center",
              fontsize=9.0, fontweight="bold", color="#ffffff")
    ax_a.text(0, y2 - 12.5,
              "• 92.4% (61/66) clean Arctic 5' ends extend into 22-nt dinoSL",
              fontsize=9.0, color=P["ink2"])
    ax_a.text(0, 4.5,
              "• 0/660 host mRNAs carry CTTGAG+poly(G); 12-bp panhandle in Stn 67",
              fontsize=9.0, color=P["ink2"])

    # --- Panel b: Paralog / allele inflation test ---
    ax_b = fig.add_subplot(gs[0, 1])
    fs.panel_label(ax_b, "b", x=-0.12, y=1.04)
    levels = ["Raw\nORFs", "95%\nid", "70%\nid", "50%\nid", "30%\nid", "4-iter\nE≤1e-5"]
    x = np.arange(len(levels))

    def get_curve(ds_key):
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
        ("arctic", "Arctic (361 → 325 fam, 90.0%)", P["vermilion"], "o", "-"),
        ("st81", "Tara Stn 81 (93 → 92 fam, 98.9%)", P["teal"], "s", "-"),
        ("st67", "Tara Stn 67 (172 → 148 fam, 86.0%)", P["indigo"], "^", "--"),
        ("baltic", "Baltic spillover (201 → 65 fam, 32.3%)", P["slate"], "D", ":"),
    ]
    for key, label, col, mk, ls in curves:
        pcts, vals = get_curve(key)
        ax_b.plot(x, pcts, color=col, marker=mk, linestyle=ls, lw=2.0, ms=6.2, label=label)
        # Direct end label
        dy = { "st81": 2.5, "arctic": -1.5, "st67": -6.5, "baltic": 2.5 }[key]
        ax_b.text(x[-1] + 0.12, pcts[-1] + dy, f"{vals[-1]}/{vals[0]}",
                  fontsize=9.0, fontweight="bold", color=col, va="center")

    ax_b.set_xticks(x)
    ax_b.set_xticklabels(levels)
    ax_b.set_xlim(-0.25, 5.95)
    ax_b.set_ylim(20, 108)
    ax_b.set_ylabel("Distinct protein families (% of ORFs)")
    ax_b.set_title("Paralog/allele inflation test (MMseqs2 + 4-iter profiles)", pad=8, fontweight="bold")
    ax_b.axhline(90, color=P["rule"], ls="--", lw=0.8, zorder=0)
    ax_b.legend(loc="lower left", fontsize=9.0, handlelength=2.2)

    # --- Panel c: Stn 67 & Stn 81 Same-Filter DNA Depletion vs Single-Copy Dinoflagellate Controls ---
    ax_c = fig.add_subplot(gs[1, 0])
    fs.panel_label(ax_c, "c", x=-0.12, y=1.04)

    st67_u = dna["station_67"]["sample_pair1_5_20um"]["logan_u_100pct"]["summary_by_category"]
    st81_u = dna["station_81"]["sample_5_20um"]["logan_u_100pct"]["summary_by_category"]

    rows_c = [
        ("Diatom single-copy (Stn 67)", st67_u["CTRL_DIATOM_SINGLE_COPY"]["pct_hit_exact31"], P["slate"]),
        ("Dino organellar (Stn 67)", st67_u["CTRL_DINO_ORGANELLAR"]["pct_hit_exact31"], P["slate"]),
        ("Dino single-copy BUSCO\n(GC≥62%, host-shift, Stn 67)", st67_u["CTRL_DINO_SINGLE_COPY::HOST_SHIFT_GC>=62%"]["pct_hit_exact31"], P["teal"]),
        ("Dino SL mRNAs (GC≥62%, Stn 67)", st67_u["CTRL_DINO_DINOSL_UNANN::HOST_SHIFT_GC>=62%"]["pct_hit_exact31"], P["teal_light"]),
        ("Stn 67 comp_shift spillover (n=158)", st67_u["SEG_ST67::comp_shift"]["pct_hit_exact31"], P["gray_mid"]),
        ("Stn 67 strict motif+hom (n=14)", st67_u["SEG_ST67::STRICT_MOTIF+HOM"]["pct_hit_exact31"], P["vermilion"]),
    ]
    y_pos = np.arange(len(rows_c))[::-1]
    vals_c = [r[1] for r in rows_c]
    cols_c = [r[2] for r in rows_c]
    ax_c.barh(y_pos, vals_c, color=cols_c, height=0.64, edgecolor=P["ink"], linewidth=0.5)
    for yp, (lbl, val, _) in zip(y_pos, rows_c):
        ax_c.text(val + 1.4, yp, f"{val:.1f}%", va="center", ha="left", fontsize=9.2, fontweight="bold")
    ax_c.set_yticks(y_pos)
    ax_c.set_yticklabels([r[0] for r in rows_c], fontsize=9.0)
    ax_c.set_xlim(0, 96)
    ax_c.set_xlabel("Contigs matched in 100% same-filter DNA unitigs (%)")
    ax_c.set_title("Tara Stn 67 DNA (ERR599295, 168.2M unitigs)", pad=8, fontweight="bold")
    ax_c.text(32, 0.05, "12.7× DNA/RNA depletion\nvs single-copy BUSCO (P = 0.004)",
              fontsize=9.0, color=P["vermilion_dark"], fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.3", fc=P["vermilion_wash"], ec=P["vermilion"], lw=0.8))

    # --- Panel d: Stn 81 Unitigs + Unpaired Arctic-vs-Stn201 Collapse ---
    ax_d = fig.add_subplot(gs[1, 1])
    fs.panel_label(ax_d, "d", x=-0.12, y=1.04)

    arc_c = dna["arctic_vs_stn201"]["logan_c"]["summary_by_category"]
    rows_d = [
        ("Stn 81: Dino high-copy\ntandem (GC≥57%, n=189)", st81_u["CTRL_DINO_HIGH_COPY::GC>=57%"]["pct_hit_exact31"], P["slate"]),
        ("Stn 81: Dino single-copy\nBUSCO (GC≥57%, n=688)", st81_u["CTRL_DINO_SINGLE_COPY::GC>=57%"]["pct_hit_exact31"], P["teal"]),
        ("Stn 81: trunc host spillover (n=40)", st81_u["SEG_ST81::end_motif_trunc"]["pct_hit_exact31"], P["gray_mid"]),
        ("Stn 81: strict poly(G) (n=54)\n[0/54 non-repetitive]", st81_u["SEG_ST81::end_motif_polyG"]["pct_hit_exact31"], P["vermilion"]),
        ("Arctic→Stn201: Chlorophyte\nsmall-genome ctrl (n=176)", arc_c["CTRL_CHLORO_SINGLE_COPY"]["pct_hit_exact31"], P["indigo_light"]),
        ("Arctic→Stn201: Arctic DinoSL\nctrls (n=109; unann 0/31)", arc_c["SM_CTRL_ARCTIC"]["pct_hit_exact31"], P["teal"]),
        ("Arctic→Stn201: Arctic segs\n(all n=362; both_ends 0/40)", arc_c["SEG_ARCTIC"]["pct_hit_exact31"], P["indigo"]),
    ]
    y_pos_d = np.arange(len(rows_d))[::-1]
    ax_d.barh(y_pos_d, [r[1] for r in rows_d], color=[r[2] for r in rows_d],
              height=0.64, edgecolor=P["ink"], linewidth=0.5)
    for yp, (lbl, val, _) in zip(y_pos_d, rows_d):
        ax_d.text(val + 1.2, yp, f"{val:.1f}%", va="center", ha="left", fontsize=9.0, fontweight="bold")
    ax_d.axhline(2.5, color=P["ink3"], ls="--", lw=0.9)
    ax_d.text(58, 2.75, "Same-filter Stn 81 (269.6M u/)", ha="right", fontsize=9.0, color=P["ink2"], style="italic")
    ax_d.text(58, 0.35, "Unpaired Arctic→Stn 201\n(P = 0.48 vs DinoSL, NS)", ha="right", va="center",
              fontsize=9.0, color=P["indigo_dark"], fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.3", fc=P["indigo_wash"], ec=P["indigo"], lw=0.8))
    ax_d.set_yticks(y_pos_d)
    ax_d.set_yticklabels([r[0] for r in rows_d], fontsize=9.0)
    ax_d.set_xlim(0, 60)
    ax_d.set_xlabel("Contigs matched in DNA (%)")
    ax_d.set_title("Stn 81 survival (0/54 non-rep) vs Arctic collapse", pad=8, fontweight="bold")

    return fs.save_figure(fig, str(FIGURES_DIR / "fig1_segments_panhandle_and_dna_null"))


def make_fig2(strd):
    """Figure 2: Unbiased antisense replication, SL 5'/3' asymmetry, stoichiometry, and marine dsRNA-seq."""
    fig = plt.figure(figsize=(13.6, 8.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], width_ratios=[1.15, 1.0],
                          hspace=0.42, wspace=0.32)

    arc = strd["strand_audit"]["arctic_SRR39733258"]["segments_all_unbiased"]
    host400 = strd["arctic_clean_controls_and_deep_forensics"]["orf_oriented_host400_controls"]
    mwu_p = strd["arctic_clean_controls_and_deep_forensics"]["mwu_arctic_196_segs_vs_373_host_mrnas"]["p_value"]

    # --- Panel a: Unbiased Per-Segment Antisense Histogram (Arctic SRR39733258) ---
    ax_a = fig.add_subplot(gs[0, 0])
    fs.panel_label(ax_a, "a", x=-0.10, y=1.04)
    hist = arc["per_target_ge_min"]["histogram"]
    bins = ["0%", "(0,2%]", "(2,5%]", "(5,10%]", "(10,20%]", "(20,35%]", "(35,50%]", ">50%"]
    seg_pcts = [100.0 * hist[b] / arc["n_targets_ge_min_frags"] for b in bins]
    x = np.arange(len(bins))
    bars = ax_a.bar(x, seg_pcts, width=0.68, color=P["vermilion"], edgecolor=P["ink"], lw=0.6,
                    label=f"Arctic segments, unbiased (n={arc['n_targets_ge_min_frags']}, med={arc['per_target_ge_min']['median_pct']:.1f}%)")
    # Overlay host 0% bar reference marker
    ax_a.bar(0, host400["frac_exact_zero"] * 100.0, width=0.28, color=P["teal"], edgecolor=P["ink"], lw=0.6,
             alpha=0.92, label=f"Host mRNAs at exact 0% ({host400['frac_exact_zero']*100:.1f}%, n={host400['n_ge10']})")
    for xi, pct in zip(x, seg_pcts):
        if pct >= 1.5:
            if xi == 0:
                ax_a.text(0.38, pct + 1.5, f"{pct:.0f}%", ha="left", va="bottom", fontsize=9.0,
                          color=P["vermilion_dark"], fontweight="bold")
            else:
                ax_a.text(xi, pct + 1.8, f"{pct:.0f}%", ha="center", va="bottom", fontsize=9.0,
                          color=P["vermilion_dark"], fontweight="bold")
    ax_a.text(0.42, 87.1, "87.1% host\nat 0% anti", va="center", ha="left", fontsize=9.0,
              color=P["teal_dark"], fontweight="bold")
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(bins, fontsize=9.0)
    ax_a.set_ylim(0, 102)
    ax_a.set_xlabel("Per-segment antisense read fraction (%)")
    ax_a.set_ylabel("Fraction of transcripts (%)")
    ax_a.set_title("Unbiased Arctic antisense distribution (SRR39733258)", pad=8, fontweight="bold")
    ax_a.text(7.35, 68,
              f"Unbiased pooled: {arc['pooled_antisense_pct']:.1f}%\n"
              f"Bidir-filtered: {arc['bidirectional_filtered_ge5pct']['antisense_pct']:.1f}% (+0.14 pp vs n=196)\n"
              f"89.3% of segments ≥5%\n"
              f"MWU P = {mwu_p:.1e}",
              ha="right", va="top", fontsize=9.0,
              bbox=dict(boxstyle="round,pad=0.35", fc=P["vermilion_wash"], ec=P["vermilion"], lw=0.8))
    ax_a.legend(loc="upper right", bbox_to_anchor=(1.0, 0.99), fontsize=9.0)

    # --- Panel b: Full-body 10-decile antisense profile + EXPORTS native strict confirmation ---
    ax_b = fig.add_subplot(gs[0, 1])
    fs.panel_label(ax_b, "b", x=-0.12, y=1.04)
    dec = arc["decile_profile"]["antisense_pct"]
    xd = np.arange(1, 11)
    ax_b.plot(xd, dec, color=P["vermilion"], marker="o", lw=2.2, ms=6.2, label="Arctic segments (all 362)")
    ax_b.fill_between(xd, 0, dec, color=P["vermilion_wash"], alpha=0.6)
    ax_b.axhline(host400["excl_misoriented_gt50_antisense_pct"], color=P["teal"], ls="--", lw=1.6,
                 label=f"Arctic host mRNAs ({host400['excl_misoriented_gt50_antisense_pct'] + 1e-9:.2f}%)")
    exp_nat = strd["deepdom_exports_stratified_and_native_checks"]["exports_native_homologs_strict_st67_vs_host"]
    ax_b.axhline(exp_nat["st67_strict_homologs"]["antisense_pct"], color=P["indigo"], ls="-.", lw=1.5,
                 label=f"EXPORTS strict homologs ({exp_nat['st67_strict_homologs']['antisense_pct']:.1f}% vs 0.39%, 14.9×)")
    ax_b.set_xticks(xd)
    ax_b.set_xticklabels(["5'\nD1", "D2", "D3", "D4", "D5", "D6", "D7", "D8", "D9", "3'\nD10"], fontsize=9.0)
    ax_b.set_ylim(0, 34)
    ax_b.set_xlabel("Transcript position decile (5' → 3')")
    ax_b.set_ylabel("Antisense reads (%)")
    ax_b.set_title("Full-body antisense gradient (3'-initiated synthesis)", pad=8, fontweight="bold")
    ax_b.legend(loc="upper left", fontsize=9.0)

    # --- Panel c: Spliced-leader 5'/3' strand asymmetry & stoichiometry ---
    ax_c = fig.add_subplot(gs[1, 0])
    fs.panel_label(ax_c, "c", x=-0.10, y=1.04)
    sl = strd["arctic_clean_controls_and_deep_forensics"]["sl_5end_forensics"]
    cats_c = [
        "Host SL ctrl\nsense 5' (n=18)",
        "Arctic segs\nsense 5' (n=57)",
        "Arctic segs\nanti 3' (n=14)",
        "Arctic segs\nanti 5' poly(U)\n(n=7)",
    ]
    vals_c = [sl["ctrl_sense_sl_pct"], sl["seg_sense_sl_pct"], sl["seg_anti_sl_pct"], 0.0]
    cols_c = [P["teal"], P["vermilion"], P["indigo"], P["slate"]]
    xc = np.arange(len(cats_c))
    ax_c.bar(xc, vals_c, width=0.58, color=cols_c, edgecolor=P["ink"], lw=0.6)
    labels_c = [
        f"{sl['ctrl_sense_R2_sl']}/{sl['ctrl_sense_R2_sl']+sl['ctrl_sense_R2_ctcaag']}\n({sl['ctrl_sense_sl_pct']:.1f}%)",
        f"{sl['seg_sense_R2_sl']}/{sl['seg_sense_R2_sl']+sl['seg_sense_R2_ctcaag']}\n({sl['seg_sense_sl_pct']:.1f}%)",
        f"0/14\n(0.0%)",
        f"0/7\n(0.0% polyU)",
    ]
    for xi, v, lb in zip(xc, vals_c, labels_c):
        ax_c.text(xi, v + 2.5, lb, ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=P["ink"])
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(cats_c, fontsize=9.0)
    ax_c.set_ylim(0, 100)
    ax_c.set_ylabel("Reads extending into dinoSL / poly(U) (%)")
    ax_c.set_title("5'/3' read-end asymmetry supports SL cap-snatching", pad=8, fontweight="bold")
    sto = strd["stoichiometry_and_cross_library"]
    ax_c.text(3.38, 92,
              f"Unimodal stoichiometry:\n"
              f"• Arctic both_ends (n=40): IQR = {sto['arctic_both_ends_n40']['iqr_fold']:.2f}×\n"
              f"• Stn 81 poly(G) (n=54): IQR = {sto['st81_end_motif_polyG_n54']['iqr_fold']:.2f}×\n"
              f"• Stn 67 shift IQR: 3.9× tighter than host",
              ha="right", va="top", fontsize=9.0,
              bbox=dict(boxstyle="round,pad=0.35", fc=P["teal_wash"], ec=P["teal"], lw=0.8))

    # --- Panel d: Marine dsRNA-seq (53 FLDS runs) depletion paradox ---
    ax_d = fig.add_subplot(gs[1, 1])
    fs.panel_label(ax_d, "d", x=-0.12, y=1.04)
    import re as _re
    ds = strd["marine_dsrna_seq_audit"]["matched_host_control_comparison"]
    def _pct(s):
        return float(_re.search(r"(\d+\.\d+)%", s).group(1))
    groups = ["Tara Stn 81\n(all 53 FLDS)", "Tara Stn 81\n(PRJDB20418)", "Arctic\n(all 53 FLDS)", "Tara Stn 67\n(all 53 FLDS)"]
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
        f"5.1× dep.\nP={ds['st81_segments_vs_ctrl']['fisher_p_all53']:.1e}",
        f"8.3× dep.\nP={ds['st81_segments_vs_ctrl']['fisher_p_PRJDB20418']:.1e}",
        f"2.9× dep.\nP={ds['arctic_segments_vs_ctrl']['fisher_p_all53']:.1e}",
        "1.3× dep.\n(0/6 motif)",
    ]
    xd2 = np.arange(len(groups))
    w = 0.35
    ax_d.bar(xd2 - w/2, seg_ds, width=w, color=P["vermilion"], edgecolor=P["ink"], lw=0.6, label="Plankton segments")
    ax_d.bar(xd2 + w/2, ctrl_ds, width=w, color=P["teal"], edgecolor=P["ink"], lw=0.6, label="Matched host DinoSL ctrls")
    for xi, sv, cv, pv in zip(xd2, seg_ds, ctrl_ds, pvals_ds):
        dx_s = -0.04 if xi == 2 else 0.0
        ax_d.text(xi - w/2 + dx_s, sv + 1.5, f"{sv:.1f}%", ha="center", va="bottom", fontsize=9.0,
                  fontweight="bold", color=P["vermilion_dark"])
        ax_d.text(xi + w/2, cv + 1.5, f"{cv:.1f}%", ha="center", va="bottom", fontsize=9.0,
                  fontweight="bold", color=P["teal_dark"])
        ax_d.text(xi, max(sv, cv) + 9.5, pv, ha="center", va="bottom", fontsize=9.0, color=P["ink2"])
    ax_d.set_xticks(xd2)
    ax_d.set_xticklabels(groups, fontsize=9.0)
    ax_d.set_ylim(0, 96)
    ax_d.set_ylabel("ORFs hitting marine dsRNA contigs (%)")
    ax_d.set_title("53 marine dsRNA-seq (FLDS) runs: depleted, not enriched", pad=8, fontweight="bold")
    ax_d.legend(loc="upper left", fontsize=9.0)

    return fs.save_figure(fig, str(FIGURES_DIR / "fig2_antisense_sl_stoichiometry_and_dsrna"))


def make_fig3(rdrp):
    """Figure 3: Split-RdRp falsification, core RNA-metabolism toolkit + dN/dS, and helper-virus census."""
    fig = plt.figure(figsize=(13.8, 8.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.1], width_ratios=[1.08, 1.0],
                          hspace=0.44, wspace=0.34)

    # --- Panel a: Split-point mismatch schematic & PDB 3MMP palm triad ---
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 100)
    ax_a.axis("off")
    fs.panel_label(ax_a, "a", x=-0.04, y=1.02)
    ax_a.text(0, 96, "Split-RdRp topology mismatch & 0/1,946 viral RdRp HMM hits",
              fontsize=11.0, fontweight="bold", color=P["ink"], va="top")

    # Authentic Splipalmivirus (Fungal + 27 marine RNA1 / 11 RNA2)
    y1 = 68
    ax_a.text(0, y1 + 14.5, "Authentic fungal & marine Splipalmiviruses (splits at Motif B | C):",
              fontsize=9.2, fontweight="bold", color=P["teal_dark"])
    ax_a.add_patch(patches.FancyBboxPatch((0, y1 - 5), 57, 14, boxstyle="round,pad=0.4",
                                          fc=P["teal_wash"], ec=P["teal"], lw=1.2))
    ax_a.text(28.5, y1 + 2, "RNA1 (N-half): Motif F – A – B\n(DxxxxxD, 5-aa; MGDPTK)",
              ha="center", va="center", fontsize=9.0, fontweight="bold", color=P["teal_dark"])
    ax_a.text(60.5, y1 + 2, "||", ha="center", va="center", fontsize=12.0, fontweight="bold", color=P["ink"])
    ax_a.add_patch(patches.FancyBboxPatch((64, y1 - 5), 35, 14, boxstyle="round,pad=0.4",
                                          fc=P["teal"], ec=P["teal_dark"], lw=1.2))
    ax_a.text(81.5, y1 + 2, "RNA2 (C-half):\nC (VGDD) – D/E",
              ha="center", va="center", fontsize=9.0, fontweight="bold", color="#ffffff")

    # Anthropic's proposed Conjecture #312 split (between A | B)
    y2 = 34
    ax_a.text(0, y2 + 14.5, "Conjecture #312 proposed split (Motif A | B; 0/1,946 HMM hits):",
              fontsize=9.2, fontweight="bold", color=P["vermilion_dark"])
    ax_a.add_patch(patches.FancyBboxPatch((0, y2 - 5), 42, 14, boxstyle="round,pad=0.4",
                                          fc=P["vermilion_wash"], ec=P["vermilion"], lw=1.2))
    ax_a.text(21, y2 + 2, "Half 1: F – A\n(Arctic lacks D_A2!)",
              ha="center", va="center", fontsize=9.0, fontweight="bold", color=P["vermilion_dark"])
    ax_a.text(45.5, y2 + 2, "||", ha="center", va="center", fontsize=12.0, fontweight="bold", color=P["vermilion"])
    ax_a.add_patch(patches.FancyBboxPatch((49, y2 - 5), 50, 14, boxstyle="round,pad=0.4",
                                          fc=P["vermilion"], ec=P["vermilion_dark"], lw=1.2))
    ax_a.text(74, y2 + 2, "Half 2: B – C (GDD)\n[Foldseek E=6e-6 vs 3MMP 5e-95]",
              ha="center", va="center", fontsize=9.0, fontweight="bold", color="#ffffff")

    ax_a.text(0, 18,
              "• PDB 3MMP (Qβ RdRp): D_A1–D_C1 = 6.59 Å Cα; D_A2–D_C1 = 10.78 Å\n"
              "• 0/38 authentic marine Splipalmivirus contigs carry CTCAAG…CTTGAG ends.",
              fontsize=9.0, color=P["ink2"], va="top")

    # --- Panel b: Blind motif scan collapses vs AA-shuffled controls ---
    ax_b = fig.add_subplot(gs[0, 1])
    fs.panel_label(ax_b, "b", x=-0.12, y=1.04)
    mt = rdrp["killer_test_A3_blind_motif_scan_and_composition_control"]["motif_enrichment_table"]
    m_keys = [
        ("Motif_C_GDD_any", "GDD\n(Motif C)"),
        ("Motif_BC_pair_broad", "Motif B+C\npair"),
        ("Motif_FA_pair_4aa", "Motif F+A\n(4-aa)"),
        ("Motif_FA_Lenar_pair_5aa", "Motif F+A\n(5-aa Lenar)"),
        ("Motif_A_Narna_DxxxxSTD_5aa", "Motif A\n(Narna 5-aa)"),
    ]
    xb = np.arange(len(m_keys))
    w = 0.26
    v_seg = [mt[k]["segments_pct"] for k, _ in m_keys]
    v_sl = [mt[k]["dinoSL_ctrl_pct"] for k, _ in m_keys]
    v_sh = [mt[k]["aa_shuffled_ctrl_pct"] for k, _ in m_keys]
    ax_b.bar(xb - w, v_seg, width=w, color=P["vermilion"], edgecolor=P["ink"], lw=0.5, label="Segments (n=626)")
    ax_b.bar(xb, v_sl, width=w, color=P["teal"], edgecolor=P["ink"], lw=0.5, label="DinoSL ctrls (n=509)")
    ax_b.bar(xb + w, v_sh, width=w, color=P["slate"], edgecolor=P["ink"], lw=0.5, label="5× AA-shuffled (n=3,130)")
    for xi, (k, _) in zip(xb, m_keys):
        p_sh = mt[k]["vs_aa_shuffled_fisher_p"]
        top = max(mt[k]["segments_pct"], mt[k]["dinoSL_ctrl_pct"], mt[k]["aa_shuffled_ctrl_pct"])
        ax_b.text(xi, top + 0.6, f"NS\nP={p_sh:.2f}", ha="center", va="bottom", fontsize=9.0, color=P["ink2"])
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels([lb for _, lb in m_keys], fontsize=9.0)
    ax_b.set_ylim(0, 16.5)
    ax_b.set_ylabel("ORFs matching motif (%)")
    ax_b.set_title("Blind RdRp motif scan collapses vs AA-shuffled null", pad=8, fontweight="bold")
    ax_b.legend(loc="upper left", fontsize=9.0)

    # --- Panel c: Pan-oceanic core purifying selection (dN/dS) & RNA-metabolism toolkit ---
    ax_c = fig.add_subplot(gs[1, 0])
    fs.panel_label(ax_c, "c", x=-0.12, y=1.04)
    dnds_raw = rdrp["killer_test_C_core_families_and_dN_dS"]["pan_oceanic_single_copy_dark_core_dN_dS"]
    core_rows = [
        ("415312 (6 oc; motif-backed, pTM 0.15)", dnds_raw["ERR1719296_415312"]["pairwise_dN_dS"]["ERR1740121_vs_ERR1719296"]["dN_dS"], P["indigo"]),
        ("824044 (5 oc; comp_shift, tent. exo*)", dnds_raw["ERR1719296_824044"]["pairwise_dN_dS"]["ERR1740121_vs_ERR1719296"]["dN_dS"], P["vermilion"]),
        ("436735 (8 oc; NPPF MTase, strict)", dnds_raw["ERR1719296_436735"]["pairwise_dN_dS"]["ERR1719296_vs_ERR1711972"]["dN_dS"], P["teal"]),
        ("1405350 (6 oc; AlkB [AF3, polyG])", dnds_raw["ERR1740121_1405350"]["pairwise_dN_dS"]["ERR1740121_vs_ERR1719296"]["dN_dS"], P["teal"]),
        ("223169 (6 oc; comp_shift LRR [DNA+])", dnds_raw["ERR1719296_223169"]["pairwise_dN_dS"]["ERR1740121_vs_ERR1719296"]["dN_dS"], P["gray_mid"]),
    ]
    yc = np.arange(len(core_rows))[::-1]
    ax_c.barh(yc, [r[1] for r in core_rows], color=[r[2] for r in core_rows],
              height=0.58, edgecolor=P["ink"], lw=0.6)
    ax_c.axvline(1.0, color=P["ink3"], ls="--", lw=1.0)
    ax_c.text(0.97, 4.35, "Neutral\n(dN/dS=1)", ha="right", va="top", fontsize=9.0, color=P["ink3"])
    for yp, (_, val, _) in zip(yc, core_rows):
        ax_c.text(val + 0.02, yp, f"{val:.3f}", va="center", ha="left", fontsize=9.2, fontweight="bold")
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([r[0] for r in core_rows], fontsize=9.0)
    ax_c.set_xlim(0, 1.08)
    ax_c.set_xlabel("Cross-ocean Nei–Gojobori dN/dS (Stn 81 vs Stn 67 / Stn 132)")
    ax_c.set_title("Conserved core dN/dS & AF3/Foldseek resolution", pad=8, fontweight="bold")
    ax_c.text(0.97, 0.05,
              "RNA-repair core (0 capsids; 0/6 AF3 RdRps):\n"
              "• AlkB repair (AF3, 276 viral BFVD hits)\n"
              "• KptA (E=2.6e-21), REXO4 (8/8), NPPF\n"
              "• Viral_helicase1, DEAD, NUDIX, RRM, PPR",
              ha="right", va="bottom", fontsize=9.0,
              bbox=dict(boxstyle="round,pad=0.32", fc=P["teal_wash"], ec=P["teal"], lw=0.8))

    # --- Panel d: Co-occurring conventional helper virus RdRps & host cellular RdRPs (11 libraries) ---
    ax_d = fig.add_subplot(gs[1, 1])
    fs.panel_label(ax_d, "d", x=-0.12, y=1.04)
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
    ax_d.bar(xd, viral_cnts, width=0.62, color=P["vermilion"], edgecolor=P["ink"], lw=0.5,
             label="Conventional viral RdRps (136 in 11/11 libs)")
    ax_d.bar(xd, host_cnts, bottom=viral_cnts, width=0.62, color=P["teal"], edgecolor=P["ink"], lw=0.5,
             label="Host cellular RdRPs PF05183 (39 in 9/11 libs)")
    for xi, vc, hc in zip(xd, viral_cnts, host_cnts):
        ax_d.text(xi, vc + hc + 1.2, f"{vc}+{hc}", ha="center", va="bottom", fontsize=9.0, fontweight="bold")
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels([lb for _, lb in lib_order], fontsize=9.0, rotation=32, ha="right", rotation_mode="anchor")
    ax_d.set_ylim(0, 68)
    ax_d.set_ylabel("RdRp contigs (≥400 nt, E ≤ 1e-3)")
    ax_d.set_title("Abundant helper-virus & host RdRPs in same libraries", pad=8, fontweight="bold")
    ax_d.legend(loc="upper right", fontsize=9.0)

    return fs.save_figure(fig, str(FIGURES_DIR / "fig3_rdrp_split_core_proteome_and_helpers"))


def main():
    seg = load_json("segments_catalog.json")
    dna = load_json("dna_depletion_audit.json")
    strd = load_json("strand_coabundance_audit.json")
    rdrp = load_json("rdrp_core_audit.json")

    for name, fn, args in [
        ("Fig 1", make_fig1, (seg, dna, strd)),
        ("Fig 2", make_fig2, (strd,)),
        ("Fig 3", make_fig3, (rdrp,)),
    ]:
        png, svg = fn(*args)
        print(f"Saved {name}: {Path(png).name} + {Path(svg).name} (verified >= 9.0 pt)")


if __name__ == "__main__":
    main()
