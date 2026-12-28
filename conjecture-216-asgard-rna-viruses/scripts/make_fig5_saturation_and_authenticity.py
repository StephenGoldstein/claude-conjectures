#!/usr/bin/env python3
"""Generate publication-grade Figure 5 for Conjecture #216 (Pillars 5 & 6):
Five-phylum Orthornavirae AU topology unidentifiability, calibrated viral RdRp
pHMM specificity, PRJDB5090 coastal 0 m seawater rRNA audit (0 Asgard 16S), and
purified extracellular FLDS sister clade (BDQA01000270) vs. Lineage 1 codon fit.
"""
from __future__ import annotations

import csv
import json
import sys
from collections import Counter
from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec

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


def load_json(name: str) -> dict:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def load_tsv(name: str) -> list[dict[str, str]]:
    with (DATA_DIR / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> None:
    apply_pub_style()

    p5 = load_json("p5_orthornavirae_saturation_audit.json")
    p6 = load_json("p6_rdrp_authenticity_audit.json")
    au_rows = load_tsv("p5_au_topology_tests.tsv")
    p6_rows = load_tsv("p6_rdrp_authenticity_summary.tsv")

    fig = plt.figure(figsize=(15.6, 11.2), facecolor=BG_WHITE)
    outer = GridSpec(
        2, 2,
        figure=fig,
        left=0.195, right=0.985, top=0.935, bottom=0.072,
        wspace=0.44, hspace=0.40,
        width_ratios=[1.05, 1.0],
        height_ratios=[1.08, 1.0],
    )

    # =========================================================================
    # PANEL A: Pillar 5 — 36 constrained 5-phylum Orthornavirae AU topology tests
    # =========================================================================
    ax_a = fig.add_subplot(outer[0, 0])
    clean_ax(ax_a)
    add_panel_label(ax_a, "A", x=-0.38, y=1.06, fontsize=18.0)
    set_panel_title(ax_a, "Five-phylum Orthornavirae AU topology tests", pad=12.0, fontsize=13.5)

    topo_specs = [
        ("T0_unconstrained", "Unconstrained ML (T0)"),
        ("T1_sister_Durnavirales", "Sister to Durnavirales"),
        ("T2_sister_Pisuviricota", "Sister to Pisuviricota"),
        ("T3_sister_Duplornaviricota", "Sister to Duplornaviricota"),
        ("T4_sister_Lenarviricota", "Sister to Lenarviricota"),
        ("T5_sister_Kitrinoviricota", "Sister to Kitrinoviricota"),
        ("T6_sister_Negarnaviricota", "Sister to Negarnaviricota"),
        ("T7_sister_Cystoviridae", "Sister to Cystoviridae"),
        ("T8_basal", "Basal euk. / all RNA (RT)"),
    ]
    suite_specs = [
        ("trim50_free_bestfit", "trim50 best-fit", PAL["vermilion"], "o", -0.24),
        ("trim50_free_secondary", "trim50 secondary", PAL["indigo"], "s", -0.12),
        ("trim70_free_bestfit", "trim70 best-fit", PAL["teal"], "^", 0.00),
        ("rt_trim50_free_bestfit", "RT-rooted", PAL["slate"], "D", 0.12),
        ("trim50_pmsf_c20", "trim50 LG+C20", PAL["amber"], "v", 0.24),
    ]
    present_suites = {r["suite"] for r in au_rows}
    suite_specs = [s for s in suite_specs if s[0] in present_suites]

    p_map: dict[tuple[str, str], float] = {}
    for r in au_rows:
        tid = "T8_basal" if r["topology_id"].startswith("T8_") else r["topology_id"]
        p_map[(r["suite"], tid)] = float(r["p_AU"])

    y_a = np.arange(len(topo_specs))[::-1]
    ax_a.axvspan(0.0, 0.05, color=PAL["vermilion_wash"], zorder=0)
    ax_a.axvline(0.05, color=PAL["vermilion_dark"], linestyle="--", linewidth=1.2, zorder=1)
    ax_a.text(
        0.072, 7.80, "Reject\n(P < 0.05)",
        fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
        ha="left", va="center", path_effects=HALO,
    )

    for yi, (tid, _) in zip(y_a, topo_specs):
        vals = [p_map[(sk, tid)] for sk, _, _, _, _ in suite_specs]
        ax_a.plot([min(vals), max(vals)], [yi, yi], color=PAL["gray_bar"], linewidth=1.8, zorder=2)

    for sk, slbl, scol, smk, dy in suite_specs:
        xs = [p_map[(sk, tid)] for tid, _ in topo_specs]
        ax_a.scatter(
            xs, y_a + dy, s=44, marker=smk,
            facecolor=scol, edgecolor=INK_BLACK, linewidth=0.6, label=slbl, zorder=4,
        )

    cons_p = [
        p_map[(sk, tid)]
        for sk, _, _, _, _ in suite_specs
        for tid, _ in topo_specs
        if tid != "T0_unconstrained"
    ]
    n_cons_tot = len(cons_p)
    n_cons_nr = sum(1 for v in cons_p if v >= 0.05)
    pct_ge5 = float(p5["key_findings"]["trim50_pct_all_pairs_ge_5_0_wolf"])
    max_p = max(p_map.values())
    xlim_hi = max(0.95, min(1.06, max_p + 0.08))
    ax_a.text(
        xlim_hi - 0.02, 6.25,
        f"{n_cons_nr}/{n_cons_tot} constrained NS\n(P-AU {min(cons_p):.3f}-{max(cons_p):.3f})\n{pct_ge5:.1f}% >= 5 subs/site",
        fontsize=11.8, fontweight="bold", color=INK_BLACK, ha="right", va="center",
        path_effects=HALO,
    )
    ax_a.set_yticks(y_a)
    ax_a.set_yticklabels([lbl for _, lbl in topo_specs], fontsize=11.8)
    ax_a.set_xlim(0.0, xlim_hi)
    ax_a.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0] if xlim_hi >= 1.0 else [0.0, 0.2, 0.4, 0.6, 0.8])
    ax_a.set_ylim(-0.65, len(topo_specs) - 0.30)
    ax_a.set_xlabel("Approximately Unbiased (AU) test P-value", fontsize=12.0, fontweight="bold")
    ax_a.legend(loc="lower right", frameon=False, fontsize=11.8, handletextpad=0.25, labelspacing=0.22)

    # =========================================================================
    # PANEL B: Pillar 6a — Calibrated viral RdRp pHMM specificity & ordered B->C
    # =========================================================================
    ax_b = fig.add_subplot(outer[0, 1])
    clean_ax(ax_b)
    add_panel_label(ax_b, "B", x=-0.36, y=1.06, fontsize=18.0)
    set_panel_title(ax_b, "Calibrated viral RdRp pHMM specificity", pad=12.0, fontsize=13.5)

    ord_bc = p6["specialized_rdrp_phmms"]["ordered_motif_BC_verification"]
    n_l1_bc_pass = sum(
        1 for db_k in ("palm_annot_motifs", "rdrp_scan", "olendraite77")
        for rec in ord_bc[db_k]
        if (rec["target"].startswith("L1_RDRP_") or rec["query"].startswith("L1_RDRP_"))
        and rec["ordered_B_before_C"]
    )
    n_l1_bc_tot = sum(
        1 for db_k in ("palm_annot_motifs", "rdrp_scan", "olendraite77")
        for rec in ord_bc[db_k]
        if rec["target"].startswith("L1_RDRP_") or rec["query"].startswith("L1_RDRP_")
    )

    def group_rates(grp_name: str, exclude_hiv_rt: bool = False) -> tuple[int, int, int, int]:
        sub = [r for r in p6_rows if r["group"] == grp_name]
        if exclude_hiv_rt:
            sub = [r for r in sub if "HIV1_RT" not in r["seq_id"]]
        n = len(sub)
        cal = sum(
            1 for r in sub
            if any(r[c] not in ("", "none") for c in ("palm_annot_palm_hit", "palm_annot_motifs_hit", "rdrp_scan_hit", "olendraite77_hit"))
        )
        neo_raw = sum(1 for r in sub if r["neordrp2_hit"] not in ("", "none"))
        neo_bonf = sum(
            1 for r in sub
            if r["neordrp2_E_bonf"] not in ("", "none") and float(r["neordrp2_E_bonf"]) <= 1e-2
        )
        return n, cal, neo_raw, neo_bonf

    cls_specs = [
        ("Pos. RdRp ctrl (22)", "POS_CTRL", False),
        ("Lineage 1 RdRp (17)", "L1_RdRp", False),
        ("Lineage 1 ORF1 (12)", "L1_ORF1", False),
        ("Cellular pol. (7)", "CTRL_CELL", True),
        ("Rev. decoys (17)", "NEG_REV", False),
        ("Shuffled decoys (17)", "NEG_SHUF", False),
    ]
    y_b = np.arange(len(cls_specs))[::-1]
    h_b = 0.36
    cal_pcts, neo_pcts, b_notes = [], [], []
    for lbl, gkey, excl in cls_specs:
        n, cal, neo_raw, neo_bonf = group_rates(gkey, exclude_hiv_rt=excl)
        cal_pcts.append(100.0 * cal / n)
        neo_pcts.append(100.0 * neo_raw / n)
        if gkey == "L1_RdRp":
            b_notes.append(f"{cal}/{n} ({n_l1_bc_pass}/{n_l1_bc_tot} B->C) | {neo_raw}/{n} raw")
        elif gkey == "POS_CTRL":
            b_notes.append(f"{cal}/{n} | {neo_raw}/{n}")
        elif gkey == "NEG_SHUF" and neo_bonf > 0:
            b_notes.append(f"0/{n} cal. | {neo_raw}/{n} raw ({neo_bonf} Bonf.)")
        else:
            b_notes.append(f"0/{n} cal. | {neo_raw}/{n} raw")

    ax_b.barh(
        y_b + h_b / 2, cal_pcts, height=h_b,
        color=PAL["teal"], edgecolor=INK_BLACK, linewidth=0.7,
        label="Calibrated suites (B->C)",
    )
    ax_b.barh(
        y_b - h_b / 2, neo_pcts, height=h_b,
        color=PAL["vermilion_light"], edgecolor=INK_BLACK, linewidth=0.7,
        label="NeoRdRp2 raw",
    )
    for yi, cp, npct, note in zip(y_b, cal_pcts, neo_pcts, b_notes):
        ax_b.text(
            max(cp, npct) + 2.8, yi, note,
            va="center", ha="left", fontsize=11.8,
            color=PAL["teal_dark"] if "B->C" in note else INK,
            fontweight="bold" if "B->C" in note else "normal",
        )
    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels([c[0] for c in cls_specs], fontsize=11.8)
    ax_b.set_xlim(0, 195)
    ax_b.set_xticks([0, 25, 50, 75, 100])
    ax_b.set_ylim(-0.65, len(cls_specs) + 0.25)
    ax_b.set_xlabel(r"Sequences hit at $E \leq 0.01$ (%)", fontsize=12.0, fontweight="bold")
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.45, 1.03), ncol=2, frameon=False, fontsize=11.8, handlelength=1.0, columnspacing=0.9)

    # =========================================================================
    # PANEL C: Pillar 6b — PRJDB5090 0 m coastal seawater rRNA community audit
    # =========================================================================
    ax_c = fig.add_subplot(outer[1, 0])
    clean_ax(ax_c)
    add_panel_label(ax_c, "C", x=-0.38, y=1.06, fontsize=18.0)
    set_panel_title(ax_c, "PRJDB5090 0 m seawater rRNA audit (1.29M contigs)", pad=12.0, fontsize=13.5)

    ja = p6["prjdb5090_habitat_and_bdqa_translation_followup"]["jam_rrna_and_fraction_audit"]
    totals: Counter[str] = Counter()
    for run_d in ja["per_run_jam"].values():
        for rk, rv in run_d["rrna_ge120bp_ge80id"].items():
            totals[rk] += int(rv)

    n_euk = sum(v for k, v in totals.items() if k.startswith("Euk_"))
    n_bact = sum(v for k, v in totals.items() if k.startswith("Bact_"))
    n_mgii = totals.get("Arch_MGII_Poseidoniales_16S", 0)
    n_mgi = totals.get("Arch_Nitrosopumilus_16S", 0)
    n_bathy = totals.get("Arch_Bathyarchaeota_16S", 0)
    n_asg = int(ja["asgard_16s_hits_all_5_jam_runs"])

    comm_rows = [
        ("Marine picoeukaryotes\n(18S + chloroplast)", n_euk, PAL["indigo"], f"{n_euk}"),
        ("Marine bacteria\n(Cyano/SAR11/Flavo/etc.)", n_bact, PAL["teal"], f"{n_bact}"),
        ("Pelagic MGII archaea\n(Poseidoniales 16S)", n_mgii, PAL["amber_fill"], f"{n_mgii}"),
        ("Pelagic MGI archaea\n(Nitrosopumilus 16S)", n_mgi, PAL["amber"], f"{n_mgi}"),
        ("Bathyarchaeota 16S\n(weak 81.8% hit)", n_bathy, PAL["gray_bar"], f"{n_bathy}"),
        ("Asgardarchaeota 16S\n(MK-D1 / Heimdall)", n_asg, PAL["vermilion"], "0 across 5 runs"),
    ]
    y_c = np.arange(len(comm_rows))[::-1]
    ax_c.barh(y_c, [r[1] for r in comm_rows], height=0.60, color=[r[2] for r in comm_rows], edgecolor=INK_BLACK, linewidth=0.7, zorder=2)
    for yi, (_, val, _, txt) in zip(y_c, comm_rows):
        ax_c.text(
            val + 2.8, yi, txt,
            va="center", ha="left", fontsize=11.8,
            fontweight="bold" if val == 0 else "normal",
            color=PAL["vermilion_dark"] if val == 0 else INK,
        )
    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels([r[0] for r in comm_rows], fontsize=11.8)
    ax_c.set_xlim(0, 168)
    ax_c.set_xlabel(r"rRNA contigs ($\geq$120 bp, $\geq$80% ID)", fontsize=12.0, fontweight="bold")

    # =========================================================================
    # PANEL D: Pillar 6c — Purified <0.2 um seawater sister BDQA01000270 vs L1 RSCU
    # =========================================================================
    ax_d = fig.add_subplot(outer[1, 1])
    clean_ax(ax_d)
    add_panel_label(ax_d, "D", x=-0.36, y=1.06, fontsize=18.0)
    set_panel_title(ax_d, "Coastal FLDS sister vs. Lineage 1 codon fit", pad=12.0, fontsize=13.5)

    prj = p6["prjdb5090_habitat_and_bdqa_translation_followup"]
    corr_map = prj["bdqa_vs_l1_rscu_and_composition"]["correlations_raw_and_gc3_partial"]
    ref_specs = [
        ("Arch_Prometheo_MKD1_GCF_008000775", "Asgard MK-D1\n(Lokiarchaeia)"),
        ("Bact_SAR11_Pelagibacter_GCF_000012345", "SAR11\n(marine bact.)"),
        ("Arch_Nitrosopumilus_GCF_000018465", "MGI Nitrosopum.\n(pelagic arch.)"),
        ("Euk_Thalassiosira_pseudo_GCF_000149405", "T. pseudonana\n(marine diatom)"),
    ]
    l1a_keys = ["L1a_SRR25689500_22760", "L1a_SRR11829260_46916"]
    l1b_keys = ["L1b_SRR11829260_104685", "L1b_DRR851383_184289"]

    def get_partial_r(qkey: str, refkey: str) -> float:
        for row in corr_map[qkey]:
            if row["ref"] == refkey:
                return float(row["partial_rscu_gc3_r"])
        raise KeyError((qkey, refkey))

    y_d = np.arange(len(ref_specs))[::-1]
    ax_d.axvline(0.0, ymin=0.13, ymax=0.84, color=REF_LINE, linestyle="--", linewidth=1.0, zorder=1)
    for yi, (rkey, _) in zip(y_d, ref_specs):
        l1a_vals = [get_partial_r(lk, rkey) for lk in l1a_keys]
        l1b_vals = [get_partial_r(lk, rkey) for lk in l1b_keys]
        all_l1 = l1a_vals + l1b_vals
        bdqa_val = get_partial_r("BDQA01000270_Jam_full_11", rkey)
        ax_d.plot([min(all_l1), max(all_l1)], [yi, yi], color=PAL["gray_bar"], linewidth=2.0, solid_capstyle="round", zorder=2)
        ax_d.scatter(
            l1a_vals, [yi] * len(l1a_vals), s=64, marker="o",
            facecolor=PAL["vermilion"], edgecolor=INK_BLACK, linewidth=0.75, zorder=5,
            label="L1a (2)" if yi == y_d[0] else None,
        )
        ax_d.scatter(
            l1b_vals, [yi] * len(l1b_vals), s=64, marker="^",
            facecolor=PAL["amber_fill"], edgecolor=INK_BLACK, linewidth=0.75, zorder=4,
            label="L1b (2)" if yi == y_d[0] else None,
        )
        ax_d.scatter(
            [bdqa_val], [yi], s=84, marker="D",
            facecolor=PAL["teal_dark"], edgecolor=INK_BLACK, linewidth=0.85, zorder=6,
            label="BDQA01000270" if yi == y_d[0] else None,
        )
        if rkey == "Arch_Prometheo_MKD1_GCF_008000775":
            ax_d.text(
                bdqa_val - 0.04, yi, f"{bdqa_val:+.3f}",
                va="center", ha="right", fontsize=11.8, fontweight="bold", color=PAL["teal_dark"],
            )
            ax_d.text(
                max(l1a_vals) + 0.04, yi, f"L1a {min(l1a_vals):+.2f}..{max(l1a_vals):+.2f}",
                va="center", ha="left", fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
            )

    ax_d.text(
        0.50, 0.04,
        r"BDQA01000270: $<0.2\,\mu\mathrm{m}$ virion filtrate; 0 GGTGA; 0 Kozak",
        transform=ax_d.transAxes, ha="center", va="bottom",
        fontsize=11.8, fontweight="normal", color=INK,
    )
    ax_d.set_yticks(y_d)
    ax_d.set_yticklabels([lbl for _, lbl in ref_specs], fontsize=11.8)
    ax_d.set_xlim(-0.50, 1.24)
    ax_d.set_ylim(-0.85, 3.85)
    ax_d.set_xticks([-0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_d.set_xlabel("GC3-controlled partial RSCU r", fontsize=12.0, fontweight="bold")
    ax_d.legend(loc="upper center", bbox_to_anchor=(0.48, 1.03), ncol=3, frameon=False, fontsize=11.8, handletextpad=0.2, columnspacing=0.6)

    out_stem = str(FIGURES_DIR / "fig5_saturation_and_authenticity")
    png_path, svg_path = save_pub_fig(fig, out_stem, dpi=300, min_pt=11.5)
    print(f"Saved {png_path} and {svg_path}")


if __name__ == "__main__":
    main()
