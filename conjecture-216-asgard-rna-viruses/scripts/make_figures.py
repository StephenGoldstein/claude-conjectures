#!/usr/bin/env python3
"""Generate publication-grade 300-DPI PNG and vector SVG Figures 1-4 for Conjecture #216.

Reads strictly from tracked results/*.json and data/* files via scripts/_paths.py
so figures regenerate cleanly from a fresh git checkout with zero cache dependency.

Outputs under figures/:
  1. fig1_crispr_spacers_and_rt.{png,svg}
  2. fig2_virome_phylogeny_and_dsrna.{png,svg}
  3. fig3_translation_rbs_and_codons.{png,svg}
  4. fig4_habitat_controls_and_followups.{png,svg}
"""
from __future__ import annotations

import csv
import json
import math
import re
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrow, Patch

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
    RULE_LINE,
    add_panel_label,
    apply_pub_style,
    clean_ax,
    save_pub_fig,
    set_panel_title,
)

HALO = [pe.withStroke(linewidth=2.2, foreground=BG_WHITE)]


def fmt_half_up(value: float, digits: int = 3) -> str:
    q = Decimal("1").scaleb(-digits)
    return str(Decimal(str(value)).quantize(q, rounding=ROUND_HALF_UP))


def load_json(name: str) -> dict:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def load_tsv(name: str) -> list[dict[str, str]]:
    with (DATA_DIR / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def deterministic_strip_offsets(vals: list[float] | np.ndarray, half_width: float = 0.16, n_lanes: int = 7) -> np.ndarray:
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


def parse_newick_patristic(tree_text: str) -> tuple[list[dict], list[int], dict[int, list[tuple[int, float]]]]:
    tokens = re.findall(r"\(|\)|,|;|[^(),;:\s]+|:[0-9.eE+-]+", tree_text.strip())
    pos = 0
    nodes: list[dict] = []

    def parse_node() -> int:
        nonlocal pos
        idx = len(nodes)
        nodes.append({"name": "", "len": 0.0, "children": [], "parent": None})
        if tokens[pos] == "(":
            pos += 1
            while True:
                child = parse_node()
                nodes[idx]["children"].append(child)
                nodes[child]["parent"] = idx
                if tokens[pos] == ",":
                    pos += 1
                elif tokens[pos] == ")":
                    pos += 1
                    break
        if pos < len(tokens) and tokens[pos] not in (",", ")", ";") and not tokens[pos].startswith(":"):
            nodes[idx]["name"] = tokens[pos]
            pos += 1
        if pos < len(tokens) and tokens[pos].startswith(":"):
            nodes[idx]["len"] = float(tokens[pos][1:])
            pos += 1
        return idx

    parse_node()
    tips = [i for i, n in enumerate(nodes) if not n["children"]]
    adj: dict[int, list[tuple[int, float]]] = {i: [] for i in range(len(nodes))}
    for i, n in enumerate(nodes):
        if n["parent"] is not None:
            adj[i].append((n["parent"], n["len"]))
            adj[n["parent"]].append((i, n["len"]))
    return nodes, tips, adj


def distances_from_node(start: int, adj: dict[int, list[tuple[int, float]]]) -> dict[int, float]:
    dist = {start: 0.0}
    stack = [start]
    while stack:
        u = stack.pop()
        for v, w in adj[u]:
            if v not in dist:
                dist[v] = dist[u] + w
                stack.append(v)
    return dist


# =============================================================================
# FIGURE 1: CRISPR spacers, codon-position bias, RT machinery, contig validation
# =============================================================================
def make_fig1(p1: dict) -> tuple[str, str]:
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 10.6), facecolor=BG_WHITE)
    fig.subplots_adjust(left=0.18, right=0.98, top=0.93, bottom=0.11, hspace=0.42, wspace=0.38)

    # --- Panel A: Spacer-hit attrition & decoy validation ---
    ax = axes[0, 0]
    clean_ax(ax)
    sd = p1["spacer_search_and_decoys"]
    sens = sd["sensitivity_by_mismatch_cutoff"]
    labels_a = [
        "Raw SOKP01 hits",
        "Clean RNA hits",
        "Lineage 1 (SOKP01)",
        "Lineage 2 / Durna.",
        r"Strict ($\leq$2 mm)",
        "Mirrored decoys",
        "Dinuc. decoys",
    ]
    vals_a = [
        sd["raw_hits_by_tag"]["real_SOKP01"],
        sens["anthropic_threshold"]["sokp01_non_host_all"],
        sens["anthropic_threshold"]["sokp01_L1_confirmed_or_related"],
        sens["anthropic_threshold"]["sokp01_L2_durnavirales"],
        sens["le_2mm"]["sokp01_non_host_all"],
        sd["decoy_mirrored_hits"],
        sd["decoy_dinuc_shuffled_hits"],
    ]
    colors_a = [
        PAL["gray_bar"],
        PAL["indigo"],
        PAL["vermilion"],
        PAL["teal"],
        PAL["slate"],
        PAL["slate_mid"],
        PAL["slate_mid"],
    ]
    y_a = np.arange(len(labels_a))[::-1]
    ax.barh(y_a, vals_a, height=0.62, color=colors_a, edgecolor=INK_BLACK, linewidth=0.7)
    ax.set_yticks(y_a)
    ax.set_yticklabels(labels_a, fontsize=11.8)
    ax.set_xlim(0, 96)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_xlabel("Matching RNA contigs (count)", fontsize=12.0, fontweight="bold")

    notes_a = [
        "55 (39 rep. + 3 self)",
        "13",
        "3 (1 RdRp + 2 frag.)",
        "0",
        "1 (0 L1, 0 L2)",
        "0 / 1,602",
        "0 / 4,806",
    ]
    for yi, val, note in zip(y_a, vals_a, notes_a):
        ax.text(
            val + 1.5, yi, note,
            va="center", ha="left", fontsize=11.8,
            fontweight="bold" if val in (3, 13) else "normal",
            color=PAL["vermilion_dark"] if val == 3 else INK,
        )
    add_panel_label(ax, "A", x=-0.36, y=1.06, fontsize=18.0)
    set_panel_title(ax, "Spacer-hit attrition and decoy validation", pad=12.0, fontsize=13.5)

    # --- Panel B: Codon-position mismatch enrichment ---
    ax = axes[0, 1]
    clean_ax(ax)
    cm = p1["codon_position_mismatch_analysis"]
    audit_d = cm["sokp01_clean_ge150bp_10_dedup_sites_tblastx_verified"]
    anth_d = cm["anthropic_snapshot_comparison"]

    audit_counts = [audit_d["pos1"], audit_d["pos2"], audit_d["pos3"]]
    anth_counts = [anth_d["pos1"], anth_d["pos2"], anth_d["pos3"]]
    audit_pct = [100.0 * c / audit_d["n_mismatches"] for c in audit_counts]
    anth_pct = [100.0 * c / anth_d["n"] for c in anth_counts]

    x_b = np.arange(3)
    w_b = 0.37
    ax.bar(
        x_b - w_b / 2, audit_pct, width=w_b,
        color=PAL["vermilion"], edgecolor=INK_BLACK, linewidth=0.7,
        label=f"Audit dedup (n = {audit_d['n_mismatches']})",
    )
    ax.bar(
        x_b + w_b / 2, anth_pct, width=w_b,
        color=PAL["indigo"], edgecolor=INK_BLACK, linewidth=0.7,
        label=f"Anthropic (n = {anth_d['n']})",
    )
    ax.axhline(100.0 / 3.0, color=REF_LINE, linestyle="--", linewidth=1.1, zorder=2)
    ax.text(
        -0.42, 36.2, "Uniform null (33.3%)",
        fontsize=11.8, fontweight="normal", color=INK, va="bottom", ha="left", path_effects=HALO,
    )
    for i in range(3):
        ax.text(
            x_b[i] - w_b / 2, audit_pct[i] + 2.2,
            f"{audit_counts[i]}\n({audit_pct[i]:.1f}%)",
            ha="center", va="bottom", fontsize=11.8,
            color=PAL["vermilion_dark"], fontweight="bold" if i == 2 else "normal",
        )
        ax.text(
            x_b[i] + w_b / 2, anth_pct[i] + 2.2,
            f"{anth_counts[i]}\n({anth_pct[i]:.1f}%)",
            ha="center", va="bottom", fontsize=11.8,
            color=PAL["indigo_dark"], fontweight="normal",
        )
    ax.set_xticks(x_b)
    ax.set_xticklabels(["1st codon\nposition", "2nd codon\nposition", "3rd codon\n(wobble)"], fontsize=11.8)
    ax.set_ylim(0, 114)
    ax.set_ylabel("Spacer mismatches (%)", fontsize=12.0, fontweight="bold")
    ax.legend(loc="upper left", frameon=False, fontsize=11.8)
    add_panel_label(ax, "B", x=-0.16, y=1.06, fontsize=18.0)
    set_panel_title(ax, "Codon-position mismatch enrichment", pad=12.0, fontsize=13.5)

    # --- Panel C: CRISPR-Cas & verified RT prevalence (HQ completeness-matched) ---
    ax = axes[1, 0]
    clean_ax(ax)
    mach = p1["rna_acquisition_machinery"]
    hq = mach["sokp01_hq_103"]
    ctrl = mach["non_sokp01_loki_ctrl_16"]
    fish = mach["fisher_tests_hq_103_vs_ctrl_16"]

    feats_c = [
        ("Cas10 (Type III)", 100.0 * hq["Cas10"]["fraction"], 100.0 * ctrl["Cas10"]["fraction"], ""),
        ("Type I effector", 100.0 * hq["TypeI"]["fraction"], 100.0 * ctrl["TypeI"]["fraction"], f"P = {fish['TypeI']['fisher_p']:.3f}"),
        ("Cas1 (adaptation)", 100.0 * hq["Cas1"]["fraction"], 100.0 * ctrl["Cas1"]["fraction"], f"P = {fish['Cas1']['fisher_p']:.3f}"),
        ("Verified RT (PF00078)", 100.0 * hq["RT_verified"]["fraction"], 100.0 * ctrl["RT_verified"]["fraction"], f"P = {fish['RT_verified']['fisher_p']:.3f}"),
        (
            "Same-contig RT+Cas1",
            100.0 * len(hq["verified_rt_same_contig_cas1_loci"]) / hq["n_genomes"],
            100.0 * len(ctrl["verified_rt_same_contig_cas1_loci"]) / ctrl["n_genomes"],
            "1/103",
        ),
        (
            "Fused RT-Cas1",
            100.0 * hq["fused_rt_cas1_orfs"] / hq["n_genomes"],
            100.0 * ctrl["fused_rt_cas1_orfs"] / ctrl["n_genomes"],
            "0/103",
        ),
    ]
    y_c = np.arange(len(feats_c))[::-1]
    h_c = 0.36
    ax.barh(
        y_c + h_c / 2, [f[1] for f in feats_c], height=h_c,
        color=PAL["vermilion"], edgecolor=INK_BLACK, linewidth=0.7,
        label=f"HQ SOKP01 (n = {hq['n_genomes']})",
    )
    ax.barh(
        y_c - h_c / 2, [f[2] for f in feats_c], height=h_c,
        color=PAL["teal"], edgecolor=INK_BLACK, linewidth=0.7,
        label=f"Other Loki (n = {ctrl['n_genomes']})",
    )
    for yi, (_, sv, cv, ptxt) in zip(y_c, feats_c):
        if ptxt:
            is_sig = ptxt.startswith("P = 0.01")
            ax.text(
                max(sv, cv) + 1.8, yi, ptxt,
                va="center", ha="left", fontsize=11.8,
                fontweight="bold" if is_sig else "normal",
                color=PAL["vermilion_dark"] if is_sig else INK,
            )
    ax.set_yticks(y_c)
    ax.set_yticklabels([f[0] for f in feats_c], fontsize=11.8)
    ax.set_xlim(0, 62)
    ax.set_xlabel("Genomes encoding locus (%)", fontsize=12.0, fontweight="bold")
    ax.legend(loc="lower right", frameon=False, fontsize=11.8)
    add_panel_label(ax, "C", x=-0.36, y=1.06, fontsize=18.0)
    set_panel_title(ax, "CRISPR-Cas and verified RT prevalence", pad=12.0, fontsize=13.5)

    # --- Panel D: Spacer-bearing donor contig validation ---
    ax = axes[1, 1]
    clean_ax(ax)
    flank = p1["flanking_taxonomy_key_contigs"]
    gca_hit = p1["crispr_discovery"]["gca_004196275_hit_detail"]

    ax.axhspan(-2.0, 2.0, color=PAL["gray_wash"], zorder=0)
    ax.axhline(0.0, color=REF_LINE, linestyle=":", linewidth=0.9, zorder=1)
    ax.axhline(-2.0, color=RULE_LINE, linestyle="--", linewidth=0.8, zorder=1)
    ax.axhline(2.0, color=RULE_LINE, linestyle="--", linewidth=0.8, zorder=1)

    pts = []
    for k, rec in flank.items():
        pts.append({
            "acc": k.split("_")[-1],
            "len_kb": rec["len_bp"] / 1000.0,
            "gc_z": rec["mag_gc_z"],
            "loki": rec["loki_orfs"],
            "arch": rec["arch_orfs"],
            "unbinned": False,
        })
    pts.append({
        "acc": gca_hit["contig"],
        "len_kb": gca_hit["contig_len"] / 1000.0,
        "gc_z": 0.0,
        "loki": 0,
        "arch": 0,
        "unbinned": True,
    })

    for pt in pts:
        if pt["unbinned"]:
            ax.scatter(pt["len_kb"], pt["gc_z"], s=92, marker="D", facecolor=BG_WHITE, edgecolor=INK_BLACK, linewidth=1.6, zorder=4)
        elif pt["loki"] >= 15:
            ax.scatter(pt["len_kb"], pt["gc_z"], s=105, marker="o", facecolor=PAL["vermilion"], edgecolor=INK_BLACK, linewidth=0.9, zorder=5)
        elif pt["arch"] >= 1:
            ax.scatter(pt["len_kb"], pt["gc_z"], s=74, marker="o", facecolor=PAL["indigo"], edgecolor=INK_BLACK, linewidth=0.8, zorder=4)
        else:
            ax.scatter(pt["len_kb"], pt["gc_z"], s=94, marker="X", facecolor=PAL["teal_dark"], edgecolor=INK_BLACK, linewidth=0.7, zorder=5)

    annots = {
        "JAHLWP010000014.1": ("JAHLWP...014.1\n87.5 kb (L1, 25 Loki)", (20.0, 2.35), "left"),
        "NJBI01000008.1": ("NJBI...008.1\n87.2 kb (33 Loki)", (22.0, -1.60), "left"),
        "DXJN01000023.1": ("DXJN...023.1\n61.3 kb", (13.0, 0.90), "right"),
        "JAHLWS010000003.1": ("JAHLWS...003.1\n7.1 kb (GC z=-3.35)", (13.5, -3.40), "left"),
        "SDBV01236724.1": ("GCA_004196275\n1.6 kb unbinned", (2.1, -1.85), "left"),
        "JAFGGO010000030.1": ("JAFGGO...030.1\n16.0 kb (RT-Cas)", (1.8, 2.65), "left"),
    }
    by_acc = {pt["acc"]: pt for pt in pts}
    for acc, (label, xy_text, ha) in annots.items():
        pt = by_acc[acc]
        ax.annotate(
            label,
            xy=(pt["len_kb"], pt["gc_z"]),
            xytext=xy_text,
            ha=ha, va="center", fontsize=11.8,
            color=PAL["vermilion_dark"] if acc == "JAHLWP010000014.1" else INK,
            fontweight="bold" if acc == "JAHLWP010000014.1" else "normal",
            arrowprops=dict(arrowstyle="-", color=INK_BLACK, lw=0.8, shrinkA=2, shrinkB=5),
        )

    ax.set_xscale("log")
    ax.set_xlim(1.1, 180)
    ax.set_ylim(-4.3, 3.55)
    ax.set_xticks([2, 5, 10, 20, 50, 100])
    ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax.set_xlabel("Donor contig length (kb, log)", fontsize=12.0, fontweight="bold")
    ax.set_ylabel("Contig GC z-score", fontsize=12.0, fontweight="bold")

    legend_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PAL["vermilion"], markeredgecolor=INK_BLACK, markersize=8, label=r"$\geq$15 Loki"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PAL["indigo"], markeredgecolor=INK_BLACK, markersize=7.5, label="1-5 arch."),
        Line2D([0], [0], marker="X", color="none", markerfacecolor=PAL["teal_dark"], markeredgecolor=INK_BLACK, markersize=8, label="0 arch."),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=BG_WHITE, markeredgecolor=INK_BLACK, markersize=7.5, markeredgewidth=1.4, label="Unbinned"),
    ]
    ax.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.48, -0.22), ncol=4, frameon=False, fontsize=11.8, columnspacing=0.8, handletextpad=0.2)
    add_panel_label(ax, "D", x=-0.16, y=1.06, fontsize=18.0)
    set_panel_title(ax, "Donor and RT-Cas contig validation", pad=12.0, fontsize=13.5)

    return save_pub_fig(fig, str(FIGURES_DIR / "fig1_crispr_spacers_and_rt"), dpi=300, min_pt=11.5)


# =============================================================================
# FIGURE 2: Genome architecture, RdRp phylogeny, dsRNA strandedness, DNA absence
# =============================================================================
def make_fig2(p1: dict, p2: dict) -> tuple[str, str]:
    fig, axes = plt.subplots(2, 2, figsize=(15.8, 11.2), facecolor=BG_WHITE)
    fig.subplots_adjust(left=0.20, right=0.985, top=0.935, bottom=0.075, hspace=0.42, wspace=0.56)

    # --- Panel A: Genome architecture ---
    ax = axes[0, 0]
    clean_ax(ax)
    ax.spines["left"].set_visible(False)
    rbs_rows = load_tsv("p3_viral_rbs_and_codons.tsv")

    def get_unique_orfs(contig_sub: str) -> tuple[int, list[dict]]:
        seen, out, clen = set(), [], 0
        for r in rbs_rows:
            if contig_sub in r["contig"]:
                clen = int(r["contig_len"])
                key = (r["strand"], int(r["start"]), int(r["end"]), int(r["aa_len"]))
                if key not in seen:
                    seen.add(key)
                    out.append({
                        "strand": r["strand"],
                        "start": int(r["start"]) / 1000.0,
                        "end": int(r["end"]) / 1000.0,
                        "aa": int(r["aa_len"]),
                    })
        out.sort(key=lambda d: d["start"])
        return clen, out

    tracks = [
        ("L1 complete 4-ORF\n57778 (4.16 kb)", "SRR26215706_57778", 2.65),
        ("L1 spacer seed\n17168 (3.04 kb)", "SRR31926116_17168", 1.30),
        ("Aarhus Durna.\n345397 (1.59 kb)", "SRR26215707_345397", 0.15),
    ]

    for label, cid, y0 in tracks:
        clen, orfs = get_unique_orfs(cid)
        ax.plot([0, clen / 1000.0], [y0, y0], color=INK_BLACK, linewidth=1.6, zorder=1)
        ax.text(-0.10, y0, label, ha="right", va="center", fontsize=11.8, fontweight="normal", color=INK)

        for orf in orfs:
            s_kb, e_kb, aa, strand = orf["start"], orf["end"], orf["aa"], orf["strand"]
            if cid == "SRR26215707_345397":
                col, role, yoff = PAL["indigo"], f"RdRp ({aa} aa)", 0.0
            elif aa >= 500 and s_kb > 1.0:
                col, role, yoff = PAL["vermilion"], f"RdRp ({aa} aa)", 0.0
            elif aa >= 250 and s_kb < 0.3:
                col, role, yoff = PAL["teal"], (f"ORF1 ({aa} aa)" if aa >= 400 else "ORF1"), 0.0
            else:
                col = PAL["vermilion_light"] if strand == "+" else PAL["gray_bar"]
                role = f"{aa} aa"
                yoff = 0.30 if strand == "+" else -0.30

            dx = e_kb - s_kb
            head_l = min(0.14, dx * 0.35)
            arr = FancyArrow(
                s_kb if strand == "+" else e_kb, y0 + yoff, dx if strand == "+" else -dx, 0,
                width=0.25, head_width=0.34, head_length=head_l,
                length_includes_head=True, facecolor=col, edgecolor=INK_BLACK, linewidth=0.85, zorder=3,
            )
            ax.add_patch(arr)
            if yoff == 0.0:
                ax.text((s_kb + e_kb) / 2.0, y0, role, ha="center", va="center",
                        fontsize=11.8, fontweight="bold", color=BG_WHITE, zorder=4)
            else:
                ax.text((s_kb + e_kb) / 2.0, y0 + yoff + (0.28 if yoff > 0 else -0.28),
                        role, ha="center", va="center", fontsize=11.8, fontweight="normal", color=INK)

    ax.scatter([2.928], [1.58], marker="v", s=72, color=PAL["vermilion_dark"], edgecolor=INK_BLACK, linewidth=0.7, zorder=6)
    ax.annotate(
        "SOKP01 sp33\n(0/0/3 syn.)",
        xy=(2.928, 1.62), xytext=(3.18, 1.72),
        ha="left", va="center", fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
        arrowprops=dict(arrowstyle="-", color=PAL["vermilion_dark"], lw=0.9, shrinkB=4),
    )
    ax.text(1.70, 0.15, r"Pfam RdRP_1 ($E=3\times10^{-29}$)", ha="left", va="center",
            fontsize=11.8, fontweight="normal", color=INK)

    ax.set_xlim(0, 4.45)
    ax.set_ylim(-0.42, 4.05)
    ax.set_yticks([])
    ax.set_xlabel("Genome coordinate (kb)", fontsize=12.0, fontweight="bold")
    leg_a = [
        Patch(facecolor=PAL["teal"], edgecolor=INK_BLACK, lw=0.7, label="ORF1"),
        Patch(facecolor=PAL["vermilion_light"], edgecolor=INK_BLACK, lw=0.7, label="Linker"),
        Patch(facecolor=PAL["vermilion"], edgecolor=INK_BLACK, lw=0.7, label="L1 RdRp"),
        Patch(facecolor=PAL["indigo"], edgecolor=INK_BLACK, lw=0.7, label="Durna. RdRp"),
    ]
    ax.legend(handles=leg_a, loc="upper right", ncol=2, frameon=False, fontsize=11.8, columnspacing=0.8, handlelength=1.1)
    add_panel_label(ax, "A", x=-0.42, y=1.06, fontsize=18.0)
    set_panel_title(ax, "Polycistronic Lineage 1 vs. Durnavirales", pad=12.0, fontsize=13.5)

    # --- Panel B: RdRp phylogenetic divergence (102-taxa IQ-TREE 3) ---
    ax = axes[0, 1]
    clean_ax(ax)
    tree_text = (DATA_DIR / "p2_rdrp_tree.treefile").read_text(encoding="utf-8")
    nodes, tips, adj = parse_newick_patristic(tree_text)
    seed_tip = [i for i in tips if "17168" in nodes[i]["name"]][0]
    d_seed = distances_from_node(seed_tip, adj)

    def classify_tip(name: str) -> str:
        if name.startswith("L1_"):
            return "Lineage 1a (12 vs seed)"
        if name.startswith("L2cand_AB_SRR2621570"):
            return "Aarhus Durna. (n=6)"
        if name.startswith(("Gammapartiti", "Alphapartiti", "Betapartiti", "Deltapartiti", "Partitiviridae", "Cryspovirus", "L2cand_AB_")):
            return "Partitiviridae (n=16)"
        if name.startswith(("Picobirnaviridae", "Durna_")):
            return "Picobirna./sed. D. (n=17)"
        if name.startswith(("Amalgaviridae", "Curvulaviridae")):
            return "Amalga/Curvula (n=8)"
        if name.startswith("Cystoviridae"):
            return "Cystoviridae (n=4)"
        if name.startswith(("Picornavirales", "Sobelivirales", "Potyviridae", "Hypoviridae")):
            return "Pisoniviricetes (n=9)"
        if name.startswith(("Mitoviridae", "Narnaviridae", "Botourmiaviridae")):
            return "Lenarviricota (n=8)"
        if name.startswith("Bolduc2012"):
            return "Bolduc 2012 (n=2)"
        if name.startswith(("Totiviridae", "Chrysoviridae", "Quadriviridae", "Megabirnaviridae")):
            return "Ghabrivirales (n=9)"
        if name.startswith("Leviviricetes"):
            return "Leviviricetes (n=5)"
        return "Reo / Birnaviridae (n=5)"

    grouped: dict[str, list[float]] = {}
    for t in tips:
        if t == seed_tip:
            continue
        grouped.setdefault(classify_tip(nodes[t]["name"]), []).append(d_seed[t])

    ordered_groups = sorted(grouped.items(), key=lambda kv: min(kv[1]))
    y_b = np.arange(len(ordered_groups))[::-1]

    for yi, (grp, vals) in zip(y_b, ordered_groups):
        vals_arr = np.array(vals)
        if grp.startswith("Lineage 1"):
            col = PAL["vermilion"]
        elif grp.startswith("Aarhus Durna"):
            col = PAL["indigo"]
        elif grp.startswith("Bolduc 2012"):
            col = PAL["teal_dark"]
        else:
            col = PAL["slate_mid"]

        ax.plot([vals_arr.min(), vals_arr.max()], [yi, yi], color=col, linewidth=1.8, alpha=0.65, zorder=2)
        offs = deterministic_strip_offsets(vals_arr, half_width=0.14, n_lanes=5)
        ax.scatter(vals_arr, yi + offs, s=26, facecolor=col, edgecolor=BG_WHITE, linewidth=0.35, alpha=0.88, zorder=3)
        ax.scatter([np.median(vals_arr)], [yi], s=66, marker="D", facecolor=col, edgecolor=INK_BLACK, linewidth=0.8, zorder=4)

    nearest_d = p2["phylogeny"]["global_tree"]["nearest_non_l1_patristic_neighbors"][0]["distance"]
    ax.axvline(nearest_d, color=PAL["indigo"], linestyle="--", linewidth=1.05, zorder=1)
    ax.text(nearest_d - 0.14, 1.5, f"Nearest non-L1:\n{nearest_d:.2f} subs/site",
            ha="right", va="center", fontsize=11.8, fontweight="bold", color=PAL["indigo_dark"], path_effects=HALO)
    ax.set_yticks(y_b)
    ax.set_yticklabels([g for g, _ in ordered_groups], fontsize=11.8)
    ax.set_xlim(-0.15, 6.7)
    ax.set_xlabel("Patristic distance from L1 (subs/site)", fontsize=12.0, fontweight="bold")
    add_panel_label(ax, "B", x=-0.42, y=1.06, fontsize=18.0)
    set_panel_title(ax, "RdRp phylogenetic divergence (102 taxa)", pad=12.0, fontsize=13.5)

    # --- Panel C: Raw-read dsRNA minus-strand fraction across 4 studies ---
    ax = axes[1, 0]
    clean_ax(ax)
    runs_by_id = {r["run"]: r for r in p2["dsrna_strandedness"]["runs"]}
    rows_c = [
        ("SRR11829260", "HK mRNA", runs_by_id["SRR11829260"]["classes"]["CTRL_mRNA_POOLED"], PAL["teal"], "o"),
        ("SRR11829260", "Lineage 1", runs_by_id["SRR11829260"]["classes"]["L1"], PAL["vermilion"], "s"),
        ("SRR11829260", "Durna.", runs_by_id["SRR11829260"]["classes"]["Durnavirales_curated"], PAL["indigo"], "^"),
        ("SRR7286715", "HK mRNA", runs_by_id["SRR7286715"]["classes"]["CTRL_mRNA_POOLED"], PAL["teal"], "o"),
        ("SRR7286715", "Lineage 1", runs_by_id["SRR7286715"]["classes"]["L1"], PAL["vermilion"], "s"),
        ("SRR7286715", "Durna.", runs_by_id["SRR7286715"]["classes"]["Durnavirales_curated"], PAL["indigo"], "^"),
        ("SRR11829101", "HK mRNA", runs_by_id["SRR11829101"]["classes"]["CTRL_mRNA_POOLED"], PAL["teal"], "o"),
        ("SRR11829101", "Durna.", runs_by_id["SRR11829101"]["classes"]["Durnavirales_curated"], PAL["indigo"], "^"),
        ("SRR26215707*", "HK mRNA", runs_by_id["SRR26215707"]["classes"]["CTRL_mRNA_POOLED"], PAL["teal"], "o"),
        ("SRR26215707*", "Lineage 1", runs_by_id["SRR26215707"]["classes"]["L1"], PAL["vermilion"], "s"),
        ("SRR26215707*", "Aarhus D.", runs_by_id["SRR26215707"]["classes"]["L2_cand_Aarhus_Gammapartiti"], PAL["indigo"], "^"),
    ]

    y_pos, cur, prev_study = [], 0.0, None
    for study, _, _, _, _ in reversed(rows_c):
        if prev_study is not None and study != prev_study:
            cur += 0.65
        y_pos.append(cur)
        cur += 1.0
        prev_study = study
    y_pos = list(reversed(y_pos))

    ax.axvline(0.0, color=PAL["teal"], linestyle=":", linewidth=1.0, zorder=1)
    ax.axvline(50.0, color=REF_LINE, linestyle="--", linewidth=1.1, zorder=1)
    ax.text(52.0, y_pos[0] + 0.40, "50% dsRNA", fontsize=11.8, fontweight="normal", color=INK, va="bottom", ha="left")

    for i in range(len(rows_c) - 1):
        if rows_c[i][0] != rows_c[i + 1][0]:
            ax.axhline(0.5 * (y_pos[i] + y_pos[i + 1]), color=RULE_LINE, linewidth=0.85, zorder=0)

    ylabels_c = []
    for yi, (study, cls_lbl, rec, col, mk) in zip(y_pos, rows_c):
        pct = rec["minus_pct"]
        lo, hi = rec["wilson_ci95_pct"]
        n_tot = rec["total_mq20"]
        ax.errorbar(
            pct, yi, xerr=[[pct - lo], [hi - pct]], fmt=mk,
            color=col, ecolor=col, elinewidth=1.6, capsize=3.2,
            markersize=7.2, markeredgecolor=INK_BLACK, markeredgewidth=0.65, zorder=4,
        )
        ax.text(hi + 2.0, yi, f"{pct:.1f}% (n={n_tot})", va="center", ha="left",
                fontsize=11.8, fontweight="normal", color=INK)
        ylabels_c.append(f"{study} | {cls_lbl}")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(ylabels_c, fontsize=11.8)
    ax.set_xlim(-4, 102)
    ax.set_ylim(min(y_pos) - 0.7, max(y_pos) + 1.15)
    ax.set_xlabel("Minus-strand R2 reads (%, 95% CI)", fontsize=12.0, fontweight="bold")
    add_panel_label(ax, "C", x=-0.42, y=1.06, fontsize=18.0)
    set_panel_title(ax, "Raw-read dsRNA strandedness (4 runs)", pad=12.0, fontsize=13.5)

    # --- Panel D: Aarhus Bay DNA-absence verification ---
    ax = axes[1, 1]
    clean_ax(ax)
    dna_runs = p2["aarhus_bay_dna_absence"]["logan_dna_runs"]
    run_labels = ["Core 1 30 cm", "Core 3 30 cm", "Core 3 5 cm"]
    run_colors = [PAL["teal_dark"], PAL["teal"], PAL["teal_light"]]

    cats_d = [
        ("SOKP01 chr.\n(tblastn)", [r["tblastn_ctrl_sokp01_hits"] for r in dna_runs]),
        ("E. coli HK\n(tblastn)", [r["tblastn_ctrl_ecoli_hk_hits"] for r in dna_runs]),
        ("SOKP01 chr.\n(nucleotide)", [r["nt_ctrl_sokp01_hits"] for r in dna_runs]),
        ("Non-RdRp P1\n(nucleotide)", [r["nt_p1_excluded_target_hits"] for r in dna_runs]),
        ("Lineage 1\n(56 contigs)", [r["nt_vir_l1_durna_hits"] + r["tblastn_vir_l1_durna_hits"] for r in dna_runs]),
        ("Durnavirales\n(35 contigs)", [r["nt_vir_l1_durna_hits"] + r["tblastn_vir_l1_durna_hits"] for r in dna_runs]),
    ]
    y_d = np.arange(len(cats_d))[::-1]
    lefts = np.zeros(len(cats_d))
    for r_idx in range(len(dna_runs)):
        vals = np.array([c[1][r_idx] for c in cats_d], dtype=float)
        ax.barh(y_d, vals, left=lefts, height=0.58, color=run_colors[r_idx], edgecolor=INK_BLACK, linewidth=0.65, label=run_labels[r_idx])
        lefts += vals

    for yi, (lbl, vals) in zip(y_d, cats_d):
        tot = sum(vals)
        is_zero = tot == 0
        txt = "0 across 3 runs" if is_zero else f"{tot} ({vals[0]}/{vals[1]}/{vals[2]})"
        ax.text(
            tot + 3.0, yi, txt, va="center", ha="left", fontsize=11.8,
            fontweight="bold" if is_zero or tot == 4 else "normal",
            color=PAL["vermilion_dark"] if is_zero else INK,
        )

    ax.set_yticks(y_d)
    ax.set_yticklabels([c[0] for c in cats_d], fontsize=11.8)
    ax.set_xlim(0, 210)
    ax.set_xlabel("Matching DNA alignments (3 runs)", fontsize=12.0, fontweight="bold")
    ax.legend(loc="lower right", frameon=False, fontsize=11.8)
    add_panel_label(ax, "D", x=-0.42, y=1.06, fontsize=18.0)
    set_panel_title(ax, "Aarhus Bay DNA-absence verification", pad=12.0, fontsize=13.5)

    return save_pub_fig(fig, str(FIGURES_DIR / "fig2_virome_phylogeny_and_dsrna"), dpi=300, min_pt=11.5)


# =============================================================================
# FIGURE 3: 16S anti-SD split, GGTGA benchmark, mirrored artifact, RSCU + clade split
# =============================================================================
def make_fig3(p3: dict) -> tuple[str, str]:
    fig = plt.figure(figsize=(15.8, 11.4), facecolor=BG_WHITE)
    gs = fig.add_gridspec(2, 2, left=0.18, right=0.98, top=0.935, bottom=0.072, hspace=0.44, wspace=0.48)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    gs_c = gs[1, 0].subgridspec(2, 1, height_ratios=[2.05, 1.05], hspace=0.72)
    ax_c_top = fig.add_subplot(gs_c[0])
    ax_c_bot = fig.add_subplot(gs_c[1])
    gs_d = gs[1, 1].subgridspec(2, 1, height_ratios=[1.35, 1.05], hspace=0.58)
    ax_d_top = fig.add_subplot(gs_d[0])
    ax_d_bot = fig.add_subplot(gs_d[1])

    # --- Panel A: 16S rRNA 3'-end anti-SD position-11 nucleotide split ---
    ax = ax_a
    clean_ax(ax)
    t1 = p3["task1_16s_asd_survey"]
    sok_p11 = t1["by_family"]["f__SOKP01"]["pos11_base_after_CCUCCU"]
    arch_p11 = t1["archaea_pos11_after_GAUCACCUCCU"]
    bact_p11 = t1["bacteria_pos11_after_GAUCACCUCCU"]

    sok_a, sok_u, sok_c = sok_p11.get("A", 0), sok_p11.get("U", 0), sok_p11.get("C", 0)
    sok_n = sok_a + sok_u + sok_c
    arch_a, arch_u, arch_c = arch_p11.get("A", 0), arch_p11.get("U", 0), arch_p11.get("C", 0)
    arch_n = arch_a + arch_u + arch_c
    oth_a, oth_u, oth_c = arch_a - sok_a, arch_u - sok_u, arch_c - sok_c
    oth_n = oth_a + oth_u + oth_c
    bac_a, bac_u, bac_c = bact_p11.get("A", 0), bact_p11.get("U", 0), bact_p11.get("C", 0)
    bac_n = bac_a + bac_u + bac_c

    groups_a = [
        (f"SOKP01 (n={sok_n})", 100.0 * sok_a / sok_n, 100.0 * sok_u / sok_n, 100.0 * sok_c / sok_n),
        (f"All Archaea (n={arch_n})", 100.0 * arch_a / arch_n, 100.0 * arch_u / arch_n, 100.0 * arch_c / arch_n),
        (f"Other Arch. (n={oth_n})", 100.0 * oth_a / oth_n, 100.0 * oth_u / oth_n, 100.0 * oth_c / oth_n),
        (f"All Bacteria (n={bac_n})", 100.0 * bac_a / bac_n, 100.0 * bac_u / bac_n, 100.0 * bac_c / bac_n),
    ]
    y_a = np.arange(len(groups_a))[::-1]
    pct_A = np.array([g[1] for g in groups_a])
    pct_U = np.array([g[2] for g in groups_a])
    pct_C = np.array([g[3] for g in groups_a])

    ax.barh(y_a, pct_A, height=0.58, color=PAL["vermilion"], edgecolor=INK_BLACK, linewidth=0.7, label="Pos-11 A")
    ax.barh(y_a, pct_U, left=pct_A, height=0.58, color=PAL["teal"], edgecolor=INK_BLACK, linewidth=0.7, label="Pos-11 U")
    ax.barh(y_a, pct_C, left=pct_A + pct_U, height=0.58, color=PAL["gray_bar"], edgecolor=INK_BLACK, linewidth=0.7, label="Pos-11 C")

    for yi, pA, pU in zip(y_a, pct_A, pct_U):
        if pA >= 20:
            ax.text(pA / 2.0, yi, f"{pA:.1f}% A", ha="center", va="center", fontsize=11.8, fontweight="bold", color=BG_WHITE)
        if pU >= 16:
            ax.text(pA + pU / 2.0, yi, f"{pU:.1f}% U", ha="center", va="center", fontsize=11.8, fontweight="bold", color=BG_WHITE)

    ax.text(50.0, -1.05, "16S 3'-tail: 5'-GAUCACCUCCU-[A/U]", fontsize=11.8, fontweight="normal", color=INK, ha="center", va="center")
    ax.set_yticks(y_a)
    ax.set_yticklabels([g[0] for g in groups_a], fontsize=11.8)
    ax.set_xlim(0, 100)
    ax.set_ylim(-1.60, 3.85)
    ax.set_xlabel("Anchored 16S 3'-tail sequences (%)", fontsize=12.0, fontweight="bold")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=3, frameon=False, fontsize=11.8, handlelength=1.0, columnspacing=0.9)
    add_panel_label(ax, "A", x=-0.36, y=1.06, fontsize=18.0)
    set_panel_title(ax, "16S rRNA anti-SD position-11 split", pad=12.0, fontsize=13.5)

    # --- Panel B: Dinucleotide-shuffle GGTGA share across 67 families & RNA viruses ---
    ax = ax_b
    clean_ax(ax)
    fam_rows = load_tsv("p3_rbs_family_benchmark.tsv")
    arch_vals, bact_vals, prok_vir_vals, euk_vir_vals = [], [], [], []
    named_pts: dict[str, float] = {}
    for r in fam_rows:
        s = r["median_share_dinuc_2mot"]
        if not s:
            continue
        val, fam, dom = float(s), r["family"], r["domain"]
        if dom == "Archaea":
            arch_vals.append(val)
            if fam == "f__SOKP01":
                named_pts["SOKP01"] = val
        elif dom == "Bacteria":
            bact_vals.append(val)
            if fam in ("f__Petrotogaceae", "f__Kosmotogaceae", "f__Mesoaciditogaceae", "f__Thermotogaceae"):
                named_pts[fam.replace("f__", "")] = val
        elif dom == "Virus_Prok":
            prok_vir_vals.append(val)
        elif dom == "Virus_Euk":
            euk_vir_vals.append(val)

    v_l1 = p3["tasks3_4_viral_rbs_and_codons"]["Lineage1"]
    v_l1c = p3["tasks3_4_viral_rbs_and_codons"]["Lineage1_complete4ORF"]
    l1_all = v_l1["rbs_ge60aa_ATG_GTG_TTG"]["ggtga_share_dinuc_2mot"]
    l1_plus = v_l1["rbs_ge60aa_plus_strand_only"]["ggtga_share_dinuc_2mot"]
    l1_5p = v_l1["rbs_ge60aa_5p_complete_plus_incl_3partial"]["ggtga_share_dinuc_2mot"]
    l1_comp_all = v_l1c["rbs_ge60aa_ATG_GTG_TTG"]["ggtga_share_dinuc_2mot"]
    l1_ci_lo, l1_ci_hi = v_l1["rbs_bootstrap_95ci"]["share_dinuc_2mot_ci95"]

    ex_durna = p3["exhaustive_durnavirales_rbs_19runs"]["by_mode"]
    m_5c_pool = {r["label"]: r for r in ex_durna["5c_plus_prok"]["pooled"]}
    m_5c_clade = {r["label"]: r for r in ex_durna["5c_plus_prok"]["by_clade"]}
    m_atg_pool = {r["label"]: r for r in ex_durna["rdrp_firstATG"]["pooled"]}
    m_atg_clade = {r["label"]: r for r in ex_durna["rdrp_firstATG"]["by_clade"]}

    durna_all_5c = m_5c_pool["ALL_Durnavirales_391"]["share_dinuc_2mot"]
    durna_all_atg = m_atg_pool["ALL_Durnavirales_391"]["share_dinuc_2mot"]
    durna_all_rev = m_5c_pool["ALL_Durnavirales_391"]["share_rev_2mot"]
    durna_nonpico_5c = m_5c_pool["Durna_nonPicobirna_203"]["share_dinuc_2mot"]
    durna_pico_5c = m_5c_clade["Picobirnaviridae"]["share_dinuc_2mot"]
    durna_pico_atg = m_atg_clade["Picobirnaviridae"]["share_dinuc_2mot"]
    durna_pico_rev = m_5c_clade["Picobirnaviridae"]["share_rev_2mot"]
    durna_aarhus6_5c = m_5c_clade["L2_cand_Aarhus6"]["share_dinuc_2mot"]

    y_rows = [
        ("Archaea (27)", 6.4),
        ("Bacteria (40)", 5.4),
        ("Lineage 1", 4.1),
        ("All Durna. (391)", 3.05),
        ("Picobirna. (188)", 2.2),
        ("Non-pico / L2", 1.35),
        ("Prok. RNA vir.", 0.55),
        ("Euk. RNA vir.", -0.2),
    ]

    for vals, y0, col in [(arch_vals, 6.4, PAL["vermilion"]), (bact_vals, 5.4, PAL["teal"])]:
        arr = np.array(vals)
        q25, med, q75 = np.percentile(arr, [25, 50, 75])
        ax.plot([q25, q75], [y0, y0], color=col, linewidth=2.2, alpha=0.45, zorder=2)
        ax.plot([med, med], [y0 - 0.28, y0 + 0.28], color=INK_BLACK, linewidth=2.0, zorder=5)
        offs = deterministic_strip_offsets(arr, half_width=0.17, n_lanes=7)
        ax.scatter(arr, y0 + offs, s=30, facecolor=col, edgecolor=BG_WHITE, linewidth=0.35, alpha=0.82, zorder=3)

    ax.scatter([named_pts["SOKP01"]], [6.4], s=92, marker="D", facecolor=PAL["vermilion_dark"], edgecolor=INK_BLACK, linewidth=0.9, zorder=6)
    ax.annotate(
        f"SOKP01 ({named_pts['SOKP01']:.3f})",
        xy=(named_pts["SOKP01"], 6.4), xytext=(0.56, 6.90),
        fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"], va="center", ha="left",
        arrowprops=dict(arrowstyle="-", color=PAL["vermilion_dark"], lw=0.9, shrinkB=5),
    )

    thermo_vals = [named_pts["Petrotogaceae"], named_pts["Kosmotogaceae"], named_pts["Mesoaciditogaceae"], named_pts["Thermotogaceae"]]
    ax.scatter(thermo_vals, [5.4] * len(thermo_vals), s=74, marker="s", facecolor=PAL["indigo"], edgecolor=INK_BLACK, linewidth=0.8, zorder=6)
    ax.annotate(
        f"Thermotogota\n({min(thermo_vals):.2f}-{max(thermo_vals):.2f})",
        xy=(named_pts["Thermotogaceae"], 5.4), xytext=(0.58, 5.65),
        fontsize=11.8, fontweight="normal", color=PAL["indigo_dark"], va="center", ha="left",
        arrowprops=dict(arrowstyle="-", color=PAL["indigo_dark"], lw=0.9, shrinkB=5),
    )

    ax.axhline(4.78, color=RULE_LINE, linestyle="--", linewidth=0.9, zorder=1)
    ax.plot([l1_ci_lo, l1_ci_hi], [4.1, 4.1], color=PAL["vermilion_light"], linewidth=2.2, solid_capstyle="round", zorder=2)
    ax.plot([l1_5p, l1_all], [4.1, 4.1], color=PAL["vermilion"], linewidth=2.2, zorder=3)
    ax.scatter([l1_5p, l1_comp_all, l1_plus, l1_all], [4.1] * 4, s=66, facecolor=PAL["vermilion"], edgecolor=INK_BLACK, linewidth=0.8, zorder=5)
    ax.text(0.58, 3.74, f"{l1_5p:.2f}-{l1_all:.2f} (CI 0.04-1.00)", fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"], ha="center", va="top")

    ax.plot([durna_all_atg, durna_all_5c], [3.05, 3.05], color=PAL["indigo"], linewidth=2.0, zorder=3)
    ax.scatter([durna_all_atg], [3.05], s=58, marker="o", facecolor=BG_WHITE, edgecolor=PAL["indigo_dark"], linewidth=1.4, zorder=4)
    ax.scatter([durna_all_5c], [3.05], s=72, marker="D", facecolor=PAL["indigo"], edgecolor=INK_BLACK, linewidth=0.8, zorder=5)
    ax.text(durna_all_5c + 0.05, 3.05, f"{durna_all_5c:.3f} (ATG {durna_all_atg:.3f})", fontsize=11.8, fontweight="normal", color=PAL["indigo_dark"], va="center", ha="left")

    ax.scatter([durna_pico_5c], [2.2], s=70, marker="s", facecolor=PAL["indigo"], edgecolor=INK_BLACK, linewidth=0.8, zorder=5)
    ax.text(durna_pico_5c + 0.05, 2.2, f"{durna_pico_5c:.3f} (bact. SD)", fontsize=11.8, fontweight="normal", color=PAL["indigo_dark"], va="center", ha="left")

    ax.scatter([durna_nonpico_5c, durna_aarhus6_5c], [1.35, 1.35], s=72, marker="D", facecolor=PAL["indigo_light"], edgecolor=INK_BLACK, linewidth=0.8, zorder=5)
    ax.text(0.06, 1.35, "0.000 (both)", fontsize=11.8, fontweight="normal", color=PAL["indigo_dark"], va="center", ha="left")

    offs_p = deterministic_strip_offsets(prok_vir_vals, half_width=0.09, n_lanes=3)
    ax.scatter(prok_vir_vals, 0.55 + offs_p, s=46, facecolor=PAL["teal"], edgecolor=INK_BLACK, linewidth=0.6, zorder=4)
    ax.text(0.12, 0.55, "0.00-0.07", fontsize=11.8, fontweight="normal", color=INK, va="center", ha="left")
    offs_e = deterministic_strip_offsets(euk_vir_vals, half_width=0.07, n_lanes=2)
    ax.scatter(euk_vir_vals, -0.2 + offs_e, s=46, facecolor=PAL["slate"], edgecolor=INK_BLACK, linewidth=0.6, zorder=4)
    ax.text(0.06, -0.2, "0.000", fontsize=11.8, fontweight="normal", color=INK, va="center", ha="left")

    ax.set_yticks([y for _, y in y_rows])
    ax.set_yticklabels([lbl for lbl, _ in y_rows], fontsize=11.8)
    ax.set_xlim(-0.04, 1.05)
    ax.set_ylim(-0.68, 7.35)
    ax.set_xlabel("GGTGA excess share (dinuc. null)", fontsize=12.0, fontweight="bold")
    add_panel_label(ax, "B", x=-0.34, y=1.06, fontsize=18.0)
    set_panel_title(ax, "GGTGA share across 67 families & virome", pad=12.0, fontsize=13.5)

    # --- Panel C: Null-control benchmark & string-reversal trap ---
    ax = ax_c_top
    clean_ax(ax)
    ds = p3["task2_rbs_family_benchmark"]["domain_separation"]
    null_specs = [
        ("Internal (2-mot)", ds["median_share_internal_2mot"]["roc_auc_arch_vs_bact"], PAL["teal"], ""),
        ("Raw share (2-mot)", ds["median_share_raw_2mot"]["roc_auc_arch_vs_bact"], PAL["teal"], ""),
        ("Dinuc. (2-mot)", ds["median_share_dinuc_2mot"]["roc_auc_arch_vs_bact"], PAL["indigo"], ""),
        ("Rev. comp. (2-mot)", ds["median_share_rc_2mot"]["roc_auc_arch_vs_bact"], PAL["teal"], ""),
        ("Dinuc. (4-mot)", ds["median_share_dinuc_4motA"]["roc_auc_arch_vs_bact"], PAL["indigo"], ""),
        ("Str.-rev. (2-mot)", ds["median_share_rev_2mot"]["roc_auc_arch_vs_bact"], PAL["vermilion"], "13 bact=1"),
        ("Str.-rev. (4-mot)", ds["median_share_rev_4motA"]["roc_auc_arch_vs_bact"], PAL["vermilion_dark"], "collapse"),
    ]
    y_c = np.arange(len(null_specs))[::-1]
    ax.axvline(0.5, color=REF_LINE, linestyle="--", linewidth=1.0, zorder=1)
    ax.barh(y_c, [x[1] for x in null_specs], height=0.62, color=[x[2] for x in null_specs], edgecolor=INK_BLACK, linewidth=0.6, zorder=3)
    for yi, (_, auc, _, note) in zip(y_c, null_specs):
        lbl_txt = f"{auc:.3f}" if not note else f"{auc:.3f} ({note})"
        ax.text(
            auc + 0.018, yi, lbl_txt, va="center", ha="left", fontsize=11.8,
            fontweight="bold" if note else "normal",
            color=PAL["vermilion_dark"] if note else INK,
        )
    ax.set_yticks(y_c)
    ax.set_yticklabels([x[0] for x in null_specs], fontsize=11.8)
    ax.set_xlim(0.35, 1.32)
    ax.set_xticks([0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Archaea vs. Bacteria AUC", fontsize=12.0, fontweight="bold")
    add_panel_label(ax, "C", x=-0.36, y=1.12, fontsize=18.0)
    set_panel_title(ax, "Null-control benchmark (string-rev. trap)", pad=12.0, fontsize=13.5)

    ax = ax_c_bot
    clean_ax(ax)
    flip_rows = [
        ("All Durna. 391", durna_all_5c, durna_all_atg, durna_all_rev),
        ("Picobirna. 188", durna_pico_5c, durna_pico_atg, durna_pico_rev),
    ]
    y_f = np.array([1.0, 0.0])
    for yi, (_, sh_5c, sh_atg, sh_rev) in zip(y_f, flip_rows):
        ax.annotate(
            "", xy=(sh_rev - 0.03, yi), xytext=(sh_5c + 0.025, yi),
            arrowprops=dict(arrowstyle="-|>", color=PAL["vermilion"], lw=1.8, mutation_scale=12), zorder=2,
        )
        ax.scatter([sh_atg], [yi], s=54, marker="o", facecolor=BG_WHITE, edgecolor=PAL["indigo_dark"], linewidth=1.4, zorder=4)
        ax.scatter([sh_5c], [yi], s=68, marker="o", facecolor=PAL["indigo"], edgecolor=INK_BLACK, linewidth=0.8, zorder=5)
        ax.scatter([sh_rev], [yi], s=74, marker="D", facecolor=PAL["vermilion_dark"], edgecolor=INK_BLACK, linewidth=0.8, zorder=5)
        ax.text(0.56, yi + 0.25, f"{sh_5c:.2f} -> {sh_rev:.2f}", ha="center", va="bottom",
                fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"])
    ax.set_yticks(y_f)
    ax.set_yticklabels([r[0] for r in flip_rows], fontsize=11.8)
    ax.set_xlim(-0.04, 1.08)
    ax.set_ylim(-0.45, 1.75)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("GGTGA share: dinuc. vs. string-rev.", fontsize=12.0, fontweight="bold")

    # --- Panel D: Codon-usage host fit (Top: Pooled L1 top 7; Bottom: L1a/L1b/C-A-B/L2 split) ---
    ax = ax_d_top
    clean_ax(ax)
    top7 = p3["tasks3_4_viral_rbs_and_codons"]["Lineage1"]["host_fit_rankings"]["top12_rscu_gc3_controlled"][:7]

    def clean_taxon(t: str) -> str:
        if t.startswith("f__"):
            return t[3:]
        if t.startswith("euk__"):
            return t[5:].replace("Saccharomyces_", "S. ")
        return t

    y_dt = np.arange(len(top7))[::-1]
    for yi, row in zip(y_dt, top7):
        dom, r_val = row["domain"], row["partial_r_gc3"]
        is_sok = row["taxon"] == "f__SOKP01"
        col = PAL["vermilion_dark"] if is_sok else (PAL["vermilion"] if dom == "Archaea" else PAL["teal"])
        ax.plot([0.74, r_val], [yi, yi], color=col, linewidth=2.1 if is_sok else 1.6, zorder=2)
        ax.scatter([r_val], [yi], s=84 if is_sok else 56, marker="D" if is_sok else "o",
                   facecolor=col, edgecolor=INK_BLACK, linewidth=0.8, zorder=4)
        ax.text(r_val + 0.005, yi, f"{r_val:.3f}", va="center", ha="left", fontsize=11.8,
                fontweight="bold" if is_sok else "normal", color=col if is_sok else INK)

    ax.set_yticks(y_dt)
    ax.set_yticklabels([f"#{row['rank']} {clean_taxon(row['taxon'])}" for row in top7], fontsize=11.8)
    ax.set_xlim(0.74, 0.895)
    ax.set_xlabel("Pooled L1 partial r (RSCU, 82 taxa)", fontsize=12.0, fontweight="bold")
    add_panel_label(ax, "D", x=-0.38, y=1.12, fontsize=18.0)
    set_panel_title(ax, "Codon-usage host fit & L1a/L1b/L2 split", pad=12.0, fontsize=13.5)

    # Bottom sub-panel D: Clade-split SOKP01 partial r from clean plus-strand ORFs in data/p3_l1a_l1b_l2_codon_split.tsv
    ax = ax_d_bot
    clean_ax(ax)
    split_rows = {r["group"]: r for r in load_tsv("p3_l1a_l1b_l2_codon_split.tsv")}
    clade_bars = [
        ("L1a (37)", float(split_rows["L1a_Clstr451_plus_orfs"]["sokp01_gc3_partial_r"]), PAL["vermilion"], "#1/72"),
        ("L1 pooled", float(split_rows["L1_pooled_plus_orfs"]["sokp01_gc3_partial_r"]), PAL["vermilion_light"], "#1/72"),
        ("L1b (19)", float(split_rows["L1b_Clstr099_plus_orfs"]["sokp01_gc3_partial_r"]), PAL["amber_fill"], "#18 (arch.)"),
        ("Aarhus L2 (6)", float(split_rows["L2_cand_Aarhus6"]["sokp01_gc3_partial_r"]), PAL["indigo_light"], "#3 (Heim. #1)"),
        ("Aarhus L2 (8)", float(split_rows["L2_8_Aarhus_clean_8RdRps"]["sokp01_gc3_partial_r"]), PAL["indigo"], "#3 (yeast #1)"),
        ("Pelagic C-A-B", float(split_rows["Pelagic_CAB_tara_4kb_plus"]["sokp01_gc3_partial_r"]), PAL["teal"], "#60/72"),
    ]
    y_db = np.arange(len(clade_bars))[::-1]
    ax.axvline(0.0, color=INK_BLACK, linewidth=0.95, zorder=1)
    for yi, (lbl, rv, col, note) in zip(y_db, clade_bars):
        ax.barh(yi, rv, height=0.60, color=col, edgecolor=INK_BLACK, linewidth=0.65, zorder=2)
        if rv >= 0:
            ax.text(rv + 0.03, yi, f"{rv:.3f} ({note})", va="center", ha="left",
                    fontsize=11.8, fontweight="bold" if lbl == "L1a (37)" else "normal",
                    color=PAL["vermilion_dark"] if lbl == "L1a (37)" else INK)
        else:
            ax.text(0.03, yi, f"{rv:.3f} ({note})", va="center", ha="left",
                    fontsize=11.8, fontweight="normal", color=INK)
    ax.set_yticks(y_db)
    ax.set_yticklabels([c[0] for c in clade_bars], fontsize=11.8)
    ax.set_xlim(-0.28, 1.56)
    ax.set_xticks([-0.2, 0.0, 0.4, 0.8])
    ax.set_xlabel("SOKP01 partial r (+-strand, 72 taxa)", fontsize=12.0, fontweight="bold")

    return save_pub_fig(fig, str(FIGURES_DIR / "fig3_translation_rbs_and_codons"), dpi=300, min_pt=11.5)


# =============================================================================
# FIGURE 4: Depth confounding, 19-run abundance, spacer controls, Follow-ups #1/#2
# =============================================================================
def make_fig4(p4: dict) -> tuple[str, str]:
    fig, axes = plt.subplots(2, 2, figsize=(15.4, 11.0), facecolor=BG_WHITE)
    fig.subplots_adjust(left=0.19, right=0.98, top=0.935, bottom=0.075, hspace=0.42, wspace=0.40)

    # --- Panel A: Aarhus Bay depth-core profile ---
    ax = axes[0, 0]
    clean_ax(ax)
    depth_rows = load_tsv("p4_aarhus_depth_profile.tsv")
    c2 = sorted([r for r in depth_rows if r["core"] == "Core2"], key=lambda r: float(r["depth_cmbs"]))
    c3 = sorted([r for r in depth_rows if r["core"] == "Core3"], key=lambda r: float(r["depth_cmbs"]))

    d2 = [float(r["depth_cmbs"]) for r in c2]
    d3 = [float(r["depth_cmbs"]) for r in c3]
    l1_c2 = [float(r["L1_u25_d3"]) / 1000.0 for r in c2]
    l1_c3 = [float(r["L1_u25_d3"]) / 1000.0 for r in c3]
    l2_c2 = [float(r["L2a8_u25_d3"]) / 1000.0 for r in c2]
    l2_c3 = [float(r["L2a8_u25_d3"]) / 1000.0 for r in c3]

    ax.plot(d2, l1_c2, color=PAL["vermilion"], linestyle="-", marker="o", markersize=7, linewidth=2.0, markeredgecolor=INK_BLACK, markeredgewidth=0.6, label="L1 (Core 2)")
    ax.plot(d3, l1_c3, color=PAL["vermilion_dark"], linestyle="--", marker="s", markersize=7, linewidth=2.0, markeredgecolor=INK_BLACK, markeredgewidth=0.6, label="L1 (Core 3)")
    ax.plot(d2, l2_c2, color=PAL["indigo"], linestyle="-", marker="o", markersize=6.5, linewidth=1.8, markeredgecolor=INK_BLACK, markeredgewidth=0.6, label="Aarhus L2 (Core 2)")
    ax.plot(d3, l2_c3, color=PAL["indigo_light"], linestyle="--", marker="s", markersize=6.5, linewidth=1.8, markeredgecolor=INK_BLACK, markeredgewidth=0.6, label="Aarhus L2 (Core 3)")

    r_25 = [r for r in c3 if float(r["depth_cmbs"]) == 25.0][0]
    y_25 = float(r_25["L1_u25_d3"]) / 1000.0
    ax.scatter([25.0], [y_25], s=180, facecolor="none", edgecolor=INK_BLACK, linewidth=1.7, zorder=6)
    ax.annotate(
        "Core 3 25 cm\n(0% SOKP01)",
        xy=(25.0, y_25), xytext=(8.0, 11.4),
        fontsize=11.8, fontweight="bold", color=INK_BLACK, va="center", ha="left",
        arrowprops=dict(arrowstyle="-", color=INK_BLACK, lw=1.0, shrinkB=7),
    )

    ax.set_xticks([5, 10, 15, 20, 25, 30, 35])
    ax.set_xlim(3, 37)
    ax.set_ylim(-0.6, 17.5)
    ax.set_xlabel("Sediment depth (cm below seafloor)", fontsize=12.0, fontweight="bold")
    ax.set_ylabel("Unique viral 25-mers (thousands)", fontsize=12.0, fontweight="bold")
    ax.legend(loc="upper left", ncol=2, frameon=False, fontsize=11.8, columnspacing=0.9, handlelength=1.5)
    add_panel_label(ax, "A", x=-0.22, y=1.06, fontsize=18.0)
    set_panel_title(ax, "Aarhus Bay sediment depth profiles", pad=12.0, fontsize=13.5)

    # --- Panel B: 19 pinned runs + Core3 25 cmbs viral load vs SOKP01 16S ---
    ax = axes[0, 1]
    clean_ax(ax)
    runs19 = load_tsv("p4_19runs_community_profile.tsv")
    x19 = np.array([float(r["SOKP01_pct95"]) for r in runs19])
    y19_l1 = np.log10(np.array([float(r["L1_u25_d3"]) for r in runs19]) + 1.0)
    y19_l2 = np.log10(np.array([float(r["L2_u25_d3"]) for r in runs19]) + 1.0)

    ax.scatter(x19, y19_l1, s=72, marker="o", facecolor=PAL["vermilion"], edgecolor=INK_BLACK, linewidth=0.8, alpha=0.92, zorder=4, label="L1 (19 runs)")
    ax.scatter(x19, y19_l2, s=64, marker="^", facecolor=PAL["indigo"], edgecolor=INK_BLACK, linewidth=0.75, alpha=0.86, zorder=3, label="Durna. 35 (19 runs)")
    ax.scatter([0.0], [math.log10(float(r_25["L1_u25_d3"]) + 1.0)], s=90, marker="s", facecolor=BG_WHITE, edgecolor=PAL["vermilion_dark"], linewidth=1.7, zorder=5, label="Core 3 25 cm (L1)")
    ax.axvline(0.0, color=REF_LINE, linestyle=":", linewidth=1.0, zorder=1)

    by_run = {r["run_accession"]: r for r in runs19}
    callouts = [
        ("SRR11829260", "L1_u25_d3", "Salt marsh SRR11829260", (2.6, 5.15), "left"),
        ("DRR851383", "L1_u25_d3", "Mudflat DRR851383\n(0% SOKP01)", (1.25, 2.55), "left"),
        ("SRR7004411", "L1_u25_d3", "Peat SRR7004411", (1.35, 0.45), "left"),
        ("SRR12659085", "L1_u25_d3", "Texas SRR12659085\n(6.1%, 39 L1)", (6.1, 2.55), "center"),
    ]
    for acc, col_k, lbl, xy_t, ha in callouts:
        r = by_run[acc]
        px, py = float(r["SOKP01_pct95"]), math.log10(float(r[col_k]) + 1.0)
        ax.annotate(
            lbl, xy=(px, py), xytext=xy_t, fontsize=11.8, fontweight="normal", color=INK,
            ha=ha, va="center", arrowprops=dict(arrowstyle="-", color=INK_BLACK, lw=0.85, shrinkB=5),
        )
    ax.annotate(
        "Core 3 25 cm\n(0% SOKP01)",
        xy=(0.0, math.log10(float(r_25["L1_u25_d3"]) + 1.0)), xytext=(3.1, 4.45),
        fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"], ha="left", va="center",
        arrowprops=dict(arrowstyle="-", color=PAL["vermilion_dark"], lw=0.9, shrinkB=5),
    )

    ax.set_xlim(-0.55, 9.1)
    ax.set_ylim(-0.3, 5.55)
    ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.set_yticklabels(["0", "10", "100", "1k", "10k", "100k"], fontsize=11.8)
    ax.set_xlabel("SOKP01 16S rRNA abundance (%)", fontsize=12.0, fontweight="bold")
    ax.set_ylabel("Unique viral 25-mers (log)", fontsize=12.0, fontweight="bold")
    ax.legend(loc="lower right", frameon=False, fontsize=11.8, handletextpad=0.25)
    add_panel_label(ax, "B", x=-0.18, y=1.06, fontsize=18.0)
    set_panel_title(ax, "Viral k-mer richness vs. SOKP01 (19 runs)", pad=12.0, fontsize=13.5)

    # --- Panel C: Competing-host CRISPR spacer density across 10 sediment clades ---
    ax = axes[1, 0]
    clean_ax(ax)
    sp_rows = load_tsv("p4_competing_spacer_controls.tsv")
    sp_rows.sort(key=lambda r: float(r["spacers_per_mb"]))
    y_c = np.arange(len(sp_rows))
    dens = [float(r["spacers_per_mb"]) for r in sp_rows]

    clade_map = {
        "f__SOKP01": "SOKP01 (196)",
        "Lokiarchaeia_nonSOKP01": "Other Loki (26)",
        "Bathyarchaeia": "Bathyarchaeia (60)",
        "Thorarchaeia": "Thorarchaeia (87)",
        "Dehalococcoidia": "Dehalococc. (60)",
        "Desulfobacterota": "Desulfobact. (60)",
        "Heimdallarchaeia": "Heimdall. (83)",
        "Methanomicrobia": "Methanomicr. (60)",
        "Odinarchaeia": "Odinarchaeia (7)",
        "Kosmotogaceae": "Kosmotog. (25)",
    }
    cols_c = [PAL["vermilion"] if r["clade"] == "f__SOKP01" else (PAL["indigo"] if r["clade"] == "Kosmotogaceae" else "#73A9A4") for r in sp_rows]
    ax.barh(y_c, dens, height=0.64, color=cols_c, edgecolor=INK_BLACK, linewidth=0.65)
    for yi, r in zip(y_c, sp_rows):
        dval = float(r["spacers_per_mb"])
        p1h, p2h = int(r["p1_strict_nt_hits"]), int(r["p2_strict_nt_hits"])
        if r["clade"] == "f__SOKP01":
            ax.text(dval + 0.55, yi, f"{dval:.2f} ({p1h} P1, {p2h} P2)", va="center", ha="left",
                    fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"])
        elif r["clade"] == "Kosmotogaceae":
            ax.text(dval + 0.55, yi, f"{dval:.2f} (0 hits)", va="center", ha="left",
                    fontsize=11.8, fontweight="bold", color=PAL["indigo_dark"])
        else:
            ax.text(dval + 0.55, yi, f"{dval:.2f}", va="center", ha="left", fontsize=11.8, fontweight="normal", color=INK)

    ax.set_yticks(y_c)
    ax.set_yticklabels([clade_map.get(r["clade"], r["clade"]) for r in sp_rows], fontsize=11.8)
    ax.set_xlim(0, 34.5)
    ax.set_xlabel("CRISPR spacers per Mb genome", fontsize=12.0, fontweight="bold")
    add_panel_label(ax, "C", x=-0.34, y=1.06, fontsize=18.0)
    set_panel_title(ax, "Competing-host CRISPR spacer density (664)", pad=12.0, fontsize=13.5)

    # --- Panel D: Follow-up #1 (Argonaute) & Follow-up #2 (Protrusion toolkit) ---
    ax = axes[1, 1]
    clean_ax(ax)
    pf = p4["followup1_argonaute_hrago1"]["pfam_summary_by_asgard_clade"]
    sok_pf, oth_pf = pf["f__SOKP01"], pf["Lokiarchaeia_nonSOKP01"]
    fish_hr = p4["followup1_argonaute_hrago1"]["fisher_hrago1_sokp01_vs_non_sokp01_loki"]

    rows_d = [
        ("HrAgo1 (PAZ+Piwi)", sok_pf["PF02170"]["pct"], oth_pf["PF02170"]["pct"], f"0/196 vs 2/26 (P={fish_hr['p_value']:.3f}*)"),
        ("Any Piwi (PF02171)", sok_pf["PF02171"]["pct"], oth_pf["PF02171"]["pct"], "16/196 (PAZ-) vs 2/26"),
        ("Lokiactin (PF00022)", sok_pf["PF00022"]["pct"], oth_pf["PF00022"]["pct"], ""),
        ("Profilin (DIAMOND)", sok_pf["Asgard_Profilin_diamond_1e4"]["pct"], oth_pf["Asgard_Profilin_diamond_1e4"]["pct"], ""),
        ("Gelsolin (PF00626)", sok_pf["PF00626"]["pct"], oth_pf["PF00626"]["pct"], ""),
        ("ESCRT-III (PF03357)", sok_pf["PF03357"]["pct"], oth_pf["PF03357"]["pct"], ""),
        ("Vps4_C (PF09336)", sok_pf["PF09336"]["pct"], oth_pf["PF09336"]["pct"], "SOKP01: 68.4% (87.2% w/ MIT)"),
    ]

    y_d = np.array([6.8, 5.8, 4.0, 3.0, 2.0, 1.0, 0.0])
    h_d = 0.36
    ax.barh(y_d + h_d / 2, [r[1] for r in rows_d], height=h_d, color=PAL["vermilion"], edgecolor=INK_BLACK, linewidth=0.65, label="SOKP01 (n=196)")
    ax.barh(y_d - h_d / 2, [r[2] for r in rows_d], height=h_d, color=PAL["teal"], edgecolor=INK_BLACK, linewidth=0.65, label="Other Loki (n=26)")
    ax.axhline(4.90, color=RULE_LINE, linestyle="--", linewidth=0.95, zorder=1)
    ax.text(168.0, 5.05, "Follow-up #1: Argonaute", fontsize=11.8, fontweight="normal", color=INK, ha="right", va="bottom", style="italic")
    ax.text(168.0, 4.72, "Follow-up #2: Protrusions", fontsize=11.8, fontweight="normal", color=INK, ha="right", va="top", style="italic")

    for yi, (rlbl, sv, ov, note) in zip(y_d, rows_d):
        if note:
            is_vps4 = rlbl.startswith("Vps4_C")
            ax.text(
                max(sv, ov) + 2.5, yi + (h_d / 2 if is_vps4 else 0.0), note, va="center", ha="left", fontsize=11.8,
                fontweight="bold" if ("P=" in note or is_vps4) else "normal",
                color=PAL["vermilion_dark"] if ("P=" in note or is_vps4) else INK,
            )

    ax.set_yticks(y_d)
    ax.set_yticklabels([r[0] for r in rows_d], fontsize=11.8)
    ax.set_xlim(0, 170)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_ylim(-0.6, 8.15)
    ax.set_xlabel("Genomes encoding homolog (%)", fontsize=12.0, fontweight="bold")
    ax.legend(loc="upper center", bbox_to_anchor=(0.50, 1.03), ncol=2, frameon=False, fontsize=11.8, columnspacing=1.0)
    add_panel_label(ax, "D", x=-0.34, y=1.06, fontsize=18.0)
    set_panel_title(ax, "Follow-ups #1 (Argonaute) and #2 (protrusions)", pad=12.0, fontsize=13.5)

    return save_pub_fig(fig, str(FIGURES_DIR / "fig4_habitat_controls_and_followups"), dpi=300, min_pt=11.5)


def main() -> int:
    apply_pub_style()
    p1 = load_json("p1_crispr_sokp01_audit.json")
    p2 = load_json("p2_virome_strandedness_audit.json")
    p3 = load_json("p3_translation_host_signals_audit.json")
    p4 = load_json("p4_ecology_controls_followups_audit.json")

    outputs = [
        make_fig1(p1),
        make_fig2(p1, p2),
        make_fig3(p3),
        make_fig4(p4),
    ]
    for png, svg in outputs:
        print(f"Wrote {png} and {svg}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
