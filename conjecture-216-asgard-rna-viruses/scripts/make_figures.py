#!/usr/bin/env python3
"""Generate publication-grade 300-DPI PNG and vector SVG figures for Conjecture #216.

Reads strictly from tracked results/*.json and data/* files via scripts/_paths.py
so figures regenerate cleanly from a fresh git checkout with zero cache dependency.

Outputs under figures/:
  1. fig1_crispr_spacers_and_rt.{png,svg}
  2. fig2_virome_phylogeny_and_dsrna.{png,svg}
  3. fig3_translation_rbs_and_codons.{png,svg}
  4. fig4_habitat_controls_and_followups.{png,svg}
  5. fig5_saturation_flds_and_af3.{png,svg}
"""
from __future__ import annotations

import csv
from decimal import Decimal, ROUND_HALF_UP
import json
import math
import re
import sys
from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrow, Patch

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from _paths import AUDIT_DIR, DATA_DIR, FIGURES_DIR, RESULTS_DIR  # noqa: E402

STYLE_DIR = AUDIT_DIR.parent / "style"
if str(STYLE_DIR) not in sys.path:
    sys.path.insert(0, str(STYLE_DIR))

from figure_style import PALETTE, apply_style, panel_label, save_figure  # noqa: E402


HALO = [pe.withStroke(linewidth=2.6, foreground=PALETTE["paper"])]


def fmt_half_up(value: float, digits: int = 3) -> str:
    q = Decimal("1").scaleb(-digits)
    return str(Decimal(str(value)).quantize(q, rounding=ROUND_HALF_UP))


def load_json(name: str) -> dict:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def load_tsv(name: str) -> list[dict[str, str]]:
    with (DATA_DIR / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_cif_ca_plddt(cif_path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Extract 1-based residue indices and per-residue C-alpha pLDDT from an AF3 mmCIF."""
    res_nums: list[int] = []
    plddts: list[float] = []
    in_atom = False
    cols: list[str] = []
    idx_atom = idx_seq = idx_b = -1
    for line in cif_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("_atom_site."):
            in_atom = True
            cols.append(line.strip())
            continue
        if in_atom:
            if idx_atom < 0 and cols:
                idx_atom = cols.index("_atom_site.label_atom_id")
                idx_seq = cols.index("_atom_site.label_seq_id")
                idx_b = cols.index("_atom_site.B_iso_or_equiv")
            if line.startswith(("ATOM ", "HETATM ")):
                parts = line.split()
                if parts[idx_atom] == "CA":
                    res_nums.append(int(parts[idx_seq]))
                    plddts.append(float(parts[idx_b]))
            elif line.startswith(("#", "loop_")):
                in_atom = False
    return np.array(res_nums, dtype=int), np.array(plddts, dtype=float)


def style_axes(ax, grid_axis: str = "x") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_axisbelow(True)
    if grid_axis in ("x", "y", "both"):
        ax.grid(axis=grid_axis, color=PALETTE["rule"], linewidth=0.55, alpha=0.75)


def set_panel_header(ax, letter: str, title: str, subtitle: str, label_x: float = -0.14) -> None:
    panel_label(ax, letter, x=label_x, y=1.10)
    ax.set_title(title, loc="left", fontsize=11.0, fontweight="bold", color=PALETTE["ink"], pad=19)
    ax.text(
        0.0,
        1.02,
        subtitle,
        transform=ax.transAxes,
        fontsize=9.0,
        color=PALETTE["ink2"],
        va="bottom",
        ha="left",
    )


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
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.8))
    fig.subplots_adjust(left=0.17, right=0.97, top=0.90, bottom=0.08, hspace=0.48, wspace=0.40)

    # --- Panel (a): Spacer-hit attrition & decoy validation ---
    ax = axes[0, 0]
    sd = p1["spacer_search_and_decoys"]
    sens = sd["sensitivity_by_mismatch_cutoff"]
    labels_a = [
        "Raw SOKP01 spacer hits\n(all arrays)",
        "Clean SOKP01 RNA hits\n(Anthropic cutoff)",
        "Lineage 1 confirmed or\nrelated (SOKP01)",
        "Lineage 2 / Durnavirales\n(SOKP01)",
        "SOKP01 hits at <= 2 mm\n(strict sensitivity)",
        "Mirrored spacer decoys\n(1,602 queries)",
        "Dinucleotide-shuffled\ndecoys (4,806 queries)",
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
        PALETTE["gray_mid"],
        PALETTE["indigo"],
        PALETTE["vermilion"],
        PALETTE["teal"],
        PALETTE["charcoal"],
        PALETTE["slate"],
        PALETTE["slate"],
    ]
    y_a = np.arange(len(labels_a))[::-1]
    ax.barh(y_a, vals_a, height=0.62, color=colors_a, edgecolor=PALETTE["ink"], linewidth=0.6)
    ax.set_yticks(y_a)
    ax.set_yticklabels(labels_a, fontsize=9.0)
    ax.set_xlim(0, 86)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_xlabel("Matching RNA contigs (count)")
    style_axes(ax, grid_axis="x")

    notes_a = [
        "55 (39 repeat + 3 self filtered)",
        "13",
        "3 (1 RdRp + 2 frag.)",
        "0",
        "1 (0 L1, 0 L2)",
        "0",
        "0",
    ]
    for yi, val, note in zip(y_a, vals_a, notes_a):
        ax.text(
            val + 1.0,
            yi,
            note,
            va="center",
            ha="left",
            fontsize=9.0,
            fontweight="bold" if val in (3, 13) else "normal",
            color=PALETTE["vermilion_dark"] if val == 3 else PALETTE["ink"],
        )
    set_panel_header(
        ax,
        "a",
        "Spacer-hit attrition and decoy validation",
        "1,602 SOKP01 spacers vs 48.55M RNA contigs (19 runs)",
        label_x=-0.38,
    )

    # --- Panel (b): Codon-position mismatch enrichment ---
    ax = axes[0, 1]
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
        x_b - w_b / 2,
        audit_pct,
        width=w_b,
        color=PALETTE["vermilion"],
        edgecolor=PALETTE["ink"],
        linewidth=0.6,
        label=f"Audit dedup >=150 bp (n = {audit_d['n_mismatches']})",
    )
    ax.bar(
        x_b + w_b / 2,
        anth_pct,
        width=w_b,
        color=PALETTE["indigo"],
        edgecolor=PALETTE["ink"],
        linewidth=0.6,
        label=f"Anthropic snapshot (n = {anth_d['n']})",
    )
    ax.axhline(100.0 / 3.0, color=PALETTE["charcoal"], linestyle="--", linewidth=1.1, zorder=2)
    ax.text(
        0.02,
        35.8,
        "Uniform null (33.3%)",
        fontsize=9.0,
        color=PALETTE["charcoal"],
        va="bottom",
        ha="left",
        path_effects=HALO,
    )
    for i in range(3):
        ax.text(
            x_b[i] - w_b / 2,
            audit_pct[i] + 2.0,
            f"{audit_counts[i]}\n({audit_pct[i]:.1f}%)",
            ha="center",
            va="bottom",
            fontsize=9.0,
            color=PALETTE["vermilion_dark"],
            fontweight="bold" if i == 2 else "normal",
        )
        ax.text(
            x_b[i] + w_b / 2,
            anth_pct[i] + 2.0,
            f"{anth_counts[i]}\n({anth_pct[i]:.1f}%)",
            ha="center",
            va="bottom",
            fontsize=9.0,
            color=PALETTE["indigo_dark"],
        )
    ax.set_xticks(x_b)
    ax.set_xticklabels(["1st codon\nposition", "2nd codon\nposition", "3rd codon\nposition (wobble)"])
    ax.set_ylim(0, 105)
    ax.set_ylabel("Spacer mismatches (%)")
    ax.legend(loc="upper left", frameon=False, fontsize=9.0)
    style_axes(ax, grid_axis="y")
    set_panel_header(
        ax,
        "b",
        "Codon-position mismatch enrichment",
        f"Audit dedup: 5/1/27 (81.8% pos-3, binomial p = {audit_d['binom_pos3_gt_third_p']:.2e}); L1 seed 0/0/3",
        label_x=-0.16,
    )

    # --- Panel (c): CRISPR-Cas & verified RT prevalence (HQ completeness-matched) ---
    ax = axes[1, 0]
    mach = p1["rna_acquisition_machinery"]
    hq = mach["sokp01_hq_103"]
    ctrl = mach["non_sokp01_loki_ctrl_16"]
    fish = mach["fisher_tests_hq_103_vs_ctrl_16"]

    feats_c = [
        ("Cas10 (Type III)", 100.0 * hq["Cas10"]["fraction"], 100.0 * ctrl["Cas10"]["fraction"], ""),
        ("Type I effector", 100.0 * hq["TypeI"]["fraction"], 100.0 * ctrl["TypeI"]["fraction"], f"p = {fish['TypeI']['fisher_p']:.3f}"),
        ("Cas1 (adaptation)", 100.0 * hq["Cas1"]["fraction"], 100.0 * ctrl["Cas1"]["fraction"], f"p = {fish['Cas1']['fisher_p']:.3f}"),
        ("Verified RT (PF00078)", 100.0 * hq["RT_verified"]["fraction"], 100.0 * ctrl["RT_verified"]["fraction"], f"p = {fish['RT_verified']['fisher_p']:.3f}"),
        (
            "Same-contig RT + Cas1",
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
    h_c = 0.35
    sok_vals = [f[1] for f in feats_c]
    ctr_vals = [f[2] for f in feats_c]

    ax.barh(
        y_c + h_c / 2,
        sok_vals,
        height=h_c,
        color=PALETTE["vermilion"],
        edgecolor=PALETTE["ink"],
        linewidth=0.6,
        label=f"HQ SOKP01 (n = {hq['n_genomes']})",
    )
    ax.barh(
        y_c - h_c / 2,
        ctr_vals,
        height=h_c,
        color=PALETTE["teal"],
        edgecolor=PALETTE["ink"],
        linewidth=0.6,
        label=f"Non-SOKP01 Lokiarchaeia (n = {ctrl['n_genomes']})",
    )
    for yi, (_, sv, cv, ptxt) in zip(y_c, feats_c):
        if ptxt:
            xpos = max(sv, cv) + 1.5
            is_sig = ptxt.startswith("p = 0.01")
            ax.text(
                xpos,
                yi,
                ptxt,
                va="center",
                ha="left",
                fontsize=9.0,
                fontweight="bold" if is_sig else "normal",
                color=PALETTE["vermilion_dark"] if is_sig else PALETTE["ink2"],
            )
    ax.set_yticks(y_c)
    ax.set_yticklabels([f[0] for f in feats_c], fontsize=9.2)
    ax.set_xlim(0, 58)
    ax.set_xlabel("Genomes encoding locus (%)")
    ax.legend(loc="lower right", frameon=False, fontsize=9.0)
    style_axes(ax, grid_axis="x")
    fp = mach["pf13456_false_positive_audit"]
    set_panel_header(
        ax,
        "c",
        "CRISPR-Cas and verified RT prevalence",
        f"HQ completeness-matched; {fp['sokp01_pf13456_rnase_h_false_positives']}/{fp['sokp01_pf13456_orfs_checked']} PF13456 hits are RNase HI false positives",
        label_x=-0.38,
    )

    # --- Panel (d): Spacer-bearing donor contig validation ---
    ax = axes[1, 1]
    flank = p1["flanking_taxonomy_key_contigs"]
    gca_hit = p1["crispr_discovery"]["gca_004196275_hit_detail"]

    ax.axhspan(-2.0, 2.0, color=PALETTE["gray_wash"], zorder=0)
    ax.axhline(0.0, color=PALETTE["gray_mid"], linestyle=":", linewidth=0.9, zorder=1)
    ax.axhline(-2.0, color=PALETTE["rule"], linestyle="--", linewidth=0.8, zorder=1)
    ax.axhline(2.0, color=PALETTE["rule"], linestyle="--", linewidth=0.8, zorder=1)

    pts = []
    for k, rec in flank.items():
        contig_acc = k.split("_")[-1]
        pts.append({
            "acc": contig_acc,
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
            ax.scatter(
                pt["len_kb"], pt["gc_z"], s=80, marker="D",
                facecolor=PALETTE["paper"], edgecolor=PALETTE["charcoal"], linewidth=1.6, zorder=4
            )
        elif pt["loki"] >= 15:
            ax.scatter(
                pt["len_kb"], pt["gc_z"], s=95, marker="o",
                facecolor=PALETTE["vermilion"], edgecolor=PALETTE["ink"], linewidth=0.9, zorder=5
            )
        elif pt["arch"] >= 1:
            ax.scatter(
                pt["len_kb"], pt["gc_z"], s=65, marker="o",
                facecolor=PALETTE["indigo"], edgecolor=PALETTE["ink"], linewidth=0.8, zorder=4
            )
        else:
            ax.scatter(
                pt["len_kb"], pt["gc_z"], s=85, marker="X",
                facecolor=PALETTE["teal_dark"], edgecolor=PALETTE["ink"], linewidth=0.7, zorder=5
            )

    annots = {
        "JAHLWP010000014.1": ("JAHLWP010000014.1\n87.5 kb (L1 hit, 25 Loki)", (25.0, 2.25), "left"),
        "NJBI01000008.1": ("NJBI01000008.1\n87.2 kb (33 Loki)", (26.0, -1.55), "left"),
        "DXJN01000023.1": ("DXJN01000023.1\n61.3 kb (16 Loki)", (13.0, 0.85), "right"),
        "JAHLWS010000003.1": ("JAHLWS010000003.1\n7.1 kb (GC z = -3.35, 0 arch.)", (13.5, -3.40), "left"),
        "SDBV01236724.1": ("GCA_004196275.1\n1.6 kb unbinned (78% DR)", (2.1, -1.75), "left"),
        "JAFGGO010000030.1": ("JAFGGO010000030.1\n16.0 kb (RT-Cas2-Cas1)", (1.9, 2.55), "left"),
    }
    by_acc = {pt["acc"]: pt for pt in pts}
    for acc, (label, xy_text, ha) in annots.items():
        pt = by_acc[acc]
        ax.annotate(
            label,
            xy=(pt["len_kb"], pt["gc_z"]),
            xytext=xy_text,
            ha=ha,
            va="center",
            fontsize=9.0,
            color=PALETTE["vermilion_dark"] if acc == "JAHLWP010000014.1" else PALETTE["ink"],
            fontweight="bold" if acc == "JAHLWP010000014.1" else "normal",
            arrowprops=dict(arrowstyle="-", color=PALETTE["ink3"], lw=0.75, shrinkA=2, shrinkB=5),
        )

    ax.set_xscale("log")
    ax.set_xlim(1.1, 160)
    ax.set_ylim(-4.2, 3.35)
    ax.set_xticks([2, 5, 10, 20, 50, 100])
    ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax.set_xlabel("Donor contig length (kb, log scale)")
    ax.set_ylabel("Contig GC z-score within MAG")
    style_axes(ax, grid_axis="both")

    legend_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["vermilion"], markeredgecolor=PALETTE["ink"], markersize=7.5, label=">=15 Loki"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["indigo"], markeredgecolor=PALETTE["ink"], markersize=6.5, label="1-5 arch."),
        Line2D([0], [0], marker="X", color="none", markerfacecolor=PALETTE["teal_dark"], markeredgecolor=PALETTE["ink"], markersize=7.5, label="0 arch."),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=PALETTE["paper"], markeredgecolor=PALETTE["charcoal"], markersize=6.5, markeredgewidth=1.4, label="Unbinned"),
    ]
    ax.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.50, -0.21), ncol=4, frameon=False, fontsize=9.0, columnspacing=0.9, handletextpad=0.25)
    set_panel_header(
        ax,
        "d",
        "Spacer-bearing contig validation",
        "Genuine Lokiarchaeia chromosomes vs GC outlier and unbinned array",
        label_x=-0.16,
    )

    return save_figure(fig, str(FIGURES_DIR / "fig1_crispr_spacers_and_rt"), dpi=300, min_pt=9.0)


# =============================================================================
# FIGURE 2: Genome architecture, RdRp phylogeny, dsRNA strandedness, DNA absence
# =============================================================================
def make_fig2(p1: dict, p2: dict) -> tuple[str, str]:
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.2))
    fig.subplots_adjust(left=0.19, right=0.97, top=0.90, bottom=0.08, hspace=0.48, wspace=0.52)

    # --- Panel (a): Genome architecture (L1 4-ORF polycistronic vs Aarhus Durnavirales) ---
    ax = axes[0, 0]
    rbs_rows = load_tsv("p3_viral_rbs_and_codons.tsv")

    def get_unique_orfs(contig_sub: str) -> tuple[int, list[dict]]:
        seen = set()
        out = []
        clen = 0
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
                        "has_ggtga": r["has_GGTGA"] == "1",
                    })
        out.sort(key=lambda d: d["start"])
        return clen, out

    tracks = [
        ("Lineage 1 complete 4-ORF\nSRR26215706_57778 (4.16 kb)", "SRR26215706_57778", 2.55),
        ("Lineage 1 spacer-hit seed\nSRR31926116_17168 (3.04 kb)", "SRR31926116_17168", 1.25),
        ("Aarhus Durnavirales RdRp\nSRR26215707_345397 (1.59 kb)", "SRR26215707_345397", 0.15),
    ]

    for label, cid, y0 in tracks:
        clen, orfs = get_unique_orfs(cid)
        ax.plot([0, clen / 1000.0], [y0, y0], color=PALETTE["charcoal"], linewidth=1.6, zorder=1)
        ax.text(-0.08, y0, label, ha="right", va="center", fontsize=9.0, color=PALETTE["ink"])

        for orf in orfs:
            s_kb, e_kb, aa, strand = orf["start"], orf["end"], orf["aa"], orf["strand"]
            # Assign role and color
            if cid == "SRR26215707_345397":
                col, role, yoff = PALETTE["indigo"], f"RdRp ({aa} aa, GDD+)", 0.0
            elif aa >= 500 and s_kb > 1.0:
                col, role, yoff = PALETTE["vermilion"], f"RdRp ({aa} aa, GDD+)", 0.0
            elif aa >= 250 and s_kb < 0.3:
                col = PALETTE["teal"]
                role = f"ORF1 ({aa} aa, soluble)" if aa >= 400 else f"ORF1 ({aa} aa)"
                yoff = 0.0
            else:
                col = PALETTE["vermilion_light"] if strand == "+" else PALETTE["gray_mid"]
                role = f"{aa} aa"
                yoff = 0.27 if strand == "+" else -0.27

            dx = e_kb - s_kb
            head_l = min(0.14, dx * 0.35)
            if strand == "+":
                arr = FancyArrow(
                    s_kb, y0 + yoff, dx, 0,
                    width=0.22, head_width=0.30, head_length=head_l,
                    length_includes_head=True, facecolor=col, edgecolor=PALETTE["ink"], linewidth=0.75, zorder=3
                )
            else:
                arr = FancyArrow(
                    e_kb, y0 + yoff, -dx, 0,
                    width=0.22, head_width=0.30, head_length=head_l,
                    length_includes_head=True, facecolor=col, edgecolor=PALETTE["ink"], linewidth=0.75, zorder=3
                )
            ax.add_patch(arr)

            if yoff == 0.0:
                txt_col = PALETTE["paper"] if col in (PALETTE["vermilion"], PALETTE["teal"], PALETTE["indigo"]) else PALETTE["ink"]
                ax.text(
                    (s_kb + e_kb) / 2.0, y0, role,
                    ha="center", va="center", fontsize=9.0, fontweight="bold", color=txt_col, zorder=4
                )
            else:
                ax.text(
                    (s_kb + e_kb) / 2.0,
                    y0 + yoff + (0.24 if yoff > 0 else -0.24),
                    role,
                    ha="center",
                    va="center",
                    fontsize=9.0,
                    color=PALETTE["ink2"],
                )

    # Mark SOKP01 spacer sp33 target site on SRR31926116_17168 (nt 2910-2946 -> 2.93 kb)
    ax.scatter([2.928], [1.53], marker="v", s=65, color=PALETTE["vermilion_dark"], edgecolor=PALETTE["ink"], linewidth=0.6, zorder=6)
    ax.annotate(
        "SOKP01 sp33\n(0/0/3 syn.)",
        xy=(2.928, 1.56),
        xytext=(3.28, 1.66),
        ha="left",
        va="center",
        fontsize=9.0,
        fontweight="bold",
        color=PALETTE["vermilion_dark"],
        arrowprops=dict(arrowstyle="-", color=PALETTE["vermilion_dark"], lw=0.8, shrinkB=4),
    )
    # Annotate Pfam RdRP_1 on Durnavirales
    ax.text(1.68, 0.15, "Pfam RdRP_1 (E = 3e-29)\n0 capsid/lysis HMM hits", ha="left", va="center", fontsize=9.0, color=PALETTE["ink2"])

    ax.set_xlim(0, 4.38)
    ax.set_ylim(-0.35, 3.68)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Genome coordinate (kb)")
    style_axes(ax, grid_axis="x")
    ax.spines["left"].set_visible(False)

    leg_a = [
        Patch(facecolor=PALETTE["teal"], edgecolor=PALETTE["ink"], lw=0.6, label="ORF1 (soluble)"),
        Patch(facecolor=PALETTE["vermilion_light"], edgecolor=PALETTE["ink"], lw=0.6, label="Basic linker"),
        Patch(facecolor=PALETTE["vermilion"], edgecolor=PALETTE["ink"], lw=0.6, label="L1 RdRp (0/13 Pfam)"),
        Patch(facecolor=PALETTE["indigo"], edgecolor=PALETTE["ink"], lw=0.6, label="Durnavirales RdRp"),
    ]
    ax.legend(handles=leg_a, loc="upper right", ncol=2, frameon=False, fontsize=9.0, columnspacing=0.8, handlelength=1.2)
    f2 = p2["genome_architecture_followup2"]
    set_panel_header(
        ax,
        "a",
        "Polycistronic Lineage 1 vs monocistronic Durnavirales",
        f"{f2['l1_complete_4orf_count']} complete L1 genomes (3.66-4.16 kb); 0/{f2['pfam_capsid_lysis_hmms_searched']} capsid or lysis HMM hits",
        label_x=-0.42,
    )

    # --- Panel (b): RdRp phylogenetic placement & patristic distance (102-taxa IQ-TREE 3) ---
    ax = axes[0, 1]
    tree_text = (DATA_DIR / "p2_rdrp_tree.treefile").read_text(encoding="utf-8")
    nodes, tips, adj = parse_newick_patristic(tree_text)
    seed_tip = [i for i in tips if "17168" in nodes[i]["name"]][0]
    d_seed = distances_from_node(seed_tip, adj)

    def classify_tip(name: str) -> str:
        if name.startswith("L1_"):
            return "Lineage 1 (n=13; 94/91)"
        if name.startswith("L2cand_AB_SRR2621570"):
            return "Aarhus Durnavirales (n=6; 96/91)"
        if name.startswith(("Gammapartiti", "Alphapartiti", "Betapartiti", "Deltapartiti", "Partitiviridae", "Cryspovirus", "L2cand_AB_")):
            return "Partitiviridae + basal (n=16)"
        if name.startswith(("Picobirnaviridae", "Durna_")):
            return "Picobirnaviridae + sed. (n=17)"
        if name.startswith(("Amalgaviridae", "Curvulaviridae")):
            return "Amalga / Curvulaviridae (n=8)"
        if name.startswith("Cystoviridae"):
            return "Cystoviridae bact. dsRNA (n=4)"
        if name.startswith(("Picornavirales", "Sobelivirales", "Potyviridae", "Hypoviridae")):
            return "Pisoniviricetes (n=9)"
        if name.startswith(("Mitoviridae", "Narnaviridae", "Botourmiaviridae")):
            return "Lenarviricota (n=8)"
        if name.startswith("Bolduc2012"):
            return "Bolduc 2012 put. arch. (n=2; 100/100)"
        if name.startswith(("Totiviridae", "Chrysoviridae", "Quadriviridae", "Megabirnaviridae")):
            return "Ghabrivirales dsRNA (n=9)"
        if name.startswith("Leviviricetes"):
            return "Leviviricetes bact. +ssRNA (n=5)"
        return "Reovirales / Birnaviridae (n=5)"

    grouped: dict[str, list[float]] = {}
    for t in tips:
        if t == seed_tip:
            continue
        grp = classify_tip(nodes[t]["name"])
        grouped.setdefault(grp, []).append(d_seed[t])

    ordered_groups = sorted(grouped.items(), key=lambda kv: min(kv[1]))
    y_b = np.arange(len(ordered_groups))[::-1]
    rng = np.random.default_rng(42)

    for yi, (grp, vals) in zip(y_b, ordered_groups):
        vals_arr = np.array(vals)
        if grp.startswith("Lineage 1"):
            col = PALETTE["vermilion"]
        elif grp.startswith("Aarhus Durnavirales"):
            col = PALETTE["indigo"]
        elif grp.startswith("Bolduc 2012"):
            col = PALETTE["teal_dark"]
        else:
            col = PALETTE["slate"]

        ax.plot([vals_arr.min(), vals_arr.max()], [yi, yi], color=col, linewidth=1.8, alpha=0.6, zorder=2)
        jitter = rng.uniform(-0.14, 0.14, size=len(vals_arr))
        ax.scatter(vals_arr, yi + jitter, s=22, facecolor=col, edgecolor=PALETTE["paper"], linewidth=0.35, alpha=0.85, zorder=3)
        ax.scatter([np.median(vals_arr)], [yi], s=58, marker="D", facecolor=col, edgecolor=PALETTE["ink"], linewidth=0.8, zorder=4)

    # Mark nearest non-L1 distance (4.95) and L1 stem length (2.09)
    nearest_d = p2["phylogeny"]["global_tree"]["nearest_non_l1_patristic_neighbors"][0]["distance"]
    ax.axvline(nearest_d, color=PALETTE["indigo"], linestyle="--", linewidth=1.0, zorder=1)
    ax.text(
        nearest_d - 0.12,
        1.1,
        f"Nearest non-L1:\n{nearest_d:.2f} subs/site",
        ha="right",
        va="center",
        fontsize=9.0,
        color=PALETTE["indigo_dark"],
        path_effects=HALO,
    )
    ax.set_yticks(y_b)
    ax.set_yticklabels([g for g, _ in ordered_groups], fontsize=9.0)
    ax.set_xlim(-0.15, 6.8)
    ax.set_xlabel("Patristic distance from L1 seed RdRp (subs/site)")
    style_axes(ax, grid_axis="x")
    l1_phylo = p2["phylogeny"]["global_tree"]["lineage_1"]
    set_panel_header(
        ax,
        "b",
        "RdRp phylogenetic divergence (102 taxa, VT+F+R5)",
        f"L1 monophyly {l1_phylo['mrca_support_shalrt_ufboot']} (root branch {l1_phylo['mrca_branch_length']:.2f} subs/site); Aarhus Durna 96/91",
        label_x=-0.42,
    )

    # --- Panel (c): Raw-read dsRNA minus-strand fraction across 4 studies ---
    ax = axes[1, 0]
    runs_by_id = {r["run"]: r for r in p2["dsrna_strandedness"]["runs"]}
    rows_c = [
        ("SRR11829260 (RF, marsh)", "HK mRNA ctrl", runs_by_id["SRR11829260"]["classes"]["CTRL_mRNA_POOLED"], PALETTE["teal"], "o"),
        ("SRR11829260 (RF, marsh)", "Lineage 1", runs_by_id["SRR11829260"]["classes"]["L1"], PALETTE["vermilion"], "s"),
        ("SRR11829260 (RF, marsh)", "Durnavirales", runs_by_id["SRR11829260"]["classes"]["Durnavirales_curated"], PALETTE["indigo"], "^"),
        ("SRR7286715 (RF, mangrove)", "HK mRNA ctrl", runs_by_id["SRR7286715"]["classes"]["CTRL_mRNA_POOLED"], PALETTE["teal"], "o"),
        ("SRR7286715 (RF, mangrove)", "Lineage 1", runs_by_id["SRR7286715"]["classes"]["L1"], PALETTE["vermilion"], "s"),
        ("SRR7286715 (RF, mangrove)", "Durnavirales", runs_by_id["SRR7286715"]["classes"]["Durnavirales_curated"], PALETTE["indigo"], "^"),
        ("SRR11829101 (RF, marsh)", "HK mRNA ctrl", runs_by_id["SRR11829101"]["classes"]["CTRL_mRNA_POOLED"], PALETTE["teal"], "o"),
        ("SRR11829101 (RF, marsh)", "Durnavirales", runs_by_id["SRR11829101"]["classes"]["Durnavirales_curated"], PALETTE["indigo"], "^"),
        ("SRR26215707 (unstranded)", "HK mRNA ctrl", runs_by_id["SRR26215707"]["classes"]["CTRL_mRNA_POOLED"], PALETTE["teal"], "o"),
        ("SRR26215707 (unstranded)", "Lineage 1", runs_by_id["SRR26215707"]["classes"]["L1"], PALETTE["vermilion"], "s"),
        ("SRR26215707 (unstranded)", "Aarhus Durna.", runs_by_id["SRR26215707"]["classes"]["L2_cand_Aarhus_Gammapartiti"], PALETTE["indigo"], "^"),
    ]

    # Place rows with small vertical gaps between studies
    y_pos = []
    cur = 0.0
    prev_study = None
    for study, _, _, _, _ in reversed(rows_c):
        if prev_study is not None and study != prev_study:
            cur += 0.65
        y_pos.append(cur)
        cur += 1.0
        prev_study = study
    y_pos = list(reversed(y_pos))

    ax.axvline(0.0, color=PALETTE["teal"], linestyle=":", linewidth=1.0, zorder=1)
    ax.axvline(50.0, color=PALETTE["charcoal"], linestyle="--", linewidth=1.1, zorder=1)
    ax.text(51.5, y_pos[0] + 0.35, "50% dsRNA", fontsize=9.0, color=PALETTE["charcoal"], va="bottom", ha="left")

    # Separator lines between studies
    for i in range(len(rows_c) - 1):
        if rows_c[i][0] != rows_c[i + 1][0]:
            ymid = 0.5 * (y_pos[i] + y_pos[i + 1])
            ax.axhline(ymid, color=PALETTE["rule"], linewidth=0.8, zorder=0)

    ylabels_c = []
    for yi, (study, cls_lbl, rec, col, mk) in zip(y_pos, rows_c):
        pct = rec["minus_pct"]
        lo, hi = rec["wilson_ci95_pct"]
        n_tot = rec["total_mq20"]
        ax.errorbar(
            pct,
            yi,
            xerr=[[pct - lo], [hi - pct]],
            fmt=mk,
            color=col,
            ecolor=col,
            elinewidth=1.6,
            capsize=3.0,
            markersize=6.8,
            markeredgecolor=PALETTE["ink"],
            markeredgewidth=0.65,
            zorder=4,
        )
        ax.text(
            hi + 1.8,
            yi,
            f"{pct:.1f}% (n={n_tot})",
            va="center",
            ha="left",
            fontsize=9.0,
            color=PALETTE["ink"],
        )
        short_study = study.split(" ")[0]
        ylabels_c.append(f"{short_study} | {cls_lbl}")

    # Study protocol tags on right margin (cleanly outside error bars)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(ylabels_c, fontsize=9.0)
    ax.set_xlim(-4, 92)
    ax.set_ylim(min(y_pos) - 0.7, max(y_pos) + 0.9)
    ax.set_xlabel("Minus-strand R2 reads (%, 95% Wilson CI)")
    style_axes(ax, grid_axis="x")
    pooled_hk = p2["dsrna_strandedness"]["pooled_rf_hk_mrna_control"]
    set_panel_header(
        ax,
        "c",
        "Raw-read dsRNA strandedness across 4 studies",
        f"Pooled RF HK mRNA: {pooled_hk['antisense_minus']}/{pooled_hk['sense_plus']} (0.0%); SRR26215707 is unstranded",
        label_x=-0.42,
    )

    # --- Panel (d): Aarhus Bay DNA-absence verification ---
    ax = axes[1, 1]
    dna_runs = p2["aarhus_bay_dna_absence"]["logan_dna_runs"]
    run_labels = ["Core 1 30 cm\n(SRR26215675)", "Core 3 30 cm paired\n(SRR26215680)", "Core 3 5 cm\n(SRR26215685)"]
    run_colors = [PALETTE["teal_dark"], PALETTE["teal"], PALETTE["teal_light"]]

    cats_d = [
        ("SOKP01 chr. markers\n(tblastn)", [r["tblastn_ctrl_sokp01_hits"] for r in dna_runs]),
        ("E. coli HK controls\n(tblastn)", [r["tblastn_ctrl_ecoli_hk_hits"] for r in dna_runs]),
        ("SOKP01 chr. markers\n(nucleotide)", [r["nt_ctrl_sokp01_hits"] for r in dna_runs]),
        ("Non-RdRp P1 targets\n(NT; 2 at 100% id)", [r["nt_p1_excluded_target_hits"] for r in dna_runs]),
        ("Lineage 1 (56 contigs)\n(NT and tblastn)", [r["nt_vir_l1_durna_hits"] + r["tblastn_vir_l1_durna_hits"] for r in dna_runs]),
        ("Durnavirales (35 contigs)\n(NT and tblastn)", [r["nt_vir_l1_durna_hits"] + r["tblastn_vir_l1_durna_hits"] for r in dna_runs]),
    ]

    y_d = np.arange(len(cats_d))[::-1]
    lefts = np.zeros(len(cats_d))
    for r_idx in range(len(dna_runs)):
        vals = np.array([c[1][r_idx] for c in cats_d], dtype=float)
        ax.barh(
            y_d,
            vals,
            left=lefts,
            height=0.58,
            color=run_colors[r_idx],
            edgecolor=PALETTE["ink"],
            linewidth=0.6,
            label=run_labels[r_idx].replace("\n", " "),
        )
        lefts += vals

    for yi, (lbl, vals) in zip(y_d, cats_d):
        tot = sum(vals)
        is_zero = tot == 0
        txt = "0 across all 3 runs" if is_zero else f"{tot} ({vals[0]}/{vals[1]}/{vals[2]})"
        ax.text(
            tot + 2.2,
            yi,
            txt,
            va="center",
            ha="left",
            fontsize=9.0,
            fontweight="bold" if is_zero or tot == 4 else "normal",
            color=PALETTE["vermilion_dark"] if is_zero else PALETTE["ink"],
        )

    ax.set_yticks(y_d)
    ax.set_yticklabels([c[0] for c in cats_d], fontsize=9.0)
    ax.set_xlim(0, 185)
    ax.set_xlabel("Matching DNA contigs (stacked across 3 runs)")
    ax.legend(loc="lower right", frameon=False, fontsize=9.0)
    style_axes(ax, grid_axis="x")
    raw_dna = p2["aarhus_bay_dna_absence"]["raw_dna_reads_check_srr26215680"]
    set_panel_header(
        ax,
        "d",
        "Aarhus Bay DNA-absence verification",
        f"27.7M DNA contigs + 2M raw reads ({raw_dna['viral_l1_l2_hits_mq20']} viral vs {raw_dna['sokp01_chr_control_hits_mq20']} SOKP01 hits)",
        label_x=-0.42,
    )

    return save_figure(fig, str(FIGURES_DIR / "fig2_virome_phylogeny_and_dsrna"), dpi=300, min_pt=9.0)


# =============================================================================
# FIGURE 3: 16S anti-SD split, GGTGA share benchmark, mirrored null artifact, RSCU
# =============================================================================
def make_fig3(p3: dict) -> tuple[str, str]:
    fig = plt.figure(figsize=(13.6, 9.5))
    gs = fig.add_gridspec(2, 2, left=0.19, right=0.97, top=0.90, bottom=0.07, hspace=0.46, wspace=0.46)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    gs_c = gs[1, 0].subgridspec(2, 1, height_ratios=[2.05, 1.05], hspace=0.68)
    ax_c_top = fig.add_subplot(gs_c[0])
    ax_c_bot = fig.add_subplot(gs_c[1])
    ax_d = fig.add_subplot(gs[1, 1])

    # --- Panel (a): 16S rRNA 3'-end anti-SD position-11 nucleotide split ---
    ax = ax_a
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
        (f"SOKP01\n(n = {sok_n})", 100.0 * sok_a / sok_n, 100.0 * sok_u / sok_n, 100.0 * sok_c / sok_n),
        (f"All Archaea\n(n = {arch_n})", 100.0 * arch_a / arch_n, 100.0 * arch_u / arch_n, 100.0 * arch_c / arch_n),
        (f"Other Archaea\n(n = {oth_n})", 100.0 * oth_a / oth_n, 100.0 * oth_u / oth_n, 100.0 * oth_c / oth_n),
        (f"All Bacteria\n(n = {bac_n})", 100.0 * bac_a / bac_n, 100.0 * bac_u / bac_n, 100.0 * bac_c / bac_n),
    ]
    y_a = np.arange(len(groups_a))[::-1]
    pct_A = np.array([g[1] for g in groups_a])
    pct_U = np.array([g[2] for g in groups_a])
    pct_C = np.array([g[3] for g in groups_a])

    ax.barh(y_a, pct_A, height=0.56, color=PALETTE["vermilion"], edgecolor=PALETTE["ink"], linewidth=0.6, label="Position-11 A")
    ax.barh(y_a, pct_U, left=pct_A, height=0.56, color=PALETTE["teal"], edgecolor=PALETTE["ink"], linewidth=0.6, label="Position-11 U")
    ax.barh(y_a, pct_C, left=pct_A + pct_U, height=0.56, color=PALETTE["gray_mid"], edgecolor=PALETTE["ink"], linewidth=0.6, label="Position-11 C")

    for yi, pA, pU in zip(y_a, pct_A, pct_U):
        if pA >= 20:
            ax.text(pA / 2.0, yi, f"{pA:.1f}% A", ha="center", va="center", fontsize=9.2, fontweight="bold", color=PALETTE["paper"])
        if pU >= 16:
            ax.text(pA + pU / 2.0, yi, f"{pU:.1f}% U", ha="center", va="center", fontsize=9.2, fontweight="bold", color=PALETTE["paper"])

    ax.text(
        50.0,
        -1.08,
        "16S 3'-tail: 5'-GAUCACCUCCU-[A/U]\nBacterial U enables GAGGA G-U wobble (100% vs 7.6%)",
        fontsize=9.0,
        color=PALETTE["ink2"],
        ha="center",
        va="center",
    )
    ax.set_yticks(y_a)
    ax.set_yticklabels([g[0] for g in groups_a], fontsize=9.2)
    ax.set_xlim(0, 100)
    ax.set_ylim(-1.68, 3.72)
    ax.set_xlabel("Anchored 16S rRNA 3'-tail sequences (%)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.01), ncol=3, frameon=False, fontsize=9.0, handlelength=1.2)
    style_axes(ax, grid_axis="x")
    set_panel_header(
        ax,
        "a",
        "16S rRNA anti-SD position-11 nucleotide split",
        f"{t1['n_concordant_anchored']} anchored 16S tails ({arch_n + bac_n} with pos-11 base); identical GGTGA pairing (-5.42 kcal/mol)",
        label_x=-0.32,
    )

    # --- Panel (b): Dinucleotide-shuffle GGTGA share across 67 families & exhaustive 19-run RNA viruses ---
    ax = ax_b
    fam_rows = load_tsv("p3_rbs_family_benchmark.tsv")
    arch_vals, bact_vals, prok_vir_vals, euk_vir_vals = [], [], [], []
    named_pts: dict[str, float] = {}
    for r in fam_rows:
        s = r["median_share_dinuc_2mot"]
        if not s:
            continue
        val = float(s)
        fam = r["family"]
        dom = r["domain"]
        if dom == "Archaea":
            arch_vals.append(val)
            if fam == "f__SOKP01":
                named_pts["SOKP01"] = val
        elif dom == "Bacteria":
            bact_vals.append(val)
            if fam in ("f__Kosmotogaceae", "f__Mesoaciditogaceae", "f__Thermotogaceae"):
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

    # Pull exhaustive 19-run Durnavirales scan values dynamically from results JSON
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
        ("Archaea\n(27 families)", 6.4),
        ("Bacteria\n(40 families)", 5.4),
        ("Lineage 1\n(RNA virus)", 4.1),
        ("All Durnavirales\n(391 contigs)", 3.05),
        ("Picobirnaviridae\n(188 contigs)", 2.2),
        ("Non-pico (203) &\nAarhus6 (6)", 1.35),
        ("Prok. RNA viruses\n(5 RefSeq fams)", 0.55),
        ("Euk. RNA viruses\n(5 RefSeq fams)", -0.2),
    ]
    rng = np.random.default_rng(7)

    # Archaea & Bacteria strips + median vertical ticks
    for vals, y0, col in [(arch_vals, 6.4, PALETTE["vermilion"]), (bact_vals, 5.4, PALETTE["teal"])]:
        arr = np.array(vals)
        q25, med, q75 = np.percentile(arr, [25, 50, 75])
        ax.plot([q25, q75], [y0, y0], color=col, linewidth=4.0, alpha=0.35, zorder=2)
        ax.plot([med, med], [y0 - 0.28, y0 + 0.28], color=PALETTE["ink"], linewidth=2.0, zorder=5)
        jit = rng.uniform(-0.18, 0.18, size=len(arr))
        ax.scatter(arr, y0 + jit, s=26, facecolor=col, edgecolor=PALETTE["paper"], linewidth=0.35, alpha=0.80, zorder=3)

    # Highlight SOKP01 and Thermotogota overlap
    ax.scatter([named_pts["SOKP01"]], [6.4], s=85, marker="D", facecolor=PALETTE["vermilion_dark"], edgecolor=PALETTE["ink"], linewidth=0.9, zorder=6)
    ax.annotate(
        f"SOKP01 ({named_pts['SOKP01']:.3f})",
        xy=(named_pts["SOKP01"], 6.4),
        xytext=(0.56, 6.82),
        fontsize=9.0,
        fontweight="bold",
        color=PALETTE["vermilion_dark"],
        va="center",
        ha="left",
        arrowprops=dict(arrowstyle="-", color=PALETTE["vermilion_dark"], lw=0.8, shrinkB=5),
    )

    thermo_vals = [named_pts["Kosmotogaceae"], named_pts["Mesoaciditogaceae"], named_pts["Thermotogaceae"]]
    ax.scatter(thermo_vals, [5.4, 5.4, 5.4], s=68, marker="s", facecolor=PALETTE["indigo"], edgecolor=PALETTE["ink"], linewidth=0.8, zorder=6)
    ax.annotate(
        "Thermotogota\n(0.295-0.460)",
        xy=(named_pts["Thermotogaceae"], 5.4),
        xytext=(0.58, 5.65),
        fontsize=9.0,
        color=PALETTE["indigo_dark"],
        va="center",
        ha="left",
        arrowprops=dict(arrowstyle="-", color=PALETTE["indigo_dark"], lw=0.8, shrinkB=5),
    )

    # Divider between cellular families and viruses
    ax.axhline(4.78, color=PALETTE["rule"], linestyle="--", linewidth=0.85, zorder=1)

    # Lineage 1 CI + point estimates across start definitions matching README (0.313, 0.365, 0.456, 0.568)
    ax.plot([l1_ci_lo, l1_ci_hi], [4.1, 4.1], color=PALETTE["vermilion_light"], linewidth=4.5, solid_capstyle="round", zorder=2)
    ax.plot([l1_5p, l1_all], [4.1, 4.1], color=PALETTE["vermilion"], linewidth=2.5, zorder=3)
    ax.scatter([l1_5p, l1_comp_all, l1_plus, l1_all], [4.1, 4.1, 4.1, 4.1], s=58, facecolor=PALETTE["vermilion"], edgecolor=PALETTE["ink"], linewidth=0.8, zorder=5)
    ax.text(0.58, 3.74, f"{l1_5p:.3f}-{l1_all:.3f} (95% CI {l1_ci_lo:.2f}-1.00)", fontsize=9.0, color=PALETTE["vermilion_dark"], ha="center", va="top")

    # Exhaustive 19-run Durnavirales rows
    ax.plot([durna_all_atg, durna_all_5c], [3.05, 3.05], color=PALETTE["indigo"], linewidth=2.0, zorder=3)
    ax.scatter([durna_all_atg], [3.05], s=54, marker="o", facecolor=PALETTE["paper"], edgecolor=PALETTE["indigo_dark"], linewidth=1.4, zorder=4)
    ax.scatter([durna_all_5c], [3.05], s=66, marker="D", facecolor=PALETTE["indigo"], edgecolor=PALETTE["ink"], linewidth=0.8, zorder=5)
    ax.text(durna_all_5c + 0.045, 3.05, f"{durna_all_5c:.3f} (RdRp ATG: {durna_all_atg:.3f})", fontsize=9.0, color=PALETTE["indigo_dark"], va="center", ha="left")

    ax.scatter([durna_pico_5c], [2.2], s=64, marker="s", facecolor=PALETTE["indigo"], edgecolor=PALETTE["ink"], linewidth=0.8, zorder=5)
    ax.text(durna_pico_5c + 0.045, 2.2, f"{durna_pico_5c:.3f} (bacterial SD dominant)", fontsize=9.0, color=PALETTE["indigo_dark"], va="center", ha="left")

    ax.scatter([durna_nonpico_5c, durna_aarhus6_5c], [1.35, 1.35], s=66, marker="D", facecolor=PALETTE["indigo_light"], edgecolor=PALETTE["ink"], linewidth=0.8, zorder=5)
    ax.text(0.05, 1.35, "0.000 (both 203 non-pico & 6 Aarhus)", fontsize=9.0, color=PALETTE["indigo_dark"], va="center", ha="left")

    # RefSeq prok and euk RNA viruses
    ax.scatter(prok_vir_vals, [0.55 + j for j in rng.uniform(-0.09, 0.09, len(prok_vir_vals))], s=42, facecolor=PALETTE["teal"], edgecolor=PALETTE["ink"], linewidth=0.6, zorder=4)
    ax.text(0.11, 0.55, "0.000-0.069", fontsize=9.0, color=PALETTE["ink2"], va="center", ha="left")
    ax.scatter(euk_vir_vals, [-0.2 + j for j in rng.uniform(-0.07, 0.07, len(euk_vir_vals))], s=42, facecolor=PALETTE["slate"], edgecolor=PALETTE["ink"], linewidth=0.6, zorder=4)
    ax.text(0.05, -0.2, "0.000 (2 defined; 3 with 0% raw SD)", fontsize=9.0, color=PALETTE["ink2"], va="center", ha="left")

    ax.set_yticks([y for _, y in y_rows])
    ax.set_yticklabels([lbl for lbl, _ in y_rows], fontsize=9.0)
    ax.set_xlim(-0.04, 1.04)
    ax.set_ylim(-0.68, 7.18)
    ax.set_xlabel("GGTGA share of excess SD motifs (dinucleotide shuffle)")
    style_axes(ax, grid_axis="x")
    ds_dinuc = p3["task2_rbs_family_benchmark"]["domain_separation"]["median_share_dinuc_2mot"]
    set_panel_header(
        ax,
        "b",
        "GGTGA share across 67 families and 19-run virome",
        f"Archaea {ds_dinuc['arch_median']:.3f} vs Bacteria {ds_dinuc['bact_median']:.3f} (AUC = {ds_dinuc['roc_auc_arch_vs_bact']:.3f}); no Durnavirales clade reaches 0.72",
        label_x=-0.34,
    )

    # --- Panel (c): Mirrored-frame null-control artifact (top: AUC collapse; bottom: Durnavirales flip) ---
    ax = ax_c_top
    ds = p3["task2_rbs_family_benchmark"]["domain_separation"]
    null_specs = [
        ("Internal coding (2-mot)", ds["median_share_internal_2mot"]["roc_auc_arch_vs_bact"], PALETTE["teal"], ""),
        ("Raw share (2-mot)", ds["median_share_raw_2mot"]["roc_auc_arch_vs_bact"], PALETTE["teal"], ""),
        ("Dinuc. shuffle (2-mot)", ds["median_share_dinuc_2mot"]["roc_auc_arch_vs_bact"], PALETTE["indigo"], ""),
        ("Rev. comp. (2-mot)", ds["median_share_rc_2mot"]["roc_auc_arch_vs_bact"], PALETTE["teal"], ""),
        ("Dinuc. shuffle (4-mot)", ds["median_share_dinuc_4motA"]["roc_auc_arch_vs_bact"], PALETTE["indigo"], ""),
        ("Mirrored (2-mot)", ds["median_share_rev_2mot"]["roc_auc_arch_vs_bact"], PALETTE["vermilion"], "13 bact. = 1.0"),
        ("Mirrored (4-mot)", ds["median_share_rev_4motA"]["roc_auc_arch_vs_bact"], PALETTE["vermilion_dark"], "collapse"),
    ]
    y_c = np.arange(len(null_specs))[::-1]
    aucs = [x[1] for x in null_specs]
    cols_c = [x[2] for x in null_specs]

    ax.axvline(0.5, color=PALETTE["charcoal"], linestyle="--", linewidth=1.0, zorder=1)
    ax.barh(y_c, aucs, height=0.62, color=cols_c, edgecolor=PALETTE["ink"], linewidth=0.55, zorder=3)
    for yi, (_, auc, _, note) in zip(y_c, null_specs):
        lbl_txt = f"{auc:.3f}" if not note else f"{auc:.3f} ({note})"
        ax.text(
            auc + 0.015,
            yi,
            lbl_txt,
            va="center",
            ha="left",
            fontsize=9.0,
            fontweight="bold" if note else "normal",
            color=PALETTE["vermilion_dark"] if note else PALETTE["ink"],
        )
    ax.set_yticks(y_c)
    ax.set_yticklabels([x[0] for x in null_specs], fontsize=9.0)
    ax.set_xlim(0.35, 1.24)
    ax.set_xticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel("Archaea vs Bacteria ROC AUC", fontsize=9.5)
    style_axes(ax, grid_axis="x")
    panel_label(ax, "c", x=-0.34, y=1.18)
    ax.set_title("Mirrored-frame null-control artifact", loc="left", fontsize=11.0, fontweight="bold", color=PALETTE["ink"], pad=19)
    ax.text(
        0.0,
        1.04,
        "GGAG/GAGG mirroring collapses AUC and flips viral GGTGA share to 1.000",
        transform=ax.transAxes,
        fontsize=9.0,
        color=PALETTE["ink2"],
        va="bottom",
        ha="left",
    )

    # Bottom mini-axis of Panel (c): viral GGTGA share flip (dinuc shuffle -> mirrored w[::-1])
    ax = ax_c_bot
    flip_rows = [
        ("All Durna. 391\n(5'-comp. / ATG)", durna_all_5c, durna_all_atg, durna_all_rev),
        ("Picobirna. 188\n(5'-comp. / ATG)", durna_pico_5c, durna_pico_atg, durna_pico_rev),
    ]
    y_f = np.array([1.0, 0.0])
    for yi, (_, sh_5c, sh_atg, sh_rev) in zip(y_f, flip_rows):
        ax.annotate(
            "",
            xy=(sh_rev - 0.03, yi),
            xytext=(sh_5c + 0.025, yi),
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["vermilion"], lw=1.8, mutation_scale=12),
            zorder=2,
        )
        ax.scatter([sh_atg], [yi], s=48, marker="o", facecolor=PALETTE["paper"], edgecolor=PALETTE["indigo_dark"], linewidth=1.35, zorder=4)
        ax.scatter([sh_5c], [yi], s=62, marker="o", facecolor=PALETTE["indigo"], edgecolor=PALETTE["ink"], linewidth=0.75, zorder=5)
        ax.scatter([sh_rev], [yi], s=68, marker="D", facecolor=PALETTE["vermilion_dark"], edgecolor=PALETTE["ink"], linewidth=0.75, zorder=5)
        ax.text(
            0.55,
            yi + 0.24,
            f"{sh_5c:.3f} (ATG {sh_atg:.3f}) -> {sh_rev:.3f}",
            ha="center",
            va="bottom",
            fontsize=9.0,
            fontweight="bold",
            color=PALETTE["vermilion_dark"],
        )

    ax.set_yticks(y_f)
    ax.set_yticklabels([r[0] for r in flip_rows], fontsize=9.0)
    ax.set_xlim(-0.04, 1.08)
    ax.set_ylim(-0.45, 1.65)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Viral GGTGA share: dinucleotide shuffle (circle) vs mirrored (diamond)", fontsize=9.2)
    style_axes(ax, grid_axis="x")

    # --- Panel (d): GC3-controlled partial RSCU correlation ranking (Lineage 1) ---
    ax = ax_d
    top12 = p3["tasks3_4_viral_rbs_and_codons"]["Lineage1"]["host_fit_rankings"]["top12_rscu_gc3_controlled"]
    scr = p3["tasks3_4_viral_rbs_and_codons"]["Lineage1"]["stop_codon_recoding"]
    alt_medians = [v["median_ext_ratio_vs_std"] for k, v in scr.items() if k != "std_table11"]

    def clean_taxon(t: str) -> str:
        if t.startswith("f__"):
            return t[3:]
        if t.startswith("euk__"):
            return t[5:].replace("Saccharomyces_", "S. ")
        return t

    y_d = np.arange(len(top12))[::-1]
    for yi, row in zip(y_d, top12):
        dom = row["domain"]
        r_val = row["partial_r_gc3"]
        is_sok = row["taxon"] == "f__SOKP01"
        if is_sok:
            col = PALETTE["vermilion_dark"]
        elif dom == "Archaea":
            col = PALETTE["vermilion"]
        elif dom == "Bacteria":
            col = PALETTE["teal"]
        else:
            col = PALETTE["indigo"]

        ax.plot([0.55, r_val], [yi, yi], color=col, linewidth=2.6 if is_sok else 1.8, zorder=2)
        ax.scatter(
            [r_val],
            [yi],
            s=85 if is_sok else 55,
            marker="D" if is_sok else "o",
            facecolor=col,
            edgecolor=PALETTE["ink"],
            linewidth=0.8,
            zorder=4,
        )
        ax.text(
            r_val + 0.008,
            yi,
            f"{r_val:.3f}",
            va="center",
            ha="left",
            fontsize=9.0,
            fontweight="bold" if is_sok else "normal",
            color=col if is_sok else PALETTE["ink"],
        )

    ax.set_yticks(y_d)
    ax.set_yticklabels([f"#{row['rank']} {clean_taxon(row['taxon'])}" for row in top12], fontsize=9.0)
    ax.set_xlim(0.55, 0.915)
    ax.set_xlabel("GC3-controlled partial Pearson r (RSCU)")
    style_axes(ax, grid_axis="x")

    leg_d = [
        Line2D([0], [0], marker="D", color="none", markerfacecolor=PALETTE["vermilion_dark"], markeredgecolor=PALETTE["ink"], markersize=6.5, label="SOKP01 (#1)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["vermilion"], markeredgecolor=PALETTE["ink"], markersize=6.5, label="Archaea"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["teal"], markeredgecolor=PALETTE["ink"], markersize=6.5, label="Bacteria"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["indigo"], markeredgecolor=PALETTE["ink"], markersize=6.5, label="Eukaryota"),
    ]
    ax.legend(handles=leg_d, loc="lower right", frameon=False, fontsize=9.0, handletextpad=0.3)
    set_panel_header(
        ax,
        "d",
        "Lineage 1 codon-usage ranking across 82 taxa",
        f"SOKP01 #1 (r = +0.848); stop-recoding null: {min(alt_medians):.3f}-{max(alt_medians):.3f}x across 5 alt tables",
        label_x=-0.34,
    )

    return save_figure(fig, str(FIGURES_DIR / "fig3_translation_rbs_and_codons"), dpi=300, min_pt=9.0)


# =============================================================================
# FIGURE 4: Depth confounding, 19-run abundance, spacer controls, Follow-ups #1/#2
# =============================================================================
def make_fig4(p4: dict) -> tuple[str, str]:
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.0))
    fig.subplots_adjust(left=0.19, right=0.97, top=0.90, bottom=0.08, hspace=0.48, wspace=0.38)

    # --- Panel (a): Aarhus Bay depth-core profile (Core 2 & Core 3, 5-35 cmbs) ---
    ax = axes[0, 0]
    depth_rows = load_tsv("p4_aarhus_depth_profile.tsv")
    c2 = sorted([r for r in depth_rows if r["core"] == "Core2"], key=lambda r: float(r["depth_cmbs"]))
    c3 = sorted([r for r in depth_rows if r["core"] == "Core3"], key=lambda r: float(r["depth_cmbs"]))

    d2 = [float(r["depth_cmbs"]) for r in c2]
    d3 = [float(r["depth_cmbs"]) for r in c3]
    l1_c2 = [float(r["L1_u25_d3"]) / 1000.0 for r in c2]
    l1_c3 = [float(r["L1_u25_d3"]) / 1000.0 for r in c3]
    l2_c2 = [float(r["L2a8_u25_d3"]) / 1000.0 for r in c2]
    l2_c3 = [float(r["L2a8_u25_d3"]) / 1000.0 for r in c3]

    ax.plot(d2, l1_c2, color=PALETTE["vermilion"], linestyle="-", marker="o", markersize=6.5, linewidth=2.0, markeredgecolor=PALETTE["ink"], markeredgewidth=0.6, label="Lineage 1 (Core 2)")
    ax.plot(d3, l1_c3, color=PALETTE["vermilion_dark"], linestyle="--", marker="s", markersize=6.5, linewidth=2.0, markeredgecolor=PALETTE["ink"], markeredgewidth=0.6, label="Lineage 1 (Core 3)")
    ax.plot(d2, l2_c2, color=PALETTE["indigo"], linestyle="-", marker="o", markersize=6.0, linewidth=1.8, markeredgecolor=PALETTE["ink"], markeredgewidth=0.6, label="Aarhus Durna. (Core 2)")
    ax.plot(d3, l2_c3, color=PALETTE["indigo_light"], linestyle="--", marker="s", markersize=6.0, linewidth=1.8, markeredgecolor=PALETTE["ink"], markeredgewidth=0.6, label="Aarhus Durna. (Core 3)")

    # Highlight Core 3 25 cmbs (SRR26215708: SOKP01 16S = 0.0%, L1 = 11.18k)
    r_25 = [r for r in c3 if float(r["depth_cmbs"]) == 25.0][0]
    y_25 = float(r_25["L1_u25_d3"]) / 1000.0
    ax.scatter([25.0], [y_25], s=170, facecolor="none", edgecolor=PALETTE["ink"], linewidth=1.6, zorder=6)
    ax.annotate(
        "Core 3 25 cmbs\n(SOKP01 16S = 0.0%)",
        xy=(25.0, y_25),
        xytext=(10.5, 11.7),
        fontsize=9.0,
        fontweight="bold",
        color=PALETTE["ink"],
        va="center",
        ha="left",
        arrowprops=dict(arrowstyle="-", color=PALETTE["ink"], lw=0.9, shrinkB=7),
    )

    ax.set_xticks([5, 10, 15, 20, 25, 30, 35])
    ax.set_xlim(3, 37)
    ax.set_ylim(-0.6, 16.8)
    ax.set_xlabel("Sediment depth (cm below seafloor)")
    ax.set_ylabel("Unique viral 25-mers (thousands)")
    ax.legend(loc="upper left", ncol=2, frameon=False, fontsize=9.0, columnspacing=1.0, handlelength=1.8)
    style_axes(ax, grid_axis="both")
    ec = p4["ecology_habitat_confounding"]
    l1_dep = ec["aarhus_core_depth_correlations"]["combined_n14"]["L1_u25_d3"]
    l1_part = ec["aarhus_n14_spearman_and_partial_depth"]["L1_u25_d3"]["SOKP01_pct95"]
    set_panel_header(
        ax,
        "a",
        "Aarhus Bay sediment depth profiles (Cores 2 and 3)",
        f"L1 vs depth: rho = +{fmt_half_up(l1_dep['rho'], 3)} (p = {l1_dep['p']:.2e}); depth-controlled SOKP01 partial rho = {l1_part['partial_depth_rho']:.3f}",
        label_x=-0.20,
    )

    # --- Panel (b): 19 pinned runs + Core3 25 cmbs viral load vs SOKP01 16S abundance ---
    ax = axes[0, 1]
    runs19 = load_tsv("p4_19runs_community_profile.tsv")
    x19 = np.array([float(r["SOKP01_pct95"]) for r in runs19])
    y19_l1 = np.log10(np.array([float(r["L1_u25_d3"]) for r in runs19]) + 1.0)
    y19_l2 = np.log10(np.array([float(r["L2_u25_d3"]) for r in runs19]) + 1.0)

    ax.scatter(x19, y19_l1, s=62, marker="o", facecolor=PALETTE["vermilion"], edgecolor=PALETTE["ink"], linewidth=0.75, alpha=0.9, zorder=4, label="Lineage 1 (19 pinned runs)")
    ax.scatter(x19, y19_l2, s=55, marker="^", facecolor=PALETTE["indigo"], edgecolor=PALETTE["ink"], linewidth=0.7, alpha=0.82, zorder=3, label="Durnavirales (19 pinned runs)")

    # Add Core3 25 cmbs (SRR26215708) from Aarhus depth series as open square comparator
    ax.scatter([0.0], [math.log10(float(r_25["L1_u25_d3"]) + 1.0)], s=82, marker="s", facecolor=PALETTE["paper"], edgecolor=PALETTE["vermilion_dark"], linewidth=1.6, zorder=5, label="Aarhus Core 3 25 cmbs (L1)")

    # Vertical guide at SOKP01 = 0%
    ax.axvline(0.0, color=PALETTE["gray_mid"], linestyle=":", linewidth=1.0, zorder=1)

    by_run = {r["run_accession"]: r for r in runs19}
    callouts = [
        ("SRR11829260", "L1_u25_d3", "Salt marsh SRR11829260", (2.6, 5.10), "left"),
        ("DRR851383", "L1_u25_d3", "Mudflat DRR851383\n(0% SOKP01)", (1.15, 2.55), "left"),
        ("SRR7004411", "L1_u25_d3", "Peat soil SRR7004411\n(0% SOKP01)", (1.25, 0.55), "left"),
        ("SRR12659085", "L1_u25_d3", "Texas SRR12659085\n(6.1% SOKP01, 39 L1)", (6.2, 2.55), "center"),
    ]
    for acc, col_k, lbl, xy_t, ha in callouts:
        r = by_run[acc]
        px = float(r["SOKP01_pct95"])
        py = math.log10(float(r[col_k]) + 1.0)
        ax.annotate(
            lbl,
            xy=(px, py),
            xytext=xy_t,
            fontsize=9.0,
            color=PALETTE["ink"],
            ha=ha,
            va="center",
            arrowprops=dict(arrowstyle="-", color=PALETTE["ink3"], lw=0.8, shrinkB=5),
        )

    ax.annotate(
        "Core 3 25 cmbs\n(0% SOKP01)",
        xy=(0.0, math.log10(float(r_25["L1_u25_d3"]) + 1.0)),
        xytext=(3.2, 4.55),
        fontsize=9.0,
        color=PALETTE["vermilion_dark"],
        ha="left",
        va="center",
        arrowprops=dict(arrowstyle="-", color=PALETTE["vermilion_dark"], lw=0.8, shrinkB=5),
    )

    ax.set_xlim(-0.55, 9.0)
    ax.set_ylim(-0.3, 5.45)
    ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.set_yticklabels(["0", "10", "100", "1k", "10k", "100k"])
    ax.set_xlabel("SOKP01 16S rRNA abundance (%)")
    ax.set_ylabel("Unique viral 25-mers (log scale)")
    ax.legend(loc="lower right", frameon=False, fontsize=9.0, handletextpad=0.35)
    style_axes(ax, grid_axis="both")
    p19_l1 = ec["pinned_n19_spearman"]["L1_u25_d3"]["SOKP01_pct95"]
    p19_l2 = ec["pinned_n19_spearman"]["L2_u25_d3"]["SOKP01_pct95"]
    set_panel_header(
        ax,
        "b",
        "Viral load vs SOKP01 abundance (19 pinned runs)",
        f"L1 rho = +{p19_l1['rho']:.3f} (p = {p19_l1['p']:.3f}); Durna. rho = +{p19_l2['rho']:.3f} (p = {p19_l2['p']:.2f})",
        label_x=-0.18,
    )

    # --- Panel (c): Competing-host CRISPR spacer density across 10 sediment clades ---
    ax = axes[1, 0]
    sp_rows = load_tsv("p4_competing_spacer_controls.tsv")
    sp_rows.sort(key=lambda r: float(r["spacers_per_mb"]))
    y_c = np.arange(len(sp_rows))
    dens = [float(r["spacers_per_mb"]) for r in sp_rows]

    def clean_clade(c: str) -> str:
        mapping = {
            "f__SOKP01": "SOKP01 (n=196)",
            "Lokiarchaeia_nonSOKP01": "Other Lokiarchaeia (n=26)",
            "Bathyarchaeia": "Bathyarchaeia (n=60)",
            "Thorarchaeia": "Thorarchaeia (n=87)",
            "Dehalococcoidia": "Dehalococcoidia (n=60)",
            "Desulfobacterota": "Desulfobacterota (n=60)",
            "Heimdallarchaeia": "Heimdallarchaeia (n=83)",
            "Methanomicrobia": "Methanomicrobia (n=60)",
            "Odinarchaeia": "Odinarchaeia (n=7)",
            "Kosmotogaceae": "Kosmotogaceae (n=25)",
        }
        return mapping.get(c, c)

    cols_c = []
    for r in sp_rows:
        if r["clade"] == "f__SOKP01":
            cols_c.append(PALETTE["vermilion"])
        elif r["clade"] == "Kosmotogaceae":
            cols_c.append(PALETTE["indigo"])
        else:
            cols_c.append(PALETTE["teal_light"])

    ax.barh(y_c, dens, height=0.64, color=cols_c, edgecolor=PALETTE["ink"], linewidth=0.6)
    for yi, r in zip(y_c, sp_rows):
        dval = float(r["spacers_per_mb"])
        p1h = int(r["p1_strict_nt_hits"])
        p2h = int(r["p2_strict_nt_hits"])
        if r["clade"] == "f__SOKP01":
            lbl = f"{dval:.2f}  ({p1h} P1, {p2h} P2 strict hits)"
            ax.text(dval + 0.45, yi, lbl, va="center", ha="left", fontsize=9.0, fontweight="bold", color=PALETTE["vermilion_dark"])
        elif r["clade"] == "Kosmotogaceae":
            lbl = f"{dval:.2f}  (10.3x; 0 hits)"
            ax.text(dval + 0.45, yi, lbl, va="center", ha="left", fontsize=9.0, fontweight="bold", color=PALETTE["indigo_dark"])
        else:
            ax.text(dval + 0.45, yi, f"{dval:.2f}", va="center", ha="left", fontsize=9.0, color=PALETTE["ink2"])

    ax.set_yticks(y_c)
    ax.set_yticklabels([clean_clade(r["clade"]) for r in sp_rows], fontsize=9.0)
    ax.set_xlim(0, 32.5)
    ax.set_xlabel("CRISPR spacers per Mb genome")
    style_axes(ax, grid_axis="x")
    cc = p4["competing_host_crispr_controls"]
    dom = cc["gtdb_lokiarchaeia_species_rep_dominance"]
    p1_ctrl = cc["p1_matched_14_contigs"]
    set_panel_header(
        ax,
        "c",
        "Competing-host CRISPR spacer density (664 genomes)",
        f"SOKP01 = {dom['pct']:.1f}% of Loki species reps; {p1_ctrl['strict_real']}/1,554 vs 0/9,436 P1 hits (p = {p1_ctrl['strict_fisher_sokp01_vs_competing_p']:.1e})",
        label_x=-0.34,
    )

    # --- Panel (d): Follow-up #1 (Argonaute) & Follow-up #2 (Protrusion toolkit) ---
    ax = axes[1, 1]
    pf = p4["followup1_argonaute_hrago1"]["pfam_summary_by_asgard_clade"]
    sok_pf = pf["f__SOKP01"]
    oth_pf = pf["Lokiarchaeia_nonSOKP01"]
    fish_hr = p4["followup1_argonaute_hrago1"]["fisher_hrago1_sokp01_vs_non_sokp01_loki"]

    rows_d = [
        ("HrAgo1-like (PAZ + Piwi)", sok_pf["PF02170"]["pct"], oth_pf["PF02170"]["pct"], f"0/196 vs 2/26 (p = {fish_hr['p_value']:.3f})"),
        ("Any Piwi (PF02171)", sok_pf["PF02171"]["pct"], oth_pf["PF02171"]["pct"], "16/196 (PAZ-less) vs 2/26 (PAZ+ HrAgo1)"),
        ("Lokiactin (PF00022)", sok_pf["PF00022"]["pct"], oth_pf["PF00022"]["pct"], ""),
        ("Asgard profilin (homolog)", sok_pf["Asgard_Profilin_diamond_1e4"]["pct"], oth_pf["Asgard_Profilin_diamond_1e4"]["pct"], ""),
        ("Gelsolin (PF00626)", sok_pf["PF00626"]["pct"], oth_pf["PF00626"]["pct"], ""),
        ("ESCRT-III / Snf7 (PF03357)", sok_pf["PF03357"]["pct"], oth_pf["PF03357"]["pct"], ""),
        ("Vps4 ATPase (homolog)", sok_pf["Ossiferum_Vps4_diamond_1e4"]["pct"], oth_pf["Ossiferum_Vps4_diamond_1e4"]["pct"], ""),
    ]

    # Put small gap between Follow-up #1 (top 2) and Follow-up #2 (bottom 5)
    y_d = np.array([6.7, 5.7, 4.0, 3.0, 2.0, 1.0, 0.0])
    h_d = 0.36
    s_vals = [r[1] for r in rows_d]
    o_vals = [r[2] for r in rows_d]

    ax.barh(y_d + h_d / 2, s_vals, height=h_d, color=PALETTE["vermilion"], edgecolor=PALETTE["ink"], linewidth=0.6, label="SOKP01 (n = 196)")
    ax.barh(y_d - h_d / 2, o_vals, height=h_d, color=PALETTE["teal"], edgecolor=PALETTE["ink"], linewidth=0.6, label="Other Lokiarchaeia (n = 26)")
    ax.axhline(4.85, color=PALETTE["rule"], linestyle="--", linewidth=0.95, zorder=1)
    ax.text(112.0, 5.00, "Follow-up #1: Argonaute", fontsize=9.0, color=PALETTE["ink2"], ha="right", va="bottom", style="italic")
    ax.text(112.0, 4.68, "Follow-up #2: Protrusion / ESCRT", fontsize=9.0, color=PALETTE["ink2"], ha="right", va="top", style="italic")

    for yi, (_, sv, ov, note) in zip(y_d, rows_d):
        if note:
            ax.text(
                max(sv, ov) + 2.2,
                yi,
                note,
                va="center",
                ha="left",
                fontsize=9.0,
                fontweight="bold" if "p =" in note else "normal",
                color=PALETTE["vermilion_dark"] if "p =" in note else PALETTE["ink2"],
            )

    ax.set_yticks(y_d)
    ax.set_yticklabels([r[0] for r in rows_d], fontsize=9.0)
    ax.set_xlim(0, 114)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_ylim(-0.6, 7.65)
    ax.set_xlabel("Genomes encoding domain or homolog (%)")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.02), frameon=False, fontsize=9.0)
    style_axes(ax, grid_axis="x")
    set_panel_header(
        ax,
        "d",
        "Follow-up #1 (Argonaute) and #2 (protrusion toolkit)",
        "HrAgo1 absent in SOKP01 (0/196 vs 2/26); actin/ESCRT toolkit intact (98-100%)",
        label_x=-0.34,
    )

    return save_figure(fig, str(FIGURES_DIR / "fig4_habitat_controls_and_followups"), dpi=300, min_pt=9.0)


# =============================================================================
# FIGURE 5: Orthornavirae saturation, pHMM/FLDS sister clade, and AF3 QC
# =============================================================================
def make_fig5(p5: dict, p6: dict, p7: dict) -> tuple[str, str]:
    fig = plt.figure(figsize=(14.0, 9.7))
    gs = fig.add_gridspec(2, 2, left=0.18, right=0.98, top=0.90, bottom=0.07, hspace=0.46, wspace=0.50)
    ax_a = fig.add_subplot(gs[0, 0])
    gs_b = gs[0, 1].subgridspec(2, 1, height_ratios=[1.22, 1.12], hspace=0.72)
    ax_b_top = fig.add_subplot(gs_b[0])
    ax_b_bot = fig.add_subplot(gs_b[1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # --- Panel (a): 5-phylum Orthornavirae AU topology unidentifiability (Pillar 5) ---
    ax = ax_a
    au_rows = load_tsv("p5_au_topology_tests.tsv")
    n_au_total = len(au_rows)
    n_au_not_rej = sum(1 for r in au_rows if r["rejected_au_p_lt_005"] == "False")
    p_au_all = [float(r["p_AU"]) for r in au_rows]

    topo_specs = [
        ("T0_unconstrained", "Unconstrained ML (T0)"),
        ("T1_sister_Durnavirales", "Sister to Durnavirales"),
        ("T2_sister_Pisuviricota", "Sister to Pisuviricota"),
        ("T3_sister_Duplornaviricota", "Sister to Duplornaviricota"),
        ("T4_sister_Lenarviricota", "Sister to Lenarviricota"),
        ("T5_sister_Kitrinoviricota", "Sister to Kitrinoviricota"),
        ("T6_sister_Negarnaviricota", "Sister to Negarnaviricota"),
        ("T7_sister_Cystoviridae", "Sister to Cystoviridae (phage)"),
        ("T8_basal", "Basal to euk. / Orthornavirae"),
    ]
    suite_specs = [
        ("trim50_free_bestfit", "trim50 Q.PFAM", PALETTE["vermilion"], "o", -0.21),
        ("trim50_free_secondary", "trim50 LG", PALETTE["indigo"], "s", -0.07),
        ("trim70_free_bestfit", "trim70 Q.PFAM", PALETTE["teal"], "^", 0.07),
        ("rt_trim50_free_bestfit", "RT-rooted Q.PFAM", PALETTE["charcoal"], "D", 0.21),
    ]

    p_map: dict[tuple[str, str], float] = {}
    for r in au_rows:
        tid = r["topology_id"]
        if tid.startswith("T8_"):
            tid = "T8_basal"
        p_map[(r["suite"], tid)] = float(r["p_AU"])

    y_a = np.arange(len(topo_specs))[::-1]
    ax.axvspan(0.0, 0.05, color=PALETTE["vermilion_wash"], zorder=0)
    ax.axvline(0.05, color=PALETTE["vermilion_dark"], linestyle="--", linewidth=1.2, zorder=1)
    ax.text(
        0.072,
        7.85,
        "p-AU = 0.05\n(reject)",
        fontsize=9.0,
        color=PALETTE["vermilion_dark"],
        ha="left",
        va="center",
        path_effects=HALO,
    )

    for yi, (tid, _) in zip(y_a, topo_specs):
        vals = [p_map[(sk, tid)] for sk, _, _, _, _ in suite_specs]
        ax.plot([min(vals), max(vals)], [yi, yi], color=PALETTE["gray_mid"], linewidth=1.8, zorder=2)

    for sk, slbl, scol, smk, dy in suite_specs:
        xs = [p_map[(sk, tid)] for tid, _ in topo_specs]
        ax.scatter(
            xs,
            y_a + dy,
            s=42,
            marker=smk,
            facecolor=scol,
            edgecolor=PALETTE["ink"],
            linewidth=0.55,
            label=slbl,
            zorder=4,
        )

    ax.set_yticks(y_a)
    ax.set_yticklabels([lbl for _, lbl in topo_specs], fontsize=9.0)
    ax.set_xlim(0.0, 0.86)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax.set_ylim(-0.65, len(topo_specs) - 0.35)
    ax.set_xlabel("Approximately Unbiased (AU) topology test p-value")
    ax.legend(loc="lower right", frameon=False, fontsize=9.0, handletextpad=0.35, labelspacing=0.32)
    style_axes(ax, grid_axis="x")

    sat_pct = p5["ml_trees_and_saturation"]["trim50"]["diagnostics"]["pct_all_pairs_ge_5_0_wolf"]
    chi2_fail = p5["key_findings"]["trim50_chi2_pct_failed"]
    set_panel_header(
        ax,
        "a",
        "Five-phylum Orthornavirae AU topology tests",
        f"{n_au_not_rej}/{n_au_total} not rejected ({min(p_au_all):.3f}-{max(p_au_all):.3f}); {sat_pct:.1f}% >= 5 subs/site, {chi2_fail:.1f}% chi2 fail",
        label_x=-0.36,
    )

    # --- Panel (b) top: Specialized RdRp pHMM specificity (Pillar 6) ---
    ax = ax_b_top
    p6_rows = load_tsv("p6_rdrp_authenticity_summary.tsv")
    ord_bc = p6["specialized_rdrp_phmms"]["ordered_motif_BC_verification"]
    n_l1_bc_pass = sum(
        1 for db_k in ("palm_annot_motifs", "rdrp_scan", "olendraite77")
        for rec in ord_bc[db_k]
        if rec["target"].startswith("L1_RDRP_") or rec["query"].startswith("L1_RDRP_")
        if rec["ordered_B_before_C"]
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
        ("Shuffled decoys (17)", "NEG_SHUF", False),
    ]
    y_bt = np.arange(len(cls_specs))[::-1]
    h_bt = 0.36
    cal_pcts, neo_pcts, bt_notes = [], [], []
    for lbl, gkey, excl in cls_specs:
        n, cal, neo_raw, neo_bonf = group_rates(gkey, exclude_hiv_rt=excl)
        cal_pcts.append(100.0 * cal / n)
        neo_pcts.append(100.0 * neo_raw / n)
        if gkey == "L1_RdRp":
            bt_notes.append(f"{cal}/{n} ({n_l1_bc_pass}/{n_l1_bc_tot} B->C) | {neo_raw}/{n} ({neo_bonf}/{n} E_eff)")
        elif gkey == "POS_CTRL":
            bt_notes.append(f"{cal}/{n} | {neo_raw}/{n}")
        else:
            bt_notes.append(f"{cal}/{n} | {neo_raw}/{n} raw")

    ax.barh(
        y_bt + h_bt / 2,
        cal_pcts,
        height=h_bt,
        color=PALETTE["teal"],
        edgecolor=PALETTE["ink"],
        linewidth=0.55,
        label="Calibrated pHMMs (ordered B->C)",
    )
    ax.barh(
        y_bt - h_bt / 2,
        neo_pcts,
        height=h_bt,
        color=PALETTE["vermilion_light"],
        edgecolor=PALETTE["ink"],
        linewidth=0.55,
        label="NeoRdRp2 raw (uncalibrated)",
    )
    for yi, cp, npct, note in zip(y_bt, cal_pcts, neo_pcts, bt_notes):
        ax.text(
            max(cp, npct) + 2.2,
            yi,
            note,
            va="center",
            ha="left",
            fontsize=9.0,
            color=PALETTE["vermilion_dark"] if "B->C" in note else PALETTE["ink2"],
            fontweight="bold" if "B->C" in note else "normal",
        )
    ax.set_yticks(y_bt)
    ax.set_yticklabels([c[0] for c in cls_specs], fontsize=9.0)
    ax.set_xlim(0, 152)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Sequences hit at E <= 0.01 (%)", fontsize=9.2)
    ax.legend(loc="lower right", frameon=False, fontsize=9.0, handlelength=1.1)
    style_axes(ax, grid_axis="x")
    panel_label(ax, "b", x=-0.34, y=1.18)
    ax.set_title("Calibrated RdRp pHMMs and marine FLDS sister clade", loc="left", fontsize=11.0, fontweight="bold", color=PALETTE["ink"], pad=19)
    ax.text(
        0.0,
        1.04,
        "0/17 shuffled, 0/12 ORF1, 0/7 cellular hits; 17/17 L1 match PRJDB5090 sister",
        transform=ax.transAxes,
        fontsize=9.0,
        color=PALETTE["ink2"],
        va="bottom",
        ha="left",
    )

    # --- Panel (b) bottom: PRJDB5090 surface-seawater sister BDQA01000270 vs Lineage 1 RSCU ---
    ax = ax_b_bot
    prj = p6["prjdb5090_habitat_and_bdqa_translation_followup"]
    corr_map = prj["bdqa_vs_l1_rscu_and_composition"]["correlations_raw_and_gc3_partial"]
    ref_specs = [
        ("Arch_Prometheo_MKD1_GCF_008000775", "Asgard MK-D1"),
        ("Bact_SAR11_Pelagibacter_GCF_000012345", "SAR11 (marine bact.)"),
        ("Arch_Nitrosopumilus_GCF_000018465", "MGI Nitrosopumilus"),
        ("Euk_Thalassiosira_pseudo_GCF_000149405", "Diatom T. pseudonana"),
    ]
    l1_keys = ["L1a_SRR25689500_22760", "L1a_SRR11829260_46916", "L1b_SRR11829260_104685", "L1b_DRR851383_184289"]

    def get_partial_r(qkey: str, refkey: str) -> float:
        for row in corr_map[qkey]:
            if row["ref"] == refkey:
                return float(row["partial_rscu_gc3_r"])
        raise KeyError((qkey, refkey))

    y_bb = np.arange(len(ref_specs))[::-1]
    ax.axvline(0.0, ymax=0.78, color=PALETTE["charcoal"], linestyle="--", linewidth=1.0, zorder=1)
    for yi, (rkey, _) in zip(y_bb, ref_specs):
        l1_vals = [get_partial_r(lk, rkey) for lk in l1_keys]
        bdqa_val = get_partial_r("BDQA01000270_Jam_full_11", rkey)
        ax.plot([min(l1_vals), max(l1_vals)], [yi, yi], color=PALETTE["vermilion_light"], linewidth=3.2, solid_capstyle="round", zorder=2)
        ax.scatter(
            l1_vals,
            [yi] * len(l1_vals),
            s=40,
            marker="o",
            facecolor=PALETTE["vermilion"],
            edgecolor=PALETTE["ink"],
            linewidth=0.55,
            zorder=4,
            label="Lineage 1 (4 genomes)" if yi == y_bb[0] else None,
        )
        ax.scatter(
            [bdqa_val],
            [yi],
            s=66,
            marker="D",
            facecolor=PALETTE["teal_dark"],
            edgecolor=PALETTE["ink"],
            linewidth=0.75,
            zorder=5,
            label="BDQA01000270 (0 m FLDS)" if yi == y_bb[0] else None,
        )
        if rkey == "Arch_Prometheo_MKD1_GCF_008000775":
            ax.text(
                bdqa_val - 0.03,
                yi,
                f"{bdqa_val:+.3f}",
                va="center",
                ha="right",
                fontsize=9.0,
                fontweight="bold",
                color=PALETTE["teal_dark"],
            )

    jam_asg = prj["jam_rrna_and_fraction_audit"]["asgard_16s_hits_all_5_jam_runs"]
    jam_m = prj["jam_rrna_and_fraction_audit"]["total_jam_contigs_scanned"] / 1e6
    ax.set_yticks(y_bb)
    ax.set_yticklabels([lbl for _, lbl in ref_specs], fontsize=9.0)
    ax.set_xlim(-0.42, 0.88)
    ax.set_ylim(-0.55, 4.35)
    ax.set_xlabel("GC3-controlled partial RSCU r (viral vs host)", fontsize=9.2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.50, 1.03), ncol=2, frameon=False, fontsize=9.0, columnspacing=1.0, handletextpad=0.25)
    style_axes(ax, grid_axis="x")
    ax.text(
        0.0,
        1.04,
        f"PRJDB5090 0 m: {jam_asg} Asgard 16S ({jam_m:.2f}M contigs), <0.2 um filtrate, 0 GGTGA",
        transform=ax.transAxes,
        fontsize=9.0,
        color=PALETTE["ink2"],
        va="bottom",
        ha="left",
    )

    # --- Panel (c): Per-residue AF3 pLDDT profiles read directly from data/af3_models/*.cif (Pillar 7) ---
    ax = ax_c
    af3_dir = DATA_DIR / "af3_models"
    qc = p7["af3_models_qc_monttinen_2026"]

    trace_specs = [
        ("l1_22760_rdrp", "fold_l1_22760_rdrp_model_0.cif", "L1 22760 RdRp", PALETTE["indigo"], 1.25, 0.85, 3),
        ("l1_17168_rdrp", "fold_l1_17168_rdrp_model_0.cif", "L1 17168 RdRp", PALETTE["teal"], 1.25, 0.85, 3),
        ("l1_46916_rdrp", "fold_l1_46916_rdrp_model_0.cif", "L1 46916 RdRp", PALETTE["slate"], 1.25, 0.82, 2),
        ("l1_22760_orf1", "fold_l1_22760_orf1_model_0.cif", "L1 22760 ORF1", PALETTE["vermilion"], 1.85, 0.98, 5),
    ]

    ax.axvspan(566, 586, ymax=0.84, color=PALETTE["vermilion_wash"], zorder=0)
    ax.axhline(50.0, color=PALETTE["charcoal"], linestyle=":", linewidth=1.1, zorder=1)
    ax.axhline(70.0, color=PALETTE["teal_dark"], linestyle="--", linewidth=1.1, zorder=1)
    ax.text(312.0, 51.8, "pLDDT = 50 (unfolded)", fontsize=9.0, color=PALETTE["charcoal"], va="bottom", ha="left", path_effects=HALO)
    ax.text(8.0, 71.8, "pLDDT = 70 (Monttinen 2026)", fontsize=9.0, color=PALETTE["teal_dark"], va="bottom", ha="left", path_effects=HALO)

    orf1_peak_x, orf1_peak_y = 576, 81.8
    for key, fname, lbl, col, lw, alp, zord in trace_specs:
        res_x, plddt_y = read_cif_ca_plddt(af3_dir / fname)
        mean_v = float(np.mean(plddt_y))
        if key == "l1_22760_orf1":
            nt_mean = qc[key]["domain_plddt"]["nterm_low_plddt"]["mean_plddt"]
            leg_lbl = f"{lbl} (1-544: {nt_mean:.1f})"
            peak_idx = int(np.argmax(plddt_y))
            orf1_peak_x = int(res_x[peak_idx])
            orf1_peak_y = float(plddt_y[peak_idx])
        else:
            leg_lbl = f"{lbl} (mean {mean_v:.1f})"
        ax.plot(res_x, plddt_y, color=col, linewidth=lw, alpha=alp, label=leg_lbl, zorder=zord)

    znf_stats = qc["l1_22760_orf1"]["domain_plddt"]["c2hc_motif_566_586"]
    ax.annotate(
        f"De novo C2HC ZnF (566-586)\nmean {znf_stats['mean_plddt']:.1f}, max {znf_stats['max_plddt']:.1f}",
        xy=(orf1_peak_x, orf1_peak_y),
        xytext=(312, 83.5),
        ha="left",
        va="center",
        fontsize=9.0,
        fontweight="bold",
        color=PALETTE["vermilion_dark"],
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["vermilion_dark"], lw=1.0, shrinkB=4),
        zorder=6,
    )
    ax.text(
        295,
        8.5,
        "MSA-starved collapse (paired MSA 1-6, unpaired 1-8; 91-100% < 50)",
        ha="center",
        va="center",
        fontsize=9.0,
        color=PALETTE["ink2"],
        path_effects=HALO,
    )

    ax.set_xlim(1, 612)
    ax.set_ylim(0, 114)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_xticks([1, 100, 200, 300, 400, 500, 600])
    ax.set_xlabel("Residue position (aa)")
    ax.set_ylabel("AlphaFold 3 per-residue pLDDT")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.02), ncol=2, frameon=False, fontsize=9.0, columnspacing=0.9, handlelength=1.4)
    style_axes(ax, grid_axis="both")
    set_panel_header(
        ax,
        "c",
        "Per-residue AlphaFold 3 confidence (pLDDT)",
        "4 default AF3 Server models (pTM 0.15-0.22); only ORF1 C2HC ZnF folds de novo",
        label_x=-0.36,
    )

    # --- Panel (d): 3D catalytic triad RMSD & ORF1 C2HC zinc finger validation (Pillar 7) ---
    ax = ax_d
    rmsd_d = p7["catalytic_geometry_and_positive_controls"]["active_site_4atom_triad_kabsch_rmsd_A"]
    znf_tm = p7["foldseek_searches"]["per_query_results"]["l1_22760_orf1_znf_557_599"]["modes"]["tmalign"]["afdb50"]["top5"][0]
    znf_bfvd = p7["foldseek_searches"]["per_query_results"]["l1_22760_orf1_znf_557_599"]["modes"]["3diaa"]["bfvd_v3"]["top5"][0]

    l1_17168_vals = [
        rmsd_d["l1_17168_rdrp__vs__PDB_1RA6_A_Poliovirus_3Dpol"],
        rmsd_d["l1_17168_rdrp__vs__AF_A0A2V0RJW6_F1"],
        rmsd_d["l1_17168_rdrp__vs__PDB_3ZED_A_IPNV_VP1"],
    ]
    l1_22760_vals = [
        rmsd_d["l1_22760_rdrp__vs__PDB_3ZED_A_IPNV_VP1"],
        rmsd_d["l1_22760_rdrp__vs__PDB_1RA6_A_Poliovirus_3Dpol"],
        rmsd_d["l1_22760_rdrp__vs__AF_A0A2V0RJW6_F1"],
    ]
    l1_46916_vals = [
        rmsd_d["l1_46916_rdrp__vs__PDB_1RA6_A_Poliovirus_3Dpol"],
        rmsd_d["l1_46916_rdrp__vs__AF_A0A2V0RJW6_F1"],
        rmsd_d["l1_46916_rdrp__vs__PDB_3ZED_A_IPNV_VP1"],
    ]

    ctrl_pairs = [
        ("FLDS sister vs 3ZED\n(birnavirus VP1)", rmsd_d["AF_A0A2V0RJW6_F1__vs__PDB_3ZED_A_IPNV_VP1"], PALETTE["teal"]),
        ("FLDS sister vs 1RA6\n(poliovirus RdRp)", rmsd_d["AF_A0A2V0RJW6_F1__vs__PDB_1RA6_A_Poliovirus_3Dpol"], PALETTE["teal"]),
        ("3ZED (VP1) vs 1RA6\n(poliovirus RdRp)", rmsd_d["PDB_3ZED_A_IPNV_VP1__vs__PDB_1RA6_A_Poliovirus_3Dpol"], PALETTE["teal"]),
    ]
    znf_row = (
        "ORF1 C2HC ZnF vs\nAF-A0A957S1Q9",
        float(znf_tm["rmsd_ali_A"]),
        PALETTE["indigo"],
        f"{znf_tm['rmsd_ali_A']:.2f} A (TM {znf_tm['foldseek_eval_or_tm']:.3f}); BFVD {znf_bfvd['prob']:.3f}",
    )
    l1_rows = [
        ("L1 17168 RdRp\nvs 3 controls", l1_17168_vals, PALETTE["vermilion"]),
        ("L1 22760 RdRp\nvs 3 controls", l1_22760_vals, PALETTE["vermilion"]),
        ("L1 46916 RdRp\nvs 3 controls", l1_46916_vals, PALETTE["vermilion"]),
    ]

    y_ctrl = np.array([7.7, 6.65, 5.6])
    y_znf = 4.1
    y_l1 = np.array([2.55, 1.5, 0.45])

    ax.axvline(1.5, color=PALETTE["charcoal"], linestyle="--", linewidth=1.05, zorder=1)
    ax.axhline(4.88, color=PALETTE["rule"], linestyle="--", linewidth=0.85, zorder=1)
    ax.axhline(3.32, color=PALETTE["rule"], linestyle="--", linewidth=0.85, zorder=1)

    for yi, (lbl, val, col) in zip(y_ctrl, ctrl_pairs):
        ax.barh(yi, val, height=0.60, color=col, edgecolor=PALETTE["ink"], linewidth=0.6, zorder=3)
        ax.text(val + 0.18, yi, f"{val:.2f} A", va="center", ha="left", fontsize=9.0, color=PALETTE["teal_dark"], fontweight="bold", path_effects=HALO)

    ax.barh(y_znf, znf_row[1], height=0.60, color=znf_row[2], edgecolor=PALETTE["ink"], linewidth=0.6, zorder=3)
    ax.text(znf_row[1] + 0.18, y_znf, znf_row[3], va="center", ha="left", fontsize=9.0, color=PALETTE["indigo_dark"], fontweight="bold", path_effects=HALO)

    for yi, (lbl, vals, col) in zip(y_l1, l1_rows):
        med = float(np.median(vals))
        lo, hi = min(vals), max(vals)
        ax.barh(yi, med, height=0.60, color=col, edgecolor=PALETTE["ink"], linewidth=0.6, alpha=0.88, zorder=3)
        ax.plot([lo, hi], [yi, yi], color=PALETTE["ink"], linewidth=1.6, zorder=4)
        ax.scatter(vals, [yi] * len(vals), s=28, facecolor=PALETTE["paper"], edgecolor=PALETTE["ink"], linewidth=0.85, zorder=5)
        ax.text(hi + 0.18, yi, f"{lo:.2f}-{hi:.2f} A", va="center", ha="left", fontsize=9.0, color=PALETTE["vermilion_dark"], fontweight="bold")

    ax.text(1.62, 8.22, "1.5 A", fontsize=9.0, color=PALETTE["charcoal"], ha="left", va="center", path_effects=HALO)
    ax.text(9.85, 8.22, "Positive controls (4-atom triad)", fontsize=9.0, color=PALETTE["teal_dark"], ha="right", va="center", style="italic")
    ax.text(9.85, 4.72, "Foldseek TM-align (37 aa C-alpha)", fontsize=9.0, color=PALETTE["indigo_dark"], ha="right", va="top", style="italic")
    ax.text(9.85, 3.18, "MSA-starved AF3 L1 RdRps (triad)", fontsize=9.0, color=PALETTE["vermilion_dark"], ha="right", va="top", style="italic")

    all_y = list(y_ctrl) + [y_znf] + list(y_l1)
    all_lbl = [c[0] for c in ctrl_pairs] + [znf_row[0]] + [r[0] for r in l1_rows]
    ax.set_yticks(all_y)
    ax.set_yticklabels(all_lbl, fontsize=9.0)
    ax.set_xlim(0, 10.1)
    ax.set_xticks([0, 2, 4, 6, 8, 10])
    ax.set_ylim(-0.20, 8.58)
    ax.set_xlabel("3D superposition RMSD (A)")
    style_axes(ax, grid_axis="x")
    set_panel_header(
        ax,
        "d",
        "Catalytic triad collapse vs ORF1 ZnF validation",
        "Controls 0.63-1.27 A and ORF1 ZnF 1.24 A vs collapsed L1 RdRps 3.13-7.69 A",
        label_x=-0.34,
    )

    return save_figure(fig, str(FIGURES_DIR / "fig5_saturation_flds_and_af3"), dpi=300, min_pt=9.0)


def main() -> int:
    apply_style()
    p1 = load_json("p1_crispr_sokp01_audit.json")
    p2 = load_json("p2_virome_strandedness_audit.json")
    p3 = load_json("p3_translation_host_signals_audit.json")
    p4 = load_json("p4_ecology_controls_followups_audit.json")
    p5 = load_json("p5_orthornavirae_saturation_audit.json")
    p6 = load_json("p6_rdrp_authenticity_audit.json")
    p7 = load_json("p7_af3_structure_audit.json")

    outputs = [
        make_fig1(p1),
        make_fig2(p1, p2),
        make_fig3(p3),
        make_fig4(p4),
        make_fig5(p5, p6, p7),
    ]
    for png, svg in outputs:
        print(f"Wrote {png} and {svg}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
