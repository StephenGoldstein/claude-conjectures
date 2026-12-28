#!/usr/bin/env python3
"""Generate publication-grade Figure 7 for Conjecture #216:
Supergroup025 ecological split, rooted 393-taxon RdRp phylogeny, Shine-Dalgarno
enrichment parity, and conserved 3-ORF polycistronic viral genome.
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from _paths import DATA_DIR, FIGURES_DIR  # noqa: E402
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


def load_tsv(name: str) -> list[dict[str, str]]:
    with (DATA_DIR / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class Node:
    def __init__(self, name: str = "", length: float = 0.0):
        self.name = name
        self.length = length
        self.children: list[Node] = []
        self.parent: Node | None = None

    def is_leaf(self) -> bool:
        return len(self.children) == 0


def parse_newick(text: str) -> Node:
    tokens = re.findall(r"\(|\)|,|;|[^(),;:\s]+|:[0-9.eE+-]+", text.strip())
    pos = 0

    def parse_node() -> Node:
        nonlocal pos
        n = Node()
        if tokens[pos] == "(":
            pos += 1
            while True:
                ch = parse_node()
                ch.parent = n
                n.children.append(ch)
                if tokens[pos] == ",":
                    pos += 1
                elif tokens[pos] == ")":
                    pos += 1
                    break
        if pos < len(tokens) and tokens[pos] not in (",", ")", ";") and not tokens[pos].startswith(":"):
            n.name = tokens[pos]
            pos += 1
        if pos < len(tokens) and tokens[pos].startswith(":"):
            n.length = float(tokens[pos][1:])
            pos += 1
        return n

    return parse_node()


def collect_leaves(node: Node) -> list[Node]:
    if node.is_leaf():
        return [node]
    out: list[Node] = []
    for c in node.children:
        out.extend(collect_leaves(c))
    return out


def reroot_on_outgroup(root: Node, outgroup_ids: set[str]) -> Node:
    adj: dict[Node, list[tuple[Node, float]]] = {}
    all_nodes: list[Node] = []

    def walk(u: Node) -> None:
        all_nodes.append(u)
        adj.setdefault(u, [])
        for c in u.children:
            w = max(c.length, 1e-5)
            adj[u].append((c, w))
            adj.setdefault(c, []).append((u, w))
            walk(c)

    walk(root)
    ingroup_seed = next(u for u in all_nodes if u.is_leaf() and u.name not in outgroup_ids)
    best_edge: tuple[Node, Node, float] | None = None

    def dfs_count(u: Node, parent: Node | None) -> tuple[int, int]:
        nonlocal best_edge
        og = 1 if (len(adj[u]) == 1 and u.name in outgroup_ids) else 0
        tot = 1 if len(adj[u]) == 1 else 0
        for v, w in adj[u]:
            if v is parent:
                continue
            c_og, c_tot = dfs_count(v, u)
            if c_og == len(outgroup_ids) and c_tot == len(outgroup_ids):
                best_edge = (u, v, w)
            og += c_og
            tot += c_tot
        return og, tot

    dfs_count(ingroup_seed, None)
    assert best_edge is not None, "Could not locate monophyletic outgroup edge"
    u_in, v_og, w_edge = best_edge
    new_root = Node("ROOT", 0.0)

    def build_dir(cur: Node, blocked: Node, br_len: float) -> Node:
        nn = Node(cur.name, br_len)
        for nxt, w in adj[cur]:
            if nxt is blocked:
                continue
            ch = build_dir(nxt, cur, w)
            ch.parent = nn
            nn.children.append(ch)
        return nn

    ch_og = build_dir(v_og, u_in, w_edge * 0.5)
    ch_in = build_dir(u_in, v_og, w_edge * 0.5)
    ch_og.parent = new_root
    ch_in.parent = new_root
    new_root.children = [ch_og, ch_in]
    return new_root


def ladderize(node: Node, meta: dict[str, dict[str, str]]) -> int:
    if node.is_leaf():
        return 1
    sizes = []
    for c in node.children:
        sz = ladderize(c, meta)
        lvs = collect_leaves(c)
        n_og = sum(1 for lv in lvs if meta[lv.name]["source"] == "OUTGROUP")
        n_cab = sum(1 for lv in lvs if meta[lv.name]["order"] == "C-A-B" and meta[lv.name]["is_311"] != "True")
        sizes.append((n_og / len(lvs) > 0.5, -n_cab / len(lvs), sz, c))
    sizes.sort(key=lambda x: (not x[0], x[1], x[2]))
    node.children = [x[3] for x in sizes]
    return sum(x[2] for x in sizes)


def main() -> None:
    apply_pub_style()

    hab_rows = load_tsv("p8_sg025_habitat_order.tsv")
    flds_rows = {r["cohort_id"]: r for r in load_tsv("p8_urayama_flds_replication.tsv")}
    rbs_rows = load_tsv("p8_sg025_rbs_summary.tsv")
    tree_meta = {r["id"]: r for r in load_tsv("p8_sg025_rdrp_tree_taxa.tsv")}
    tree_text = (DATA_DIR / "p8_sg025_rdrp_deperm.treefile").read_text(encoding="utf-8")

    fig = plt.figure(figsize=(15.2, 11.4), facecolor=BG_WHITE)
    outer = GridSpec(
        2, 2,
        figure=fig,
        left=0.145, right=0.985, top=0.94, bottom=0.065,
        wspace=0.22, hspace=0.38,
        width_ratios=[1.0, 1.12],
        height_ratios=[1.08, 1.0],
    )

    # =========================================================================
    # PANEL A: Ecological x palm-order split across LucaProt SG025 & Urayama FLDS
    # =========================================================================
    ax_a = fig.add_subplot(outer[0, 0])
    clean_ax(ax_a)
    add_panel_label(ax_a, "A", x=-0.30, y=1.06, fontsize=18.0)
    set_panel_title(ax_a, "Ecological split of RdRp palm motif order", pad=12.0, fontsize=13.5)

    pelagic_habs = {"marine", "seawater", "aquatic", "freshwater", "lake_water", "marine_plankton"}
    lp_agg = {"pelagic": [0, 0], "estuary": [0, 0], "non_pelagic": [0, 0]}
    for r in hab_rows:
        if r["level"] != "habitat_rep90":
            continue
        h = r["group"]
        abc, cab = int(r["n_ABC"]), int(r["n_CAB"])
        if h in pelagic_habs:
            lp_agg["pelagic"][0] += abc
            lp_agg["pelagic"][1] += cab
        elif h == "estuary":
            lp_agg["estuary"][0] += abc
            lp_agg["estuary"][1] += cab
        elif abc + cab > 0:
            lp_agg["non_pelagic"][0] += abc
            lp_agg["non_pelagic"][1] += cab

    flds_pure = flds_rows["Urayama_FLDS_strict_pure"]
    flds_pel_abc, flds_pel_cab = int(flds_pure["pelagic_ABC"]), int(flds_pure["pelagic_CAB"])
    flds_non_abc, flds_non_cab = int(flds_pure["nonpelagic_ABC"]), int(flds_pure["nonpelagic_CAB"])

    bars_a = [
        (f"LucaProt pelagic\n(n = {sum(lp_agg['pelagic'])})", lp_agg["pelagic"][0], lp_agg["pelagic"][1]),
        (f"LucaProt estuary\n(n = {sum(lp_agg['estuary'])})", lp_agg["estuary"][0], lp_agg["estuary"][1]),
        (f"LucaProt non-pelagic\n(n = {sum(lp_agg['non_pelagic'])})", lp_agg["non_pelagic"][0], lp_agg["non_pelagic"][1]),
        (f"Urayama FLDS\nocean (n = {flds_pel_abc + flds_pel_cab})", flds_pel_abc, flds_pel_cab),
        (f"Urayama FLDS\nhot-spr./sponge (n = {flds_non_abc + flds_non_cab})", flds_non_abc, flds_non_cab),
    ]
    ya = np.array([4.85, 3.85, 2.85, 1.10, 0.10])
    ax_a.axhline(2.12, color=REF_LINE, linestyle="--", linewidth=0.95)
    ax_a.text(
        100.0, 5.42,
        r"LucaProt (excl. estuary): OR = 1,383 ($\log_{10} P = -92.3$)",
        ha="right", va="bottom", fontsize=11.8, fontweight="bold", color=INK_BLACK,
    )
    ax_a.text(
        100.0, 1.54,
        r"Pure Urayama FLDS (excl. L1): OR = $\infty$ ($P = 9.4 \times 10^{-5}$)",
        ha="right", va="bottom", fontsize=11.8, fontweight="bold", color=INK_BLACK,
    )

    for y, (lbl, n_abc, n_cab) in zip(ya, bars_a):
        tot = n_abc + n_cab
        p_abc = 100.0 * n_abc / tot
        p_cab = 100.0 * n_cab / tot
        ax_a.barh(y, p_abc, height=0.62, color=PAL["teal"], edgecolor=BG_WHITE, linewidth=0.9, zorder=2)
        ax_a.barh(y, p_cab, left=p_abc, height=0.62, color=PAL["vermilion"], edgecolor=BG_WHITE, linewidth=0.9, zorder=2)
        if p_abc >= 24:
            ax_a.text(p_abc * 0.5, y, f"{p_abc:.1f}% ({n_abc})", ha="center", va="center",
                      fontsize=11.8, fontweight="bold", color=BG_WHITE)
        elif n_abc > 0:
            ax_a.text(p_abc + 1.8, y, f"{p_abc:.1f}% ({n_abc})", ha="left", va="center",
                      fontsize=11.8, fontweight="bold", color=PAL["teal_dark"], path_effects=HALO)
        if p_cab >= 24:
            ax_a.text(p_abc + p_cab * 0.5, y, f"{p_cab:.1f}% ({n_cab})", ha="center", va="center",
                      fontsize=11.8, fontweight="bold", color=BG_WHITE)
        elif n_cab > 0:
            ax_a.text(p_abc - 1.8, y, f"{p_cab:.1f}% ({n_cab})", ha="right", va="center",
                      fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"], path_effects=HALO)

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([b[0] for b in bars_a], fontsize=11.8)
    ax_a.set_xlim(0, 102)
    ax_a.set_ylim(-0.55, 6.55)
    ax_a.set_xlabel("Motif-resolved RdRp reps (%)", fontsize=12.0, fontweight="bold")
    ax_a.legend(
        handles=[
            Patch(facecolor=PAL["teal"], label="Canonical A-B-C"),
            Patch(facecolor=PAL["vermilion"], label="Permuted C-A-B"),
        ],
        loc="upper left",
        bbox_to_anchor=(0.0, 1.02),
        ncol=2,
        fontsize=11.8,
        frameon=False,
        handlelength=1.1,
        columnspacing=1.0,
    )

    # =========================================================================
    # PANEL B: Rooted 393-taxon Supergroup025 de-permuted RdRp ML phylogeny
    # =========================================================================
    ax_b = fig.add_subplot(outer[0, 1])
    add_panel_label(ax_b, "B", x=-0.04, y=1.06, fontsize=18.0)
    set_panel_title(ax_b, "Rooted 393-taxon Supergroup025 RdRp phylogeny", pad=12.0, fontsize=13.5)

    og_ids = {tid for tid, m in tree_meta.items() if m["source"] == "OUTGROUP"}
    raw_root = parse_newick(tree_text)
    rooted = reroot_on_outgroup(raw_root, og_ids)
    ladderize(rooted, tree_meta)
    leaves = collect_leaves(rooted)
    n_leaves = len(leaves)

    leaf_y = {lv: i for i, lv in enumerate(leaves)}
    node_x: dict[Node, float] = {}
    node_y: dict[Node, float] = {}

    def assign_coords(n: Node, x_cur: float) -> float:
        node_x[n] = x_cur
        if n.is_leaf():
            node_y[n] = float(leaf_y[n])
            return node_y[n]
        ys = [assign_coords(c, x_cur + min(max(c.length, 0.012), 1.35)) for c in n.children]
        node_y[n] = 0.5 * (min(ys) + max(ys))
        return node_y[n]

    assign_coords(rooted, 0.0)
    max_x = max(node_x.values())

    cab_clade_node: Node | None = None
    clstr311_leaf: Node | None = None
    l1_leaves: list[Node] = []

    def find_landmarks(n: Node) -> tuple[int, int]:
        nonlocal cab_clade_node, clstr311_leaf
        if n.is_leaf():
            m = tree_meta[n.name]
            if m["is_311"] == "True":
                clstr311_leaf = n
            if m["source"] == "L1" or m["cluster"] == "Clstr451":
                l1_leaves.append(n)
            is_canon_cab = 1 if (m["order"] == "C-A-B" and m["source"] != "OUTGROUP" and m["is_311"] != "True") else 0
            return is_canon_cab, 1
        c_cab, c_tot = 0, 0
        for ch in n.children:
            a, b = find_landmarks(ch)
            c_cab += a
            c_tot += b
        if c_cab == 122 and c_tot == 122:
            cab_clade_node = n
        return c_cab, c_tot

    find_landmarks(rooted)

    cab_desc: set[Node] = set()
    if cab_clade_node is not None:
        def mark_desc(u: Node) -> None:
            cab_desc.add(u)
            for c in u.children:
                mark_desc(c)
        mark_desc(cab_clade_node)

    def draw_node(n: Node) -> None:
        x0 = node_x[n]
        if not n.is_leaf():
            ys = [node_y[c] for c in n.children]
            col_v = PAL["vermilion"] if n in cab_desc else (
                PAL["slate_mid"] if all(tree_meta[lv.name]["source"] == "OUTGROUP" for lv in collect_leaves(n)) else PAL["teal_dark"]
            )
            ax_b.plot([x0, x0], [min(ys), max(ys)], color=col_v, linewidth=0.75, alpha=0.88, zorder=2)
            for c in n.children:
                x1, y1 = node_x[c], node_y[c]
                if c in cab_desc:
                    col = PAL["vermilion"]
                elif c is clstr311_leaf:
                    col = PAL["indigo"]
                elif c.is_leaf() and tree_meta[c.name]["source"] == "OUTGROUP":
                    col = PAL["slate_mid"]
                else:
                    col = PAL["teal_dark"]
                lw = 1.5 if c is clstr311_leaf else 0.75
                ax_b.plot([x0, x1], [y1, y1], color=col, linewidth=lw, alpha=0.90, zorder=2)
                draw_node(c)

    draw_node(rooted)

    strip1_x = max_x * 1.04
    strip2_x = max_x * 1.18
    strip_w = max_x * 0.062
    for lv in leaves:
        y = node_y[lv]
        m = tree_meta[lv.name]
        if m["source"] == "OUTGROUP":
            c_ord, c_hab = PAL["gray_bar"], PAL["gray_fill"]
        elif m["is_311"] == "True":
            c_ord, c_hab = PAL["indigo"], PAL["slate"]
        else:
            c_ord = PAL["vermilion"] if m["order"] == "C-A-B" else PAL["teal"]
            c_hab = PAL["pelagic_blue"] if m["hab_grp"] == "pelagic" else (
                PAL["estuary_gold"] if m["hab_grp"] == "estuary" else PAL["slate"]
            )
        ax_b.plot([strip1_x, strip1_x + strip_w], [y, y], color=c_ord, linewidth=1.25, solid_capstyle="butt")
        ax_b.plot([strip2_x, strip2_x + strip_w], [y, y], color=c_hab, linewidth=1.25, solid_capstyle="butt")

    ax_b.text(strip1_x + strip_w * 0.5, n_leaves + 7, "Palm", ha="center", va="bottom",
              fontsize=11.8, fontweight="bold", color=INK_BLACK)
    ax_b.text(strip2_x + strip_w * 0.5, n_leaves + 7, "Hab.", ha="center", va="bottom",
              fontsize=11.8, fontweight="bold", color=INK_BLACK)

    annot_x = strip2_x + strip_w * 1.18
    text_x = max_x * 1.32

    l1_ymid = float(np.median([node_y[lv] for lv in l1_leaves]))
    ax_b.annotate(
        "Lineage 1 (A-B-C)",
        xy=(annot_x, l1_ymid),
        xytext=(text_x, l1_ymid),
        fontsize=11.8, fontweight="bold", color=PAL["teal_dark"],
        arrowprops=dict(arrowstyle="->", color=PAL["teal_dark"], lw=1.1),
        va="center", zorder=7,
    )

    if clstr311_leaf is not None:
        y311 = node_y[clstr311_leaf]
        ax_b.scatter([node_x[clstr311_leaf]], [y311], color=PAL["indigo"], edgecolor=BG_WHITE, s=54, marker="D", zorder=6)
        ax_b.annotate(
            "Clstr311\n(2nd C-A-B flip)",
            xy=(annot_x, y311),
            xytext=(text_x, y311),
            fontsize=11.8, fontweight="bold", color=PAL["indigo_dark"],
            arrowprops=dict(arrowstyle="->", color=PAL["indigo_dark"], lw=1.1),
            va="center", zorder=7,
        )

    if cab_clade_node is not None:
        cab_lvs = collect_leaves(cab_clade_node)
        cy_lo, cy_hi = min(node_y[lv] for lv in cab_lvs), max(node_y[lv] for lv in cab_lvs)
        cy_mid = 0.5 * (cy_lo + cy_hi)
        ax_b.scatter([node_x[cab_clade_node]], [node_y[cab_clade_node]], color=PAL["vermilion"], edgecolor=BG_WHITE, s=50, zorder=6)
        bx = strip2_x + strip_w * 1.15
        ax_b.plot([bx, bx + max_x * 0.025, bx + max_x * 0.025, bx], [cy_lo + 3, cy_lo + 3, cy_hi - 3, cy_hi - 3],
                  color=PAL["vermilion_dark"], linewidth=1.3)
        ax_b.text(
            text_x, cy_mid,
            "Canonical C-A-B\n122/122 clade\nSH-aLRT 99.9%\n(94.7% w/o C)",
            fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
            va="center", ha="left", zorder=7,
        )

    og_lvs = [lv for lv in leaves if tree_meta[lv.name]["source"] == "OUTGROUP"]
    og_ymid = 0.5 * (min(node_y[lv] for lv in og_lvs) + max(node_y[lv] for lv in og_lvs))
    ax_b.annotate(
        "Outgroups (SG102/109)\nRoot = A-B-C",
        xy=(annot_x, og_ymid),
        xytext=(text_x, og_ymid),
        fontsize=11.8, fontweight="normal", color=INK,
        arrowprops=dict(arrowstyle="->", color=INK_BLACK, lw=1.1),
        va="center", zorder=7,
    )

    ax_b.set_xlim(-max_x * 0.02, max_x * 1.98)
    ax_b.set_ylim(-18, n_leaves + 28)
    ax_b.axis("off")
    ax_b.legend(
        handles=[
            Patch(facecolor=PAL["teal"], label="A-B-C"),
            Patch(facecolor=PAL["vermilion"], label="C-A-B"),
            Patch(facecolor=PAL["indigo"], label="Clstr311"),
            Patch(facecolor=PAL["pelagic_blue"], label="Pelagic"),
            Patch(facecolor=PAL["estuary_gold"], label="Estuary"),
            Patch(facecolor=PAL["slate"], label="Non-pelagic"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.48, -0.07),
        ncol=6,
        fontsize=11.8,
        frameon=False,
        handlelength=0.8,
        columnspacing=0.65,
    )

    # =========================================================================
    # PANEL C: Prokaryotic Shine-Dalgarno enrichment parity across clades
    # =========================================================================
    gs_c = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 0], width_ratios=[1.15, 1.0], wspace=0.92)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    rbs_map = {(r["table_type"], r["group"], r["metric"]): r for r in rbs_rows}

    def rbs_vals(grp: str, met: str) -> tuple[float, float]:
        r = rbs_map[("motif_enrichment", grp, met)]
        return float(r["obs_value"]), float(r["exp_value"])

    cats_c1 = [
        ("GGTGA\n(90%)", rbs_vals("REP90_A-B-C", "GGTGA_pct"), rbs_vals("REP90_C-A-B", "GGTGA_pct"), "P = 1.00"),
        ("AGGAG\n(90%)", rbs_vals("REP90_A-B-C", "AGGAG_pct"), rbs_vals("REP90_C-A-B", "AGGAG_pct"), "P = 0.70"),
        ("Int. RdRp\n(GGTGA)", rbs_vals("REP90_Int_RdRp_ge250_A-B-C", "GGTGA_pct"), rbs_vals("REP90_Int_RdRp_ge250_C-A-B", "GGTGA_pct"), "P = 0.21"),
    ]
    xc1 = np.arange(len(cats_c1))
    w, gap = 0.36, 0.04
    clean_ax(ax_c1)

    for i, (lbl, (abc_o, abc_e), (cab_o, cab_e), ptxt) in enumerate(cats_c1):
        xl = i - w / 2 - gap / 2
        xr = i + w / 2 + gap / 2
        ax_c1.bar(xl, abc_o, width=w, color=PAL["teal"], edgecolor=BG_WHITE, linewidth=0.8, zorder=2)
        ax_c1.bar(xr, cab_o, width=w, color=PAL["vermilion"], edgecolor=BG_WHITE, linewidth=0.8, zorder=2)
        ax_c1.scatter([xl, xr], [abc_e, cab_e], color=BG_WHITE, edgecolor=INK_BLACK,
                      marker="D", s=44, linewidth=1.1, zorder=5)
        ax_c1.text(xl, abc_o + 0.65, f"{abc_o + 1e-6:.1f}", ha="center", va="bottom",
                   fontsize=11.8, fontweight="bold", color=PAL["teal_dark"])
        ax_c1.text(xr, cab_o + 0.65, f"{cab_o + 1e-6:.1f}", ha="center", va="bottom",
                   fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"])
        ax_c1.text(i, max(abc_o, cab_o) + 3.4, ptxt, ha="center", va="bottom",
                   fontsize=11.8, fontweight="normal", color=INK)

    ax_c1.set_xticks(xc1)
    ax_c1.set_xticklabels([c[0] for c in cats_c1], fontsize=11.8)
    ax_c1.set_ylim(0, 31.5)
    ax_c1.set_ylabel("ORFs with motif (%)", fontsize=12.0, fontweight="bold")
    ax_c1.legend(
        handles=[
            Patch(facecolor=PAL["teal"], label="A-B-C"),
            Patch(facecolor=PAL["vermilion"], label="C-A-B"),
            Line2D([0], [0], marker="D", color="none", markerfacecolor=BG_WHITE, markeredgecolor=INK_BLACK, markersize=6.5, label="Shuffled null"),
        ],
        loc="upper left",
        fontsize=11.8,
        frameon=False,
        handlelength=1.0,
        handletextpad=0.35,
    )

    dg_items = [
        ("CAB ORF_mid (bac)", "SG025_CAB_ORF_mid", "dG_bac_kcal_mol", PAL["vermilion"], r"$9\times10^{-21}$"),
        ("CAB ORF1 (bac)", "SG025_CAB_ORF1", "dG_bac_kcal_mol", PAL["vermilion"], r"$6\times10^{-9}$"),
        ("CAB RdRp (arc)", "SG025_CAB_RdRp", "dG_arc_kcal_mol", PAL["vermilion_light"], r"$8\times10^{-8}$"),
        ("ABC ORF1 (bac)", "SG025_ABC_unbiased380_ORF1", "dG_bac_kcal_mol", PAL["teal"], r"$4\times10^{-10}$"),
        ("ABC IG ORF (arc)", "SG025_ABC_unbiased380_ORF_mid", "dG_arc_kcal_mol", PAL["teal"], r"$2\times10^{-6}$"),
        ("ABC RdRp (arc)", "SG025_ABC_unbiased380_RdRp", "dG_arc_kcal_mol", PAL["teal_light"], r"$4\times10^{-3}$"),
    ]
    yc2 = np.arange(len(dg_items))[::-1]
    clean_ax(ax_c2)
    ax_c2.axvline(0.0, color=INK_BLACK, linewidth=0.95)

    for idx, (lbl, grp, met, col, ptxt) in enumerate(dg_items):
        y = yc2[idx]
        delta = float(rbs_map[("turner2004_dG", grp, met)]["enrichment_or_delta"])
        ax_c2.barh(y, delta, height=0.56, color=col, edgecolor=INK_BLACK, linewidth=0.6, zorder=2)
        ax_c2.text(delta - 0.06, y, ptxt, ha="right", va="center", fontsize=11.8, fontweight="normal", color=INK)

    ax_c2.set_yticks(yc2)
    ax_c2.set_yticklabels([d[0] for d in dg_items], fontsize=11.8)
    ax_c2.set_xlim(-2.55, 0.10)
    ax_c2.set_ylim(-0.6, 5.6)
    ax_c2.set_xlabel(r"Anti-SD $\Delta G$ shift" + "\n(kcal/mol)", fontsize=12.0, fontweight="bold")

    # Align C and D panel letters & titles on the EXACT same horizontal baseline!
    y_bot_hdr = 0.458
    fig.text(0.032, y_bot_hdr, "C", fontsize=18.0, fontweight="bold", color=INK_BLACK, ha="left", va="bottom")
    fig.text(
        0.345, y_bot_hdr,
        "Shine-Dalgarno enrichment parity across clades",
        fontsize=13.5, fontweight="bold", color=INK_BLACK, ha="center", va="bottom",
    )

    # =========================================================================
    # PANEL D: Conserved 3-ORF polycistronic viral genome
    # =========================================================================
    gs_d = GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1, 1], height_ratios=[0.62, 1.0], hspace=0.40)
    ax_d_top = fig.add_subplot(gs_d[0, 0])
    gs_d_bot = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_d[1, 0], width_ratios=[1.22, 1.0], wspace=0.46)
    ax_d1 = fig.add_subplot(gs_d_bot[0, 0])
    ax_d2 = fig.add_subplot(gs_d_bot[0, 1])

    fig.text(0.542, y_bot_hdr, "D", fontsize=18.0, fontweight="bold", color=INK_BLACK, ha="left", va="bottom")
    fig.text(
        0.775, y_bot_hdr,
        "Conserved 3-ORF polycistronic viral genome",
        fontsize=13.5, fontweight="bold", color=INK_BLACK, ha="center", va="bottom",
    )

    ax_d_top.set_xlim(0, 100)
    ax_d_top.set_ylim(0, 10)
    ax_d_top.axis("off")
    ax_d_top.plot([2, 98], [5.0, 5.0], color=INK_BLACK, linewidth=1.8, zorder=1)

    def draw_gene(ax, x0, x1, y, h, color, title, sub):
        tip = min(2.8, (x1 - x0) * 0.25)
        poly = Polygon(
            [(x0, y - h / 2), (x1 - tip, y - h / 2), (x1, y), (x1 - tip, y + h / 2), (x0, y + h / 2)],
            closed=True, facecolor=color, edgecolor=INK_BLACK, linewidth=1.0, zorder=3,
        )
        ax.add_patch(poly)
        ax.text(0.5 * (x0 + x1 - tip * 0.4), y, title, ha="center", va="center",
                fontsize=11.8, fontweight="bold", color=BG_WHITE, zorder=4)
        ax.text(0.5 * (x0 + x1), y - h / 2 - 0.75, sub, ha="center", va="top",
                fontsize=11.8, fontweight="normal", color=INK, zorder=4)

    draw_gene(ax_d_top, 3, 41, 5.0, 3.3, PAL["indigo"], "ORF1 (novel fold)", "520-740 aa")
    draw_gene(ax_d_top, 43.5, 60.5, 5.0, 3.3, PAL["vermilion"], "ORF_mid", "65-74 aa")
    draw_gene(ax_d_top, 59.0, 97, 5.0, 3.3, PAL["teal"], "RdRp (A-B-C / C-A-B)", "500-540 aa")

    ax_d_top.annotate(
        "-4 nt ATGA coupling",
        xy=(59.8, 6.8),
        xytext=(59.8, 9.5),
        ha="center", va="center",
        fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"],
        arrowprops=dict(arrowstyle="->", color=PAL["vermilion_dark"], lw=1.1),
    )

    clean_ax(ax_d1)
    # Unbiased SG025 >= 2.8 kb census: 380 A-B-C (307 any IG, 27 AGWD HMM, 84 -4nt ATGA) vs 275 non-Clstr311 C-A-B (274 IG, 273 AGWD, 115 -4nt ATGA)
    d1_cats = [
        ("Any IG\nORF", 80.8, 99.6),
        ("AGWD\nHMM+", 7.1, 99.3),
        ("-4 nt\nATGA", 22.1, 41.8),
    ]
    xd1 = np.arange(len(d1_cats))
    for i, (lbl, v_abc, v_cab) in enumerate(d1_cats):
        ax_d1.bar(i - 0.19, v_abc, width=0.35, color=PAL["teal"], edgecolor=BG_WHITE, linewidth=0.8, zorder=2)
        ax_d1.bar(i + 0.19, v_cab, width=0.35, color=PAL["vermilion"], edgecolor=BG_WHITE, linewidth=0.8, zorder=2)
        ax_d1.text(i - 0.19, v_abc + 2.5, f"{v_abc:.1f}", ha="center", va="bottom",
                   fontsize=11.8, fontweight="bold", color=PAL["teal_dark"])
        ax_d1.text(i + 0.19, v_cab + 2.5, f"{v_cab:.1f}", ha="center", va="bottom",
                   fontsize=11.8, fontweight="bold", color=PAL["vermilion_dark"])
    ax_d1.set_xticks(xd1)
    ax_d1.set_xticklabels([c[0] for c in d1_cats], fontsize=11.8)
    ax_d1.set_ylim(0, 142)
    ax_d1.set_yticks([0, 25, 50, 75, 100])
    ax_d1.set_ylabel(r"Genomes $\geq$ 2.8 kb (%)", fontsize=12.0, fontweight="bold")
    ax_d1.legend(
        handles=[
            Patch(facecolor=PAL["teal"], label="A-B-C (380)"),
            Patch(facecolor=PAL["vermilion"], label="C-A-B (275)"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.48, 1.05),
        ncol=2,
        fontsize=11.8,
        frameon=False,
        handlelength=0.85,
        columnspacing=0.7,
    )

    clean_ax(ax_d2)
    d2_genes = [
        ("ORF1", 8.8, PAL["indigo"], "~9%"),
        ("RdRp", 24.3, PAL["teal"], "24.3%"),
        ("ORF_mid\n(L1b)", 21.5, PAL["vermilion"], "21.5%"),
    ]
    xd2 = np.arange(len(d2_genes))
    for i, (lbl, val, col, txt) in enumerate(d2_genes):
        ax_d2.bar(i, val, width=0.56, color=col, edgecolor=BG_WHITE, linewidth=0.8, zorder=2)
        ax_d2.text(i, val + 1.2, txt, ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=col)
    ax_d2.set_xticks(xd2)
    ax_d2.set_xticklabels([g[0] for g in d2_genes], fontsize=11.8)
    ax_d2.set_ylim(0, 34)
    ax_d2.set_ylabel("Median cross-clade ID (%)", fontsize=12.0, fontweight="bold")

    out_stem = str(FIGURES_DIR / "fig7_sg025_phylogeny_operon")
    png_path, svg_path = save_pub_fig(fig, out_stem, dpi=300, min_pt=11.5)
    print(f"Saved {png_path} and {svg_path}")


if __name__ == "__main__":
    main()
