#!/usr/bin/env python3
"""
Journal-grade publication figure style for Conjecture #216.

Enforces clean PNAS / Nature / Cell print standards:
  - Pure white background (#FFFFFF)
  - Dark ink only (#111827 / #000000) — zero light-gray text or AI subtitles
  - Bold uppercase panel letters (A, B, C, D; 18 pt) and bold centered titles (>= 13.5 pt)
  - Arial / Helvetica / DejaVu Sans typography >= 11.8 pt floor (compact canvas)
  - Open top/right spines, zero background gridlines, frameless legends
  - Zero rounded AI card containers, zero bbox= text boxes, zero random jitter
"""
from __future__ import annotations

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.text import Text

# Dark ink hierarchy (zero light-gray text!)
INK = "#111827"
INK_BLACK = "#000000"
BG_WHITE = "#FFFFFF"
REF_LINE = "#6B7280"     # Subtle dashed reference lines ONLY (never for text)
RULE_LINE = "#D1D5DB"    # Hairline dividers ONLY (never for text)

# Semantic colorblind-safe Okabe-Ito-inspired palette
PAL = {
    "teal": "#0F766E",
    "teal_dark": "#115E59",
    "teal_light": "#5EEAD4",
    "teal_pale": "#CCFBF1",
    "teal_wash": "#ECFDF5",
    "vermilion": "#C2410C",
    "vermilion_dark": "#9A3412",
    "vermilion_light": "#FDBA74",
    "vermilion_wash": "#FFF7ED",
    "crimson": "#DC2626",
    "indigo": "#1D4ED8",
    "indigo_dark": "#1E3A8A",
    "indigo_light": "#93C5FD",
    "indigo_wash": "#EFF6FF",
    "plum": "#9D174D",
    "amber": "#B45309",
    "amber_fill": "#F59E0B",
    "slate": "#334155",
    "slate_mid": "#64748B",
    "gray_bar": "#94A3B8",
    "gray_fill": "#E2E8F0",
    "gray_wash": "#F3F4F6",
    "pelagic_blue": "#2563EB",
    "estuary_gold": "#D97706",
}


def apply_pub_style() -> None:
    """Configure high-contrast publication typography and open axes."""
    mpl.rcParams.update({
        "figure.facecolor": BG_WHITE,
        "axes.facecolor": BG_WHITE,
        "savefig.facecolor": BG_WHITE,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.14,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "conjecture-216-v21",
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.edgecolor": INK_BLACK,
        "axes.linewidth": 0.95,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.width": 0.90,
        "ytick.major.width": 0.90,
        "xtick.major.size": 4.2,
        "ytick.major.size": 4.2,
        "font.size": 11.8,
        "axes.titlesize": 13.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 12.0,
        "axes.labelweight": "bold",
        "xtick.labelsize": 11.8,
        "ytick.labelsize": 11.8,
        "legend.fontsize": 11.8,
        "legend.title_fontsize": 12.0,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def clean_ax(ax) -> None:
    """Open top/right spines, crisp black axes, and zero background gridlines."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(INK_BLACK)
    ax.spines["bottom"].set_color(INK_BLACK)
    ax.spines["left"].set_linewidth(0.95)
    ax.spines["bottom"].set_linewidth(0.95)
    ax.tick_params(colors=INK, which="both", width=0.90, length=4.2, labelsize=11.8)
    ax.grid(False)


def add_panel_label(ax, letter: str, x: float = -0.14, y: float = 1.07, fontsize: float = 18.0) -> None:
    """Place bold black uppercase panel letter outside top-left corner."""
    ax.text(
        x, y, letter.upper(),
        transform=ax.transAxes,
        fontsize=fontsize,
        fontweight="bold",
        color=INK_BLACK,
        va="bottom",
        ha="left",
    )


def set_panel_title(ax, title: str, pad: float = 12.0, fontsize: float = 13.5) -> None:
    """Place crisp bold black centered panel title (zero light-gray subtitles)."""
    ax.set_title(title, loc="center", fontsize=fontsize, fontweight="bold", color=INK_BLACK, pad=pad)


def verify_min_font(fig, min_pt: float = 11.0) -> None:
    """Verify every visible text element meets the minimum legibility floor."""
    fig.canvas.draw()
    bad = []
    for artist in fig.findobj(Text):
        if not artist.get_visible():
            continue
        txt = artist.get_text().strip()
        if not txt:
            continue
        if artist.get_fontsize() < min_pt - 1e-6:
            bad.append((artist.get_fontsize(), txt[:50]))
    if bad:
        msg = "; ".join(f"{sz:.1f}pt '{t}'" for sz, t in bad[:8])
        raise AssertionError(f"Text below {min_pt} pt: {msg}")


def save_pub_fig(fig, out_stem: str, dpi: int = 300, min_pt: float = 11.0) -> tuple[str, str]:
    """Validate font floor and write 300-DPI PNG + clean SVG."""
    verify_min_font(fig, min_pt=min_pt)
    os.makedirs(os.path.dirname(out_stem), exist_ok=True)
    png_path = f"{out_stem}.png"
    svg_path = f"{out_stem}.svg"
    fig.savefig(png_path, dpi=dpi, facecolor=BG_WHITE, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(svg_path, facecolor=BG_WHITE, bbox_inches="tight", pad_inches=0.14, metadata={"Date": None})
    plt.close(fig)
    return png_path, svg_path
