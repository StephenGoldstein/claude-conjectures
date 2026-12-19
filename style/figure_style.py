"""Shared journal-grade publication figure style for claude-conjectures audits.

Follows Nature / Nature Microbiology print conventions with a strict >= 9 pt
minimum font size across all labels, ticks, legends, and annotations:
  - Pure white background (#ffffff), crisp hairline axes (0.85 pt), outward ticks
  - Unified, colorblind-safe semantic palette:
      vermilion (#c85228) = focal/phage feature
      teal      (#0a8a76) = cellular / reference control
      indigo    (#4c5b8c) = modification / methylation signal
      charcoal / cool gray (#3e4650, #757d86, #d8dce0) = neutral structure/context
  - IBM Plex Sans / Helvetica / Arial typography (auto-loaded from `style/fonts/`
    or `FIGURE_FONT_DIR` if set), lowercase bold panel letters (a, b, c)
  - Programmatic `verify_min_font(fig, min_pt=9.0)` validator.
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.text import Text

PALETTE = dict(
    paper="#ffffff",
    ink="#1a1a1a",
    ink2="#464b52",
    ink3="#6e757d",
    charcoal="#3e4650",
    slate="#757d86",
    gray_mid="#aeb5bc",
    gray_light="#dfe3e7",
    gray_wash="#f4f5f7",
    rule="#d5d9de",
    teal="#0a8a76",
    teal_dark="#065e50",
    teal_light="#82c4b9",
    teal_wash="#e8f4f2",
    vermilion="#c85228",
    vermilion_dark="#923614",
    vermilion_light="#e8a48a",
    vermilion_wash="#f9ece6",
    indigo="#4c5b8c",
    indigo_dark="#2f3b63",
    indigo_light="#a5b0cf",
    indigo_wash="#edf0f8",
)


def apply_style(font_dirs=None):
    """Register optional local TTF fonts and set >= 9 pt journal rcParams."""
    here = os.path.dirname(os.path.abspath(__file__))
    candidates = list(font_dirs or []) + [os.path.join(here, "fonts")]
    env_font_dir = os.environ.get("FIGURE_FONT_DIR")
    if env_font_dir:
        candidates.append(env_font_dir)

    loaded = False
    for d in candidates:
        if d and os.path.isdir(d):
            for fn in sorted(os.listdir(d)):
                if fn.endswith(".ttf"):
                    font_manager.fontManager.addfont(os.path.join(d, fn))
                    loaded = True

    installed = {f.name for f in font_manager.fontManager.ttflist}
    has_ibm = "IBM Plex Sans" in installed
    preferred = ["IBM Plex Sans", "Helvetica Neue", "Arial", "DejaVu Sans"]
    available = [f for f in preferred if f in installed] or ["DejaVu Sans"]

    rc = {
        "font.family": available,
        "font.size": 9.5,
        "figure.facecolor": PALETTE["paper"],
        "axes.facecolor": PALETTE["paper"],
        "savefig.facecolor": PALETTE["paper"],
        "axes.edgecolor": PALETTE["ink"],
        "axes.linewidth": 0.85,
        "axes.labelcolor": PALETTE["ink"],
        "axes.labelsize": 10.5,
        "axes.titlesize": 11.0,
        "xtick.color": PALETTE["ink"],
        "ytick.color": PALETTE["ink"],
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 4.2,
        "ytick.major.size": 4.2,
        "xtick.minor.size": 2.4,
        "ytick.minor.size": 2.4,
        "xtick.major.width": 0.85,
        "ytick.major.width": 0.85,
        "xtick.minor.width": 0.65,
        "ytick.minor.width": 0.65,
        "text.color": PALETTE["ink"],
        "legend.frameon": False,
        "legend.fontsize": 9.5,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
    if has_ibm:
        rc.update({
            "mathtext.fontset": "custom",
            "mathtext.rm": "IBM Plex Sans",
            "mathtext.bf": "IBM Plex Sans:bold",
            "mathtext.it": "Arial:italic" if "Arial" in installed else "IBM Plex Sans:italic",
        })
    else:
        # Built-in DejaVu Sans mathtext guarantees complete Unicode/arrow glyph coverage on all platforms.
        rc["mathtext.fontset"] = "dejavusans"
    plt.rcParams.update(rc)
    return loaded


def panel_label(ax, letter, x=-0.08, y=1.04):
    """Place a bold lowercase Nature-style panel letter (14 pt)."""
    ax.text(
        x, y, letter,
        transform=ax.transAxes,
        fontsize=14.0,
        fontweight="bold",
        color=PALETTE["ink"],
        va="bottom",
        ha="left",
    )


def verify_min_font(fig, min_pt=9.0):
    """Assert that every visible text element on the figure is >= min_pt."""
    fig.canvas.draw()
    violations = []
    for artist in fig.findobj(Text):
        if not artist.get_visible():
            continue
        txt = artist.get_text().strip()
        if not txt:
            continue
        fs = artist.get_fontsize()
        if fs < min_pt - 1e-6:
            violations.append((fs, txt[:60]))
    if violations:
        msg = "; ".join(f"{fs:.1f}pt '{t}'" for fs, t in violations[:10])
        raise AssertionError(f"Found {len(violations)} text elements below {min_pt} pt: {msg}")


def save_figure(fig, out_stem, dpi=300, min_pt=9.0):
    """Validate >= min_pt font size, then save 300-DPI PNG and vector SVG."""
    verify_min_font(fig, min_pt=min_pt)
    os.makedirs(os.path.dirname(out_stem), exist_ok=True)
    png_path = f"{out_stem}.png"
    svg_path = f"{out_stem}.svg"
    fig.savefig(png_path, dpi=dpi, bbox_inches="tight", pad_inches=0.12, facecolor=PALETTE["paper"])
    fig.savefig(svg_path, bbox_inches="tight", pad_inches=0.12, facecolor=PALETTE["paper"])
    plt.close(fig)
    return png_path, svg_path
