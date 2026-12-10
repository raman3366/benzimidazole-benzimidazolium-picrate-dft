"""Shared ACS Crystal Growth & Design (CGD) figure style and Okabe-Ito palette.

All CGD figures are rendered at final print size (no scaling in Word/LaTeX):
  - SINGLE_W = 3.25 in (82.5 mm)
  - DOUBLE_W = 7.00 in (177.8 mm)
  - TOC_SIZE = (3.25, 1.75) in (8.25 x 4.45 cm)
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

REPO = Path(__file__).resolve().parents[4]
FONT_DIR = REPO / "tools" / "fonts" / "extracted" / "usr" / "share" / "fonts" / "truetype" / "liberation"

SINGLE_W = 3.25
ONE_HALF_W = 5.00
DOUBLE_W = 7.00
TOC_W = 3.25
TOC_H = 1.75
DPI_PRINT = 300
DPI_LINE = 600

# Okabe-Ito colorblind-safe palette
OI = {
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "purple": "#CC79A7",
    "black": "#111111",
    "grey": "#666666",
    "lightgrey": "#CCCCCC",
}

ELEM_COLOR = {
    "C": "#4A4A4A",
    "H": "#F2F2F2",
    "N": "#0072B2",
    "O": "#D55E00",
}

_APPLIED = False


def apply():
    global _APPLIED
    if _APPLIED:
        return
    family = "DejaVu Sans"
    if FONT_DIR.exists():
        for f in FONT_DIR.glob("LiberationSans-*.ttf"):
            font_manager.fontManager.addfont(str(f))
        family = "Liberation Sans"
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [family, "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": family,
        "mathtext.it": f"{family}:italic",
        "mathtext.bf": f"{family}:bold",
        "font.size": 8.0,
        "axes.labelsize": 8.0,
        "axes.titlesize": 8.5,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 7.0,
        "axes.linewidth": 0.7,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "lines.linewidth": 1.3,
        "lines.markersize": 4.5,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": True,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.04,
    })
    _APPLIED = True


def panel_tag(ax, letter, x=-0.12, y=1.04):
    ax.text(
        x, y, f"({letter})", transform=ax.transAxes,
        fontsize=9.0, fontweight="bold", ha="left", va="bottom",
    )


def save_fig(fig, stem_path, dpi=DPI_PRINT):
    stem = Path(stem_path)
    stem.parent.mkdir(parents=True, exist_ok=True)
    out = []
    for ext in ("png", "pdf"):
        p = stem.with_suffix(f".{ext}")
        fig.savefig(p, dpi=dpi)
        out.append(p)
    plt.close(fig)
    return out
