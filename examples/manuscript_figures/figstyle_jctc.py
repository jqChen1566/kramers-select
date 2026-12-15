"""Shared JCTC/ACS figure style for the cjq21-2 manuscript figures.

Arial sans-serif only, plain-text labels (no mathtext subscripts, so every
text span in the PDF has the nominal font size), Okabe-Ito colour-blind-safe
palette, closed box axes with inward ticks, vector PDF (Type 42 fonts) plus
300 dpi PNG preview.

Semantic colour mapping shared across figures
---------------------------------------------
exact 2-RDM / exact value : BLUE
two-level model           : LIGHTGRAY with GRAY edge
mutual information I      : ORANGE
pair entropy s_pp         : GREEN
selection score           : BLUE
|n-1| (= s_p)             : GRAY / DARKGRAY
ECP / AE 8 pairs / AE 7p  : BLUE / ORANGE / GRAY
shells in networks        : f=BLUE, d=ORANGE, s=GREEN, p=PURPLE

Minimum font size: 9.0 pt in every double-column figure (17.78 cm wide),
8.5 pt in the 8.25 cm TOC graphic.  All scripts use fixed output names.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator  # noqa: F401  (re-exported)

HERE = Path(__file__).resolve().parent

# Okabe-Ito colour-blind-safe palette.
BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
VERMILLION = "#D55E00"
PURPLE = "#CC79A7"
SKY = "#56B4E9"
YELLOW = "#F0E442"
GRAY = "#999999"
DARKGRAY = "#4D4D4D"
MIDGRAY = "#767676"
LIGHTGRAY = "#D9D9D9"

# Semantic colours.
C_EXACT = BLUE
C_TWO_LEVEL_FILL = LIGHTGRAY
C_TWO_LEVEL_EDGE = GRAY
C_I = ORANGE
C_SPP = GREEN
C_SCORE = BLUE
C_ABSN = GRAY
C_ECP = BLUE
C_AE8 = ORANGE
C_AE7 = GRAY
SHELL_COLORS = {"f": BLUE, "d": ORANGE, "s": GREEN, "p": PURPLE}

MIN_FONT = 9.0


def apply_style():
    """Set the shared Arial / 9.5 pt base style."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "font.size": 9.5,
            "axes.labelsize": 9.5,
            "axes.titlesize": 9.5,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "legend.fontsize": 9.0,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "axes.linewidth": 0.8,
            "axes.spines.top": True,
            "axes.spines.right": True,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "xtick.minor.width": 0.6,
            "ytick.minor.width": 0.6,
            "xtick.major.size": 3.5,
            "ytick.major.size": 3.5,
            "xtick.minor.size": 2.0,
            "ytick.minor.size": 2.0,
            "xtick.minor.visible": False,
            "ytick.minor.visible": False,
            "lines.linewidth": 1.2,
            "lines.markersize": 4.5,
            "patch.linewidth": 0.8,
            "legend.frameon": False,
            "savefig.bbox": "standard",
            "savefig.pad_inches": 0.0,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def box_axes(ax):
    """Closed box with inward ticks on all axes."""
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.8)


def panel_label(ax, label, title=None, x=-0.0, y=1.0, dy=3.0, title_dx=17.0,
                labelsize=10.5, titlesize=9.5):
    """Bold panel label '(a)' at the top-left and optional panel title."""
    ax.annotate(
        label,
        xy=(x, y),
        xycoords="axes fraction",
        xytext=(0.0, dy),
        textcoords="offset points",
        ha="left",
        va="bottom",
        fontsize=labelsize,
        fontweight="bold",
    )
    if title:
        ax.annotate(
            title,
            xy=(x, y),
            xycoords="axes fraction",
            xytext=(title_dx, dy),
            textcoords="offset points",
            ha="left",
            va="bottom",
            fontsize=titlesize,
        )


# Raster images embedded in the vector PDF (e.g. the N2 heat map) are written
# at this resolution; at the 16.51 cm print width the effective resolution of
# the Fig. 5 heat map is > 300 dpi.
PDF_RASTER_DPI = 400


def save(fig, stem):
    """Save PDF (vector, Type 42) and 300 dpi PNG preview next to this module."""
    stem = str(HERE / stem)
    fig.savefig(stem + ".pdf", bbox_inches=None, dpi=PDF_RASTER_DPI)
    fig.savefig(stem + ".png", dpi=300, bbox_inches=None)
    plt.close(fig)
