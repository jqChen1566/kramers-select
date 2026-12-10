"""Shared matplotlib style for the cjq21-2 figures.

Times New Roman text, STIX mathematics, 8 pt base size, closed box axes with
inward ticks, Okabe-Ito colour-blind-safe palette, vector PDF + 300 dpi PNG.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Okabe-Ito colour-blind-safe palette.
BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
VERMILLION = "#D55E00"
PURPLE = "#CC79A7"
SKY = "#56B4E9"
YELLOW = "#F0E442"
GRAY = "#999999"
LIGHTGRAY = "#D9D9D9"


def apply_style():
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
            "mathtext.fontset": "stix",
            "font.size": 8,
            "axes.labelsize": 8,
            "axes.titlesize": 8,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "legend.fontsize": 8,
            "legend.frameon": False,
            "axes.linewidth": 0.7,
            "axes.spines.top": True,
            "axes.spines.right": True,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.major.width": 0.7,
            "ytick.major.width": 0.7,
            "xtick.minor.width": 0.5,
            "ytick.minor.width": 0.5,
            "xtick.major.size": 3.2,
            "ytick.major.size": 3.2,
            "xtick.minor.size": 1.8,
            "ytick.minor.size": 1.8,
            "xtick.minor.visible": True,
            "ytick.minor.visible": True,
            "lines.linewidth": 1.0,
            "lines.markersize": 4.0,
            "patch.linewidth": 0.8,
            "savefig.bbox": "standard",
            "savefig.pad_inches": 0.02,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def save(fig, stem):
    fig.savefig(stem + ".pdf", bbox_inches=None)
    fig.savefig(stem + ".png", dpi=300, bbox_inches=None)
