"""Figure 6: CeF3 eight- versus ten-pair window closure."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent

BLUE = "#0072B2"
GRAY = "#999999"
ORANGE = "#E69F00"


def main():
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["Times New Roman", "DejaVu Serif"],
            "font.size": 8,
            "mathtext.fontset": "stix",
            "axes.linewidth": 0.7,
            "xtick.direction": "in",
            "ytick.direction": "in",
        }
    )

    fig, axes = plt.subplots(1, 2, figsize=(17.78 / 2.54, 7.0 / 2.54))

    ax = axes[0]
    labels = ["8 pairs", "10 pairs"]
    excess = np.array([0.0157, 0.00035])
    small = np.array([0.0882, 0.1633])
    x = np.arange(2)
    ax.bar(x, excess, 0.5, color=BLUE, label=r"main-pair excess over $\ln2$")
    ax.bar(x, small, 0.5, bottom=excess, color=GRAY,
           label="small-occupation sum")
    for position, total in zip(x, excess + small):
        ax.text(position, total + 0.004, f"{total:.3f}", ha="center",
                va="bottom", fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("4f correlation entropy (nats)")
    ax.set_ylim(0.0, 0.20)
    ax.set_title("(a) 4f entropy partition", loc="left", pad=4)
    ax.legend(loc="upper left", frameon=False, fontsize=7.5)

    ax = axes[1]
    x = np.arange(2)
    width = 0.34
    s_values = [0.0585, (0.0491 + 0.0493 + 0.0542) / 3.0]
    i_values = [0.0349, 0.0051]
    ax.bar(x - width / 2, s_values, width, color=BLUE, label=r"$s_{pp}$")
    ax.bar(x + width / 2, i_values, width, color=ORANGE, label=r"$I$")
    for position, value in zip(x - width / 2, s_values):
        ax.text(position, value + 0.0015, f"{value:.4f}", ha="center",
                va="bottom", fontsize=7.5)
    for position, value in zip(x + width / 2, i_values):
        ax.text(position, value + 0.0015, f"{value:.4f}", ha="center",
                va="bottom", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Ligand F 2p$\\sigma$ metric (nats)")
    ax.set_ylim(0.0, 0.075)
    ax.set_title("(b) Ligand metrics", loc="left", pad=4)
    ax.legend(loc="upper right", frameon=False)

    fig.tight_layout(w_pad=1.8)
    fig.savefig(HERE / "Fig_CeF3_closure.pdf")
    fig.savefig(HERE / "Fig_CeF3_closure.png", dpi=300)


if __name__ == "__main__":
    main()
