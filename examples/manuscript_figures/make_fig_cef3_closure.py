"""Figure CeF3: eight- versus ten-pair window convergence in the time-reversal-averaged
natural-spinor basis.

(a) Partition of the 4f correlation entropy into the main-pair excess over
    ln 2 and the sum over small-occupation pairs.
(b) Ligand F 2p sigma metrics s_pair and I for the eight- and ten-pair active spaces.

Data: data/cef3_closure.json.  Output: Fig_CeF3_closure.pdf/.png
"""

import json

import numpy as np
import matplotlib.pyplot as plt

import figstyle_jctc as fs


def main():
    fs.apply_style()
    with open(fs.HERE / "data" / "cef3_closure.json", "r", encoding="utf-8") as handle:
        data = json.load(handle)

    labels = data["pairs"]
    excess = np.array(data["main_pair_excess"], dtype=float)
    small = np.array(data["small_occupation_sum"], dtype=float)
    s_values = np.array(data["ligand_s_pp"], dtype=float)
    i_values = np.array(data["ligand_I"], dtype=float)

    fig, axes = plt.subplots(1, 2, figsize=(17.78 / 2.54, 7.0 / 2.54))
    fig.subplots_adjust(left=0.08, right=0.985, top=0.855, bottom=0.155, wspace=0.24)

    ax = axes[0]
    x = np.arange(len(labels))
    ax.bar(x, excess, 0.5, color=fs.C_EXACT, label="main-pair excess over ln 2")
    ax.bar(x, small, 0.5, bottom=excess, color=fs.GRAY,
           label="small-occupation sum")
    for position, total in zip(x, excess + small):
        ax.text(position, total + 0.004, f"{total:.3f}", ha="center",
                va="bottom", fontsize=fs.MIN_FONT)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("4f correlation entropy (nats)")
    ax.set_ylim(0.0, 0.24)
    ax.set_yticks([0.0, 0.05, 0.10, 0.15, 0.20])
    ax.set_yticklabels(["0.00", "0.05", "0.10", "0.15", "0.20"])
    ax.legend(loc="upper left", borderaxespad=0.4, handlelength=1.2,
              handletextpad=0.5, labelspacing=0.35)
    fs.box_axes(ax)
    fs.panel_label(ax, "(a)", "4f entropy partition")

    ax = axes[1]
    x = np.arange(len(labels))
    width = 0.34
    ax.bar(x - width / 2, s_values, width, color=fs.C_SPP, label="s_pair")
    ax.bar(x + width / 2, i_values, width, color=fs.C_I, label="I")
    for position, value in zip(x - width / 2, s_values):
        ax.text(position, value + 0.002, f"{value:.4f}", ha="center",
                va="bottom", fontsize=fs.MIN_FONT)
    for position, value in zip(x + width / 2, i_values):
        ax.text(position, value + 0.002, f"{value:.4f}", ha="center",
                va="bottom", fontsize=fs.MIN_FONT)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Ligand F 2pσ metric (nats)")
    ax.set_ylim(0.0, 0.085)
    ax.set_yticks([0.0, 0.02, 0.04, 0.06, 0.08])
    ax.set_yticklabels(["0.00", "0.02", "0.04", "0.06", "0.08"])
    ax.legend(loc="upper right", borderaxespad=0.4, handlelength=1.2,
              handletextpad=0.5, labelspacing=0.35)
    fs.box_axes(ax)
    fs.panel_label(ax, "(b)", "Ligand metrics")

    fs.save(fig, "Fig_CeF3_closure")


if __name__ == "__main__":
    main()
