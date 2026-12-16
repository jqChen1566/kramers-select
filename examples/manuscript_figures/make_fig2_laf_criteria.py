"""Figure S-LaF: LaF CAS(8,8) pair criteria in the natural spinor basis.

(a) Pair entropy s_pair from the CI-exact 2-RDM and the two-level H(n/2) model.
(b) Intra-pair mutual information I.

Data: data/figure_data.json (laf.pairs).  Output: Fig2_LaF_criteria.pdf/.png
"""

import json

import numpy as np
import matplotlib.pyplot as plt

import figstyle_jctc as fs


def main():
    fs.apply_style()
    with open(fs.HERE / "data" / "figure_data.json", "r", encoding="utf-8") as handle:
        data = json.load(handle)["laf"]["pairs"]

    index = np.arange(len(data))
    exact = np.array([record["s_pair"] for record in data])
    two_level = np.array([record["two_level"] for record in data])
    information = np.array([record["I"] for record in data])
    pairs = [str(record["pair"]) for record in data]

    fig, axes = plt.subplots(1, 2, figsize=(17.78 / 2.54, 7.0 / 2.54))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.855, bottom=0.175, wspace=0.24)

    ax = axes[0]
    width = 0.36
    ax.bar(index - width / 2, exact, width, color=fs.C_EXACT, label="CI-exact 2-RDM")
    ax.bar(
        index + width / 2,
        two_level,
        width,
        color=fs.C_TWO_LEVEL_FILL,
        edgecolor=fs.C_TWO_LEVEL_EDGE,
        linewidth=0.8,
        label="two-level H(n/2)",
    )
    ax.set_xticks(index)
    ax.set_xticklabels(pairs)
    ax.set_xlabel("Kramers pair")
    ax.set_ylabel("Pair entropy s_pair (nats)")
    ax.set_ylim(0.0, 0.42)
    ax.set_yticks([0.0, 0.1, 0.2, 0.3, 0.4])
    ax.set_yticklabels(["0.0", "0.1", "0.2", "0.3", "0.4"])
    ax.yaxis.set_minor_locator(plt.MultipleLocator(0.05))
    ax.tick_params(axis="y", which="minor", direction="in")
    ax.legend(loc="upper left", borderaxespad=0.4, handlelength=1.2,
              handletextpad=0.5, labelspacing=0.35)
    fs.box_axes(ax)
    fs.panel_label(ax, "(a)", "LaF, CAS(8,8)")

    ax = axes[1]
    ax.bar(index, information, 0.55, color=fs.C_I)
    ax.set_xticks(index)
    ax.set_xticklabels(pairs)
    ax.set_xlabel("Kramers pair")
    ax.set_ylabel("Mutual information I = ΔI (nats)")
    ax.set_ylim(0.0, 0.32)
    ax.set_yticks([0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30])
    ax.set_yticklabels(["0.00", "0.05", "0.10", "0.15", "0.20", "0.25", "0.30"])
    fs.box_axes(ax)
    fs.panel_label(ax, "(b)", "LaF, CAS(8,8)")

    fs.save(fig, "Fig2_LaF_criteria")


if __name__ == "__main__":
    main()
