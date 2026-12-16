"""Merged Figure 3: EuF pair criteria (a, b) and NdF identification (c, d).

(a) EuF pair entropy s_pair (CI-exact 2-RDM versus two-level H(n/2)).
(b) EuF mutual information I (near-mean-field versus strong correlation).
(c) NdF natural Kramers-pair occupations for the ECP 8-pair, AE 8-pair and
    AE 7-pair windows.
(d) NdF relative energies: ECP 8-pair Omega scan, AE 8-pair (Omega = 1/2,
    9/2) and AE 7-pair comparison.

Data: data/figure_data.json.  Output: Fig3_EuF_NdF_merged.pdf/.png
"""

import json

import numpy as np
import matplotlib.pyplot as plt

import figstyle_jctc as fs


def euf_panels(axes, data):
    index = np.arange(len(data))
    exact = np.array([record["s_pair"] for record in data])
    two_level = np.array([record["two_level"] for record in data])
    information = np.array([record["I"] for record in data])
    pairs = [str(record["pair"]) for record in data]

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
    ax.set_ylim(0.0, 1.82)
    ax.set_yticks([0.0, 0.5, 1.0, 1.5])
    ax.set_yticklabels(["0.0", "0.5", "1.0", "1.5"])
    ax.legend(loc="upper center", ncol=2, borderaxespad=0.35,
              handlelength=1.2, handletextpad=0.45, columnspacing=1.0)
    fs.box_axes(ax)
    fs.panel_label(ax, "(a)", "EuF, CAS(8,8)")

    ax = axes[1]
    colors = [fs.GRAY if record["group"] == "near_mf" else fs.C_I for record in data]
    ax.bar(index, information, 0.55, color=colors)
    for position, record in zip(index, data):
        if record["group"] == "near_mf":
            ax.text(position, 0.02, "≈ 0", ha="center", va="bottom",
                    fontsize=fs.MIN_FONT)
    ax.set_xticks(index)
    ax.set_xticklabels(pairs)
    ax.set_xlabel("Kramers pair")
    ax.set_ylabel("Mutual information I (nats)")
    ax.set_ylim(0.0, 1.0)
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax.set_yticklabels(["0.0", "0.2", "0.4", "0.6", "0.8"])
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=fs.GRAY),
        plt.Rectangle((0, 0), 1, 1, color=fs.C_I),
    ]
    ax.legend(handles, ["near mean-field", "strong mutual information"],
              loc="upper left", borderaxespad=0.4, handlelength=1.2,
              handletextpad=0.45, labelspacing=0.35)
    fs.box_axes(ax)
    fs.panel_label(ax, "(b)", "EuF, CAS(8,8)")


def ndf_panels(axes, data):
    ax = axes[0]
    series = [
        ("ECP, 8 pairs", data["natural_occupations"]["ECP 8 pairs"], fs.C_ECP, -0.27),
        ("AE, 8 pairs", data["natural_occupations"]["AE 8 pairs"], fs.C_AE8, 0.0),
        ("AE, 7 pairs", data["natural_occupations"]["AE 7 pairs"], fs.C_AE7, 0.27),
    ]
    for label, values, color, shift in series:
        positions = np.arange(len(values)) + shift
        ax.bar(positions, values, 0.25, color=color, label=label)
    ax.set_xticks(np.arange(8))
    ax.set_xticklabels([str(i + 1) for i in range(8)])
    ax.set_xlabel("Kramers pair")
    ax.set_ylabel("Natural pair occupation")
    ax.set_ylim(0.0, 2.15)
    ax.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0])
    ax.set_yticklabels(["0.0", "0.5", "1.0", "1.5", "2.0"])
    ax.legend(loc="upper right", borderaxespad=0.4, handlelength=1.2,
              handletextpad=0.45, labelspacing=0.35)
    ax.text(5.95, 0.78, "4f⁴6s¹\n(local minimum)", ha="center", va="center",
            fontsize=fs.MIN_FONT, color=fs.MIDGRAY, linespacing=1.40)
    fs.box_axes(ax)
    fs.panel_label(ax, "(c)", "NdF natural occupations")

    ax = axes[1]
    omega = data["omega_scan_ecp8"]
    labels = list(omega.keys())
    reference = min(omega.values())
    relative = [(omega[key] - reference) * 1000.0 for key in labels]
    positions = np.arange(len(labels))
    ax.bar(positions, relative, 0.5, color=fs.C_ECP)
    for position, value in zip(positions, relative):
        ax.text(position, value + 0.8, f"{value:.1f}", ha="center", va="bottom",
                fontsize=fs.MIN_FONT)

    ae_omegas = data.get("ae_omegas", {})
    ae_keys = list(ae_omegas.keys())
    ae_positions = []
    ae_values = []
    if ae_keys:
        ae_reference = min(ae_omegas.values())
        ae_positions = list(len(labels) + 1 + np.arange(len(ae_keys)))
        ae_values = [(ae_omegas[key] - ae_reference) * 1000.0 for key in ae_keys]
        ax.bar(ae_positions, ae_values, 0.5, color=fs.C_AE8)
        for position, value in zip(ae_positions, ae_values):
            ax.text(position, value + 0.8, f"{value:.1f}", ha="center",
                    va="bottom", fontsize=fs.MIN_FONT)
        seven_reference = ae_reference
    else:
        seven_reference = data["ae_energies"]["8 pairs"]

    seven_position = len(labels) + 1 + len(ae_keys)
    seven_relative = (data["ae_energies"]["7 pairs"] - seven_reference) * 1000.0
    ax.bar(seven_position, seven_relative, 0.5, color=fs.C_AE7)
    ax.text(seven_position, seven_relative + 0.8, f"{seven_relative:.1f}",
            ha="center", va="bottom", fontsize=fs.MIN_FONT)

    tick_positions = list(positions) + ae_positions + [seven_position]
    tick_labels = [f"ECP\n{key}" for key in labels] + [
        f"AE\n{key}" for key in ae_keys
    ] + ["AE\n7p"]
    ax.set_xticks(tick_positions)
    ax.set_xticklabels(tick_labels, linespacing=1.32)
    ax.tick_params(axis="x", labelsize=fs.MIN_FONT)
    ax.set_xlim(-0.7, 8.95)
    ax.set_ylim(0.0, 40.0)
    ax.set_yticks([0, 10, 20, 30, 40])
    ax.set_ylabel("Relative energy (mHa)")
    ax.text(2.0, 37.2, "ECP, 8 pairs", ha="center", va="center",
            fontsize=fs.MIN_FONT, color=fs.C_ECP)
    ax.text(7.0, 37.2, "AE", ha="center", va="center",
            fontsize=fs.MIN_FONT, color=fs.DARKGRAY)
    ax.text(8.52, 16.6, "4f⁴6s¹", ha="center", va="center", rotation=90,
            fontsize=fs.MIN_FONT, color=fs.DARKGRAY)
    fs.box_axes(ax)
    fs.panel_label(ax, "(d)", "NdF relative energies")


def main():
    fs.apply_style()
    with open(fs.HERE / "data" / "figure_data.json", "r", encoding="utf-8") as handle:
        data = json.load(handle)

    fig, axes = plt.subplots(2, 2, figsize=(17.78 / 2.54, 13.4 / 2.54))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.945, bottom=0.095,
                        hspace=0.40, wspace=0.26)
    euf_panels(axes[0], data["euf"]["pairs"])
    ndf_panels(axes[1], data["ndf"])

    fs.save(fig, "Fig3_EuF_NdF_merged")


if __name__ == "__main__":
    main()
