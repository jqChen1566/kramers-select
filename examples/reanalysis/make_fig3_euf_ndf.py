"""Merged Figure 3: EuF criteria (a, b) and NdF identification (c, d)."""

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import figstyle

HERE = os.path.dirname(os.path.abspath(__file__))


def euF_panels(axes, data):
    index = np.arange(len(data))
    exact = np.array([record["s_pair"] for record in data])
    two_level = np.array([record["two_level"] for record in data])
    information = np.array([record["I"] for record in data])
    colors = [figstyle.GRAY if record["group"] == "near_mf" else figstyle.BLUE for record in data]

    ax = axes[0]
    width = 0.38
    ax.bar(index - width / 2, exact, width, color=figstyle.BLUE, label="exact 2-RDM")
    ax.bar(
        index + width / 2,
        two_level,
        width,
        color=figstyle.LIGHTGRAY,
        edgecolor=figstyle.GRAY,
        linewidth=0.8,
        label="two-level $H(n/2)$",
    )
    ax.set_xticks(index)
    ax.set_xticklabels([str(record["pair"]) for record in data])
    ax.set_xlabel("Kramers pair")
    ax.set_ylabel("Pair entropy $s_{pp}$ (nats)")
    ax.set_title("EuF, CAS(8,8)", loc="left", pad=6)
    ax.text(-0.16, 1.06, "(a)", transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.02), borderaxespad=0.0, handlelength=1.2, columnspacing=1.0)
    ax.set_ylim(0.0, 1.6)

    ax = axes[1]
    ax.bar(index, information, 0.55, color=colors)
    for position, record in zip(index, data):
        if record["group"] == "near_mf":
            ax.text(position, 0.02, "$\\approx 0$", ha="center", va="bottom", fontsize=8.0)
    ax.set_xticks(index)
    ax.set_xticklabels([str(record["pair"]) for record in data])
    ax.set_xlabel("Kramers pair")
    ax.set_ylabel("Mutual information $I$ (nats)")
    ax.set_title("EuF, CAS(8,8)", loc="left", pad=6)
    ax.text(-0.16, 1.06, "(b)", transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")
    ax.set_ylim(0.0, 0.85)
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=figstyle.GRAY),
        plt.Rectangle((0, 0), 1, 1, color=figstyle.BLUE),
    ]
    ax.legend(
        handles,
        ["near mean-field", "strong mutual information"],
        loc="upper center",
        ncol=2,
    )


def ndf_panels(axes, data):
    ax = axes[0]
    series = [
        ("ECP, 8 pairs", data["natural_occupations"]["ECP 8 pairs"], figstyle.BLUE, -0.27),
        ("AE, 8 pairs", data["natural_occupations"]["AE 8 pairs"], figstyle.ORANGE, 0.0),
        ("AE, 7 pairs", data["natural_occupations"]["AE 7 pairs"], figstyle.GRAY, 0.27),
    ]
    for label, values, color, shift in series:
        positions = np.arange(len(values)) + shift
        ax.bar(positions, values, 0.25, color=color, label=label)
    ax.set_xticks(np.arange(8))
    ax.set_xticklabels([str(index + 1) for index in range(8)])
    ax.set_xlabel("Kramers pair")
    ax.set_ylabel("Natural pair occupation")
    ax.set_title("NdF natural occupations", loc="left")
    ax.text(-0.16, 1.06, "(c)", transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")
    ax.set_ylim(0.0, 2.1)
    ax.legend(loc="upper right")
    ax.text(6.7, 0.62, "4f$^4$6s$^1$\n(local minimum)", ha="center", fontsize=8.0, color=figstyle.GRAY)

    ax = axes[1]
    omega = data["omega_scan_ecp8"]
    labels = list(omega.keys())
    reference = min(omega.values())
    relative = [(omega[key] - reference) * 1000.0 for key in labels]
    positions = np.arange(len(labels))
    ax.bar(positions, relative, 0.5, color=figstyle.BLUE)
    for position, value in zip(positions, relative):
        ax.text(position, value + 0.6, f"{value:.1f}", ha="center", va="bottom", fontsize=8.0)

    ae_omegas = data.get("ae_omegas", {})
    ae_keys = list(ae_omegas.keys())
    ae_positions = []
    ae_values = []
    if ae_keys:
        ae_reference = min(ae_omegas.values())
        ae_positions = list(len(labels) + 1 + np.arange(len(ae_keys)))
        ae_values = [(ae_omegas[key] - ae_reference) * 1000.0 for key in ae_keys]
        ax.bar(ae_positions, ae_values, 0.5, color=figstyle.ORANGE)
        for position, value in zip(ae_positions, ae_values):
            ax.text(position, value + 0.6, f"{value:.1f}", ha="center", va="bottom", fontsize=8.0)
        seven_reference = ae_reference
    else:
        seven_reference = data["ae_energies"]["8 pairs"]

    seven_position = len(labels) + 1 + len(ae_keys)
    seven_relative = (data["ae_energies"]["7 pairs"] - seven_reference) * 1000.0
    ax.bar(seven_position, seven_relative, 0.5, color=figstyle.GRAY)
    ax.text(
        seven_position,
        seven_relative + 0.6,
        f"{seven_relative:.1f}",
        ha="center",
        va="bottom",
        fontsize=8.0,
    )

    tick_positions = list(positions) + ae_positions + [seven_position]
    tick_labels = [r"$\Omega$=" + key for key in labels] + [
        "AE " + key for key in ae_keys
    ] + ["AE 7p"]
    ax.set_xticks(tick_positions)
    ax.set_xticklabels(tick_labels, rotation=30, ha="right", fontsize=7)
    ax.tick_params(axis="x", pad=6)
    ax.set_ylabel("Relative energy (mHartree)")
    ax.set_title("NdF relative energies", loc="left")
    ax.text(-0.16, 1.06, "(d)", transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")
    ax.set_ylim(0.0, 40.0)
    ax.text(1.8, 35.0, "ECP, 8 pairs", ha="center", fontsize=8.0, color=figstyle.BLUE)
    ax.text(
        seven_position,
        seven_relative - 2.0,
        "4f$^4$6s$^1$",
        ha="center",
        va="top",
        fontsize=8.0,
        color="black",
        rotation=90,
    )


def main():
    figstyle.apply_style()
    with open(os.path.join(HERE, "data", "figure_data.json"), "r", encoding="utf-8") as handle:
        data = json.load(handle)

    fig, axes = plt.subplots(2, 2, figsize=(17.78 / 2.54, 13.4 / 2.54))
    euF_panels(axes[0], data["euf"]["pairs"])
    ndf_panels(axes[1], data["ndf"])

    fig.tight_layout(h_pad=2.4, w_pad=1.8, rect=(0.0, 0.0, 1.0, 0.97))
    figstyle.save(fig, "Fig3_EuF_NdF_merged")


if __name__ == "__main__":
    main()
