"""Figure 4: determinant counts and per-macro-iteration cost of the GAS designs."""

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import figstyle

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    figstyle.apply_style()
    with open(os.path.join(HERE, "data", "figure_data.json"), "r", encoding="utf-8") as handle:
        cases = json.load(handle)["gas"]["cases"]

    names = [case["name"] for case in cases]
    determinants = [case["determinants"] for case in cases]

    fig, axes = plt.subplots(1, 2, figsize=(17.78 / 2.54, 7.0 / 2.54))

    ax = axes[0]
    index = np.arange(len(cases))
    ax.bar(index, determinants, 0.5, color=figstyle.BLUE)
    ax.set_yscale("log")
    ax.set_xticks(index)
    ax.set_xticklabels(names, rotation=12, ha="right")
    ax.set_ylabel("Determinants (symmetry-reduced)")
    ax.set_title("CI dimension", loc="left")
    ax.text(-0.10, 1.02, "(a)", transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")
    ax.set_ylim(100.0, 30000.0)
    for position, value in zip(index, determinants):
        ax.text(position, value * 1.25, f"{value}", ha="center", va="bottom", fontsize=8.0)
    combinatorial = cases[2].get("combinatorial")
    if combinatorial:
        ax.axhline(combinatorial, color=figstyle.GRAY, linewidth=0.8, linestyle=":")
        ax.text(
            2.02,
            combinatorial * 1.15,
            f"combinatorial bound {combinatorial}",
            ha="right",
            va="bottom",
            fontsize=8.0,
            color=figstyle.GRAY,
        )

    ax = axes[1]
    low = cases[2]["time_per_iteration_min_low"]
    high = cases[2]["time_per_iteration_min_high"]
    simple_times = [cases[0]["time_per_iteration_min"], cases[1]["time_per_iteration_min"]]
    ax.bar([0, 1], simple_times, 0.5, color=figstyle.BLUE)
    ax.bar([2], [high - low], 0.5, bottom=[low], color=figstyle.ORANGE)
    ax.set_yscale("log")
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(names, rotation=12, ha="right")
    ax.set_ylabel("Wall time per macro iteration (min)")
    ax.set_title("Cost per macro iteration", loc="left")
    ax.text(-0.10, 1.02, "(b)", transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")
    ax.set_ylim(0.5, 60.0)
    ax.text(0, simple_times[0] * 1.25, f"{simple_times[0]:.1f}", ha="center", va="bottom", fontsize=8.0)
    ax.text(1, simple_times[1] * 1.25, f"{simple_times[1]:.1f}", ha="center", va="bottom", fontsize=8.0)
    ax.text(2, high * 1.25, f"{low:.1f}-{high:.1f}", ha="center", va="bottom", fontsize=8.0)
    ax.text(
        0.03,
        0.96,
        "full GAS pilot measured under\nsystem load $\\approx 113$",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=8.0,
        color=figstyle.ORANGE,
    )

    fig.tight_layout(w_pad=1.8)
    figstyle.save(fig, "Fig4_GAS_cost")


if __name__ == "__main__":
    main()
