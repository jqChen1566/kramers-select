"""Figure 1: workflow of spinor-resolved active-space selection.

Schematic only; no data. English labels for the manuscript.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

import figstyle


BOXES = [
    (1.0, 72.0, "Relativistic SCF\nspinors (4c/X2C)"),
    (25.5, 72.0, "Kramers pairing\n(selection unit)"),
    (50.0, 72.0, "KRMCSCF\n+ LUCIAREL ($\\Omega=0$)"),
    (74.5, 72.0, "Determinant-resolved\nCI vector (TODSC)"),
    (74.5, 42.0, "Exact 1-RDM/2-RDM\n(active space)"),
    (50.0, 42.0, "Pair criteria:\n$s_{pp}$, $I$, $\\Delta I$"),
    (25.5, 42.0, "j weights and SOC\nparticipation $S_i$"),
    (1.0, 42.0, "Combined score\nand active-space choice"),
]

ARROWS = [
    ((23.3, 79.0), (25.2, 79.0)),
    ((47.8, 79.0), (49.7, 79.0)),
    ((72.3, 79.0), (74.2, 79.0)),
    ((85.5, 64.8), (85.5, 49.2)),
    ((74.2, 49.0), (72.3, 49.0)),
    ((49.7, 49.0), (47.8, 49.0)),
    ((25.2, 49.0), (23.3, 49.0)),
]


def main():
    figstyle.apply_style()
    fig, ax = plt.subplots(figsize=(17.78 / 2.54, 8.0 / 2.54))
    ax.set_xlim(0.0, 100.0)
    ax.set_ylim(8.0, 94.0)
    ax.axis("off")

    width, height = 22.0, 14.0
    for x, y, text in BOXES:
        box = FancyBboxPatch(
            (x, y - height / 2.0),
            width,
            height,
            boxstyle="round,pad=0.6,rounding_size=1.2",
            linewidth=0.8,
            edgecolor=figstyle.BLUE,
            facecolor="white",
        )
        ax.add_patch(box)
        ax.text(
            x + width / 2.0,
            y,
            text,
            ha="center",
            va="center",
            fontsize=8.0,
            color="black",
            linespacing=1.5,
        )

    for start, end in ARROWS:
        arrow = FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            mutation_scale=7,
            linewidth=0.8,
            color=figstyle.GRAY,
            shrinkA=0,
            shrinkB=0,
        )
        ax.add_patch(arrow)

    baseline = FancyBboxPatch(
        (42.0, 14.0),
        32.0,
        7.5,
        boxstyle="round,pad=0.5,rounding_size=1.0",
        linewidth=0.8,
        linestyle="--",
        edgecolor=figstyle.ORANGE,
        facecolor="white",
    )
    ax.add_patch(baseline)
    ax.text(
        58.0,
        17.75,
        "two-level baseline $H(n/2)$\n(occupation-number approximation)",
        ha="center",
        va="center",
        fontsize=8.0,
        color=figstyle.ORANGE,
    )
    arrow = FancyArrowPatch(
        (58.0, 21.8),
        (61.7, 34.6),
        arrowstyle="-|>",
        mutation_scale=6,
        linewidth=0.8,
        linestyle="--",
        color=figstyle.ORANGE,
        shrinkA=0,
        shrinkB=0,
    )
    ax.add_patch(arrow)

    figstyle.save(fig, "Fig1_workflow")


if __name__ == "__main__":
    main()
