"""TOC graphic for cjq21-2: Kramers-pair RDM -> ranked active space.

Size 8.25 cm x 4.45 cm (3.248 in x 1.752 in), Arial >= 8.5 pt throughout.
Output: TOC_cjq21_2.pdf/.png
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.colors import LinearSegmentedColormap

import figstyle_jctc as fs

W_IN = 8.25 / 2.54
H_IN = 4.45 / 2.54


def rect(x0, y0, w, h):
    """Axes rectangle from inch coordinates (origin bottom-left)."""
    return [x0 / W_IN, y0 / H_IN, w / W_IN, h / H_IN]


def main():
    fs.apply_style()
    fig = plt.figure(figsize=(W_IN, H_IN))
    fig.patch.set_facecolor("white")

    # ---------------- left: Kramers pair and 4x4 pair RDM ----------------
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, W_IN)
    ax.set_ylim(0.0, H_IN)
    ax.axis("off")

    box = FancyBboxPatch(
        (0.20, 0.80), 0.40, 0.84,
        boxstyle="round,pad=0,rounding_size=0.06",
        facecolor="white", edgecolor=fs.MIDGRAY, lw=0.7, zorder=1,
    )
    ax.add_patch(box)
    # Two spinors of a Kramers pair.
    ax.add_patch(FancyArrowPatch(
        (0.32, 0.92), (0.32, 1.52), arrowstyle="-|>", mutation_scale=8,
        color=fs.BLUE, lw=1.8, zorder=3,
    ))
    ax.add_patch(FancyArrowPatch(
        (0.48, 1.52), (0.48, 0.92), arrowstyle="-|>", mutation_scale=8,
        color=fs.VERMILLION, lw=1.8, zorder=3,
    ))
    ax.text(0.40, 0.70, "Kramers\npair", ha="center", va="top",
            fontsize=8.5, color="black", linespacing=1.30)

    # 4x4 pair density matrix (drawn as vector rectangles, no embedded bitmap).
    axm = fig.add_axes(rect(0.78, 0.95, 0.38, 0.38))
    matrix = np.array([
        [0.02, 0.00, 0.00, 0.00],
        [0.00, 0.21, 0.08, 0.00],
        [0.00, 0.08, 0.21, 0.00],
        [0.00, 0.00, 0.00, 0.48],
    ])
    cmap = LinearSegmentedColormap.from_list("toc_blues", ["#F3F8FC", "#0072B2"])
    axm.set_xlim(-0.5, 3.5)
    axm.set_ylim(3.5, -0.5)
    axm.set_aspect("equal")
    axm.axis("off")
    for row in range(4):
        for col in range(4):
            axm.add_patch(plt.Rectangle(
                (col - 0.5, row - 0.5), 1.0, 1.0,
                facecolor=cmap(min(1.0, matrix[row, col] / 0.6)),
                edgecolor="white", linewidth=0.5,
            ))
    axm.add_patch(plt.Rectangle(
        (-0.5, -0.5), 4.0, 4.0, fill=False, edgecolor=fs.MIDGRAY, linewidth=0.6,
    ))
    ax.text(0.97, 0.86, "4×4 pair\nRDM", ha="center", va="top",
            fontsize=8.5, color="black", linespacing=1.30)

    # ---------------- right: ranked pair scores ----------------
    ax2 = fig.add_axes(rect(1.40, 0.36, 1.72, 1.36))
    scores = np.array([0.68, 0.62, 0.55, 0.49, 0.43, 0.22, 0.18, 0.14, 0.10, 0.07])
    shells = ["f", "f", "f", "s", "d", "p", "p", "f", "d", "p"]
    ypos = np.arange(len(scores))
    colors = [fs.BLUE if i < 5 else fs.GRAY for i in range(len(scores))]
    ax2.barh(ypos, scores, height=0.68, color=colors, edgecolor="none", zorder=2)
    ax2.set_yticks(ypos)
    ax2.set_yticklabels(shells, fontsize=8.5)
    ax2.set_ylim(-0.6, len(scores) - 0.4)
    ax2.invert_yaxis()
    ax2.set_xlim(0.0, 0.75)
    ax2.set_xticks([])
    ax2.tick_params(axis="y", length=0, pad=1.5)
    ax2.set_xlabel("selection score", fontsize=8.5, labelpad=1.5)

    cut = scores[4]
    ax2.axvline(cut, color=fs.BLUE, lw=0.8, linestyle=(0, (3, 2)), zorder=1)
    ax2.text(cut + 0.02, 7.4, "active space", fontsize=8.5, color=fs.BLUE,
             ha="left", va="center")
    for spine in ax2.spines.values():
        spine.set_edgecolor(fs.MIDGRAY)
        spine.set_linewidth(0.6)
    ax2.tick_params(axis="x", length=0)
    ax2.tick_params(axis="y", direction="in")

    # ---------------- headline ----------------
    fig.text(0.5, 0.035 / H_IN,
             "Kramers-pair entanglement selects relativistic active spaces",
             ha="center", va="bottom", fontsize=8.5, color="black")

    fs.save(fig, "TOC_cjq21_2")


if __name__ == "__main__":
    main()
