"""Figure 1: workflow of spinor-resolved active-space selection.

Schematic only; no data.  Arial 9.5 pt labels, 17.78 cm x 6.8 cm.
Output: Fig1_workflow.pdf/.png
"""

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

import figstyle_jctc as fs

W_CM = 17.78
H_CM = 6.8

BOX_W = 3.9575
BOX_H = 1.30
GAP = 0.45
MARGIN = 0.30
ROW1_Y = 5.75
ROW2_Y = 3.45


def box_centers():
    xs = []
    for i in range(4):
        xs.append(MARGIN + BOX_W / 2.0 + i * (BOX_W + GAP))
    return xs


def main():
    fs.apply_style()
    fig = plt.figure(figsize=(W_CM / 2.54, H_CM / 2.54))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, W_CM)
    ax.set_ylim(0.0, H_CM)
    ax.axis("off")

    xs = box_centers()

    row1 = [
        "Relativistic SCF\nspinors (4c/X2C)",
        "Kramers pairing\n(selection unit)",
        "KRMCSCF\n+ LUCIAREL (Ω = 0)",
        "Determinant-resolved\nCI vector (TODSC)",
    ]
    row2 = [
        "Combined score\nand active-space choice",
        "j weights and SOC\nparticipation S_i",
        "Pair criteria:\ns_pp, I, ΔI",
        "Exact 1-RDM/2-RDM\n(active space)",
    ]

    for col, text in enumerate(row1):
        draw_box(ax, xs[col], ROW1_Y, text)
    for col, text in enumerate(row2):
        draw_box(ax, xs[col], ROW2_Y, text)

    # Top row arrows left to right.
    for col in range(3):
        x0 = xs[col] + BOX_W / 2.0 + 0.05
        x1 = xs[col + 1] - BOX_W / 2.0 - 0.05
        arrow(ax, (x0, ROW1_Y), (x1, ROW1_Y), fs.DARKGRAY, "-")
    # Vertical arrow from column 4 top row to column 4 bottom row.
    arrow(ax, (xs[3], ROW1_Y - BOX_H / 2.0 - 0.05),
          (xs[3], ROW2_Y + BOX_H / 2.0 + 0.05), fs.DARKGRAY, "-")
    # Bottom row arrows right to left.
    for col in range(3, 0, -1):
        x0 = xs[col] - BOX_W / 2.0 - 0.05
        x1 = xs[col - 1] + BOX_W / 2.0 + 0.05
        arrow(ax, (x0, ROW2_Y), (x1, ROW2_Y), fs.DARKGRAY, "-")

    # Two-level baseline below the "Pair criteria" box (column 3).
    base_w, base_h = 7.2, 1.12
    bx = xs[2]
    by = 1.52
    baseline = FancyBboxPatch(
        (bx - base_w / 2.0, by - base_h / 2.0), base_w, base_h,
        boxstyle="round,pad=0,rounding_size=0.12", linewidth=0.9,
        linestyle=(0, (3.0, 2.0)), edgecolor=fs.MIDGRAY, facecolor="white",
    )
    ax.add_patch(baseline)
    ax.text(
        bx, by,
        "two-level baseline H(n/2)\n(occupation-number approximation)",
        ha="center", va="center", fontsize=9.5, color=fs.DARKGRAY,
        linespacing=1.35,
    )
    arrow(ax, (bx, by + base_h / 2.0 + 0.06),
          (bx, ROW2_Y - BOX_H / 2.0 - 0.06), fs.MIDGRAY, "--")

    fs.save(fig, "Fig1_workflow")


def draw_box(ax, cx, cy, text):
    patch = FancyBboxPatch(
        (cx - BOX_W / 2.0, cy - BOX_H / 2.0), BOX_W, BOX_H,
        boxstyle="round,pad=0,rounding_size=0.12", linewidth=0.9,
        edgecolor=fs.BLUE, facecolor="white",
    )
    ax.add_patch(patch)
    ax.text(cx, cy, text, ha="center", va="center", fontsize=9.5,
            color="black", linespacing=1.35)


def arrow(ax, start, end, color, style):
    patch = FancyArrowPatch(
        start, end, arrowstyle="-|>", mutation_scale=9.0, linewidth=0.9,
        linestyle=style, color=color, shrinkA=0.0, shrinkB=0.0,
    )
    ax.add_patch(patch)


if __name__ == "__main__":
    main()
