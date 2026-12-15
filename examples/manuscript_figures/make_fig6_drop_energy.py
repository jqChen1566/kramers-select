"""Fig. 6: NdF drop-one energy penalty versus the selection criteria.

Eleven SCF Kramers pairs, natural-pair criteria (docs/M62b_dropone_full.md
section 10.4; reference energy -659.439711537758 Ha).
(a) Selection score (0.3 s_pp + 0.4 I, natural-pair criteria).
(b) |n-1| of the natural-pair occupation.
Pair labels are placed by a deterministic collision-avoiding search; the two
pairs with visually coincident positions (35 and 36) share one label.

Data: data/drop_energy.json.  Output: Fig6_drop_energy.pdf/.png
"""

import json
import math

import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

import figstyle_jctc as fs


def _seg_rect(p0, p1, rect):
    """Liang-Barsky segment/rectangle intersection test."""
    x0, y0 = p0
    x1, y1 = p1
    dx, dy = x1 - x0, y1 - y0
    t0, t1 = 0.0, 1.0
    for p, q in ((-dx, x0 - rect.x0), (dx, rect.x1 - x0),
                 (-dy, y0 - rect.y0), (dy, rect.y1 - y0)):
        if abs(p) < 1e-12:
            if q < 0.0:
                return False
        else:
            t = q / p
            if p < 0:
                if t > t1:
                    return False
                if t > t0:
                    t0 = t
            else:
                if t < t0:
                    return False
                if t < t1:
                    t1 = t
    return True


def _rect_distance(bb, px, py):
    dx = max(bb.x0 - px, 0.0, px - bb.x1)
    dy = max(bb.y0 - py, 0.0, py - bb.y1)
    return math.hypot(dx, dy)


def place_labels(ax, xs, ys, labels, fontsize=fs.MIN_FONT):
    """Deterministic placement of point labels with leader lines.

    Candidate label centres are searched on rings around each point (16
    directions, increasing radius); a candidate is accepted only if the label
    box stays inside the axes, keeps clear of every marker and every other
    label, and its leader line crosses no other label box.
    """
    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    ax_bb = ax.get_window_extent(renderer=renderer)
    px_per_pt = fig.dpi / 72.0
    pts_px = ax.transData.transform(np.column_stack([xs, ys]))

    crowd = []
    edge_dist = []
    for i in range(len(labels)):
        d = np.hypot(pts_px[:, 0] - pts_px[i, 0], pts_px[:, 1] - pts_px[i, 1])
        crowd.append(int(np.sum(d < 28.0 * px_per_pt)))
        px, py = pts_px[i]
        edge_dist.append(min(px - ax_bb.x0, ax_bb.x1 - px,
                             py - ax_bb.y0, ax_bb.y1 - py))
    # Place boundary-constrained labels first, then the most crowded ones.
    order = sorted(range(len(labels)),
                   key=lambda i: (round(edge_dist[i], 1), -crowd[i], i))

    placed = []
    angles = [22.5 * k for k in range(16)]
    radii = [11, 14, 17, 21, 26, 32, 39, 47, 56]
    point_clear = 5.0 * px_per_pt
    label_clear = 2.6 * px_per_pt
    line_clear = 0.6 * px_per_pt

    for i in order:
        x, y = xs[i], ys[i]
        own_px = pts_px[i]
        chosen = None
        for radius in radii:
            for ang in angles:
                dx = radius * math.cos(math.radians(ang))
                dy = radius * math.sin(math.radians(ang))
                text = ax.annotate(labels[i], xy=(x, y), xytext=(dx, dy),
                                   textcoords="offset points", ha="center",
                                   va="center", fontsize=fontsize)
                bb = text.get_window_extent(renderer=renderer)
                text.remove()
                if not (bb.x0 >= ax_bb.x0 + 1.0 and bb.x1 <= ax_bb.x1 - 1.0
                        and bb.y0 >= ax_bb.y0 + 1.0 and bb.y1 <= ax_bb.y1 - 1.0):
                    continue
                if any(_rect_distance(bb, px, py) < point_clear
                       for px, py in pts_px):
                    continue
                if any(bb.x0 - label_clear < other.x1
                       and other.x0 - label_clear < bb.x1
                       and bb.y0 - label_clear < other.y1
                       and other.y0 - label_clear < bb.y1 for other in placed):
                    continue
                center = ((bb.x0 + bb.x1) / 2.0, (bb.y0 + bb.y1) / 2.0)
                crosses = False
                for other in placed:
                    grown = type(other).from_extents(
                        other.x0 - line_clear, other.y0 - line_clear,
                        other.x1 + line_clear, other.y1 + line_clear)
                    if _seg_rect(own_px, center, grown):
                        crosses = True
                        break
                if crosses:
                    continue
                chosen = (dx, dy, bb)
                break
            if chosen is not None:
                break
        if chosen is None:
            print("fallback label:", labels[i])
            chosen = (8.0, 8.0, None)
        dx, dy, bb = chosen
        ax.annotate(
            labels[i], xy=(x, y), xytext=(dx, dy), textcoords="offset points",
            ha="center", va="center", fontsize=fontsize, color="#222222",
            bbox=dict(boxstyle="square,pad=0.10", facecolor="white",
                      edgecolor="none", alpha=1.0),
            arrowprops=dict(arrowstyle="-", color="#7a7a7a", lw=0.55,
                            shrinkA=1.0, shrinkB=3.2),
        )
        if bb is not None:
            placed.append(bb)


def combine_points(ax, xs, ys, pairs, tol_pt=4.5):
    """Merge labels whose markers overlap in display space (distance < tol_pt)."""
    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    pts = ax.transData.transform(np.column_stack([xs, ys]))
    tol_px = tol_pt * fig.dpi / 72.0
    rows = []
    for (px, py), x, y, pair in zip(pts, xs, ys, pairs):
        for row in rows:
            qx, qy = row[3], row[4]
            if math.hypot(px - qx, py - qy) < tol_px:
                row[2] = row[2] + "," + pair
                break
        else:
            rows.append([x, y, pair, px, py])
    for row in rows:
        row[2] = ",".join(sorted(row[2].split(","), key=int))
    return rows


def main():
    fs.apply_style()
    with open(fs.HERE / "data" / "drop_energy.json", "r", encoding="utf-8") as handle:
        data = json.load(handle)

    pairs = [str(p) for p in data["pairs"]]
    score = np.array(data["score"], dtype=float)
    n_occ = np.array(data["n"], dtype=float)
    de = np.array(data["dE_mHa"], dtype=float)
    dev = np.abs(n_occ - 1.0)

    fig, axes = plt.subplots(1, 2, figsize=(17.78 / 2.54, 7.2 / 2.54),
                             sharey=True)
    fig.subplots_adjust(left=0.085, right=0.985, top=0.865, bottom=0.170,
                        wspace=0.10)

    rho_score = spearmanr(de, score).correlation
    rho_n = spearmanr(de, dev).correlation
    panels = [
        (axes[0], score, "Selection score", rho_score, fs.C_SCORE),
        (axes[1], dev, "|n − 1|", rho_n, fs.C_ABSN),
    ]
    for ax, x_values, xlabel, rho, color in panels:
        ax.scatter(x_values, de, s=26, c=color, edgecolors="none", zorder=3)
        ax.set_xlabel(xlabel)
        ax.grid(True, lw=0.4, color="#d0d0d0", zorder=0)
        ax.set_axisbelow(True)
        sign = "+" if rho >= 0 else "−"
        ax.text(0.04, 0.95, f"ρ = {sign}{abs(rho):.2f}", transform=ax.transAxes,
                va="top", ha="left", fontsize=fs.MIN_FONT,
                bbox=dict(boxstyle="square,pad=0.10", facecolor="white",
                          edgecolor="none", alpha=1.0))
        fs.box_axes(ax)

    axes[0].set_xlim(0.06, 0.70)
    axes[0].set_xticks([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
    axes[1].set_xlim(0.0, 1.02)
    axes[1].set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axes[0].set_ylim(-18.0, 86.0)
    axes[0].set_yticks([0, 10, 20, 30, 40, 50, 60, 70, 80])
    axes[0].set_ylabel("ΔE_drop (mHa)")

    for ax, label in [(axes[0], "(a)"), (axes[1], "(b)")]:
        ax.annotate(label, xy=(0, 1), xycoords="axes fraction",
                    xytext=(0.0, 3.0), textcoords="offset points",
                    ha="left", va="bottom", fontsize=10.5, fontweight="bold")

    fig.canvas.draw()

    rows_a = combine_points(axes[0], score, de, pairs)
    place_labels(axes[0], [r[0] for r in rows_a], [r[1] for r in rows_a],
                 [r[2] for r in rows_a])

    rows_b = combine_points(axes[1], dev, de, pairs)
    place_labels(axes[1], [r[0] for r in rows_b], [r[1] for r in rows_b],
                 [r[2] for r in rows_b])

    fs.save(fig, "Fig6_drop_energy")


if __name__ == "__main__":
    main()
