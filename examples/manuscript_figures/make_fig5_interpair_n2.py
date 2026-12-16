"""Merged Figure 5: inter-pair mutual-information networks (a, b) and the N2
ten-pair heat map (c).

(a) EuF active-space network, (b) NdF active-space network: circular layout
grouped by dominant shell, node area proportional to s_pair, edge width
proportional to I_inter (edges with I_inter >= 0.1 x panel maximum drawn); each
Kramers pair is annotated with its real spinor-orbital |psi| = 0.05 a.u.
isosurface thumbnail on the outer ring (icons from make_fig5_orbitals.py).
(c) N2 ten-pair candidate-set heat map, colour I_inter (nats); the
3sigma_g--3sigma_u edge is outlined.

Data: data/interpair.json.  Output: Fig5_interpair_N2_merged.pdf/.png
"""

import json
import math
import re

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from PIL import Image

import figstyle_jctc as fs

W_CM = 17.78
NET_SIZE = 8.00          # square network axes (cm)
TOP_PAD = 0.60
GAP_NET_HEAT = 0.45
HEAT_SIZE = 7.8
BOTTOM_PAD = 1.20
H_CM = TOP_PAD + NET_SIZE + GAP_NET_HEAT + HEAT_SIZE + BOTTOM_PAD  # 18.05 cm
XLIM = 2.0
SCALE_CM = NET_SIZE / (2.0 * XLIM)
# Radial layout (cm): quantitative node ring, labels, orbital thumbnails.
R_NODE = 1.10 / SCALE_CM
R_LABEL = 2.05 / SCALE_CM
R_ORB = 3.29 / SCALE_CM
ORB_CANVAS = 1.20 / SCALE_CM
ORB_CLIP_RADIUS = 0.596 / SCALE_CM
ORB_DIR = fs.HERE / "fig5_orbitals"


def load_euf(data):
    nodes = []
    for node in data["euf_network"]["nodes"]:
        pair = int(node["pair"]) + 32  # SCF pairs 33-40
        nodes.append({
            "label": str(pair),
            "shell": node["shell"].split(":")[1],
            "shell_label": node["shell"],
            "s_pp": float(node["s_pp"]),
        })
    edges = [
        (int(e["i"]) + 32, int(e["j"]) + 32, float(e["I_inter"]))
        for e in data["euf_network"]["edges"]
    ]
    return nodes, edges


def load_ndf(data):
    ndf = data["ndf"]
    shell_of = {}
    for shell, indices in ndf["shell_groups"].items():
        for idx in indices:
            shell_of[int(idx)] = shell.split(":")[1]
    nodes = []
    for idx, s_pp in enumerate(ndf["s_pp"]):
        nodes.append({
            "label": str(idx + 1),
            "shell": shell_of[idx],
            "shell_label": f"Nd:{shell_of[idx]}",
            "s_pp": float(s_pp),
        })
    matrix = np.asarray(ndf["matrix"], dtype=float)
    edges = []
    for i in range(matrix.shape[0]):
        for j in range(i + 1, matrix.shape[1]):
            if matrix[i, j] > 0.0:
                edges.append((i + 1, j + 1, float(matrix[i, j])))
    return nodes, edges


def order_by_shell(nodes):
    order = {"f": 0, "s": 1, "p": 2, "d": 3}
    return sorted(nodes, key=lambda n: (order.get(n["shell"], 9), int(n["label"])))


def draw_network(ax, nodes, edges, panel, title, system):
    nodes = order_by_shell(nodes)
    n = len(nodes)
    angles = np.pi / 2.0 - 2.0 * np.pi * np.arange(n) / n
    pos = {node["label"]: (R_NODE * math.cos(a), R_NODE * math.sin(a))
           for node, a in zip(nodes, angles)}

    max_i = max(e[2] for e in edges)
    threshold = 0.1 * max_i
    for i, j, value in edges:
        if value < threshold:
            continue
        x1, y1 = pos[str(i)]
        x2, y2 = pos[str(j)]
        lw = 0.35 + 4.0 * value / max_i
        ax.plot([x1, x2], [y1, y2], color="#6f6f6f", lw=lw, alpha=0.62,
                zorder=1, solid_capstyle="round")

    area = 150.0 * np.array([node["s_pp"] for node in nodes])
    colors = [fs.SHELL_COLORS[node["shell"]] for node in nodes]
    xs = [pos[node["label"]][0] for node in nodes]
    ys = [pos[node["label"]][1] for node in nodes]
    ax.scatter(xs, ys, s=area, c=colors, edgecolors="white", linewidths=0.5,
               zorder=3)

    for node, a in zip(nodes, angles):
        lx = R_LABEL * math.cos(a)
        ly = R_LABEL * math.sin(a)
        rot = math.degrees(a)
        while rot > 90.0:
            rot -= 180.0
        while rot <= -90.0:
            rot += 180.0
        ax.text(lx, ly, f"{node['label']} {node['shell_label']}",
                ha="center", va="center", rotation=rot, rotation_mode="anchor",
                fontsize=fs.MIN_FONT, color="#222222")

    # Real orbital isosurface thumbnails on the outer ring, aligned radially
    # with their Kramers-pair node and label.
    for node, a in zip(nodes, angles):
        ox = R_ORB * math.cos(a)
        oy = R_ORB * math.sin(a)
        icon_path = ORB_DIR / f"{system}_{node['label']}.png"
        if not icon_path.exists():
            raise FileNotFoundError(
                f"missing orbital thumbnail {icon_path}; run make_fig5_orbitals.py")
        icon = np.asarray(Image.open(icon_path).convert("RGB"), dtype=float) / 255.0
        half = ORB_CANVAS / 2.0
        image = ax.imshow(icon, extent=(ox - half, ox + half, oy - half, oy + half),
                          interpolation="lanczos", zorder=4, clip_on=True)
        clip = Circle((ox, oy), radius=ORB_CLIP_RADIUS, transform=ax.transData)
        image.set_clip_path(clip)

    ax.set_xlim(-XLIM, XLIM)
    ax.set_ylim(-XLIM, XLIM)
    ax.set_aspect("equal")
    ax.set_box_aspect(1)
    ax.axis("off")
    fs.panel_label(ax, panel, title)


def n2_labels(raw):
    out = []
    for label in raw:
        match = re.fullmatch(r"(\d+)(sigma|pi)_([gu])", label)
        if match is None:
            raise ValueError(f"unexpected orbital label: {label}")
        number, orbital, component = match.groups()
        orb = "σ" if orbital == "sigma" else "π"
        out.append(f"{number}{orb}{component}")
    return out


def draw_heatmap(ax, matrix, labels):
    image = ax.imshow(matrix, cmap="viridis", vmin=0.0, vmax=0.26,
                      aspect="auto")
    n = matrix.shape[0]
    for i in range(n):
        for j in range(n):
            value = matrix[i, j]
            color = "white" if value < 0.125 else "#222222"
            ax.text(j, i, f"{value:.2f}", ha="center", va="center",
                    fontsize=fs.MIN_FONT, color=color)
    for row, col in [(1, 8), (8, 1)]:
        ax.add_patch(Rectangle((col - 0.5, row - 0.5), 1.0, 1.0, fill=False,
                               edgecolor=fs.VERMILLION, linewidth=1.0))
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(labels, rotation=45, ha="right", rotation_mode="anchor",
                       fontsize=fs.MIN_FONT)
    ax.set_yticklabels(labels, fontsize=fs.MIN_FONT)
    ax.tick_params(axis="x", pad=2.5)
    ax.tick_params(axis="y", pad=2.0)
    ax.set_xlabel("Kramers pair", labelpad=2.0)
    ax.set_ylabel("Kramers pair")
    fs.panel_label(ax, "(c)", "N2 ten-pair candidate set")
    return image


def main():
    fs.apply_style()
    with open(fs.HERE / "data" / "interpair.json", "r", encoding="utf-8") as handle:
        data = json.load(handle)

    euf_nodes, euf_edges = load_euf(data)
    ndf_nodes, ndf_edges = load_ndf(data)
    matrix = np.asarray(data["n2"]["I_inter"], dtype=float)
    labels = n2_labels(data["n2"]["labels"])

    fig = plt.figure(figsize=(W_CM / 2.54, H_CM / 2.54))

    # Top row: EuF and NdF networks (square axes with orbital outer ring).
    net_bottom = (H_CM - TOP_PAD - NET_SIZE) / H_CM
    net_h = NET_SIZE / H_CM
    left_x = 0.08
    right_x = W_CM - 0.08 - NET_SIZE
    for x0_cm, nodes, edges, panel, title, system in [
        (left_x, euf_nodes, euf_edges, "(a)", "EuF", "EuF"),
        (right_x, ndf_nodes, ndf_edges, "(b)", "NdF", "NdF"),
    ]:
        ax = fig.add_axes([x0_cm / W_CM, net_bottom, net_h, net_h])
        draw_network(ax, nodes, edges, panel, title, system)

    # Bottom: N2 heat map (7.8 cm square) with colour bar.
    heat = HEAT_SIZE
    heat_top_cm = H_CM - TOP_PAD - NET_SIZE - GAP_NET_HEAT
    heat_bottom_cm = heat_top_cm - heat
    ax_heat = fig.add_axes([4.78 / W_CM, heat_bottom_cm / H_CM,
                            heat / W_CM, heat / H_CM])
    image = draw_heatmap(ax_heat, matrix, labels)

    cax = fig.add_axes([(4.78 + heat + 0.18) / W_CM,
                        (heat_bottom_cm + 0.10 * heat) / H_CM,
                        0.30 / W_CM, 0.80 * heat / H_CM])
    cbar = fig.colorbar(image, cax=cax)
    cbar.set_label("I_inter (nats)", fontsize=9.0)
    cbar.ax.tick_params(labelsize=9.0, width=0.6, length=2.5)
    cbar.outline.set_linewidth(0.6)

    fs.save(fig, "Fig5_interpair_N2_merged")


if __name__ == "__main__":
    main()
