"""Figure 5 regeneration: inter-pair networks (EuF, NdF) and N2 heat map."""

import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

import figstyle

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

SHELL_COLORS = {"f": "#4472C4", "d": "#ED7D31", "s": "#70AD47",
                "p": "#A5A5A5"}


def load_euf():
    data = json.loads((DATA / "fig7_network.json").read_text(encoding="utf-8"))
    nodes = []
    for node in data["nodes"]["EuF"]:
        pair = int(node["pair"]) + 32
        nodes.append({"label": str(pair), "shell": node["shell"].split(":")[1],
                      "shell_label": node["shell"], "s_pp": float(node["s_pp"])})
    edges = [(int(e["i"]) + 32, int(e["j"]) + 32, float(e["I_inter"]))
             for e in data["edges"]["EuF"]]
    return nodes, edges


def load_ndf():
    data = json.loads((DATA / "interpair_matrices.json").read_text(encoding="utf-8"))["systems"]["NdF"]
    shell_of = {}
    for shell, indices in data["shell_groups"].items():
        for idx in indices:
            shell_of[int(idx)] = shell.split(":")[1]
    nodes = [{"label": str(idx + 1), "shell": shell_of[idx],
              "shell_label": f"Nd:{shell_of[idx]}", "s_pp": float(s_pp)}
             for idx, s_pp in enumerate(data["s_pp"])]
    matrix = np.asarray(data["matrix"], dtype=float)
    edges = [(i + 1, j + 1, float(matrix[i, j]))
             for i in range(matrix.shape[0]) for j in range(i + 1, matrix.shape[1])
             if matrix[i, j] > 0.0]
    return nodes, edges


def order_by_shell(nodes):
    order = {"f": 0, "s": 1, "p": 2, "d": 3}
    return sorted(nodes, key=lambda n: (order.get(n["shell"], 9), int(n["label"])))


def draw_panel(ax, nodes, edges, title):
    nodes = order_by_shell(nodes)
    n = len(nodes)
    angles = np.pi / 2.0 - 2.0 * np.pi * np.arange(n) / n
    pos = {node["label"]: (np.cos(a), np.sin(a)) for node, a in zip(nodes, angles)}
    max_i = max(e[2] for e in edges)
    for i, j, value in edges:
        if value < 0.1 * max_i:
            continue
        x1, y1 = pos[str(i)]
        x2, y2 = pos[str(j)]
        ax.plot([x1, x2], [y1, y2], color="#6f6f6f",
                lw=0.35 + 4.0 * value / max_i, alpha=0.62, zorder=1,
                solid_capstyle="round")
    area = 300.0 * np.array([node["s_pp"] for node in nodes])
    colors = [SHELL_COLORS[node["shell"]] for node in nodes]
    ax.scatter([pos[node["label"]][0] for node in nodes],
               [pos[node["label"]][1] for node in nodes],
               s=area, c=colors, edgecolors="white", linewidths=0.5, zorder=3)
    for node, a in zip(nodes, angles):
        lx, ly = 1.17 * np.cos(a), 1.17 * np.sin(a)
        ha = "left" if lx > 0.08 else "right" if lx < -0.08 else "center"
        va = "bottom" if ly > 0.08 else "top" if ly < -0.08 else "center"
        ax.text(lx, ly, f"{node['label']} {node['shell_label']}", ha=ha, va=va,
                fontsize=8, color="#222222")
    ax.set_xlim(-1.45, 1.45)
    ax.set_ylim(-1.45, 1.45)
    ax.set_aspect("equal")
    ax.set_box_aspect(1)
    ax.axis("off")
    ax.set_title(title, fontsize=8, pad=2)


def n2_labels(raw):
    out = []
    for label in raw:
        match = re.fullmatch(r"(\d+)(sigma|pi)_([gu])", label)
        if match is None:
            raise ValueError(f"unexpected orbital label: {label}")
        number, orbital, component = match.groups()
        out.append(rf"${number}\{orbital}_{{{component}}}$")
    return out


def draw_heatmap(ax, matrix, labels):
    image = ax.imshow(matrix, cmap="viridis", vmin=0.0, vmax=0.26, aspect="auto")
    n = matrix.shape[0]
    for i in range(n):
        for j in range(n):
            value = matrix[i, j]
            ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=7,
                    color="white" if value > 0.14 else "#222222")
    for row, col in [(1, 8), (8, 1)]:
        ax.add_patch(Rectangle((col - 0.5, row - 0.5), 1.0, 1.0, fill=False,
                               edgecolor="#D55E00", linewidth=1.0))
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel("Kramers pair", fontsize=8)
    ax.set_ylabel("Kramers pair", fontsize=8)
    ax.set_title(r"N$_2$ ten-pair pool", fontsize=8, pad=4)
    ax.text(-0.24, 1.02, "(c)", transform=ax.transAxes, fontsize=8,
            fontweight="bold", va="bottom", ha="left")
    return image


def main():
    figstyle.apply_style()
    euf_nodes, euf_edges = load_euf()
    ndf_nodes, ndf_edges = load_ndf()
    n2 = json.loads((DATA / "m138_iinter_growth.json").read_text(encoding="utf-8"))["n2"]
    matrix = np.asarray(n2["I_inter"], dtype=float)
    labels = n2_labels(n2["labels"])

    width_cm, height_cm = 17.78, 18.2
    fig = plt.figure(figsize=(width_cm / 2.54, height_cm / 2.54))
    ax_euf = fig.add_axes([0.015, 0.585, 0.475, 0.400])
    ax_ndf = fig.add_axes([0.510, 0.585, 0.475, 0.400])
    draw_panel(ax_euf, euf_nodes, euf_edges, "(a) EuF")
    draw_panel(ax_ndf, ndf_nodes, ndf_edges, "(b) NdF")

    heat_w = 0.439
    heat_h = 7.3 / height_cm
    left, bottom = 0.245, 0.145
    ax_heat = fig.add_axes([left, bottom, heat_w, heat_h])
    image = draw_heatmap(ax_heat, matrix, labels)
    cax = fig.add_axes([left + heat_w + 0.012, bottom + 0.10 * heat_h, 0.012,
                        0.80 * heat_h])
    cbar = fig.colorbar(image, cax=cax)
    cbar.set_label(r"$I_{\mathrm{inter}}$", fontsize=8)
    cbar.ax.tick_params(labelsize=7)

    fig.savefig(HERE / "fig_interpair_n2.pdf")
    fig.savefig(HERE / "fig_interpair_n2.png", dpi=300)
    print("wrote fig_interpair_n2.pdf")


if __name__ == "__main__":
    main()
