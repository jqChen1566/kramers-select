"""Figure top-k: fixed-reference energy benchmarks for NdF and N2.

(a) NdF fourteen-pair pool: Delta E(k) = E_sel(k) - E_ref on a symlog axis.
(b) N2 ten-pair pool under the physical comparison (frozen-core), k = 5, 6
    ranked points and k >= 7 open symbols where the electron count changes.

Data: data/topk_energy.json.  Output: Fig_topk_energy.pdf/.png
"""

import json

import numpy as np
import matplotlib.pyplot as plt

import figstyle_jctc as fs

COLORS = {
    "abs_n": fs.C_ABSN,
    "s_pp": fs.C_SPP,
    "I": fs.C_I,
    "score": fs.C_SCORE,
}
LABELS = {
    "abs_n": "|n−1| (= s_spinor)",
    "s_pp": "s_pair",
    "I": "I",
    "score": "score",
}
MARKERS = {"abs_n": "s", "s_pp": "^", "I": "v", "score": "o"}
SELECTORS = ["abs_n", "s_pp", "I", "score"]


def main():
    fs.apply_style()
    with open(fs.HERE / "data" / "topk_energy.json", "r", encoding="utf-8") as handle:
        data = json.load(handle)

    ndf = data["ndf"]
    n2 = data["n2"]
    e_ref = ndf["e_min_by_k"]["5"]

    fig, axes = plt.subplots(1, 2, figsize=(17.78 / 2.54, 7.2 / 2.54))
    fig.subplots_adjust(left=0.100, right=0.985, top=0.855, bottom=0.170, wspace=0.24)

    ax = axes[0]
    for selector in SELECTORS:
        rows = [row for row in ndf["table"][selector] if 3 <= row["k"] <= 12]
        ks = [row["k"] for row in rows]
        values = [(row["E"] - e_ref) * 1000.0 for row in rows]
        ax.plot(ks, values, marker=MARKERS[selector], color=COLORS[selector],
                label=LABELS[selector], linewidth=1.2, markersize=4.5)
    ax.axhline(0.0, color=fs.DARKGRAY, linewidth=0.8, linestyle="--")
    ax.set_yscale("symlog", linthresh=1.0, linscale=0.8)
    ax.set_xlabel("Active-space size k (Kramers pairs)")
    ax.set_ylabel("ΔE(k) = E_sel − E_ref (mHa)")
    ax.set_xticks(range(3, 13))
    ax.set_yticks([-10, 0, 10, 100, 1000])
    ax.set_yticklabels(["−10", "0", "10", "100", "1000"])
    ax.set_ylim(-60, 2200)
    ax.legend(loc="upper right", borderaxespad=0.4, handlelength=1.5,
              handletextpad=0.5, labelspacing=0.3)
    fs.box_axes(ax)
    fs.panel_label(ax, "(a)", "NdF, fourteen-pair candidate set")

    n2_ref = [row for row in n2["frozen_results"]["s_pp"] if row["k"] == 6][0]["energy"]
    ax = axes[1]
    for selector in SELECTORS:
        rows = n2["frozen_results"][selector]
        ranked = [(row["k"], (row["energy"] - n2_ref) * 1000.0) for row in rows
                  if 5 <= row["k"] <= 6]
        unranked = [(row["k"], (row["energy"] - n2_ref) * 1000.0) for row in rows
                    if 7 <= row["k"] <= 10]
        ax.plot([k for k, _ in ranked], [v for _, v in ranked],
                marker=MARKERS[selector], color=COLORS[selector],
                label=LABELS[selector], linewidth=1.2, markersize=4.5)
        ax.scatter([k for k, _ in unranked], [v for _, v in unranked],
                   marker=MARKERS[selector], facecolors="none",
                   edgecolors=fs.MIDGRAY, linewidths=0.9, s=26, zorder=3)
    ax.axhline(0.0, color=fs.DARKGRAY, linewidth=0.8, linestyle="--")
    ax.set_xlabel("Active-space size k (pairs)")
    ax.set_ylabel("ΔE(k) = E_sel − E_ref (mHa)")
    ax.set_xticks(range(5, 11))
    ax.set_yticks([-60, -40, -20, 0, 20])
    ax.set_ylim(-70, 30)
    ax.text(0.03, 0.06, "k ≥ 7: electron count changes;\nnot a ranking test",
            transform=ax.transAxes, fontsize=fs.MIN_FONT, va="bottom",
            ha="left", color="#555555", linespacing=1.35)
    fs.box_axes(ax)
    fs.panel_label(ax, "(b)", "N2, physical comparison")

    fs.save(fig, "Fig_topk_energy")


if __name__ == "__main__":
    main()
