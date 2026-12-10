"""Figure 4 regeneration: fixed-reference energy benchmarks for NdF and N2."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
COLORS = {"abs_n": "#999999", "s_pp": "#009E73", "I": "#E69F00",
          "score": "#0072B2"}
LABELS = {"abs_n": r"$|n-1|$ ($=s_p$)", "s_pp": r"$s_{pp}$", "I": r"$I$",
          "score": "score"}
MARKERS = {"abs_n": "s", "s_pp": "^", "I": "v", "score": "o"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "data")
    parser.add_argument("--out", type=Path, default=HERE / "fig_delta_e")
    args = parser.parse_args()

    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["Times New Roman", "DejaVu Serif"],
            "font.size": 8,
            "mathtext.fontset": "stix",
            "axes.linewidth": 0.7,
            "xtick.direction": "in",
            "ytick.direction": "in",
        }
    )

    fig, axes = plt.subplots(1, 2, figsize=(17.78 / 2.54, 7.2 / 2.54))

    ndf = json.loads((args.data / "ndf_eta_table.json").read_text(encoding="utf-8"))
    e_ref = ndf["e_min_by_k"]["5"]
    ax = axes[0]
    for selector in ("abs_n", "s_pp", "I", "score"):
        rows = ndf["table"][selector]
        ks = [row["k"] for row in rows if 3 <= row["k"] <= 12]
        values = [(row["E"] - e_ref) * 1000.0 for row in rows
                  if 3 <= row["k"] <= 12]
        ax.plot(ks, values, marker=MARKERS[selector], color=COLORS[selector],
                label=LABELS[selector], linewidth=1.0, markersize=3.2)
    ax.axhline(0.0, color="#444444", linewidth=0.7, linestyle="--")
    ax.set_yscale("symlog", linthresh=1.0, linscale=0.8)
    ax.set_xlabel("Active-space size $k$ (Kramers pairs)")
    ax.set_ylabel(r"$\Delta E(k)=E_{\mathrm{sel}}-E_{\mathrm{ref}}$ (mHa)")
    ax.set_xticks(range(3, 13))
    ax.set_yticks([-10, 0, 10, 100, 1000])
    ax.set_yticklabels(["$-10$", "0", "10", "100", "1000"])
    ax.set_ylim(-60, 2200)
    ax.set_title("(a) NdF, fourteen-pair pool", loc="left", pad=4)
    ax.legend(loc="upper right", frameon=False, handlelength=1.4,
              columnspacing=1.0)

    n2 = json.loads((args.data / "n2_pyscf_benchmark.json").read_text(encoding="utf-8"))
    n2_ref = [row for row in n2["frozen_results"]["s_pp"] if row["k"] == 6][0]["energy"]
    ax = axes[1]
    for selector in ("abs_n", "s_pp", "I", "score"):
        rows = n2["frozen_results"][selector]
        ranked = [(row["k"], (row["energy"] - n2_ref) * 1000.0) for row in rows
                  if 5 <= row["k"] <= 6]
        unranked = [(row["k"], (row["energy"] - n2_ref) * 1000.0) for row in rows
                    if 7 <= row["k"] <= 10]
        ax.plot([k for k, _ in ranked], [v for _, v in ranked],
                marker=MARKERS[selector], color=COLORS[selector],
                label=LABELS[selector], linewidth=1.0, markersize=3.2)
        ax.scatter([k for k, _ in unranked], [v for _, v in unranked],
                   marker=MARKERS[selector], facecolors="none",
                   edgecolors="#777777", linewidths=0.8, s=12, zorder=3)
    ax.axhline(0.0, color="#444444", linewidth=0.7, linestyle="--")
    ax.set_xlabel("Active-space size $k$ (pairs)")
    ax.set_ylabel(r"$\Delta E(k)=E_{\mathrm{sel}}-E_{\mathrm{ref}}$ (mHa)")
    ax.set_xticks(range(5, 11))
    ax.set_ylim(-70, 30)
    ax.set_title("(b) N$_2$, physical comparison", loc="left", pad=4)
    ax.text(0.03, 0.05, "$k\\geq7$: electron count changes;\nnot a ranking test",
            transform=ax.transAxes, fontsize=7, va="bottom", ha="left",
            color="#555555")

    fig.tight_layout(w_pad=1.8)
    fig.savefig(args.out.with_suffix(".pdf"))
    fig.savefig(args.out.with_suffix(".png"), dpi=300)
    print("wrote", args.out.with_suffix(".pdf"))


if __name__ == "__main__":
    main()
