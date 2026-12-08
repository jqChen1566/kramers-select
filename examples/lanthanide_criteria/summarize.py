#!/usr/bin/env python3
"""Summarize the Kramers-pair criteria of the LaF, EuF and NdF examples.

Each CSV holds the per-pair quantities used by the selection score:
per-spinor occupation ``n``, pair entropy ``s_pair``, mutual information
``I`` and the correlation-corrected ``delta_I``.
"""

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from kramers_select import select_combined  # noqa: E402

WEIGHTS = {"s_pair": 0.3, "delta_I": 0.4, "soc": 0.0, "j": 0.0, "coverage": 0.0}


def load(path):
    records = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            pair = int(row["pair"])
            records.append(
                {
                    "i": pair,
                    "j": pair,
                    "pair": pair,
                    "n": float(row["n"]),
                    "s_pair": float(row["s_pair"]),
                    "delta_I": float(row["delta_I"]),
                    "soc_i": 0.0,
                    "soc_j": 0.0,
                    "j_weight": 0.0,
                    "dominant_shell": "none",
                }
            )
    return records


def main():
    root = Path(__file__).resolve().parent
    for name in ("laf_cas88_criteria.csv", "euf_cas88_criteria.csv", "ndf_ae8_criteria.csv"):
        records = load(root / name)
        chosen, _, score = select_combined(records, [], min(6, len(records)), weights=WEIGHTS)
        order = sorted(range(len(records)), key=lambda index: score[index], reverse=True)
        print(f"{name}: {len(records)} pairs")
        print("  ranking (pair: score): "
              + ", ".join(f"{records[index]['pair']}:{score[index]:.4f}" for index in order))
        print(f"  top-6 by score: {sorted(record['pair'] for record in chosen)}")


if __name__ == "__main__":
    main()
