#!/usr/bin/env python3
"""Frontier-resolved selection on the N2 CAS(10,10) Kramers-pair criteria.

The ten Kramers pairs of the N2 CAS(10,10) active space are labelled by
sigma/pi family and orbital energy (see the CSV header). The score-only
selection is compared with the frontier-resolved coverage target
{sigma_HOMO, sigma_LUMO, pi_HOMO, pi_LUMO}.
"""

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from kramers_select import select_combined, select_frontier  # noqa: E402

VALENCE_SIX = [2, 3, 4, 7, 8, 9]


def load_records(path):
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
                    "family": row["family"],
                    "energy": float(row["energy_hartree"]),
                    "orbital": row["orbital"],
                    "dominant_shell": "none",
                }
            )
    return records


def main():
    table = Path(__file__).with_name("n2_cas1010_criteria.csv")
    records = load_records(table)
    weights = {"s_pair": 0.3, "delta_I": 0.4, "soc": 0.0, "j": 0.0, "coverage": 0.0}

    baseline, _, _ = select_combined(records, [], 6, weights=weights)
    baseline_pairs = sorted(record["pair"] for record in baseline)

    frontier, covered, _ = select_frontier(records, 6, weights=weights)
    frontier_pairs = sorted(record["pair"] for record in frontier)

    print("N2 CAS(10,10): 10 Kramers pairs, select 6")
    print(f"score-only selection          : {baseline_pairs}")
    print(f"frontier-resolved selection   : {frontier_pairs}")
    print(f"coverage                      : {covered}")
    print(f"valence six {VALENCE_SIX} recovered: {frontier_pairs == VALENCE_SIX}")
    print("selected orbitals             : "
          + ", ".join(record["orbital"] for record in sorted(frontier, key=lambda r: r["pair"])))


if __name__ == "__main__":
    main()
