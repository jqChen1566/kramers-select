"""D6: composition mapping of the five NdF states onto the eleven-pair pool.

Each state has its own natural-pair basis, so pair indices are not comparable
across states.  The mapping uses the MULPOP family composition of each natural
pair as a fingerprint and solves a rectangular assignment problem with the L1
distance of the fingerprints.

Usage:
    python d6_state_mapping.py [--data data] [--json out.json]
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

FAMILIES = ["Nd s", "Nd p", "Nd d", "Nd f", "Nd g", "F s", "F p", "F d"]


def vector(composition):
    return np.array([composition.get(family, 0.0) for family in FAMILIES])


def mapping(state_pairs, pool_pairs):
    state_vectors = np.array([vector(row["composition"]) for row in state_pairs])
    pool_vectors = np.array([vector(row["composition"]) for row in pool_pairs])
    cost = np.abs(state_vectors[:, None, :] - pool_vectors[None, :, :]).sum(axis=2)
    rows, cols = linear_sum_assignment(cost)
    result = {}
    for row, col in zip(rows, cols):
        state_pair = state_pairs[row]["pair"]
        pool_pair = pool_pairs[col]["pair"]
        result[state_pair] = {
            "state_pair": state_pair,
            "state_dominant": state_pairs[row]["dominant"],
            "state_n": state_pairs[row]["n"],
            "pool_pair": pool_pair,
            "pool_dominant": pool_pairs[col]["dominant_shell"],
            "pool_n": pool_pairs[col]["occupation"],
            "fingerprint_l1": float(cost[row, col]),
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).parent / "data")
    parser.add_argument("--json", type=Path, default=None)
    args = parser.parse_args()

    states = json.loads((args.data / "d6_state_average.json").read_text(encoding="utf-8"))
    pool = json.loads((args.data / "ndf_pool_selection.json").read_text(encoding="utf-8"))
    pool_pairs = pool["records"]
    result = {"states": {}}
    for label in ("1/2", "3/2", "5/2", "7/2", "9/2"):
        state = states["states"][label]
        table = mapping(state["pairs"], pool_pairs)
        mapped = sorted(table[pair]["pool_pair"] for pair in state["selection"])
        result["states"][label] = {
            "selection_natural": state["selection"],
            "selection_mapped": mapped,
            "mapping": table,
        }
        print(label, "natural", state["selection"], "mapped", mapped,
              "max L1", max(row["fingerprint_l1"] for row in table.values()))
    average = states["average"]
    table = mapping(average["pairs"], pool_pairs)
    mapped = sorted(table[pair]["pool_pair"] for pair in average["selection"])
    result["average"] = {
        "selection_natural": average["selection"],
        "selection_mapped": mapped,
        "mapping": table,
    }
    print("average", "natural", average["selection"], "mapped", mapped,
          "max L1", max(row["fingerprint_l1"] for row in table.values()))
    if args.json is not None:
        args.json.write_text(json.dumps(result, indent=1), encoding="utf-8")
        print("wrote", args.json)


if __name__ == "__main__":
    main()
