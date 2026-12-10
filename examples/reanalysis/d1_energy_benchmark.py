"""D1: fixed-reference energy benchmark for the NdF fourteen-pair pool.

Reads the delivered energies (one fixed-orbital CASCI per deduplicated k-pair
subset) and reports

    Delta E(k) = E_sel(k) - E_ref,   E_ref = E_min(k=5),

where E_ref is the mapped production reference {1,2,3,6,10}.  It also reports
the secondary eta(k) metric and the N2 physical-comparison anchor.

Usage:
    python d1_energy_benchmark.py [--data data]
"""

import argparse
import json
from pathlib import Path

SELECTORS = ("abs_n", "s_p", "s_pp", "I", "score")
LABELS = {"abs_n": "|n-1|", "s_p": "s_p", "s_pp": "s_pp", "I": "I",
          "score": "score"}


def ndf_table(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    e_ref = data["e_min_by_k"]["5"]
    rows = {}
    for selector in SELECTORS:
        rows[selector] = {
            row["k"]: (row["E"] - e_ref) * 1000.0
            for row in data["table"][selector]
        }
    return data, e_ref, rows


def k_match(rows):
    out = {}
    for selector, values in rows.items():
        out[selector] = min((k for k, value in values.items() if value <= 0.0),
                            default=None)
    return out


def n2_table(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    reference = [row for row in data["frozen_results"]["s_pp"] if row["k"] == 6][0]
    e_ref = reference["energy"]
    rows = {}
    for selector in SELECTORS:
        rows[selector] = {
            row["k"]: (row["energy"] - e_ref) * 1000.0
            for row in data["frozen_results"][selector]
            if 5 <= row["k"] <= 10
        }
    return data, e_ref, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).parent / "data")
    parser.add_argument("--csv", type=Path, default=None)
    args = parser.parse_args()

    data, e_ref, rows = ndf_table(args.data / "ndf_eta_table.json")
    e_pool = data["e_pool"]
    print(f"NdF: E_ref = {e_ref:.9f} Ha, E_pool = {e_pool:.9f} Ha")
    print("Delta E(k) in mHa")
    print("k   " + "".join(f"{LABELS[s]:>12}" for s in SELECTORS))
    for k in sorted(rows["score"]):
        print(f"{k:<4}" + "".join(f"{rows[s][k]:12.1f}" for s in SELECTORS))
    print("k_match (Delta E <= 0):", k_match(rows))
    k_star = {}
    for selector in SELECTORS:
        valid = [row["k"] for row in data["table"][selector]
                 if row["eta"] is not None and row["eta"] >= 0.99]
        k_star[selector] = min(valid) if valid else None
    print("k* (eta >= 0.99):", k_star)

    n2, n2_ref, n2_rows = n2_table(args.data / "n2_pyscf_benchmark.json")
    print(f"\nN2: E_ref (valence six at k=6) = {n2_ref:.9f} Ha")
    print("k   " + "".join(f"{LABELS[s]:>12}" for s in SELECTORS))
    for k in sorted(n2_rows["score"]):
        print(f"{k:<4}" + "".join(f"{n2_rows[s][k]:12.1f}" for s in SELECTORS))

    if args.csv is not None:
        lines = ["system,k,selector,delta_E_mHa"]
        for system, table in (("NdF", rows), ("N2", n2_rows)):
            for selector in SELECTORS:
                for k, value in sorted(table[selector].items()):
                    lines.append(f"{system},{k},{selector},{value:.4f}")
        args.csv.write_text("\n".join(lines) + "\n", encoding="utf-8")
        print("wrote", args.csv)


if __name__ == "__main__":
    main()
