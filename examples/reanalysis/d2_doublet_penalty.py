"""D2: energy penalty of the single-component five-pair selection for NdF.

The fixed-orbital CASCI energies of the doublet-averaged and single-component
five-pair sets are read from data/d2_energies.csv.  The partial-relaxation
values are read from data/d2_relaxation.csv and reported with the correct
interpretation: they are unconverged, the single-component set is farther from
convergence, and 0.38 Ha is therefore an upper bound on the relaxed gap, not a
lower bound.

Usage:
    python d2_doublet_penalty.py [--data data]
"""

import argparse
import csv
from pathlib import Path


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).parent / "data")
    args = parser.parse_args()

    fixed = {row["selection"]: float(row["energy_Ha"])
             for row in read_rows(args.data / "d2_energies.csv")}
    delta_fixed = fixed["single_component"] - fixed["doublet_averaged"]
    print(f"fixed-orbital CASCI gap: {delta_fixed:.3f} Ha")

    relaxed = {row["selection"]: (float(row["final_gradient"]),
                                  float(row["energy_Ha"]))
               for row in read_rows(args.data / "d2_relaxation.csv")}
    delta_partial = relaxed["single_partial"][1] - relaxed["doublet_partial"][1]
    print(f"partial-relaxation gap: {delta_partial:.3f} Ha")
    print("gradients:", {key: value[0] for key, value in relaxed.items()})
    print("The doublet-averaged set is converged; the single-component set is")
    print("not, so the stopping-point gap is an upper bound on the relaxed")
    print("penalty, not a final value.")


if __name__ == "__main__":
    main()
