"""D6: orbital-overlap mapping of the five NdF states onto the 11-pair pool.

The mapping uses the AO overlap of the converged NEWORB active pair orbitals,

    O_nat = V8^T (C8^T S C11) V11,

followed by the natural-pair rotations V8/V11.  The delivered overlap CSV files
are derived from the NEWORB/H5 checkpoints; the checkpoints themselves are not
redistributed.  The script reports the five state selections, the overlap
uniqueness, the Nd:d coverage step, and the non-common-basis character of the
arithmetic average.

Usage:
    python d6_state_mapping.py [--data data]
"""

import argparse
import csv
from pathlib import Path

REFERENCE = {1, 2, 3, 4, 8}
ND_D_POOL_PAIR = 8
LOW_OVERLAP = 0.5


def read(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).parent / "data")
    args = parser.parse_args()

    mapping = read(args.data / "d6_selected_mapping.csv")
    pairs = read(args.data / "d6_pair_overlaps.csv")
    overlaps = read(args.data / "d6_state_overlap.csv")

    mapped_sets = set()
    for row in mapping:
        selected = {int(value) for value in row["mapped_selection"].split()}
        mapped_sets.add(frozenset(selected))
        print(f"{row['state']:>4}  natural {row['natural_selection']:>9}"
              f"  mapped {row['mapped_selection']:>9}  min overlap {row['min_overlap']}")
    assert len(mapped_sets) == 1, "state selections do not share one mapped set"
    common = set(next(iter(mapped_sets)))
    print("common mapped pair-score selection:", sorted(common))

    selected = {}
    for row in mapping:
        selected[row["state"]] = {int(value) for value in row["natural_selection"].split()}
    ambiguous = [row for row in pairs
                 if int(row["state_pair"]) in selected[row["state"]]
                 and float(row["best_overlap"]) < LOW_OVERLAP]
    for row in ambiguous:
        print(f"non-unique assignment: state {row['state']} pair {row['state_pair']}"
              f" -> pool {row['best_pool_pair']} (best {row['best_overlap']},"
              f" second {row['second_overlap']})")

    print("coverage step: Nd:d replaces pool pair", ND_D_POOL_PAIR)
    after_coverage = (common - {5}) | {ND_D_POOL_PAIR}
    print("after coverage:", sorted(after_coverage),
          "reference:", sorted(REFERENCE))

    failing = [row for row in overlaps if int(row["count_below_0.99"]) > 0]
    print("state pairs with singular values below 0.99:",
          len(failing), "of", len(overlaps))
    for row in failing:
        print(f"  {row['state_a']}/{row['state_b']}: min {row['min_singular']},"
              f" count {row['count_below_0.99']}")
    print("The arithmetic five-state average is not a common-basis density;")
    print("its criteria are diagnostic only and are not used for selection.")


if __name__ == "__main__":
    main()
