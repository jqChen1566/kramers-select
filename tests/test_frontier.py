import csv
from pathlib import Path

from kramers_select.frontier import (
    family_from_mj,
    label_frontier,
    select_frontier,
)

VALENCE_SIX = [2, 3, 4, 7, 8, 9]
CSV_PATH = (
    Path(__file__).resolve().parents[1]
    / "examples"
    / "n2_frontier"
    / "n2_cas1010_criteria.csv"
)


def _load_records():
    records = []
    with open(CSV_PATH, newline="") as handle:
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
                }
            )
    return records


def test_family_from_mj():
    assert family_from_mj(1) == "sigma"
    assert family_from_mj(-1) == "sigma"
    assert family_from_mj(3) == "pi"
    assert family_from_mj(-3) == "pi"
    try:
        family_from_mj(5)
    except ValueError:
        return
    raise AssertionError("expected ValueError")


def test_label_frontier_assigns_four_targets():
    labelled = label_frontier(_load_records())
    labels = {record["dominant_shell"] for record in labelled}
    assert {"sigma_HOMO", "sigma_LUMO", "pi_HOMO", "pi_LUMO"} <= labels


def test_frontier_selection_recovers_valence_six():
    weights = {"s_pair": 0.3, "delta_I": 0.4, "soc": 0.0, "j": 0.0, "coverage": 0.0}
    chosen, covered, _ = select_frontier(_load_records(), 6, weights=weights)
    selected = sorted(record["pair"] for record in chosen)
    assert selected == VALENCE_SIX
    assert covered["sigma_HOMO"] == (2, 2)
    assert covered["sigma_LUMO"] == (9, 9)
    assert covered["pi_HOMO"] == (7, 7)
    assert covered["pi_LUMO"] == (3, 3)
