"""D5: coarse-grid test of the two-parameter window-closure rule.

The rule extends a window when the largest inter-pair information of a newly
added pair is at least epsilon, or when the marginal energy gain is at least
delta.  CeF3 changes its electron count between the 8- and 10-pair windows, so
its total-energy difference is not a marginal correlation energy and only the
I_inter criterion is applied there.

Usage:
    python d5_stop_rule.py [--data data] [--json out.json]
"""

import argparse
import json
from pathlib import Path

EPSILONS = (0.02, 0.04, 0.08)
DELTAS = (0.5, 1.0, 2.0)
REFERENCE = {"CeF3": 10, "EuF": 12, "NdF": 11}
SMALL = {"CeF3": 8, "EuF": 8, "NdF": 11}
LARGE = {"CeF3": 10, "EuF": 12, "NdF": 14}


def decide(name, data, epsilon, delta):
    max_i = data["max_new_I_inter"]
    gain = data["energy_gain_mHa"]
    by_i = max_i >= epsilon
    by_e = gain is not None and abs(gain) >= delta
    if name == "CeF3":
        keep = by_i
        note = "I only; electron count changes 3->7"
    else:
        keep = by_i or by_e
        note = "I or |Delta E|"
    size = LARGE[name] if keep else SMALL[name]
    return {
        "max_I_inter": max_i,
        "energy_gain_mHa": gain,
        "by_I": bool(by_i),
        "by_energy": bool(by_e),
        "continue": bool(keep),
        "size": size,
        "reference": REFERENCE[name],
        "note": note,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).parent / "data")
    parser.add_argument("--json", type=Path, default=None)
    args = parser.parse_args()

    pool = json.loads((args.data / "d5_pool_iinter.json").read_text(encoding="utf-8"))
    result = {"epsilons": list(EPSILONS), "deltas_mHa": list(DELTAS), "grid": []}
    for epsilon in EPSILONS:
        for delta in DELTAS:
            cell = {"epsilon": epsilon, "delta_mHa": delta, "systems": {}}
            for name in ("CeF3", "EuF", "NdF"):
                cell["systems"][name] = decide(name, pool[name], epsilon, delta)
            result["grid"].append(cell)
            sizes = ", ".join(
                f"{name} {cell['systems'][name]['size']}"
                for name in ("CeF3", "EuF", "NdF")
            )
            print(f"epsilon={epsilon:.2f} delta={delta:.1f} mHa -> {sizes}")
    if args.json is not None:
        args.json.write_text(json.dumps(result, indent=1), encoding="utf-8")
        print("wrote", args.json)


if __name__ == "__main__":
    main()
