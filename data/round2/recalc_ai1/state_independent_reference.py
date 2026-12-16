"""P0.5: state-independent five-pair reference mapping from existing overlap data.

The existing M164 overlap mapping gives, for each of the five NdF eight-pair
Omega states, the best 11-pair-pool natural-pair match of every state natural
pair.  We test two fixed pool-basis candidate references:
  S_A = {1,2,3,4,5}  (6s + three open-shell 4f + fifth virtual pair)
  S_B = {1,2,3,4,8}  (coverage-corrected Nd:d set)
and map them back to each state's natural-pair labels.
"""
import json
from pathlib import Path

import numpy as np


def invert_best(state_pairs):
    mapping = {}
    for rec in state_pairs:
        mapping.setdefault(rec["best_pool_pair"], []).append(rec)
    return mapping


def map_pool_set(state_pairs, pool_set):
    mapping = invert_best(state_pairs)
    chosen = []
    missing = []
    for pool_idx in pool_set:
        recs = mapping.get(pool_idx, [])
        if not recs:
            missing.append(pool_idx)
            continue
        rec = max(recs, key=lambda r: r["best_overlap"])
        chosen.append(rec["state_pair"])
    return sorted(chosen), missing




def constrained_assignment(states_avg, ovfull):
    """Assign fixed pool reference S_A={1,2,3,4,5} to each state with the
    6s/4f block restricted to the occupied natural pairs (n > 0.5)."""
    from scipy.optimize import linear_sum_assignment
    out = {}
    for label, state in states_avg.items():
        O = np.abs(np.array(ovfull["states"][label]["overlap_matrix"]))
        n_occ = {p["pair"]: p["n"] for p in state["pairs"]}
        occupied = [k for k, v in n_occ.items() if v > 0.5]
        virtual = [k for k, v in n_occ.items() if v <= 0.5]
        # pool columns 1-4 -> occupied rows; pool column 5 -> virtual rows
        cols14 = [0, 1, 2, 3]
        sub14 = -O[np.ix_([k - 1 for k in occupied], cols14)]
        r14, c14 = linear_sum_assignment(sub14)
        mapped_occ = [occupied[r] for r in r14]
        vals_occ = [float(O[occupied[r] - 1, cols14[c]]) for r, c in zip(r14, c14)]
        sub5 = -O[np.ix_([k - 1 for k in virtual], [4])]
        r5, c5 = linear_sum_assignment(sub5)
        mapped_v = [virtual[r] for r in r5]
        vals_v = [float(O[virtual[r] - 1, 4]) for r in r5]
        mapped = sorted(mapped_occ + mapped_v)
        out[label] = {
            "mapped_S_A_constrained": mapped,
            "local_score_selection": sorted(state["selection"]),
            "matches": mapped == sorted(state["selection"]),
            "min_overlap": min(vals_occ + vals_v),
            "overlaps": vals_occ + vals_v,
        }
    return out


def main():
    ov = json.loads(Path("work/m164/d6_overlap_mapping.json").read_text())
    states_avg = json.loads(Path("work/m159/d6_state_average.json").read_text())["states"]
    summary = json.loads(Path("work/m164/d6_overlap_summary.json").read_text())
    sel = json.loads(Path("work/m143/m143_om9_11from8p_selection.json").read_text())["records"]
    pool_shells = {r["pair"]: r["dominant_shell"] for r in sel}
    out = {
        "pool_shells": pool_shells,
        "pool_reference_candidates": {
            "S_A": [1, 2, 3, 4, 5],
            "S_B": [1, 2, 3, 4, 8],
        },
        "states": {},
    }
    S_A = [1, 2, 3, 4, 5]
    S_B = [1, 2, 3, 4, 8]
    for label, info in ov["states"].items():
        pairs = info["pairs"]
        mapped_A, missing_A = map_pool_set(pairs, S_A)
        mapped_B, missing_B = map_pool_set(pairs, S_B)
        by_state_pair = {r["state_pair"]: r for r in pairs}
        overlaps_A = [by_state_pair[p]["best_overlap"] for p in mapped_A]
        ref = states_avg[label]
        local_selection = sorted(ref["selection"])
        # overlap consistency: mapped_A vs local selection
        out["states"][label] = {
            "mapped_S_A": mapped_A,
            "missing_S_A": missing_A,
            "min_overlap_S_A": min(overlaps_A) if overlaps_A else None,
            "mean_overlap_S_A": float(np.mean(overlaps_A)) if overlaps_A else None,
            "local_score_selection": local_selection,
            "matches_local_selection": sorted(mapped_A) == local_selection,
            "mapped_S_B": mapped_B,
            "missing_S_B": missing_B,
            "all_best_pool_pairs": sorted({r["best_pool_pair"] for r in pairs}),
            "selection_5_per_state_documented": ref["selection"],
        }
    # Pairwise state active-space singular values from M164 summary.
    out["state_state_min_singular"] = summary["state_state_active_overlap"]
    ovfull_path = Path("work/recalc_ai1/overlap_full.json")
    if ovfull_path.exists():
        ovfull = json.loads(ovfull_path.read_text())
        out["constrained_assignment_S_A"] = constrained_assignment(states_avg, ovfull)
        out["full_overlap_unconstrained_assignments"] = {
            label: info["assignment"] for label, info in ovfull["states"].items()
        }
    Path("work/recalc_ai1/state_independent_reference.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8"
    )
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
