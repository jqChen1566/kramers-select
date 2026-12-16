"""P0.2: critical tau / theta thresholds for the growth stop rules.

Frontier mode: add while max_{j in S} I_inter(i,j) > tau * ln 2
  => critical tau_i = max I_inter / ln 2.
Incremental expansion (family mode): add representative family when summed gain
I_inter(i,S) > theta_grow (default 0.04).
"""
import json
import math
from pathlib import Path

LN2 = math.log(2.0)
TAU_DEFAULT = 0.03
THETA_DEFAULT = 0.04


def main():
    pool = json.loads(Path("work/m159/d5_pool_iinter.json").read_text())
    windows = {
        "CeF3": [0, 3, 4, 5, 6, 7, 8, 9],   # 0-based eight-pair window
        "EuF": list(range(8)),
        "NdF": list(range(11)),
    }
    out = {
        "ln2": LN2,
        "tau_default": TAU_DEFAULT,
        "tau_ln2_default": TAU_DEFAULT * LN2,
        "theta_default": THETA_DEFAULT,
        "systems": {},
    }
    for name, cfg in pool.items():
        mat = cfg["matrix"]
        window = windows[name]
        rows = []
        for np_ in cfg["new_pairs"]:
            p = np_["pair"]  # 1-based
            idx = p - 1
            imax = np_["max_I_inter"]
            isum = sum(mat[idx][q] for q in window)
            rows.append({
                "pair": p,
                "partner": np_["partner"],
                "s_pp": np_["s_pp"],
                "max_I_inter": imax,
                "tau_crit": imax / LN2,
                "tau_margin_vs_default": imax / LN2 - TAU_DEFAULT,
                "margin_above_threshold_nats": imax - TAU_DEFAULT * LN2,
                "sum_I_inter_to_window": isum,
                "theta_grow_crit_sum": isum,
                "accepted_at_default_frontier": imax > TAU_DEFAULT * LN2,
                "accepted_at_default_family": isum > THETA_DEFAULT,
            })
        out["systems"][name] = rows
        print(f"== {name}")
        for r in rows:
            print(
                f" pair {r['pair']:2d} Imax={r['max_I_inter']:.6f} "
                f"tau_crit={r['tau_crit']:.5f} sum={r['sum_I_inter_to_window']:.5f}"
            )

    # N2 growth data (zero-based indices in M138 JSON).
    g = json.loads(Path("work/m138/m138_iinter_growth.json").read_text())["n2"]
    mat = g["I_inter"]
    seed = [2, 3, 6, 7]  # 0-based: 1pi_g x2, 1pi_u x2
    steps = g["steps"]
    n2 = []
    # Step 1: pair 9 (3sigma_u, 1-based 9 / zero-based 8)
    for add_idx, step in [(8, steps[0]), (1, steps[1])]:
        current = seed if add_idx == 8 else seed + [8]
        imax = max(mat[add_idx][q] for q in current)
        isum = sum(mat[add_idx][q] for q in current)
        n2.append({
            "pair_1based": add_idx + 1,
            "label": g["labels"][add_idx],
            "max_I_inter_to_current": imax,
            "tau_crit": imax / LN2,
            "sum_I_inter_to_current": isum,
            "theta_grow_crit_sum": isum,
            "note": "sum equals M138 reported family gain" if abs(isum - step["gain"]) < 1e-12 else "sum differs from M138 step gain",
            "m138_step_gain": step["gain"],
        })
    out["systems"]["N2_frontier"] = n2
    print("== N2")
    for r in n2:
        print(
            f" pair {r['pair_1based']} {r['label']} Imax={r['max_I_inter_to_current']:.6f} "
            f"tau_crit={r['tau_crit']:.5f} sum={r['sum_I_inter_to_current']:.6f} "
            f"step_gain={r['m138_step_gain']:.6f}"
        )

    # N2 all candidate max-I values at the seed step, for reference.
    cand = []
    for idx in range(10):
        if idx in seed:
            continue
        imax = max(mat[idx][q] for q in seed)
        cand.append({"pair_1based": idx + 1, "label": g["labels"][idx],
                     "max_I_inter_to_seed": imax, "tau_crit": imax / LN2})
    out["systems"]["N2_seed_step_all_candidates"] = cand

    Path("work/recalc_ai1/critical_tau.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8"
    )
    print("wrote work/recalc_ai1/critical_tau.json")


if __name__ == "__main__":
    main()
