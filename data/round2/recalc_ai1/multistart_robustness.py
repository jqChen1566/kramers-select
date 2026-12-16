"""P0.4: multi-start / branch robustness from existing data.

Sources:
  work/m137/m137_ndf_om9_criteria.json (old +9/2 averaged)
  work/m137/m137_ndf_om9m_criteria.json (old-start -9/2 averaged)
  work/m143/m143_om9_11from8p_criteria.json / _minus / _selection (common-start)
  docs/M137_doublet_averaging.md tables 3, 4a, 5.1
  docs/M139_noncircular_benchmark_data.md section 3.2 (14-pair SCF-start local)
"""
import json
from pathlib import Path

import numpy as np


def pair_stats(pairs, indices=(2, 3, 4)):
    vals = []
    for idx in indices:
        p = pairs[idx - 1]
        n = p.get("occupation", p.get("n_i", 0) + p.get("n_j", 0))
        vals.append({"pair": idx, "n": float(n),
                     "s_pp": float(p["s_pair"]), "I": float(p["I"])})
    return vals


def main():
    old_plus = json.loads(Path("work/m137/m137_ndf_om9_criteria.json").read_text())
    old_minus = json.loads(Path("work/m137/m137_ndf_om9m_criteria.json").read_text())
    common_plus = json.loads(Path("work/m143/m143_om9_11from8p_criteria.json").read_text())
    common_minus = json.loads(Path("work/m143/m143_om9_11from8p_minus_criteria.json").read_text())
    common_sel = json.loads(Path("work/m143/m143_om9_11from8p_selection.json").read_text())

    sols = {
        "old_plus9_2": {
            "energy_Ha": -659.443691699,
            "gradient": 4.04e-6,
            "open_4f": pair_stats(old_plus["pairs_averaged"]),
            "selection_averaged": sorted(old_plus["selection_averaged"]["selected"]),
        },
        "old_start_minus9_2": {
            "energy_Ha": -659.447802795,
            "gradient": 4.48e-6,
            "open_4f": pair_stats(old_minus["pairs"]),
            "selection_averaged": [1, 2, 3, 4, 6],
        },
        "common_start_plus9_2": {
            "energy_Ha": -659.449189354,
            "gradient": 4.81e-6,
            "open_4f": pair_stats(common_plus["pairs"]),
            "selection_averaged": sorted(common_sel["selection_headline"]["selected"]),
        },
        "common_start_minus9_2": {
            "energy_Ha": -659.449189354,
            "gradient": 3.85e-6,
            "open_4f": pair_stats(common_minus["pairs"]),
            "selection_averaged": sorted(common_sel["selection_headline"]["selected"]),
            "note": "criteria agree with +9/2 to 3.4e-6 (max over s_pp and I); selection same",
        },
    }
    plus_minus_max = max(
        max(abs(a["s_pair"] - b["s_pair"]), abs(a["I"] - b["I"]))
        for a, b in zip(common_plus["pairs"], common_minus["pairs"])
    )
    out = {
        "NdF_Omega9_2_starts": sols,
        "common_plus_minus_max_criteria_diff": float(plus_minus_max),
        "EuF_tight_vs_default": {
            "default": {"gradient": 4.745e-6, "kramers_residual": 3.453e-4,
                        "selection": "8/8"},
            "tight": {"gradient": 6.684e-8, "kramers_residual": 1.548e-4,
                      "selection": "8/8"},
            "energy_difference_Ha": 2.6e-10,
            "residual_factor": 3.453e-4 / 1.548e-4,
        },
        "NdF_14pair_branch": {
            "scf_start_local": {
                "energy_Ha": -659.439551748,
                "gradient": 4.81e-6,
                "decoy_electron_weight": 0.082,
                "score_order": [3, 1, 6, 2, 4, 7, 5, 8, 9, 11, 12, 10, 14, 13],
            },
            "common_start": {
                "energy_Ha": -659.441232864,
                "gradient": 4.65e-6,
                "decoy_electron_weight": 0.0039,
                "score_order": [3, 6, 1, 2, 10, 11, 4, 5, 8, 9, 7, 12, 13, 14],
            },
            "decoy_addone_mHa": [0.688, 0.596, 0.689],
            "min_reference_drop_mHa": 1.083,
        },
    }
    Path("work/recalc_ai1/multistart_robustness.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8"
    )
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
