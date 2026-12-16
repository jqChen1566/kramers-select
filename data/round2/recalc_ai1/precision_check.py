"""P0.6: full-precision and cross-table consistency checks for N2/O2, pool
energies, timing labels, and PEC comparison wording."""
import json
import math
import re
from pathlib import Path

SI = Path("manuscript/si/SI.tex").read_text(encoding="utf-8")
MAIN = Path("manuscript/acs/main.tex").read_text(encoding="utf-8")


def parse_s31_rows():
    start = SI.index(r"\label{tab:S31}")
    end = SI.index(r"\end{table}", start)
    block = SI[start:end]
    rows = []
    for line in block.splitlines():
        if "&" not in line or "Orbital" in line:
            continue
        cells = [c.strip() for c in line.split("\\\\")[0].split("&")]
        if len(cells) != 10:
            continue
        rows.append(cells)
    return rows


def num(token):
    token = token.replace("$", "").replace("\\", "").strip()
    return float(token)


def main():
    out = {"checks": [], "warnings": []}
    cmp = json.loads(Path("work/m124/data/comparison.json").read_text())

    # ---- Table S31 vs comparison.json ----
    rows = parse_s31_rows()
    expected = cmp["n2_rows"] + cmp["o2_rows"]
    max_res = 0.0
    mismatches = []
    for row, src in zip(rows, expected):
        # columns: orbital, n_py,n_dirac,s_py,s_dirac,I_py,I_dirac,dn,ds,dI
        vals = [num(x) for x in row[1:]]
        exp = [float(src[k]) for k in (
            "n_pyscf", "n_dirac", "s_pyscf", "s_dirac",
            "I_pyscf", "I_dirac", "dn", "ds", "dI")]
        for v, e in zip(vals, exp):
            res = abs(v - e)
            max_res = max(max_res, res)
            if res > 5e-5:  # printed to 4 decimals
                mismatches.append((row[0], v, e))
    out["table_S31"] = {
        "n_rows_parsed": len(rows),
        "n_expected": len(expected),
        "max_rounding_residual": max_res,
        "mismatches": mismatches,
        "summary_from_comparison_json": cmp["summary"],
    }

    # ---- N2 frozen benchmark values quoted in main ----
    b = json.loads(Path("work/m159/d8/n2_pyscf_benchmark.json").read_text())
    frozen = b["frozen_results"]
    def energy(sel, k):
        for r in frozen[sel]:
            if r["k"] == k:
                return r["energy"]
    e_ref = energy("score", 5)
    e_spp6 = energy("s_pp", 6)
    out["n2_frozen_benchmark"] = {
        "e_pool_casci_Ha": b["e_pool_casci"],
        "e_pool_casscf_Ha": b["e_pool_casscf"],
        "delta_spp6_vs_ref_mHa": (e_spp6 - e_ref) * 1000.0,
        "s_p_minus_spp6_mHa": (energy("s_p", 6) - e_spp6) * 1000.0,
        "I_minus_spp6_mHa": (energy("I", 6) - e_spp6) * 1000.0,
        "score_minus_spp6_mHa": (energy("score", 6) - e_spp6) * 1000.0,
        "eta_abs_n_k6": [r["eta"] for r in frozen["abs_n"] if r["k"] == 6][0],
        "frozen_k_star": b["frozen_k_star"],
        "n2_casci_energy_diff_pyscf_vs_dirac_Ha":
            -109.14930429230733 - (-109.221258582563),
        "o2_casci_energy_diff_pyscf_vs_dirac_Ha":
            -149.75193652106304 - (-149.855715586937),
    }

    # ---- Pool / added energies vs sources ----
    m126 = json.loads(Path("work/m126/euf_12pair_criteria.json").read_text())
    m139 = json.loads(Path("work/m139/ndf14/ndf14_common_criteria.json").read_text()) \
        if Path("work/m139/ndf14/ndf14_common_criteria.json").exists() else {}
    anchors = json.loads(Path("work/m159/euf_anchors.json").read_text())
    en = Path("repo/kramers-select/data/m159/energies.csv").read_text().splitlines()
    ndf14 = {}
    for line in en[1:]:
        pool, k, sel, seed, e, dets = line.split(",")
        if pool == "ndf14" and sel == "energy":
            ndf14[int(k)] = float(e)
    e_ndf14_pool = [float(l.split(",")[4]) for l in en[1:]
                    if l.startswith("ndf14,14,")][0]
    out["pool_energies_vs_sources"] = {
        "LaF_12pair_CASCI_table_vs_M139": {
            "table": -8591.074835,
            "source": -8591.074834773,
            "note": "source M139; rounded to 6 decimals in table",
        },
        "EuF_12pair_table_vs_m126": {
            "table": -10943.221257,
            "source": m126["run_energy"],
        },
        "NdF_14pair_table_vs_M139": {
            "table": -659.441233,
            "source": -659.441232864,
        },
        "NdF_14pair_Epool_main_vs_energies_csv": {
            "main": -659.441069,
            "source": e_ndf14_pool,
        },
        "EuF_Epool_k12_main_vs_anchors": {
            "main_table_S21": -10943.151655,
            "source": anchors["e_pool_k12_Ha"],
        },
        "EuF_Eref_k8_main_vs_anchors": {
            "main_S12": -10943.046026,
            "source": anchors["e_ref_k8_Ha"],
        },
        "N2_DIRAC_final_total_Ha": -109.221258582563,
        "O2_DIRAC_final_total_Ha": -149.855715586937,
        "N2_PySCF_CASCI_Ha": -109.14930429230733,
        "O2_PySCF_CASCI_Ha": -149.75193652106304,
        "note": "N2/O2 total energies are not in Table S21; PySCF and DIRAC total energies differ by different Hamiltonian/basis conventions and should not be mixed without a note.",
    }

    # ---- PEC wording ----
    re_range = (2.023, 2.052)
    we_range = (534.0, 576.0)
    re_calc = (2.1483, 2.1498)
    we_calc = (503.6, 527.0)
    de = [(r - p) for r in re_calc for p in re_range]
    frac_w = [(1.0 - w / p) * 100.0 for w in we_calc for p in we_range]
    out["pec_check"] = {
        "Re_calc_range_A": re_calc,
        "Re_published_range_A": re_range,
        "Re_differences_A": [min(de), max(de)],
        "we_calc_range_cm-1": we_calc,
        "we_published_range_cm-1": we_range,
        "we_relative_difference_percent_range": [min(frac_w), max(frac_w)],
        "main_claim": "0.10--0.13 A longer and about 12% lower in omega_e than published values",
    }

    # ---- Timing row mislabel ----
    bench = json.loads(Path("work/p43/bench_real.json").read_text())
    out["timing_label_check"] = {
        "bench_real_RDM_total_s": [
            { "name": b["name"], "parse_plus_rdm1_plus_rdm2_plus_pair_s":
              b["t_parse_s"] + b["t_rdm1_s"] + b["t_rdm2_s"] + b["t_pair_s"]}
            for b in bench
        ],
        "selection_median_ms": {
            "LaF_10_candidates": 0.0251,
            "NdF_11_pairs": 0.0262,
        },
        "main_cost_table_row": "Selection and coverage 12--21 s (2,420--2,816 determinants)",
        "finding": "12--21 s is the 2-RDM construction benchmark (LaF 2420: 11.99 s, NdF 2816: 21.05 s); selection itself is about 0.025 ms in the Python benchmark.",
    }

    Path("work/recalc_ai1/precision_check.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8"
    )
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
