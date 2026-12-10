#!/usr/bin/env python3
"""Reproduce the N2 ten-pair energy benchmark of Table S32.

The selector orders are fixed by the DIRAC N2 CAS(10,10) Kramers-pair
criteria (n2_cas1010_criteria.csv).  The energy is then measured in a
scalar PySCF calculation with the physical comparison of SI Section S23:
unselected occupied active pairs are frozen (kept doubly occupied),
unselected empty pairs stay empty, and the remaining electrons occupy the
selected k orbitals.  The benchmark reports

    Delta E(k) = E_sel(k) - E_ref          (mHa)
    eta(k)     = (E_min(k) - E_pool) / (E_sel(k) - E_pool)

with E_ref the s_pp six-pair valence set {2,3,4,7,8,9} and E_min(k) the
lowest energy among the five selector sets and the random baseline sets
sampled at that k (40 draws, NumPy default_rng seed 0, deduplicated).

The scalar setting (uncontracted dyall.v2z, N-N 1.0977 Angstrom,
RHF + CASSCF(10,10)) follows the M124 cross-check.  Table S32 quotes
Delta E to 0.1 mHa; reruns can differ at the 0.01 mHa level because the
CASSCF active orbitals are defined up to active-active rotations.
PySCF is required:

    pip install pyscf

Usage:
    python examples/n2_benchmark/run_n2_benchmark.py [--json PATH]
"""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from pyscf import gto, mcscf, scf

HERE = Path(__file__).resolve().parent

N_S = [1.18811750e4, 1.75538845e3, 3.95938764e2, 1.11307086e2,
       3.58959691e1, 1.26367612e1, 4.66951503e0, 1.29793688e0,
       5.15279750e-1, 1.79915698e-1]
N_P = [4.76179541e1, 1.09319427e1, 3.29673806e0, 1.12932532e0,
       3.93173563e-1, 1.31750516e-1]
N_D = [8.26922465e-1]
BASIS = {"N": [[0, [v, 1.0]] for v in N_S]
         + [[1, [v, 1.0]] for v in N_P]
         + [[2, [v, 1.0]] for v in N_D]}

# Reference pair label (SI) -> PySCF active orbital (1-based, RHF order).
# The map follows the M124 scalar cross-check; pair 5 is the known
# 4sigma_g (DIRAC) vs 3pi_u (PySCF) active-space difference.
PAIR_TO_ACTIVE = {1: 1, 2: 3, 3: 6, 4: 7, 5: 10,
                  6: 2, 7: 4, 8: 5, 9: 8, 10: 9}

KS = range(5, 11)


def entropy(n):
    if n <= 0.0 or n >= 1.0:
        return 0.0
    return -n * math.log(n) - (1.0 - n) * math.log(1.0 - n)


def load_criteria(path):
    pairs = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            pairs.append({"pair": int(row["pair"]), "n": float(row["n"]),
                          "s_pp": float(row["s_pp"]), "I": float(row["I"]),
                          "shell": row["shell"]})
    pairs.sort(key=lambda item: item["pair"])
    return pairs


def selector_orders(pairs):
    count = len(pairs)
    s_pp = np.array([item["s_pp"] for item in pairs])
    info = np.array([item["I"] for item in pairs])
    score = 0.3 * s_pp / s_pp.max() + 0.4 * info / info.max()
    orders = {
        "abs_n": sorted(range(count),
                        key=lambda i: abs(2.0 * pairs[i]["n"] - 1.0)),
        "s_p": sorted(range(count),
                      key=lambda i: entropy(pairs[i]["n"]), reverse=True),
        "s_pp": sorted(range(count),
                       key=lambda i: pairs[i]["s_pp"], reverse=True),
        "I": sorted(range(count),
                    key=lambda i: pairs[i]["I"], reverse=True),
        "score": sorted(range(count), key=lambda i: score[i], reverse=True),
    }
    return {name: [pairs[i]["pair"] for i in order]
            for name, order in orders.items()}


def frozen_casci(mc, selected_active):
    """CASCI with unselected occupied active pairs frozen."""
    ncore = mc.ncore
    ncas = mc.ncas
    active = list(range(ncore, ncore + ncas))
    rdm1 = mc.fcisolver.make_rdm1(mc.ci, mc.ncas, mc.nelecas)
    diag = np.diag(np.asarray(rdm1)).real
    occupied = [active[i] for i in range(ncas) if diag[i] > 0.5]
    frozen = [index for index in occupied if index not in selected_active]
    rest = [index for index in active
            if index not in selected_active and index not in frozen]
    order = (list(range(ncore)) + frozen + list(selected_active) + rest
             + list(range(ncore + ncas, mc.mo_coeff.shape[1])))
    mo = mc.mo_coeff[:, order]
    nelec = int(sum(mc.nelecas)) - 2 * len(frozen)
    casci = mcscf.CASCI(mc.mol, len(selected_active), nelec)
    casci.ncore = ncore + len(frozen)
    casci.mo_coeff = mo
    casci.verbose = 0
    return float(casci.kernel()[0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, default=None,
                        help="write the benchmark data to this JSON file")
    args = parser.parse_args()

    pairs = load_criteria(HERE / "n2_cas1010_criteria.csv")
    orders = selector_orders(pairs)
    if orders["abs_n"] != orders["s_p"]:
        raise RuntimeError("abs_n and s_p orders differ; the merged "
                           "|n-1|/s_p column of Table S32 is not valid")
    print("selector orders (reference pair labels):")
    for name, order in orders.items():
        print(f"  {name:5s} {order}")

    mol = gto.M(atom="N 0 0 0; N 0 0 1.0977", basis=BASIS, unit="Angstrom",
                cart=True, spin=0, verbose=0)
    mf = scf.RHF(mol).run()
    mc = mcscf.CASSCF(mf, 10, 10)
    mc.verbose = 0
    mc.kernel()
    e_pool = frozen_casci(mc, list(range(mc.ncore, mc.ncore + mc.ncas)))
    print(f"\nE_pool (CASCI 10 orbitals) = {e_pool:.9f} Ha")

    cache = {}

    def energy_for(pair_set):
        key = tuple(sorted(pair_set))
        if key not in cache:
            selected = [mc.ncore + PAIR_TO_ACTIVE[pair] - 1 for pair in key]
            cache[key] = frozen_casci(mc, selected)
        return cache[key]

    energies = {}
    sets = {}
    for name, order in orders.items():
        for k in KS:
            chosen = order[:k]
            sets[(name, k)] = chosen
            energies[(name, k)] = energy_for(chosen)

    e_ref = energies[("s_pp", 6)]
    print(f"E_ref (s_pp k=6, valence six) = {e_ref:.9f} Ha\n")

    rng = np.random.default_rng(0)
    random_energies = {}
    for k in KS:
        draws = sorted({tuple(sorted(int(x) for x in
                                    rng.choice(range(1, 11), size=k,
                                               replace=False)))
                        for _ in range(40)})
        random_energies[k] = {sample: energy_for(sample) for sample in draws}
        print(f"random k={k}: {len(draws)} unique sets, "
              f"min Delta E = {1000.0 * (min(random_energies[k].values()) - e_ref):+.1f} mHa")

    rows = {}
    for k in KS:
        e_min = min([energies[(name, k)] for name in orders]
                    + list(random_energies[k].values()))
        for name in orders:
            energy = energies[(name, k)]
            rows.setdefault(name, []).append({
                "k": k,
                "pairs": sets[(name, k)],
                "energy": energy,
                "delta_mha": 1000.0 * (energy - e_ref),
                "eta": (e_min - e_pool) / (energy - e_pool),
            })

    columns = [("abs_n", "|n-1|/s_p"), ("s_pp", "s_pp"),
               ("I", "I"), ("score", "score")]
    print("Delta E (mHa) relative to E_ref")
    print("  k  " + "".join(f"{label:>10s}" for _, label in columns))
    for i, k in enumerate(KS):
        line = f"{k:3d}  "
        line += "".join(f"{rows[name][i]['delta_mha']:+10.1f}"
                        for name, _ in columns)
        print(line)

    print("\neta(k) = (E_min - E_pool) / (E_sel - E_pool)")
    print("  k  " + "".join(f"{label:>10s}" for _, label in columns))
    for i, k in enumerate(KS):
        line = f"{k:3d}  "
        line += "".join(f"{rows[name][i]['eta']:10.3f}"
                        for name, _ in columns)
        print(line)

    for name, _ in columns:
        k_star = min((row["k"] for row in rows[name] if row["eta"] >= 0.99),
                     default=None)
        print(f"  k*({name}) = {k_star}")

    if args.json:
        output = {"system": "N2", "n_pairs": 10, "n_electrons": 10,
                  "e_pool_hartree": e_pool, "e_ref_hartree": e_ref,
                  "pair_to_active": PAIR_TO_ACTIVE, "orders": orders,
                  "random_baseline": {
                      "seed": 0, "draws_per_k": 40,
                      "n_unique_by_k": {k: len(random_energies[k])
                                        for k in KS},
                      "min_energy_by_k": {
                          k: min(random_energies[k].values())
                          for k in KS}},
                  "selectors": rows}
        args.json.write_text(json.dumps(output, indent=1) + "\n")
        print(f"\nwritten {args.json}")


if __name__ == "__main__":
    main()
