"""Recompute and save the full 8x11 natural-pair overlap matrices for the five
NdF eight-pair Omega states vs the 11-pair pool (same conventions as M164)."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

sys.path.insert(0, "work/p143")
sys.path.insert(0, "work/m159")
sys.path.insert(0, "work/p16")
sys.path.insert(0, "work/m164")

from prepare_krmc_checkpoint import read_record
from d6_state_average import (
    N_PAIRS, N_SPINORS, STATES, corrected, determinants_from_terms, swap1, swap2,
)
from parse_dirac_ci import parse_ci_printout
from krci_rdm import rdm1_from_determinants, rdm2_from_determinants

H5_8P = "work/m164/data/ndf_8p_om9b.h5"
KRMC_8P = {
    "1/2": "work/m164/data/krmcscf_8p_om1",
    "3/2": "work/m164/data/krmcscf_8p_om3",
    "5/2": "work/m164/data/krmcscf_8p_om5",
    "7/2": "work/m164/data/krmcscf_8p_om7",
    "9/2": "work/m164/data/krmcscf_8p_om9b",
}
KRMC_11P = "work/m164/data/krmcscf_11p"
POOL_RDM = "work/m143/m143_om9_11from8p_rdm.npz"
N_PAIRS_11 = 11
ACTIVE_8 = list(range(18, 26))
ACTIVE_11 = list(range(18, 29))


def load_h5(path):
    import h5py
    with h5py.File(path, "r") as handle:
        mo = handle["result/wavefunctions/scf/mobasis"]
        n_mo = int(mo["n_mo"][0])
        n_basis = int(mo["n_basis"][0])
        triangle = handle["result/operators/ao_matrices/OVERLAP TFFT"][()]
        dim = int(handle["result/operators/ao_matrices/aobasis_dim"][()][0])
    overlap = np.zeros((dim, dim))
    idx = 0
    for i in range(dim):
        for j in range(i + 1):
            overlap[i, j] = triangle[idx]
            overlap[j, i] = triangle[idx]
            idx += 1
    return n_mo, n_basis, overlap


def neworb(path, n_mo, n_basis):
    data = Path(path).read_bytes()
    return read_record(data, b"NEWORB  ").reshape(n_mo, n_basis)


def natural_block(rdm1, rdm2, n_pairs):
    # pair density diagonalized by the same rotation for the two spinor blocks
    density = np.zeros((n_pairs, n_pairs))
    for k in range(n_pairs):
        for l in range(n_pairs):
            density[k, l] = rdm1[k, l].real + rdm1[k + n_pairs, l + n_pairs].real
    values, vectors = np.linalg.eigh(density)
    order = np.argsort(values)[::-1]
    return values[order], vectors[:, order]


def main():
    n_mo, n_basis, overlap = load_h5(H5_8P)
    c11 = neworb(KRMC_11P, n_mo, n_basis)
    active11 = c11[ACTIVE_11]
    pool = np.load(POOL_RDM)
    _, v11 = natural_block(pool["rdm1_averaged"], pool["rdm2_averaged"], N_PAIRS_11)
    out = {"states": {}}
    for label, path in STATES:
        c8 = neworb(KRMC_8P[label], n_mo, n_basis)
        active8 = c8[ACTIVE_8]
        terms = corrected(parse_ci_printout(path))
        dets, _ = determinants_from_terms(terms, N_PAIRS)
        r1 = rdm1_from_determinants(dets, N_SPINORS)
        r2 = rdm2_from_determinants(dets, N_SPINORS)
        r1a = 0.5 * (r1 + swap1(r1))
        r2a = 0.5 * (r2 + swap2(r2))
        _, v8 = natural_block(r1a, r2a, N_PAIRS)
        O = v8.T @ (active8 @ overlap @ active11.T) @ v11
        out["states"][label] = {
            "overlap_matrix": O.tolist(),
            "absmax_per_state_pair": np.max(np.abs(O), axis=1).tolist(),
        }
        # test fixed pool sets with pure max-overlap one-to-one assignment
        tests = {}
        for name, cols in {"S_A": [0, 1, 2, 3, 4], "S_B": [0, 1, 2, 3, 7]}.items():
            cost = -np.abs(O[:, cols])
            rows, colidx = linear_sum_assignment(cost)
            map_pairs = sorted(int(r) + 1 for r in rows)
            vals = [float(abs(O[r, cols[c]])) for r, c in zip(rows, colidx)]
            tests[name] = {
                "state_pairs": map_pairs,
                "pool_pairs": [int(cols[c]) + 1 for c in colidx],
                "overlaps": vals,
                "min_overlap": min(vals),
            }
        out["states"][label]["assignment"] = tests
        print(label, tests)
    Path("work/recalc_ai1/overlap_full.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8"
    )
    print("wrote work/recalc_ai1/overlap_full.json")


if __name__ == "__main__":
    main()
