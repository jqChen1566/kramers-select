"""EuF broken-symmetry Ms=0 UHF (X2C, dyall.v2z) from the high-spin 9Sigma ROHF guess.

Builds the Ms=0 determinant by splitting the eight singly occupied high-spin
orbitals into four alpha-only and four beta-only spatial orbitals, then runs
UHF with the same scalar X2C Hamiltonian and dyall.v2z basis as the M180
high-spin scalar surrogate.
"""
import json
import time
from pathlib import Path

import numpy as np
from pyscf import gto, scf

ROOT = Path("<DATA_ROOT>/m180_competitors")
BASIS = json.loads((ROOT / "basis" / "dyall_v2z.json").read_text())
OUT = Path("<DATA_ROOT>/recalc_ai1_20261216/euf_bs")
OUT.mkdir(parents=True, exist_ok=True)


def make_mol():
    atom = "Eu 0 0 0; F 0 0 2.00"
    return gto.M(atom=atom, basis={"Eu": BASIS["Eu"], "F": BASIS["F"]},
                 unit="Angstrom", spin=0, verbose=0)


def main():
    started = time.time()
    mol = make_mol()
    high = np.load(ROOT / "results" / "EuF" / "scf.npz")
    C = high["mo_coeff"]
    occ = high["mo_occ"]
    print("mol nao", mol.nao, "nelec", mol.nelectron, "high E", float(high["e_tot"]),
          "single idx", list(np.where(occ == 1.5 - 0.5)[0]),
          flush=True)
    core = list(np.where(occ == 2)[0])
    single = list(np.where(occ == 1)[0])
    if len(single) != 8:
        raise RuntimeError(f"expected 8 singly occupied orbitals, got {len(single)}")
    # Split the eight open-shell orbitals into four alpha-only and four beta-only
    # spatial orbitals; keep the core doubly occupied.
    alpha_open = [single[0], single[2], single[4], single[6]]
    beta_open = [single[1], single[3], single[5], single[7]]
    alpha_occ = sorted(core + alpha_open)
    beta_occ = sorted(core + beta_open)
    n = C.shape[1]
    rem_a = [i for i in range(n) if i not in alpha_occ]
    rem_b = [i for i in range(n) if i not in beta_occ]
    order_a = alpha_occ + rem_a
    order_b = beta_occ + rem_b
    Ca = C[:, order_a]
    Cb = C[:, order_b]
    occa = np.zeros(n)
    occb = np.zeros(n)
    occa[:len(alpha_occ)] = 1.0
    occb[:len(beta_occ)] = 1.0
    mf = scf.UHF(mol).x2c()
    mf.max_cycle = 100
    mf.conv_tol = 1e-9
    mf.diis_space = 20
    mf.verbose = 4
    mf.mo_coeff = np.array([Ca, Cb])
    mf.mo_occ = np.array([occa, occb])
    print("initial alpha_open", alpha_open, "beta_open", beta_open, flush=True)
    e = mf.kernel()
    elapsed = time.time() - started
    print("UHF E", e, "converged", mf.converged, "elapsed", elapsed, flush=True)
    s2 = None
    try:
        s2 = float(mf.spin_square()[0])
    except Exception as exc:
        print("spin_square error", exc, flush=True)
    info = {
        "system": "EuF", "method": "UHF broken-symmetry Ms=0, X2C dyall.v2z",
        "basis": "dyall_v2z (M180 basis JSON)", "geometry": "Eu-F 2.00 Angstrom",
        "alpha_open_indices_0based_from_highspin": alpha_open,
        "beta_open_indices_0based_from_highspin": beta_open,
        "e_tot_Ha": float(e), "converged": bool(mf.converged),
        "spin_square": s2, "elapsed_s": round(elapsed, 1),
        "n_alpha_occ": len(alpha_occ), "n_beta_occ": len(beta_occ),
        "nao": int(mol.nao), "nelectron": int(mol.nelectron),
    }
    np.savez_compressed(OUT / "uhf_bs.npz", mo_coeff=mf.mo_coeff,
                        mo_energy=mf.mo_energy, mo_occ=mf.mo_occ, e_tot=e,
                        spin_square=s2 if s2 is not None else np.nan)
    (OUT / "uhf_bs.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    print(json.dumps(info, indent=1), flush=True)


if __name__ == "__main__":
    main()
