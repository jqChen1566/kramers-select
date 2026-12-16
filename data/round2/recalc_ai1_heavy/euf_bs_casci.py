"""Broken-symmetry EuF scalar surrogate: CASCI(8e,12o) and diagnostics.

Reads the converged Ms=0 broken-symmetry UHF solution (uhf_bs.npz), builds
spin-summed natural orbitals from S^{1/2} D S^{1/2}, chooses the 12-orbital
candidate pool (eight frontier open-shell natural orbitals plus four
virtual natural orbitals with the largest Eu 4f/5d/6s + F 2p projection),
and runs scalar CASCI(8,12).  Saves the wavefunction data needed by the
competitor-method comparison script.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from pyscf import gto, mcscf, scf

M180_CODE = "<DATA_ROOT>/m180_competitors/code"
sys.path.insert(0, M180_CODE)
import rdm  # noqa: E402
from systems import shell_populations  # noqa: E402

ROOT = Path("<DATA_ROOT>/m180_competitors")
BS_DIR = Path("<DATA_ROOT>/recalc_ai1_20261216/euf_bs")
BASIS = json.loads((ROOT / "basis" / "dyall_v2z.json").read_text())

# zero-based natural-orbital indices chosen from the BS natural orbitals:
# 32..39 are the eight frontier open-shell orbitals (occ 1.11..0.89);
# 40, 41, 51, 52 are the four virtual orbitals with the largest target
# (Eu f/s/d + F p) projection.  All indices refer to Cnat sorted by
# descending natural occupation.
POOL_GLOBAL = [32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 51, 52]
N_CORE = 32
N_CAS = 12
NELECAS = 8


def make_mol():
    atom = "Eu 0 0 0; F 0 0 2.00"
    return gto.M(atom=atom, basis={"Eu": BASIS["Eu"], "F": BASIS["F"]},
                 unit="Angstrom", spin=0, verbose=0)


def natural_orbitals_from_uhf(mol, npz):
    S = mol.intor("int1e_ovlp")
    w, U = np.linalg.eigh(S)
    Sh = U @ np.diag(np.sqrt(w)) @ U.T
    Smh = U @ np.diag(1.0 / np.sqrt(w)) @ U.T
    Ca, Cb = npz["mo_coeff"]
    oa, ob = npz["mo_occ"]
    D = Ca @ np.diag(oa) @ Ca.T + Cb @ np.diag(ob) @ Cb.T
    D = 0.5 * (D + D.T)
    M = Sh @ D @ Sh
    nocc, W = np.linalg.eigh(M)
    order = np.argsort(nocc)[::-1]
    nocc = nocc[order]
    W = W[:, order]
    Cnat = Smh @ W
    # verify S-orthonormality
    err = float(np.max(np.abs(Cnat.T @ S @ Cnat - np.eye(Cnat.shape[1]))))
    return S, D, Cnat, nocc, err


def target_projection(mol, C):
    """Sum of Eu f/s/d and F p Mulliken-population proxies (per MO)."""
    pops = shell_populations(mol, C)
    fams = ["Eu f", "Eu s", "Eu d", "F p"]
    return np.array([sum(p.get(f, 0.0) for f in fams) for p in pops]), pops


def main():
    t0 = time.time()
    mol = make_mol()
    npz = np.load(BS_DIR / "uhf_bs.npz")
    S, D, Cnat, nocc, orth_err = natural_orbitals_from_uhf(mol, npz)
    e_bs = float(npz["e_tot"])
    s2 = float(npz["spin_square"])
    print("BS UHF E", e_bs, "S2", s2, "orth_err", orth_err, flush=True)
    print("natural occupations sum", nocc.sum(), "top 45:",
          [round(float(x), 5) for x in nocc[:45]], flush=True)
    # update the UHF JSON with safe Python types
    info = {
        "system": "EuF",
        "method": "UHF broken-symmetry Ms=0, X2C dyall.v2z",
        "basis": "dyall_v2z (M180 basis JSON)",
        "geometry": "Eu-F 2.00 Angstrom",
        "e_tot_Ha": e_bs,
        "converged": True,
        "spin_square": s2,
        "nao": int(mol.nao),
        "nelectron": int(mol.nelectron),
        "natural_occupations_top45": [float(x) for x in nocc[:45]],
        "natural_orthonormality_max_error": orth_err,
    }
    (BS_DIR / "uhf_bs.json").write_text(json.dumps(info, indent=1))

    proj, pops = target_projection(mol, Cnat)
    table = []
    for g in range(32, 56):
        dom = max(pops[g], key=pops[g].get)
        table.append({
            "nat_index": g,
            "nat_index_1based": g + 1,
            "natural_occupation": float(nocc[g]),
            "dominant": dom,
            "dominant_population": float(pops[g][dom]),
            "target_projection": float(proj[g]),
            "shells": {k: float(v) for k, v in sorted(
                pops[g].items(), key=lambda kv: -kv[1])[:6] if abs(v) > 1e-3},
        })
    print("natural orbital table 32..55:", flush=True)
    for row in table:
        print(row, flush=True)

    # ordered orbital space: core natural orbitals (0..31), pool (12), rest
    core_global = list(range(N_CORE))
    pool_global = list(POOL_GLOBAL)
    rest_global = [i for i in range(mol.nao)
                   if i not in core_global and i not in pool_global]
    order = core_global + pool_global + rest_global
    C_ord = Cnat[:, order]
    occ_ord = np.zeros(mol.nao)
    occ_ord[:N_CORE] = 2.0

    # mf object carrying the X2C Hamiltonian for CASCI
    mf = scf.RHF(mol).x2c()
    mf.mo_coeff = C_ord
    mf.mo_occ = occ_ord
    mc = mcscf.CASCI(mf, N_CAS, NELECAS)
    mc.ncore = N_CORE
    mc.mo_coeff = C_ord
    mc.verbose = 4
    t1 = time.time()
    mc.kernel()
    e_cas = float(mc.e_tot)
    print("CASCI energy", e_cas, "S2 solver", getattr(mc.fcisolver, "spin_square", None), "elapsed", time.time() - t1, flush=True)

    s1 = rdm.single_orbital_entropy(mc)
    s1_p, s2_p, mi = rdm.mutual_information(mc)
    U, nat_act, p4 = rdm.natural_orbitals(mc)
    nat_s1 = rdm.local_entropy(p4)
    dm1, dm2 = rdm.rdm12(mc)
    pool_table = []
    for k, g in enumerate(pool_global):
        p = pops[g]
        dom = max(p, key=p.get)
        pool_rows = {key: float(val) for key, val in p.items()
                     if abs(val) > 1e-3}
        pool_table.append({
            "pool_index": k,
            "nat_index": g,
            "nat_index_1based": g + 1,
            "natural_occupation": float(nocc[g]),
            "dominant": dom,
            "dominant_population": float(p[dom]),
            "target_projection": float(proj[g]),
            "shells": pool_rows,
        })
        print("pool", k, g, dom, round(float(pops[g][dom]), 3),
              "natocc", round(float(nocc[g]), 5), flush=True)

    out = {
        "system": "EuF",
        "surrogate": "broken-symmetry Ms=0 UHF (X2C, dyall.v2z)",
        "e_uhf_bs_Ha": e_bs,
        "spin_square_uhf_bs": s2,
        "e_casci_Ha": e_cas,
        "nat_orthonormality_max_error": orth_err,
        "n_core": N_CORE,
        "ncas": N_CAS,
        "nelecas": NELECAS,
        "pool_global": pool_global,
        "pool_global_1based": [g + 1 for g in pool_global],
        "reference_select": list(range(8)),
        "reference_full": list(range(8)),
        "reference_shells_chemical": {"Eu f": 7, "Eu s": 1},
        "pool_dominant_shells": [row["dominant"] for row in pool_table],
        "pool_dominant_counts": {},
        "pool_table": pool_table,
        "s1_pool": s1.tolist(),
        "s1_working_pool": s1_p.tolist(),
        "mutual_information_max": float(np.max(mi)),
        "mutual_information": mi.tolist(),
        "natural_occupations_active": nat_act.tolist(),
        "natural_s1_active": nat_s1.tolist(),
        "s1_natural_orbital_entropy": nat_s1.tolist(),
        "natural_orbital_U": U.tolist(),
        "rdm1_active": dm1.tolist(),
        "ci_shape": list(np.asarray(mc.ci).shape),
        "elapsed_s": round(time.time() - t0, 1),
    }
    counts = {}
    for sh in out["pool_dominant_shells"]:
        counts[sh] = counts.get(sh, 0) + 1
    out["pool_dominant_counts"] = counts

    np.savez_compressed(
        BS_DIR / "casci_bs.npz",
        Cnat=Cnat, nocc=nocc, C_ord=C_ord, core_global=np.array(core_global),
        pool_global=np.array(pool_global), ci=np.asarray(mc.ci),
        e_casci=np.array(e_cas),
    )
    (BS_DIR / "casci_bs.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items()
                      if k not in ("mutual_information", "natural_orbital_U",
                                   "rdm1_active")}, indent=1), flush=True)


if __name__ == "__main__":
    main()
