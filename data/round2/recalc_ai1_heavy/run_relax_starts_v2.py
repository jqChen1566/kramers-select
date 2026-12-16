"""Multi-start relaxed KRMCSCF tests for the NdF single-component five-pair space.

Five starts in the 11-pair Omega=9/2 candidate set:
  1 baseline: canonical common-start orbitals, no perturbation, MAX MACRO 30
  2 scf_guess: SCF checkpoint orbitals in the selected active-space ordering
  3 rot_seed1: symmetry-preserving random active rotations (GAS1/GAS2 blocks)
  4 rot_seed2: independent random rotations
  5 rot_seed3: independent random rotations
"""
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np
from scipy.linalg import expm
from concurrent.futures import ThreadPoolExecutor, as_completed

POOL_H5 = "<DATA_ROOT>/m159_review_d2/pool.h5"
SCF_H5 = "<DATA_ROOT>/p33/m143/om9_11from8p/CHECKPOINT.h5"
MOL = "<DATA_ROOT>/p33/m143/om9_11from8p/NdF_so_ecp.mol"
BASIS = "<DATA_ROOT>/p33/m143/om9_11from8p/NDTZVP"
PAM = "<DATA_ROOT>/dirac-src/build/pam"
DIRAC = "<DATA_ROOT>/m73/patched_bin/dirac.x"
MPIRUN = "<DATA_ROOT>/dirac-env/bin/mpirun -np 8"
MO_GROUP = "result/wavefunctions/scf/mobasis/"
PER_ORBITAL = ("orbitals", "eigenvalues", "occupations", "symmetry", "shell_id")
SELECTED = [6, 10, 11, 5, 7]
N_INACTIVE = 18
N_ACTIVE = 11
N_MO = 126

TEMPLATE = """**DIRAC
.TITLE
NdF setB relaxed start {label}
.ANALYZE
.WAVE FUNCTION
**MOLECULE
.SYMMETRY
CINFV
**HAMILTONIAN
.ECP
**WAVE FUNCTION
.KRMCSCF
*KRMCSCF
.CI PROGRAM
LUCIAREL
.INACTIVE
 18
.GAS SHELL
 2
 5 5 / 5
 5 5 / 6
.SYMMETRY
 9
.THRPCI
 1.0e-8
.PRINT
 1
.MAX MACRO
 30
*OPTIMI
{damp}.MAX CI
 100
.MXCIVE
 40
.NOOCCN
**END OF
"""


def make_checkpoint(source, target, rotate_seed=None, scale=0.0):
    shutil.copyfile(source, target)
    permutation = list(range(N_INACTIVE))
    permutation += [N_INACTIVE + p - 1 for p in SELECTED]
    permutation += [N_INACTIVE + p - 1 for p in range(1, N_ACTIVE + 1)
                    if p not in SELECTED]
    permutation += list(range(N_INACTIVE + N_ACTIVE, N_MO))
    if sorted(permutation) != list(range(N_MO)):
        raise ValueError("bad permutation")
    with h5py.File(target, "r+") as handle:
        group = handle[MO_GROUP]
        n_mo = int(group["n_mo"][0])
        n_basis = int(group["n_basis"][0])
        orb = group["orbitals"][()].reshape(n_mo, n_basis)
        orb = orb[permutation, :]
        sym = group["symmetry"][()]
        sym = sym[permutation]
        if rotate_seed is not None:
            rng = np.random.default_rng(rotate_seed)
            # active global positions in permuted checkpoint: 18..28 (0-based);
            # pair positions inside active window: selected order 0..4;
            # complement ascending order 5..10.
            # symmetry values from permuted sym array.
            active_pos = list(range(N_INACTIVE, N_INACTIVE + N_ACTIVE))
            active_sym = [int(sym[p]) for p in active_pos]
            # groups by symmetry inside GAS1 (positions 0..4) and GAS2 (5..10)
            for block in (range(0, 5), range(5, 11)):
                by_sym = {}
                for pos in block:
                    by_sym.setdefault(active_sym[pos], []).append(pos)
                for s, positions in by_sym.items():
                    if len(positions) < 2:
                        continue
                    m = len(positions)
                    A = rng.normal(size=(m, m)) * scale / max(1.0, np.sqrt(m))
                    A = A - A.T
                    U = expm(A)
                    rows = orb[[active_pos[p] for p in positions], :].copy()
                    orb[[active_pos[p] for p in positions], :] = U @ rows
        group["orbitals"][...] = orb.flatten()
        group["symmetry"][...] = sym
        for name in PER_ORBITAL[1:]:
            if name == "symmetry":
                continue
            values = group[name][()]
            group[name][...] = values[permutation]
    return active_sym if rotate_seed is not None else None


def run_start(label, source, rotate_seed=None, scale=0.0, damp=0.0, work_root=None):
    run_dir = Path(work_root) / label
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    shutil.copyfile(MOL, run_dir / "mol.mol")
    shutil.copyfile(BASIS, run_dir / "NDTZVP")
    make_checkpoint(source, run_dir / "CHECKPOINT.h5", rotate_seed, scale)
    if damp:
        raise ValueError("optional damping is not supported by KRMCSCF")
    damp_line = ""
    try:
        max_macro = int(os.environ.get("MAX_MACRO_RELAX", "30"))
    except ValueError:
        max_macro = 30
    template = TEMPLATE.replace(".MAX MACRO" + chr(10) + " 30",
                                ".MAX MACRO" + chr(10) + f" {max_macro}")
    (run_dir / "calc.inp").write_text(
        template.format(label=label, damp=damp_line), encoding="utf-8")
    scratch_root = Path(os.environ.get(
        "SCRATCH_ROOT", "<DATA_ROOT>/recalc_ai1_20261216/scratch"))
    scratch_root.mkdir(parents=True, exist_ok=True)
    scratch = scratch_root / f"relax_{label}"
    if scratch.exists():
        shutil.rmtree(scratch)
    scratch.mkdir(parents=True)
    t0 = time.time()
    with open(run_dir / "pam.log", "w") as log:
        subprocess.run(
            [PAM, "--inp=calc.inp", "--mol=mol.mol", f"--mpirun={MPIRUN}",
             "--mb=6000", f"--dirac={DIRAC}", "--put=CHECKPOINT.h5",
             f"--scratch={scratch}", "--incmo", "--keep_scratch",
             "--get=KRCI_CVECS.*", "--noarch", "--nobackup"],
            cwd=run_dir, stdout=log, stderr=subprocess.STDOUT, check=False)
    wall = time.time() - t0
    out_path = run_dir / "calc_mol.out"
    res = {
        "label": label, "source": source, "rotate_seed": rotate_seed,
        "rotation_scale": scale, "damp": damp, "wall_s": round(wall, 1),
    }
    if out_path.exists():
        text = out_path.read_text(errors="replace")
        energies = re.findall(r"Total KR-MCSCF energy\s*:\s*(-?\d+\.\d+)", text)
        finals = re.findall(r"Final KR-MCSCF energy:\s*(-?\d+\.\d+)", text)
        grads = re.findall(r"Total gradient\s+\(It\.\s*(\d+)\)\s*:\s*(-?\d+\.\d+)", text)
        fgrad = re.findall(r"Final gradient norm\s*:\s*(-?\d+\.\d+)", text)
        if finals:
            res["final_energy_Ha"] = float(finals[-1])
        elif energies:
            res["last_total_energy_Ha"] = float(energies[-1])
        if grads:
            res["last_iteration"] = int(grads[-1][0])
            res["last_total_gradient"] = float(grads[-1][1])
        if fgrad:
            res["final_gradient_norm"] = float(fgrad[-1])
        res["warning_not_converged"] = "Wave function did not converge" in text
        res["max_macro_warning"] = "Maximum number of macroiterations" in text
    shutil.rmtree(scratch, ignore_errors=True)
    return res


def main():
    work_root = sys.argv[1] if len(sys.argv) > 1 else "<DATA_ROOT>/recalc_ai1_20261216/relaxed_setB"
    Path(work_root).mkdir(parents=True, exist_ok=True)
    specs = [
        ("start1_baseline", POOL_H5, None, 0.0, 0.0),
        ("start2_scf", SCF_H5, None, 0.0, 0.0),
        ("start3_rot_s1", POOL_H5, 20261216, 0.8, 0.0),
        ("start4_rot_s2", POOL_H5, 20261217, 1.2, 0.0),
        ("start5_rot_s3_damp", POOL_H5, 20261218, 0.6, 0.3),
    ]
    results = []
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = {ex.submit(run_start, *spec, work_root=work_root): spec[0]
                for spec in specs}
        for fut in as_completed(futs):
            label = futs[fut]
            try:
                row = fut.result()
            except Exception as exc:
                row = {"label": label, "error": str(exc)}
            results.append(row)
            print(json.dumps(row), flush=True)
            (Path(work_root) / "relax_starts.json").write_text(
                json.dumps(results, indent=1), encoding="utf-8")
    print("all done", work_root, flush=True)


if __name__ == "__main__":
    main()
