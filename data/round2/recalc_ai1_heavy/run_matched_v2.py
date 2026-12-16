"""Matched-determinant fixed-orbital CASCI enumeration for NdF 11-pair Omega=9/2.

Usage:
  python run_matched.py single 6,3,1,2,10 baseline
  python run_matched.py all out.json results_dir workers ranks
"""
import json
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from itertools import combinations
from pathlib import Path

import h5py
import numpy as np

PAM = "<DATA_ROOT>/dirac-src/build/pam"
DIRAC = "<DATA_ROOT>/m73/patched_bin/dirac.x"
SOURCE_H5 = "<DATA_ROOT>/m159_review_d2/pool.h5"
MOL = "<DATA_ROOT>/p33/m143/om9_11from8p/NdF_so_ecp.mol"
BASIS = "<DATA_ROOT>/p33/m143/om9_11from8p/NDTZVP"
MO_GROUP = "result/wavefunctions/scf/mobasis/"
PER_ORBITAL = ("orbitals", "eigenvalues", "occupations", "symmetry", "shell_id")
N_INACTIVE = 18
N_ACTIVE = 11
N_MO = 126

TEMPLATE = """**DIRAC
.TITLE
NdF 11pair fixed-orbital CASCI selected {tag}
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
 1
*OPTIMI
.MAX CI
 100
.MXCIVE
 40
.NOOCCN
**END OF
"""


def permute_h5(source, target, selected):
    k = len(selected)
    complement = [p for p in range(1, N_ACTIVE + 1) if p not in selected]
    # zero-based permutation of checkpoint orbitals: inactive 0..17,
    # selected active pairs (active pair p is index 18+p-1), complement,
    # then virtuals 29..125.
    permutation = list(range(N_INACTIVE))
    permutation += [N_INACTIVE + p - 1 for p in selected]
    permutation += [N_INACTIVE + p - 1 for p in complement]
    permutation += list(range(N_INACTIVE + N_ACTIVE, N_MO))
    if sorted(permutation) != list(range(N_MO)):
        raise ValueError("bad permutation")
    shutil.copyfile(source, target)
    with h5py.File(target, "r+") as handle:
        group = handle[MO_GROUP]
        n_mo = int(group["n_mo"][0])
        n_basis = int(group["n_basis"][0])
        orbitals = group["orbitals"][()].reshape(n_mo, n_basis)
        group["orbitals"][...] = orbitals[permutation, :].flatten()
        for name in PER_ORBITAL[1:]:
            values = group[name][()]
            try:
                group[name][...] = values[permutation]
            except Exception:
                pass
    return permutation


def run_one(tag, selected, run_root, ranks=8, keep=False):
    run_dir = Path(run_root) / f"set_{tag}"
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    shutil.copyfile(MOL, run_dir / "mol.mol")
    shutil.copyfile(BASIS, run_dir / "NDTZVP")
    permute_h5(SOURCE_H5, run_dir / "CHECKPOINT.h5", selected)
    (run_dir / "calc.inp").write_text(
        TEMPLATE.format(tag=tag), encoding="utf-8")
    scratch = Path(f"<DATA_ROOT>/recalc_ai1_20261216/scratch/md_{tag}")
    scratch.mkdir(parents=True, exist_ok=True)
    mpirun = f"<DATA_ROOT>/dirac-env/bin/mpirun -np {ranks}"
    t0 = time.time()
    with open(run_dir / "pam.log", "w") as log:
        subprocess.run(
            [PAM, "--inp=calc.inp", "--mol=mol.mol", f"--mpirun={mpirun}",
             "--mb=4000", f"--dirac={DIRAC}", "--put=CHECKPOINT.h5",
             f"--scratch={scratch}", "--incmo", "--keep_scratch",
             "--get=KRCI_CVECS.*", "--noarch", "--nobackup"],
            cwd=run_dir, stdout=log, stderr=subprocess.STDOUT, check=False)
    wall = time.time() - t0
    out_path = run_dir / "calc_mol.out"
    energy = None
    dets = None
    if out_path.exists():
        text = out_path.read_text(errors="replace")
        matches = re.findall(r"Final KR-MCSCF energy:\s*(-?\d+\.\d+)", text)
        if matches:
            energy = float(matches[-1])
        dm = re.findall(r"Number of determinants\s+(\d+)", text)
        if dm:
            dets = int(dm[-1])
    if not keep:
        shutil.rmtree(scratch, ignore_errors=True)
        # keep compact output only; remove bulky scratch copies
        for p in run_dir.glob("KRCI_CVECS.*"):
            try:
                p.unlink()
            except OSError:
                pass
    return {
        "tag": tag,
        "selected": list(selected),
        "energy_Ha": energy,
        "determinants": dets,
        "wall_s": round(wall, 2),
    }


def main():
    mode = sys.argv[1]
    if mode == "single":
        selected = [int(x) for x in sys.argv[2].split(",")]
        label = sys.argv[3]
        run_root = sys.argv[4] if len(sys.argv) > 4 else "<DATA_ROOT>/recalc_ai1_20261216/matched_det/test"
        ranks = int(sys.argv[5]) if len(sys.argv) > 5 else 8
        result = run_one(label, selected, run_root, ranks=ranks, keep=True)
        print(json.dumps(result, indent=1))
        return

    out_path = Path(sys.argv[2])
    run_root = Path(sys.argv[3])
    workers = int(sys.argv[4])
    ranks = int(sys.argv[5])
    run_root.mkdir(parents=True, exist_ok=True)
    combos = list(combinations(range(1, N_ACTIVE + 1), 5))
    done = {}
    if out_path.exists():
        try:
            for row in json.loads(out_path.read_text()):
                if row.get("energy_Ha") is not None and row.get("determinants") is not None:
                    done[tuple(row["selected"])] = row
        except Exception:
            done = {}
    def work(combo):
        tag = "_".join(str(x) for x in combo)
        if combo in done:
            return done[combo]
        return run_one(tag, combo, run_root, ranks=ranks, keep=False)

    results = list(done.values())
    print(f"starting {len(combos)} subsets, {len(done)} cached, workers={workers}, ranks={ranks}", flush=True)
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(work, c): c for c in combos}
        for fut in as_completed(futs):
            try:
                row = fut.result()
            except Exception as exc:
                row = {"selected": list(futs[fut]), "error": str(exc)}
            results.append(row)
            if len(results) % 10 == 0 or len(results) == len(combos):
                out_path.write_text(json.dumps(results, indent=1), encoding="utf-8")
                good = sum(1 for r in results if r.get("energy_Ha") is not None)
                print(f"done {len(results)}/{len(combos)} (good {good})", flush=True)
    out_path.write_text(json.dumps(results, indent=1), encoding="utf-8")
    print("finished", out_path, flush=True)


if __name__ == "__main__":
    main()
