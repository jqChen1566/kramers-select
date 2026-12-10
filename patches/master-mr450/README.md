# DIRAC master patch set (master-mr450)

Versioned patch set for the current DIRAC `master` sources used by the
KRMCSCF/LUCIAREL workflow. Baseline and test record:

| item | value |
|---|---|
| patch-set version | 0.1.1 |
| DIRAC branch | `master` |
| baseline commit | `6cc0d8f` |
| generated | 2026-12-10 |
| package release | kramers-select 0.1.1 |

The CI-print threshold change (`01`) is already present on `master`, so this
set contains patches `02`-`06`. The `release-26` directory contains the full
`01`-`06` set for the `release-26` branch at `354eeb2`.

## Application order

Apply from the DIRAC source root on a clean checkout:

```sh
git checkout 6cc0d8f
git apply --recount --check patches/master-mr450/02-zero-electron-gas-guard.patch
git apply --recount --check patches/master-mr450/03-geth2dia-search-range.patch
git apply --recount --check patches/master-mr450/04-luciarel-c1-quit.patch
git apply --recount --check patches/master-mr450/05-m2dnz3-nz4-quit.patch
git apply --recount --check patches/master-mr450/06-nmax-sym-linear.patch
git apply --recount patches/master-mr450/02-zero-electron-gas-guard.patch
git apply --recount patches/master-mr450/03-geth2dia-search-range.patch
git apply --recount patches/master-mr450/04-luciarel-c1-quit.patch
git apply --recount patches/master-mr450/05-m2dnz3-nz4-quit.patch
git apply --recount patches/master-mr450/06-nmax-sym-linear.patch
```

`02` and `03` modify the same file (`src/luciarel/diagonal_r.F`) and must be
applied in that order; the other patches are independent.

## Patches

| patch | file | purpose |
|---|---|---|
| `02-zero-electron-gas-guard.patch` | `src/luciarel/diagonal_r.F` | Guard the diagonal two-electron integral loops when a GAS shell holds zero electrons (`MXGSOC = 0`); return zero instead of calling `geth2dia_sigden`. |
| `03-geth2dia-search-range.patch` | `src/luciarel/diagonal_r.F` | Search the full diagonal integral table, skip zero placeholders, and return zero with a warning instead of aborting. |
| `04-luciarel-c1-quit.patch` | `src/luciarel/symmetry_setup.F90` | Disable the hard-coded C1 double-group abort so the existing C1 path can run. |
| `05-m2dnz3-nz4-quit.patch` | `src/krmc/krmcmlf.F` | Disable the hard-coded `NZ=4` abort in `M2DNZ3`; the conversion formulas below it are already present. |
| `06-nmax-sym-linear.patch` | `src/main/dirac.F` | Set `NMAX_SYM = 128` for linear symmetry (C32 double group) instead of `2*NBSYM`. |

## Build

```sh
./setup --mpi --fc=mpif90 --cxx=mpicxx
cd build
make -j
```

`dirac.x` and `pam` are written to `build/`. The Python package does not
require these patches; they are needed only for the DIRAC route.

## Test steps

1. Apply check: every `git apply --recount --check` command above exits zero.
2. Build: `make -j` completes and `build/dirac.x`, `build/pam` exist.
3. C1 KRMCSCF: run the LaF3 six-determinant case and check the final
   KR-MCSCF energy `-8790.284708 Ha` with a final gradient of about
   `4.1e-6`.
4. Zero-electron GAS: run one NdF drop-one input (target pair in a second GAS
   shell with zero electrons). The run must converge, the target occupation
   must be zero, and the remaining pairs must carry the active electrons. This
   exercises patches `02` and `03`.
5. LUCIAREL C1: run a six-determinant C1 CI and check that the run does not
   abort at the double-group setup (patch `04`).
6. Linear symmetry: run a linear-molecule KR-CI input and confirm that the
   symmetry array is dimensioned for the C32 double group (patch `06`).

Record the DIRAC commit, compiler, MPI library, and the three checksums of
`dirac.x`, `pam`, and the KRMCSCF output in the release notes.
