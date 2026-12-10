# DIRAC patches

These patches extend DIRAC for the KRMCSCF and LUCIAREL workflows used by
`kramers-select`. They are independent of the Python package and are required
only for the DIRAC route. Apply them from the DIRAC source root and rebuild
`dirac.x`.

## Covered source branches

- `release-26/`: six patches, generated from and verified against DIRAC
  `release-26` at HEAD `354eeb2`.
- `master-mr450/`: the same changes for the current `master` sources at HEAD
  `6cc0d8f`. It contains patches `02`-`06`; the CI print threshold of `01` is
  already present on `master`. The patch-set version, build commands, and test
  steps are recorded in `master-mr450/README.md`.

All patches were checked with `git apply --recount --check` and applied in
order on clean checkouts of both baseline commits.

## Application

`release-26` (baseline `354eeb2`):

```sh
git apply --recount patches/release-26/01-ciinfo-print-threshold.patch
git apply --recount patches/release-26/02-zero-electron-gas-guard.patch
git apply --recount patches/release-26/03-geth2dia-search-range.patch
git apply --recount patches/release-26/04-luciarel-c1-quit.patch
git apply --recount patches/release-26/05-m2dnz3-nz4-quit.patch
git apply --recount patches/release-26/06-nmax-sym-linear.patch
```

`master` (baseline `6cc0d8f`):

```sh
git apply --recount patches/master-mr450/02-zero-electron-gas-guard.patch
git apply --recount patches/master-mr450/03-geth2dia-search-range.patch
git apply --recount patches/master-mr450/04-luciarel-c1-quit.patch
git apply --recount patches/master-mr450/05-m2dnz3-nz4-quit.patch
git apply --recount patches/master-mr450/06-nmax-sym-linear.patch
```

`02` and `03` modify the same file (`src/luciarel/diagonal_r.F`) and must be
applied in that order. The remaining patches are independent.

## Patch list

| patch | file | purpose |
|---|---|---|
| `01-ciinfo-print-threshold.patch` | `src/luciarel/ciinfo_r.F` | Raise the determinant print cap (`THRES` 1e-2 -> 5e-10, `MAXTRM` 100 -> 10000, `ipot_max` 5 -> 25) so the full CI vector is available for 2-RDM construction. |
| `02-zero-electron-gas-guard.patch` | `src/luciarel/diagonal_r.F` | Include `gasstr.inc` and guard the three diagonal two-electron integral loops when either GAS shell holds zero electrons (`MXGSOC = 0`), returning zero instead of calling `geth2dia_sigden`. |
| `03-geth2dia-search-range.patch` | `src/luciarel/diagonal_r.F` | Search the whole diagonal integral table (`INT = 1..NDIAINT`), skip zero placeholder entries, and return zero with a warning instead of aborting when no integral is found. |
| `04-luciarel-c1-quit.patch` | `src/luciarel/symmetry_setup.F90` | Disable the hard-coded C1 double-group abort so the existing C1 code path can run. |
| `05-m2dnz3-nz4-quit.patch` | `src/krmc/krmcmlf.F` | Disable the hard-coded `NZ=4` abort in `M2DNZ3`; the conversion formulas below it were already present but unreachable. |
| `06-nmax-sym-linear.patch` | `src/main/dirac.F` | Set `NMAX_SYM = 128` for linear symmetry (the C32 double group used by linear KR-CI) instead of `2*NBSYM`. |
