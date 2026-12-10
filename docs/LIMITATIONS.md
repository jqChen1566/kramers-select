# Scope and limitations

This file records the validated domain, the data layout, and the known
boundaries of `kramers-select`. The manuscript states the scientific
limitations; this note covers the software and data side.

## Validated domain

- Selection unit: Kramers pairs. Criteria: pair entropy, intra-pair mutual
  information, inter-pair mutual information, spin-orbit participation, and
  shell coverage.
- Exact active-space one- and two-particle density matrices from
  determinant-resolved CI vectors.
- Validated systems: LaF, NdF, EuF, N2, CeF3, TlH, and UF3. Determinant counts
  range from about 10^2 to 10^4; the determinant route is practical in this
  range.
- Two input routes: ORCA scalar CASSCF plus SOC-QDPT output (`PrintWF det` and
  SOC eigenvectors), and DIRAC LUCIAREL determinant-resolved CI printouts plus
  `KRCI_CVECS` vectors.

## State averaging

- Production four-component state-averaged KRMCSCF is not available in DIRAC
  26.1. The five-state analysis in the manuscript is a density average of
  independently optimized states, not a common-basis orbital optimization.
- A prototype patch for same-symmetry two-root averaging was developed against
  DIRAC 26.1 plus the upstream C1 changes. For NdF Omega = 1/2, 495
  determinants, and equal weights, the average energy agrees with
  0.5(E1 + E2) to 3e-13 Hartree and the average density is the weighted sum of
  the two state densities. The prototype is limited to a single macro
  iteration: the CI-orbital coupling (`DIRNR`) is a single-state
  implementation and rewrites the CI vector file with only the target root.
  Multi-macro orbital optimization requires a CI-driver extension and is not
  part of this release.
- Cross-symmetry averaging (Omega = 1/2 to 9/2 for NdF) additionally requires
  a symmetry-loop extension; it is not implemented.

## Four-component DMRG

- No DMRG interface is included. The manuscript compares the determinant route
  with DMRG at the workflow and scaling level only.
- A direct numerical comparison with four-component DMRG remains future work.

## Data

- `data/` contains the derived tables and the raw DIRAC/ORCA files used by the
  benchmark analyses, with SHA256 checksums in `data/ZENODO_MANIFEST.json` and
  `data/raw/MANIFEST_RAW.json`.
- The HDF5 and NPZ raw files are excluded from the Git checkout by
  `.gitignore`; the complete raw data set, including those files, is in the
  Zenodo record (<https://doi.org/10.5281/zenodo.25045383>).
- Derived data are CC BY 4.0; code is MIT.

## Analysis diagnostics

- The D2 benchmark uses a fixed-orbital reference; the 2.63 Ha gap is the only
  constrained value. A relaxed value is not established because the alternative
  mapping does not converge to a stationary point.
- The D7 pool-growth test adds pairs but does not re-optimize intermediate pool
  sizes.
- The D8 growth test reproduces the NdF selection but is not an end-to-end
  automation.
- The D11 T-odd residual is threshold- and path-dependent; a second starting
  point was not established.

## DIRAC patches

- The patches in `patches/` are provided against DIRAC 26.1 with the upstream
  C1 changes (merge request !450). They are not upstreamed.
- The patches are independent of the Python package and are not required for
  the ORCA route.
