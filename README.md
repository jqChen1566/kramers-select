# kramers-select

Spinor-resolved active-space selection for relativistic multiconfiguration calculations.

## 1. Overview

`kramers-select` selects active spaces for relativistic multireference
calculations from the spinor one- and two-particle density matrices. The
selection is built on Kramers pairs: spinors are paired by time reversal, and
each pair is scored by its correlation entropy, its correlation-corrected
mutual information, its spin-orbit participation, and its shell composition.
A coverage rule guarantees that chemically required shells and, for linear
molecules, the sigma/pi frontier pairs enter the active space.

Two input routes are supported:

- ORCA: scalar CASSCF plus SOC-QDPT output with `PrintWF det` determinant
  expansions and SOC eigenvectors. The SOC state is expanded in determinants
  and the spinor 1-RDM and pair RDMs are built from that expansion.
- DIRAC: LUCIAREL determinant-resolved CI printouts (`GASANAS_REL`/`ANACI`)
  and the binary `KRCI_CVECS` vector written by `TODSC`. Exact active-space
  1- and 2-RDMs are constructed from the determinant list and validated
  against analytic identities.

## 2. Installation

```bash
pip install -e .
```

Python 3.13 is required. Runtime dependencies are `numpy` and `h5py`; the
Kramers-pair assignment helper and the MRCONEE parser additionally require
`scipy` (`pip install kramers-select[scipy]`). The test suite additionally
requires `pytest`. An equivalent conda environment is provided:

```bash
conda env create -f environment.yml
conda activate kramers-select
```

## 3. Usage

### 3.1 ORCA route

ORCA input requirements:

```text
%casscf
  nel  N
  norb M
  mult ...
  nroots ...
  PrintWF det
  rel
    dosoc true
    PrintLevel 3
  end
end
```

Run the analysis:

```bash
kramers-select \
  --orca-output path/to/output.out \
  --state 0 \
  --targets La:f,La:d,La:s,F:p \
  --max-pairs 5 \
  --json result.json \
  --report result.md
```

`--state` selects the SOC eigenstate (zero-based). `--doublet-avg` averages
the 1-RDM and pair RDMs over the nearest doublet partner within
`--doublet-threshold` (default 1.0 cm^-1). `--record-dir` writes
`metadata.json`, `arrays.npz` and `checksums.sha256` for reproducible records.

### 3.2 DIRAC route

```bash
kramers-select-dirac \
  --ci-printout path/to/output.out \
  --n-pairs 8 \
  --n-electrons 8 \
  --json dirac_rdm.json
```

The CI printout must contain the determinant-resolved `ANACI` section. The
parser maps alpha indices to unbarred spinors and beta indices to barred
spinors; index `k` and index `k + n_pairs` form one Kramers pair. `--skip-rdm2`
builds only the 1-RDM when the full 2-RDM is not needed.

### 3.3 Python API

```python
import numpy as np
from kramers_select import (
    determinant_to_occupations,
    one_rdm,
    pair_rdm,
    delta_mutual_information,
    select_combined,
)

determinants = {(1, 0, 0, 1): 1 / np.sqrt(2), (0, 1, 1, 0): 1 / np.sqrt(2)}
rdm = one_rdm(determinants, 4)
matrix = pair_rdm(determinants, 0, 1)
criteria = delta_mutual_information(0.5, 0.5, matrix)
```

## 4. Method

### 4.1 RDMs from a determinant-resolved CI vector

A determinant string uses `0`, `2`, `u` and `d` for empty, doubly occupied,
alpha and beta spinors. The SOC state is expanded in determinants, the
expansion is normalized, and the spinor 1-RDM

    rdm1[p, q] = <Psi| a^dag_p a_q |Psi>

and the pair RDM over spinors `i` and `j` in the basis
`|00>, |10>, |01>, |11>` are accumulated with explicit fermionic signs.
For DIRAC CI vectors the exact 2-RDM

    rdm2[p, q, r, s] = <Psi| a^dag_p a^dag_q a_s a_r |Psi>

is constructed and checked for Hermiticity, antisymmetry in `(p, q)` and
`(r, s)`, trace `N(N-1)`, contraction to the 1-RDM, and non-negative
eigenvalues of the pair-transition matrix.

### 4.2 Kramers pairing

Natural spinors are the eigenvectors of the 1-RDM. The time-reversal operator
for a spinor with spatial coefficients `(c_alpha, c_beta)` is

    T (c_alpha, c_beta) = (-conj(c_beta), conj(c_alpha))

and `T^2 = -1`. Natural spinors are paired by maximizing the total overlap
`|<T phi_i| phi_j>|` with the Hungarian algorithm. In a Kramers-restricted
state the pair occupations are equal and the pair overlap is unity.

### 4.3 Pair criteria

For a Kramers pair with spinor occupations `n_i`, `n_j` and pair RDM `D`:

- single-spinor entropy `s_i = -n_i ln n_i - (1 - n_i) ln(1 - n_i)`;
- pair entropy `s_pair = -sum_k lambda_k ln lambda_k` from the eigenvalues of
  `D`;
- mutual information `I = s_i + s_j - s_pair`;
- correlation-corrected mutual information
  `delta_I = I_corr - I_mf`, where `I_mf` is evaluated for the independent
  (mean-field) pair RDM with the same occupations;
- SOC participation, the state-averaged squared SOC matrix element weighted
  by the change in active-orbital occupation between coupled states;
- shell weights from Loewdin active-orbital compositions, grouped into
  element/shell families (`La:f`, `La:d`, `F:p`, ...).

### 4.4 Selection

Pair records are ranked by

    score = w_s * s_pair + w_dI * delta_I + w_soc * (soc_i + soc_j) + w_j * j_weight

with normalized `s_pair`, `delta_I` and SOC terms and default weights
`(0.3, 0.4, 0.2, 0.1)`. A coverage rule first includes the best pair of each
target shell and then fills the remaining slots by score. A score threshold
can exclude low-score pairs from both the coverage and the fill steps.

### 4.5 Frontier targets for linear molecules

For linear molecules the sigma/pi family follows from `2 M_J`: `|2 M_J| = 1`
for sigma and `|2 M_J| = 3` for pi. Within each family the frontier pairs are
the highest occupied and lowest unoccupied pair, which defines the four
targets `sigma_HOMO`, `sigma_LUMO`, `pi_HOMO` and `pi_LUMO`. The target list
is expanded by the degeneracy of the pi frontier, and the same coverage rule
is applied. On the N2 CAS(10,10) test case this recovers the six valence
pairs `{3sigma_g, 1pi_u x2, 1pi_g x2, 3sigma_u}` that a score-only selection
misses.

### 4.6 DIRAC patches

The `patches/` directory contains the minimal source changes used for
Kramers-restricted MCSCF in low-symmetry point groups and for the
determinant-resolved CI printout. Each patch is documented with its purpose,
location and application order in `patches/README.md`. The patches are
independent of this Python package and are not required for the ORCA route.

## 5. Examples and tests

```bash
python examples/n2_frontier/run_n2_frontier.py
python examples/n2_benchmark/run_n2_benchmark.py
python -m pytest
```

`examples/n2_frontier/` contains the ten Kramers-pair criteria of the N2
CAS(10,10) active space and the frontier-resolved selection that recovers the
six valence pairs. `examples/n2_benchmark/` reproduces the N2 energy benchmark
of Table S32: it derives the five selector orders from the same criteria and
measures the top-$k$ sets with PySCF under the frozen-occupation protocol
(requires `pip install pyscf`). `examples/lanthanide_criteria/` contains
compact criteria tables for LaF, EuF and NdF.

`examples/reanalysis/` reproduces the benchmark analyses and figures of the
manuscript from the delivered energy and criterion tables: the fixed-reference
`Delta E(k)` benchmark (D1), the doublet-averaging penalty (D2), the
spinor-site comparison (D3), the window-closure stop rule (D5), the five-state
composition mapping (D6), and the figure scripts for Figures 1, 3, 4, 5, 6 and
7. The data files are small and relative-path only; the D3 RDM archives are
described in its README and are not redistributed.

`examples/manuscript_figures/` contains the figure-generation scripts, data
snapshots, and self-check records for the final manuscript figures (including
the orbital-isosurface thumbnails of Fig. 5); each script runs without
arguments from its own directory.

The second-revision derived data are in `data/round2/`: same-wavefunction
spinor-site and `I_sym`/`I_corr` decompositions, AVAS ANO-RCC-MB and
candidate-set checks, matched-determinant and broken-symmetry scalar
benchmarks, auxiliary robustness/timing tables, and LaF property-level QDPT
inputs and results. See `data/README.md` for the layout and the corresponding
manuscript and SI sections.

## 6. Scope and validation status

`kramers-select` provides spinor-resolved active-space selection from exact
active-space one- and two-particle density matrices. The selection unit is the
Kramers pair; the criteria are pair entropy, intra-pair and inter-pair mutual
information, spin-orbit participation, and shell coverage. The package is
validated on LaF, NdF, EuF, N2, CeF3, TlH, and UF3, with determinant counts
from 10^2 to 10^4.

- Input routes: ORCA scalar CASSCF plus SOC-QDPT output (`PrintWF det` and SOC
  eigenvectors), and DIRAC LUCIAREL determinant-resolved CI printouts plus
  `KRCI_CVECS` vectors.
- State averaging: production four-component state-averaged KRMCSCF is not
  available in DIRAC 26.1. The five-state analysis in the manuscript uses a
  density average of independently optimized states, not a common-basis orbital
  optimization. A prototype patch for same-symmetry two-root averaging reaches
  a correct average density and energy for a single macro iteration; multi-macro
  orbital optimization requires a CI-driver extension and is not part of this
  release.
- Four-component DMRG: the determinant route is compared with DMRG only at the
  workflow and scaling level; no DMRG interface is included.
- DIRAC patches are provided against DIRAC 26.1 with the upstream C1 changes
  and are not upstreamed; see `patches/README.md`.

Details and data caveats are in [`docs/LIMITATIONS.md`](docs/LIMITATIONS.md).

## 7. License and citation

Released under the MIT License; see `LICENSE`. Citation metadata are provided
in `CITATION.cff`; `.zenodo.json` holds the deposit metadata. If you use this
code, please cite:

> J. Chen, G. Song, J. Li, *Kramers-Pair-Resolved Active-Space
> Selection from Exact Two-Particle Density Matrices* (manuscript in
> preparation, 2026). Software version 0.1.6,
> https://github.com/jqChen1566/kramers-select,
> https://doi.org/10.5281/zenodo.25292636.
