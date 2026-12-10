# Reanalysis examples

These scripts reproduce the benchmark analyses and figures of the manuscript
from the delivered energy and criterion tables. They use only the small data
files in `data/`; no cluster path, checkpoint, or DIRAC binary is referenced.

## Environment

```bash
pip install -e ".[scipy]"
```

`d6_state_mapping.py` needs SciPy (`linear_sum_assignment`). The figure
scripts need Matplotlib (`pip install matplotlib`).

## Scripts

| script | input | output |
|---|---|---|
| `d1_energy_benchmark.py` | `data/ndf_eta_table.json`, `data/n2_pyscf_benchmark.json` | fixed-reference `Delta E(k)`, `k_match`, `k*`; optional CSV |
| `plot_delta_e.py` | same two files | `fig_delta_e.pdf/png` (Figure 4) |
| `d2_doublet_penalty.py` | `data/d2_energies.csv`, `data/d2_relaxation.csv` | fixed-orbital and partial-relaxation gaps |
| `d3_spinor_site.py` | external RDM `.npz` files (see below) | spinor-site versus pair criteria |
| `d5_stop_rule.py` | `data/d5_pool_iinter.json` | coarse `(epsilon, delta)` grid; optional JSON |
| `d6_state_mapping.py` | `data/d6_selected_mapping.csv`, `data/d6_pair_overlaps.csv`, `data/d6_state_overlap.csv` | five-state overlap mapping, coverage step, and state-overlap diagnostic |
| `make_fig1_workflow.py` | none | workflow schematic |
| `make_fig3_euf_ndf.py` | `data/figure_data.json` | EuF/NdF four-panel figure |
| `make_fig5_interpair_n2.py` | `data/fig7_network.json`, `data/interpair_matrices.json`, `data/m138_iinter_growth.json` | inter-pair networks and N2 heat map |
| `make_fig6_cef3.py` | values in the script (Tables S25/S26) | CeF3 closure figure |
| `make_fig7_gas.py` | `data/figure_data.json` | GAS dimension and cost figure |

Typical commands:

```bash
python d1_energy_benchmark.py
python plot_delta_e.py
python d2_doublet_penalty.py
python d5_stop_rule.py
python d6_state_mapping.py
python make_fig5_interpair_n2.py
```

## D3 input

The spinor-site analysis starts from exact active-space 1- and 2-RDMs, which
are too large to redistribute here. Prepare three NumPy archives with the keys
used by the DIRAC workflow:

| system | file | keys |
|---|---|---|
| LaF CAS(8,8) | `data/laf_cas88_rdm.npz` | `rdm1`, `rdm2` |
| EuF CAS(8,8) | `data/euf_cas88_rdm.npz` | `rdm1`, `rdm2` |
| NdF 11-pair, Omega=9/2 | `data/ndf_om9_11pair_rdm.npz` | `rdm1_averaged`, `rdm2_averaged` |

Then run:

```bash
python d3_spinor_site.py --data /path/to/rdm/dir --json d3_result.json
```

The script reports the natural-basis off-diagonal of the 1-RDM, site entropies
`s_p = H(n_p)`, the site-pair and `s_pp`-pair Spearman coefficients, and the
closure correction at the five-pair boundary. It skips a system whose archive is
absent rather than failing.

## D6 method

The state mapping uses the AO overlap of the converged NEWORB active pair
orbitals, `O_nat = V8^T (C8^T S C11) V11`, followed by the natural-pair
rotations. The small CSV files are derived from the NEWORB/H5 checkpoints: the
checkpoints are not redistributed. The script reproduces the common pair-score
selection `{1,2,3,4,5}`, the Nd:d coverage step to `{1,2,3,4,8}`, and the
non-common-basis character of the arithmetic average (singular values below
0.99 between the state spaces).

## D2 note

The fixed-orbital comparison uses one Slater determinant for the
single-component set. The CSV keeps the earlier unconverged partial-relaxation
values (setA at macro 7, setB at macro 9; 0.377 Ha gap) and flags them as
pending. A separate MAX MACRO 30 review converged setA but not setB; the final
relax30 energies and gradients will be updated in v0.1.3. The relaxed gap is an
upper bound, not a final value, and the relaxed value is not established. The
independent DIRAC recheck of the two CASCI energies requires the patched DIRAC
binary and the converged checkpoint and is not bundled.
