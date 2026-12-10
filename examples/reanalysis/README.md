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
| `d6_state_mapping.py` | `data/d6_state_average.json`, `data/ndf_pool_selection.json` | mapped five-pair sets and L1 distances |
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

## D2 note

The fixed-orbital comparison uses one Slater determinant for the
single-component set; the partial-relaxation runs are not converged. The
reported 0.38 Ha gap is therefore an upper bound on the relaxed gap, not a
lower bound, and the relaxed value is not established. The independent DIRAC
recheck of the two CASCI energies is documented in the manuscript and is not
bundled because it requires the patched DIRAC binary and the converged
checkpoint.
