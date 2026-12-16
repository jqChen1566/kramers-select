# kramers-select data

Derived and raw data for the Kramers-pair active-space selection manuscript.

## Layout

| Path | Content |
|---|---|
| `data/m159/` | Energy-based top-k benchmark: selector rankings, E(k)/eta table, CASCI results, random baselines, and the D2 fixed-orbital benchmarks |
| `data/m159/d3/`, `d5/`, `d6/`, `d7/`, `d8/` | Spinor-site comparison, window-closure scans, state-average, growth-reselection, and automation checks |
| `data/m159/inputs/` | CASCI and D2 input decks |
| `data/m159/energies.csv` | Flattened E(k) table: `pool,k,selector,seed,E_Ha,dets` |
| `data/m143/` | NdF 11-pair Omega=9/2 common-start criteria, selection, and single-component comparison |
| `data/m126/` | EuF 12-pair GAS pool criteria, input, and run log |
| `data/d2_relaxation_final.json` | D2 fixed-orbital and partial-relaxation energies, determinants, gradients, and the alternative-mapping check |
| `data/raw/` | Raw CI/NEWORB/DIRAC files (NdF and EuF) used by the D2, D3, D6, and EuF-anchor analyses; SHA256 and sizes in `data/raw/MANIFEST_RAW.json` |
| `data/round2/support/` | Same-wavefunction spinor-site and spinor--spinor mutual information (`c1_spinor_mi.json`), `I_sym`/`I_corr` decomposition (`isym_corr_table.json`), AVAS ANO-RCC-MB reruns (`avas_ano_rcc/`), and LaF/NdF extra checks (`extra_checks.json`); scripts included |
| `data/round2/recalc_ai1/` | Derived tables and scripts for `ln2` decomposition, critical-tau thresholds, stage timing, multi-start robustness, full-precision checks, and five-state orbital-overlap mapping |
| `data/round2/recalc_ai1_heavy/` | NdF matched-determinant 462-subset enumeration, relaxed five-pair multi-start trials, and EuF broken-symmetry scalar benchmark outputs and scripts |
| `data/round2/recalc_ai2_orca/` | LaF fixed-orbital QDPT property-level test: five input decks, `<HOME>`-sanitized ORCA `.out` outputs, summary JSON/tables, and parsers; `.gbw` binaries omitted |

## Key names

- `s_pp`: Kramers-pair entropy (nats), denoted `s_pair` in the manuscript; `I`: intra-pair mutual information (nats). Legacy JSON keys are kept unchanged.
- `s_p` / `s_i`: single-spinor (site) entropy, denoted `s_spinor` in the manuscript. Round-2 files use `s_site`, `I_pair`, `I_sym`, and `I_corr`; definitions follow SI S2 and S18.
- `n`: pair occupation; for the m139-derived records the stored value is the
  per-spinor occupation, so the pair occupation is `2 n`.
- `score`: `0.3 s_pp/max(s_pp) + 0.4 I/max(I)` unless a record states otherwise.
- `eta`: benchmark definition is documented in `docs/M160_energy_benchmark.md`;
  the reciprocal form `(E_pool - E_sel)/(E_pool - E_min)` must not be used to
  report `k*`.

### Round-2 key notes

- `data/round2/support/c1_spinor_mi.json` reports `s_site_i`, `s_site_sum`, `s_pp`, and `I_pair` from the same CI-exact 1-/2-RDM; `isym_corr_table.json` reports `I_avg`, `I_sym`, and `I_corr`.
- `data/round2/recalc_ai1_heavy/methods_bs.json` contains the two scalar references used in the manuscript (`bs_det` and `casci_ms0`); `casci_singlet` is an exploratory spin-constrained branch and is not used for the reported conclusions.
- `selector`: `abs_n`, `s_p`, `s_pp`, `I`, `score`, `random`, `energy`.

## Manuscript and SI locations

| Data | Final location |
|---|---|
| `data/round2/support/c1_spinor_mi.json`, `isym_corr_table.json` | Main §2.4 (symmetry decomposition) and §4.1/§4.3 (same-wavefunction spinor-site comparisons); SI §S18 and Table S44; SI §S2 |
| `data/round2/support/avas_ano_rcc/` | Main §4.6 and Table 3; SI §S4 |
| `data/round2/support/extra_checks.json` | LaF DIRAC X2C 12-pair selection: main §4.2 and SI §S4; NdF 14-pair weight sensitivity: SI §S4 |
| `data/round2/recalc_ai1/ln2_decomposition.json` | Main §2.4; SI §S2 |
| `data/round2/recalc_ai1/critical_tau.json` | SI §S14 and Table S35 |
| `data/round2/recalc_ai1/stage_timing.json` | Main §4.8; SI §S4 and Table S12 |
| `data/round2/recalc_ai1/multistart_robustness.json` | SI §S14 and Table S36 |
| `data/round2/recalc_ai1/overlap_full.json`, `state_independent_reference.json` | SI §S14 and Table S37; main §4.3 and Discussion |
| `data/round2/recalc_ai1/precision_check.json` | SI §S6, §S9 (Table S31), and §S10 |
| `data/round2/recalc_ai1_heavy/subsets_462.json`, `matched_analysis.json` | SI §S15 and Table S38; main §4.3 |
| `data/round2/recalc_ai1_heavy/relax_starts_v2.json` | SI §S15 and Table S39; main §4.3 |
| `data/round2/recalc_ai1_heavy/methods_bs.json` and related scripts | SI §S15, Tables S40/S41; main §4.6 and Table 3 |
| `data/round2/recalc_ai2_orca/` | Main §4.2 (property-level paragraph); SI §S16 and Table S42 |

## Sources

- `work/m159`, `work/m143`, `work/m126` of the internal cjq21-2 workspace.
- Round-2 sources: `work/round2_support`, `work/recalc_ai1`, `work/recalc_ai1_heavy`, and `work/recalc_ai2_orca` of the same workspace.
- Paths are sanitized: `<DATA_ROOT>` = cluster data root, `<HOME>` = user home,
  `<SERVER>` = compute host, `<PROJECT_ROOT>` = project workspace. Scripts in
  `data/round2/` use workspace-relative `work/...` references where applicable;
  ORCA outputs use `<HOME>/recalc_ai2_orca/...`; Windows separators in JSON paths
  were normalized to `/`.
- Raw `.h5`, `.npz`, and `.gbw` binaries are excluded from Git by `.gitignore`
  and remain in the archival record; `ZENODO_MANIFEST.json` is the optional raw
  archival file list, while `manifest.json` covers the derived files under `data/`.

## Reproduction

1. Install the package: `pip install -e .` and copy `data/` to the working tree.
2. Rankings and E(k) table: `python -m kramers_select ...` with the criteria in
   `data/m159/m159_rankings.json`; the CASCI decks are in `data/m159/inputs/`.
3. D2: run the fixed-orbital CASCI decks with the NdF 11-pair NEWORB checkpoint
   from `data/raw/` and compare `data/d2_relaxation_final.json`.
4. Raw CI/NEWORB files are included in `data/raw/` with SHA256 in
   `data/raw/MANIFEST_RAW.json`; `ZENODO_MANIFEST.json` is an optional
   archival record list.
5. Round-2 reproduction scripts are included in `data/round2/` with the
   tables/JSONs they generate. Map the placeholders `<DATA_ROOT>`,
   `<PROJECT_ROOT>`, and `<HOME>` to a local dataset copy before running them.

## License

Data: CC BY 4.0 (see `DATA_LICENSE`). Software: MIT (repository `LICENSE`).
