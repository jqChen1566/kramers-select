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

## Key names

- `s_pp`: Kramers-pair entropy (nats); `I`: intra-pair mutual information (nats).
- `n`: pair occupation; for the m139-derived records the stored value is the
  per-spinor occupation, so the pair occupation is `2 n`.
- `score`: `0.3 s_pp/max(s_pp) + 0.4 I/max(I)` unless a record states otherwise.
- `eta`: benchmark definition is documented in `docs/M160_energy_benchmark.md`;
  the reciprocal form `(E_pool - E_sel)/(E_pool - E_min)` must not be used to
  report `k*`.
- `selector`: `abs_n`, `s_p`, `s_pp`, `I`, `score`, `random`, `energy`.

## Sources

- `work/m159`, `work/m143`, `work/m126` of the internal cjq21-2 workspace.
- Paths are sanitized: `<DATA_ROOT>` = cluster data root, `<HOME>` = user home,
  `<SERVER>` = compute host, `<PROJECT_ROOT>` = project workspace.

## Reproduction

1. Install the package: `pip install -e .` and copy `data/` to the working tree.
2. Rankings and E(k) table: `python -m kramers_select ...` with the criteria in
   `data/m159/m159_rankings.json`; the CASCI decks are in `data/m159/inputs/`.
3. D2: run the fixed-orbital CASCI decks with the NdF 11-pair NEWORB checkpoint
   from `data/raw/` and compare `data/d2_relaxation_final.json`.
4. Raw CI/NEWORB files are included in `data/raw/` with SHA256 in
   `data/raw/MANIFEST_RAW.json`; `ZENODO_MANIFEST.json` is an optional
   archival record list.

## License

Data: CC BY 4.0 (see `DATA_LICENSE`). Software: MIT (repository `LICENSE`).
