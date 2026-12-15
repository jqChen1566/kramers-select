# cjq21-2 JCTC figures (redesigned, 2026-12-15)

All formal figures of `manuscript/acs/main.tex` and `manuscript/si/SI.tex`
are generated here. Old versions are backed up in
`manuscript/archive/figs_pre_redesign/` (images and scripts).

## Style

`figstyle_jctc.py` defines the shared style: Arial sans-serif only,
plain-text labels (no mathtext subscripts, so every text span carries its
nominal size), Okabe-Ito colour-blind-safe palette, closed box axes with
inward ticks, vector PDF with `pdf.fonttype = 42` (embedded TrueType /
CID TrueType subset) and 300 dpi PNG preview.

Minimum font sizes: 9.0 pt in every double-column figure (17.78 cm wide;
inserted at `\textwidth`, main 16.51 cm / SI 16.0 cm, giving final printed
sizes of 8.1 to 8.4 pt); 8.5 pt in the 8.25 cm TOC graphic (inserted at
8.25 cm).

Semantic colours: exact 2-RDM and score blue; two-level model light grey
with grey edge; mutual information I orange; pair entropy s_pp green;
|n-1| grey; ECP / AE 8-pair / AE 7-pair blue / orange / grey; network
shells f = blue, d = orange, s = green, p = purple.

## Scripts (run from any directory, no arguments)

| Script | Output | Size (cm) | Paper |
|---|---|---|---|
| `make_toc_cjq21_2.py` | `TOC_cjq21_2.pdf/.png` | 8.25 x 4.45 | main (TOC) |
| `make_fig1_workflow.py` | `Fig1_workflow.pdf/.png` | 17.78 x 6.80 | main |
| `make_fig3_euf_ndf.py` | `Fig3_EuF_NdF_merged.pdf/.png` | 17.78 x 13.40 | main |
| `make_fig_topk_energy.py` | `Fig_topk_energy.pdf/.png` | 17.78 x 7.20 | main |
| `make_fig5_orbitals.py` | `fig5_orbitals/*.png`, `orbitals_metadata.json`, `orbitals_montage.png` | 360 px icons | main (Fig. 5) |
| `make_fig5_interpair_n2.py` | `Fig5_interpair_N2_merged.pdf/.png` | 17.78 x 18.05 | main |
| `make_fig_cef3_closure.py` | `Fig_CeF3_closure.pdf/.png` | 17.78 x 7.00 | main |
| `make_fig2_laf_criteria.py` | `Fig2_LaF_criteria.pdf/.png` | 17.78 x 7.00 | SI |
| `make_fig6_drop_energy.py` | `Fig6_drop_energy.pdf/.png` | 17.78 x 7.20 | SI |

Data snapshots read by the scripts are in `data/`:
`figure_data.json` (LaF, EuF, NdF pair criteria),
`topk_energy.json` (NdF eta table and N2 frozen-core benchmarks),
`interpair.json` (EuF network, NdF inter-pair matrix, N2 heat map),
`cef3_closure.json`, `drop_energy.json`.
Values are unchanged from the pre-redesign sources
(`work/p27/figures/figure_data.json`, `work/m159/`, `work/m125/`,
`work/m138/`, `work/p43/cef3_8pair_rdm.json`, `docs/M62b_dropone_full.md`).

Legacy scripts (`make_fig_f4_deltaE.py`, `make_fig_f5_merged.py`,
`make_fig_f6_cef3.py`, `make_fig7_interpair_network.py`) and the old
`Fig*_*.pdf` variants remain in this directory for reference only; the
canonical generators are the `make_fig*.py` files listed above.

## Fig. 5 orbital isosurface thumbnails (2026-12-15 upgrade)

`make_fig5_orbitals.py` evaluates the large-component Kramers-pair spinor
orbitals of the DIRAC checkpoints on a Cartesian grid (basis conventions of
`work/m178_iao/iao_lib.py` and `raw_overlap.py`, SO-to-Cartesian mapping
verified by the checkpoint overlap matrix to 1e-13), extracts +/- isosurfaces
at |psi| = 0.05 a.u. with marching cubes, and renders shaded icons (+ phase
Okabe-Ito blue #0072B2, - phase orange #E69F00; orthographic view azimuth 32
deg, elevation 15 deg, molecular z axis vertical). `make_fig5_interpair_n2.py`
places these icons on an outer ring around the quantitative network, with
radial rotated labels; node area remains proportional to s_pp (150 x s_pp
pt^2), edge width to I_inter, and edges are drawn for I_inter >= 0.1 x max.

Orbital mapping (verified against `work/m139/ndf14/ndf_ref11_shells.json`
and the Mulliken shell weights recorded in `orbitals_metadata.json`):
- EuF pairs 33-40: `work/m190_iao/data/euf_12pair_gas1e_EuF.h5`, checkpoint
  orbital columns 33-40 (1-based; X2C, dyall.v2z). Dominant shells: 33-38
  Eu:f, 39 Eu:d, 40 Eu:s.
- NdF pairs 1-11: `work/m164/data/ndf_8p_om9b.h5`, checkpoint orbital
  columns [19,20,21,22,23,24,35,36,37,25,26] (1-based; 2c SO-ECP, def2-TZVP).
  Dominant shells: f,f,f,f,f,s,p,p,f,d,d, matching the 11-pair window.
  Note: the active columns of `om9_11from8p_NdF_so_ecp.h5` were checked and
  do not follow this mapping (its column 22 is a pure g virtual), so the
  clean SCF checkpoint of the same SCF energy (-659.0029705231339 Ha) and
  basis was used as the source of the window orbitals.

Run order: `python make_fig5_orbitals.py` (about 75 s), then
`python make_fig5_interpair_n2.py`.

## Raster and vector content

All figures use vector text and vector graphics. In Fig. 5 the embedded
rasters are the N2 heat map (1229 x 1229 px, 400 dpi in the 17.78 cm figure,
431 dpi at the 16.51 cm printed size), the 19 orbital icons (187 x 187 px,
400 dpi in the figure, 431 dpi at print) and the colour-bar gradient; all
other panels are vector. The 4 x 4 pair-RDM tile in the TOC graphic is drawn
as vector rectangles, so the TOC contains no raster image.

## Self-check artifacts

`check_figures_evidence.py` runs the PyMuPDF checks (page size, minimum
text-span font size at source and printed size, fonts and embedding,
extractable vector text, raster dpi, text-text overlap, text outside page,
panel labels, required caption tokens) and writes
`figure_check_report.json` and `figure_check_report.txt`. The independent
checker output is stored in `lead_check_main.txt` and `lead_check_si.txt`.
