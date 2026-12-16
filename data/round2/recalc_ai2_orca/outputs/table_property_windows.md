# ORCA property-level multi-window results (LaF, primary fixed-orbital CAS-CI QDPT)

Fixed-orbital CAS-CI plus QDPT on the same parent CAS(8,10) natural orbitals; scalar DKH, SARC-DKH-TZVP(La)/def2-TZVP(F), R = 2.02 A, state-averaged singlet (1 root) + triplet (4 roots) with identical weights, ORCA `rel dosoc true`.

| Window | Active MOs | Active e | CI configs (triplet/singlet) | QDPT E0 (Ha) | Lowest root | QDPT levels 0-4 (eV) | First doublet mean (eV) | Runtime |
|---|---|---:|---|---:|---|---:|---:|---|
| CAS(8,10) reference | 29-38 | 8 | 6555/6765 | -8585.241954 | singlet | 0.0000, 0.3444, 0.3452, 0.3825, 0.4031 | 0.3448 | 0 days 0 hours 5 minutes 17 seconds 467 msec |
| score/manual 5-pair (fixed-orbital CAS-CI) | 31-35 | 4 | 35/45 | -8585.135428 | singlet | 0.0000, 0.3365, 0.3372, 0.3746, 0.3951 | 0.3368 | 0 days 0 hours 0 minutes 21 seconds 863 msec |
| occupation-selected 5-pair (fixed-orbital CAS-CI) | 29-33 | 8 | 10/15 | -8585.122283 | singlet | 0.0000, 0.0381, 0.0381, 0.0381, 12.8741 | 0.0381 | 0 days 0 hours 0 minutes 21 seconds 515 msec |

Score-selected vs reference: max |Delta E| = 0.0113 eV, mean |Delta E| = 0.0080 eV over 12 excited QDPT states; first doublet mean 0.3368 vs 0.3448 eV; first-doublet split 6.06 vs 6.05 cm^-1. Occupation-selected window: lowest triplet-derived level at 0.0381 eV and next manifold at 12.8741 eV, versus reference 0.3444 and 0.9681 eV.
