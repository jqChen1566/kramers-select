# ORCA property-level multi-window results (LaF, orbital-relaxed CASSCF check)

Same Hamiltonian and QDPT settings with CASSCF orbital optimization from the parent natural orbitals.

| Window | Active MOs | Active e | CI configs (triplet/singlet) | QDPT E0 (Ha) | Lowest root | QDPT levels 0-4 (eV) | First doublet mean (eV) | Runtime |
|---|---|---:|---|---:|---|---:|---:|---|
| CAS(8,10) reference | 29-38 | 8 | 6555/6765 | -8585.241954 | singlet | 0.0000, 0.3444, 0.3452, 0.3825, 0.4031 | 0.3448 | 0 days 0 hours 5 minutes 17 seconds 467 msec |
| score/manual 5-pair (orbital-relaxed CASSCF) | 31-35 | 4 | 35/45 | -8585.140032 | singlet | 0.0000, 0.3262, 0.3267, 0.3725, 0.3730 | 0.3265 | 0 days 0 hours 2 minutes 59 seconds 940 msec |
| occupation-selected 5-pair (orbital-relaxed CASSCF) | 29-33 | 8 | 10/15 | -8585.105177 | mult=3 | 0.0000, 0.0000, 0.0000, 0.0647, 8.8258 | 0.0000 | 0 days 0 hours 2 minutes 20 seconds 604 msec |

Relaxed score window vs reference: max |Delta E| = 0.0314 eV, mean |Delta E| = 0.0238 eV. The score window converged with an ORCA active-space composition warning (active/inactive rotation; overlap 0.9967), so the fixed-orbital table is the strict selected-orbital comparison; the occupation window converged to a triplet ground state.
