"""Kramers-select: spinor active-space selection for relativistic multireference calculations.

The package provides

- parsing of ORCA scalar-CASSCF plus SOC-QDPT output, and of DIRAC LUCIAREL
  determinant-resolved CI printouts and the binary ``KRCI_CVECS`` (TODSC)
  vector;
- exact active-space 1- and 2-RDMs from a determinant-resolved CI vector,
  with contraction, trace and antisymmetry checks;
- pair criteria built from the 1- and 2-RDM (pair entropy, mutual
  information, correlation-corrected mutual information, SOC participation);
- score-based and coverage-based Kramers-pair selection;
- frontier-resolved coverage targets for linear molecules
  (sigma/pi HOMO and LUMO pairs).
"""

__version__ = "0.1.0"

from .criteria import (
    delta_mutual_information,
    dominant_shell,
    mean_field_pair_rdm,
    mutual_information,
    pair_entropy,
    select_combined,
    select_with_shell_coverage,
    shell_weights,
    single_spinor_entropy,
    soc_participation,
)
from .dirac_ci import (
    check_norm,
    determinants_from_terms,
    parse_ci_printout,
    parse_dsc_vector,
)
from .dirac_rdm import (
    pair_criteria,
    rdm1_from_determinants,
    rdm2_from_determinants,
    validate,
)
from .frontier import family_from_mj, label_frontier, select_frontier
from .natural_basis import (
    pair_criteria_from_matrices,
    pair_matrix_from_rdm2,
    rotate_rdm2,
    rotate_rdms,
)
from .pair_rdm import (
    bucket_rdm,
    jw_rdm,
    pair_pair_information,
    pair_pair_information_matrix,
)

from .pairing import pair_natural_spinors, time_reverse_vector
from .rdm import (
    build_soc_state,
    determinant_to_occupations,
    natural_spinors,
    one_rdm,
    pair_rdm,
)

__all__ = [
    "__version__",
    "bucket_rdm",
    "build_soc_state",
    "check_norm",
    "delta_mutual_information",
    "determinant_to_occupations",
    "determinants_from_terms",
    "dominant_shell",
    "family_from_mj",
    "jw_rdm",
    "label_frontier",
    "mean_field_pair_rdm",
    "mutual_information",
    "natural_spinors",
    "one_rdm",
    "pair_criteria",
    "pair_criteria_from_matrices",
    "pair_entropy",
    "pair_matrix_from_rdm2",
    "pair_natural_spinors",
    "pair_pair_information",
    "pair_pair_information_matrix",
    "pair_rdm",
    "parse_ci_printout",
    "parse_dsc_vector",
    "rdm1_from_determinants",
    "rdm2_from_determinants",
    "rotate_rdm2",
    "rotate_rdms",
    "select_combined",
    "select_frontier",
    "select_with_shell_coverage",
    "shell_weights",
    "single_spinor_entropy",
    "soc_participation",
    "time_reverse_vector",
    "validate",
]
