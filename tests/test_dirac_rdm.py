import math

import numpy as np

from kramers_select.dirac_rdm import (
    pair_criteria,
    rdm1_from_determinants,
    rdm2_from_determinants,
    validate,
)

N_SPINORS = 4
N_ELECTRONS = 2


def _single_determinant():
    return {(1, 0, 1, 0): 1.0}


def _two_determinants():
    coefficient = 1.0 / math.sqrt(2.0)
    return {
        (1, 0, 1, 0): coefficient,
        (0, 1, 0, 1): coefficient,
    }


def test_rdm1_single_determinant():
    rdm1 = rdm1_from_determinants(_single_determinant(), N_SPINORS)
    np.testing.assert_allclose(np.diag(rdm1), [1.0, 0.0, 1.0, 0.0], atol=1e-12)
    assert abs(np.trace(rdm1) - N_ELECTRONS) < 1e-12


def test_rdm2_identities_single_determinant():
    determinants = _single_determinant()
    rdm1 = rdm1_from_determinants(determinants, N_SPINORS)
    rdm2 = rdm2_from_determinants(determinants, N_SPINORS)
    checks = validate(determinants, rdm1, rdm2, N_SPINORS, N_ELECTRONS)
    assert checks["rdm2_antisym_pq"] < 1e-12
    assert checks["rdm2_antisym_rs"] < 1e-12
    assert abs(checks["rdm2_trace"] - N_ELECTRONS * (N_ELECTRONS - 1)) < 1e-12
    assert checks["rdm1_from_rdm2_maxdev"] < 1e-12
    assert checks["rdm2_pair_matrix_min_eigenvalue"] > -1e-12
    assert abs(checks["rdm2_pair_matrix_eigen_sum"] - 1.0) < 1e-12


def test_pair_criteria_single_occupancy():
    determinants = _single_determinant()
    rdm1 = rdm1_from_determinants(determinants, N_SPINORS)
    record = pair_criteria(determinants, rdm1, 0, 2)
    assert abs(record["n_i"] - 1.0) < 1e-12
    assert abs(record["n_j"] - 1.0) < 1e-12
    assert abs(record["s_pair"]) < 1e-12
    assert abs(record["delta_I"]) < 1e-12


def test_pair_criteria_half_filled():
    determinants = _two_determinants()
    rdm1 = rdm1_from_determinants(determinants, N_SPINORS)
    record = pair_criteria(determinants, rdm1, 0, 2)
    assert abs(record["n_i"] - 0.5) < 1e-12
    assert abs(record["n_j"] - 0.5) < 1e-12
    assert abs(record["s_pair"] - math.log(2.0)) < 1e-12
    assert abs(record["delta_I"] - math.log(2.0)) < 1e-12


def test_norm_check():
    determinants = _two_determinants()
    norm = math.sqrt(sum(value * value for value in determinants.values()))
    assert abs(norm - 1.0) < 1e-12
