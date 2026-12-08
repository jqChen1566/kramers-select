import math

import numpy as np

from kramers_select.rdm import (
    build_soc_state,
    determinant_to_occupations,
    natural_spinors,
    one_rdm,
    pair_rdm,
)


def test_determinant_conversion():
    assert determinant_to_occupations("20", 2) == (1, 1, 0, 0)
    assert determinant_to_occupations("ud", 2) == (1, 0, 0, 1)
    assert determinant_to_occupations("du", 2) == (0, 1, 1, 0)
    assert determinant_to_occupations("02", 2) == (0, 0, 1, 1)


def test_determinant_length_mismatch():
    try:
        determinant_to_occupations("2", 2)
    except ValueError:
        return
    raise AssertionError("expected ValueError")


def test_determinant_invalid_character():
    try:
        determinant_to_occupations("1u", 2)
    except ValueError:
        return
    raise AssertionError("expected ValueError")


def test_single_determinant_rdm():
    rdm = one_rdm({(1, 1, 0, 0): 1.0}, 4)
    np.testing.assert_allclose(np.diag(rdm).real, [1.0, 1.0, 0.0, 0.0], atol=1e-12)


def test_two_configuration_singlet_rdm():
    coefficient = 1.0 / math.sqrt(2.0)
    determinants = {
        (1, 0, 0, 1): coefficient,
        (0, 1, 1, 0): coefficient,
    }
    rdm = one_rdm(determinants, 4)
    np.testing.assert_allclose(np.diag(rdm).real, [0.5, 0.5, 0.5, 0.5], atol=1e-12)
    np.testing.assert_allclose(rdm[0, 2], 0.0, atol=1e-12)
    occupations, _ = natural_spinors(rdm)
    np.testing.assert_allclose(occupations, [0.5, 0.5, 0.5, 0.5], atol=1e-12)


def test_pair_rdm_half_filled():
    coefficient = 1.0 / math.sqrt(2.0)
    determinants = {
        (1, 0, 0, 1): coefficient,
        (0, 1, 1, 0): coefficient,
    }
    matrix = pair_rdm(determinants, 0, 1)
    np.testing.assert_allclose(matrix[1, 1].real, 0.5, atol=1e-12)
    np.testing.assert_allclose(matrix[2, 2].real, 0.5, atol=1e-12)
    np.testing.assert_allclose(matrix[1, 2].real, 0.0, atol=1e-12)


def test_build_soc_state_normalises():
    blocks = {
        0: {
            "mult": 1,
            "nroots": 1,
            "roots": {0: {"det": {"20": 1.0}}},
        }
    }
    vectors = [
        {
            "state": 0,
            "components": [{"block": 0, "root": 0, "real": 0.0, "imag": 1.0}],
        }
    ]
    coefficients, norm = build_soc_state(blocks, vectors, 0, 2, return_norm=True)
    assert abs(norm - 1.0) < 1e-12
    assert abs(abs(coefficients[(1, 1, 0, 0)]) - 1.0) < 1e-12
