"""Tests for pair-pair RDMs and mutual information."""

import math

import numpy as np

from kramers_select.dirac_rdm import (
    pair_matrix_full,
    rdm1_from_determinants,
    rdm2_from_determinants,
)
from kramers_select.natural_basis import pair_criteria_from_matrices, pair_matrix_from_rdm2
from kramers_select.pair_rdm import (
    apply_annihilator,
    apply_creator,
    bucket_rdm,
    entropy,
    jw_rdm,
    pair_pair_information,
    pair_pair_information_matrix,
)


def bell_state():
    """(1/sqrt2)(|1100> + |0011>) in four spinors."""
    coefficient = 1.0 / math.sqrt(2.0)
    return {(1, 1, 0, 0): coefficient, (0, 0, 1, 1): coefficient}


def product_state():
    return {(1, 0, 1, 0): 1.0}


def test_creator_and_annihilator_signs():
    created = apply_creator({(0, 0): 1.0}, np.array([1.0, 0.0]))
    assert created == {(1, 0): 1.0}
    annihilated = apply_annihilator({(1, 1): 1.0}, np.array([0.0, 1.0]))
    assert annihilated == {(1, 0): -1.0}


def test_bucket_rdm_bell_pair():
    rho = bucket_rdm(bell_state(), (0, 1))
    expected = np.diag([0.5, 0.0, 0.0, 0.5])
    assert np.allclose(rho, expected)


def test_bucket_rdm_product_pairs_are_uncorrelated():
    info = pair_pair_information(product_state(), (0, 1), (2, 3))
    assert abs(info["I"]) < 1e-12
    assert abs(info["s_a"]) < 1e-12
    assert abs(info["s_b"]) < 1e-12


def test_pair_pair_information_bell_state():
    info = pair_pair_information(bell_state(), (0, 1), (2, 3))
    assert abs(info["s_a"] - math.log(2.0)) < 1e-12
    assert abs(info["s_b"] - math.log(2.0)) < 1e-12
    assert abs(info["s_ab"]) < 1e-12
    assert abs(info["I"] - 2.0 * math.log(2.0)) < 1e-12


def test_jw_and_bucket_agree_in_occupation_basis():
    determinants = bell_state()
    identity = np.eye(4)
    for modes in ((0, 1), (2, 3), (0, 1, 2, 3)):
        assert np.allclose(
            jw_rdm(determinants, identity[:, list(modes)]),
            bucket_rdm(determinants, modes),
            atol=1e-12,
        )


def test_pair_pair_matrix_is_symmetric_and_nonnegative():
    determinants = bell_state()
    matrix = pair_pair_information_matrix(determinants, [(0, 1), (2, 3)])
    assert np.allclose(matrix, matrix.T)
    assert matrix[0, 1] > 0.0


def test_pair_matrix_from_rdm2_matches_bucket_entropy():
    determinants = bell_state()
    rdm1 = rdm1_from_determinants(determinants, 4)
    rdm2 = rdm2_from_determinants(determinants, 4)
    matrix = pair_matrix_from_rdm2(rdm1, rdm2, 0, 1)
    bucket = bucket_rdm(determinants, (0, 1))
    permutation = [0, 2, 1, 3]
    bucket_reordered = bucket[np.ix_(permutation, permutation)]
    assert np.allclose(matrix, bucket_reordered, atol=1e-12)
    criteria = pair_criteria_from_matrices(matrix, rdm1[0, 0], rdm1[1, 1])
    assert abs(criteria["s_pair"] - math.log(2.0)) < 1e-12


def test_entropy_of_pure_and_maximally_mixed():
    assert abs(entropy([1.0, 0.0])) < 1e-12
    assert abs(entropy([0.5, 0.5]) - math.log(2.0)) < 1e-12
