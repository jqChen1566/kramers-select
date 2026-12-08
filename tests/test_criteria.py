import math

import numpy as np

from kramers_select.criteria import (
    delta_mutual_information,
    dominant_shell,
    mean_field_pair_rdm,
    pair_entropy,
    shell_weights,
    single_spinor_entropy,
)


def test_single_spinor_entropy_limits():
    assert single_spinor_entropy(0.0) == 0.0
    assert single_spinor_entropy(1.0) == 0.0
    assert abs(single_spinor_entropy(0.5) - math.log(2.0)) < 1e-12


def test_mean_field_pair_entropy():
    matrix = mean_field_pair_rdm(0.5, 0.5)
    assert abs(pair_entropy(matrix) - math.log(4.0)) < 1e-12


def test_delta_information_vanishes_for_mean_field():
    matrix = mean_field_pair_rdm(0.5, 0.5)
    result = delta_mutual_information(0.5, 0.5, matrix)
    assert abs(result["delta_I"]) < 1e-12


def test_mean_field_rejects_out_of_range():
    try:
        mean_field_pair_rdm(1.2, 0.5)
    except ValueError:
        return
    raise AssertionError("expected ValueError")


def test_shell_weights_combines_families():
    loewdin = {
        10: {"shells": {"0:La:f0": 100.0}},
        11: {"shells": {"0:La:d0": 100.0}},
    }
    vector = np.array([1.0, 0.0, 0.0, 1.0], dtype=complex)
    result = shell_weights(vector, [10, 11], loewdin)
    assert abs(result["shells"]["La:f"] - 1.0) < 1e-12
    assert abs(result["shells"]["La:d"] - 1.0) < 1e-12
    assert abs(result["spin_polarization"]) < 1e-12
    assert abs(result["spin_mixing"]) < 1e-12


def test_dominant_shell():
    record = {"shells": {"La:f": 0.7, "F:p": 0.3}}
    assert dominant_shell(record) == "La:f"
    assert dominant_shell({"shells": {}}) == "none"
