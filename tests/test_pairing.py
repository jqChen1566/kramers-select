import numpy as np

from kramers_select.pairing import pair_natural_spinors, time_reverse_vector


def test_time_reversal_square():
    vector = np.array([1.0 + 0.2j, 0.3 - 0.4j, -0.7j, 0.5], dtype=complex)
    twice = time_reverse_vector(time_reverse_vector(vector, 2), 2)
    np.testing.assert_allclose(twice, -vector, atol=1e-12)


def test_time_reversal_dimension_check():
    try:
        time_reverse_vector(np.zeros(3, dtype=complex), 2)
    except ValueError:
        return
    raise AssertionError("expected ValueError")


def test_pairing_diagonal():
    occupations = np.array([1.0, 1.0, 0.0, 0.0])
    vectors = np.eye(4, dtype=complex)
    pairs, overlap = pair_natural_spinors(occupations, vectors)
    keys = {tuple(sorted((pair["i"], pair["j"]))) for pair in pairs}
    assert keys == {(0, 1), (2, 3)}
    assert min(pair["overlap"] for pair in pairs) >= 0.99
    assert overlap.shape == (4, 4)
