import numpy as np

try:
    from scipy.optimize import linear_sum_assignment
except ImportError as exc:  # optional dependency
    raise ImportError(
        "kramers_select.pairing requires scipy; install it with "
        "'pip install kramers-select[scipy]'"
    ) from exc


def time_reverse_vector(vector, n_orbitals):
    if len(vector) != 2 * n_orbitals:
        raise ValueError("spinor dimension must be twice the number of spatial orbitals")
    result = np.zeros_like(vector)
    for p in range(n_orbitals):
        result[2 * p] = -np.conj(vector[2 * p + 1])
        result[2 * p + 1] = np.conj(vector[2 * p])
    return result


def pair_natural_spinors(occupations, vectors):
    n_orbitals = len(occupations) // 2
    n_spinors = len(occupations)
    overlap = np.zeros((n_spinors, n_spinors), dtype=float)
    reversed_vectors = []
    for index in range(n_spinors):
        reversed_vectors.append(time_reverse_vector(vectors[:, index], n_orbitals))
    for i in range(n_spinors):
        for j in range(n_spinors):
            overlap[i, j] = abs(np.vdot(reversed_vectors[i], vectors[:, j]))

    forbidden = overlap.copy()
    np.fill_diagonal(forbidden, -1.0)
    row_ind, col_ind = linear_sum_assignment(-forbidden)
    pairs = []
    seen = set()
    for i, j in zip(row_ind, col_ind):
        key = (min(int(i), int(j)), max(int(i), int(j)))
        if key in seen:
            continue
        seen.add(key)
        pairs.append(
            {
                "i": key[0],
                "j": key[1],
                "overlap": float(overlap[key[0], key[1]]),
                "d_occupation": float(abs(occupations[key[0]] - occupations[key[1]])),
            }
        )
    return pairs, overlap
