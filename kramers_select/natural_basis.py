"""Natural-spinor transformation of the exact 1- and 2-RDMs.

The 4x4 pair density matrix of a two-spinor subspace is invariant under
unitary mixing inside that subspace, so the natural-basis pair criteria are
the basis-free counterparts of the CI-basis values.
"""

import numpy as np

from .dirac_rdm import _entropy_of, mean_field_pair_matrix, spinor_entropy


def rotate_rdm2(rdm2, unitary):
    """Rotate the 2-RDM to the natural-spinor basis."""
    return np.einsum(
        "pa,qb,rc,sd,pqrs->abcd",
        unitary.conj(),
        unitary.conj(),
        unitary,
        unitary,
        rdm2,
        optimize=True,
    )


def rotate_rdms(rdm1, rdm2, unitary):
    """Rotate the 1- and 2-RDMs with the same unitary."""
    rotated1 = unitary.conj().T @ rdm1 @ unitary
    return rotated1, rotate_rdm2(rdm2, unitary)


def pair_matrix_from_rdm2(rdm1, rdm2, i, j):
    """4x4 pair density matrix in the basis |00>, |10>, |01>, |11>.

    P_ij = <a^dag_i a^dag_j a_j a_i> = rdm2[j, i, j, i] for i < j.
    The pairing coherence <00|rho|11> vanishes for a fixed-electron-number
    state because the two configurations differ in electron number by two.
    """
    double = rdm2[j, i, j, i]
    matrix = np.zeros((4, 4))
    matrix[0, 0] = 1.0 - rdm1[i, i] - rdm1[j, j] + double
    matrix[1, 1] = rdm1[i, i] - double
    matrix[2, 2] = rdm1[j, j] - double
    matrix[3, 3] = double
    matrix[1, 2] = rdm1[i, j]
    matrix[2, 1] = rdm1[j, i]
    return matrix


def pair_criteria_from_matrices(matrix, n_i, n_j):
    """Pair entropy, mutual information and mean-field baseline difference."""
    entropy_pair = _entropy_of(np.linalg.eigvalsh(matrix))
    entropy_mf = _entropy_of(np.linalg.eigvalsh(mean_field_pair_matrix(n_i, n_j)))
    s_i = spinor_entropy(n_i)
    s_j = spinor_entropy(n_j)
    return {
        "n_i": float(n_i),
        "n_j": float(n_j),
        "s_pair": entropy_pair,
        "s_pair_mf": entropy_mf,
        "I": s_i + s_j - entropy_pair,
        "delta_I": entropy_mf - entropy_pair,
        "s_pair_two_level": s_i,
    }
