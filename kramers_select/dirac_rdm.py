"""Exact active-space RDM construction from a determinant-resolved KRCI vector.

Determinant basis: 2*n_pairs spinors, alpha (unbarred) indices 0..n_pairs-1,
beta (barred) indices n_pairs..2*n_pairs-1. Kramers pair k is (k, k+n_pairs).

Conventions:
    rdm1[p, q]    = <Psi| a^dag_p a_q |Psi>
    rdm2[p,q,r,s] = <Psi| a^dag_p a^dag_q a_s a_r |Psi>
"""

import itertools
import math

import numpy as np


def _annihilate(occupation, orbital):
    """Apply a_orbital; return (sign, new_occupation) or (0, None)."""
    if not occupation[orbital]:
        return 0.0, None
    sign = 1.0 if sum(occupation[:orbital]) % 2 == 0 else -1.0
    updated = list(occupation)
    updated[orbital] = 0
    return sign, updated


def _create(occupation, orbital):
    """Apply a^dag_orbital; return (sign, new_occupation) or (0, None)."""
    if occupation[orbital]:
        return 0.0, None
    sign = 1.0 if sum(occupation[:orbital]) % 2 == 0 else -1.0
    updated = list(occupation)
    updated[orbital] = 1
    return sign, updated


def rdm1_from_determinants(determinants, n_spinors):
    rdm = np.zeros((n_spinors, n_spinors))
    for occupation, coefficient in determinants.items():
        for p in range(n_spinors):
            if occupation[p]:
                rdm[p, p] += coefficient * coefficient
        for q in range(n_spinors):
            if not occupation[q]:
                continue
            sign_q, reduced = _annihilate(occupation, q)
            for p in range(n_spinors):
                if p == q:
                    continue
                sign_p, target = _create(reduced, p)
                if target is None:
                    continue
                partner = determinants.get(tuple(target))
                if partner is None:
                    continue
                rdm[p, q] += coefficient * partner * sign_q * sign_p
    return rdm


def rdm2_from_determinants(determinants, n_spinors):
    """Build Gamma[p,q,r,s] = <Psi| a^dag_p a^dag_q a_s a_r |Psi>.

    Applies a_r then a_s then a^dag_q then a^dag_p to every determinant and
    accumulates c_J * c_I * sign for the resulting determinant I.
    """
    rdm = np.zeros((n_spinors, n_spinors, n_spinors, n_spinors))
    for occupation, coefficient in determinants.items():
        occupied = [p for p in range(n_spinors) if occupation[p]]
        for r, s in itertools.permutations(occupied, 2):
            sign_r, reduced_r = _annihilate(occupation, r)
            sign_s, reduced = _annihilate(reduced_r, s)
            if reduced is None:
                continue
            candidates = [p for p in range(n_spinors) if not reduced[p]]
            for q, p in itertools.permutations(candidates, 2):
                sign_q, created_q = _create(reduced, q)
                sign_p, target = _create(created_q, p)
                if target is None:
                    continue
                partner = determinants.get(tuple(target))
                if partner is None:
                    continue
                rdm[p, q, r, s] += (
                    coefficient * partner * sign_r * sign_s * sign_q * sign_p
                )
    return rdm


def spinor_entropy(occupation):
    if occupation <= 0.0 or occupation >= 1.0:
        return 0.0
    return float(-occupation * math.log(occupation) - (1.0 - occupation) * math.log(1.0 - occupation))


def _entropy_of(values):
    values = np.asarray(values, dtype=float)
    values = values[values > 1e-14]
    if values.size == 0:
        return 0.0
    values = values / values.sum()
    return float(-np.sum(values * np.log(values)))


def pair_matrix_hop(determinants, i, j):
    """4x4 pair density matrix in the basis |00>, |10>, |01>, |11>.

    Includes the diagonal occupations and the one-body coherence
    rho[1, 2] = <a^dag_i a_j>; matches spinor_as.criteria.pair_entropy input.
    """
    matrix = np.zeros((4, 4))
    for occupation, coefficient in determinants.items():
        oi, oj = occupation[i], occupation[j]
        index = 3 if (oi and oj) else 1 if oi else 2 if oj else 0
        matrix[index, index] += coefficient * coefficient
    for occupation, coefficient in determinants.items():
        if not occupation[i] or occupation[j]:
            continue
        sign_i, reduced = _annihilate(occupation, i)
        sign_j, target = _create(reduced, j)
        partner = determinants.get(tuple(target))
        if partner is None:
            continue
        matrix[1, 2] += coefficient * partner * sign_i * sign_j
    matrix[2, 1] = matrix[1, 2]
    return matrix


def pair_matrix_full(determinants, i, j):
    """Full 4x4 pair RDM including the pairing coherence rho[0, 3]."""
    matrix = pair_matrix_hop(determinants, i, j)
    # <00|rho|11> and <11|rho|00>: two-body coherence between empty and doubly occupied
    for occupation, coefficient in determinants.items():
        if occupation[i] or occupation[j]:
            continue
        sign_i, created_i = _create(occupation, i)
        sign_j, target = _create(created_i, j)
        partner = determinants.get(tuple(target))
        if partner is None:
            continue
        matrix[0, 3] += coefficient * partner * sign_i * sign_j
    matrix[3, 0] = matrix[0, 3]
    return matrix


def mean_field_pair_matrix(n_i, n_j):
    matrix = np.zeros((4, 4))
    matrix[0, 0] = (1.0 - n_i) * (1.0 - n_j)
    matrix[1, 1] = n_i * (1.0 - n_j)
    matrix[2, 2] = (1.0 - n_i) * n_j
    matrix[3, 3] = n_i * n_j
    return matrix


def pair_criteria(determinants, rdm1, i, j, full=False):
    n_i = float(rdm1[i, i].real)
    n_j = float(rdm1[j, j].real)
    matrix = pair_matrix_full(determinants, i, j) if full else pair_matrix_hop(determinants, i, j)
    entropy_pair = _entropy_of(np.linalg.eigvalsh(matrix))
    entropy_mf = _entropy_of(np.linalg.eigvalsh(mean_field_pair_matrix(n_i, n_j)))
    s_i = spinor_entropy(n_i)
    s_j = spinor_entropy(n_j)
    info = s_i + s_j - entropy_pair
    info_mf = s_i + s_j - entropy_mf
    return {
        "n_i": n_i,
        "n_j": n_j,
        "s_i": s_i,
        "s_j": s_j,
        "s_pair": entropy_pair,
        "s_pair_mf": entropy_mf,
        "I": info,
        "I_mf": info_mf,
        "delta_I": info - info_mf,
    }


def validate(determinants, rdm1, rdm2, n_spinors, n_electrons):
    checks = {}
    checks["determinant_count"] = len(determinants)
    checks["norm"] = math.sqrt(sum(c * c for c in determinants.values()))
    checks["n_electrons_from_rdm1"] = float(np.trace(rdm1).real)
    checks["rdm1_hermiticity"] = float(np.max(np.abs(rdm1 - rdm1.conj().T)))
    checks["rdm1_trace_minus_n"] = float(np.trace(rdm1).real - n_electrons)
    checks["rdm2_trace"] = float(
        sum(rdm2[p, q, p, q].real for p in range(n_spinors) for q in range(n_spinors))
    )
    checks["rdm2_trace_expected"] = n_electrons * (n_electrons - 1)
    checks["rdm2_antisym_pq"] = float(
        np.max(np.abs(rdm2 + np.transpose(rdm2, (1, 0, 2, 3))))
    )
    checks["rdm2_antisym_rs"] = float(
        np.max(np.abs(rdm2 + np.transpose(rdm2, (0, 1, 3, 2))))
    )
    pair_indices = list(itertools.combinations(range(n_spinors), 2))
    two_matrix = np.array(
        [[rdm2[p, q, r, s] for r, s in pair_indices] for p, q in pair_indices]
    )
    checks["rdm2_pair_matrix_hermiticity"] = float(
        np.max(np.abs(two_matrix - two_matrix.conj().T))
    )
    checks["rdm2_pair_matrix_min_eigenvalue"] = float(
        np.min(np.linalg.eigvalsh(two_matrix))
    )
    checks["rdm2_pair_matrix_eigen_sum"] = float(np.trace(two_matrix))
    checks["rdm2_pair_matrix_eigen_sum_expected"] = float(
        n_electrons * (n_electrons - 1) / 2.0
    )
    # contraction: sum_q rdm2[p, q, r, q] / (N-1) should equal rdm1[p, r]
    contraction = np.einsum("pqrq->pr", rdm2) / (n_electrons - 1)
    checks["rdm1_from_rdm2_maxdev"] = float(np.max(np.abs(contraction - rdm1)))
    return checks
