"""Pair-pair RDMs and mutual information from determinant-resolved CI vectors.

The 16x16 two-pair reduced density matrix is a four-spinor object that is not
determined by the 2-RDM alone.  It is evaluated directly from the
determinant-resolved CI vector in two equivalent ways:

- ``bucket_rdm``: exact occupation-basis construction for a chosen subset of
  determinant spinors;
- ``jw_rdm``: Jordan-Wigner construction for arbitrary spinor modes, used for
  the natural-spinor basis.

Pair-pair information is ``I_ab = s_a + s_b - s_ab``, with ``s_a`` the entropy
of the 4x4 pair RDM and ``s_ab`` the entropy of the joint 16x16 RDM.
"""

import itertools
from collections import defaultdict

import numpy as np


def permutation_parity(sequence):
    """Sign of a permutation given as a sequence of labels."""
    inversions = 0
    for i in range(len(sequence)):
        for j in range(i + 1, len(sequence)):
            if sequence[i] > sequence[j]:
                inversions += 1
    return -1.0 if inversions % 2 else 1.0


def apply_creator(vector, mode_coefficients):
    out = {}
    for occupation, coefficient in vector.items():
        for p, weight in enumerate(mode_coefficients):
            if abs(weight) < 1e-15 or occupation[p]:
                continue
            sign = -1.0 if sum(occupation[:p]) % 2 else 1.0
            updated = list(occupation)
            updated[p] = 1
            key = tuple(updated)
            out[key] = out.get(key, 0.0) + coefficient * weight * sign
    return out


def apply_annihilator(vector, mode_coefficients):
    out = {}
    for occupation, coefficient in vector.items():
        for p, weight in enumerate(mode_coefficients):
            if abs(weight) < 1e-15 or not occupation[p]:
                continue
            sign = -1.0 if sum(occupation[:p]) % 2 else 1.0
            updated = list(occupation)
            updated[p] = 0
            key = tuple(updated)
            out[key] = out.get(key, 0.0) + coefficient * weight * sign
    return out


def apply_number(vector, mode_coefficients):
    out = {}
    for occupation, coefficient in vector.items():
        for q, weight_q in enumerate(mode_coefficients):
            if abs(weight_q) < 1e-15 or not occupation[q]:
                continue
            sign_q = -1.0 if sum(occupation[:q]) % 2 else 1.0
            reduced = list(occupation)
            reduced[q] = 0
            for p, weight_p in enumerate(mode_coefficients):
                if abs(weight_p) < 1e-15 or reduced[p]:
                    continue
                sign_p = -1.0 if sum(reduced[:p]) % 2 else 1.0
                updated = list(reduced)
                updated[p] = 1
                key = tuple(updated)
                out[key] = (
                    out.get(key, 0.0)
                    + coefficient * weight_q * weight_p.conjugate() * sign_q * sign_p
                )
    return out


def apply_op(vector, kind, mode_coefficients):
    if kind == "n":
        return apply_number(vector, mode_coefficients)
    if kind == "m":
        number_vector = apply_number(vector, mode_coefficients)
        out = dict(vector)
        for key, value in number_vector.items():
            out[key] = out.get(key, 0.0) - value
        return out
    if kind == "c":
        return apply_creator(vector, mode_coefficients)
    if kind == "a":
        return apply_annihilator(vector, mode_coefficients)
    raise ValueError(kind)


def op_expect(determinants, pattern_a, pattern_b, mode_coefficients):
    """Expectation of a product of creation/annihilation operators.

    ``pattern_a`` and ``pattern_b`` are 0/1 strings: 1 marks a creation
    operator, 0 an annihilation operator.  Operators are applied from the
    last mode to the first.
    """
    vector = determinants
    for mode in range(len(pattern_a) - 1, -1, -1):
        if pattern_a[mode] and pattern_b[mode]:
            kind = "n"
        elif not pattern_a[mode] and not pattern_b[mode]:
            kind = "m"
        elif pattern_a[mode] and not pattern_b[mode]:
            kind = "c"
        else:
            kind = "a"
        vector = apply_op(vector, kind, mode_coefficients[:, mode])
    value = 0.0
    for occupation, coefficient in determinants.items():
        other = vector.get(occupation)
        if other is not None:
            value += coefficient.conjugate() * other
    return value.real


def apply_string(vector, mode, mode_coefficients):
    """Jordan-Wigner string prod_{b<mode}(1 - 2 n_b)."""
    for b in range(mode):
        number_vector = apply_number(vector, mode_coefficients[:, b])
        out = dict(vector)
        for key, value in number_vector.items():
            out[key] = out.get(key, 0.0) - 2.0 * value
        vector = out
    return vector


def op_expect_jw(determinants, pattern_a, pattern_b, mode_coefficients):
    vector = determinants
    for mode in range(len(pattern_a) - 1, -1, -1):
        if pattern_a[mode] and pattern_b[mode]:
            vector = apply_op(vector, "n", mode_coefficients[:, mode])
        elif not pattern_a[mode] and not pattern_b[mode]:
            vector = apply_op(vector, "m", mode_coefficients[:, mode])
        else:
            vector = apply_string(vector, mode, mode_coefficients)
            vector = apply_op(
                vector, "c" if pattern_a[mode] else "a", mode_coefficients[:, mode]
            )
    value = 0.0
    for occupation, coefficient in determinants.items():
        other = vector.get(occupation)
        if other is not None:
            value += coefficient.conjugate() * other
    return value.real


def jw_rdm(determinants, mode_coefficients):
    """Exact RDM for arbitrary spinor modes using Jordan-Wigner strings."""
    n_modes = mode_coefficients.shape[1]
    patterns = list(itertools.product([0, 1], repeat=n_modes))
    rho = np.zeros((len(patterns), len(patterns)))
    for i, pattern_a in enumerate(patterns):
        for j, pattern_b in enumerate(patterns):
            if sum(pattern_a) != sum(pattern_b):
                continue
            if j < i:
                rho[i, j] = rho[j, i]
            else:
                rho[i, j] = op_expect_jw(
                    determinants, pattern_a, pattern_b, mode_coefficients
                )
    return 0.5 * (rho + rho.T)


def bucket_rdm(determinants, modes):
    """Exact occupation-basis RDM for a subset of determinant spinors."""
    n_spinors = len(next(iter(determinants)))
    modes = list(modes)
    complement = [p for p in range(n_spinors) if p not in modes]
    patterns = list(itertools.product([0, 1], repeat=len(modes)))
    index = {pattern: i for i, pattern in enumerate(patterns)}
    buckets = defaultdict(float)
    for occupation, coefficient in determinants.items():
        pattern = tuple(occupation[m] for m in modes)
        reduced = list(occupation)
        sign = 1.0
        for m in sorted(modes):
            if reduced[m]:
                sign *= -1.0 if sum(reduced[:m]) % 2 else 1.0
                reduced[m] = 0
        key = (pattern, tuple(reduced[p] for p in complement))
        buckets[key] += coefficient * sign
    rho = np.zeros((len(patterns), len(patterns)))
    for (pattern_a, complement_state), value_a in buckets.items():
        for pattern_b in patterns:
            value_b = buckets.get((pattern_b, complement_state))
            if value_b is not None:
                rho[index[pattern_a], index[pattern_b]] += value_a * value_b
    return rho


def entropy(values):
    values = np.asarray(values, dtype=float)
    values = values[values > 1e-14]
    if values.size == 0:
        return 0.0
    values = values / values.sum()
    return float(-np.sum(values * np.log(values)))


def pair_pair_information(determinants, modes_a, modes_b, mode_coefficients=None):
    """Pair entropies and pair-pair mutual information for two pairs.

    ``mode_coefficients`` selects the basis: ``None`` uses the determinant
    occupation basis, otherwise the columns of the matrix define the spinor
    modes (for example natural spinors).
    """
    modes_a = list(modes_a)
    modes_b = list(modes_b)

    def rdm(modes):
        if mode_coefficients is None:
            return bucket_rdm(determinants, modes)
        return jw_rdm(determinants, mode_coefficients[:, modes])

    rho_a = rdm(modes_a)
    rho_b = rdm(modes_b)
    rho_ab = rdm(modes_a + modes_b)
    s_a = entropy(np.linalg.eigvalsh(rho_a))
    s_b = entropy(np.linalg.eigvalsh(rho_b))
    s_ab = entropy(np.linalg.eigvalsh(rho_ab))
    return {"s_a": s_a, "s_b": s_b, "s_ab": s_ab, "I": s_a + s_b - s_ab}


def pair_pair_information_matrix(determinants, pair_modes, mode_coefficients=None):
    """Symmetric matrix of pair-pair mutual information."""
    n_pairs = len(pair_modes)
    matrix = np.zeros((n_pairs, n_pairs))
    for a in range(n_pairs):
        for b in range(a + 1, n_pairs):
            info = pair_pair_information(
                determinants, pair_modes[a], pair_modes[b], mode_coefficients
            )["I"]
            matrix[a, b] = matrix[b, a] = info
    return matrix
