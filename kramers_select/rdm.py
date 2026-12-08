import numpy as np


def determinant_to_occupations(det_string, n_orbitals):
    if len(det_string) != n_orbitals:
        raise ValueError(
            f"determinant length {len(det_string)} does not match {n_orbitals} active orbitals"
        )
    occupations = []
    for char in det_string:
        if char == "0":
            occupations.extend((0, 0))
        elif char == "2":
            occupations.extend((1, 1))
        elif char == "u":
            occupations.extend((1, 0))
        elif char == "d":
            occupations.extend((0, 1))
        else:
            raise ValueError(f"unsupported determinant character: {char}")
    return tuple(occupations)


def build_soc_state(blocks, soc_vectors, state_index, n_orbitals, return_norm=False):
    vector = None
    for item in soc_vectors:
        if item["state"] == state_index:
            vector = item
            break
    if vector is None:
        raise ValueError(f"SOC state {state_index} not found")

    det_coeffs = {}
    for component in vector["components"]:
        block = blocks.get(component["block"])
        if block is None:
            raise ValueError(f"block {component['block']} not found")
        root = block["roots"].get(component["root"])
        if root is None:
            raise ValueError(
                f"root {component['root']} not found in block {component['block']}"
            )
        coefficient = complex(component["real"], component["imag"])
        for det_string, det_coefficient in root["det"].items():
            occupations = determinant_to_occupations(det_string, n_orbitals)
            det_coeffs[occupations] = det_coeffs.get(occupations, 0.0) + coefficient * det_coefficient

    norm = sum(abs(value) ** 2 for value in det_coeffs.values())
    if norm <= 0.0:
        raise ValueError("SOC state has zero norm")
    scale = 1.0 / np.sqrt(norm)
    scaled = {key: value * scale for key, value in det_coeffs.items()}
    if return_norm:
        return scaled, norm
    return scaled


def _move_sign(occupations, q, p):
    lo, hi = (q, p) if q < p else (p, q)
    count = sum(occupations[k] for k in range(lo + 1, hi))
    return -1.0 if count % 2 else 1.0


def one_rdm(det_coeffs, n_spin_orbitals):
    rdm = np.zeros((n_spin_orbitals, n_spin_orbitals), dtype=complex)
    for occupations, coefficient in det_coeffs.items():
        weight = abs(coefficient) ** 2
        for p in range(n_spin_orbitals):
            if occupations[p]:
                rdm[p, p] += weight
        occupied = [p for p in range(n_spin_orbitals) if occupations[p]]
        unoccupied = [p for p in range(n_spin_orbitals) if not occupations[p]]
        for q in occupied:
            for p in unoccupied:
                target = list(occupations)
                target[q] = 0
                target[p] = 1
                partner = det_coeffs.get(tuple(target))
                if partner is None:
                    continue
                rdm[p, q] += np.conj(coefficient) * partner * _move_sign(occupations, q, p)
    return 0.5 * (rdm + rdm.conj().T)


def pair_rdm(det_coeffs, i, j):
    matrix = np.zeros((4, 4), dtype=complex)
    for occupations, coefficient in det_coeffs.items():
        occupied_i = occupations[i]
        occupied_j = occupations[j]
        if occupied_i and occupied_j:
            index = 3
        elif occupied_i:
            index = 1
        elif occupied_j:
            index = 2
        else:
            index = 0
        matrix[index, index] += abs(coefficient) ** 2

    for occupations, coefficient in det_coeffs.items():
        if not occupations[i] or occupations[j]:
            continue
        target = list(occupations)
        target[i] = 0
        target[j] = 1
        partner = det_coeffs.get(tuple(target))
        if partner is None:
            continue
        matrix[1, 2] += np.conj(coefficient) * partner * _move_sign(occupations, i, j)
    matrix[2, 1] = np.conj(matrix[1, 2])
    return matrix


def natural_spinors(rdm):
    values, vectors = np.linalg.eigh(rdm)
    order = np.argsort(values)[::-1]
    return values[order], vectors[:, order]
