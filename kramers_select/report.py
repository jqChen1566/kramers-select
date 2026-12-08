import hashlib
import json
from pathlib import Path

import numpy as np

from .criteria import shell_weights
from .rdm import build_soc_state, natural_spinors, one_rdm


HARTREE_TO_CM = 219474.6313705


def _ordered_states(blocks):
    ordered = []
    for block_index in sorted(blocks):
        block = blocks[block_index]
        spin = (block["mult"] - 1) // 2
        for ms in range(spin, -spin - 1, -1):
            for root in range(block["nroots"]):
                ordered.append((block_index, ms, root))
    return ordered


def _soc_components(parsed, ordered):
    n_states = len(parsed["soc_vectors"])
    n_sof = len(ordered)
    components = np.zeros((n_states, n_sof), dtype=complex)
    labels = np.zeros((n_sof, 4), dtype=np.int64)
    for index, (block, ms, root) in enumerate(ordered):
        block_info = parsed["blocks"][block]
        labels[index] = (block, root, (block_info["mult"] - 1) // 2, ms)
    for vector in parsed["soc_vectors"]:
        state = vector["state"]
        for component in vector["components"]:
            key = (component["block"], component["ms"], component["root"])
            position = ordered.index(key)
            components[state, position] = complex(component["real"], component["imag"])
    return components, labels


def _state_rdms(parsed, n_orbitals):
    rdms = []
    for vector in parsed["soc_vectors"]:
        det_coeffs = build_soc_state(parsed["blocks"], parsed["soc_vectors"], vector["state"], n_orbitals)
        rdms.append(one_rdm(det_coeffs, 2 * n_orbitals))
    return np.array(rdms)


def _phase_fix(vectors):
    phased = vectors.copy()
    phases = np.ones(vectors.shape[1], dtype=complex)
    for column in range(vectors.shape[1]):
        vector = phased[:, column]
        index = int(np.argmax(np.abs(vector)))
        value = vector[index]
        if abs(value) > 0.0:
            phase = np.conj(value) / abs(value)
            phased[:, column] = vector * phase
            phases[column] = phase
    return phased, phases


def _shell_j_weights(vectors, active_orbitals, loewdin):
    families = ["La:s", "La:p", "La:d", "La:f", "F:s", "F:p"]
    weights = np.zeros((vectors.shape[1], len(families)), dtype=float)
    for column in range(vectors.shape[1]):
        result = shell_weights(vectors[:, column], active_orbitals, loewdin)
        for index, family in enumerate(families):
            weights[column, index] = result["shells"].get(family, 0.0)
        total = weights[column].sum()
        if total > 0.0:
            weights[column] /= total
    return weights


def write_record(record_dir, parsed, summary, rdm, occupations, vectors, pairs, state_index, record_id):
    output = Path(record_dir)
    output.mkdir(parents=True, exist_ok=True)

    n_orbitals = len(parsed["active_orbitals"])
    n_spinor = 2 * n_orbitals
    phased, phases = _phase_fix(vectors)

    pair_array = np.array([[pair["i"], pair["j"]] for pair in pairs], dtype=np.int64)
    pair_overlap = np.array([pair["overlap"] for pair in pairs], dtype=float)
    pair_occ_diff = np.array([pair["d_occupation"] for pair in pairs], dtype=float)

    ordered = _ordered_states(parsed["blocks"])
    components, labels = _soc_components(parsed, ordered)
    state_rdms = _state_rdms(parsed, n_orbitals)
    soc_matrix = parsed["soc_matrix_real"] + 1j * parsed["soc_matrix_imag"]
    soc_eigenvalues = np.linalg.eigvalsh(soc_matrix)

    j_weights = _shell_j_weights(phased, parsed["active_orbitals"], parsed["loewdin"])
    j_values = np.array([0.5, 1.5, 2.5, 3.5, 0.5, 1.5], dtype=float)

    participation = np.array(
        [summary["soc_participation"][str(orbital)] for orbital in parsed["active_orbitals"]],
        dtype=float,
    )
    if participation.max() > 0.0:
        participation = participation / participation.max()

    arrays = {
        "spinor_coeff": phased.astype(np.complex128),
        "spinor_occ": occupations.astype(np.float64),
        "rdm1": rdm.astype(np.complex128),
        "overlap": np.eye(n_spinor, dtype=np.complex128),
        "kramers_pairs": pair_array,
        "kramers_overlap": pair_overlap.astype(np.float64),
        "kramers_occ_diff": pair_occ_diff.astype(np.float64),
        "j_values": j_values,
        "j_weights": j_weights.astype(np.float64),
        "state_energies": soc_eigenvalues.astype(np.float64),
        "state_weights": np.full(len(soc_eigenvalues), 1.0 / len(soc_eigenvalues), dtype=np.float64),
        "soc_participation": participation.astype(np.float64),
        "soc_matrix": (soc_matrix * HARTREE_TO_CM).astype(np.complex128),
        "phase": phases.astype(np.complex128),
        "soc_state_components": components.astype(np.complex128),
        "sof_state_labels": labels,
        "state_rdm1": state_rdms.astype(np.complex128),
    }
    arrays_path = output / "arrays.npz"
    np.savez_compressed(arrays_path, **arrays)

    hermiticity = float(np.max(np.abs(rdm - rdm.conj().T)))
    trace_error = float(abs(np.trace(rdm).real - parsed["active_electrons"]))
    orthonormality = float(np.max(np.abs(phased.conj().T @ phased - np.eye(n_spinor))))
    pairing_complete = bool(len(pairs) == n_spinor // 2)
    min_overlap = float(min(pair["overlap"] for pair in pairs)) if pairs else 0.0

    metadata = {
        "schema_version": "0.2",
        "record_id": record_id,
        "system": "LaF",
        "geometry_id": "r2.020",
        "branch_id": "b0",
        "method_id": "casscf_soc_qdpt",
        "n_electrons": 66,
        "n_electrons_valence": 10,
        "n_electrons_active": int(parsed["active_electrons"]),
        "nao_spatial": n_orbitals,
        "nspinor": n_spinor,
        "basis_name": "SARC-DKH-TZVP(La)+def2-TZVP(F)",
        "ecp_name": None,
        "basis_hash": None,
        "basis_order": "interleaved_2c",
        "spinor_scope": "active_space",
        "small_component_basis": None,
        "kinetic_balance": "none",
        "basis_pairing": None,
        "state_basis": "SOF_QDPT",
        "spinor_basis_source": "orca_soc_qdpt_active_space",
        "phase_convention": "max_abs_positive",
        "current_convention": "none",
        "current_unit": "atomic",
        "spinor_source": "two-step ORCA scalar CASSCF plus SOC QDPT",
        "soc_operator": "SOMF/AMFI",
        "soc_operator_level": "mean_field",
        "j_weight_method": "shell_family_approximation",
        "n_states": len(soc_eigenvalues),
        "analyzed_state": state_index,
        "doublet_averaged": bool(summary.get("doublet_averaged", False)),
        "doublet_states": summary.get("doublet_states", [state_index]),
        "state_weights": [1.0 / len(soc_eigenvalues)] * len(soc_eigenvalues),
        "optional_arrays": [
            "spinor_energy",
            "charge_current",
            "spin_current",
            "grid_coords",
            "grid_weights",
        ],
        "files": {
            "arrays": "arrays.npz",
            "checksum": "checksums.sha256",
        },
        "provenance": {
            "software": "ORCA",
            "version": "6.1.1",
            "input_hash": None,
            "date": "2026-12-01",
            "author": "Kramers-select",
        },
        "validation": {
            "hermiticity_max": hermiticity,
            "trace_error": trace_error,
            "orthonormality_max": orthonormality,
            "pairing_complete": pairing_complete,
            "pairing_min_overlap": min_overlap,
            "status": "partial verification",
        },
    }
    metadata_path = output / "metadata.json"
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")

    checksum_lines = []
    for path in (arrays_path, metadata_path):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        checksum_lines.append(f"{digest}  {path.name}")
    (output / "checksums.sha256").write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")

    return metadata
