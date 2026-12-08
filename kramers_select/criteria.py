import numpy as np


def _entropy(weights):
    values = np.asarray(weights, dtype=float)
    values = values[values > 0.0]
    if values.size == 0:
        return 0.0
    values = values / values.sum()
    return float(-np.sum(values * np.log(values)))


def single_spinor_entropy(occupation):
    if occupation <= 0.0 or occupation >= 1.0:
        return 0.0
    return float(-occupation * np.log(occupation) - (1.0 - occupation) * np.log(1.0 - occupation))


def pair_entropy(pair_matrix):
    values = np.linalg.eigvalsh(pair_matrix)
    values = np.clip(values.real, 0.0, None)
    return _entropy(values)


def mutual_information(occupation_i, occupation_j, entropy_pair):
    return single_spinor_entropy(occupation_i) + single_spinor_entropy(occupation_j) - entropy_pair


def mean_field_pair_rdm(occupation_i, occupation_j):
    if not 0.0 <= occupation_i <= 1.0 or not 0.0 <= occupation_j <= 1.0:
        raise ValueError("spinor occupations must lie in [0, 1]")
    matrix = np.zeros((4, 4), dtype=float)
    matrix[0, 0] = (1.0 - occupation_i) * (1.0 - occupation_j)
    matrix[1, 1] = occupation_i * (1.0 - occupation_j)
    matrix[2, 2] = (1.0 - occupation_i) * occupation_j
    matrix[3, 3] = occupation_i * occupation_j
    return matrix


def delta_mutual_information(occupation_i, occupation_j, pair_matrix):
    entropy_corr = pair_entropy(pair_matrix)
    entropy_mf = pair_entropy(mean_field_pair_rdm(occupation_i, occupation_j))
    info_corr = mutual_information(occupation_i, occupation_j, entropy_corr)
    info_mf = mutual_information(occupation_i, occupation_j, entropy_mf)
    return {
        "s_i": single_spinor_entropy(occupation_i),
        "s_j": single_spinor_entropy(occupation_j),
        "s_pair_corr": entropy_corr,
        "s_pair_mf": entropy_mf,
        "I_corr": info_corr,
        "I_mf": info_mf,
        "delta_I": info_corr - info_mf,
        "kramers_baseline_entropy": 0.0,
        "kramers_baseline_information": 2.0
        * single_spinor_entropy(0.5)
        if abs(occupation_i + occupation_j - 1.0) < 1e-12
        else 0.0,
    }


def _shell_family(label):
    _, element, shell = label.split(":")
    if shell.startswith("f"):
        return f"{element}:f"
    if shell.startswith("d"):
        return f"{element}:d"
    if shell.startswith("p"):
        return f"{element}:p"
    if shell.startswith("s"):
        return f"{element}:s"
    return f"{element}:{shell}"


def shell_weights(vector, active_orbitals, loewdin):
    n_orbitals = len(active_orbitals)
    if len(vector) != 2 * n_orbitals:
        raise ValueError("spinor dimension does not match active orbital count")
    families = {}
    spin_polarization = 0.0
    spin_mixing = 0.0
    for index, orbital in enumerate(active_orbitals):
        alpha = abs(vector[2 * index]) ** 2
        beta = abs(vector[2 * index + 1]) ** 2
        spin_polarization += alpha - beta
        spin_mixing += 2.0 * np.sqrt(alpha * beta)
        shells = loewdin.get(orbital, {}).get("shells", {})
        total = sum(shells.values())
        if total <= 0.0:
            continue
        for label, value in shells.items():
            family = _shell_family(label)
            families[family] = families.get(family, 0.0) + (alpha + beta) * value / total
    return {
        "shells": families,
        "spin_polarization": float(spin_polarization),
        "spin_mixing": float(spin_mixing),
    }


def sof_state_occupations(blocks, n_orbitals):
    occupations = {}
    for block_index, block in blocks.items():
        for root_index, root in block["roots"].items():
            values = np.zeros(n_orbitals, dtype=float)
            for det_string, coefficient in root["det"].items():
                for index, char in enumerate(det_string):
                    if char == "2":
                        values[index] += 2.0 * abs(coefficient) ** 2
                    elif char in ("u", "d"):
                        values[index] += abs(coefficient) ** 2
            occupations[(block_index, root_index)] = values
    return occupations


def dominant_shell(shell_record):
    shells = shell_record.get("shells", {})
    if not shells:
        return "none"
    return max(shells, key=shells.get)


def select_with_shell_coverage(records, targets, max_pairs):
    selected = []
    coverage = {}
    for target in targets:
        candidates = [record for record in records if record["dominant_shell"] == target]
        if not candidates:
            coverage[target] = None
            continue
        best = max(candidates, key=lambda record: record["score"])
        coverage[target] = best["i"], best["j"]
        if best not in selected:
            selected.append(best)
    for record in sorted(records, key=lambda item: item["score"], reverse=True):
        if len(selected) >= max_pairs:
            break
        if record not in selected:
            selected.append(record)
    return selected[:max_pairs], coverage


def _normalized(values):
    values = np.asarray(values, dtype=float)
    peak = float(values.max()) if values.size else 0.0
    if peak <= 0.0:
        return np.zeros_like(values)
    return values / peak


def select_combined(records, targets, max_pairs, weights=None, score_threshold=None):
    if weights is None:
        weights = {"s_pair": 0.3, "delta_I": 0.4, "soc": 0.2, "j": 0.1, "coverage": 0.0}
    s_norm = _normalized([record["s_pair"] for record in records])
    di_norm = _normalized([record["delta_I"] for record in records])
    soc_norm = _normalized([record["soc_i"] + record["soc_j"] for record in records])
    score = []
    for index, record in enumerate(records):
        value = (
            weights["s_pair"] * s_norm[index]
            + weights["delta_I"] * di_norm[index]
            + weights["soc"] * soc_norm[index]
            + weights["j"] * record["j_weight"]
        )
        if record["dominant_shell"] in targets:
            value += weights["coverage"]
        score.append(float(value))
    ranked = sorted(range(len(records)), key=lambda index: score[index], reverse=True)
    selected = []
    covered = {}
    for target in targets:
        candidates = [index for index in ranked if records[index]["dominant_shell"] == target]
        if not candidates:
            covered[target] = None
            continue
        best = candidates[0]
        if score_threshold is not None and score[best] < score_threshold:
            covered[target] = None
            continue
        covered[target] = (records[best]["i"], records[best]["j"])
        if best not in selected:
            selected.append(best)
    for index in ranked:
        if len(selected) >= max_pairs:
            break
        if index in selected:
            continue
        if score_threshold is not None and score[index] < score_threshold:
            continue
        selected.append(index)
    chosen = [records[index] for index in selected[:max_pairs]]
    return chosen, covered, score


def soc_participation(soc_matrix, ordered_states, occupations, n_orbitals):
    matrix = np.abs(np.asarray(soc_matrix, dtype=complex))
    if matrix.shape[0] != len(ordered_states):
        raise ValueError("SOC matrix dimension does not match ordered state list")
    participation = np.zeros(n_orbitals, dtype=float)
    for a in range(len(ordered_states)):
        block_a, _, root_a = ordered_states[a]
        occ_a = occupations[(block_a, root_a)]
        for b in range(a + 1, len(ordered_states)):
            block_b, _, root_b = ordered_states[b]
            occ_b = occupations[(block_b, root_b)]
            weight = matrix[a, b] ** 2
            participation += weight * np.abs(occ_a - occ_b)
    return participation
