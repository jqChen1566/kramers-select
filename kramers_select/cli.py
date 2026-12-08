import argparse
import json
from pathlib import Path

import numpy as np

from .criteria import (
    delta_mutual_information,
    dominant_shell,
    select_with_shell_coverage,
    shell_weights,
    soc_participation,
    sof_state_occupations,
)
from .parsers.orca import parse_orca_output
from .pairing import pair_natural_spinors
from .rdm import build_soc_state, natural_spinors, one_rdm, pair_rdm
from .report import write_record


def _ordered_states(blocks):
    ordered = []
    for block_index in sorted(blocks):
        block = blocks[block_index]
        spin = (block["mult"] - 1) // 2
        for ms in range(spin, -spin - 1, -1):
            for root in range(block["nroots"]):
                ordered.append((block_index, ms, root))
    return ordered


def _natural_soc_score(vector, active_orbitals, participation):
    score = 0.0
    for index in range(len(active_orbitals)):
        weight = abs(vector[2 * index]) ** 2 + abs(vector[2 * index + 1]) ** 2
        score += weight * participation[index]
    return float(score)


def _find_doublet_partner(parsed, state_index, threshold):
    energies = {vector["state"]: vector["energy_cm"] for vector in parsed["soc_vectors"]}
    target = energies[state_index]
    candidates = [
        (abs(energy - target), index)
        for index, energy in energies.items()
        if index != state_index and abs(energy - target) < threshold
    ]
    if not candidates:
        raise ValueError(f"no doublet partner within {threshold} cm^-1 of state {state_index}")
    return min(candidates)[1]


def run(
    orca_output,
    state_index,
    json_path,
    report_path,
    record_dir=None,
    record_id=None,
    doublet_avg=False,
    doublet_threshold=1.0,
    max_pairs=None,
    targets=None,
):
    parsed = parse_orca_output(orca_output)
    active_orbitals = parsed["active_orbitals"]
    n_orbitals = len(active_orbitals)
    blocks = parsed["blocks"]

    det_coeffs, truncation_norm = build_soc_state(
        blocks, parsed["soc_vectors"], state_index, n_orbitals, return_norm=True
    )
    rdm = one_rdm(det_coeffs, 2 * n_orbitals)
    doublet_states = [state_index]
    partner_coeffs = None
    if doublet_avg:
        partner = _find_doublet_partner(parsed, state_index, doublet_threshold)
        partner_coeffs, partner_norm = build_soc_state(
            blocks, parsed["soc_vectors"], partner, n_orbitals, return_norm=True
        )
        rdm = 0.5 * (rdm + one_rdm(partner_coeffs, 2 * n_orbitals))
        truncation_norm = 0.5 * (truncation_norm + partner_norm)
        doublet_states.append(partner)
    occupations, vectors = natural_spinors(rdm)
    pairs, overlap = pair_natural_spinors(occupations, vectors)

    occupations_by_state = sof_state_occupations(blocks, n_orbitals)
    ordered = _ordered_states(blocks)
    soc_matrix = parsed["soc_matrix_real"] + 1j * parsed["soc_matrix_imag"]
    participation = soc_participation(soc_matrix, ordered, occupations_by_state, n_orbitals)
    participation_scale = float(participation.max()) if participation.size else 0.0
    participation_norm = participation / participation_scale if participation_scale > 0.0 else participation

    pair_records = []
    for pair in pairs:
        i = pair["i"]
        j = pair["j"]
        matrix = pair_rdm(det_coeffs, i, j)
        if partner_coeffs is not None:
            matrix = 0.5 * (matrix + pair_rdm(partner_coeffs, i, j))
        info = delta_mutual_information(occupations[i], occupations[j], matrix)
        shell_i = shell_weights(vectors[:, i], active_orbitals, parsed["loewdin"])
        shell_j = shell_weights(vectors[:, j], active_orbitals, parsed["loewdin"])
        soc_i = _natural_soc_score(vectors[:, i], active_orbitals, participation)
        soc_j = _natural_soc_score(vectors[:, j], active_orbitals, participation)
        soc_i_norm = _natural_soc_score(vectors[:, i], active_orbitals, participation_norm)
        soc_j_norm = _natural_soc_score(vectors[:, j], active_orbitals, participation_norm)
        n_pair = occupations[i] + occupations[j]
        score = info["delta_I"] + 0.5 * min(n_pair, 2.0 - n_pair) + 0.1 * (soc_i_norm + soc_j_norm)
        combined_shells = {}
        for family in set(shell_i["shells"]) | set(shell_j["shells"]):
            combined_shells[family] = shell_i["shells"].get(family, 0.0) + shell_j["shells"].get(family, 0.0)
        pair_records.append(
            {
                "i": int(i),
                "j": int(j),
                "n_i": float(occupations[i]),
                "n_j": float(occupations[j]),
                "n_pair": float(n_pair),
                "overlap": pair["overlap"],
                "d_occupation": pair["d_occupation"],
                "s_i": info["s_i"],
                "s_j": info["s_j"],
                "s_pair_corr": info["s_pair_corr"],
                "s_pair_mf": info["s_pair_mf"],
                "I_corr": info["I_corr"],
                "I_mf": info["I_mf"],
                "delta_I": info["delta_I"],
                "soc_i": soc_i,
                "soc_j": soc_j,
                "score": float(score),
                "shells_i": shell_i,
                "shells_j": shell_j,
                "shell_combined": combined_shells,
                "dominant_shell": max(combined_shells, key=combined_shells.get)
                if combined_shells
                else "none",
            }
        )
    pair_records.sort(key=lambda item: item["score"], reverse=True)

    targets = list(targets) if targets else []
    n_select = max_pairs if max_pairs is not None else len(pair_records)
    selected, coverage = select_with_shell_coverage(pair_records, targets, n_select)

    summary = {
        "orca_output": str(orca_output),
        "soc_state": state_index,
        "doublet_averaged": bool(doublet_avg),
        "doublet_states": doublet_states,
        "active_range": parsed["active_range"],
        "active_orbitals": active_orbitals,
        "n_determinants": len(det_coeffs),
        "truncation_norm": float(truncation_norm),
        "pairing": {
            "max_occupation_difference": float(
                max(record["d_occupation"] for record in pair_records)
            ),
            "min_overlap": float(min(record["overlap"] for record in pair_records)),
        },
        "pairs": pair_records,
        "selection": {
            "targets": targets,
            "max_pairs": n_select,
            "selected_pairs": [[record["i"], record["j"]] for record in selected],
            "coverage": {key: list(value) if value else None for key, value in coverage.items()},
        },
        "soc_participation": {
            str(orbital): float(value)
            for orbital, value in zip(active_orbitals, participation)
        },
        "loewdin": {
            str(orbital): parsed["loewdin"].get(orbital, {})
            for orbital in active_orbitals
        },
    }

    if record_dir:
        write_record(
            record_dir,
            parsed,
            summary,
            rdm,
            occupations,
            vectors,
            pairs,
            state_index,
            record_id or "kramers_select_record",
        )

    if json_path:
        Path(json_path).write_text(json.dumps(summary, indent=2), encoding="utf-8")

    if report_path:
        lines = []
        lines.append("# Kramers-pair natural spinor analysis")
        lines.append("")
        lines.append(f"ORCA output: `{orca_output}`")
        lines.append(f"SOC state: {state_index}")
        lines.append(f"Active orbital range: {parsed['active_range'][0]}-{parsed['active_range'][1]}")
        lines.append(f"Determinants in SOC state: {len(det_coeffs)}")
        lines.append("")
        lines.append("## Kramers pairs")
        lines.append("")
        lines.append("| pair | n_i | n_j | n_pair | overlap | s_i | s_pair | I | I_MF | dI | SOC_i | SOC_j | score |")
        lines.append("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        for record in pair_records:
            lines.append(
                "| {i}-{j} | {n_i:.6f} | {n_j:.6f} | {n_pair:.6f} | {overlap:.6f} | "
                "{s_i:.6f} | {s_pair_corr:.6f} | {I_corr:.6f} | {I_mf:.6f} | {delta_I:.6f} | "
                "{soc_i:.6f} | {soc_j:.6f} | {score:.6f} |".format(**record)
            )
        lines.append("")
        lines.append("## SOC participation by active orbital")
        lines.append("")
        lines.append("| orbital | S_i |")
        lines.append("|---:|---:|")
        for orbital, value in zip(active_orbitals, participation):
            lines.append(f"| {orbital} | {value:.6f} |")
        lines.append("")
        lines.append("## Shell composition of top pairs")
        lines.append("")
        for record in pair_records[:4]:
            lines.append(
                f"- pair {record['i']}-{record['j']}: "
                f"i shells {record['shells_i']['shells']}, "
                f"j shells {record['shells_j']['shells']}"
            )
        Path(report_path).write_text("\n".join(lines) + "\n", encoding="utf-8")

    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--orca-output", required=True)
    parser.add_argument("--state", type=int, default=0)
    parser.add_argument("--json", default=None)
    parser.add_argument("--report", default=None)
    parser.add_argument("--record-dir", default=None)
    parser.add_argument("--record-id", default=None)
    parser.add_argument("--doublet-avg", action="store_true")
    parser.add_argument("--doublet-threshold", type=float, default=1.0)
    parser.add_argument("--max-pairs", type=int, default=None)
    parser.add_argument("--targets", default=None,
                        help="comma-separated shell targets, e.g. La:f,La:d,F:p")
    args = parser.parse_args()
    targets = args.targets.split(",") if args.targets else None
    summary = run(
        args.orca_output,
        args.state,
        args.json,
        args.report,
        args.record_dir,
        args.record_id,
        args.doublet_avg,
        args.doublet_threshold,
        args.max_pairs,
        targets,
    )
    print(json.dumps({
        "n_determinants": summary["n_determinants"],
        "n_pairs": len(summary["pairs"]),
        "min_overlap": summary["pairing"]["min_overlap"],
        "max_d_occupation": summary["pairing"]["max_occupation_difference"],
        "top_pair": summary["pairs"][0] if summary["pairs"] else None,
    }, indent=2))


if __name__ == "__main__":
    main()
