import re

import numpy as np


_STATE_RE = re.compile(r"Natural orbital occupation numbers for state:\s+(\d+)")
_SYMMETRY_RE = re.compile(r"Symmetry\s+(\d+)\.\s+Occupation of active orbitals")
_TOTAL_RE = re.compile(
    r"Total\s+([-+0-9.Ee]+)\s*\+\s*([-+0-9.Ee]+)\s*=\s*([-+0-9.Ee]+)"
)
_SCF_RE = re.compile(r"Total SCF energy\s*[:=]?\s*([-+0-9.Ee]+)")
_CORE_RE = re.compile(r"Core energy\s*=\s*([-+0-9.Ee]+)")
_CI_RE = re.compile(r"Final CI energies\s*=\s*([-+0-9.Ee]+)")
_GRAD_RE = re.compile(r"Final gradient norm\s*:\s*([-+0-9.Ee]+)")
_FLOAT_RE = re.compile(r"[-+]?\d*\.\d+(?:[Ee][-+]?\d+)?|[-+]?\d+\.\d*")


def parse_dirac_nooccn(path):
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        lines = handle.readlines()

    states = []
    current = None
    current_symmetry = None
    i = 0
    while i < len(lines):
        line = lines[i]
        match_state = _STATE_RE.search(line)
        if match_state:
            current = {
                "state": int(match_state.group(1)),
                "symmetries": {},
                "total_inactive": None,
                "total_active": None,
                "total": None,
            }
            states.append(current)
            current_symmetry = None
            i += 1
            continue
        if current is not None:
            match_symmetry = _SYMMETRY_RE.search(line)
            if match_symmetry:
                current_symmetry = int(match_symmetry.group(1))
                current["symmetries"][current_symmetry] = []
                i += 1
                continue
            if current_symmetry is not None:
                values = [float(x) for x in _FLOAT_RE.findall(line)]
                if values and "Total" not in line and "REORDERED" not in line:
                    current["symmetries"][current_symmetry].extend(values)
                    i += 1
                    continue
            match_total = _TOTAL_RE.search(line)
            if match_total:
                current["total_inactive"] = float(match_total.group(1))
                current["total_active"] = float(match_total.group(2))
                current["total"] = float(match_total.group(3))
                current_symmetry = None
                i += 1
                continue
        i += 1
    return states


def parse_dirac_summary(path):
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        text = handle.read()
    return {
        "scf_energy": float(_SCF_RE.search(text).group(1)) if _SCF_RE.search(text) else None,
        "core_energy": float(_CORE_RE.search(text).group(1)) if _CORE_RE.search(text) else None,
        "ci_energies": [float(x) for x in _CI_RE.findall(text)],
        "final_gradient_norm": float(_GRAD_RE.search(text).group(1))
        if _GRAD_RE.search(text)
        else None,
        "nooccn": parse_dirac_nooccn(path),
    }


def occupations_array(states):
    if not states:
        return np.zeros(0, dtype=float)
    values = []
    for state in states:
        for occupations in state["symmetries"].values():
            values.extend(occupations)
    return np.array(values, dtype=float)
