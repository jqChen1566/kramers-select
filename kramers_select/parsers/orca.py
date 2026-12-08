import re

import numpy as np


_ACTIVE_RE = re.compile(r"Active\s+(\d+)\s*-\s*(\d+)\s*\(\s*(\d+)\s+orbitals\)")
_ACTIVE_ELECTRONS_RE = re.compile(r"Number of active electrons\s+\.\.\.\s+(\d+)")
_BLOCK_RE = re.compile(r"CAS-SCF STATES FOR BLOCK\s+(\d+)\s+MULT=\s*(\d+)\s+NROOTS=\s*(\d+)")
_ROOT_RE = re.compile(r"^ROOT\s+(\d+):\s+E=\s*([-+0-9.Ee]+)")
_DET_RE = re.compile(r"^\s*\[([0-9ud]+)\]\s+([-+0-9.Ee]+)\s*$")
_STATE_RE = re.compile(r"^\s*STATE\s+(\d+):\s+([-+0-9.Ee]+)")
_SOC_COMP_RE = re.compile(
    r"^\s*([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s*:\s*(\d+)\s+(\d+)\s+(\d+)\s+(-?\d+)\s*$"
)
_COL_RE = re.compile(r"^\s*(?:\d+\s*)+$")
_FLOAT_RE = re.compile(r"[-+]?\d*\.\d+(?:[Ee][-+]?\d+)?|[-+]?\d+\.\d*")
_SHELL_RE = re.compile(r"^\s*(\d+)\s+([A-Za-z]{1,2})\s+(\S+)\s+(.*)$")


def _floats(line):
    return [float(x) for x in _FLOAT_RE.findall(line)]


def _parse_soc_matrix(lines, start):
    entries = {"real": {}, "imag": {}}
    mode = None
    columns = []
    max_index = -1
    i = start
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()
        if stripped.startswith("Real part"):
            mode = "real"
            i += 1
            continue
        if stripped.startswith("Image part"):
            mode = "imag"
            i += 1
            continue
        if mode is None:
            i += 1
            continue
        if stripped == "":
            if mode == "imag" and entries["imag"]:
                break
            i += 1
            continue
        if _COL_RE.match(line):
            columns = [int(x) for x in line.split()]
            i += 1
            continue
        match_row = re.match(r"^\s*(\d+)\s+(.*)$", line)
        if match_row and columns:
            row_index = int(match_row.group(1))
            values = _floats(match_row.group(2))
            if len(values) == len(columns):
                for column, value in zip(columns, values):
                    entries[mode][(row_index, column)] = value
                max_index = max(max_index, row_index, max(columns))
            i += 1
            continue
        i += 1
    size = max_index + 1
    real = np.zeros((size, size), dtype=float)
    imag = np.zeros((size, size), dtype=float)
    for (row, column), value in entries["real"].items():
        real[row, column] = value
    for (row, column), value in entries["imag"].items():
        imag[row, column] = value
    return real, imag, i


def _parse_soc_vectors(lines, start):
    vectors = []
    i = start
    current = None
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()
        if stripped.startswith("2ND ORDER SOC") or stripped.startswith("EFFECTIVE HAMILTONIAN"):
            break
        if stripped.startswith("***"):
            if vectors:
                break
        match_state = _STATE_RE.match(line)
        if match_state:
            current = {
                "state": int(match_state.group(1)),
                "energy_cm": float(match_state.group(2)),
                "components": [],
            }
            vectors.append(current)
            i += 1
            continue
        match_comp = _SOC_COMP_RE.match(line)
        if match_comp and current is not None:
            weight, real, imag, block, root, spin, ms = match_comp.groups()
            current["components"].append(
                {
                    "weight": float(weight),
                    "real": float(real),
                    "imag": float(imag),
                    "block": int(block),
                    "root": int(root),
                    "spin": int(spin),
                    "ms": int(ms),
                }
            )
        i += 1
    return vectors, i


def _parse_determinants(lines, start):
    dets = {}
    roots = {}
    i = start
    current_root = None
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()
        match_root = _ROOT_RE.match(line)
        if match_root:
            current_root = int(match_root.group(1))
            roots[current_root] = {"energy": float(match_root.group(2)), "det": {}}
            i += 1
            continue
        match_det = _DET_RE.match(line)
        if match_det and current_root is not None:
            roots[current_root]["det"][match_det.group(1)] = float(match_det.group(2))
            i += 1
            continue
        if stripped.startswith("CAS-SCF STATES FOR BLOCK") or stripped.startswith("---"):
            if roots:
                break
        i += 1
    return roots, i


def _parse_loewdin(lines, start):
    loewdin = {}
    i = start
    while i < len(lines):
        while i < len(lines) and lines[i].strip() == "":
            i += 1
        if i >= len(lines):
            break
        line = lines[i]
        if not _COL_RE.match(line):
            if any(
                marker in line
                for marker in (
                    "ENERGY COMPONENTS",
                    "MULLIKEN",
                    "ATOMIC CHARGES",
                    "ATOMIC ORBITAL",
                    "TOTAL SCF",
                    "ORCA TERMINATED",
                    "LOEWDIN ORBITAL",
                )
            ):
                break
            i += 1
            continue
        cols = [int(x) for x in line.split()]
        if len(cols) < 1:
            i += 1
            continue
        if i + 2 >= len(lines):
            break
        energies = _floats(lines[i + 1])
        occupations = _floats(lines[i + 2])
        if len(energies) != len(cols) or len(occupations) != len(cols):
            i += 1
            continue
        for col, energy, occupation in zip(cols, energies, occupations):
            loewdin[col] = {
                "energy": energy,
                "occupation": occupation,
                "shells": {},
            }
        j = i + 3
        if j < len(lines) and lines[j].strip().startswith("---"):
            j += 1
        while j < len(lines):
            shell_line = lines[j]
            if shell_line.strip() == "" or shell_line.strip().startswith("---"):
                break
            match_shell = _SHELL_RE.match(shell_line)
            if not match_shell:
                break
            atom = int(match_shell.group(1))
            element = match_shell.group(2)
            shell = match_shell.group(3)
            values = _floats(match_shell.group(4))
            if len(values) < len(cols):
                break
            label = f"{atom}:{element}:{shell}"
            for col, value in zip(cols, values[-len(cols):]):
                loewdin[col]["shells"][label] = value
            j += 1
        i = j
    return loewdin, i


def parse_orca_output(path):
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        lines = handle.readlines()

    active_range = None
    active_electrons = None
    for line in lines:
        match = _ACTIVE_RE.search(line)
        if match:
            active_range = (int(match.group(1)), int(match.group(2)))
        match_electrons = _ACTIVE_ELECTRONS_RE.search(line)
        if match_electrons:
            active_electrons = int(match_electrons.group(1))
        if active_range is not None and active_electrons is not None:
            break
    if active_range is None:
        raise ValueError("active orbital range not found")
    if active_electrons is None:
        raise ValueError("active electron count not found")

    blocks = {}
    current_block = None
    current_mult = None
    current_nroots = None
    soc_vectors = []
    soc_real = np.zeros((0, 0))
    soc_imag = np.zeros((0, 0))
    loewdin = {}

    i = 0
    while i < len(lines):
        line = lines[i]
        match_block = _BLOCK_RE.search(line)
        if match_block:
            current_block = int(match_block.group(1))
            current_mult = int(match_block.group(2))
            current_nroots = int(match_block.group(3))
            blocks[current_block] = {
                "block": current_block,
                "mult": current_mult,
                "nroots": current_nroots,
                "roots": {},
            }
            i += 1
            continue
        if "Spin-Determinant CI Printing" in line:
            roots, i = _parse_determinants(lines, i + 1)
            if current_block is not None:
                blocks[current_block]["roots"].update(roots)
            continue
        if "SOC MATRIX (A.U.)" in line:
            soc_real, soc_imag, i = _parse_soc_matrix(lines, i + 1)
            continue
        if line.strip() == "Eigenvectors:" and soc_real.size and not soc_vectors:
            soc_vectors, i = _parse_soc_vectors(lines, i + 1)
            continue
        if "LOEWDIN ORBITAL-COMPOSITIONS" in line:
            loewdin, i = _parse_loewdin(lines, i + 1)
            continue
        i += 1

    if not blocks:
        raise ValueError("no CASSCF state blocks found")
    if not soc_vectors:
        raise ValueError("no SOC eigenvectors found")

    return {
        "active_range": active_range,
        "active_electrons": active_electrons,
        "active_orbitals": list(range(active_range[0], active_range[1] + 1)),
        "blocks": blocks,
        "soc_vectors": soc_vectors,
        "soc_matrix_real": soc_real,
        "soc_matrix_imag": soc_imag,
        "loewdin": loewdin,
    }
