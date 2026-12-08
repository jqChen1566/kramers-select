"""Parse the LUCIAREL determinant-resolved CI printout and the DSC CI vector.

Reads the DIRAC output section produced by GASANAS_REL (ANACI) in the
KRMCSCF analysis step. Each printed term gives

    Coefficient of combination  N is  c
    alpha  u1( s1 ) u2( s2 ) ...
    beta   b1( s1 ) b2( s2 ) ...

where the alpha indices label unbarred spinors and the beta indices label
barred spinors. Index k in the alpha list and index k in the beta list form
one Kramers pair.

Also parses the KRCI_CVECS.x DSC file written by TODSC (Fortran unformatted
records: (length, -1) marker, (imzero, packed, -2) header, length doubles).
"""

import math
import re
import struct

import numpy as np


COEF_RE = re.compile(r"Coefficient of combination\s+(\d+) is\s+(\S+)")
ALPHA_RE = re.compile(r"^\s*alpha\s+(.*)$")
BETA_RE = re.compile(r"^\s*beta\s+(.*)$")
SPINOR_RE = re.compile(r"(\d+)\(\s*(-?\d+)\s*\)")
PROJ_RE = re.compile(r"Contrib\. Kramers proj\., real/im\s+(-?\d+)\s+(\d+)")


def parse_spinor_indices(line):
    """Parse the indices of an ``alpha``/``beta`` string.

    Two printouts occur in DIRAC outputs:

    - ANACI/GASANAS_REL: ``alpha   1( 1)   4( 1)   5( 1)`` (with the Kramers
      component in parentheses);
    - LUCIAREL determinant listing: ``alpha   1   3`` (plain integers).

    Indices are one-based in both cases.
    """
    labelled = [int(index) for index, _ in SPINOR_RE.findall(line)]
    if not labelled:
        # Linear-symmetry printout: ``1(  1g)``, ``5( -3u)`` — the spinor
        # index precedes the parenthesis, and the label inside carries the
        # MJ/parity (e.g. ``1g``, ``-3u``) rather than a bare integer.
        labelled = [int(m.group(1)) for m in re.finditer(r"(\d+)\(", line)]
    if labelled:
        return labelled
    plain = []
    for token in line.split():
        try:
            plain.append(int(token))
        except ValueError:
            continue
    return plain


def parse_ci_printout(path):
    """Return list of (projection, combo, coefficient, alpha idx, beta idx)."""
    terms = []
    projection = None
    combo = coef = None
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            match = PROJ_RE.search(line)
            if match:
                projection = int(match.group(1))
                continue
            match = COEF_RE.search(line)
            if match:
                combo = int(match.group(1))
                coef = float(match.group(2))
                continue
            match = ALPHA_RE.match(line)
            if match and coef is not None:
                alpha = parse_spinor_indices(match.group(1))
                terms.append([projection, combo, coef, alpha, None])
                continue
            match = BETA_RE.match(line)
            if match and terms and terms[-1][4] is None:
                beta = parse_spinor_indices(match.group(1))
                terms[-1][4] = beta
                combo = coef = None
    for term in terms:
        if term[4] is None:
            raise ValueError(f"incomplete term: {term}")
    return [tuple(term) for term in terms]


def parse_dsc_vector(path):
    """Parse a TODSC-written vector; return list of (active block length, floats)."""
    data = open(path, "rb").read()
    offset = 0
    blocks = []
    vector = []
    while offset + 16 <= len(data):
        record_len = struct.unpack("<i", data[offset : offset + 4])[0]
        length, label = struct.unpack("<ii", data[offset + 4 : offset + 12])
        if label != -1:
            raise ValueError(f"unexpected block label {label} at offset {offset}")
        if length < 0:
            break
        offset += 8 + record_len  # record: 4-byte markers + payload
        header_len = struct.unpack("<i", data[offset : offset + 4])[0]
        imzero, packed, _ = struct.unpack("<iii", data[offset + 4 : offset + 16])
        offset += 8 + header_len
        if imzero == 0 and length > 0:
            data_len = struct.unpack("<i", data[offset : offset + 4])[0]
            values = list(struct.unpack("<%dd" % length, data[offset + 4 : offset + 4 + 8 * length]))
            offset += 8 + data_len
            blocks.append((length, values))
            vector.extend(values)
        elif length > 0:
            blocks.append((length, [0.0] * length))
            vector.extend([0.0] * length)
    return vector, blocks


def determinants_from_terms(terms, n_pairs=8):
    """Map printed terms onto occupation tuples of a 16-spinor basis.

    Spinor ordering: index 0..n_pairs-1 unbarred (from alpha strings),
    index n_pairs..2*n_pairs-1 barred (from beta strings), Kramers pair k is
    (k, k + n_pairs).
    """
    determinants = {}
    duplicates = 0
    for projection, combo, coef, alpha, beta in terms:
        occupation = [0] * (2 * n_pairs)
        for index in alpha:
            if not 1 <= index <= n_pairs:
                raise ValueError(f"alpha index {index} outside 1..{n_pairs}")
            occupation[index - 1] = 1
        for index in beta:
            if not 1 <= index <= n_pairs:
                raise ValueError(f"beta index {index} outside 1..{n_pairs}")
            occupation[n_pairs + index - 1] = 1
        key = tuple(occupation)
        if key in determinants:
            duplicates += 1
            if abs(determinants[key] - coef) > 1e-9:
                raise ValueError(
                    f"duplicate determinant with different coefficients: {key}"
                )
        determinants[key] = coef
    return determinants, duplicates


def check_norm(determinants):
    return math.sqrt(sum(coef * coef for coef in determinants.values()))
