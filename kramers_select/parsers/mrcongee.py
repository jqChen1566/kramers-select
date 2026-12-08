import struct

import numpy as np

try:
    from scipy.io import FortranFile
except ImportError as exc:  # optional dependency
    raise ImportError(
        "kramers_select.parsers.mrcongee requires scipy; install it with "
        "'pip install kramers-select[scipy]'"
    ) from exc


def _bytes(handle):
    return handle.read_record(np.uint8).tobytes()


def parse_mrcongee(path):
    handle = FortranFile(path, "r")
    first = _bytes(handle)
    (
        number_of_transformed_spinors,
        breit_included,
        core_energy,
        number_of_fermion_irreps,
        nz,
        spinfree,
        norbt,
        total_energy,
    ) = struct.unpack("<ii diiii d".replace(" ", ""), first[:40])
    nspc = struct.unpack("<6i", first[40:64])
    ncore2 = struct.unpack("<i", first[64:68])[0]

    second = _bytes(handle)
    number_of_irreps = struct.unpack("<i", second[:4])[0]
    names = []
    for index in range(number_of_irreps):
        start = 4 + 14 * index
        names.append(second[start : start + 14].decode("ascii", "replace").strip())
    offset = 4 + 14 * number_of_irreps
    count = number_of_irreps + 5 * number_of_fermion_irreps
    values = list(struct.unpack("<" + "i" * count, second[offset : offset + 4 * count]))
    nael = values[:number_of_irreps]
    cursor = number_of_irreps
    nstr = values[cursor : cursor + number_of_fermion_irreps]
    cursor += number_of_fermion_irreps
    nspc0 = values[cursor : cursor + number_of_fermion_irreps]
    cursor += number_of_fermion_irreps
    nspc1 = values[cursor : cursor + number_of_fermion_irreps]
    cursor += number_of_fermion_irreps
    nspc2 = values[cursor : cursor + number_of_fermion_irreps]
    cursor += number_of_fermion_irreps
    deleted = values[cursor : cursor + number_of_fermion_irreps]

    third = _bytes(handle)
    number_of_abelian_irreps = struct.unpack("<i", third[:4])[0]
    abelian_names = []
    for index in range(2 * number_of_abelian_irreps):
        start = 4 + 4 * index
        abelian_names.append(third[start : start + 4].decode("ascii", "replace").strip())

    fourth = _bytes(handle)
    table_size = 2 * number_of_abelian_irreps
    multiplication_table = np.frombuffer(
        fourth[: table_size * table_size * 4], dtype="<i4"
    ).reshape(table_size, table_size)

    fifth = _bytes(handle)
    n_spinors = number_of_transformed_spinors
    spinor = np.frombuffer(
        fifth[: n_spinors * 16],
        dtype=[("irrep", "<i4"), ("abelian_irrep", "<i4"), ("energy", "<f8")],
    )
    tail_offset = n_spinors * 16
    ibspi = np.frombuffer(
        fifth[tail_offset : tail_offset + 4 * n_spinors], dtype="<i4"
    )
    tail_offset += 4 * n_spinors
    norb = np.frombuffer(
        fifth[tail_offset : tail_offset + 4 * number_of_fermion_irreps], dtype="<i4"
    )
    tail_offset += 4 * number_of_fermion_irreps
    nbsymrp = struct.unpack("<i", fifth[tail_offset : tail_offset + 4])[0]

    return {
        "number_of_transformed_spinors": int(number_of_transformed_spinors),
        "breit_included": bool(breit_included),
        "core_energy": float(core_energy),
        "number_of_fermion_irreps": int(number_of_fermion_irreps),
        "nz": int(nz),
        "spinfree": bool(spinfree),
        "norbt": int(norbt),
        "total_energy": float(total_energy),
        "nspc": nspc,
        "ncore2": int(ncore2),
        "number_of_irreps": int(number_of_irreps),
        "representation_names": names,
        "nael": nael,
        "nstr": nstr,
        "nspc0": nspc0,
        "nspc1": nspc1,
        "nspc2": nspc2,
        "deleted": deleted,
        "number_of_abelian_irreps": int(number_of_abelian_irreps),
        "abelian_names": abelian_names,
        "multiplication_table": multiplication_table,
        "spinor": spinor,
        "ibspi": ibspi,
        "norb": norb,
        "nbsymrp": int(nbsymrp),
    }


def kramers_pairs_from_blocks(info):
    pairs = []
    cursor = 0
    for fermion_irrep in range(info["number_of_fermion_irreps"]):
        count = info["nstr"][fermion_irrep]
        first_block = list(range(cursor + 1, cursor + count + 1))
        second_block = list(range(cursor + count + 1, cursor + 2 * count + 1))
        for left, right in zip(first_block, second_block):
            pairs.append((left, right))
        cursor += 2 * count
    return pairs
