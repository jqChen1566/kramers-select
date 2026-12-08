"""Frontier-resolved coverage targets for linear-molecule active-space selection.

The sigma/pi family of a Kramers pair follows from 2*M_J: |2 M_J| = 1 for a
sigma pair and |2 M_J| = 3 for a pi pair (linear symmetry). Within each
family the frontier pairs are defined by energy and occupation:

    sigma_HOMO : highest-energy occupied sigma pair
    sigma_LUMO : lowest-energy unoccupied sigma pair
    pi_HOMO    : highest-energy occupied pi pair (degenerate: 2 pairs)
    pi_LUMO    : lowest-energy unoccupied pi pair (degenerate: 2 pairs)

The target set is expanded by the family degeneracy and passed to the same
coverage-aware score used by :func:`kramers_select.criteria.select_combined`.
"""

from __future__ import annotations

from .criteria import select_combined

SIGMA = "sigma"
PI = "pi"
TARGET_LABELS = ("sigma_HOMO", "sigma_LUMO", "pi_HOMO", "pi_LUMO")


def family_from_mj(mj2):
    """Return ``"sigma"`` or ``"pi"`` from the doubled M_J value."""
    value = abs(float(mj2))
    if abs(value - 1.0) < 1e-9:
        return SIGMA
    if abs(value - 3.0) < 1e-9:
        return PI
    raise ValueError(f"2*M_J = {mj2} is neither sigma (1) nor pi (3)")


def _occupied(record):
    return float(record["n"]) >= 0.5


def label_frontier(records):
    """Return a copy of *records* with frontier ``dominant_shell`` labels.

    Records must provide ``family`` (sigma/pi), ``energy`` (Hartree),
    ``n`` (per-spinor occupation) and the fields used by
    :func:`select_combined` (``s_pair``, ``delta_I``, ``soc_i``, ``soc_j``,
    ``j_weight``).
    """
    labelled = [dict(record) for record in records]
    for family in (SIGMA, PI):
        members = [record for record in labelled if record["family"] == family]
        if not members:
            continue
        occupied = [record for record in members if _occupied(record)]
        empty = [record for record in members if not _occupied(record)]
        if occupied:
            homo = max(occupied, key=lambda record: record["energy"])
            homo["dominant_shell"] = f"{family}_HOMO"
        if empty:
            lumo = min(empty, key=lambda record: record["energy"])
            lumo["dominant_shell"] = f"{family}_LUMO"
    for record in labelled:
        record.setdefault("dominant_shell", "none")
    return labelled


def select_frontier(records, max_pairs=6, weights=None):
    """Frontier-resolved coverage selection.

    The frontier labels are assigned by :func:`label_frontier`; the target
    list is ``["sigma_HOMO", "sigma_LUMO", "pi_HOMO", "pi_LUMO"]``. The
    coverage term force-includes the best record of each target and the
    remaining pairs are filled by score, which adds the degenerate pi
    partners.
    """
    labelled = label_frontier(records)
    if weights is None:
        weights = {"s_pair": 0.3, "delta_I": 0.4, "soc": 0.0, "j": 0.0, "coverage": 0.0}
    chosen, covered, score = select_combined(
        labelled, list(TARGET_LABELS), max_pairs, weights=weights
    )
    return chosen, covered, score
