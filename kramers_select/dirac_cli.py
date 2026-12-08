import argparse
import json
from pathlib import Path

import numpy as np

from .dirac_ci import check_norm, determinants_from_terms, parse_ci_printout
from .dirac_rdm import (
    pair_criteria,
    rdm1_from_determinants,
    rdm2_from_determinants,
    validate,
)


def run(ci_printout, n_pairs, n_electrons, json_path=None, skip_rdm2=False):
    terms = parse_ci_printout(ci_printout)
    determinants, duplicates = determinants_from_terms(terms, n_pairs)
    n_spinors = 2 * n_pairs

    rdm1 = rdm1_from_determinants(determinants, n_spinors)
    checks = {
        "printed_terms": len(terms),
        "determinant_count": len(determinants),
        "duplicates": duplicates,
        "norm": check_norm(determinants),
    }

    rdm2 = None
    if not skip_rdm2:
        rdm2 = rdm2_from_determinants(determinants, n_spinors)
        checks.update(validate(determinants, rdm1, rdm2, n_spinors, n_electrons))

    occupations = np.linalg.eigvalsh(rdm1)[::-1]
    pairs = []
    for k in range(n_pairs):
        i, j = k, k + n_pairs
        record = pair_criteria(determinants, rdm1, i, j)
        record.update({"pair": k + 1, "spinors": [i + 1, j + 1]})
        pairs.append(record)

    summary = {
        "ci_printout": str(ci_printout),
        "n_pairs": n_pairs,
        "n_electrons": n_electrons,
        "checks": checks,
        "natural_occupations": [float(value) for value in occupations],
        "max_kramers_splitting": float(
            max(abs(occupations[2 * k] - occupations[2 * k + 1]) for k in range(n_pairs))
        ),
        "pairs": pairs,
    }

    if json_path:
        Path(json_path).write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(json.dumps({
        "determinants": len(determinants),
        "norm": checks["norm"],
        "max_kramers_splitting": summary["max_kramers_splitting"],
        "pairs": len(pairs),
    }, indent=2))
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ci-printout", required=True)
    parser.add_argument("--n-pairs", type=int, required=True)
    parser.add_argument("--n-electrons", type=int, required=True)
    parser.add_argument("--json", default=None)
    parser.add_argument("--skip-rdm2", action="store_true")
    args = parser.parse_args()
    run(args.ci_printout, args.n_pairs, args.n_electrons, args.json, args.skip_rdm2)


if __name__ == "__main__":
    main()
