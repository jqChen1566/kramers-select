"""D3: spinor-site versus Kramers-pair selection from exact RDMs.

For LaF, EuF and NdF the exact 1-/2-RDMs are rotated to the natural spinor
basis.  The single-spinor (site) quantities n_p, s_p = H(n_p) and the
spinor-spinor mutual information I_pq are compared with the Kramers-pair
criteria s_pp and I.  The site-RDM diagonality, the pair-level ranking and
the NdF k=5 selection difference are reported.
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np

SYSTEMS = {
    "LaF": {
        "npz": "data/laf_cas88_rdm.npz",
        "keys": ("rdm1", "rdm2"),
        "n_pairs": 8,
        "n_electrons": 8,
        "shells": None,
    },
    "EuF": {
        "npz": "data/euf_cas88_rdm.npz",
        "keys": ("rdm1", "rdm2"),
        "n_pairs": 8,
        "n_electrons": 8,
        "shells": None,
    },
    "NdF": {
        "npz": "data/ndf_om9_11pair_rdm.npz",
        "keys": ("rdm1_averaged", "rdm2_averaged"),
        "n_pairs": 11,
        "n_electrons": 5,
        "shells": ["Nd:s", "Nd:f", "Nd:f", "Nd:f", "Nd:p", "Nd:p", "Nd:f",
                   "Nd:d", "Nd:p", "Nd:d", "Nd:f"],
    },
}


def H(x):
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return float(-x * math.log(x) - (1.0 - x) * math.log(1.0 - x))


def entropy(values):
    values = np.asarray(values, dtype=float)
    values = values[values > 1e-14]
    if values.size == 0:
        return 0.0
    values = values / values.sum()
    return float(-np.sum(values * np.log(values)))


def pair_matrix(rdm1, rdm2, i, j):
    ni = float(rdm1[i, i].real)
    nj = float(rdm1[j, j].real)
    double = float(rdm2[j, i, j, i].real)
    matrix = np.zeros((4, 4))
    matrix[0, 0] = 1.0 - ni - nj + double
    matrix[1, 1] = ni - double
    matrix[2, 2] = nj - double
    matrix[3, 3] = double
    matrix[1, 2] = matrix[2, 1] = float(rdm1[i, j].real)
    return matrix




def swap1(rdm1, n_pairs):
    n = 2 * n_pairs
    out = np.zeros_like(rdm1)
    for p in range(n):
        for q in range(n):
            out[p, q] = rdm1[(p + n_pairs) % n, (q + n_pairs) % n]
    return out


def swap2(rdm2, n_pairs):
    n = 2 * n_pairs
    out = np.zeros_like(rdm2)
    for p in range(n):
        for q in range(n):
            for r in range(n):
                for s in range(n):
                    out[p, q, r, s] = rdm2[(p + n_pairs) % n, (q + n_pairs) % n,
                                            (r + n_pairs) % n, (s + n_pairs) % n]
    return out


def rotate(rdm1, rdm2, vectors):
    n = vectors.shape[0]
    r1 = vectors.T @ rdm1 @ vectors
    r2 = np.einsum("Pp,Qq,PQRS,Rr,Ss->pqrs", vectors, vectors, rdm2,
                   vectors, vectors, optimize=True)
    return r1, r2


def analyse(name, config):
    data = np.load(config["npz"])
    rdm1 = data[config["keys"][0]]
    rdm2 = data[config["keys"][1]]
    n_pairs = config["n_pairs"]
    rdm1 = 0.5 * (rdm1 + swap1(rdm1, n_pairs))
    rdm2 = 0.5 * (rdm2 + swap2(rdm2, n_pairs))
    n_spinors = 2 * n_pairs
    off_ci = float(np.max(np.abs(rdm1 - np.diag(np.diag(rdm1)))))
    values, vectors = np.linalg.eigh(rdm1)
    order = np.argsort(values)[::-1]
    values = values[order]
    vectors = vectors[:, order]
    r1n, r2n = rotate(rdm1, rdm2, vectors)
    off_nat = float(np.max(np.abs(r1n - np.diag(np.diag(r1n)))))
    s_site = np.array([H(n) for n in values])
    # spinor-spinor mutual information in the natural spinor basis
    n = n_spinors
    I_spinor = np.zeros((n, n))
    for p in range(n):
        for q in range(p + 1, n):
            matrix = pair_matrix(r1n, r2n, p, q)
            spq = entropy(np.linalg.eigvalsh(matrix))
            ipq = s_site[p] + s_site[q] - spq
            I_spinor[p, q] = I_spinor[q, p] = ipq
    # pair-level table: natural pairs (2k, 2k+1)
    pair_rows = []
    for k in range(n_pairs):
        i, j = 2 * k, 2 * k + 1
        matrix = pair_matrix(r1n, r2n, i, j)
        spp = entropy(np.linalg.eigvalsh(matrix))
        pair_I = s_site[i] + s_site[j] - spp
        site_sum = s_site[i] + s_site[j]
        pair_rows.append({
            "pair": k + 1,
            "n": float(values[i] + values[j]),
            "n_i": float(values[i]),
            "n_j": float(values[j]),
            "s_site_i": float(s_site[i]),
            "s_site_j": float(s_site[j]),
            "s_site_sum": float(site_sum),
            "s_pp": spp,
            "I_pair": float(pair_I),
            "shell": config["shells"][k] if config["shells"] else None,
            "gap_s_pp_minus_H_n2": float(spp - H(0.5 * (values[i] + values[j]))),
        })
    # rankings
    s_max = max(r["s_pp"] for r in pair_rows)
    i_max = max(r["I_pair"] for r in pair_rows)
    for r in pair_rows:
        r["score_pair"] = 0.3 * r["s_pp"] / s_max + 0.4 * r["I_pair"] / i_max
    rank_site = sorted(pair_rows, key=lambda r: -r["s_site_sum"])
    rank_pair = sorted(pair_rows, key=lambda r: -r["score_pair"])
    top5_site = sorted(r["pair"] for r in rank_site[:5])
    top5_pair = sorted(r["pair"] for r in rank_pair[:5])
    # site criterion as defined in the review: rank the 2k spinors by s_p and
    # close the set under Kramers pairing if the boundary splits a pair.
    spinor_order = np.argsort(s_site)[::-1]
    top10 = sorted(int(p) for p in spinor_order[:10])
    selected_pairs = sorted({p // 2 + 1 for p in top10})
    closure_added = []
    for pair in selected_pairs:
        for site in (2 * (pair - 1), 2 * (pair - 1) + 1):
            if site not in top10 and site not in closure_added:
                closure_added.append(site)
    closure_correction = {
        "applied": bool(closure_added),
        "added_spinors": sorted(closure_added),
        "cost_s_p": float(sum(s_site[p] for p in closure_added)),
    }
    site_top5_closure = selected_pairs
    # coverage-based pair selection (targets from the shells)
    selected = []
    if config["shells"]:
        for target in ("Nd:f", "Nd:s", "Nd:d"):
            candidates = [r for r in rank_pair if r["shell"] == target]
            if candidates:
                selected.append(candidates[0]["pair"])
        for r in rank_pair:
            if len(selected) >= 5:
                break
            if r["pair"] not in selected:
                selected.append(r["pair"])
    # correlation between the site-sum and pair-score rankings
    site_order = [r["pair"] for r in rank_site]
    pair_order = [r["pair"] for r in rank_pair]
    # Spearman via rank difference
    rank_of = {p: k for k, p in enumerate(pair_order)}
    d2 = sum((k - rank_of[p]) ** 2 for k, p in enumerate(site_order))
    spearman = 1.0 - 6.0 * d2 / (n_pairs * (n_pairs ** 2 - 1))
    # s_pp alone versus the combined score: s_pp ranks mean-field pairs high,
    # so this correlation is expected to be negative.
    rank_spp = sorted(pair_rows, key=lambda r: -r["s_pp"])
    spp_order = [r["pair"] for r in rank_spp]
    d2_spp = sum((k - rank_of[p]) ** 2 for k, p in enumerate(spp_order))
    spearman_spp = 1.0 - 6.0 * d2_spp / (n_pairs * (n_pairs ** 2 - 1))
    return {
        "system": name,
        "n_pairs": n_pairs,
        "n_spinors": n_spinors,
        "offdiag_ci": off_ci,
        "offdiag_natural": off_nat,
        "natural_occupations": values.tolist(),
        "s_site": s_site.tolist(),
        "s_site_range": [float(np.min(s_site)), float(np.max(s_site))],
        "max_spinor_I": float(np.max(I_spinor)),
        "mean_spinor_I": float(np.mean(I_spinor[np.triu_indices(n, 1)])),
        "pairs": pair_rows,
        "top10_spinors": top10,
        "top5_site": top5_site,
        "site_top5_closure": site_top5_closure,
        "closure_correction": closure_correction,
        "top5_pair_score": top5_pair,
        "pair_selection_coverage": sorted(selected),
        "spearman_site_vs_pair": float(spearman),
        "spearman_spp_vs_pair": float(spearman_spp),
        "min_s_pp_minus_H_n2": float(min(r["gap_s_pp_minus_H_n2"] for r in pair_rows)),
        "min_pair_I": float(min(r["I_pair"] for r in pair_rows)),
        "max_pair_I": float(max(r["I_pair"] for r in pair_rows)),
        "ln2": float(math.log(2.0)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).parent / "data")
    parser.add_argument("--json", type=Path, default=None)
    args = parser.parse_args()
    result = {}
    for name, config in SYSTEMS.items():
        path = args.data / Path(config["npz"]).name
        if not path.exists():
            print(f"skip {name}: {path} not found (see README for the RDM input)")
            continue
        config = dict(config, npz=str(path))
        result[name] = analyse(name, config)
        r = result[name]
        print(f"== {name}: offdiag CI {r['offdiag_ci']:.3e}, natural {r['offdiag_natural']:.2e}")
        print(f"   top10 spinors {r['top10_spinors']} -> site top5 {r['site_top5_closure']} "
              f"(closure {r['closure_correction']})")
        print(f"   pair score {r['top5_pair_score']}  coverage {r['pair_selection_coverage']}")
        print(f"   Spearman site-vs-pair {r['spearman_site_vs_pair']:+.3f}; "
              f"s_pp-vs-pair {r['spearman_spp_vs_pair']:+.3f}; "
              f"min(s_pp-H(n/2)) {r['min_s_pp_minus_H_n2']:.2e}; "
              f"I range {r['min_pair_I']:.2e}..{r['max_pair_I']:.4f}; "
              f"s_p range {r['s_site_range'][0]:.4f}..{r['s_site_range'][1]:.4f}")
        for row in r["pairs"]:
            print(f"   pair {row['pair']:2d} {str(row['shell']):>5} n={row['n']:.6f} s_site_sum={row['s_site_sum']:.4f} s_pp={row['s_pp']:.6f} I={row['I_pair']:.6f} gap={row['gap_s_pp_minus_H_n2']:+.2e}")
    if args.json is not None:
        args.json.write_text(json.dumps(result, indent=1), encoding="utf-8")
        print("wrote", args.json)


if __name__ == "__main__":
    main()
