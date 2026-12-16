"""P0.1: analytic decomposition of the doublet-averaged intra-pair mutual information.

Conventions:
  pair density in {|00>, |10>, |01>, |11>}:
    p00 = 1 - 2q + P, p10 = p01 = q - P, p11 = P,
  q = n/2 = (n_i+n_j)/2, P = <n_i n_j>.
  s_pp = H_4(p00, p10, p01, p11)
  I_avg = 2 H(q) - s_pp.
  Single-component strictly singly occupied pair: rho_+ = diag(0,1,0,0),
  after T average rho_bar = diag(0,1/2,1/2,0): s_pp = I = ln 2.
"""
import json
import math
from pathlib import Path

import numpy as np

LN2 = math.log(2.0)


def h2(x: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log(x) - (1.0 - x) * math.log(1.0 - x)


def h_probs(probs) -> float:
    return -sum(p * math.log(p) for p in probs if p > 1e-15)


def pair_probs(q: float, P: float):
    return (1.0 - 2.0 * q + P, q - P, q - P, P)


def I_avg(q: float, P: float) -> float:
    return 2.0 * h2(q) - h_probs(pair_probs(q, P))


def P_sym_reference(q: float) -> float:
    """Boundary reference with only single occupation (q<=1/2) or single holes (q>=1/2)."""
    return 0.0 if q <= 0.5 else 2.0 * q - 1.0


def I_sym(q: float) -> float:
    """Analytic Kramers-mixing symmetry part at fixed marginal q.

    q <= 1/2: P_ref = 0, rho = diag(1-2q, q, q, 0):
        I_sym = 2 H(q) - [-(1-2q)ln(1-2q) - 2q ln q]
              = (1-2q) ln(1-2q) - 2(1-q) ln(1-q).
    q >= 1/2: particle-hole symmetric reference P_ref = 2q-1,
        rho = diag(0, 1-q, 1-q, 2q-1):
        I_sym = (2q-1) ln(2q-1) - 2q ln q.
    At q=1/2 both branches give ln 2.
    """
    if q <= 0.5:
        x = 1.0 - 2.0 * q
        t1 = x * math.log(x) if x > 0 else 0.0
        t2 = -2.0 * (1.0 - q) * math.log(1.0 - q) if q < 1.0 else 0.0
        return t1 + t2
    x = 2.0 * q - 1.0
    t1 = x * math.log(x) if x > 0 else 0.0
    t2 = -2.0 * q * math.log(q) if q > 0 else 0.0
    return t1 + t2


def decomposition(q: float, P: float):
    sym = I_sym(q)
    avg = I_avg(q, P)
    return {
        "q": q,
        "n": 2.0 * q,
        "P": P,
        "s_pp": h_probs(pair_probs(q, P)),
        "I_avg": avg,
        "I_sym": sym,
        "I_corr": avg - sym,
    }


def single_determinant_check():
    """Exact Slater-determinant RDM check for an open-shell Kramers doublet.

    Determinant with 2 Kramers pairs (4 spinors): pair 1 doubly occupied, pair 2
    singly occupied (spinor 3 occupied, 4 empty).  Build 1-/2-RDMs directly from
    the determinant, apply T (swap 3<->4 and pair index mapping), average.
    """
    n_pairs = 2
    n_spinors = 4
    occ = [0, 1, 2]  # pairing (0,2) and (1,3): pair 1 both (0,2), pair 2 spinor 1 only
    rdm1 = np.zeros((n_spinors, n_spinors))
    for i in occ:
        rdm1[i, i] = 1.0
    # Gamma_{pq,rs} = <a+_p a+_q a_s a_r>
    rdm2 = np.zeros((n_spinors,) * 4)
    for i in occ:
        for j in occ:
            if i != j:
                rdm2[i, j, i, j] = 1.0
    # time reversal maps pair 1->1, pair 2 spinor 3<->4 (0-based 2<->3)
    swap = [2, 3, 0, 1]
    rdm1_t = np.zeros_like(rdm1)
    rdm2_t = np.zeros_like(rdm2)
    for p in range(n_spinors):
        for q in range(n_spinors):
            rdm1_t[p, q] = rdm1[swap[p], swap[q]]
    for p in range(n_spinors):
        for q in range(n_spinors):
            for r in range(n_spinors):
                for s in range(n_spinors):
                    rdm2_t[p, q, r, s] = rdm2[swap[p], swap[q], swap[r], swap[s]]
    rdm1_bar = 0.5 * (rdm1 + rdm1_t)
    rdm2_bar = 0.5 * (rdm2 + rdm2_t)

    def pair_stats(r1, r2, k):
        i, j = k, k + n_pairs
        ni, nj = r1[i, i].real, r1[j, j].real
        P = r2[i, j, i, j].real
        if abs(r1[i, j]) > 1e-12:
            # diagonalize 2x2 pair density if off-diagonal
            pass
        s = h_probs((1.0 - ni - nj + P, ni - P, nj - P, P))
        info = h2(ni) + h2(nj) - s
        return {"n_i": ni, "n_j": nj, "P": P, "s_pp": s, "I": info}

    return {
        "single_component": {
            "pair1_closed": pair_stats(rdm1, rdm2, 0),
            "pair2_open": pair_stats(rdm1, rdm2, 1),
        },
        "doublet_averaged": {
            "pair1_closed": pair_stats(rdm1_bar, rdm2_bar, 0),
            "pair2_open": pair_stats(rdm1_bar, rdm2_bar, 1),
        },
        "norm": float(np.trace(rdm1)),
    }


def analyze_npz(path: str, n_pairs: int, average_key=None):
    d = np.load(path)
    r1 = d["rdm1_averaged"] if average_key and "rdm1_averaged" in d.files else d["rdm1"]
    r2 = d["rdm2_averaged"] if average_key and "rdm2_averaged" in d.files else d["rdm2"]
    if "natural_pairs" in d.files:
        U = d["natural_pairs"]
    elif "natural_rotation" in d.files:
        U = d["natural_rotation"]
    else:
        D = np.zeros((n_pairs, n_pairs))
        for a in range(n_pairs):
            for b in range(n_pairs):
                D[a, b] = r1[a, b].real + r1[a + n_pairs, b + n_pairs].real
        w, U = np.linalg.eigh(D)
        U = U[:, np.argsort(w)[::-1]]
    C = np.zeros((2 * n_pairs, 2 * n_pairs))
    C[:n_pairs, :n_pairs] = U.T
    C[n_pairs:, n_pairs:] = U.T
    r1n = C @ r1 @ C.T
    r2n = np.einsum("pP,qQ,PQRS,rR,sS->pqrs", C, C, r2, C, C, optimize=True)
    rows = []
    for k in range(n_pairs):
        i, j = k, k + n_pairs
        ni, nj = float(r1n[i, i].real), float(r1n[j, j].real)
        P = float(r2n[i, j, i, j].real)
        q = 0.5 * (ni + nj)
        d = decomposition(q, P)
        # use actual s_pp from matrix diagonal probabilities
        d.update({"pair": k + 1, "n_i": ni, "n_j": nj})
        rows.append(d)
    return rows


def main():
    out = {
        "ln2": LN2,
        "single_determinant_check": single_determinant_check(),
        "analytic_values": {
            "q=0.5,P=0": decomposition(0.5, 0.0),
            "q=0.5,P=0.25_product": decomposition(0.5, 0.25),
            "q=0.5,P=0.5_seniority": decomposition(0.5, 0.5),
            "q=0.3,P=0": decomposition(0.3, 0.0),
            "q=0.3,P=0.09_product": decomposition(0.3, 0.09),
            "q=0.3,P=0.3_seniority": decomposition(0.3, 0.3),
        },
        "systems": {},
    }
    specs = [
        ("NdF_ECP_11p_Omega9_2_common", "repo/kramers-select/data/raw/ndf_om9_11from8p_rdm.npz", 11, "avg"),
        ("EuF_8p", "work/p23/euf_rdm.npz", 8, None),
        ("LaF_8p", "work/p01/laf_aoc_rdm.npz", 8, None),
    ]
    for name, path, n_pairs, avg in specs:
        if not Path(path).exists():
            out["systems"][name] = {"error": f"missing {path}"}
            continue
        rows = analyze_npz(path, n_pairs, average_key=avg)
        out["systems"][name] = rows
        print(f"\n== {name}")
        for r in rows:
            print(
                f"pair {r['pair']:2d} n={r['n']:.4f} P={r['P']:.6f} "
                f"I={r['I_avg']:.6f} I_sym={r['I_sym']:.6f} I_corr={r['I_corr']:.6f}"
            )
    # CeF3 canonical values from M141 (10-pair and 8-pair 4f pair)
    # only I and n are available for 8p; 10p has P=2.9e-5 and s_pp=0.693494.
    cef3 = []
    for label, n, P, s_pp, I in [
        ("CeF3_8p_4f", 0.998033, None, 0.708836, 0.677454),
        ("CeF3_10p_4f", 1.000027, 2.9e-5, 0.693494, 0.692800),
    ]:
        q = 0.5 * n
        rec = {
            "pair": label,
            "n": n,
            "q": q,
            "P": P,
            "s_pp": s_pp,
            "I_avg": I,
            "I_sym": I_sym(q),
            "I_corr": I - I_sym(q),
            "note": "P for 8p not tabulated in M141; q>1/2 uses hole-symmetric branch",
        }
        cef3.append(rec)
    out["systems"]["CeF3_canonical"] = cef3
    print("\n== CeF3 canonical")
    for r in cef3:
        print(r)

    Path("work/recalc_ai1/ln2_decomposition.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8"
    )
    print("\nwrote work/recalc_ai1/ln2_decomposition.json")


if __name__ == "__main__":
    main()
