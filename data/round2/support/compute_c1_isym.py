import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "work" / "m159"))


def H(x):
    x = float(x)
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log(x) - (1.0 - x) * math.log(1.0 - x)


def entropy_vals(vals):
    vals = np.asarray(vals, dtype=float)
    vals = vals[vals > 1e-15]
    if vals.size == 0:
        return 0.0
    vals = vals / vals.sum()
    return float(-np.sum(vals * np.log(vals)))


def pair_matrix_from_rdm(r1, r2, i, j):
    ni = float(r1[i, i].real)
    nj = float(r1[j, j].real)
    P = float(r2[i, j, i, j].real)
    m = np.zeros((4, 4))
    m[0, 0] = 1.0 - ni - nj + P
    m[1, 1] = ni - P
    m[2, 2] = nj - P
    m[3, 3] = P
    m[1, 2] = m[2, 1] = float(r1[i, j].real)
    return m


def swap1(r1, npairs):
    n = 2 * npairs
    idx = [(p + npairs) % n for p in range(n)]
    return r1[np.ix_(idx, idx)]


def swap2(r2, npairs):
    n = 2 * npairs
    idx = np.array([(p + npairs) % n for p in range(n)])
    return r2[np.ix_(idx, idx, idx, idx)]


def rotate_rdm(r1, r2, U, npairs):
    C = np.zeros((2 * npairs, 2 * npairs))
    C[:npairs, :npairs] = U.T
    C[npairs:, npairs:] = U.T
    r1n = C @ r1 @ C.T
    r2n = np.einsum("pP,qQ,PQRS,rR,sS->pqrs", C, C, r2, C, C, optimize=True)
    return r1n, r2n


def spinor_analysis_from_rdm(r1n, r2n, npairs):
    n = 2 * npairs
    occ = np.array([float(r1n[p, p].real) for p in range(n)])
    s_site = np.array([H(x) for x in occ])
    I_spinor = np.zeros((n, n))
    for p in range(n):
        for q in range(p + 1, n):
            m = pair_matrix_from_rdm(r1n, r2n, p, q)
            spq = entropy_vals(np.linalg.eigvalsh(m))
            ipq = s_site[p] + s_site[q] - spq
            I_spinor[p, q] = I_spinor[q, p] = ipq
    offdiag1 = float(np.max(np.abs(r1n - np.diag(np.diag(r1n)))))
    pair_rows = []
    for k in range(npairs):
        i, j = k, k + npairs
        m = pair_matrix_from_rdm(r1n, r2n, i, j)
        spp = entropy_vals(np.linalg.eigvalsh(m))
        pair_rows.append({
            "pair": k + 1,
            "n_i": float(occ[i]),
            "n_j": float(occ[j]),
            "n": float(occ[i] + occ[j]),
            "s_site_i": float(s_site[i]),
            "s_site_j": float(s_site[j]),
            "s_site_sum": float(s_site[i] + s_site[j]),
            "s_pair": float(spp),
            "I_pair": float(s_site[i] + s_site[j] - spp),
        })
    # spinor top-10 closure
    order = np.argsort(s_site)[::-1]
    top10 = sorted(int(x) for x in order[:10])
    pair_closure = sorted({x // 2 + 1 for x in top10})
    # ranking by pair s_site sum and pair I_pair
    by_sum = sorted(pair_rows, key=lambda r: -r["s_site_sum"])
    by_I = sorted(pair_rows, key=lambda r: -r["I_pair"])
    return {
        "n_pairs": npairs,
        "n_spinors": n,
        "offdiag_natural_rdm1": offdiag1,
        "max_spinor_I": float(np.max(I_spinor)),
        "mean_spinor_I": float(np.mean(I_spinor[np.triu_indices(n, 1)])),
        "top10_spinors": top10,
        "top5_pair_by_site_sum": sorted(r["pair"] for r in by_sum[:5]),
        "top5_pair_by_I": sorted(r["pair"] for r in by_I[:5]),
        "top5_closure": pair_closure,
        "s_site_range": [float(np.min(s_site)), float(np.max(s_site))],
        "pairs": pair_rows,
    }


def load_d3():
    d = json.load(open(ROOT / "work/m159/d3_spinor_site.json"))
    out = {}
    for name in ("LaF", "EuF", "NdF"):
        r = d[name]
        out[name] = {
            "source": "work/m159/d3_spinor_site.json (exact RDM)",
            "n_pairs": r["n_pairs"],
            "n_spinors": r["n_spinors"],
            "offdiag_natural_rdm1": r["offdiag_natural"],
            "max_spinor_I": r["max_spinor_I"],
            "mean_spinor_I": r["mean_spinor_I"],
            "top10_spinors": r["top10_spinors"],
            "top5_pair_by_site_sum": r["top5_site"],
            "top5_pair_by_I": r["top5_pair_score"],
            "top5_closure": r["site_top5_closure"],
            "s_site_range": r["s_site_range"],
            "spearman_site_vs_pair": r.get("spearman_site_vs_pair"),
            "pairs": r["pairs"],
        }
    return out


def cef3_from_npz(path, npairs, label):
    d = np.load(path)
    r1 = d["rdm1"].astype(complex)
    r2 = d["rdm2"].astype(complex)
    r1a = 0.5 * (r1 + swap1(r1, npairs))
    r2a = 0.5 * (r2 + swap2(r2, npairs))
    # pair-density eigenvectors
    D = np.zeros((npairs, npairs), dtype=complex)
    for k in range(npairs):
        for l in range(npairs):
            D[k, l] = r1a[k, l] + r1a[k + npairs, l + npairs]
    ev, U = np.linalg.eigh(D)
    order = np.argsort(ev)[::-1]
    ev = ev[order]
    U = U[:, order]
    r1n, r2n = rotate_rdm(r1a, r2a, U, npairs)
    res = spinor_analysis_from_rdm(r1n, r2n, npairs)
    res["label"] = label
    res["source"] = str(Path(path).relative_to(ROOT))
    res["natural_pair_occupations"] = [float(x) for x in ev.real]
    return res


def isym(q):
    if q <= 0.5:
        x = 1.0 - 2.0 * q
        t1 = x * math.log(x) if x > 0 else 0.0
        t2 = -2.0 * (1.0 - q) * math.log(1.0 - q) if q < 1.0 else 0.0
        return t1 + t2
    x = 2.0 * q - 1.0
    t1 = x * math.log(x) if x > 0 else 0.0
    t2 = -2.0 * q * math.log(q) if q > 0 else 0.0
    return t1 + t2


def decomposition_rows(q, Iavg, s_pp=None):
    sym = isym(q)
    return {"q": q, "I_avg": Iavg, "I_sym": sym, "I_corr": Iavg - sym}


def main():
    outdir = ROOT / "work/round2_support"
    # C1: LaF/EuF/NdF from existing exact-RDM D3; CeF3 from full RDM npz
    c1 = load_d3()
    c1["CeF3_10p"] = cef3_from_npz(ROOT / "work/p121/cef3_10p_rdm.npz", 10, "CeF3, 10 pairs (7e)")
    c1["CeF3_8p"] = cef3_from_npz(ROOT / "work/p43/cef3_8pair_rdm.npz", 8, "CeF3, 8 pairs (3e)")

    # UF3 pair-level data from stored criteria JSON (no full 2-RDM saved)
    uf3 = json.load(open(ROOT / "work/m151/uf3_criteria.json"))
    uf_rows = []
    for p in uf3["pairs"]:
        ni = float(p["n_i"])
        nj = float(p["n_j"])
        m = np.array(p["pair_matrix"], dtype=float)
        spp = entropy_vals(np.linalg.eigvalsh(m))
        I_pair = H(ni) + H(nj) - spp
        uf_rows.append({
            "pair": int(p["pair"]),
            "shell": p.get("dominant"),
            "n_i": ni,
            "n_j": nj,
            "n": ni + nj,
            "s_site_i": H(ni),
            "s_site_j": H(nj),
            "s_site_sum": H(ni) + H(nj),
            "s_pair": float(spp),
            "I_pair": float(I_pair),
        })
    c1["UF3_pairs"] = {
        "source": "work/m151/uf3_criteria.json (time-reversal-averaged pair matrices; full 2-RDM not saved)",
        "n_pairs": len(uf_rows),
        "n_spinors": 2 * len(uf_rows),
        "note": "pair-level only: single-spinor occupations/entropies and intra-pair spinor-spinor MI; cross-pair spinor-spinor MI needs the full 2-RDM",
        "top5_closure": None,
        "pairs": uf_rows,
        "s_site_range": [min(r["s_site_i"] for r in uf_rows), max(r["s_site_i"] for r in uf_rows)],
        "max_spinor_I": max(r["I_pair"] for r in uf_rows),
    }

    (outdir / "c1_spinor_mi.json").write_text(json.dumps(c1, indent=1), encoding="utf-8")

    # I_sym / I_corr: compute for systems with canonical/available pair data
    decomp = {"systems": {}}
    # NdF, EuF, LaF from RDM decomposition JSON (already exact)
    ln2 = json.load(open(ROOT / "work/recalc_ai1/ln2_decomposition.json"))
    for name in ("NdF_ECP_11p_Omega9_2_common", "EuF_8p", "LaF_8p"):
        decomp["systems"][name] = ln2["systems"][name]
    # CeF3 from canonical doublet-averaged results (M141)
    m141 = json.load(open(ROOT / "work/p141/m141_canonical_results.json"))
    for key, label in (("cef3_10pair", "CeF3_10p"), ("cef3_8pair", "CeF3_8p")):
        rows = []
        for r in m141[key]["canonical_doublet_averaged"]:
            q = 0.5 * float(r["n"])
            diag = r.get("pair_matrix_diag")
            P = float(diag[3]) if diag and len(diag) == 4 else None
            Iavg = float(r["I"])
            d = decomposition_rows(q, Iavg, r["s_pair"])
            d.update({"pair": r["pair"], "n": r["n"], "P": P, "s_pair": r["s_pair"]})
            rows.append(d)
        decomp["systems"][label] = rows
    # UF3 from criteria JSON
    uf3_dec = []
    for p in uf3["pairs"]:
        ni = float(p["n_i"])
        nj = float(p["n_j"])
        q = 0.5 * (ni + nj)
        m = np.array(p["pair_matrix"], dtype=float)
        spp = entropy_vals(np.linalg.eigvalsh(m))
        Iavg = H(ni) + H(nj) - spp
        d = decomposition_rows(q, Iavg, spp)
        d.update({"pair": int(p["pair"]), "n": ni + nj, "P": float(m[3, 3]), "s_pair": float(spp), "dominant": p.get("dominant")})
        uf3_dec.append(d)
    decomp["systems"]["UF3_9p"] = uf3_dec
    (outdir / "isym_corr_table.json").write_text(json.dumps(decomp, indent=1), encoding="utf-8")

    # concise console summary
    print("=== C1 spinor-spinor MI ===")
    for name, r in c1.items():
        if name == "UF3_pairs":
            print(name, "pair-level only, max intra-pair spinor MI", r["max_spinor_I"])
        else:
            print(name, "max_spinor_I", round(r["max_spinor_I"], 4), "mean", round(r["mean_spinor_I"], 4),
                  "top5_closure", r["top5_closure"], "top5_I", r["top5_pair_by_I"], "spearman", r.get("spearman_site_vs_pair"))
    print("=== I_sym / I_corr ===")
    for name, rows in decomp["systems"].items():
        print("==", name)
        for r in rows:
            print(" ", r.get("pair"), "n", round(r.get("n", 0), 5), "I_avg", round(r["I_avg"], 6),
                  "I_sym", round(r["I_sym"], 6), "I_corr", round(r["I_corr"], 6))


if __name__ == "__main__":
    main()
