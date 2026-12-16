import json
import sys
from pathlib import Path

import numpy as np
from pyscf.mcscf import avas

sys.path.insert(0, "<DATA_ROOT>/m180_competitors/code")
from pools import load_scf
from systems import shell_populations
from method_common import evaluate

OUT = Path("<DATA_ROOT>/round2_support")
TARGETS = {
    "N2": ["N 2s", "N 2p"],
    "LaF": ["La 5d", "La 6s", "F 2p"],
    "EuF": ["Eu 4f", "Eu 5d", "Eu 6s", "F 2p"],
    "NdF": ["Nd 4f", "Nd 5d", "Nd 6s", "F 2p"],
}
TARGET_SIZE = {"N2": 6, "LaF": 5, "EuF": 8, "NdF": 5}
NELE_ACTIVE = {"N2": 10, "LaF": 8, "EuF": 8, "NdF": 5}


def target_families(labels):
    out = []
    for lab in labels:
        el, shell = lab.split()
        letter = shell[-1]
        out.append("%s %s" % (el, letter))
    return out


def run_system(system, threshold=0.05, minao="ano-rcc"):
    mol, mf, scf_meta = load_scf(system)
    labels = TARGETS[system]
    fams = target_families(labels)
    ncore = (mol.nelectron - NELE_ACTIVE[system]) // 2
    nact, nelec, mo = avas.avas(mf, labels, minao=minao, threshold=threshold,
                                canonicalize=False, ncore=ncore)
    active_mo = mo[:, ncore:ncore + nact]
    pops_all = shell_populations(mol, active_mo)
    weights = np.array([sum(p.get(f, 0.0) for f in fams) for p in pops_all])
    order = np.argsort(weights)[::-1]
    size = TARGET_SIZE[system]
    selected = [int(j) for j in order[:size]]
    sel_mo = active_mo[:, selected]
    pops = shell_populations(mol, sel_mo)
    rows = []
    for k, j in enumerate(selected):
        p = pops[k]
        dom = max(p, key=p.get)
        rows.append({"rank": k, "avas_column": int(j), "target_weight": float(weights[j]),
                     "dominant": dom, "population": float(p[dom])})
    pool = {"N2": list(range(2, 12)),
            "LaF": [29, 30, 31, 32, 33, 34, 36, 37, 38, 39],
            "EuF": [32, 33, 34, 36, 37, 38, 51, 35, 39, 40, 41, 44],
            "NdF": [20, 21, 29, 30, 31, 19, 23, 24, 25, 32, 33]}[system]
    s = mol.intor("int1e_ovlp")
    pool_mo = mf.mo_coeff[:, pool]
    ov = np.abs(sel_mo.T @ s @ pool_mo)
    mapping = []
    for k in range(sel_mo.shape[1]):
        kk = int(np.argmax(ov[k]))
        mapping.append({"avas_rank": k, "pool_index": kk, "overlap": float(ov[k, kk])})
    mapped = [m["pool_index"] for m in mapping]
    ev = evaluate(system, "AVAS", mapped, [r["dominant"] for r in rows])
    res = {
        "method": "AVAS", "system": system, "minao": minao,
        "threshold": threshold, "targets": labels, "ncore": int(ncore),
        "avas_nact": int(nact), "avas_nelec": int(nelec),
        "selected_size": len(selected), "selected": rows,
        "pool_mapping": mapping,
    }
    res.update(ev)
    return res


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    out = {}
    for system in ("N2", "LaF", "EuF", "NdF"):
        res = run_system(system, threshold=0.05, minao="ano-rcc")
        out[system] = res
        print(system, "nact", res["avas_nact"], "nelec", res["avas_nelec"],
              "selected", res["selected_pool_indices"],
              "dom", [r["dominant"] for r in res["selected"]],
              "coverage", res["shell_coverage"], "overlap", res["overlap_reference_select"])
        (OUT / f"avas_ano_rcc_{system}.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    # N2 threshold scan for the 1/6 anomaly
    scans = []
    for thr in (0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7):
        try:
            res = run_system("N2", threshold=thr, minao="ano-rcc")
            scans.append({"threshold": thr, "nact": res["avas_nact"], "nelec": res["avas_nelec"],
                          "selected": res["selected_pool_indices"],
                          "dom": [r["dominant"] for r in res["selected"]],
                          "overlap": res["overlap_reference_select"]})
        except Exception as exc:
            scans.append({"threshold": thr, "error": repr(exc)})
    out["N2_threshold_scan"] = scans
    (OUT / "avas_ano_rcc_summary.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    for s in scans:
        print("N2 scan", s)


if __name__ == "__main__":
    main()
