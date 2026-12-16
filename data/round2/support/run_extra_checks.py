import json
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "work/round2_support"


def laf12_selection():
    d = json.loads((ROOT / "work/m139/laf12/laf12_casci_criteria.json").read_text())
    pairs = d["pairs"]
    order = sorted(pairs, key=lambda p: -p["score"])
    targets = ["La:s", "La:d", "La:p", "F:p"]
    selected = []
    coverage = {}
    for tgt in targets:
        cand = [p for p in order if p["shell"] == tgt]
        if cand:
            coverage[tgt] = cand[0]["pair"]
            if cand[0]["pair"] not in selected:
                selected.append(cand[0]["pair"])
    for p in order:
        if len(selected) >= 8:
            break
        if p["pair"] not in selected:
            selected.append(p["pair"])
    return {
        "source": "work/m139/laf12/laf12_casci_criteria.json (DIRAC X2C fixed-orbital CASCI)",
        "n_pairs": 12,
        "k": 8,
        "targets": targets,
        "coverage": coverage,
        "selected": sorted(selected[:8]),
        "top8_ranking": [p["pair"] for p in order[:8]],
        "decoy_pairs": [9, 10, 11, 12],
        "decoy_ranks": {str(p["pair"]): p["rank"] for p in pairs if p["pair"] >= 9},
        "note": "pairs 1-8 are the eight-pair reference (GAS1; SCF orbitals 30-37); pairs 9-12 are La:d/La:s spectator decoys (SCF orbitals 38-41), ranks 9-12",
    }


def ndf_weight_sensitivity(samples=200, seed=20261216):
    d = json.loads((ROOT / "work/m139/ndf14/ndf14_common_criteria.json").read_text())
    rows = d["pairs"]
    smax = d["s_pp_max"]
    imax = d["I_max"]

    def select(ws, wi):
        scored = [(ws * p["s_pp"] / smax + wi * p["I"] / imax, p) for p in rows]
        scored.sort(key=lambda x: -x[0])
        sel = []
        cover = {}
        for tgt in ("Nd:f", "Nd:s", "Nd:d"):
            cand = [p for s, p in scored if p["shell"] == tgt]
            if cand:
                cover[tgt] = cand[0]["pair"]
                if cand[0]["pair"] not in sel:
                    sel.append(cand[0]["pair"])
        for s, p in scored:
            if len(sel) >= 5:
                break
            if p["pair"] not in sel:
                sel.append(p["pair"])
        return sorted(sel[:5])

    base = select(3 / 7, 4 / 7)
    rng = np.random.default_rng(seed)
    cnt = Counter()
    hits = 0
    for _ in range(samples):
        v = rng.dirichlet([1.0, 1.0])
        sel = select(float(v[0]), float(v[1]))
        cnt[tuple(sel)] += 1
        if sel == base:
            hits += 1
    return {
        "source": "work/m139/ndf14/ndf14_common_criteria.json (fourteen-pair candidate set)",
        "alpha": [1.0, 1.0],
        "seed": seed,
        "samples": samples,
        "base_weights": {"s_pair": 3 / 7, "I": 4 / 7},
        "base_selection": base,
        "hits": hits,
        "fraction": hits / samples,
        "selection_counts": {" ".join(map(str, k)): v for k, v in cnt.most_common()},
        "note": "two-term weight Dirichlet(1,1); coverage targets Nd:f/Nd:s/Nd:d; selected k=5",
    }


if __name__ == "__main__":
    out = {
        "LaF_X2C_12pair_selection": laf12_selection(),
        "NdF_14pair_weight_sensitivity": ndf_weight_sensitivity(),
    }
    (OUT / "extra_checks.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out, indent=1))
