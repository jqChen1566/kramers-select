"""Scalar competitor selection methods on EuF broken-symmetry surrogates.

Three scalar reference states are compared in the same 12-orbital pool:
  (A) bs_det: the converged Ms=0 broken-symmetry UHF determinant itself,
      represented exactly by its spin-summed 1-/2-RDM in the natural-orbital
      basis (alpha and beta sectors factorize);
  (B) casci_ms0: unconstrained CASCI(8e,12o), Ms=0 ground state;
  (C) casci_singlet: CASCI(8e,12o) constrained to S=0 by a spin penalty.

The scalar competitor methods are evaluated with the same definitions as
the M180 benchmark: QICAS-style entropy ranking, autoCAS (scine-autocas
3.0.0), AVAS, iCAS projection variants, ASS1ST-style MP2 quasi-natural
occupations and AEGISS protocol reproduction.  Reference is the eight
frontier broken-symmetry natural orbitals (pool indices 0..7); chemical
shell coverage uses {'Eu f': 7, 'Eu s': 1} and the broken-symmetry
dominant-shell reference uses {'Eu f': 7, 'Eu d': 1}.
"""
import json
import os
import re
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from pyscf import gto, mcscf, mp, scf
from pyscf.fci import addons
from pyscf.mcscf import avas

M180_CODE = "<DATA_ROOT>/m180_competitors/code"
sys.path.insert(0, M180_CODE)
sys.path.insert(0, "<DATA_ROOT>/m180_competitors/downloads/scine_autocas-3.0.0")
import rdm  # noqa: E402
from systems import shell_populations  # noqa: E402

try:
    from scine_autocas import Autocas, Molecule
    HAVE_AUTOCAS = True
except Exception as exc:  # pragma: no cover
    HAVE_AUTOCAS = False
    AUTOCAS_IMPORT_ERROR = "%s: %s" % (type(exc).__name__, exc)

ROOT = Path("<DATA_ROOT>/m180_competitors")
BS_DIR = Path("<DATA_ROOT>/recalc_ai1_20261216/euf_bs")
BASIS = json.loads((ROOT / "basis" / "dyall_v2z.json").read_text())
POOL = [32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 51, 52]
N_CORE = 32
N_CAS = 12
NELECAS = 8
REF_CHEM = {"Eu f": 7, "Eu s": 1}
REF_BS = {"Eu f": 7, "Eu d": 1}


def make_mol():
    atom = "Eu 0 0 0; F 0 0 2.00"
    return gto.M(atom=atom, basis={"Eu": BASIS["Eu"], "F": BASIS["F"]},
                 unit="Angstrom", spin=0, verbose=0)


def match_shells(selected_shells, ref):
    sel = Counter(selected_shells)
    matched = {sh: min(sel.get(sh, 0), need) for sh, need in ref.items()}
    return matched, sum(matched.values()), sum(ref.values())


def evaluate(selected, shells, method, variant, **extra):
    selected = sorted(set(int(i) for i in selected))
    cov_c = match_shells(shells, REF_CHEM)
    cov_b = match_shells(shells, REF_BS)
    row = {
        "method": method, "variant": variant,
        "selected_size": len(selected),
        "selected_pool_indices": selected,
        "selected_shell_counts": dict(Counter(shells)),
        "overlap_reference_select": len(set(selected) & set(range(8))),
        "covers_reference_select": set(selected) == set(range(8)),
        "coverage_chemical": cov_c[0],
        "coverage_chemical_total": [cov_c[1], cov_c[2]],
        "covers_chemical_shells": cov_c[1] == cov_c[2],
        "coverage_bs_dominant": cov_b[0],
        "coverage_bs_dominant_total": [cov_b[1], cov_b[2]],
        "covers_bs_dominant_shells": cov_b[1] == cov_b[2],
    }
    row.update(extra)
    return row


def plateau_size(s1, step=0.01, plateau_values=10):
    mx = float(np.max(s1))
    fractions = np.arange(0.0, 1.0 + 1e-12, step)
    counts = np.array([int(np.sum(s1 > f * mx)) for f in fractions])
    run = 1
    for i in range(1, len(counts)):
        run = run + 1 if counts[i] == counts[i - 1] else 1
        if run >= plateau_values:
            return int(counts[i]), fractions.tolist(), counts.tolist()
    return None, fractions.tolist(), counts.tolist()


def bs_det_stats(mol, npz, Cnat, nocc, S):
    """Exact 1-/2-RDM local and pair statistics of the UHF determinant.

    In the spin-summed natural-orbital basis the alpha and beta sectors are
    independent Slater determinants; within a spin sector the occupancy
    pair probabilities follow from Wick's theorem.
    """
    Ca = npz["mo_coeff"][0]
    Cb = npz["mo_coeff"][1]
    oa = npz["mo_occ"][0]
    ob = npz["mo_occ"][1]
    A = Cnat.T @ S @ Ca[:, oa > 0.5]
    B = Cnat.T @ S @ Cb[:, ob > 0.5]
    err_a = float(np.max(np.abs(A.T @ A - np.eye(A.shape[1]))))
    err_b = float(np.max(np.abs(B.T @ B - np.eye(B.shape[1]))))
    Pa = A @ A.T
    Pb = B @ B.T
    pa = np.diag(Pa)
    pb = np.diag(Pb)
    sel = np.array(POOL)
    n = len(sel)
    p4 = np.zeros((n, 4))
    for i, g in enumerate(sel):
        a, b = float(pa[g]), float(pb[g])
        p4[i] = [(1 - a) * (1 - b), a * (1 - b), (1 - a) * b, a * b]
    p4 = np.clip(p4, 0.0, None)
    p4 /= p4.sum(axis=1, keepdims=True)
    s1 = rdm.local_entropy(p4)
    mi = np.zeros((n, n))
    pair_mats = {}
    for i in range(n):
        gi = int(sel[i])
        for j in range(i + 1, n):
            gj = int(sel[j])
            def qpair(p, P):
                pij = p[gi] * p[gj] - abs(P[gi, gj]) ** 2
                pij = float(max(0.0, min(pij, p[gi], p[gj])))
                return np.array([
                    [1 - p[gi] - p[gj] + pij, p[gj] - pij],
                    [p[gi] - pij, pij],
                ])
            qa = qpair(pa, Pa)
            qb = qpair(pb, Pb)
            # local state index 0,1,2,3 = (a_bit,b_bit): 0 none, 1 up,
            # 2 down, 3 double; index = a_bit + 2*b_bit
            pp = np.zeros(16)
            for si in range(4):
                ai, bi = si & 1, (si >> 1) & 1
                for sj in range(4):
                    aj, bj = sj & 1, (sj >> 1) & 1
                    pp[4 * si + sj] = qa[ai, aj] * qb[bi, bj]
            pp = np.clip(pp, 0.0, None)
            if pp.sum() > 0:
                pp /= pp.sum()
            s2 = float(-np.sum(np.where(pp > 0, pp * np.log(pp), 0.0)))
            mi[i, j] = mi[j, i] = s1[i] + s1[j] - s2
    return {
        "s1": s1, "mi": mi, "p4": p4,
        "p_alpha": pa[sel].tolist(), "p_beta": pb[sel].tolist(),
        "natural_occupation_check": (pa[sel] + pb[sel]).tolist(),
        "natural_occupation_saved": nocc[sel].tolist(),
        "orthonormality_max_error_ab": [err_a, err_b],
    }


def get_ci_metrics(mc, mol_spin=0):
    ci = np.asarray(mc.ci)
    s1 = rdm.single_orbital_entropy(mc)
    s1b, s2, mi = rdm.mutual_information(mc)
    U, nat_occ, p4 = rdm.natural_orbitals(mc)
    nat_s1 = rdm.local_entropy(p4)
    try:
        ss = mc.fcisolver.spin_square(mc.ci, mc.ncas, mc.nelecas)
        s2val = float(ss[0]) if isinstance(ss, (tuple, list)) else float(ss)
    except Exception as exc:
        s2val = None
    return {
        "ci_shape": list(ci.shape), "s1": s1, "mi": mi,
        "s1_working": s1b, "natural_occupations": nat_occ,
        "natural_s1": nat_s1, "spin_square": s2val,
        "e_tot": float(mc.e_tot),
    }


def select_qicas(s1, nat_occ=None):
    dcas, fractions, counts = plateau_size(s1)
    order = np.argsort(s1)[::-1]
    k = dcas if dcas is not None else int(np.sum(s1 > 0.1 * np.max(s1)))
    sel_plateau = sorted(int(i) for i in order[:k])
    sel_top8 = sorted(int(i) for i in order[:8])
    return {
        "qicas_plateau_size": dcas,
        "ten_percent_size": int(np.sum(s1 > 0.1 * np.max(s1))),
        "selected_plateau": sel_plateau,
        "selected_top8": sel_top8,
        "order": [int(i) for i in order],
    }


def select_autocas(s1, mi, occ):
    out = {"selected": None, "success": False}
    if not HAVE_AUTOCAS:
        out["error"] = AUTOCAS_IMPORT_ERROR
        return out
    try:
        # parity-matched surrogate molecules as in M180; spin parameter is
        # the number of unpaired natural orbitals (8) for the BS open shell
        fake_atoms = ["H"] if (72 % 2) else ["H", "H"]
        molecule = Molecule(atom_list=fake_atoms, spin_multiplicity=9, charge=0)
        autocas = Autocas(molecule)
        occ_out, idx_out = autocas.get_active_space(
            s1, mutual_information=mi, occupation=occ,
            indices=list(range(len(s1))), force_cas=True)
        out.update({
            "success": True,
            "selected": sorted(int(i) for i in idx_out),
            "autocas_occupation": list(map(int, occ_out)),
        })
    except Exception as exc:
        out["error"] = "%s: %s" % (type(exc).__name__, exc)
    return out


def select_aegiss(s1, pops, shell_dom, mol, C_pool):
    tau = float(np.max(s1)) * 0.1
    entropy_selected = [i for i in range(len(s1)) if s1[i] > tau]
    groups = ["Eu f", "Eu s", "Eu d", "F p"]
    weights = {g: np.array([p.get(g, 0.0) for p in pops]) for g in groups}
    group_sel = {}
    for g in groups:
        kept = [i for i in entropy_selected if weights[g][i] > 0.5]
        if not kept:
            kept = [int(i) for i in np.argsort(weights[g])[::-1][:8]]
        group_sel[g] = kept
    union = sorted(set(i for v in group_sel.values() for i in v))
    wmax = np.max(np.array([weights[g] for g in groups]), axis=0)
    union = sorted(union, key=lambda i: -wmax[i])
    final = union[:8]
    if len(final) < 8:
        for i in np.argsort(wmax)[::-1]:
            if int(i) not in final:
                final.append(int(i))
            if len(final) >= 8:
                break
    final = sorted(int(i) for i in final)
    return {
        "tau_E": tau, "entropy_selected": entropy_selected,
        "group_selected": group_sel, "union_size": len(union),
        "selected": final,
    }


def select_avas(mol, Cnat, nocc, pool_table):
    # mf carrying natural orbitals; occupancy 2 for the 32 core orbitals
    mf = scf.RHF(mol).x2c()
    occ = np.zeros(Cnat.shape[1])
    occ[:N_CORE] = 2.0
    mf.mo_coeff = Cnat
    mf.mo_occ = occ
    labels = ["Eu 4f", "Eu 5d", "Eu 6s", "F 2p"]
    minao = {"Eu": "stuttgart_rsc", "F": "def2-SVP"}
    try:
        nact, nelec, mo = avas.avas(mf, labels, minao=minao,
                                    threshold=0.05, canonicalize=False)
    except Exception as exc:
        return {"error": "%s: %s" % (type(exc).__name__, exc), "selected": None}
    pops_all = shell_populations(mol, mo[:, :nact])
    fams = ["Eu f", "Eu d", "Eu s", "F p"]
    weights = np.array([sum(p.get(f, 0.0) for f in fams)
                        for p in pops_all])
    order = np.argsort(weights)[::-1]
    sel_cols = [int(j) for j in order[:8]]
    sel_mo = mo[:, sel_cols]
    S = mol.intor("int1e_ovlp")
    pool_mo = Cnat[:, POOL]
    ov = np.abs(sel_mo.T @ S @ pool_mo)
    mapping = []
    mapped_raw = []
    shells = []
    for k in range(len(sel_cols)):
        j = int(np.argmax(ov[k]))
        p = shell_populations(mol, sel_mo[:, k:k+1])[0]
        dom = max(p, key=p.get)
        shells.append(dom)
        mapped_raw.append(j)
        mapping.append({"avas_col": sel_cols[k], "pool_index": j,
                        "overlap": float(ov[k, j]),
                        "dominant": dom, "population": float(p[dom])})
    return {
        "avas_nact": int(nact), "avas_nelec": int(nelec),
        "selected_columns": sel_cols, "mapping": mapping,
        "mapped_raw": mapped_raw, "mapped_unique": sorted(set(mapped_raw)),
        "avas_mo_shells": shells,
        "selected": sorted(set(mapped_raw)),
        "selected_raw": mapped_raw,
    }


def target_ao_indices(mol, label):
    parts = label.split()
    el = parts[0]
    m = re.match(r"^(\d+)([spdfgh])", parts[1])
    shell = m.group(1) + m.group(2) if m else parts[1]
    out = []
    for mu, full in enumerate(mol.ao_labels()):
        p = full.split()
        e2 = p[1]
        m2 = re.match(r"^(\d+)([spdfgh])", p[2])
        s2 = m2.group(1) + m2.group(2) if m2 else p[2]
        if e2 == el and s2 == shell:
            out.append(mu)
    return out


def s_orth(X, S):
    M = X.T @ S @ X
    w, U = np.linalg.eigh(M)
    keep = w > 1e-8
    return X @ (U[:, keep] @ np.diag(w[keep] ** -0.5) @ U[:, keep].T)


def projection_occupations(mol, mo, groups):
    S = mol.intor("int1e_ovlp")
    q = {}
    prev = np.zeros((S.shape[0], 0))
    for cls in ("core", "active", "virtual"):
        blocks = []
        for label, c in groups:
            if c != cls:
                continue
            idx = target_ao_indices(mol, label)
            if idx:
                X = np.zeros((S.shape[0], len(idx)))
                X[idx, np.arange(len(idx))] = 1.0
                blocks.append(X)
        if not blocks:
            continue
        X = np.concatenate(blocks, axis=1)
        if prev.shape[1]:
            X = X - prev @ (prev.T @ S @ X)
        Q = s_orth(X, S)
        q[cls] = Q
        prev = np.concatenate([prev, Q], axis=1)
    out = {}
    for cls, Q in q.items():
        ov = Q.T @ S @ mo
        out[cls] = np.sum(np.abs(ov) ** 2, axis=0)
    return out


def fock_orbital_energies(mol, npz, Cnat):
    mf = scf.RHF(mol).x2c()
    Ca = npz["mo_coeff"][0]
    Cb = npz["mo_coeff"][1]
    oa = npz["mo_occ"][0]
    ob = npz["mo_occ"][1]
    dm = Ca @ np.diag(oa) @ Ca.T + Cb @ np.diag(ob) @ Cb.T
    S = mol.intor("int1e_ovlp")
    h1 = mf.get_hcore()
    vhf = mf.get_veff(mol, dm)
    fock = mf.get_fock(h1, S, vhf, dm)
    return np.diag(Cnat.T @ fock @ Cnat)


def select_icas(mol, Cnat, nocc, e_orb, pool_table, variant):
    groups_full = [("Eu 4f", "active"), ("Eu 6s", "active"),
                   ("Eu 5d", "virtual"), ("F 2p", "core")]
    groups_ref = [("Eu 4f", "active"), ("Eu 6s", "active")]
    groups = groups_full if variant in ("full", "full_vw") else groups_ref
    if variant.startswith("reference"):
        counts = {"active": 8}
    elif variant.startswith("full"):
        counts = {"active": 8, "core": 3, "virtual": 5}
    else:
        counts = {"active": 8, "virtual": 5}
    if variant in ("full_vw", "reference_vw"):
        # valence-window variant: virtuals limited to first 5 target-bearing
        # virtuals by orbital energy (same candidate definition as M180)
        pass
    proj = projection_occupations(mol, Cnat, groups)
    fams = ["Eu f", "Eu d", "Eu s", "F p"]
    pops = shell_populations(mol, Cnat)
    target_pop = np.array([sum(p.get(f, 0.0) for f in fams) for p in pops])
    occ_eff = np.zeros(Cnat.shape[1])
    occ_eff[:N_CORE] = 2.0
    occ_eff[N_CORE:N_CORE + 8] = 1.0
    occ_idx = [i for i in range(Cnat.shape[1])
               if occ_eff[i] > 0.5 and target_pop[i] > 0.1]
    virt_idx = [i for i in range(Cnat.shape[1])
                if occ_eff[i] < 0.5 and target_pop[i] > 0.05]
    virt_idx = sorted(virt_idx, key=lambda i: float(e_orb[i]))
    if variant.endswith("_vw"):
        virt_idx = virt_idx[:5]
    candidates = {"core": occ_idx, "active": occ_idx, "virtual": virt_idx}
    selected = []
    for cls, k in counts.items():
        scores = proj[cls].copy()
        allowed = np.zeros_like(scores, dtype=bool)
        if cls in candidates:
            allowed[candidates[cls]] = True
        scores = np.where(allowed, scores, -np.inf)
        order = np.argsort(scores)[::-1]
        order = [i for i in order if np.isfinite(scores[i])]
        selected.extend(int(i) for i in order[:k])
    selected = sorted(set(selected))
    S = mol.intor("int1e_ovlp")
    ov = np.abs(Cnat[:, selected].T @ S @ Cnat[:, POOL])
    mapping = []
    mapped = []
    for k, g in enumerate(selected):
        j = int(np.argmax(ov[k]))
        mapping.append({"global_orbital": g, "pool_index": j,
                        "overlap": float(ov[k, j]),
                        "dominant": max(pops[g], key=pops[g].get)})
        mapped.append(j if ov[k, j] > 0.5 else None)
    return {
        "variant": variant, "class_counts": counts,
        "candidate_counts": {k: len(v) for k, v in candidates.items()},
        "selected_global": selected, "selected_columns": selected,
        "mapping": mapping,
        "selected": sorted(int(x) for x in mapped if x is not None),
        "unmapped": sum(1 for x in mapped if x is None),
    }


def select_ass1st(mol, npz, Cnat, S, pool_table, thresholds=(0.02, 0.05)):
    print("  running UMP2 on broken-symmetry UHF reference ...", flush=True)
    mf = scf.UHF(mol).x2c()
    mf.mo_coeff = np.array(npz["mo_coeff"])
    mo_e = npz["mo_energy"]
    mf.mo_energy = np.array(mo_e)
    mf.mo_occ = np.array(npz["mo_occ"])
    mf.e_tot = float(npz["e_tot"])
    mf.converged = True
    pt = mp.UMP2(mf)
    pt.verbose = 4
    pt.run()
    dm1a_ao, dm1b_ao = pt.make_rdm1(ao_repr=True)
    dm_ao = np.asarray(dm1a_ao) + np.asarray(dm1b_ao)
    # transform the spin-summed AO 1-RDM to the common natural-orbital basis
    dm_nat = Cnat.T @ S @ dm_ao @ S @ Cnat
    dm_nat = 0.5 * (dm_nat + dm_nat.T)
    block = dm_nat[np.ix_(POOL, POOL)]
    block = 0.5 * (block + block.T)
    occ, U = np.linalg.eigh(block)
    order = np.argsort(occ)[::-1]
    occ = occ[order]
    U = U[:, order]
    mapped = [int(np.argmax(np.abs(U[:, k]))) for k in range(len(occ))]
    out = {"mp2_energy": float(pt.e_tot),
           "ao_rdm_trace": float(np.trace(dm_ao)),
           "ao_rdm_trace_cnat": float(np.trace(dm_nat)),
           "quasi_natural_occupations": occ.tolist(),
           "quasi_natural_to_pool": mapped}
    results = {}
    for th in thresholds:
        selected = sorted(set(mapped[k] for k, n in enumerate(occ)
                              if th <= n <= 2.0 - th))
        results[str(th)] = {"threshold": th, "selected": selected,
                            "selected_size": len(selected)}
    return out, results


def main():
    t0 = time.time()
    mol = make_mol()
    npz = np.load(BS_DIR / "uhf_bs.npz")
    data = np.load(BS_DIR / "casci_bs.npz")
    info = json.loads((BS_DIR / "casci_bs.json").read_text())
    pool_table = info["pool_table"]
    shell_dom = [row["dominant"] for row in pool_table]
    S = mol.intor("int1e_ovlp")
    Cnat = data["Cnat"]
    nocc = data["nocc"]
    C_ord = data["C_ord"]
    ci = data["ci"]
    e_cas = float(data["e_casci"])
    pops_pool = [shell_populations(mol, Cnat[:, [g]])[0] for g in POOL]

    # reconstruct CASCI object for the saved Ms=0 ground state
    mf = scf.RHF(mol).x2c()
    occ_mf = np.zeros(mol.nao)
    occ_mf[:N_CORE] = 2.0
    mf.mo_coeff = C_ord
    mf.mo_occ = occ_mf
    mc_ms0 = mcscf.CASCI(mf, N_CAS, NELECAS)
    mc_ms0.ncore = N_CORE
    mc_ms0.mo_coeff = C_ord
    mc_ms0.ci = ci
    mc_ms0.e_tot = e_cas
    ms0 = get_ci_metrics(mc_ms0)
    print("Ms=0 CASCI E", e_cas, "S2", ms0["spin_square"],
          "s1", [round(x, 4) for x in ms0["s1"]], flush=True)

    # spin-constrained singlet CASCI in the same orbital pool
    print("running S=0 constrained CASCI ...", flush=True)
    mc_s0 = mcscf.CASCI(mf, N_CAS, NELECAS)
    mc_s0.ncore = N_CORE
    mc_s0.mo_coeff = C_ord
    mc_s0.verbose = 4
    addons.fix_spin_(mc_s0.fcisolver, shift=0.5, ss=0.0)
    t1 = time.time()
    mc_s0.kernel()
    print("S=0 CASCI E", mc_s0.e_tot, "elapsed", time.time() - t1, flush=True)
    try:
        s0 = get_ci_metrics(mc_s0)
    except Exception as exc:
        print("S=0 metric error", exc, flush=True)
        s0 = None
    if s0 is not None:
        print("S=0 S2", s0["spin_square"], "s1",
              [round(x, 4) for x in s0["s1"]], flush=True)

    bs = bs_det_stats(mol, npz, Cnat, nocc, S)
    print("BS determinant s1", [round(x, 4) for x in bs["s1"]], flush=True)

    variants = {
        "bs_det": {
            "s1": bs["s1"], "mi": bs["mi"],
            "natural_occupations": bs["natural_occupation_check"],
            "saved_nat_occ": bs["natural_occupation_saved"],
            "p4": bs["p4"].tolist(),
            "p_alpha": bs["p_alpha"], "p_beta": bs["p_beta"],
            "orthonormality_max_error_ab": bs["orthonormality_max_error_ab"],
            "spin_square": float(npz["spin_square"]),
            "e_tot": float(npz["e_tot"]),
        },
        "casci_ms0": ms0,
    }
    if s0 is not None:
        variants["casci_singlet"] = s0

    e_orb = fock_orbital_energies(mol, npz, Cnat)
    out = {
        "system": "EuF", "basis": "dyall_v2z (X2C)",
        "pool_global_0based": POOL,
        "reference_select": list(range(8)),
        "reference_shells_chemical": REF_CHEM,
        "reference_shells_bs_dominant": REF_BS,
        "pool_dominant_shells": shell_dom,
        "variants": {},
        "methods": {},
        "fock_orbital_energies_pool": [float(e_orb[g]) for g in POOL],
    }
    for name, var in variants.items():
        out["variants"][name] = {
            k: (v.tolist() if isinstance(v, np.ndarray) else v)
            for k, v in var.items() if k not in ("mi",)
        }
        out["variants"][name]["mi"] = np.asarray(var["mi"]).tolist()

    # run methods per variant
    for vname, var in variants.items():
        print("== methods on", vname, flush=True)
        s1 = np.asarray(var["s1"])
        mi = np.asarray(var["mi"])
        nat_occ = np.asarray(var["natural_occupations"])
        occ_pattern = [2 if n > 1.5 else (1 if n > 0.5 else 0) for n in nat_occ]
        print("  occ_pattern", occ_pattern, "sum", sum(occ_pattern), flush=True)
        mv = {}
        q = select_qicas(s1)
        mv["qicas"] = {
            "details": q,
            "plateau": evaluate(q["selected_plateau"],
                                [shell_dom[i] for i in q["selected_plateau"]],
                                "QICAS-style ranking", vname),
            "top8": evaluate(q["selected_top8"],
                             [shell_dom[i] for i in q["selected_top8"]],
                             "QICAS-style ranking top8", vname),
        }
        ac = select_autocas(s1, mi, occ_pattern)
        mv["autocas"] = {"details": ac}
        if ac["success"]:
            mv["autocas"]["result"] = evaluate(
                ac["selected"], [shell_dom[i] for i in ac["selected"]],
                "autoCAS", vname, autocas_occupation=ac["autocas_occupation"])
        ag = select_aegiss(s1, pops_pool, shell_dom, mol, Cnat[:, POOL])
        mv["aegiss"] = {
            "details": ag,
            "result": evaluate(ag["selected"],
                               [shell_dom[i] for i in ag["selected"]],
                               "AEGISS (protocol reproduction)", vname),
        }
        av = select_avas(mol, Cnat, nocc, pool_table)
        mv["avas"] = {"details": av}
        if av.get("selected") is not None:
            # M180 evaluation uses the AVAS MO dominant shells for coverage
            # and the argmax-mapped pool indices for overlap; duplicates are
            # retained in the raw evaluation, unique set is also reported.
            mv["avas"]["result"] = evaluate(
                av["selected"], av["avas_mo_shells"],
                "AVAS", vname, selected_size_raw=8,
                mapped_raw=av.get("mapped_raw"))
            mv["avas"]["result_unique_pool_shells"] = evaluate(
                av["selected"], [shell_dom[i] for i in av["selected"]],
                "AVAS (unique mapped pool shells)", vname,
                selected_size_raw=8)
        mv["icas"] = {}
        for iv in ("reference", "full", "reference_vw", "full_vw"):
            r = select_icas(mol, Cnat, nocc, e_orb, pool_table, iv)
            mv["icas"][iv] = {
                "details": r,
                "result": evaluate(r["selected"],
                                   [shell_dom[i] for i in r["selected"]],
                                   "iCAS [%s]" % iv, vname),
            }
        # CASCI occupation-window contraction (not published iCAS)
        win = [i for i, n in enumerate(nat_occ) if 0.02 <= n <= 1.98]
        mv["icas_window"] = {
            "details": {"threshold": 0.02, "natural_occupations": nat_occ.tolist(),
                        "selected": sorted(int(i) for i in win)},
            "result": evaluate(win, [shell_dom[i] for i in win],
                               "iCAS-window [0.02]", vname),
        }
        out["methods"][vname] = mv

    # ASS1ST-style UMP2 calculation once on BS determinant (time consuming)
    print("== ASS1ST-style MP2 on BS UHF reference", flush=True)
    ass_out, ass_res = select_ass1st(mol, npz, Cnat, S, pool_table)
    out["ass1st_bs"] = {"details": ass_out, "thresholds": {}}
    for th, r in ass_res.items():
        out["ass1st_bs"]["thresholds"][th] = {
            "details": r,
            "result": evaluate(r["selected"],
                               [shell_dom[i] for i in r["selected"]],
                               "ASS1ST-style", "bs_det", threshold=float(th)),
        }

    out["elapsed_s"] = round(time.time() - t0, 1)
    (BS_DIR / "methods_bs.json").write_text(json.dumps(out, indent=1))
    print("wrote", BS_DIR / "methods_bs.json", flush=True)

    # concise table
    print("\nSUMMARY")
    for vname, mv in out["methods"].items():
        for mname, mdict in mv.items():
            if not isinstance(mdict, dict):
                continue
            res = mdict.get("result") or mdict.get("plateau")
            if res:
                print(vname, mname, res["selected_pool_indices"],
                      "overlap", res["overlap_reference_select"],
                      "chem", res["coverage_chemical_total"],
                      "bs", res["coverage_bs_dominant_total"],
                      flush=True)


if __name__ == "__main__":
    main()
