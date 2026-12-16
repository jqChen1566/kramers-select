import json
import re
from pathlib import Path

from parse_orca import parse

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def parse_lowest_root(path):
    text = Path(path).read_text(errors="replace")
    m = re.search(
        r"LOWEST ROOT \(ROOT\s+0\s*,\s*MULT\s+(\d+)\)\s*=\s*(-?\d+\.\d+)\s+Eh",
        text,
    )
    return (int(m.group(1)), float(m.group(2))) if m else (None, None)


def parse_ci_dims(path):
    text = Path(path).read_text(errors="replace")
    idx = text.find("CI-STEP:")
    if idx == -1:
        return []
    block = text[idx: idx + 7000]
    dims = []
    for m in re.finditer(
        r"BLOCK\s+\d+\s+WEIGHT=\s*[\d.]+\s*\n\s*Multiplicity\s+\.\.\.\s+(\d+)\s*\n"
        r".*?#\(Configurations\)\s+\.\.\.\s+(\d+)\s*\n\s*#\(CSFs\)\s+\.\.\.\s+(\d+)",
        block,
    ):
        dims.append(
            {"mult": int(m.group(1)), "configurations": int(m.group(2)), "csfs": int(m.group(3))}
        )
    return dims


def summarize(label, infile, outfile, note):
    data = parse(outfile)
    mult, root_e = parse_lowest_root(outfile)
    levels = data["qdpt_states"]
    e0 = levels[0]["ev"]
    exc_ev = [round(s["ev"] - e0, 4) for s in levels]
    exc_cm = [round(s["cm"] - levels[0]["cm"], 2) for s in levels]
    return {
        "label": label,
        "input": str(infile.relative_to(HERE)),
        "output": str(outfile.relative_to(HERE)),
        "note": note,
        "terminated_normally": data["terminated_normally"],
        "run_time": data["total_run_time"],
        "active_electrons": data["n_active_electrons"],
        "active_orbitals": data["n_active_orbitals"],
        "active_range": data["active_orbitals"],
        "ci_dims": parse_ci_dims(outfile),
        "cas_lowest_root_mult": mult,
        "cas_lowest_root_ha": root_e,
        "qdpt_lowest_ha": data["qdpt_lowest_ha"],
        "final_energy_ha": data["final_energy_ha"],
        "qdpt_soc_stabilization_cm": data["soc_stabilization_cm"],
        "n_qdpt_states": len(levels),
        "qdpt_levels_cm": exc_cm,
        "qdpt_levels_ev": exc_ev,
        "sa_transitions": data["sa_casscf_states"],
    }


def level_diffs(ref, target):
    diffs = []
    for i in range(1, len(ref["qdpt_levels_ev"])):
        diffs.append(
            {
                "state": i,
                "ref_ev": ref["qdpt_levels_ev"][i],
                "target_ev": target["qdpt_levels_ev"][i],
                "delta_ev": round(target["qdpt_levels_ev"][i] - ref["qdpt_levels_ev"][i], 4),
                "delta_cm": round(target["qdpt_levels_cm"][i] - ref["qdpt_levels_cm"][i], 1),
            }
        )
    abs_ev = [abs(d["delta_ev"]) for d in diffs]
    return {
        "diffs": diffs,
        "max_abs_ev": max(abs_ev),
        "mean_abs_ev": round(sum(abs_ev) / len(abs_ev), 4),
        "first_doublet_ref_mean_ev": round(
            (ref["qdpt_levels_ev"][1] + ref["qdpt_levels_ev"][2]) / 2, 4
        ),
        "first_doublet_target_mean_ev": round(
            (target["qdpt_levels_ev"][1] + target["qdpt_levels_ev"][2]) / 2, 4
        ),
        "first_doublet_split_ref_cm": round(
            ref["qdpt_levels_cm"][2] - ref["qdpt_levels_cm"][1], 2
        ),
        "first_doublet_split_target_cm": round(
            target["qdpt_levels_cm"][2] - target["qdpt_levels_cm"][1], 2
        ),
    }


def make_table(title, note, rows, footer):
    lines = [
        f"# {title}",
        "",
        note,
        "",
        "| Window | Active MOs | Active e | CI configs (triplet/singlet) | QDPT E0 (Ha) | Lowest root | QDPT levels 0-4 (eV) | First doublet mean (eV) | Runtime |",
        "|---|---|---:|---|---:|---|---:|---:|---|",
    ]
    for row in rows:
        cfg = "/".join(str(d["configurations"]) for d in row["ci_dims"])
        lv = ", ".join(f"{x:.4f}" for x in row["qdpt_levels_ev"][:5])
        mean12 = (row["qdpt_levels_ev"][1] + row["qdpt_levels_ev"][2]) / 2
        ground = "singlet" if row["cas_lowest_root_mult"] == 1 else f"mult={row['cas_lowest_root_mult']}"
        lines.append(
            f"| {row['label']} | {row['active_range'][0]}-{row['active_range'][1]} | {row['active_electrons']} | {cfg} | {row['qdpt_lowest_ha']:.6f} | {ground} | {lv} | {mean12:.4f} | {row['run_time']} |"
        )
    lines += ["", footer]
    return "\n".join(lines) + "\n"


def main():
    ref = summarize(
        "CAS(8,10) reference",
        HERE / "inputs" / "LaF_cas810_ref.inp",
        OUT / "ref" / "LaF_cas810_ref.out",
        "Full ten-Kramers-pair reference window of the ORCA CAS(8,10) QDPT candidate set",
    )
    score_ci = summarize(
        "score/manual 5-pair (fixed-orbital CAS-CI)",
        HERE / "inputs" / "LaF_win_score_ci.inp",
        OUT / "score" / "LaF_win_score_ci.out",
        "Fixed parent natural orbitals; active MOs 31-35; score-selected set {4-5,6-7,8-9,10-11,12-13} equals manual reference; 4 active electrons from parent occupations",
    )
    occ_ci = summarize(
        "occupation-selected 5-pair (fixed-orbital CAS-CI)",
        HERE / "inputs" / "LaF_win_occ_ci.inp",
        OUT / "occ" / "LaF_win_occ_ci.out",
        "Fixed parent natural orbitals; active MOs 29-33; five largest natural-pair occupations; 8 active electrons",
    )
    score_casscf = summarize(
        "score/manual 5-pair (orbital-relaxed CASSCF)",
        HERE / "inputs" / "LaF_win_score_casscf.inp",
        OUT / "score" / "LaF_win_score_casscf.out",
        "CASSCF orbital optimization from the same initial orbitals; active-space composition warning (active/inactive rotation) requires caution",
    )
    occ_casscf = summarize(
        "occupation-selected 5-pair (orbital-relaxed CASSCF)",
        HERE / "inputs" / "LaF_win_occ_casscf.inp",
        OUT / "occ" / "LaF_win_occ_casscf.out",
        "CASSCF orbital optimization from the same initial orbitals",
    )
    d_score_ci = level_diffs(ref, score_ci)
    d_occ_ci = level_diffs(ref, occ_ci)
    d_score_rel = level_diffs(ref, score_casscf)
    d_occ_rel = level_diffs(ref, occ_casscf)
    payload = {
        "system": "LaF (R = 2.02 A, 66 electrons)",
        "hamiltonian": "scalar DKH + QDPT/SOMF, SARC-DKH-TZVP(La)/def2-TZVP(F)",
        "reference": ref,
        "primary_fixed_orbital": {
            "score_ci": score_ci,
            "occ_ci": occ_ci,
            "score_vs_ref": d_score_ci,
            "occ_vs_ref": d_occ_ci,
        },
        "secondary_relaxed_casscf": {
            "score_casscf": score_casscf,
            "occ_casscf": occ_casscf,
            "score_vs_ref": d_score_rel,
            "occ_vs_ref": d_occ_rel,
        },
    }
    (OUT / "results_summary.json").write_text(
        json.dumps(payload, indent=2), encoding="utf-8"
    )

    note_primary = (
        "Fixed-orbital CAS-CI plus QDPT on the same parent CAS(8,10) natural orbitals; "
        "scalar DKH, SARC-DKH-TZVP(La)/def2-TZVP(F), R = 2.02 A, state-averaged "
        "singlet (1 root) + triplet (4 roots) with identical weights, ORCA `rel dosoc true`."
    )
    footer_primary = (
        f"Score-selected vs reference: max |Delta E| = {d_score_ci['max_abs_ev']:.4f} eV, "
        f"mean |Delta E| = {d_score_ci['mean_abs_ev']:.4f} eV over 12 excited QDPT states; "
        f"first doublet mean {d_score_ci['first_doublet_target_mean_ev']:.4f} vs "
        f"{d_score_ci['first_doublet_ref_mean_ev']:.4f} eV; first-doublet split "
        f"{d_score_ci['first_doublet_split_target_cm']:.2f} vs "
        f"{d_score_ci['first_doublet_split_ref_cm']:.2f} cm^-1. "
        f"Occupation-selected window: lowest triplet-derived level at "
        f"{occ_ci['qdpt_levels_ev'][1]:.4f} eV and next manifold at "
        f"{occ_ci['qdpt_levels_ev'][4]:.4f} eV, versus reference 0.3444 and 0.9681 eV."
    )
    (OUT / "table_property_windows.md").write_text(
        make_table(
            "ORCA property-level multi-window results (LaF, primary fixed-orbital CAS-CI QDPT)",
            note_primary,
            [ref, score_ci, occ_ci],
            footer_primary,
        ),
        encoding="utf-8",
    )

    footer_relaxed = (
        f"Relaxed score window vs reference: max |Delta E| = {d_score_rel['max_abs_ev']:.4f} eV, "
        f"mean |Delta E| = {d_score_rel['mean_abs_ev']:.4f} eV. "
        "The score window converged with an ORCA active-space composition warning "
        "(active/inactive rotation; overlap 0.9967), so the fixed-orbital table is the "
        "strict selected-orbital comparison; the occupation window converged to a triplet ground state."
    )
    (OUT / "table_property_windows_relaxed.md").write_text(
        make_table(
            "ORCA property-level multi-window results (LaF, orbital-relaxed CASSCF check)",
            "Same Hamiltonian and QDPT settings with CASSCF orbital optimization from the parent natural orbitals.",
            [ref, score_casscf, occ_casscf],
            footer_relaxed,
        ),
        encoding="utf-8",
    )
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
