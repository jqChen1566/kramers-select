import json
import re
import sys
from pathlib import Path


def parse(path):
    text = Path(path).read_text(errors="replace")
    out = {"file": str(path)}
    out["terminated_normally"] = "ORCA TERMINATED NORMALLY" in text
    m = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    out["final_energy_ha"] = float(m[-1]) if m else None
    m = re.findall(r"TOTAL RUN TIME:\s+(.*)", text)
    out["total_run_time"] = m[-1].strip() if m else None
    m = re.search(r"Number of active electrons\s+\.\.\.\s+(\d+)", text)
    out["n_active_electrons"] = int(m.group(1)) if m else None
    m = re.search(r"Number of active orbitals\s+\.\.\.\s+(\d+)", text)
    out["n_active_orbitals"] = int(m.group(1)) if m else None
    m = re.search(r"Internal\s+(\d+)\s*-\s*(\d+)\s*\(\s*(\d+) orbitals\)", text)
    out["internal_orbitals"] = [int(m.group(1)), int(m.group(2))] if m else None
    m = re.search(r"Active\s+(\d+)\s*-\s*(\d+)\s*\(\s*(\d+) orbitals\)", text)
    out["active_orbitals"] = [int(m.group(1)), int(m.group(2))] if m else None
    m = re.search(r"External\s+(\d+)\s*-\s*(\d+)\s*\(\s*(\d+) orbitals\)", text)
    out["external_orbitals"] = [int(m.group(1)), int(m.group(2))] if m else None

    # SA-CASSCF state-energy table
    idx = text.rfind("SA-CASSCF TRANSITION ENERGIES")
    states = []
    if idx != -1:
        tail = text[idx:].splitlines()[1:15]
        for line in tail:
            mm = re.match(
                r"\s*(\d+):\s+(\d+)\s+(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)",
                line,
            )
            if mm:
                states.append(
                    {
                        "state": int(mm.group(1)),
                        "root": int(mm.group(2)),
                        "mult": int(mm.group(3)),
                        "de_ha": float(mm.group(4)),
                        "de_ev": float(mm.group(5)),
                        "de_cm": float(mm.group(6)),
                    }
                )
    out["sa_casscf_states"] = states

    # QDPT spin-orbit eigenvalues
    qdpt = []
    idx = text.rfind("Eigenvalues:")
    if idx != -1:
        for line in text[idx:].splitlines()[1:40]:
            mm = re.match(
                r"\s*(\d+):\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+([0-9.eE+-]+)\s*$",
                line,
            )
            if mm:
                qdpt.append(
                    {
                        "state": int(mm.group(1)),
                        "cm": float(mm.group(2)),
                        "ev": float(mm.group(3)),
                        "boltzmann": float(mm.group(4)),
                    }
                )
    out["qdpt_states"] = qdpt
    m = re.search(r"Lowest eigenvalue of the SOC matrix:\s+(-?\d+\.\d+)\s+Eh", text)
    out["qdpt_lowest_ha"] = float(m.group(1)) if m else None
    m = re.search(r"Energy stabilization:\s+(-?\d+\.\d+)\s+cm-1", text)
    out["soc_stabilization_cm"] = float(m.group(1)) if m else None
    m = re.search(r"CAS-SCF STATES FOR BLOCK\s+\d+\s+MULT=\s*(\d+)\s+NROOTS=\s*(\d+)", text)
    out["cas_blocks"] = re.findall(
        r"CAS-SCF STATES FOR BLOCK\s+\d+\s+MULT=\s*(\d+)\s+NROOTS=\s*(\d+)", text
    )

    # Check whether NoIter is accepted and orbitals are swapped
    out["noiter_used"] = "MaxIter==0 has been chosen - skipping the SCF" in text
    out["rotate_applied"] = "Orbital energies were swapped" in text
    # Check for warnings/errors
    out["error_lines"] = [
        line.strip()
        for line in text.splitlines()
        if line.strip().startswith("Error") or "ORCA finished by error" in line
    ][:5]
    return out


def main():
    results = {}
    for arg in sys.argv[1:]:
        key = Path(arg).stem
        results[key] = parse(arg)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
