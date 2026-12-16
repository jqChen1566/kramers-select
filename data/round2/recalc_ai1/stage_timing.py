"""P0.3: stage-resolved timing compilation from existing logs and benchmarks."""
import json
import re
import time
from pathlib import Path

import numpy as np

ROOT = Path(".")
MACRO_RE = re.compile(r"<<< MACRO ITERATION\s+(\d+)")
RT_RE = re.compile(r"Total CPU \(wall\) time in RTRACTL1:\s*[0-9.]+s?\(([^)]*)\)")
TASK_RE = re.compile(r"I have completed task\s+(SIGMA|SIGMAD|DENS1|DENS2)\s+in\s+([0-9.]+)s")
MICRO_RE = re.compile(r"End of microiteration no\.\s+\d+\s+after\s+([0-9.]+)s")
KR_TOTAL_RE = re.compile(r"TOTAL CPU \(WALL\) TIME IN KR-MCSCF:\s*([^(]+)\(([^)]*)\)")
DIRAC_TOTAL_RE = re.compile(r"Total WALL time used in DIRAC:[ \t]*([^\n]+)")
DATE_RE = re.compile(r"Date and time \(Linux\)\s*:\s*(.+)")

RUNS = {
    "LaF_CAS88_AOC_8p": "work/p01/laf_aoc_ref.out",
    "LaF_GAS24_12macro_intermediate": "work/p43/gas24shm/LaF_gas24_x2c_LaF_auto.full",
    "LaF_GAS24_26macro_converged": "work/p43/gas24shm/LaF_gas24_x2c_30_LaF_auto.full30",
    "EuF_GAS12": "work/m126/data/euf_12pair_gas1e_EuF.out",
    "NdF_ECP11_Omega1_2": "work/p01/ndf_r11.out",
    "NdF_ECP11_Omega9_2_old": "work/p01/ndf_om9.out",
}


def parse_seconds(text: str) -> float:
    text = text.strip().replace("s", "").strip()
    total = 0.0
    if "h" in text:
        part, text = text.split("h", 1)
        total += float(part.strip()) * 3600.0
    if "min" in text:
        part, text = text.split("min", 1)
        total += float(part.strip()) * 60.0
    text = text.strip()
    if text:
        total += float(text)
    return total


def parse_run(path: Path):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    macros = []
    cur = None
    for line in lines:
        m = MACRO_RE.search(line)
        if m:
            cur = {"macro": int(m.group(1)), "transform_s": 0.0,
                   "sigma_s": 0.0, "density_s": 0.0, "micro_s": 0.0,
                   "micro_count": 0}
            macros.append(cur)
            continue
        if cur is None:
            continue
        m = RT_RE.search(line)
        if m:
            cur["transform_s"] += parse_seconds(m.group(1))
        m = TASK_RE.search(line)
        if m:
            v = float(m.group(2))
            if m.group(1) in ("SIGMA", "SIGMAD"):
                cur["sigma_s"] += v
            else:
                cur["density_s"] += v
        m = MICRO_RE.search(line)
        if m:
            cur["micro_s"] += float(m.group(1))
            cur["micro_count"] += 1
    text = "\n".join(lines)
    kr = KR_TOTAL_RE.search(text)
    dirac = DIRAC_TOTAL_RE.search(text)
    dates = DATE_RE.findall(text)
    summary = {
        "file": str(path),
        "macros": len(macros),
        "transform_s": sum(m["transform_s"] for m in macros),
        "sigma_s": sum(m["sigma_s"] for m in macros),
        "density_s": sum(m["density_s"] for m in macros),
        "micro_s": sum(m["micro_s"] for m in macros),
        "micro_count": sum(m["micro_count"] for m in macros),
        "krmcscf_wall_s": parse_seconds(kr.group(2)) if kr else None,
        "dirac_wall_s": parse_seconds(dirac.group(1)) if dirac else None,
        "start_time": dates[0] if dates else None,
        "end_time": dates[-1] if dates else None,
    }
    if summary["krmcscf_wall_s"] and summary["dirac_wall_s"]:
        summary["scf_and_startup_by_difference_s"] = (
            summary["dirac_wall_s"] - summary["krmcscf_wall_s"]
        )
    return summary


def bench_selection():
    # Use the repository's public selection implementation.
    import sys
    sys.path.insert(0, str(ROOT / "repo" / "kramers-select"))
    from kramers_select.criteria import select_combined

    laf = json.loads(Path("work/p13/selection_LaF_cas810.json").read_text())["records"]
    ndf = json.loads(
        Path("work/m143/m143_om9_11from8p_selection.json").read_text()
    )["records"]
    cases = [
        ("LaF_10_candidates_5_selected", laf, ["La:f", "La:d", "La:s", "F:p"], 5),
        ("NdF_11_pairs_5_selected", ndf, ["Nd:f", "Nd:s", "Nd:d"], 5),
    ]
    out = {}
    for name, records, targets, max_pairs in cases:
        weights = {"s_pair": 0.3, "delta_I": 0.4, "soc": 0.0, "j": 0.0, "coverage": 0.0}
        # warm-up
        select_combined(records, targets, max_pairs, weights=weights)
        repeats = 2000
        samples = []
        for _ in range(repeats):
            t0 = time.perf_counter_ns()
            select_combined(records, targets, max_pairs, weights=weights)
            samples.append((time.perf_counter_ns() - t0) / 1e6)
        arr = np.array(samples)
        out[name] = {
            "n_records": len(records),
            "repeats": repeats,
            "median_ms": float(np.median(arr)),
            "mean_ms": float(arr.mean()),
            "p95_ms": float(np.percentile(arr, 95)),
            "max_ms": float(arr.max()),
        }
    # Frontier selection with an interpair matrix (NdF 14-pair pool).
    mat = np.loadtxt("work/recalc_ai1/ndf14_Iinter.csv", delimiter=",") if Path("work/recalc_ai1/ndf14_Iinter.csv").exists() else None
    return out


def main():
    out = {"runs": {}}
    for name, path in RUNS.items():
        if not Path(path).exists():
            out["runs"][name] = {"error": f"missing {path}"}
            continue
        s = parse_run(Path(path))
        out["runs"][name] = s
        print(f"\n== {name}: {path}")
        print(json.dumps(s, indent=1))
    out["selection_benchmark"] = bench_selection()
    print("\n== selection benchmark")
    print(json.dumps(out["selection_benchmark"], indent=1))
    # RDM benchmark values already stored.
    bench = json.loads(Path("work/p43/bench_real.json").read_text())
    out["rdm_benchmark"] = bench
    Path("work/recalc_ai1/stage_timing.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8"
    )
    print("wrote work/recalc_ai1/stage_timing.json")


if __name__ == "__main__":
    main()
