#!/usr/bin/env python
"""Compare a TaskBlaster-produced run file with a reference run directory.

    python running/qualify_tb.py <run.h5> <reference_run_dir>

Passes (exit 0) when the HDF5 file is complete, its hard checks pass, the box
agrees within 0.01 nm and total, all-H, water-H and water-O D agree within 4
combined block standard errors. The two runs share a seed but are not
bitwise-reproducible, so agreement is statistical. Solute values are printed
but do not gate (1 ns, 50 molecules).
"""
import json
import sys
from pathlib import Path

import h5py

REQUIRED = ("axes/q", "axes/time", "axes/energy", "sqw/unweighted/S_incoh",
            "sqw/neutron_weighted/S_incoh", "partials/water_H/gamma",
            "partials/solute_H/F_incoh_blocks", "msd/water_O/D_blocks",
            "msd/solute_com/D_blocks", "metadata/provenance", "metadata/checks/all_atoms")


def main():
    h5, ref = sys.argv[1], Path(sys.argv[2])
    sol = json.loads((ref / "07_analyze_results" / "results.json").read_text())
    allr = json.loads((ref / "07_analyze_results_all" / "results.json").read_text())
    ref_box = json.loads((ref / "manifest.json").read_text())[
        "stages"]["production_md"]["result"]["box_nm"][0]
    refs = {k: (sol["species"][k]["D_block_mean_m2_s"], sol["species"][k]["D_block_sem_m2_s"])
            for k in ("total", "all_H", "water_H", "solute_H")}
    refs["water_O_msd"] = (allr["msd_cross_check"]["water_O"]["D_m2_s"],
                           allr["msd_cross_check"]["water_O"]["D_sem_m2_s"])
    refs["solute_com_msd"] = (allr["solute_com_msd"]["D_m2_s"],
                              allr["solute_com_msd"]["D_sem_m2_s"])
    gating = ("total", "all_H", "water_H", "water_O_msd")
    problems = []
    with h5py.File(h5, "r") as f:
        for name in REQUIRED:
            if name not in f:
                problems.append(f"missing {name}")
        s = f["summary"].attrs
        if not s["hard_checks_pass"]:
            problems.append("hard checks failed")
        print(f"box: TaskBlaster {s['box_nm']:.4f} nm, reference {ref_box:.4f} nm")
        if abs(s["box_nm"] - ref_box) > 0.01:
            problems.append("box differs by more than 0.01 nm")
        print(f"mean P: {s['mean_P_bar']:.1f} bar ; mean T: {s['mean_T_K']:.2f} K")
        print(f"{'quantity':16s} {'TaskBlaster':>22s} {'reference':>22s} {'diff/sigma':>10s}")
        for k, (rv, re) in refs.items():
            v, e = s[f"D_{k}_m2_s"], s[f"D_{k}_sem_m2_s"]
            z = (v - rv) / (e ** 2 + re ** 2) ** 0.5
            print(f"{k:16s} {v * 1e9:10.4f} ± {e * 1e9:.4f}   {rv * 1e9:10.4f} ± {re * 1e9:.4f} "
                  f"{z:10.2f}{'' if k in gating else '   (not gating)'}")
            if k in gating and abs(z) > 4:
                problems.append(f"{k} differs by {z:.1f} sigma")
    print("QUALIFICATION:", "FAILED: " + "; ".join(problems) if problems else "PASSED")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
