#!/usr/bin/env python
"""Build one HDF5 file per dataset row and the multi-row dataset file.

    python running/build_dataset.py

    python running/build_dataset.py --dataset-only   # reuse the per-row files

Rows are the eight state points listed in build_d_table.py, followed by the
rows produced through TaskBlaster (EXTRA_ROWS, already HDF5). Output:
    running/results/<run_id>.h5          one per row
    running/results/squip_dataset_v0.h5  all rows (/rows/<run_id>, /index)
The values are then checked against running/d_table.csv.
"""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "scripts" / "sqw"))
from build_d_table import POINTS, RUNS  # noqa: E402
from build_hdf5 import build_dataset, build_from_run_dir  # noqa: E402

RESULTS = HERE / "results"

# Rows written directly by the TaskBlaster route (running/squip_run.py).
# The 1 ns Gly-Gly qualification run (seed 20261212) is deliberately not a row.
EXTRA_ROWS = [
    "AG_amber99sb_tip4pew_300K_n50_L5.4nm_s29332870",
    "AG_amber99sb_tip4pew_300K_n50_L5.4nm_s88328630",   # replicate 1
    "GA_amber99sb_tip4pew_300K_n50_L5.4nm_s80466593",
    "AA_amber99sb_tip4pew_300K_n50_L5.4nm_s56181154",
    "AG_amber99sb_tip4pew_350K_n50_L5.4nm_s88743364",
    "GA_amber99sb_tip4pew_350K_n50_L5.4nm_s42271673",
    "AA_amber99sb_tip4pew_350K_n50_L5.4nm_s51013733",
    "GG_amber99sb_tip4pew_300K_n50_L5.4nm_s12339023",   # independent repeat of point 5
    "GG_amber99sb_tip4pew_350K_n50_L5.4nm_s45957469",   # independent repeat of point 6
    "GG_amber99sb_tip4pew_300K_n50_L5.4nm_s40473947",   # GROMACS 2026.4 version check
]


def _existing_run_id(run):
    """Run identity of an already-built row file, matched by its source run directory."""
    for path in sorted(RESULTS.glob("*_s*.h5")):
        with h5py.File(path, "r") as f:
            src = str(f["metadata/provenance"].attrs.get("run_directory", ""))
            if Path(src).name == run:
                return f.attrs["run_id"]
    sys.exit(f"no row file in {RESULTS} was built from {run}; run without --dataset-only")


def main():
    RESULTS.mkdir(exist_ok=True)
    dataset_only = "--dataset-only" in sys.argv[1:]
    files = []
    for n, mol, ff, water, t, run in POINTS:
        if dataset_only:
            rid = _existing_run_id(run)
            final = RESULTS / f"{rid}.h5"
        else:
            with_id = build_from_run_dir(RUNS / run, out_path=RESULTS / "_tmp.h5")
            with h5py.File(with_id, "r") as f:
                rid = f.attrs["run_id"]
            final = RESULTS / f"{rid}.h5"
            Path(with_id).replace(final)
        files.append(final)
        print(f"point {n}: {final.name}")
    extra = [RESULTS / f"{rid}.h5" for rid in EXTRA_ROWS]
    for path in extra:
        if not path.exists():
            sys.exit(f"missing TaskBlaster row file {path}")
        print(f"extra row: {path.name}")
    out = build_dataset(RESULTS / "squip_dataset_v0.h5", files + extra)
    print("dataset:", out)

    table = {r["run_dir"].split("/")[-1]: r for r in csv.DictReader((HERE / "d_table.csv").open())}
    worst = 0.0
    with h5py.File(out, "r") as f:
        assert len(f["rows"]) == len(POINTS) + len(extra)
        n_index = {k: len(f["index"][k]) for k in f["index"]}
        assert set(n_index.values()) == {len(POINTS) + len(extra)}, n_index
        for path in extra:
            assert f["rows"][path.stem]["summary"].attrs["hard_checks_pass"]
        for (_, _, _, _, _, run), path in zip(POINTS, files):
            summ = f["rows"][path.stem]["summary"].attrs
            for col, key in (("D_total_m2_s", "D_total_m2_s"), ("D_all_H_m2_s", "D_all_H_m2_s"),
                             ("D_water_H_m2_s", "D_water_H_m2_s"),
                             ("D_solute_H_m2_s", "D_solute_H_m2_s"),
                             ("D_water_H_sem_m2_s", "D_water_H_sem_m2_s"),
                             ("D_water_O_msd_m2_s", "D_water_O_msd_m2_s"),
                             ("D_solute_com_msd_m2_s", "D_solute_com_msd_m2_s"),
                             ("box_nm", "box_nm"), ("P_mean_bar", "mean_P_bar")):
                a, b = float(table[run][col]), float(summ[key])
                worst = max(worst, abs(a - b) / max(abs(a), 1e-300))
        print("index columns:", sorted(f["index"]))
    print(f"largest relative difference from d_table.csv: {worst:.1e}")
    if worst > 1e-12:
        sys.exit("MISMATCH between the HDF5 files and d_table.csv")


if __name__ == "__main__":
    main()
