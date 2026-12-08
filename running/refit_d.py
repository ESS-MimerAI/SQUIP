#!/usr/bin/env python3
"""Analyze a saved SQUIP run or re-fit a saved scattering result.

    python running/refit_d.py RUN_DIR --msd-only --output NEW_DIRECTORY
    python running/refit_d.py RESULTS_JSON --fit-end-ps 40 --output NEW_DIRECTORY

Without --output, compare fits with and without the q = 0 bin.

Measures the effect of the q-floor fix (DESIGN.md §12.7) on results produced
before it, using only the Gamma(q) tables already stored in results.json; no
trajectory, npz or GROMACS is needed.

    python running/refit_d.py running/runs/slice1ns/07_analyze_results/results.json
    python running/refit_d.py running/runs        # every results.json below a dir

"old" uses the pre-fix filter (q > 0); "new" uses the pipeline's current one
(q > Q_ZERO_TOL). If q_per_angstrom[0] is a tiny positive number (~1e-17)
with Gamma ~ 0, the old fit included the fake q = 0 point.
"""

import argparse
import json
import os
import sys
from pathlib import Path

from dataclasses import asdict, replace

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline
from pipeline import Q_ZERO_TOL, _fit_D


def _arr(values):
    return np.array([np.nan if v is None else v for v in values], dtype=float)


def refit(path):
    data = json.loads(Path(path).read_text())
    q = _arr(data["q_per_angstrom"])
    q_max_fit = data.get("fit", {}).get("q_max_fit_per_angstrom", 1.0)
    print(f"\n{path}")
    print(f"  q[0] = {q[0]!r}  (q = 0 bin {'PASSES' if q[0] > 0 else 'fails'} "
          f"the old q > 0 filter)")
    for label, key in (("D_total", "gamma_total_meV"), ("D_H", "gamma_H_meV")):
        if data.get(key) is None:
            print(f"  {label}: no Gamma table")
            continue
        g = _arr(data[key])
        d_old, e_old, n_old = _fit_D(q, g, q_max_fit=q_max_fit, q_min_fit=0.0)
        d_new, e_new, n_new = _fit_D(q, g, q_max_fit=q_max_fit, q_min_fit=Q_ZERO_TOL)
        change = 100.0 * (d_new - d_old) / d_old if np.isfinite(d_old) else float("nan")
        print(f"  {label:<8s} old {d_old:.4e} +/- {e_old:.1e} ({n_old} q)   "
              f"new {d_new:.4e} +/- {e_new:.1e} ({n_new} q)   change {change:+.2f}%")


def analyze_saved(path, output, args):
    """Analyze saved production or scattering artifacts without running MD stages."""
    if path.is_dir():
        config = json.loads((path / "config.json").read_text())
        stages = json.loads((path / "manifest.json").read_text())["stages"]
        prod = stages["production_md"]["result"]
        sqw = stages.get("compute_sqw", {}).get("result")
        if sqw:
            config.update(stages["compute_sqw"]["params"])
    else:
        saved = json.loads(path.read_text())
        if saved.get("analysis") == "msd":
            raise ValueError("Use the original run directory as input for an MSD-only result")
        config = saved["config"]
        sqw = {**saved["sqw"], "arrays_npz": saved["arrays_npz"]}
        prod = sqw
    cfg = pipeline.RunConfig(**{**config, "project_root": pipeline.PROJECT_ROOT})
    overrides = pipeline.fit_overrides(args)
    if args.selection is not None and args.selection != cfg.selection:
        sqw = None
        overrides["selection"] = args.selection
    cfg = replace(cfg, msd_check=args.with_msd or args.msd_only, **overrides)
    cfg.validate()
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    if args.msd_only:
        water = pipeline._msd_cross_check(cfg, prod, output)
        solute = pipeline._solute_com_msd(cfg, prod, output)
        eta, source = pipeline._viscosity(cfg)
        # Production stores three box edges, scattering stores the cubic edge.
        box = float(np.asarray(prod["box_nm"]).flat[0])
        correction = pipeline._yeh_hummer(cfg.temperature, box, eta) if eta else None
        summary = {"input": str(path.resolve()), "analysis": "msd",
                   "config": {**asdict(cfg), "project_root": str(cfg.project_root)},
                   "water_topology": pipeline.FORCE_FIELDS[cfg.forcefield].water_keys[cfg.water_model],
                   "sqw": {"box_nm": box, "n_frames": prod["n_frames"]},
                   "provenance": pipeline._provenance(cfg.project_root),
                   "msd_cross_check": water, "solute_com_msd": solute,
                   "viscosity_mPa_s": eta, "viscosity_source": source,
                   "yeh_hummer_correction_cm2_s": correction,
                   "D_solute_com_cm2_s": solute["D_cm2_s"],
                   "D_solute_com_yeh_hummer_cm2_s": (
                       solute["D_cm2_s"] + correction if correction is not None else None)}
        result = output / "results.json"
        result.write_text(json.dumps(summary, indent=2))
    else:
        if sqw is None:
            sqw = pipeline.compute_sqw(cfg, output / "scattering", prod)
        result = pipeline.analyze_results(cfg, output, sqw)["results_json"]
    print(result)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("paths", nargs="+", type=Path,
                   help="results.json files or directories to search")
    p.add_argument("--output", type=Path, help="Analyze one run directory or results.json "
                   "into a new directory. Reuse its saved scattering arrays when available.")
    pipeline.add_fit_arguments(p)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--with-msd", action="store_true", help="Also read the trajectory for MSDs")
    mode.add_argument("--msd-only", action="store_true", help="Calculate molecular and water MSDs only")
    p.add_argument("--selection", help="Recompute scattering for this MDAnalysis selection")
    a = p.parse_args()
    if a.output:
        if len(a.paths) != 1:
            p.error("--output requires one input run directory or results.json")
        analyze_saved(a.paths[0], a.output, a)
        return 0
    if a.with_msd or a.msd_only or pipeline.fit_overrides(a) or a.selection is not None:
        p.error("Supply --output for a new analysis")

    files = []
    for path in a.paths:
        files += sorted(path.rglob("results.json")) if path.is_dir() else [path]
    if not files:
        print("No results.json found", file=sys.stderr)
        return 1
    for f in files:
        try:
            refit(f)
        except (KeyError, ValueError) as exc:
            print(f"\n{f}\n  skipped: {exc}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
