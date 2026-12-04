#!/usr/bin/env python3
"""Re-fit D from existing results.json files, with and without the q = 0 bin.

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

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline import Q_ZERO_TOL, _fit_D  # noqa: E402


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


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("paths", nargs="+", type=Path,
                   help="results.json files or directories to search")
    a = p.parse_args()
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
