#!/usr/bin/env python3
"""Collect every results.json of the SQUIP benchmark series into one table.

Searches the plain-Python run directories (``running/runs``) and the
TaskBlaster tree (``running/tree``) by default, or the directories given.

    python running/collect_results.py                    # print the table
    python running/collect_results.py --csv summary.csv  # also write a CSV
    python running/collect_results.py running/tree/glycine_amber99sb_tip4pew_300K

Only the standard library is needed. D values are in cm^2/s. ``D_err`` is the
fit scatter recorded by the pipeline, not a statistical block error.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

# The two checks that the pipeline treats as hard gates.
HARD_CHECKS = ("f_incoh_t0_matches_norm", "q_range_covers_qens")

COLUMNS = [
    "molecule", "forcefield", "water_model", "temperature_K", "selection",
    "prod_ns", "box_nm", "n_frames",
    "D_total", "D_total_err", "D_H", "D_H_err", "D_total_yeh_hummer",
    "D_msd_water_O", "D_solute_com", "D_solute_com_yeh_hummer", "viscosity_mPa_s",
    "viscosity_source", "water_topology", "n_q_fit",
    "hard_checks_ok", "failed_checks",
    "seed", "git_commit", "git_dirty", "gromacs", "dynasor", "MDAnalysis",
    "modified", "path",
]

# Shown in the terminal table (the CSV has every column).
TABLE = [
    ("molecule", "molecule"), ("forcefield", "ff"), ("water_model", "water"),
    ("temperature_K", "T/K"), ("selection", "selection"), ("prod_ns", "ns"),
    ("D_total", "D_total"), ("D_total_err", "+/-"), ("D_H", "D_H"),
    ("D_total_yeh_hummer", "D_tot+YH"), ("D_msd_water_O", "D_MSD(OW)"),
    ("D_solute_com", "D_COM(peptide)"), ("hard_checks_ok", "gates"), ("failed_checks", "failed checks"),
    ("git_commit", "commit"),
]


def _row(path):
    data = json.loads(path.read_text())
    cfg = data.get("config", {})
    sqw = data.get("sqw", {})
    checks = data.get("checks", {})
    prov = data.get("provenance", {})
    msd = data.get("msd_cross_check", {}).get("water_O", {})
    commit = prov.get("git_commit")
    return {
        "molecule": cfg.get("sequence") or cfg.get("molecule"),
        "forcefield": cfg.get("forcefield"),
        "water_model": cfg.get("water_model"),
        "temperature_K": cfg.get("temperature"),
        "selection": "MSD" if data.get("analysis") == "msd" else cfg.get("selection") or "all",
        "prod_ns": cfg.get("prod_ns"),
        "box_nm": sqw.get("box_nm"),
        "n_frames": sqw.get("n_frames"),
        "D_total": data.get("D_total_cm2_s"),
        "D_total_err": data.get("D_total_err_cm2_s"),
        "D_H": data.get("D_H_cm2_s"),
        "D_H_err": data.get("D_H_err_cm2_s"),
        "D_total_yeh_hummer": data.get("D_total_yeh_hummer_cm2_s"),
        "D_msd_water_O": msd.get("D_cm2_s"),
        "D_solute_com": data.get("D_solute_com_cm2_s"),
        "D_solute_com_yeh_hummer": data.get("D_solute_com_yeh_hummer_cm2_s"),
        "viscosity_mPa_s": data.get("viscosity_mPa_s"),
        "viscosity_source": data.get("viscosity_source"),
        "water_topology": data.get("water_topology"),
        "n_q_fit": data.get("n_q_points_total_fit"),
        "hard_checks_ok": all(checks.get(c, False) for c in HARD_CHECKS) if checks else None,
        "failed_checks": ";".join(k for k, ok in checks.items() if not ok),
        "seed": cfg.get("seed"),
        "git_commit": commit[:10] if commit else None,
        "git_dirty": prov.get("git_dirty"),
        "gromacs": prov.get("gromacs"),
        "dynasor": prov.get("dynasor"),
        "MDAnalysis": prov.get("MDAnalysis"),
        "modified": _mtime(path),
        "path": str(path),
    }


def _mtime(path):
    from datetime import datetime
    return datetime.fromtimestamp(path.stat().st_mtime).strftime("%Y-%m-%d %H:%M")


def _fmt(key, value):
    if value is None:
        return "-"
    if isinstance(value, bool):
        return "ok" if value else "FAIL"
    if isinstance(value, float) and (key.startswith("D_") or key == "+/-"):
        return f"{value:.3e}"
    if isinstance(value, float):
        return f"{value:g}"
    return str(value)


def collect(roots):
    rows, errors = [], []
    seen = set()
    for root in roots:
        root = Path(root)
        if not root.exists():
            continue
        for path in sorted(root.rglob("results.json")):
            path = path.resolve()
            if path in seen:
                continue
            seen.add(path)
            try:
                rows.append(_row(path))
            except Exception as exc:  # unreadable or half-written file
                errors.append((path, exc))
    rows.sort(key=lambda r: tuple(str(r[k]) for k in (
        "molecule", "forcefield", "water_model", "temperature_K", "selection", "path")))
    return rows, errors


def print_table(rows):
    cells = [[head for _, head in TABLE]]
    cells += [[_fmt(key, r[key]) for key, _ in TABLE] for r in rows]
    widths = [max(len(row[i]) for row in cells) for i in range(len(TABLE))]
    for n, row in enumerate(cells):
        print("  ".join(c.ljust(w) for c, w in zip(row, widths)).rstrip())
        if n == 0:
            print("  ".join("-" * w for w in widths))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("roots", nargs="*", type=Path,
                   help="directories to search (default: running/runs and running/tree)")
    p.add_argument("--csv", type=Path, help="also write all columns to this CSV file")
    a = p.parse_args()

    roots = a.roots or [HERE / "runs", HERE / "tree"]
    rows, errors = collect(roots)
    for path, exc in errors:
        print(f"warning: skipped {path}: {exc}", file=sys.stderr)
    if not rows:
        print("No results.json found under: " + ", ".join(str(r) for r in roots),
              file=sys.stderr)
        return 1

    print_table(rows)
    print(f"\n{len(rows)} result(s). D in cm^2/s; '+/-' is fit scatter only.")
    if a.csv:
        with open(a.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=COLUMNS)
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {a.csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
