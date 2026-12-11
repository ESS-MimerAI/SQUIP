#!/usr/bin/env python
"""Assemble the eight-state-point diffusion table from the saved results.

    python running/build_d_table.py

Reads results.json (all-atom and solute-only analyses) and manifest.json of
each run listed in POINTS and writes
    running/d_table.csv   full precision, SI units (m^2/s)
    running/d_table.md    rounded, 1e-9 m^2/s
Nothing is recomputed. Every D is the mean over contiguous time blocks and
every uncertainty is the standard error over those blocks.
"""
import csv
import math
import json
from pathlib import Path

RUNS = Path(__file__).resolve().parent / "runs"
OUT = Path(__file__).resolve().parent

POINTS = [
    (1, "Glycine", "AMBER99SB-ILDN", "TIP4P-Ew", 300, "p1_glycine_amber99sb_300K_s20261203"),
    (2, "Glycine", "AMBER99SB-ILDN", "TIP4P-Ew", 350, "glycine_amber99sb_tip4pew_350K"),
    (3, "Glycine", "CHARMM27", "TIP3P", 300, "p3_glycine_charmm27_300K_s20261303"),
    (4, "Glycine", "CHARMM27", "TIP3P", 350, "p4_glycine_charmm27_350K_s20261304"),
    (5, "Gly-Gly", "AMBER99SB-ILDN", "TIP4P-Ew", 300, "p5_GG_amber99sb_300K_s20261305"),
    (6, "Gly-Gly", "AMBER99SB-ILDN", "TIP4P-Ew", 350, "p6_GG_amber99sb_350K_s20261306"),
    (7, "Gly-Gly", "CHARMM27", "TIP3P", 300, "p7_GG_charmm27_300K_s20261307"),
    (8, "Gly-Gly", "CHARMM27", "TIP3P", 350, "p8_GG_charmm27_350K_s20261308"),
]
SPECIES = ("total", "all_H", "water_H", "solute_H")
HARD = ("f_incoh_t0_matches_norm", "q_range_covers_qens")


def load(run):
    d = RUNS / run
    allr = json.loads((d / "07_analyze_results_all" / "results.json").read_text())
    sol = json.loads((d / "07_analyze_results" / "results.json").read_text())
    stages = json.loads((d / "manifest.json").read_text())["stages"]
    return allr, sol, stages


def row(point):
    n, mol, ff, water, t_set, run = point
    allr, sol, stages = load(run)
    cfg, prod = allr["config"], stages["production_md"]["result"]
    assert cfg["temperature"] == t_set and cfg["nmol"] == 50, run
    assert allr["n_blocks"] == sol["n_blocks"] == 5, run
    assert allr["solute_com_msd"]["n_molecules"] == cfg["nmol"], run
    out = {"point": n, "molecule": mol, "force_field": ff, "water_model": water,
           "T_set_K": t_set, "run_dir": f"running/runs/{run}", "seed": cfg["seed"],
           "n_solute": cfg["nmol"], "box_nm": prod["box_nm"][0],
           "T_mean_K": prod["mean_T_K"], "P_mean_bar": prod["mean_P_bar"],
           "P_sem_bar": prod["sem_P_bar"], "n_frames": prod["n_frames"],
           "n_blocks": allr["n_blocks"]}
    for s in SPECIES:
        p = sol["species"][s]
        out[f"D_{s}_m2_s"] = p["D_block_mean_m2_s"]
        out[f"D_{s}_sem_m2_s"] = p["D_block_sem_m2_s"]
    w, c = allr["msd_cross_check"]["water_O"], allr["solute_com_msd"]
    out.update(D_water_O_msd_m2_s=w["D_m2_s"], D_water_O_msd_sem_m2_s=w["D_sem_m2_s"],
               D_solute_com_msd_m2_s=c["D_m2_s"], D_solute_com_msd_sem_m2_s=c["D_sem_m2_s"])
    out["hard_checks_pass"] = all(r["checks"][k] for r in (allr, sol) for k in HARD)
    out["coherent_nonneg_soft_check"] = allr["checks"]["sqw_coh_mostly_non_negative"]
    prov = allr["provenance"]
    out.update(git_commit=prov["git_commit"][:7], git_dirty=prov["git_dirty"],
               gromacs=prov["gromacs"], dynasor=prov["dynasor"],
               reproducible=cfg.get("reproducible", False),
               q_max_fit_per_angstrom=allr["fit"]["q_max_fit_per_angstrom"],
               fit_range_ps="-".join(str(v) for v in allr["fit"]["fit_range_ps"]))
    return out


def pm(v, e):
    """value ± error in 1e-9 m^2/s; error to one significant figure, two if it leads with 1."""
    v, e = v * 1e9, e * 1e9
    sig = 2 if f"{e:.1e}"[0] == "1" else 1
    e = float(f"{e:.{sig - 1}e}")
    digits = max(sig - 1 - math.floor(math.log10(e)), 0)
    return f"{v:.{digits}f} ± {e:.{digits}f}"


def main():
    rows = [row(p) for p in POINTS]
    with (OUT / "d_table.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    md = ["| # | Molecule | Force field / water | T (K) | Total | All H | Water H | Solute H "
          "| Water O (MSD) | Solute COM (MSD) |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        md.append("| {point} | {molecule} | {force_field} / {water_model} | {T_set_K} | ".format(**r)
                  + " | ".join(pm(r[f"D_{s}_m2_s"], r[f"D_{s}_sem_m2_s"]) for s in SPECIES)
                  + " | " + pm(r["D_water_O_msd_m2_s"], r["D_water_O_msd_sem_m2_s"])
                  + " | " + pm(r["D_solute_com_msd_m2_s"], r["D_solute_com_msd_sem_m2_s"]) + " |")
    md += ["", "| # | Run directory | Seed | Box (nm) | Mean T (K) | Mean P (bar) | Hard checks |",
           "|---|---|---|---|---|---|---|"]
    for r in rows:
        md.append(f"| {r['point']} | `{r['run_dir']}` | {r['seed']} | {r['box_nm']:.4f} | "
                  f"{r['T_mean_K']:.2f} | {r['P_mean_bar']:.1f} ± {r['P_sem_bar']:.1f} | "
                  f"{'pass' if r['hard_checks_pass'] else 'FAIL'} |")
    (OUT / "d_table.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))
    print({(r["git_commit"], r["git_dirty"], r["gromacs"], r["dynasor"], r["n_frames"]) for r in rows})


if __name__ == "__main__":
    main()
