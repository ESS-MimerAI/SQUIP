#!/usr/bin/env python
"""Re-run only the scattering analysis (stages 6-7) on a finished MD run.

    python running/reanalyse_point.py <run_dir>

For run directories made before the current analysis code. It never runs or
invalidates an MD stage: stages 1-5 are taken from manifest.json as they are,
and the script stops if the production trajectory is missing. (Going through
pipeline.py instead would re-run MD whenever an old manifest lacks a newer
cache key, and overwrite the trajectory.)

Steps, same order as running/run_point.sh:
  1. move the old 06/07 directories to <run_dir>/pre_change/
  2. all-atom compute_sqw + analyze_results -> 07_analyze_results_all (copy)
  3. solute-only compute_sqw + analyze_results -> 07_analyze_results
  4. row check (hard checks, solute count, block errors, species split)
Progress goes to <run_dir>/../<name>.reanalysis.status.
"""
import json
import logging
import shutil
import sys
from dataclasses import asdict, fields, replace
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pipeline as P  # noqa: E402

MD_STAGES = ("prepare_system", "energy_minimize", "nvt_equilibrate",
             "npt_equilibrate", "production_md")


def main():
    run = Path(sys.argv[1]).resolve()
    status = run.parent / f"{run.name}.reanalysis.status"
    status.unlink(missing_ok=True)

    def mark(phase, state, extra=""):
        with status.open("a") as fh:
            fh.write(f"{phase}: {state} {datetime.now():%F %T} {extra}".rstrip() + "\n")

    manifest_path = run / "manifest.json"
    stages = json.loads(manifest_path.read_text())["stages"]
    for name in MD_STAGES:
        if name not in stages or not P._outputs_present(stages[name]["result"]):
            sys.exit(f"{name}: missing from manifest or outputs absent; refusing to continue")
    prod = stages["production_md"]["result"]

    stored = json.loads((run / "config.json").read_text())
    known = {f.name for f in fields(P.RunConfig)}
    kwargs = {k: v for k, v in stored.items() if k in known and k != "project_root"}
    kwargs.update(selection="", n_blocks=5)
    base = P.RunConfig(**kwargs)
    base.validate()

    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s [%(name)s] %(message)s",
                        handlers=[logging.StreamHandler(),
                                  logging.FileHandler(run / "run.log")])
    log = logging.getLogger("squip.reanalyse")
    log.info("Re-analysis of %s with the current analysis code; MD stages untouched", run)

    backup = run / "pre_change"
    if backup.exists():
        sys.exit(f"{backup} already exists; this run was re-analysed before")
    backup.mkdir()
    for d in ("06_compute_sqw", "07_analyze_results", "07_analyze_results_all"):
        if (run / d).exists():
            shutil.move(str(run / d), str(backup / d))
    shutil.copy2(manifest_path, backup / "manifest.json")
    shutil.copy2(run / "config.json", backup / "config.json")

    for phase, selection in (("ANALYSIS_ALL", ""), ("ANALYSIS_SOLUTE", P.PEPTIDE_SELECTION)):
        cfg = replace(base, selection=selection)
        try:
            sqw = P.compute_sqw(cfg, run / "06_compute_sqw", prod)
            stages["compute_sqw"] = {
                "params": {k: getattr(cfg, k) for k in P.STAGE_PARAMS["compute_sqw"]},
                "result": sqw}
            res = P.analyze_results(cfg, run / "07_analyze_results", sqw)
            stages["analyze_results"] = {
                "params": {k: getattr(cfg, k) for k in P.STAGE_PARAMS["analyze_results"]},
                "result": res}
        except Exception as exc:  # record, then show the traceback
            mark(phase, "FAILED", repr(exc))
            mark("OVERALL", "FAILED")
            raise
        manifest_path.write_text(json.dumps({"stages": stages}, indent=2,
                                            default=P._json_default))
        cfg_dict = {k: str(v) if isinstance(v, Path) else v for k, v in asdict(cfg).items()}
        (run / "config.json").write_text(json.dumps(cfg_dict, indent=2))
        if not selection:
            shutil.copytree(run / "07_analyze_results", run / "07_analyze_results_all")
        mark(phase, "DONE")

    bad = []
    for d in ("07_analyze_results_all", "07_analyze_results"):
        r = json.loads((run / d / "results.json").read_text())
        for c in ("f_incoh_t0_matches_norm", "q_range_covers_qens"):
            if not r["checks"].get(c):
                bad.append(f"{d}: {c}")
        n = r.get("solute_com_msd", {}).get("n_molecules")
        if n != r["config"]["nmol"]:
            bad.append(f"{d}: {n} solute molecules, expected {r['config']['nmol']}")
        if r.get("n_blocks", 1) < 2:
            bad.append(f"{d}: no block errors")
    sp = r.get("species") or {}
    if "error" in sp or "water_H" not in sp:
        bad.append("species row: " + str(sp.get("error", "missing")))
    if bad:
        mark("ROW_CHECK", "FAILED", "; ".join(bad))
        mark("OVERALL", "FAILED")
        sys.exit(1)
    mark("ROW_CHECK", "DONE")
    mark("OVERALL", "DONE")


if __name__ == "__main__":
    main()
