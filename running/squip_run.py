#!/usr/bin/env python
"""Peptide + temperature in, one HDF5 file out, run under TaskBlaster.

    running/squip_run.py "Ala-Gly" 300
    running/squip_run.py AG 350 --prod-ns 1 --register-only

Writes the request to running/requests/<run_id>.json, registers the workflow
(running/workflow.py), runs one TaskBlaster worker on the run's subtree and
reports running/results/<run_id>.h5. Force field and water default to
AMBER99SB-ILDN and TIP4P-Ew. See FULL_RUN_DESIGN.md.

The request files are the campaign definition: every file in
running/requests/ is registered each time. Remove a file to drop a run.
"""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pipeline as P  # noqa: E402


def tb(*args, check=True):
    env = dict(os.environ)
    env["PYTHONPATH"] = f"{HERE}{os.pathsep}{env['PYTHONPATH']}" if env.get("PYTHONPATH") \
        else str(HERE)
    print("+ tb " + " ".join(args), flush=True)
    return subprocess.run(["tb", *args], cwd=HERE, env=env, check=check)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("peptide", help="e.g. Ala-Gly, AG; two or more neutral standard residues")
    p.add_argument("temperature", type=float, help="K")
    p.add_argument("--nmol", type=int, default=50, help="solute molecules (default 50)")
    p.add_argument("--box-nm", type=float, default=5.4, help="initial box edge (default 5.4)")
    p.add_argument("--prod-ns", type=float, default=10.0)
    p.add_argument("--seed", type=int, help="default: derived from the state point")
    p.add_argument("--replicate", type=int, default=0,
                   help="replicate index; changes the derived seed")
    p.add_argument("--forcefield", default="amber99sb")
    p.add_argument("--water-model", default=None, help="default: the force field's own")
    p.add_argument("--reproducible", action="store_true", help="mdrun -reprod")
    p.add_argument("--register-only", action="store_true",
                   help="write the request and register the tasks; do not run")
    a = p.parse_args()

    try:
        seq = P.normalise_sequence(a.peptide)
    except ValueError as exc:
        sys.exit(f"Request refused: {exc}")
    request = {"sequence": seq, "temperature": a.temperature, "nmol": a.nmol,
               "box_nm": a.box_nm, "prod_ns": a.prod_ns, "forcefield": a.forcefield,
               "reproducible": a.reproducible}
    if a.water_model:
        request["water_model"] = a.water_model
    probe = P.RunConfig(**request)
    request["water_model"] = probe.water_model
    request["seed"] = a.seed if a.seed is not None else P.default_seed(
        seq, probe.forcefield, probe.water_model, a.temperature, a.replicate)
    cfg = P.RunConfig(**request)
    try:
        cfg.validate()
    except ValueError as exc:
        sys.exit(f"Request refused: {exc}")

    requests = HERE / "requests"
    requests.mkdir(exist_ok=True)
    req_file = requests / f"{cfg.run_id}.json"
    if req_file.exists() and json.loads(req_file.read_text()) != request:
        sys.exit(f"{req_file} exists with different settings; remove it or change the seed")
    req_file.write_text(json.dumps(request, indent=2) + "\n")
    print(f"Run      : {cfg.run_id}")
    print(f"Request  : {req_file}")
    print(f"System   : {cfg.nmol} x {seq} in a {cfg.box_nm_eff:g} nm box, "
          f"{cfg.forcefield}/{cfg.water_model}, {cfg.temperature:g} K, "
          f"{cfg.prod_ns:g} ns, seed {cfg.seed}")

    if not (HERE / ".taskblaster").exists():
        tb("init", "tasks")
    tb("workflow", "workflow.py")
    tree = f"tree/{cfg.run_id}"
    if a.register_only:
        tb("ls", tree)
        print(f"Registered. To run: cd {HERE} && ./tb.sh run {tree}")
        return
    tb("run", tree, check=False)
    tb("ls", tree, check=False)
    out = HERE / "results" / f"{cfg.run_id}.h5"
    if out.is_file():
        print(f"\nDONE: {out}")
    else:
        sys.exit(f"\nNo HDF5 file was produced. Failed task and its log: "
                 f"cd {HERE} && ./tb.sh ls {tree}   (then ./tb.sh view <task>)")


if __name__ == "__main__":
    main()
