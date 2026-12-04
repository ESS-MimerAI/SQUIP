#!/usr/bin/env python3
"""SQUIP end-to-end benchmark pipeline: (peptide, forcefield, water, T) -> S(q,w), D.

First benchmark point: glycine zwitterion / AMBER99SB-ILDN / TIP4P-Ew / 300 K.

Stages (each runs in its own subdirectory and returns a dict of absolute paths):

    1 prepare_system     pdb2gmx -> insert-molecules -> solvate -> genion check
    2 energy_minimize    steepest descent
    3 nvt_equilibrate    100 ps NVT at T
    4 npt_equilibrate    200 ps NPT (C-rescale) at T, 1 bar -> mean box
    5 production_md      scale to mean box, brief NVT re-equil, NVT production
    6 compute_sqw        Dynasor S(q,w) / F(q,t) on the constant-cell trajectory
    7 analyze_results    validation, Gamma(q), D (H-only + total), error, plots

Production is NVT at the mean NPT box, so Dynasor reads prod.xtc directly:
the cell is exactly constant, there is no barostat in the dynamics, and no
trajectory-conditioning copies are needed (see DESIGN.md).

Run as a script:

    python running/pipeline.py --dry-run          # plan + disk estimate only
    python running/pipeline.py                    # full run with defaults

The same stage functions are wrapped by running/tasks.py for TaskBlaster.
"""

import argparse
import json
import logging
import os
import re
import shutil
import subprocess
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

logger = logging.getLogger("squip.pipeline")

PROJECT_ROOT = Path(__file__).resolve().parent.parent

# Empirical compressed-xtc size: ~47 GB / 666667 frames / 20740 atoms
# (docs/design/INCREASED_TIMESTEP.md), rounded up for safety.
BYTES_PER_ATOM_FRAME = 3.6
DISK_MARGIN_GB = 5.0

SUPPORTED_MOLECULES = {"glycine"}
SUPPORTED_FORCEFIELDS = {"amber99sb"}
# pdb2gmx water key -> gmx solvate -cs coordinate file. GROMACS ships only
# spc216.gro, tip4p.gro, tip5p.gro; all 3-site models use the spc216 geometry.
SOLVATE_CS = {"tip4pew": "tip4p", "tip4p": "tip4p", "tip5p": "tip5p",
              "tip3p": "spc216", "spc": "spc216", "spce": "spc216"}

HBAR_MEV_PS = 0.6582119514
# |q| (1/Angstrom) below this is Dynasor's q = 0 (Gamma-point) bin: its centre
# can round to ~+1e-17, and F_s(0,t) is constant (Gamma = 0), so it must never
# enter the D fit or the q-range check. Real |q| starts at 2*pi/L ~ 0.12 1/A.
Q_ZERO_TOL = 1e-6
XI_YEH_HUMMER = 2.837297
ETA_WATER_PA_S = 0.7e-3  # approx TIP4P-Ew shear viscosity; see DESIGN.md


@dataclass
class RunConfig:
    project_root: Path = PROJECT_ROOT
    molecule: str = "glycine"
    forcefield: str = "amber99sb"
    water_model: str = "tip4pew"
    temperature: float = 300.0
    nmol: int = 50
    box_nm: float = 5.4
    prod_ns: float = 10.0
    frame_fs: float = 100.0
    dt_fs: float = 2.0
    ntomp: int = 12
    seed: int = 20261203
    window_ps: float = 60.0
    window_step: int = 0      # 0 -> non-overlapping (== window_size in frames)
    q_max: float = 2.5
    max_q_points: int = 500
    num_q_bins: int = 30
    disk_budget_gb: float = 40.0
    keep_intermediates: bool = False
    selection: str = ""       # optional MDAnalysis selection for scattering groups
    msd_check: bool = True    # advisory MDAnalysis MSD cross-check of D (water O)

    def validate(self):
        if self.molecule not in SUPPORTED_MOLECULES:
            raise NotImplementedError(
                f"molecule '{self.molecule}' is not wired up yet; "
                f"supported: {sorted(SUPPORTED_MOLECULES)} (see DESIGN.md, Extensions)")
        if self.forcefield not in SUPPORTED_FORCEFIELDS:
            raise NotImplementedError(
                f"forcefield '{self.forcefield}' is not wired up yet; "
                f"supported: {sorted(SUPPORTED_FORCEFIELDS)}")
        if self.water_model not in SOLVATE_CS:
            raise ValueError(f"unknown water model '{self.water_model}'")
        if self.temperature <= 0:
            raise ValueError("temperature must be positive")
        if abs(self.frame_fs / self.dt_fs - round(self.frame_fs / self.dt_fs)) > 1e-9:
            raise ValueError("frame_fs must be an integer multiple of dt_fs")
        if self.prod_ns <= 0 or self.nmol < 1 or self.box_nm <= 0:
            raise ValueError("prod_ns, nmol, box_nm must be positive")

    @property
    def tag(self):
        return f"{self.molecule}_{self.forcefield}_{self.water_model}_{self.temperature:g}K"

    @property
    def prefix(self):
        sel = self.selection.strip()
        sel_tag = "" if not sel else ("_solute" if sel == "not resname SOL" else "_sel")
        return f"{self.molecule}_{self.forcefield}_{self.water_model}_{self.temperature:g}K{sel_tag}"

    @property
    def nsteps_prod(self):
        return int(round(self.prod_ns * 1e6 / self.dt_fs))

    @property
    def nstxout_compressed(self):
        return int(round(self.frame_fs / self.dt_fs))


# Parameters each stage's OUTPUT depends on (upstream changes cascade separately).
# ntomp / disk_budget_gb / keep_intermediates / project_root are excluded: they
# affect performance or housekeeping, not the science, so changing them on resume
# does not invalidate cached stages.
STAGE_PARAMS = {
    "prepare_system": ("molecule", "forcefield", "water_model", "nmol", "box_nm", "seed"),
    "energy_minimize": (),
    # seed: gen_seed (NVT) and ld-seed (V-rescale / C-rescale noise, all MD stages).
    # It must be listed per stage, not only via the upstream cascade: TaskBlaster
    # tasks receive only these keys, so a missing seed would fall back to the default.
    "nvt_equilibrate": ("temperature", "seed"),
    "npt_equilibrate": ("temperature", "seed"),
    "production_md": ("temperature", "prod_ns", "frame_fs", "dt_fs", "seed"),
    "compute_sqw": ("window_ps", "window_step", "q_max", "max_q_points",
                    "num_q_bins", "selection"),
    "analyze_results": ("window_ps", "window_step", "q_max", "max_q_points",
                        "num_q_bins", "selection"),
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _find_gmx():
    gmx = shutil.which("gmx")
    if not gmx:
        raise FileNotFoundError("GROMACS 'gmx' not found on PATH")
    return gmx


def _run_gmx(args, input_text=None, cwd=None, stream_log=None):
    cmd = [_find_gmx()] + [str(a) for a in args]
    logger.info("Running: %s", " ".join(cmd))
    if stream_log is not None:
        with open(stream_log, "w") as fh:
            proc = subprocess.run(cmd, input=input_text, text=True,
                                  stdout=fh, stderr=subprocess.STDOUT, cwd=cwd)
        out = Path(stream_log).read_text(errors="replace")
    else:
        proc = subprocess.run(cmd, input=input_text, text=True,
                              capture_output=True, cwd=cwd)
        out = (proc.stdout or "") + (proc.stderr or "")
    if proc.returncode != 0:
        raise RuntimeError(
            f"gmx failed (rc={proc.returncode}): gmx {' '.join(map(str, args))}\n"
            f"--- output tail ---\n{out[-3000:]}")
    return out


def _mdrun(deffnm, cwd, ntomp, cpi=None):
    args = ["mdrun", "-v", "-deffnm", str(deffnm), "-ntmpi", "1", "-ntomp", str(ntomp)]
    if cpi:
        args += ["-cpi", str(cpi)]
    _run_gmx(args, cwd=cwd, stream_log=Path(cwd) / f"{Path(deffnm).name}.mdrun.out")


def _write(path, content):
    Path(path).write_text(content)


def _json_default(o):
    return o.item() if hasattr(o, "item") else str(o)


def _n_atoms_gro(gro):
    with open(gro) as fh:
        fh.readline()
        return int(fh.readline().strip())


def _free_gb(path):
    return shutil.disk_usage(path).free / 1e9


def _check_disk(path, needed_gb, budget_gb=None):
    free = _free_gb(path)
    logger.info("Disk check: %.1f GB free, need %.1f GB (+%.1f GB margin)",
                free, needed_gb, DISK_MARGIN_GB)
    if free < needed_gb + DISK_MARGIN_GB:
        raise RuntimeError(
            f"Not enough disk: {free:.1f} GB free at {path}, "
            f"need {needed_gb:.1f} GB + {DISK_MARGIN_GB:.1f} GB margin")
    if budget_gb is not None and needed_gb > budget_gb:
        raise RuntimeError(
            f"Projected footprint {needed_gb:.1f} GB exceeds disk budget "
            f"{budget_gb:.1f} GB; shorten --prod-ns or raise --frame-fs")


def _fix_topology_includes(top, ff_dir, workdir):
    """Point ff/posre includes at the stage-local copy (absolute paths)."""
    content = Path(top).read_text()
    abs_ff = str(Path(ff_dir).resolve()).replace("\\", "/")
    content = content.replace("./amber99sb-ildn.ff/", abs_ff + "/")
    content = content.replace('"amber99sb-ildn.ff/', f'"{abs_ff}/')
    posre = str((Path(workdir) / "posre.itp").resolve())
    content = re.sub(r'#include\s+"posre\.itp"', f'#include "{posre}"', content)
    Path(top).write_text(content)


def _set_solute_count(top, count):
    lines = Path(top).read_text().splitlines()
    in_mols = False
    for i, line in enumerate(lines):
        stripped = line.strip()
        if stripped.startswith("["):
            in_mols = stripped.replace(" ", "").lower() == "[molecules]"
            continue
        if in_mols and stripped and not stripped.startswith((";", "#")):
            name = stripped.split()[0]
            lines[i] = f"{name:<20s} {count}"
            Path(top).write_text("\n".join(lines) + "\n")
            return
    raise RuntimeError(f"No [ molecules ] entry found in {top}")


def _energy_series(edr, term, begin_ps):
    xvg = Path(edr).parent / f"{term.lower()}.xvg"
    _run_gmx(["energy", "-f", str(edr), "-o", str(xvg), "-b", str(begin_ps)],
             input_text=f"{term}\n0\n")
    vals = [float(l.split()[1]) for l in xvg.read_text().splitlines()
            if l.strip() and not l.startswith(("#", "@"))]
    if not vals:
        raise RuntimeError(f"gmx energy produced no data for {term} in {edr}")
    return vals


def _energy_average(edr, term, begin_ps):
    vals = _energy_series(edr, term, begin_ps)
    return sum(vals) / len(vals)


def _provenance(project_root):
    """Code and tool versions, recorded in results.json for the collector."""
    def _out(cmd, cwd=None):
        try:
            return subprocess.run(cmd, capture_output=True, text=True, cwd=cwd,
                                  timeout=30).stdout
        except Exception:
            return ""
    prov = {"git_commit": _out(["git", "rev-parse", "HEAD"], project_root).strip() or None,
            "git_dirty": bool(_out(["git", "status", "--porcelain", "-uno"],
                                   project_root).strip())}
    m = re.search(r"GROMACS version:\s+(\S+)", _out([_find_gmx(), "--version"]))
    prov["gromacs"] = m.group(1) if m else None
    for mod in ("dynasor", "MDAnalysis", "numpy", "scipy"):
        try:
            prov[mod] = __import__(mod).__version__
        except Exception:
            prov[mod] = None
    return prov


def _add_scripts_sqw_to_path(project_root):
    d = str(Path(project_root) / "scripts" / "sqw")
    if d not in sys.path:
        sys.path.insert(0, d)


# ---------------------------------------------------------------------------
# MDP templates (parameterised by T / length / cadence; mirror inputs/mdp)
# ---------------------------------------------------------------------------

_MDP_COMMON = """\
cutoff-scheme = Verlet
nstlist     = 10
rlist       = 1.2
coulombtype = PME
rcoulomb    = 1.2
pme_order   = 4
fourierspacing = 0.12
vdwtype     = Cut-off
rvdw        = 1.2
DispCorr    = EnerPres
pbc         = xyz
"""


def _em_mdp():
    return f"""\
integrator  = steep
nsteps      = 50000
emtol       = 1000.0
emstep      = 0.01
nstxout     = 0
nstvout     = 0
nstenergy   = 500
nstlog      = 500
{_MDP_COMMON}"""


# ld-seed offsets from cfg.seed, one per MD stage, so the stages do not replay
# the same thermostat/barostat noise stream. Without ld-seed GROMACS draws a
# random seed (ld-seed = -1) and the run is not reproducible from cfg.seed.
LD_SEED_OFFSET = {"nvt": 0, "npt": 1, "reequil": 2, "prod": 3}


def _nvt_mdp(temperature, nsteps, seed, ld_seed, tau_t=0.1, gen_vel=True,
             compressed=1000):
    gv = f"gen_vel = yes\ngen_temp = {temperature}\ngen_seed = {seed}" if gen_vel \
        else "gen_vel = no"
    return f"""\
integrator  = md
dt          = 0.002
nsteps      = {nsteps}
nstlog      = 500
nstenergy   = 500
nstxout-compressed = {compressed}
{_MDP_COMMON}
tcoupl      = V-rescale
tc-grps     = System
tau_t       = {tau_t}
ref_t       = {temperature}
pcoupl      = no
{gv}
ld-seed     = {ld_seed}
constraints = h-bonds
constraint_algorithm = LINCS
"""


def _npt_mdp(temperature, ld_seed):
    # C-rescale barostat: robust right after NVT (Parrinello-Rahman rings).
    return f"""\
integrator  = md
dt          = 0.002
nsteps      = 100000
nstlog      = 500
nstenergy   = 500
nstxout-compressed = 1000
{_MDP_COMMON}
tcoupl      = V-rescale
tc-grps     = System
tau_t       = 0.1
ref_t       = {temperature}
pcoupl      = C-rescale
pcoupltype  = isotropic
tau_p       = 1.0
ref_p       = 1.0
compressibility = 4.5e-5
gen_vel     = no
ld-seed     = {ld_seed}
constraints = h-bonds
constraint_algorithm = LINCS
"""


def _prod_mdp(cfg):
    # NVT production at the fixed mean box: no barostat in the dynamics.
    return f"""\
integrator  = md
dt          = {cfg.dt_fs / 1000.0}
nsteps      = {cfg.nsteps_prod}
nstlog      = 5000
nstenergy   = 5000
nstxout     = 0
nstvout     = 0
nstxout-compressed = {cfg.nstxout_compressed}
compressed-x-grps = System
{_MDP_COMMON.replace('nstlist     = 10', 'nstlist     = 20')}
vdw-modifier = Potential-shift
tcoupl      = V-rescale
tc-grps     = System
tau_t       = 0.5
ref_t       = {cfg.temperature}
pcoupl      = no
gen_vel     = no
ld-seed     = {cfg.seed + LD_SEED_OFFSET["prod"]}
constraints          = h-bonds
constraint_algorithm = LINCS
lincs_iter           = 2
lincs_order          = 4
comm-mode   = Linear
nstcomm     = 100
"""


# ---------------------------------------------------------------------------
# Stage 1: system preparation
# ---------------------------------------------------------------------------

def prepare_system(cfg, workdir):
    cfg.validate()
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    root = Path(cfg.project_root)
    ff_src = root / "amber99sb-ildn.ff"
    ff_dst = workdir / "amber99sb-ildn.ff"
    if ff_dst.exists():
        shutil.rmtree(ff_dst)
    shutil.copytree(ff_src, ff_dst)
    shutil.copy(root / "residuetypes.dat", workdir / "residuetypes.dat")

    input_pdb = root / "inputs" / "structures" / f"{cfg.molecule}_zw_amber.pdb"
    if not input_pdb.is_file():
        raise FileNotFoundError(input_pdb)

    wm_lines = (ff_dst / "watermodels.dat").read_text().splitlines()
    water_idx = next((i for i, l in enumerate(wm_lines, 1)
                      if l.split() and l.split()[0] == cfg.water_model), None)
    if water_idx is None:
        raise RuntimeError(f"{cfg.water_model} not in watermodels.dat")

    _run_gmx(["pdb2gmx", "-f", str(input_pdb),
              "-o", "peptide.gro", "-p", "topol.top",
              "-ff", "amber99sb-ildn", "-water", "select", "-ignh"],
             input_text=f"{water_idx}\n", cwd=workdir)

    out = _run_gmx(["insert-molecules", "-ci", "peptide.gro",
                    "-nmol", str(cfg.nmol), "-seed", str(cfg.seed),
                    "-box", str(cfg.box_nm), str(cfg.box_nm), str(cfg.box_nm),
                    "-o", "box.gro"], cwd=workdir)
    m = re.search(r"Added\s+(\d+)\s+molecules", out)
    if not m:
        raise RuntimeError(f"Could not parse insert-molecules output:\n{out[-2000:]}")
    inserted = int(m.group(1))
    if inserted < cfg.nmol:
        raise RuntimeError(
            f"Only {inserted}/{cfg.nmol} molecules fit in the {cfg.box_nm} nm box; "
            "concentration is part of the state point — enlarge --box-nm or reduce --nmol")
    _set_solute_count(workdir / "topol.top", inserted)

    _run_gmx(["solvate", "-cp", "box.gro", "-cs", SOLVATE_CS[cfg.water_model],
              "-o", "solvated.gro", "-p", "topol.top"], cwd=workdir)
    # Point includes at the stage-local ff copy so a resumed run is insulated
    # from later edits to the repo force field.
    _fix_topology_includes(workdir / "topol.top", ff_dst, workdir)

    _write(workdir / "ions.mdp", "integrator = steep\nnsteps = 0\n" + _MDP_COMMON)
    out = _run_gmx(["grompp", "-f", "ions.mdp", "-c", "solvated.gro",
                    "-p", "topol.top", "-o", "ions.tpr", "-maxwarn", "1"],
                   cwd=workdir)
    if "non-zero total charge" in out:
        logger.info("System carries net charge; genion will neutralise")
    _run_gmx(["select", "-s", "ions.tpr", "-select", "resname SOL",
              "-on", "sol.ndx"], cwd=workdir)
    _run_gmx(["genion", "-s", "ions.tpr", "-n", "sol.ndx",
              "-o", "neutral.gro", "-p", "topol.top",
              "-pname", "NA", "-nname", "CL", "-neutral"],
             input_text="0\n", cwd=workdir)

    n_atoms = _n_atoms_gro(workdir / "neutral.gro")
    logger.info("System prepared: %d solute molecules, %d atoms, seed %d",
                inserted, n_atoms, cfg.seed)
    return {"gro": str(workdir / "neutral.gro"),
            "top": str(workdir / "topol.top"),
            "n_atoms": n_atoms, "n_solute": inserted}


# ---------------------------------------------------------------------------
# Stages 2-4: minimisation and equilibration
# ---------------------------------------------------------------------------

def energy_minimize(cfg, workdir, system):
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    _write(workdir / "em.mdp", _em_mdp())
    _run_gmx(["grompp", "-f", "em.mdp", "-c", system["gro"],
              "-p", system["top"], "-o", "em.tpr", "-maxwarn", "0"], cwd=workdir)
    _mdrun(workdir / "em", workdir, cfg.ntomp)
    log = (workdir / "em.log").read_text()
    # "converged to machine precision ... but did not reach Fmax" also contains
    # "Steepest Descents converged"; match the success message specifically.
    if "converged to Fmax <" not in log:
        raise RuntimeError("Energy minimisation did not converge to Fmax < 1000")
    logger.info("Energy minimisation converged")
    return {"gro": str(workdir / "em.gro"), "top": system["top"]}


def nvt_equilibrate(cfg, workdir, em_result):
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    _write(workdir / "nvt.mdp", _nvt_mdp(cfg.temperature, 50000, cfg.seed,
                                         ld_seed=cfg.seed + LD_SEED_OFFSET["nvt"]))
    _run_gmx(["grompp", "-f", "nvt.mdp", "-c", em_result["gro"],
              "-p", em_result["top"], "-o", "nvt.tpr", "-maxwarn", "0"], cwd=workdir)
    _mdrun(workdir / "nvt", workdir, cfg.ntomp)
    t_avg = _energy_average(workdir / "nvt.edr", "Temperature", begin_ps=50)
    logger.info("NVT mean T (last 50 ps): %.2f K (target %.1f K)", t_avg, cfg.temperature)
    if abs(t_avg - cfg.temperature) > 2.0:
        raise RuntimeError(f"NVT temperature {t_avg:.2f} K off target by >2 K")
    return {"gro": str(workdir / "nvt.gro"), "cpt": str(workdir / "nvt.cpt"),
            "top": em_result["top"]}


def npt_equilibrate(cfg, workdir, nvt_result):
    import MDAnalysis as mda

    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    _write(workdir / "npt.mdp", _npt_mdp(cfg.temperature,
                                         ld_seed=cfg.seed + LD_SEED_OFFSET["npt"]))
    _run_gmx(["grompp", "-f", "npt.mdp", "-c", nvt_result["gro"],
              "-t", nvt_result["cpt"], "-p", nvt_result["top"],
              "-o", "npt.tpr", "-maxwarn", "0"], cwd=workdir)
    _mdrun(workdir / "npt", workdir, cfg.ntomp)
    rho = _energy_average(workdir / "npt.edr", "Density", begin_ps=100)
    pres = _energy_average(workdir / "npt.edr", "Pressure", begin_ps=100)
    logger.info("NPT mean density (last 100 ps): %.1f kg/m^3, mean P: %.1f bar", rho, pres)
    if not 950.0 < rho < 1060.0:
        logger.warning("Density %.1f kg/m^3 outside 950-1060; inspect npt.edr", rho)

    # Mean box over the second half of the NPT trajectory (Angstrom -> nm).
    # Copy each frame's dimensions: MDAnalysis reuses one Timestep buffer, so
    # dimensions[:3] is a view that would alias to the last frame otherwise.
    u = mda.Universe(str(workdir / "npt.tpr"), str(workdir / "npt.xtc"))
    n = len(u.trajectory)
    dims = np.array([u.trajectory[i].dimensions[:3].copy() for i in range(n // 2, n)])
    mean_box_nm = (dims.mean(axis=0) / 10.0).tolist()
    logger.info("Mean NPT box (2nd half): %s nm", [f"{v:.4f}" for v in mean_box_nm])
    return {"gro": str(workdir / "npt.gro"), "cpt": str(workdir / "npt.cpt"),
            "top": nvt_result["top"], "density": rho, "mean_box_nm": mean_box_nm}


# ---------------------------------------------------------------------------
# Stage 5: NVT production at the mean box (disk-guarded, restartable)
# ---------------------------------------------------------------------------

def estimate_footprint(cfg, n_atoms):
    """NVT production writes one trajectory; no conditioning copies."""
    n_frames = cfg.nsteps_prod // cfg.nstxout_compressed + 1
    raw_gb = n_frames * n_atoms * BYTES_PER_ATOM_FRAME / 1e9
    return raw_gb, raw_gb


def _scale_gro_to_box(gro_in, gro_out, box_nm):
    import MDAnalysis as mda
    u = mda.Universe(str(gro_in))
    old = u.dimensions[:3] / 10.0
    scale = np.asarray(box_nm) / old
    u.atoms.positions = u.atoms.positions * scale
    u.dimensions = [box_nm[0] * 10, box_nm[1] * 10, box_nm[2] * 10, 90.0, 90.0, 90.0]
    u.atoms.write(str(gro_out))
    return scale


PROD_INPUTS_FILE = "prod_inputs.json"


def _sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _production_inputs(cfg, npt_result):
    """Everything a production run is built from; JSON-round-trip stable."""
    return {
        "params": {k: getattr(cfg, k) for k in STAGE_PARAMS["production_md"]},
        "mean_box_nm": [float(v) for v in npt_result["mean_box_nm"]],
        "npt_gro_sha256": _sha256(npt_result["gro"]),
        "top_sha256": _sha256(npt_result["top"]),
    }


def production_md(cfg, workdir, npt_result, n_atoms, force=False):
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    raw_gb, peak_gb = estimate_footprint(cfg, n_atoms)
    logger.info("Production plan: %.1f ns NVT, %d steps, frame every %.0f fs "
                "-> %.2f GB (single trajectory)",
                cfg.prod_ns, cfg.nsteps_prod, cfg.frame_fs, raw_gb)
    _check_disk(workdir, peak_gb, cfg.disk_budget_gb)

    box = npt_result["mean_box_nm"]
    prod_tpr = workdir / "prod.tpr"
    prod_cpt = workdir / "prod.cpt"
    prod_xtc = workdir / "prod.xtc"
    inputs_path = workdir / PROD_INPUTS_FILE
    expected = cfg.nsteps_prod // cfg.nstxout_compressed + 1
    inputs = _production_inputs(cfg, npt_result)

    # Continue with -cpi ONLY an interrupted (incomplete) production that was
    # started from exactly these inputs (same production params, same NPT end
    # state and topology). Anything else gets a fresh run:
    #  - a complete checkpoint: -cpi would silently reuse the old trajectory (§12.2);
    #  - different/unknown inputs: -cpi would continue a run of another state
    #    point (e.g. after --prod-ns, --seed or an upstream re-run) (§12.8).
    resume = False
    if not force and prod_cpt.exists() and prod_tpr.exists() and prod_xtc.exists():
        stored = json.loads(inputs_path.read_text()) if inputs_path.exists() else None
        if stored != inputs:
            logger.warning("Existing prod.cpt was started from different (or unrecorded) "
                           "inputs; discarding it and running production fresh")
        else:
            import MDAnalysis as mda
            n_frames = len(mda.Universe(str(prod_tpr), str(prod_xtc)).trajectory)
            resume = n_frames < expected - 1
    if resume:
        logger.info("Found incomplete prod.cpt from the same inputs — continuing with -cpi")
        _mdrun(workdir / "prod", workdir, cfg.ntomp, cpi=prod_cpt)
    else:
        # Fresh run: clear old production outputs, GROMACS #backups# and stale
        # MDAnalysis offset caches.
        for f in (list(workdir.glob("prod.*")) + list(workdir.glob("#prod.*"))
                  + list(workdir.glob(".prod.xtc_offsets*"))):
            f.unlink()
        # Record the inputs before mdrun starts, so an interrupted run can be
        # recognised (and only then resumed) next time.
        _write(inputs_path, json.dumps(inputs, indent=2))
        # Scale the final NPT frame affinely to the mean box, brief NVT re-equil.
        scaled = workdir / "scaled.gro"
        scale = _scale_gro_to_box(npt_result["gro"], scaled, box)
        logger.info("Scaled positions to mean box (factors %s)",
                    [f"{s:.5f}" for s in scale])
        _write(workdir / "reequil.mdp",
               _nvt_mdp(cfg.temperature, 10000, cfg.seed,
                        ld_seed=cfg.seed + LD_SEED_OFFSET["reequil"], gen_vel=False))
        # No -t here: a checkpoint's box overrides the -c gro box, which would
        # undo the affine scaling to the mean box. scaled.gro carries positions,
        # velocities and the correct (mean) box; gen_vel=no reads those velocities.
        _run_gmx(["grompp", "-f", "reequil.mdp", "-c", str(scaled),
                  "-p", npt_result["top"],
                  "-o", "reequil.tpr", "-maxwarn", "0"], cwd=workdir)
        _mdrun(workdir / "reequil", workdir, cfg.ntomp)

        _write(workdir / "prod.mdp", _prod_mdp(cfg))
        _run_gmx(["grompp", "-f", "prod.mdp", "-c", str(workdir / "reequil.gro"),
                  "-t", str(workdir / "reequil.cpt"), "-p", npt_result["top"],
                  "-o", "prod.tpr", "-maxwarn", "0"], cwd=workdir)
        # Fail fast: catch a wrong box before spending hours on mdrun.
        _assert_box(prod_tpr, box)
        _mdrun(workdir / "prod", workdir, cfg.ntomp)

    gate = _production_gate(cfg, workdir, n_atoms, box)
    xtc = workdir / "prod.xtc"
    logger.info("Production complete: %s (%.2f GB)", xtc, xtc.stat().st_size / 1e9)
    return {"xtc": str(xtc), "tpr": str(prod_tpr),
            "gro": str(workdir / "prod.gro"), "cpt": str(prod_cpt),
            "edr": str(workdir / "prod.edr"), "top": npt_result["top"],
            "box_nm": box, **gate}


def _assert_box(tpr, mean_box_nm, atol=1e-3):
    """Hard check: the production box must equal the intended mean NPT box."""
    import MDAnalysis as mda
    box = mda.Universe(str(tpr)).dimensions[:3] / 10.0
    if not np.allclose(box, np.asarray(mean_box_nm), atol=atol):
        raise RuntimeError(
            f"Production box {box.tolist()} nm != mean NPT box "
            f"{list(mean_box_nm)} nm (atol {atol} nm) — wrong state point")
    logger.info("Box check OK: %s nm", [f"{v:.5f}" for v in box])


def _production_gate(cfg, workdir, n_atoms, mean_box_nm):
    import MDAnalysis as mda
    log = (workdir / "prod.log").read_text()
    if "Finished mdrun on rank" not in log:
        raise RuntimeError("Production mdrun did not finish cleanly (truncated trajectory?)")
    _assert_box(workdir / "prod.tpr", mean_box_nm)
    u = mda.Universe(str(workdir / "prod.tpr"), str(workdir / "prod.xtc"))
    n_frames = len(u.trajectory)
    expected = cfg.nsteps_prod // cfg.nstxout_compressed + 1
    if abs(n_frames - expected) > 1:
        raise RuntimeError(f"Production has {n_frames} frames, expected ~{expected}")
    t_avg = _energy_average(workdir / "prod.edr", "Temperature",
                            begin_ps=cfg.prod_ns * 1000 / 2)
    logger.info("Production: %d frames, mean T (2nd half) %.2f K", n_frames, t_avg)
    if abs(t_avg - cfg.temperature) > 5.0:
        raise RuntimeError(f"Production temperature {t_avg:.2f} K off target by >5 K")
    # Full-run mean pressure: the mean is well-determined at production length
    # (SEM a few bar at 10 ns), so +/-50 bar catches a wrong-density state point.
    # The tolerance widens to 4 x SEM so short or small test runs, where the
    # mean is not yet determined, do not false-trip.
    p = np.asarray(_energy_series(workdir / "prod.edr", "Pressure", begin_ps=0))
    p_avg = float(p.mean())
    p_sem = float(p.std(ddof=1) / np.sqrt(len(p))) if len(p) > 1 else float("inf")
    p_tol = max(50.0, 4.0 * p_sem)
    logger.info("Production mean pressure (full run): %.1f +/- %.1f bar "
                "(tolerance %.0f bar)", p_avg, p_sem, p_tol)
    if abs(p_avg - 1.0) > p_tol:
        raise RuntimeError(
            f"Production mean pressure {p_avg:.1f} bar outside 1 +/- {p_tol:.0f} bar — "
            "wrong state point (check box/density equilibration)")
    return {"mean_T_K": float(t_avg), "mean_P_bar": p_avg, "sem_P_bar": p_sem,
            "n_frames": n_frames}


# ---------------------------------------------------------------------------
# Stage 6: Dynasor S(q,w) on the constant-cell NVT trajectory
# ---------------------------------------------------------------------------

def compute_sqw(cfg, workdir, prod_result):
    import MDAnalysis as mda

    _add_scripts_sqw_to_path(cfg.project_root)
    from compute_sqw import compute_and_save_sqw
    from gromacs_trajectory import GROMACSTrajectory
    from build_element_groups import build_element_groups

    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    tpr, xtc = prod_result["tpr"], prod_result["xtc"]

    u = mda.Universe(tpr, xtc)
    dt_fs = u.trajectory.dt * 1000.0
    n_frames = len(u.trajectory)
    groups = build_element_groups(u, selection=cfg.selection or None)
    n_selected = sum(len(v) for v in groups.values())
    f0_expected = n_selected / u.atoms.n_atoms
    traj = GROMACSTrajectory(topology=tpr, trajectory=xtc, atomic_indices=groups)

    window_size = int(round(cfg.window_ps * 1000.0 / dt_fs))
    if window_size >= n_frames:
        raise RuntimeError(f"Window {window_size} frames >= trajectory {n_frames} frames")
    window_step = cfg.window_step if cfg.window_step > 0 else window_size
    logger.info("Dynasor: %d frames, dt=%.0f fs, window=%d (%.0f ps), step=%d, "
                "q<=%g, <=%d q-points; F_incoh(q,0) expected %.4f",
                n_frames, dt_fs, window_size, cfg.window_ps, window_step,
                cfg.q_max, cfg.max_q_points, f0_expected)

    sample_avg, arrays_path = compute_and_save_sqw(
        traj, dt_fs, cfg.prefix, str(workdir),
        q_max=cfg.q_max, max_q_points=cfg.max_q_points,
        window_size=window_size, window_step=window_step,
        num_q_bins=cfg.num_q_bins)

    # Persist the per-type hydrogen incoherent F(q,t) for a QENS-style D fit.
    if hasattr(sample_avg, "Fqt_incoh_H"):
        data = dict(np.load(arrays_path))
        data["Fqt_incoh_H"] = np.asarray(sample_avg.Fqt_incoh_H)
        np.savez(arrays_path, **data)

    box_nm = float(traj.cell[0, 0] / 10.0)
    return {"arrays_npz": arrays_path,
            "averaged_npz": str(workdir / f"{cfg.prefix}_sqw_averaged.npz"),
            "neutron_npz": str(workdir / f"{cfg.prefix}_sqw_neutron.npz"),
            "tpr": tpr, "xtc": xtc, "box_nm": box_nm,
            "n_frames": n_frames, "dt_fs": float(dt_fs), "window_size": window_size,
            "window_step": window_step, "f_incoh_t0_expected": float(f0_expected)}


# ---------------------------------------------------------------------------
# Stage 7: validation, Gamma(q), D (H-only + total), error, cross-checks
# ---------------------------------------------------------------------------

def _fit_gamma(q_norms, time_fs, fqt, fit_range_ps=(0.1, 30.0)):
    from scipy.optimize import curve_fit
    from extract_linewidths import single_exponential
    time_ps = time_fs / 1000.0
    mask = (time_ps >= fit_range_ps[0]) & (time_ps <= fit_range_ps[1])
    t_fit = time_ps[mask]
    gamma = np.full(len(q_norms), np.nan)
    for iq in range(len(q_norms)):
        if np.isnan(q_norms[iq]):
            continue
        y = np.real(fqt[iq, mask])
        if np.any(np.isnan(y)):
            continue
        try:
            popt, _ = curve_fit(single_exponential, t_fit, y, p0=[1.0, 0.1],
                                bounds=([0.0, 0.0], [2.0, 100.0]), maxfev=10000)
            gamma[iq] = popt[1]
        except (RuntimeError, ValueError):
            continue
    return gamma * HBAR_MEV_PS  # meV


def _fit_D(q, gamma_meV, q_max_fit=1.0, q_min_fit=Q_ZERO_TOL):
    """Fit Gamma = hbar D q^2; return (D_cm2_s, D_err_cm2_s, n_points).

    q_min_fit drops the q = 0 bin (see Q_ZERO_TOL); q_min_fit=0.0 reproduces
    the old filter (used by refit_d.py for comparison).
    """
    q = np.asarray(q, float)
    g = np.asarray(gamma_meV, float)
    valid = np.isfinite(q) & np.isfinite(g) & (q > q_min_fit) & (q < q_max_fit)
    if np.sum(valid) < 3:
        return float("nan"), float("nan"), int(np.sum(valid))
    q2 = q[valid] ** 2
    coef, cov = np.polyfit(q2, g[valid], 1, cov=True)
    d = coef[0] / HBAR_MEV_PS * 1e-4
    d_err = np.sqrt(cov[0, 0]) / HBAR_MEV_PS * 1e-4
    return float(d), float(d_err), int(np.sum(valid))


def _yeh_hummer(D_cm2_s, temperature, box_nm):
    kT = 1.380649e-23 * temperature
    L = box_nm * 1e-9
    corr_m2_s = kT * XI_YEH_HUMMER / (6 * np.pi * ETA_WATER_PA_S * L)
    return corr_m2_s * 1e4  # cm^2/s


def _msd_cross_check(cfg, prod_result, workdir):
    """Independent Einstein-MSD D for water oxygen (MDAnalysis, PBC-unwrapped).

    GROMACS 2024.4 `gmx msd` is unreliable on compressed xtc (float-dt trestart
    check, and a crash with some -dt/-trestart combos), so the cross-check is
    computed directly: unwrap OW positions by accumulating minimum-image
    displacements, then D = slope(<|r(t)-r(0)|^2>)/6 over the diffusive regime.
    Advisory; never blocks the result.
    """
    try:
        import MDAnalysis as mda
        u = mda.Universe(prod_result["tpr"], prod_result["xtc"])
        ow = u.select_atoms("name OW")
        if len(ow) == 0:
            return {"error": "no water oxygen (name OW) found"}
        n = len(u.trajectory)
        dt_ps = u.trajectory.dt
        ref = ow.positions.copy()
        unwrapped = ref.copy()
        prev = ref.copy()
        msd = np.zeros(n)
        for i, ts in enumerate(u.trajectory):
            cur = ow.positions
            if i > 0:
                L = ts.dimensions[:3]
                disp = cur - prev
                disp -= L * np.round(disp / L)  # orthorhombic minimum image
                unwrapped += disp
            prev = cur.copy()
            msd[i] = np.mean(np.sum((unwrapped - ref) ** 2, axis=1))
        time_ps = np.arange(n) * dt_ps
        mask = time_ps >= 0.5 * time_ps[-1]  # second half: diffusive regime
        slope, intercept = np.polyfit(time_ps[mask], msd[mask], 1)
        d_cm2 = slope / 6.0 * 1e-4  # 1 Angstrom^2/ps = 1e-4 cm^2/s
        np.savetxt(workdir / "msd_water_O.xvg",
                   np.column_stack([time_ps, msd]),
                   header="time_ps  MSD_Angstrom2 (water O, unwrapped)")
        logger.info("MSD cross-check (water O): D = %.3e cm^2/s", d_cm2)
        return {"water_O": {"D_cm2_s": float(d_cm2),
                            "method": "Einstein MSD/6, 2nd-half fit, PBC-unwrapped"}}
    except Exception as exc:
        logger.warning("MSD cross-check skipped: %s", exc)
        return {"error": str(exc)}


def analyze_results(cfg, workdir, sqw_result):
    _add_scripts_sqw_to_path(cfg.project_root)
    from validate_sqw import validate_sqw
    from extract_linewidths import CM2_PER_S_TO_M2_PER_S
    from plot_sqw import plot_sqw_heatmap, plot_fqt_decay

    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    arrays = sqw_result["arrays_npz"]
    validate_sqw(arrays, cfg.prefix)

    data = np.load(arrays)
    q = data["q_norms"]
    time_fs = data["time_fs"]
    f0_expected = sqw_result["f_incoh_t0_expected"]

    # Non-negativity is a SOFT check: S(q,w) is the FFT of a truncated, noisy
    # F(q,t), so negative lobes are expected (repo STEP3.md allows small ones).
    def rel_neg(arr):
        mx = np.nanmax(arr, axis=1)
        mn = np.nanmin(arr, axis=1)
        return bool(np.all(mn > -0.01 * np.maximum(mx, 1e-12)))
    # Ignore the q = 0 bin: it would make "min q < 0.3" pass trivially.
    q_real = q[np.isfinite(q) & (q > Q_ZERO_TOL)]
    checks = {
        "f_incoh_t0_matches_norm": bool(np.allclose(
            data["Fqt_incoh"][:, 0], f0_expected, rtol=0.05)),
        "q_range_covers_qens": bool(q_real.size > 0 and q_real.min() < 0.3
                                    and q_real.max() > 2.0),
        "sqw_coh_mostly_non_negative": rel_neg(data["Sqw_coh"]),
        "sqw_incoh_mostly_non_negative": rel_neg(data["Sqw_incoh"]),
    }
    for name, ok in checks.items():
        logger.info("Check %s: %s", name, "PASS" if ok else "FAIL")

    gamma_tot = _fit_gamma(q, time_fs, data["Fqt_incoh"])
    d_tot, d_tot_err, n_tot = _fit_D(q, gamma_tot)
    d_h = d_h_err = float("nan")
    n_h = 0
    gamma_h = None
    if "Fqt_incoh_H" in data:
        gamma_h = _fit_gamma(q, time_fs, data["Fqt_incoh_H"])
        d_h, d_h_err, n_h = _fit_D(q, gamma_h)

    box_nm = sqw_result.get("box_nm", cfg.box_nm)
    yh = _yeh_hummer(d_tot, cfg.temperature, box_nm) if np.isfinite(d_tot) else float("nan")

    title = f"{cfg.molecule} / {cfg.forcefield} / {cfg.water_model} / {cfg.temperature:g} K"
    plot_sqw_heatmap(arrays, title, str(workdir / "sqw_heatmap.png"))
    plot_fqt_decay(arrays, title, str(workdir / "fqt_decay.png"))

    msd = _msd_cross_check(cfg, sqw_result, workdir) if cfg.msd_check else {}

    def arr(a):
        return None if a is None else [None if not np.isfinite(v) else float(v) for v in a]

    results = {
        "config": {k: str(v) if isinstance(v, Path) else v for k, v in asdict(cfg).items()},
        "D_total_cm2_s": d_tot, "D_total_err_cm2_s": d_tot_err,
        "D_total_m2_s": d_tot * CM2_PER_S_TO_M2_PER_S,
        "D_H_cm2_s": d_h, "D_H_err_cm2_s": d_h_err,
        "n_q_points_total_fit": n_tot, "n_q_points_H_fit": n_h,
        "D_total_yeh_hummer_cm2_s": d_tot + yh if np.isfinite(d_tot) else float("nan"),
        "yeh_hummer_correction_cm2_s": yh,
        "fit": {"q_max_fit_per_angstrom": 1.0,
                "q_min_fit_per_angstrom": Q_ZERO_TOL,  # excludes the q = 0 bin
                "fit_range_ps": [0.1, 30.0],
                "weighting": "unweighted, free intercept",
                "D_error_method": "polyfit covariance (fit scatter only; "
                                  "not a full statistical block error)"},
        "msd_cross_check": msd,
        "q_per_angstrom": arr(q),
        "gamma_total_meV": arr(gamma_tot),
        "gamma_H_meV": arr(gamma_h),
        "checks": checks,
        "f_incoh_t0_expected": f0_expected,
        "sqw": {k: v for k, v in sqw_result.items() if not k.endswith("_npz")},
        "arrays_npz": arrays,
        "provenance": _provenance(cfg.project_root),
    }
    results_path = workdir / "results.json"
    _write(results_path, json.dumps(results, indent=2, default=_json_default))
    logger.info("Results written to %s", results_path)
    logger.info("D_total = %.3e (+-%.1e) cm^2/s ; D_H = %.3e cm^2/s",
                d_tot, d_tot_err, d_h)

    # Hard gates AFTER results.json is written, so a failure never discards D.
    hard = ("f_incoh_t0_matches_norm", "q_range_covers_qens")
    if not all(checks[k] for k in hard):
        raise RuntimeError(f"S(q,w) hard validation failed: "
                           f"{ {k: checks[k] for k in hard} } (results.json saved)")
    if not np.isfinite(d_tot):
        raise RuntimeError("Diffusion fit failed: <3 valid Gamma(q) points at q<1/A "
                           "(results.json saved)")
    return {"results_json": str(results_path), "D_total_cm2_s": d_tot,
            "D_H_cm2_s": d_h, "D_total_m2_s": d_tot * CM2_PER_S_TO_M2_PER_S}


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------

STAGES = [
    ("prepare_system", prepare_system),
    ("energy_minimize", energy_minimize),
    ("nvt_equilibrate", nvt_equilibrate),
    ("npt_equilibrate", npt_equilibrate),
    ("production_md", production_md),
    ("compute_sqw", compute_sqw),
    ("analyze_results", analyze_results),
]


def _stage_inputs(name, results):
    if name == "prepare_system":
        return ()
    if name == "energy_minimize":
        return (results["prepare_system"],)
    if name == "nvt_equilibrate":
        return (results["energy_minimize"],)
    if name == "npt_equilibrate":
        return (results["nvt_equilibrate"],)
    if name == "production_md":
        return (results["npt_equilibrate"], results["prepare_system"]["n_atoms"])
    if name == "compute_sqw":
        return (results["production_md"],)
    if name == "analyze_results":
        return (results["compute_sqw"],)
    raise KeyError(name)


def _outputs_present(result):
    return all(Path(v).exists() for v in result.values()
               if isinstance(v, str) and os.path.isabs(v))


def _params_match(cfg, name, stored):
    keys = STAGE_PARAMS[name]
    current = {k: getattr(cfg, k) for k in keys}
    return stored == current


def run_all(cfg, run_dir, force=False, dry_run=False):
    run_dir = Path(run_dir)
    manifest_path = run_dir / "manifest.json"
    cfg_dict = {k: str(v) if isinstance(v, Path) else v for k, v in asdict(cfg).items()}

    stages = {}
    if manifest_path.exists() and not force:
        stages = json.loads(manifest_path.read_text()).get("stages", {})

    if dry_run:
        n_atoms = stages.get("prepare_system", {}).get("result", {}).get("n_atoms", 19972)
        raw_gb, peak_gb = estimate_footprint(cfg, n_atoms)
        print(f"Run directory : {run_dir}")
        print(f"System        : {cfg.tag}, {cfg.nmol} molecules, {cfg.box_nm} nm box")
        print(f"Production    : {cfg.prod_ns} ns NVT, dt={cfg.dt_fs} fs, "
              f"frame every {cfg.frame_fs} fs ({cfg.nsteps_prod} steps)")
        print(f"Disk estimate : {raw_gb:.2f} GB (single trajectory), "
              f"budget {cfg.disk_budget_gb} GB, {_free_gb(run_dir if run_dir.exists() else PROJECT_ROOT):.1f} GB free")
        print(f"Dynasor       : window {cfg.window_ps} ps, step "
              f"{cfg.window_step or 'window_size'}, q_max {cfg.q_max} /A, "
              f"{cfg.num_q_bins} bins, <= {cfg.max_q_points} q-points")
        print(f"mdrun         : -ntmpi 1 -ntomp {cfg.ntomp}, seed {cfg.seed}")
        print("Stages:")
        for i, (name, _) in enumerate(STAGES, 1):
            st = stages.get(name, {})
            done = st and _outputs_present(st.get("result", {})) and \
                _params_match(cfg, name, st.get("params", {}))
            print(f"  {i:02d} {name:<20s} {'[cached]' if done else ''}")
        return stages

    run_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s [%(name)s] %(message)s",
                        handlers=[logging.StreamHandler(),
                                  logging.FileHandler(run_dir / "run.log")])
    _write(run_dir / "config.json", json.dumps(cfg_dict, indent=2))

    results = {}
    rerun_from = False
    for i, (name, func) in enumerate(STAGES, 1):
        st = stages.get(name, {})
        cached = (not force and not rerun_from and st
                  and _outputs_present(st.get("result", {}))
                  and _params_match(cfg, name, st.get("params", {})))
        if cached:
            logger.info("[%d/7] %s: cached, skipping", i, name)
            results[name] = st["result"]
            continue
        rerun_from = True  # this stage and everything downstream re-runs
        workdir = run_dir / f"{i:02d}_{name}"
        logger.info("[%d/7] %s -> %s", i, name, workdir)
        args = _stage_inputs(name, results)
        if name == "production_md":
            args = (*args, force)
        results[name] = func(cfg, workdir, *args)
        stages[name] = {"params": {k: getattr(cfg, k) for k in STAGE_PARAMS[name]},
                        "result": results[name]}
        manifest_path.write_text(json.dumps({"stages": stages}, indent=2, default=_json_default))

    final = results["analyze_results"]
    logger.info("DONE. D_total = %.3e cm^2/s, D_H = %.3e cm^2/s. Results: %s",
                final["D_total_cm2_s"], final["D_H_cm2_s"], final["results_json"])
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--molecule", default="glycine")
    p.add_argument("--forcefield", default="amber99sb")
    p.add_argument("--water-model", default="tip4pew")
    p.add_argument("--temperature", type=float, default=300.0)
    p.add_argument("--nmol", type=int, default=50)
    p.add_argument("--box-nm", type=float, default=5.4)
    p.add_argument("--prod-ns", type=float, default=10.0)
    p.add_argument("--frame-fs", type=float, default=100.0)
    p.add_argument("--ntomp", type=int, default=12)
    p.add_argument("--seed", type=int, default=20261203)
    p.add_argument("--window-ps", type=float, default=60.0)
    p.add_argument("--window-step", type=int, default=0,
                   help="Dynasor window step in frames (0 = non-overlapping)")
    p.add_argument("--q-max", type=float, default=2.5)
    p.add_argument("--max-q-points", type=int, default=500)
    p.add_argument("--num-q-bins", type=int, default=30)
    p.add_argument("--disk-budget-gb", type=float, default=40.0)
    p.add_argument("--keep-intermediates", action="store_true")
    p.add_argument("--selection", default="",
                   help="MDAnalysis selection for scattering atoms (default: all real atoms)")
    p.add_argument("--no-msd-check", action="store_true")
    p.add_argument("--run-dir", default=None)
    p.add_argument("--project-root", default=str(PROJECT_ROOT))
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--force", action="store_true", help="ignore cached stages")
    a = p.parse_args()

    cfg = RunConfig(project_root=Path(a.project_root).resolve(),
                    molecule=a.molecule, forcefield=a.forcefield,
                    water_model=a.water_model, temperature=a.temperature,
                    nmol=a.nmol, box_nm=a.box_nm, prod_ns=a.prod_ns,
                    frame_fs=a.frame_fs, ntomp=a.ntomp, seed=a.seed,
                    window_ps=a.window_ps, window_step=a.window_step,
                    q_max=a.q_max, max_q_points=a.max_q_points,
                    num_q_bins=a.num_q_bins, disk_budget_gb=a.disk_budget_gb,
                    keep_intermediates=a.keep_intermediates, selection=a.selection,
                    msd_check=not a.no_msd_check)
    cfg.validate()
    run_dir = Path(a.run_dir).resolve() if a.run_dir else \
        Path(__file__).resolve().parent / "runs" / cfg.tag
    run_all(cfg, run_dir, force=a.force, dry_run=a.dry_run)


if __name__ == "__main__":
    main()
