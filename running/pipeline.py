#!/usr/bin/env python3
"""SQUIP end-to-end benchmark pipeline: (peptide, forcefield, water, T) -> S(q,w), D.

First benchmark point: glycine zwitterion / AMBER99SB-ILDN / TIP4P-Ew / 300 K.

Stages (each runs in its own subdirectory and returns a dict of absolute paths):

    1 prepare_system     pdb2gmx -> insert-molecules -> solvate -> genion check
    2 energy_minimize    steepest descent
    3 nvt_equilibrate    100 ps NVT at T
    4 npt_equilibrate    1 ns NPT (C-rescale) at T, 1 bar -> mean box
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
import hashlib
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


@dataclass(frozen=True)
class ForceField:
    name: str
    pdb_suffix: str
    default_water: str
    water_keys: dict[str, str]
    vdw_settings: str
    amber_termini: bool


# Public solvent names map to the actual topology key inside each force field.
# CHARMM27 tips3p.itp assigns Lennard-Jones interactions to water hydrogens.
FORCE_FIELDS = {
    "amber99sb": ForceField("amber99sb-ildn", "amber", "tip4pew",
        {k: k for k in ("tip4pew", "tip4p", "tip5p", "tip3p", "spc", "spce")},
        "vdw-modifier = Potential-shift\nDispCorr = EnerPres", True),
    "charmm27": ForceField("charmm27", "charmm", "tip3p", {"tip3p": "tips3p"},
        "vdw-modifier = Force-switch\nrvdw-switch = 1.0\nDispCorr = no", False),
}
PEPTIDE_SELECTION = "moltype Protein*"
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


THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
# Side chains that carry a net charge at neutral pH. They need counter-ions,
# which changes the system and its scattering; that case is untested.
CHARGED_RESIDUES = frozenset("DEKRH")


def normalise_sequence(text, allow_charged=False):
    """'Ala-Gly', 'ala gly' or 'AG' -> 'AG'. Raises ValueError on anything else."""
    raw = str(text).strip()
    parts = [p for p in re.split(r"[-\s_]+", raw) if p]
    if len(parts) > 1 or (len(raw) == 3 and raw.upper() in THREE_TO_ONE):
        unknown = [p for p in parts if p.upper() not in THREE_TO_ONE]
        if unknown:
            raise ValueError(f"unknown residue name(s) {unknown} in '{text}'")
        seq = "".join(THREE_TO_ONE[p.upper()] for p in parts)
    else:
        seq = raw.upper()
        unknown = sorted(set(seq) - set(THREE_TO_ONE.values()))
        if unknown or not seq:
            raise ValueError(f"'{text}' is not a sequence of standard amino acids "
                             f"(unknown: {unknown})")
    if len(seq) < 2:
        raise ValueError(f"'{text}' is a single amino acid; only chains of two or more "
                         "standard residues can be built (see ADD_LEUCINE.md)")
    charged = sorted(set(seq) & CHARGED_RESIDUES)
    if charged and not allow_charged:
        raise ValueError(f"'{text}' contains charged residue(s) {charged}; these need "
                         "counter-ions and are not supported yet")
    return seq


def default_seed(sequence, forcefield, water_model, temperature, replicate=0):
    """Stable seed for a state point: same request -> same seed, on any machine."""
    key = f"{sequence}|{forcefield}|{water_model}|{float(temperature):g}|{int(replicate)}"
    return 10_000_000 + int(hashlib.sha256(key.encode()).hexdigest(), 16) % 90_000_000


@dataclass
class RunConfig:
    project_root: Path = PROJECT_ROOT
    molecule: str = "glycine"
    sequence: str = ""        # peptide sequence (>=2 standard AAs) -> built via rdkit
    forcefield: str = "amber99sb"
    water_model: str | None = None
    temperature: float = 300.0
    nmol: int = 50
    box_nm: float = 5.4
    concentration_M: float = 0.0  # if >0, size the box from nmol/concentration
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
    n_blocks: int = 5         # contiguous time blocks for block-averaged errors
    disk_budget_gb: float = 40.0
    keep_intermediates: bool = False
    selection: str = ""       # optional MDAnalysis selection for scattering groups
    msd_check: bool = True    # advisory MDAnalysis MSD cross-check of D (water O)
    reproducible: bool = False  # mdrun -reprod (fixed threads) for bitwise repeatability

    fit_start_ps: float = 0.1
    fit_end_ps: float = 30.0
    q_max_fit: float = 1.0
    viscosity_mpa_s: float | None = None
    viscosity_source: str = ""

    def __post_init__(self):
        if self.water_model is None and self.forcefield in FORCE_FIELDS:
            self.water_model = FORCE_FIELDS[self.forcefield].default_water

    def validate(self):
        if not (0 <= self.fit_start_ps < self.fit_end_ps and np.isfinite(self.fit_end_ps)):
            raise ValueError("Require finite 0 <= fit_start_ps < fit_end_ps")
        if not (Q_ZERO_TOL < self.q_max_fit <= self.q_max):
            raise ValueError("Require q_max_fit above the zero bin and within q_max")
        if (self.viscosity_mpa_s is None) != (not self.viscosity_source.strip()):
            raise ValueError("Supply both viscosity (mPa s) and its source")
        if self.viscosity_mpa_s is not None and not (0 < self.viscosity_mpa_s < np.inf):
            raise ValueError("Viscosity must be finite and positive")
        if self.sequence:
            if len(self.sequence) < 2:
                raise NotImplementedError(
                    "single amino acids need a custom zwitterion residue in the ff; "
                    "only chains (>=2 standard AAs) are supported via --sequence")
        elif self.molecule not in SUPPORTED_MOLECULES:
            raise NotImplementedError(
                f"molecule '{self.molecule}' is not wired up yet; "
                f"supported: {sorted(SUPPORTED_MOLECULES)} or pass --sequence (see DESIGN.md)")
        if self.forcefield not in FORCE_FIELDS:
            raise NotImplementedError(
                f"forcefield '{self.forcefield}' is not wired up yet; "
                f"supported: {sorted(FORCE_FIELDS)}")
        if self.water_model not in FORCE_FIELDS[self.forcefield].water_keys:
            raise ValueError(f"unsupported pair {self.forcefield}/{self.water_model}")
        if self.temperature <= 0:
            raise ValueError("temperature must be positive")
        if abs(self.frame_fs / self.dt_fs - round(self.frame_fs / self.dt_fs)) > 1e-9:
            raise ValueError("frame_fs must be an integer multiple of dt_fs")
        if self.prod_ns <= 0 or self.nmol < 1 or self.box_nm_eff <= 0:
            raise ValueError("prod_ns, nmol, box_nm must be positive")
        if self.concentration_M < 0:
            raise ValueError("concentration_M must be >= 0")
        if self.n_blocks < 1:
            raise ValueError("n_blocks must be >= 1")

    @property
    def solute_label(self):
        return self.sequence if self.sequence else self.molecule

    @property
    def box_nm_eff(self):
        # Size the box from target concentration when given: V = nmol/(C*N_A).
        if self.concentration_M > 0:
            v_nm3 = self.nmol / (self.concentration_M * 6.02214076e23) * 1e21
            return v_nm3 ** (1.0 / 3.0)
        return self.box_nm

    @property
    def tag(self):
        return f"{self.solute_label}_{self.forcefield}_{self.water_model}_{self.temperature:g}K"

    @property
    def prefix(self):
        sel = self.selection.strip()
        sel_tag = "" if not sel else ("_solute" if sel in ("not resname SOL", PEPTIDE_SELECTION) else "_sel")
        return f"{self.solute_label}_{self.forcefield}_{self.water_model}_{self.temperature:g}K{sel_tag}"

    @property
    def run_id(self):
        """Unique name of a run: the tag plus what the tag leaves out."""
        return f"{self.tag}_n{self.nmol}_L{self.box_nm_eff:g}nm_s{self.seed}"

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
    "prepare_system": ("molecule", "sequence", "forcefield", "water_model", "nmol",
                       "box_nm", "concentration_M", "seed"),
    "energy_minimize": ("forcefield", "reproducible"),
    # seed: gen_seed (NVT) and ld-seed (V-rescale / C-rescale noise, all MD stages).
    # It must be listed per stage, not only via the upstream cascade: TaskBlaster
    # tasks receive only these keys, so a missing seed would fall back to the default.
    # reproducible (-reprod) changes the trajectory bits, so it is an MD-stage input.
    "nvt_equilibrate": ("forcefield", "temperature", "seed", "reproducible"),
    "npt_equilibrate": ("forcefield", "temperature", "seed", "reproducible"),
    "production_md": ("forcefield", "temperature", "prod_ns", "frame_fs", "dt_fs", "seed", "reproducible"),
    "compute_sqw": ("window_ps", "window_step", "q_max", "max_q_points",
                    "num_q_bins", "n_blocks", "selection"),
    "analyze_results": ("window_ps", "window_step", "q_max", "max_q_points",
                        "num_q_bins", "n_blocks", "selection", "msd_check", "fit_start_ps", "fit_end_ps",
                        "q_max_fit", "viscosity_mpa_s", "viscosity_source"),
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


def _mdrun(deffnm, cwd, ntomp, cpi=None, reprod=False):
    args = ["mdrun", "-v", "-deffnm", str(deffnm), "-ntmpi", "1", "-ntomp", str(ntomp)]
    if cpi:
        args += ["-cpi", str(cpi)]
    if reprod:
        # -reprod disables run-to-run tuning (dynamic load balancing, PME tuning,
        # nstlist tuning). With a fixed binary/hardware/rank/thread count and
        # inputs this gives identical output; -ntomp 1 is NOT required.
        args += ["-reprod"]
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
    for prefix in ("./", ""):
        content = content.replace(f'"{prefix}{Path(ff_dir).name}/', f'"{abs_ff}/')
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
    m = re.search(r"GROMACS version:\s+(\S+)", _out(["gmx", "--version"]))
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

def _nonbonded_mdp(forcefield, nstlist=10):
    return f"""\
cutoff-scheme = Verlet
nstlist     = {nstlist}
rlist       = 1.2
coulombtype = PME
rcoulomb    = 1.2
pme_order   = 4
fourierspacing = 0.12
vdwtype     = Cut-off
rvdw        = 1.2
{FORCE_FIELDS[forcefield].vdw_settings}
pbc         = xyz
"""


def _em_mdp(forcefield="amber99sb"):
    return f"""\
integrator  = steep
nsteps      = 50000
emtol       = 1000.0
emstep      = 0.01
nstxout     = 0
nstvout     = 0
nstenergy   = 500
nstlog      = 500
{_nonbonded_mdp(forcefield)}"""


# ld-seed offsets from cfg.seed, one per MD stage, so the stages do not replay
# the same thermostat/barostat noise stream. Without ld-seed GROMACS draws a
# random seed (ld-seed = -1) and the run is not reproducible from cfg.seed.
LD_SEED_OFFSET = {"nvt": 0, "npt": 1, "reequil": 2, "prod": 3}


def _nvt_mdp(temperature, nsteps, seed, ld_seed, tau_t=0.1, gen_vel=True,
             compressed=1000, forcefield="amber99sb"):
    gv = f"gen_vel = yes\ngen_temp = {temperature}\ngen_seed = {seed}" if gen_vel \
        else "gen_vel = no"
    return f"""\
integrator  = md
dt          = 0.002
nsteps      = {nsteps}
nstlog      = 500
nstenergy   = 500
nstxout-compressed = {compressed}
{_nonbonded_mdp(forcefield)}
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


def _npt_mdp(temperature, ld_seed, forcefield="amber99sb"):
    # 1 ns NPT: 200 ps left the box drifting (productions at -47..+32 bar).
    # C-rescale barostat: robust right after NVT (Parrinello-Rahman rings).
    return f"""\
integrator  = md
dt          = 0.002
nsteps      = 500000
nstlog      = 500
nstenergy   = 500
nstxout-compressed = 1000
{_nonbonded_mdp(forcefield)}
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
{_nonbonded_mdp(cfg.forcefield, nstlist=20)}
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

def _build_peptide_pdb(sequence, out_pdb, amber_termini, seed):
    """Build a peptide PDB with heavy atoms and a terminal OXT.
    AMBER uses explicit N*/C* residue names. CHARMM applies terminal patches
    to standard residue names in pdb2gmx.
    The PDB is written manually because rdkit truncates residue names to 3 chars
    and GROMACS needs the 4-char NGLY/CGLY etc. pdb2gmx -ignh rebuilds H/charges.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mol = Chem.MolFromSequence(sequence)
    if mol is None:
        raise ValueError(f"rdkit could not parse sequence '{sequence}'")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise RuntimeError(f"3D embedding failed for sequence '{sequence}'")
    AllChem.UFFOptimizeMolecule(mol)
    conf = mol.GetConformer()
    resids = sorted({a.GetPDBResidueInfo().GetResidueNumber()
                     for a in mol.GetAtoms() if a.GetPDBResidueInfo()})
    if len(resids) < 2:
        raise NotImplementedError("single amino acids need a custom zwitterion residue")
    lines = []
    i = 1
    for a in mol.GetAtoms():
        ri = a.GetPDBResidueInfo()
        if not ri or a.GetSymbol() == "H":
            continue  # heavy atoms only; -ignh rebuilds hydrogens
        rn = ri.GetResidueNumber()
        res = ri.GetResidueName().strip()
        if amber_termini and rn == resids[0]:
            res = "N" + res
        elif amber_termini and rn == resids[-1]:
            res = "C" + res
        p = conf.GetAtomPosition(a.GetIdx())
        name = ri.GetName().strip()
        nm = f" {name:<3s}" if len(name) < 4 else f"{name:<4s}"
        lines.append(f"ATOM  {i:5d} {nm}{res:>4s} A{rn:4d}    "
                     f"{p.x:8.3f}{p.y:8.3f}{p.z:8.3f}  1.00  0.00          {a.GetSymbol():>2s}")
        i += 1
    Path(out_pdb).write_text("\n".join(lines) + "\nTER\nEND\n")
    return len(resids)


def prepare_system(cfg, workdir):
    cfg.validate()
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    root = Path(cfg.project_root)
    profile = FORCE_FIELDS[cfg.forcefield]
    ff_dir = profile.name + ".ff"
    ff_src = root / ff_dir
    if not ff_src.is_dir() and cfg.forcefield == "charmm27":
        if os.environ.get("GMXLIB"):
            ff_src = Path(os.environ["GMXLIB"]) / ff_dir
        else:
            version = _run_gmx(["--version"])
            prefix = re.search(r"^Data prefix:\s+(.+)$", version, re.MULTILINE)
            if not prefix:
                raise RuntimeError("Cannot locate GROMACS data directory. Set GMXLIB.")
            ff_src = Path(prefix[1].strip()) / "share/gromacs/top" / ff_dir
    ff_dst = workdir / ff_dir
    if ff_dst.exists():
        shutil.rmtree(ff_dst)
    shutil.copytree(ff_src, ff_dst)
    shutil.copy(root / "residuetypes.dat", workdir / "residuetypes.dat")

    if cfg.sequence:
        input_pdb = workdir / "peptide_input.pdb"
        nres = _build_peptide_pdb(cfg.sequence, input_pdb, profile.amber_termini, cfg.seed)
        logger.info("Built peptide '%s' (%d residues) via rdkit", cfg.sequence, nres)
    else:
        input_pdb = root / "inputs" / "structures" / f"{cfg.molecule}_zw_{profile.pdb_suffix}.pdb"
        if not input_pdb.is_file():
            raise FileNotFoundError(input_pdb)

    wm_lines = (ff_dst / "watermodels.dat").read_text().splitlines()
    water_idx = next((i for i, l in enumerate(wm_lines, 1)
                      if l.split() and l.split()[0] == profile.water_keys[cfg.water_model]), None)
    if water_idx is None:
        raise RuntimeError(f"{cfg.water_model} not in watermodels.dat")

    _run_gmx(["pdb2gmx", "-f", str(input_pdb),
              "-o", "peptide.gro", "-p", "topol.top",
              "-ff", profile.name, "-water", "select", "-ignh"],
             input_text=f"{water_idx}\n", cwd=workdir)

    box = cfg.box_nm_eff
    logger.info("Box %.3f nm (nmol=%d, concentration=%g M)", box, cfg.nmol, cfg.concentration_M)
    out = _run_gmx(["insert-molecules", "-ci", "peptide.gro",
                    "-nmol", str(cfg.nmol), "-seed", str(cfg.seed),
                    "-box", str(box), str(box), str(box),
                    "-o", "box.gro"], cwd=workdir)
    m = re.search(r"Added\s+(\d+)\s+molecules", out)
    if not m:
        raise RuntimeError(f"Could not parse insert-molecules output:\n{out[-2000:]}")
    inserted = int(m.group(1))
    if inserted < cfg.nmol:
        raise RuntimeError(
            f"Only {inserted}/{cfg.nmol} molecules fit in the {box:.3f} nm box; "
            "concentration is part of the state point — enlarge --box-nm or reduce --nmol")
    _set_solute_count(workdir / "topol.top", inserted)

    _run_gmx(["solvate", "-cp", "box.gro", "-cs", SOLVATE_CS[cfg.water_model],
              "-o", "solvated.gro", "-p", "topol.top"], cwd=workdir)
    # Point includes at the stage-local ff copy so a resumed run is insulated
    # from later edits to the repo force field.
    _fix_topology_includes(workdir / "topol.top", ff_dst, workdir)

    _write(workdir / "ions.mdp", "integrator = steep\nnsteps = 0\n" + _nonbonded_mdp(cfg.forcefield))
    out = _run_gmx(["grompp", "-f", "ions.mdp", "-c", "solvated.gro",
                    "-p", "topol.top", "-o", "ions.tpr", "-maxwarn", "1"],
                   cwd=workdir)
    if "non-zero total charge" in out:
        logger.info("System carries net charge; genion will neutralise")
    _run_gmx(["select", "-s", "ions.tpr", "-select", '"SOL" resname SOL',
              "-on", "sol.ndx"], cwd=workdir)
    _run_gmx(["genion", "-s", "ions.tpr", "-n", "sol.ndx",
              "-o", "neutral.gro", "-p", "topol.top",
              "-pname", "NA", "-nname", "CL", "-neutral", "-seed", str(cfg.seed)],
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
    _write(workdir / "em.mdp", _em_mdp(cfg.forcefield))
    _run_gmx(["grompp", "-f", "em.mdp", "-c", system["gro"],
              "-p", system["top"], "-o", "em.tpr", "-maxwarn", "0"], cwd=workdir)
    _mdrun(workdir / "em", workdir, cfg.ntomp, reprod=cfg.reproducible)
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
                                         ld_seed=cfg.seed + LD_SEED_OFFSET["nvt"], forcefield=cfg.forcefield))
    _run_gmx(["grompp", "-f", "nvt.mdp", "-c", em_result["gro"],
              "-p", em_result["top"], "-o", "nvt.tpr", "-maxwarn", "0"], cwd=workdir)
    _mdrun(workdir / "nvt", workdir, cfg.ntomp, reprod=cfg.reproducible)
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
                                         ld_seed=cfg.seed + LD_SEED_OFFSET["npt"], forcefield=cfg.forcefield))
    _run_gmx(["grompp", "-f", "npt.mdp", "-c", nvt_result["gro"],
              "-t", nvt_result["cpt"], "-p", nvt_result["top"],
              "-o", "npt.tpr", "-maxwarn", "0"], cwd=workdir)
    _mdrun(workdir / "npt", workdir, cfg.ntomp, reprod=cfg.reproducible)
    rho = _energy_average(workdir / "npt.edr", "Density", begin_ps=500)
    pres = _energy_average(workdir / "npt.edr", "Pressure", begin_ps=500)
    logger.info("NPT mean density (last 500 ps): %.1f kg/m^3, mean P: %.1f bar", rho, pres)
    if not 950.0 < rho < 1060.0:
        logger.warning("Density %.1f kg/m^3 outside 950-1060; inspect npt.edr", rho)

    # Mean box over the second half of the 1 ns NPT trajectory (Angstrom -> nm).
    # Copy each frame's dimensions: MDAnalysis reuses one Timestep buffer, so
    # dimensions[:3] is a view that would alias to the last frame otherwise.
    u = mda.Universe(str(workdir / "npt.tpr"), str(workdir / "npt.xtc"))
    n = len(u.trajectory)
    times = np.array([u.trajectory[i].time for i in range(n // 2, n)])
    dims = np.array([u.trajectory[i].dimensions[:3].copy() for i in range(n // 2, n)])
    mean_box_nm = (dims.mean(axis=0) / 10.0).tolist()
    # Convergence gate. A box that is still equilibrating moves one way from the
    # start, so the means of the two halves of the run (after NPT_SKIP_PS) differ.
    # The limit is the box change equivalent to ~50 bar (water compressibility,
    # 5.3 nm box); over 23 converged 1 ns runs the difference has rms 0.0011 nm
    # and maximum 0.0029 nm. The fitted slope is slow-fluctuation dominated at
    # this length and is recorded for information only.
    t_all = np.array([ts.time for ts in u.trajectory])
    lx_all = np.array([ts.dimensions[0] / 10.0 for ts in u.trajectory])
    half_diff = box_half_mean_difference(t_all, lx_all)
    drift, drift_sigma = box_drift(times, dims[:, 0] / 10.0)
    logger.info("Mean NPT box (2nd half): %s nm ; half-mean difference %+.4f nm "
                "(limit %.4f) ; Lx drift %.4f +/- %.4f nm/ns (not gating)",
                [f"{v:.5f}" for v in mean_box_nm], half_diff, NPT_HALF_MEAN_MAX_NM,
                drift, drift_sigma)
    if abs(half_diff) > NPT_HALF_MEAN_MAX_NM:
        raise RuntimeError(
            f"NPT box not converged (half-mean difference {half_diff:+.4f} nm, "
            f"limit {NPT_HALF_MEAN_MAX_NM} nm); "
            "extend NPT equilibration before taking the mean box")
    return {"gro": str(workdir / "npt.gro"), "cpt": str(workdir / "npt.cpt"),
            "top": nvt_result["top"], "density": rho, "mean_box_nm": mean_box_nm,
            "box_half_mean_difference_nm": float(half_diff),
            "box_drift_nm_per_ns": float(drift),
            "box_drift_sigma_nm_per_ns": float(drift_sigma)}


NPT_SKIP_PS = 100.0            # start of the NPT run left out of the convergence test
NPT_HALF_MEAN_MAX_NM = 0.004   # ~50 bar equivalent for a 5.3 nm aqueous box


def box_half_mean_difference(times_ps, length_nm, skip_ps=NPT_SKIP_PS):
    """Mean box length of the later half minus the earlier half, after skip_ps (nm)."""
    t = np.asarray(times_ps, dtype=float)
    y = np.asarray(length_nm, dtype=float)
    keep = t >= t[0] + skip_ps
    t, y = t[keep], y[keep]
    if len(t) < 4:
        raise RuntimeError("NPT trajectory too short for the box convergence test")
    mid = 0.5 * (t[0] + t[-1])
    return float(y[t >= mid].mean() - y[t < mid].mean())


def box_drift(times_ps, length_nm):
    """Linear drift of the box length (nm/ns) and its standard error.

    The error accounts for the correlation between frames: the residuals'
    integrated autocorrelation time sets the effective number of samples.
    """
    t = np.asarray(times_ps, dtype=float)
    y = np.asarray(length_nm, dtype=float)
    coeff = np.polyfit(t, y, 1)
    r = y - np.polyval(coeff, t)
    n = len(r)
    ac = np.correlate(r, r, "full")[n - 1:]
    tau = 0.5
    if ac[0] > 0:
        ac = ac / ac[0]
        below = np.nonzero(ac <= 0)[0]
        cut = below[0] if len(below) else n
        tau = 0.5 + float(ac[1:cut].sum())
    n_eff = max(n / (2.0 * tau), 3.0)
    span = t[-1] - t[0]
    sigma = r.std() * np.sqrt(12.0 / n_eff) / span if span > 0 else float("inf")
    return float(coeff[0] * 1000.0), float(sigma * 1000.0)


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
        _mdrun(workdir / "prod", workdir, cfg.ntomp, cpi=prod_cpt, reprod=cfg.reproducible)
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
                        ld_seed=cfg.seed + LD_SEED_OFFSET["reequil"], gen_vel=False, forcefield=cfg.forcefield))
        # No -t here: a checkpoint's box overrides the -c gro box, which would
        # undo the affine scaling to the mean box. scaled.gro carries positions,
        # velocities and the correct (mean) box; gen_vel=no reads those velocities.
        _run_gmx(["grompp", "-f", "reequil.mdp", "-c", str(scaled),
                  "-p", npt_result["top"],
                  "-o", "reequil.tpr", "-maxwarn", "0"], cwd=workdir)
        _mdrun(workdir / "reequil", workdir, cfg.ntomp, reprod=cfg.reproducible)

        _write(workdir / "prod.mdp", _prod_mdp(cfg))
        _run_gmx(["grompp", "-f", "prod.mdp", "-c", str(workdir / "reequil.gro"),
                  "-t", str(workdir / "reequil.cpt"), "-p", npt_result["top"],
                  "-o", "prod.tpr", "-maxwarn", "0"], cwd=workdir)
        # Fail fast: catch a wrong box before spending hours on mdrun.
        _assert_box(prod_tpr, box)
        _mdrun(workdir / "prod", workdir, cfg.ntomp, reprod=cfg.reproducible)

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

    # Contiguous, equally long time blocks. Dynasor runs once per block on one
    # shared set of q-points; the full-run result is the block average, so the
    # block errors cost no extra Dynasor time. Adjacent blocks share one frame.
    block_len = (n_frames - 1) // cfg.n_blocks
    if block_len < window_size:
        raise RuntimeError(f"{cfg.n_blocks} blocks of {block_len} frames are shorter than "
                           f"the {window_size}-frame window; lower --n-blocks")
    block_trajs = None
    if cfg.n_blocks > 1:
        block_trajs = [GROMACSTrajectory(topology=tpr, trajectory=xtc, atomic_indices=groups,
                                         frame_start=k * block_len,
                                         frame_stop=(k + 1) * block_len + 1)
                       for k in range(cfg.n_blocks)]
        logger.info("Dynasor: %d blocks of %d frames (%.0f ps), %d windows each",
                    cfg.n_blocks, block_len, block_len * dt_fs / 1000.0,
                    1 + (block_len - window_size) // window_step)

    sample_avg, arrays_path = compute_and_save_sqw(
        traj, dt_fs, cfg.prefix, str(workdir),
        q_max=cfg.q_max, max_q_points=cfg.max_q_points,
        window_size=window_size, window_step=window_step,
        num_q_bins=cfg.num_q_bins, block_trajs=block_trajs)

    box_nm = float(traj.cell[0, 0] / 10.0)
    return {"arrays_npz": arrays_path, "n_blocks": cfg.n_blocks,
            "block_frames": int(block_len), "n_selected_atoms": int(n_selected),
            "n_atoms_total": int(u.atoms.n_atoms),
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


def _viscosity(cfg):
    if cfg.viscosity_mpa_s is not None:
        return cfg.viscosity_mpa_s, cfg.viscosity_source
    if (cfg.solute_label == "glycine" and cfg.forcefield == "amber99sb"
            and cfg.water_model == "tip4pew" and cfg.temperature == 300.0
            and cfg.nmol == 50 and np.isclose(cfg.box_nm_eff, 5.4)):
        return 0.7, "Approximate pure TIP4P-Ew viscosity at 300 K used in running/DESIGN.md"
    return None, None


def _yeh_hummer(temperature, box_nm, viscosity_mpa_s):
    kT = 1.380649e-23 * temperature
    L = box_nm * 1e-9
    corr_m2_s = kT * XI_YEH_HUMMER / (6 * np.pi * (viscosity_mpa_s * 1e-3) * L)
    return corr_m2_s * 1e4  # cm^2/s


def _msd_fft(x):
    """Multi-origin MSD of x[frame, particle, 3], averaged over particles."""
    n = x.shape[0]
    f = np.fft.rfft(x, n=2 * n, axis=0)
    acf = np.fft.irfft(f * f.conj(), axis=0)[:n].sum(axis=2)
    s2 = acf / (n - np.arange(n))[:, None]
    d = (x ** 2).sum(axis=2)
    d = np.concatenate([d, np.zeros((1, d.shape[1]))])
    q = 2.0 * d.sum(axis=0)
    s1 = np.empty_like(s2)
    for m in range(n):
        q = q - d[m - 1] - d[n - m]
        s1[m] = q / (n - m)
    return (s1 - 2.0 * s2).mean(axis=1)


def _msd_fit_window(block_ps):
    """Lag window for the MSD slope: 20-200 ps, shrunk for short blocks."""
    return (min(20.0, 0.1 * block_ps), min(200.0, 0.5 * block_ps))


def _block_d(disp, dt_ps, n_blocks, fit_ps=None):
    """D (cm^2/s) per contiguous block from the multi-origin MSD slope.

    disp[frame, particle, 3] are unwrapped displacements in Angstrom.
    """
    out = []
    for block in np.array_split(disp, n_blocks):
        msd = _msd_fft(np.asarray(block, dtype=np.float64))
        t = np.arange(len(msd)) * dt_ps
        lo, hi = fit_ps if fit_ps is not None else _msd_fit_window(t[-1])
        m = (t >= lo) & (t <= hi)
        out.append(np.polyfit(t[m], msd[m], 1)[0] / 6.0 * 1e-4)
    return np.array(out)


def _block_msd_summary(disp, dt_ps, n_blocks, d_single_origin):
    """Result fields for an MSD-based D: block mean +/- SEM where possible."""
    out = {"D_single_origin_cm2_s": float(d_single_origin)}
    block_frames = len(disp) // max(n_blocks, 1)
    if n_blocks >= 2 and block_frames >= 50:
        d = _block_d(disp, dt_ps, n_blocks)
        lo, hi = _msd_fit_window((block_frames - 1) * dt_ps)
        out.update({"D_cm2_s": float(d.mean()),
                    "D_sem_cm2_s": float(d.std(ddof=1) / np.sqrt(len(d))),
                    "D_blocks_cm2_s": [float(v) for v in d],
                    "n_blocks": int(n_blocks), "fit_lag_ps": [float(lo), float(hi)],
                    "method": "multi-origin Einstein MSD/6 per contiguous block; "
                              "mean and standard error over blocks"})
    else:
        out.update({"D_cm2_s": float(d_single_origin),
                    "method": "single-origin Einstein MSD/6, 2nd-half fit "
                              "(trajectory too short for block averaging)"})
    return out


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
        # Keep the unwrapped displacements about every 1 ps for the
        # multi-origin block estimate (every frame would need several GB).
        stride = max(1, int(round(1.0 / dt_ps)))
        kept = np.zeros(((n - 1) // stride + 1, len(ow), 3), np.float32)
        for i, ts in enumerate(u.trajectory):
            cur = ow.positions
            if i > 0:
                L = ts.dimensions[:3]
                disp = cur - prev
                disp -= L * np.round(disp / L)  # orthorhombic minimum image
                unwrapped += disp
            prev = cur.copy()
            msd[i] = np.mean(np.sum((unwrapped - ref) ** 2, axis=1))
            if i % stride == 0:
                kept[i // stride] = unwrapped - ref
        time_ps = np.arange(n) * dt_ps
        mask = time_ps >= 0.5 * time_ps[-1]  # second half: diffusive regime
        slope, intercept = np.polyfit(time_ps[mask], msd[mask], 1)
        d_cm2 = slope / 6.0 * 1e-4  # 1 Angstrom^2/ps = 1e-4 cm^2/s
        np.savetxt(workdir / "msd_water_O.xvg",
                   np.column_stack([time_ps, msd]),
                   header="time_ps  MSD_Angstrom2 (water O, unwrapped)")
        out = _block_msd_summary(kept, dt_ps * stride, cfg.n_blocks, d_cm2)
        out["n_molecules"] = int(len(ow))
        logger.info("MSD cross-check (water O): D = %.3e cm^2/s", out["D_cm2_s"])
        return {"water_O": out}
    except Exception as exc:
        logger.warning("MSD cross-check skipped: %s", exc)
        return {"error": str(exc)}


def _solute_com_msd(cfg, prod_result, workdir):
    """Mass-weighted displacements of complete peptide molecules in a fixed cell."""
    import MDAnalysis as mda
    u = mda.Universe(prod_result["tpr"], prod_result["xtc"])
    sol = u.select_atoms(PEPTIDE_SELECTION)
    molecule_ids, group = np.unique(sol.molnums, return_inverse=True)
    if len(molecule_ids) != cfg.nmol:
        raise ValueError(f"Expected {cfg.nmol} peptide molecules, found {len(molecule_ids)} "
                         f"with selection {PEPTIDE_SELECTION!r}")
    mass = sol.masses
    total_mass = np.bincount(group, weights=mass)
    prev = sol.positions.copy()
    displacement = np.zeros_like(prev, dtype=float)
    msd = np.empty(len(u.trajectory))
    com_disp = np.zeros((len(u.trajectory), len(molecule_ids), 3), np.float32)
    for i, ts in enumerate(u.trajectory):
        cur = sol.positions
        delta = cur - prev
        box = ts.dimensions[:3]
        displacement += delta - box * np.rint(delta / box)
        prev = cur.copy()
        # Working with displacements cancels initial image offsets even for a
        # molecule split across the periodic boundary in the reference frame.
        com_delta = np.column_stack([
            np.bincount(group, weights=mass * axis) / total_mass
            for axis in displacement.T
        ])
        msd[i] = np.mean(np.sum(com_delta**2, axis=1))
        com_disp[i] = com_delta
    time_ps = np.arange(len(msd)) * u.trajectory.dt
    mask = time_ps >= 0.5 * time_ps[-1]
    slope = np.polyfit(time_ps[mask], msd[mask], 1)[0]
    np.savetxt(workdir / "msd_solute_com.xvg", np.column_stack([time_ps, msd]),
               header="time_ps  MSD_Angstrom2 (peptide molecular COM, unwrapped)")
    out = _block_msd_summary(com_disp, u.trajectory.dt, cfg.n_blocks, slope / 6.0 * 1e-4)
    out.update({"n_molecules": len(molecule_ids), "selection": PEPTIDE_SELECTION,
                "observable": "molecular centre of mass"})
    return out


def q_fit_values(arrays_path, data=None):
    """Q to use in Gamma = hbar D Q^2 for each bin, and how it was obtained.

    Dynasor labels a bin by its centre, but the q-vectors inside generally sit
    elsewhere (the first non-empty bin of a cubic cell holds only 2*pi/L), so
    the fit uses the root-mean-square |q| of the vectors actually averaged.
    Arrays written before this was stored fall back to the raw q-points.
    """
    data = np.load(arrays_path) if data is None else data
    if "q_rms" in data:
        return np.asarray(data["q_rms"], dtype=float), "rms |q| of the q-vectors in each bin"
    raw = Path(str(arrays_path).replace("_sqw_arrays.npz", "_sqw_raw.npz"))
    if raw.is_file():
        _add_scripts_sqw_to_path(PROJECT_ROOT)
        from compute_sqw import bin_q_statistics
        q_points = np.load(raw, allow_pickle=True)["data_dict"].item()["q_points"]
        centre, _, q_rms, _ = bin_q_statistics(q_points, len(data["q_norms"]))
        if np.allclose(centre, data["q_norms"]):
            return q_rms, "rms |q| of the q-vectors in each bin (from the raw q-points)"
    return (np.asarray(data["q_norms"], dtype=float),
            "bin centre (no q-vector statistics available; biased at low q)")


def _fit_partial(q_fit, time_fs, fqt, fqt_blocks, fit_range, q_max_fit):
    """Gamma(q) and D for one incoherent partial, with block errors if available.

    fqt is NOT renormalised: its q -> 0, t = 0 value is the number fraction of
    the selected atoms, which the single-exponential amplitude absorbs.
    """
    gamma = _fit_gamma(q_fit, time_fs, fqt, fit_range)
    d, d_err, n = _fit_D(q_fit, gamma, q_max_fit)
    out = {"D_cm2_s": d, "D_fit_scatter_cm2_s": d_err, "n_q_points_fit": n,
           "f_q_t0": float(np.nanmedian(np.real(fqt[:, 0]))),
           "gamma_meV": gamma, "decay_rate_per_ps": gamma / HBAR_MEV_PS}
    if fqt_blocks is not None and len(fqt_blocks) >= 2:
        g_b = np.array([_fit_gamma(q_fit, time_fs, f, fit_range) for f in fqt_blocks])
        d_b = np.array([_fit_D(q_fit, g, q_max_fit)[0] for g in g_b])
        nb = len(d_b)
        out.update({
            "D_block_mean_cm2_s": float(np.mean(d_b)),
            "D_block_sem_cm2_s": float(np.std(d_b, ddof=1) / np.sqrt(nb)),
            "D_blocks_cm2_s": d_b,
            "n_blocks": nb,
            "gamma_block_mean_meV": np.mean(g_b, axis=0),
            "gamma_block_sem_meV": np.std(g_b, axis=0, ddof=1) / np.sqrt(nb),
        })
    return out


def species_partials(all_arrays, solute_arrays, fit_range, q_max_fit):
    """Total, all-H, solute-H and water-H D from the two saved analyses.

    Water-H is the all-H incoherent F(q,t) minus the solute-H one, formed
    BEFORE any normalisation or fit: both are normalised by the same total
    atom count, so the difference is the water-H partial on the same scale.
    The two files must share q-vectors, bins, time grid and block layout.
    """
    a, s = np.load(all_arrays), np.load(solute_arrays)
    compat = {}
    for key in ("q_norms", "time_fs", "q_rms", "q_count"):
        if key in a and key in s:
            compat[f"same_{key}"] = bool(a[key].shape == s[key].shape
                                         and np.allclose(a[key], s[key], equal_nan=True))
    raws = [Path(str(f).replace("_sqw_arrays.npz", "_sqw_raw.npz"))
            for f in (all_arrays, solute_arrays)]
    if all(r.is_file() for r in raws):
        qa, qs = (np.load(r, allow_pickle=True)["data_dict"].item()["q_points"] for r in raws)
        compat["same_q_vectors"] = bool(qa.shape == qs.shape and np.allclose(qa, qs))
    if "Fqt_incoh_H" not in a or "Fqt_incoh_H" not in s:
        return {"error": "Fqt_incoh_H missing from one of the analyses", "compatibility": compat}
    have_blocks = "Fqt_incoh_H_blocks" in a and "Fqt_incoh_H_blocks" in s
    if have_blocks:
        compat["same_block_layout"] = bool(
            a["Fqt_incoh_H_blocks"].shape == s["Fqt_incoh_H_blocks"].shape)
        have_blocks = compat["same_block_layout"]
    # Same normalisation: the q -> 0, t = 0 values are number fractions of one
    # total, so water-H must be a positive, q-independent fraction.
    q = a["q_norms"]
    real = np.isfinite(q) & (q > Q_ZERO_TOL)
    f0_water = (a["Fqt_incoh_H"][:, 0] - s["Fqt_incoh_H"][:, 0])[real]
    f0_water = f0_water[np.isfinite(f0_water)]          # empty q-bins are NaN
    compat["water_H_fraction_positive_and_q_independent"] = bool(
        f0_water.size > 0 and np.all(f0_water > 0)
        and np.allclose(f0_water, f0_water[0], rtol=1e-6))
    if not all(compat.values()):
        return {"error": "the two analyses are not compatible; no subtraction done",
                "compatibility": compat}

    q_fit, q_def = q_fit_values(all_arrays, a)
    t = a["time_fs"]
    partials = {
        "total": (a["Fqt_incoh"], a["Fqt_incoh_blocks"] if "Fqt_incoh_blocks" in a else None),
        "all_H": (a["Fqt_incoh_H"], a["Fqt_incoh_H_blocks"] if have_blocks else None),
        "solute_H": (s["Fqt_incoh_H"], s["Fqt_incoh_H_blocks"] if have_blocks else None),
        "water_H": (a["Fqt_incoh_H"] - s["Fqt_incoh_H"],
                    a["Fqt_incoh_H_blocks"] - s["Fqt_incoh_H_blocks"] if have_blocks else None),
        "solute_total": (s["Fqt_incoh"],
                         s["Fqt_incoh_blocks"] if "Fqt_incoh_blocks" in s else None),
    }
    out = {name: _fit_partial(q_fit, t, f, fb, fit_range, q_max_fit)
           for name, (f, fb) in partials.items()}
    out["compatibility"] = compat
    out["q_definition"] = q_def
    out["water_H_definition"] = ("all-H minus solute-H incoherent F(q,t), subtracted before "
                                 "normalisation; both normalised by the total atom count")
    out["sources"] = {"all_atoms": str(all_arrays), "solute": str(solute_arrays)}
    return out


def _sibling_all_atom_arrays(cfg, arrays):
    """The all-atom arrays file of the same run, if this is the solute analysis."""
    if cfg.selection.strip() not in ("not resname SOL", PEPTIDE_SELECTION):
        return None
    name = Path(arrays).name
    if "_solute_sqw_arrays.npz" not in name:
        return None
    sibling = Path(arrays).with_name(name.replace("_solute_sqw_arrays.npz", "_sqw_arrays.npz"))
    return sibling if sibling.is_file() else None


def _jsonable(obj):
    """Arrays -> lists, NaN -> None, and a *_m2_s twin for every *_cm2_s value."""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            out[k] = _jsonable(v)
            if isinstance(k, str) and "_cm2_s" in k and v is not None:
                twin = k.replace("_cm2_s", "_m2_s")
                if twin not in obj:
                    arr = np.asarray(v, dtype=float) * 1e-4
                    out[twin] = _jsonable(arr if arr.ndim else float(arr))
        return out
    if isinstance(obj, np.ndarray):
        return [_jsonable(v) for v in obj.tolist()]
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        return float(obj) if np.isfinite(obj) else None
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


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

    fit_range = (cfg.fit_start_ps, cfg.fit_end_ps)
    time_ps = time_fs / 1000.0
    if (cfg.fit_end_ps > time_ps[-1] + 1e-5 or
            np.count_nonzero((time_ps >= cfg.fit_start_ps) & (time_ps <= cfg.fit_end_ps)) < 3):
        raise ValueError(f"Fit interval {fit_range} ps is outside the available lags "
                         "or contains fewer than three samples")
    # Fit against the q actually represented in each bin, not the bin centre.
    q_fit, q_definition = q_fit_values(arrays, data)
    blocks = lambda key: data[key] if key in data else None  # noqa: E731
    fit_tot = _fit_partial(q_fit, time_fs, data["Fqt_incoh"], blocks("Fqt_incoh_blocks"),
                           fit_range, cfg.q_max_fit)
    gamma_tot = fit_tot["gamma_meV"]
    d_tot, d_tot_err, n_tot = (fit_tot["D_cm2_s"], fit_tot["D_fit_scatter_cm2_s"],
                               fit_tot["n_q_points_fit"])
    d_h = d_h_err = float("nan")
    n_h = 0
    gamma_h = None
    fit_h = {}
    if "Fqt_incoh_H" in data:
        fit_h = _fit_partial(q_fit, time_fs, data["Fqt_incoh_H"], blocks("Fqt_incoh_H_blocks"),
                             fit_range, cfg.q_max_fit)
        gamma_h = fit_h["gamma_meV"]
        d_h, d_h_err, n_h = fit_h["D_cm2_s"], fit_h["D_fit_scatter_cm2_s"], fit_h["n_q_points_fit"]

    # Species-resolved row (total, all-H, solute-H, water-H) once both the
    # all-atom and the solute analysis of this run exist.
    species = None
    sibling = _sibling_all_atom_arrays(cfg, arrays)
    if sibling is not None:
        species = species_partials(sibling, arrays, fit_range, cfg.q_max_fit)
        if "error" in species:
            logger.warning("Species partials: %s (%s)", species["error"], species["compatibility"])
        else:
            logger.info("Species D (cm^2/s): " + ", ".join(
                f"{k} {species[k]['D_cm2_s']:.3e}"
                for k in ("total", "all_H", "solute_H", "water_H")))

    box_nm = sqw_result.get("box_nm", cfg.box_nm)
    viscosity, source = _viscosity(cfg)
    yh = _yeh_hummer(cfg.temperature, box_nm, viscosity) if viscosity is not None else None

    title = f"{cfg.solute_label} / {cfg.forcefield} / {cfg.water_model} / {cfg.temperature:g} K"
    plot_sqw_heatmap(arrays, title, str(workdir / "sqw_heatmap.png"))
    plot_fqt_decay(arrays, title, str(workdir / "fqt_decay.png"))

    msd = _msd_cross_check(cfg, sqw_result, workdir) if cfg.msd_check else {}
    solute_msd = _solute_com_msd(cfg, sqw_result, workdir) if cfg.msd_check else {}

    def arr(a):
        return None if a is None else [None if not np.isfinite(v) else float(v) for v in a]

    results = {
        "config": {k: str(v) if isinstance(v, Path) else v for k, v in asdict(cfg).items()},
        "D_total_cm2_s": d_tot, "D_total_err_cm2_s": d_tot_err,
        "D_total_m2_s": d_tot * CM2_PER_S_TO_M2_PER_S,
        "D_H_cm2_s": d_h, "D_H_err_cm2_s": d_h_err,
        "D_total_block_mean_cm2_s": fit_tot.get("D_block_mean_cm2_s"),
        "D_total_block_sem_cm2_s": fit_tot.get("D_block_sem_cm2_s"),
        "D_total_blocks_cm2_s": fit_tot.get("D_blocks_cm2_s"),
        "D_H_block_mean_cm2_s": fit_h.get("D_block_mean_cm2_s"),
        "D_H_block_sem_cm2_s": fit_h.get("D_block_sem_cm2_s"),
        "D_H_blocks_cm2_s": fit_h.get("D_blocks_cm2_s"),
        "n_blocks": fit_tot.get("n_blocks", 1),
        "n_q_points_total_fit": n_tot, "n_q_points_H_fit": n_h,
        "D_total_yeh_hummer_cm2_s": d_tot + yh if yh is not None and np.isfinite(d_tot) else None,
        "yeh_hummer_correction_cm2_s": yh,
        "viscosity_mPa_s": viscosity,
        "viscosity_source": source,
        "water_topology": FORCE_FIELDS[cfg.forcefield].water_keys[cfg.water_model],
        "fit": {"q_max_fit_per_angstrom": cfg.q_max_fit,
                "q_min_fit_per_angstrom": Q_ZERO_TOL,  # excludes the q = 0 bin
                "fit_range_ps": list(fit_range),
                "weighting": "unweighted, free intercept",
                "q_definition": q_definition,
                "D_err_method": "polyfit covariance (fit scatter only)",
                "D_block_sem_method": "D refitted in each contiguous time block; "
                                      "standard error of the block values"},
        "msd_cross_check": msd,
        "solute_com_msd": solute_msd,
        "D_solute_com_cm2_s": solute_msd.get("D_cm2_s"),
        "D_solute_com_sem_cm2_s": solute_msd.get("D_sem_cm2_s"),
        "D_solute_com_yeh_hummer_cm2_s": (solute_msd["D_cm2_s"] + yh
                                           if solute_msd and yh is not None else None),
        "q_per_angstrom": arr(q_fit),
        "q_bin_centre_per_angstrom": arr(q),
        "q_bin_count": data["q_count"] if "q_count" in data else None,
        "gamma_total_meV": arr(gamma_tot),
        "gamma_H_meV": arr(gamma_h),
        "gamma_total_block_sem_meV": fit_tot.get("gamma_block_sem_meV"),
        "gamma_H_block_sem_meV": fit_h.get("gamma_block_sem_meV"),
        "decay_rate_total_per_ps": fit_tot["decay_rate_per_ps"],
        "decay_rate_H_per_ps": fit_h.get("decay_rate_per_ps"),
        "species": species,
        "checks": checks,
        "f_incoh_t0_expected": f0_expected,
        "sqw": {k: v for k, v in sqw_result.items() if not k.endswith("_npz")},
        "arrays_npz": arrays,
        "provenance": _provenance(cfg.project_root),
    }
    results_path = workdir / "results.json"
    _write(results_path, json.dumps(_jsonable(results), indent=2, default=_json_default))
    logger.info("Results written to %s", results_path)
    logger.info("D_total = %.3e (+-%.1e) cm^2/s ; D_H = %.3e cm^2/s",
                d_tot, d_tot_err, d_h)

    # Hard gates AFTER results.json is written, so a failure never discards D.
    hard = ("f_incoh_t0_matches_norm", "q_range_covers_qens")
    if not all(checks[k] for k in hard):
        raise RuntimeError(f"S(q,w) hard validation failed: "
                           f"{ {k: checks[k] for k in hard} } (results.json saved)")
    if not np.isfinite(d_tot):
        raise RuntimeError("Diffusion fit failed: <3 valid Gamma(q) points inside the configured q range "
                           "(results.json saved)")
    return {"results_json": str(results_path), "D_total_cm2_s": d_tot,
            "D_H_cm2_s": d_h, "D_total_m2_s": d_tot * CM2_PER_S_TO_M2_PER_S}


# ---------------------------------------------------------------------------
# Stages 8-10 (TaskBlaster route): species split, row check, HDF5 export.
# They take the results of both analyses explicitly, so they do not depend on
# the two analyses sharing a directory.
# ---------------------------------------------------------------------------

HARD_CHECKS = ("f_incoh_t0_matches_norm", "q_range_covers_qens")


def species_stage(cfg, workdir, all_sqw, solute_sqw):
    """Total, all-H, water-H and solute-H partials from the two Dynasor results."""
    _add_scripts_sqw_to_path(cfg.project_root)
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    species = species_partials(all_sqw["arrays_npz"], solute_sqw["arrays_npz"],
                               (cfg.fit_start_ps, cfg.fit_end_ps), cfg.q_max_fit)
    path = workdir / "species.json"
    _write(path, json.dumps(_jsonable(species), indent=2, default=_json_default))
    if "error" in species:
        raise RuntimeError(f"Species partials: {species['error']} "
                           f"({species['compatibility']}); see {path}")
    return {"species_json": str(path),
            **{f"D_{k}_m2_s": species[k]["D_block_mean_cm2_s"] * 1e-4
               for k in ("total", "all_H", "water_H", "solute_H")}}


def row_problems(all_results, solute_results, species):
    """Reasons why a run is not a complete dataset row (empty list = complete)."""
    bad = []
    for name, r in (("all-atom", all_results), ("solute", solute_results)):
        for c in HARD_CHECKS:
            if not r["checks"].get(c):
                bad.append(f"{name} analysis: check {c} failed")
        n = (r.get("solute_com_msd") or {}).get("n_molecules")
        if n != r["config"]["nmol"]:
            bad.append(f"{name} analysis: {n} solute molecules found, "
                       f"expected {r['config']['nmol']}")
        if r.get("n_blocks", 1) < 2:
            bad.append(f"{name} analysis: no block errors")
    if not species or "error" in species:
        bad.append("species split: " + str((species or {}).get("error", "missing")))
    else:
        for k in ("total", "all_H", "water_H", "solute_H"):
            if k not in species or species[k].get("D_block_sem_cm2_s") is None:
                bad.append(f"species split: {k} missing or without block error")
    return bad


def row_check_stage(cfg, workdir, all_result, solute_result, species_result):
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    load = lambda p: json.loads(Path(p).read_text())  # noqa: E731
    bad = row_problems(load(all_result["results_json"]), load(solute_result["results_json"]),
                       load(species_result["species_json"]))
    _write(workdir / "row_check.json", json.dumps({"complete": not bad, "problems": bad}, indent=2))
    if bad:
        raise RuntimeError("Row is not complete: " + "; ".join(bad))
    return {"complete": True}


def export_hdf5_stage(cfg, workdir, system, npt_result, prod_result, all_sqw, solute_sqw,
                      all_result, solute_result, species_result, row_check):
    """One HDF5 file for the run; also copied to <project>/running/results/."""
    if not row_check.get("complete"):
        raise RuntimeError("row check did not pass; refusing to export")
    _add_scripts_sqw_to_path(cfg.project_root)
    from build_hdf5 import build_run_file

    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    out = workdir / f"{cfg.run_id}.h5"
    build_run_file(
        out, run_id=cfg.run_id,
        all_results=all_result["results_json"], solute_results=solute_result["results_json"],
        species=species_result["species_json"],
        all_arrays=all_sqw["arrays_npz"], solute_arrays=solute_sqw["arrays_npz"],
        neutron_npz=all_sqw.get("neutron_npz"),
        prepare=system, npt=npt_result, prod=prod_result,
        msd_dir=Path(all_result["results_json"]).parent,
        extra={"taskblaster_task_dir": str(workdir)})
    results_dir = Path(cfg.project_root) / "running" / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    final = results_dir / out.name
    shutil.copy2(out, final)
    logger.info("HDF5 written: %s", final)
    return {"hdf5": str(final), "hdf5_task_copy": str(out)}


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
    # Older manifests only supported AMBER and the fixed (unnamed-sequence)
    # build. These omitted inputs have unambiguous historical values.
    legacy = {"forcefield": "amber99sb", "sequence": "", "concentration_M": 0.0}
    stored = {**{k: v for k, v in legacy.items() if k in keys}, **stored}
    return stored == current


def run_all(cfg, run_dir, force=False, dry_run=False, md_only=False):
    requested_stages = STAGES[:5] if md_only else STAGES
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
        if not md_only:
            print(f"Dynasor       : window {cfg.window_ps} ps, step "
                  f"{cfg.window_step or 'window_size'}, q_max {cfg.q_max} /A, "
                  f"{cfg.num_q_bins} bins, <= {cfg.max_q_points} q-points")
        print(f"mdrun         : -ntmpi 1 -ntomp {cfg.ntomp}{' -reprod' if cfg.reproducible else ''}, seed {cfg.seed}")
        print("Stages:")
        for i, (name, _) in enumerate(requested_stages, 1):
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
    for i, (name, func) in enumerate(requested_stages, 1):
        st = stages.get(name, {})
        cached = (not force and not rerun_from and st
                  and _outputs_present(st.get("result", {}))
                  and _params_match(cfg, name, st.get("params", {})))
        if cached:
            logger.info("[%d/7] %s: cached, skipping", i, name)
            results[name] = st["result"]
            continue
        if not rerun_from:
            for later_name, _ in STAGES[i-1:]:
                stages.pop(later_name, None)
            manifest_path.write_text(json.dumps({"stages": stages}, indent=2))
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

    if md_only:
        return results
    final = results["analyze_results"]
    logger.info("DONE. D_total = %.3e cm^2/s, D_H = %.3e cm^2/s. Results: %s",
                final["D_total_cm2_s"], final["D_H_cm2_s"], final["results_json"])
    return results


def add_fit_arguments(parser):
    parser.add_argument("--fit-start-ps", type=float)
    parser.add_argument("--fit-end-ps", type=float)
    parser.add_argument("--q-max-fit", type=float, help="Diffusion fit upper cutoff in Å^-1")
    parser.add_argument("--viscosity-mpa-s", type=float, help="Dynamic viscosity in mPa s")
    parser.add_argument("--viscosity-source", help="Source for the state-point viscosity")


def fit_overrides(args):
    if (args.viscosity_mpa_s is None) != (args.viscosity_source is None):
        raise ValueError("Provide --viscosity-mpa-s and --viscosity-source together")
    keys = ("fit_start_ps", "fit_end_ps", "q_max_fit", "viscosity_mpa_s", "viscosity_source")
    return {key: getattr(args, key) for key in keys if getattr(args, key) is not None}


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    add_fit_arguments(p)
    p.add_argument("--md-only", action="store_true", help="Stop after gated NVT production")
    p.add_argument("--molecule", default="glycine")
    p.add_argument("--sequence", default="",
                   help="peptide sequence of >=2 standard AAs (e.g. GG, AG); built via rdkit")
    p.add_argument("--forcefield", default="amber99sb")
    p.add_argument("--water-model", help="Defaults to TIP4P-Ew for AMBER and CHARMM TIP3P for CHARMM27")
    p.add_argument("--temperature", type=float, default=300.0)
    p.add_argument("--nmol", type=int, default=50)
    p.add_argument("--box-nm", type=float, default=5.4)
    p.add_argument("--concentration", type=float, default=0.0, dest="concentration_M",
                   help="if >0, size the box from nmol/concentration (M) instead of --box-nm")
    p.add_argument("--prod-ns", type=float, default=10.0)
    p.add_argument("--frame-fs", type=float, default=100.0)
    p.add_argument("--dt-fs", type=float, default=2.0,
                   help="production timestep in fs (equilibration stages stay at 2 fs)")
    p.add_argument("--ntomp", type=int, default=12)
    p.add_argument("--seed", type=int, default=20261203)
    p.add_argument("--window-ps", type=float, default=60.0)
    p.add_argument("--window-step", type=int, default=0,
                   help="Dynasor window step in frames (0 = non-overlapping)")
    p.add_argument("--q-max", type=float, default=2.5)
    p.add_argument("--max-q-points", type=int, default=500)
    p.add_argument("--num-q-bins", type=int, default=30)
    p.add_argument("--n-blocks", type=int, default=5,
                   help="contiguous time blocks for block-averaged Gamma(q) and D errors")
    p.add_argument("--disk-budget-gb", type=float, default=40.0)
    p.add_argument("--keep-intermediates", action="store_true")
    p.add_argument("--selection", default="",
                   help="MDAnalysis selection for scattering atoms (default: all real atoms)")
    p.add_argument("--no-msd-check", action="store_true")
    p.add_argument("--reproducible", action="store_true",
                   help="mdrun -reprod (fixed thread count) for bitwise-reproducible trajectories")
    p.add_argument("--run-dir", default=None)
    p.add_argument("--project-root", default=str(PROJECT_ROOT))
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--force", action="store_true", help="ignore cached stages")
    a = p.parse_args()

    cfg = RunConfig(project_root=Path(a.project_root).resolve(),
                    molecule=a.molecule, sequence=a.sequence, forcefield=a.forcefield,
                    water_model=a.water_model, temperature=a.temperature,
                    nmol=a.nmol, box_nm=a.box_nm, concentration_M=a.concentration_M,
                    prod_ns=a.prod_ns,
                    frame_fs=a.frame_fs, dt_fs=a.dt_fs, ntomp=a.ntomp, seed=a.seed,
                    window_ps=a.window_ps, window_step=a.window_step,
                    q_max=a.q_max, max_q_points=a.max_q_points,
                    num_q_bins=a.num_q_bins, n_blocks=a.n_blocks, disk_budget_gb=a.disk_budget_gb,
                    keep_intermediates=a.keep_intermediates, selection=a.selection,
                    msd_check=not a.no_msd_check, reproducible=a.reproducible, **fit_overrides(a))
    cfg.validate()
    run_dir = Path(a.run_dir).resolve() if a.run_dir else \
        Path(__file__).resolve().parent / "runs" / cfg.tag
    run_all(cfg, run_dir, force=a.force, dry_run=a.dry_run, md_only=a.md_only)


if __name__ == "__main__":
    main()
