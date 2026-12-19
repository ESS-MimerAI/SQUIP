"""TaskBlaster workflow for the SQUIP benchmark series.

Layout (one subtree per state point, one sub-subtree per analysis variant)::

    tree/<run_id>/prepare_system
    tree/<run_id>/energy_minimize
    tree/<run_id>/nvt_equilibrate
    tree/<run_id>/npt_equilibrate
    tree/<run_id>/production_md
    tree/<run_id>/<analysis>/compute_sqw
    tree/<run_id>/<analysis>/analyze_results
    tree/<run_id>/species          water-H / solute-H split from both analyses
    tree/<run_id>/row_check        fails unless the row is complete
    tree/<run_id>/export_hdf5      -> running/results/<run_id>.h5

with ``<run_id>`` e.g. ``AG_amber99sb_tip4pew_300K_n50_L5.4nm_s29332870`` and
``<analysis>`` a key of ``ANALYSES``. All analysis variants of a state point
read the same production trajectory, so adding a selection never repeats the MD.

State points come from the request files ``requests/*.json`` (one JSON object
of RunConfig overrides each, written by ``squip_run.py``) and from the
``STATE_POINTS`` list below. See FULL_RUN_DESIGN.md.

Usage (from this directory, in the 'squip' conda environment)::

    ./tb.sh init tasks            # first time only
    ./tb.sh workflow workflow.py  # (re-)register after editing the lists below
    ./tb.sh run tree              # or: ./tb.sh run tree/<tag>
    ./tb.sh ls

Add request files (or edit ``STATE_POINTS``) and ``ANALYSES`` to define the series. Each task receives
only the parameters its output depends on, so e.g. changing a q-setting
conflicts only the analysis tasks. Thread count and disk budget are not task
inputs; set them in the worker's environment (SQUIP_NTOMP,
SQUIP_DISK_BUDGET_GB — see tasks.py). See running/DESIGN.md.
"""

import json
from dataclasses import asdict
from pathlib import Path

import taskblaster as tb

from pipeline import PEPTIDE_SELECTION, STAGE_PARAMS, RunConfig

# ---------------------------------------------------------------------------
# The series. Each entry overrides RunConfig defaults for one state point.
# ---------------------------------------------------------------------------

STATE_POINTS = [
    # {},  # glycine / amber99sb / tip4pew / 300 K, 10 ns (RunConfig defaults)
    # {"temperature": 350.0},
    # {"sequence": "GG", "seed": 20261305},
]

REQUESTS_DIR = Path(__file__).resolve().parent / "requests"


def _requests():
    """RunConfig overrides from requests/*.json, in file-name order."""
    return [json.loads(p.read_text()) for p in sorted(REQUESTS_DIR.glob("*.json"))]


# analysis name -> RunConfig overrides for stages 6-7 (selection, q-settings).
ANALYSES = {
    "all": {"selection": ""},
    "solute": {"selection": PEPTIDE_SELECTION},
}

# ---------------------------------------------------------------------------

# Never task inputs: they do not change the result (see tasks.py for ntomp and
# disk budget; project_root is derived from the file location).
_NOT_INPUTS = ("project_root", "ntomp", "disk_budget_gb", "keep_intermediates")
# Needed by the analysis stages for file prefixes and plot titles.
_IDENTITY = ("molecule", "sequence", "forcefield", "water_model", "temperature")


def _subset(cfg, keys):
    full = asdict(cfg)
    return {k: full[k] for k in keys}


def _sim_params(cfg, stage):
    return _subset(cfg, STAGE_PARAMS[stage])


def _sqw_params(cfg):
    return _subset(cfg, dict.fromkeys(_IDENTITY + STAGE_PARAMS["compute_sqw"]))


def _analyze_params(cfg):
    # Everything that defines the result, so results.json records the real
    # configuration. Any change here already invalidates an upstream task.
    return {k: v for k, v in asdict(cfg).items() if k not in _NOT_INPUTS}


@tb.workflow
class SQUIPSimulation:
    """System build, equilibration and NVT production for one state point."""

    prepare_params = tb.var()
    em_params = tb.var()
    nvt_params = tb.var()
    npt_params = tb.var()
    prod_params = tb.var()

    @tb.task
    def prepare_system(self):
        """pdb2gmx -> insert-molecules -> solvate -> genion neutralisation check."""
        return tb.node("prepare_system", params=self.prepare_params)

    @tb.task
    def energy_minimize(self):
        """Steepest-descent minimisation (Fmax < 1000 kJ/mol/nm)."""
        return tb.node("energy_minimize", system=self.prepare_system,
                       params=self.em_params)

    @tb.task
    def nvt_equilibrate(self):
        """100 ps NVT at the target temperature."""
        return tb.node("nvt_equilibrate", em_result=self.energy_minimize,
                       params=self.nvt_params)

    @tb.task
    def npt_equilibrate(self):
        """1 ns NPT (C-rescale) at the target temperature, 1 bar -> mean box."""
        return tb.node("npt_equilibrate", nvt_result=self.nvt_equilibrate,
                       params=self.npt_params)

    @tb.task
    def production_md(self):
        """Scale to mean box, brief NVT re-equil, gated NVT production."""
        return tb.node("production_md", npt_result=self.npt_equilibrate,
                       system=self.prepare_system, params=self.prod_params)


@tb.workflow
class SQUIPAnalysis:
    """Dynasor S(q,w) and D for one selection of one production trajectory."""

    prod_result = tb.var()
    sqw_params = tb.var()
    analyze_params = tb.var()

    @tb.task
    def compute_sqw(self):
        """Dynasor S(q,w) / F(q,t) on the constant-cell trajectory."""
        return tb.node("compute_sqw", prod_result=self.prod_result,
                       params=self.sqw_params)

    @tb.task
    def analyze_results(self):
        """Validation, Gamma(q), D (H-only + total), error, cross-checks, plots."""
        return tb.node("analyze_results", sqw_result=self.compute_sqw,
                       params=self.analyze_params)


@tb.workflow
class SQUIPRow:
    """Species split, completeness check and HDF5 export for one run."""

    system = tb.var()
    npt_result = tb.var()
    prod_result = tb.var()
    all_sqw = tb.var()
    solute_sqw = tb.var()
    all_result = tb.var()
    solute_result = tb.var()
    params = tb.var()

    @tb.task
    def species(self):
        """Total, all-H, water-H and solute-H partials with block errors."""
        return tb.node("species", all_sqw=self.all_sqw, solute_sqw=self.solute_sqw,
                       params=self.params)

    @tb.task
    def row_check(self):
        """Fails unless both analyses and the species split form a complete row."""
        return tb.node("row_check", all_result=self.all_result,
                       solute_result=self.solute_result, species_result=self.species,
                       params=self.params)

    @tb.task
    def export_hdf5(self):
        """One HDF5 file for the run, copied to running/results/."""
        return tb.node("export_hdf5", system=self.system, npt_result=self.npt_result,
                       prod_result=self.prod_result, all_sqw=self.all_sqw,
                       solute_sqw=self.solute_sqw, all_result=self.all_result,
                       solute_result=self.solute_result, species_result=self.species,
                       row_check_result=self.row_check, params=self.params)


def workflow(runner):
    seen = set()
    for overrides in STATE_POINTS + _requests():
        cfg = RunConfig(**overrides)
        cfg.validate()
        if cfg.run_id in seen:
            raise ValueError(f"duplicate run '{cfg.run_id}'")
        seen.add(cfg.run_id)

        point = runner.with_subdirectory(cfg.run_id)
        sim = SQUIPSimulation(
            prepare_params=_sim_params(cfg, "prepare_system"),
            em_params=_sim_params(cfg, "energy_minimize"),
            nvt_params=_sim_params(cfg, "nvt_equilibrate"),
            npt_params=_sim_params(cfg, "npt_equilibrate"),
            prod_params=_sim_params(cfg, "production_md"),
        )
        point.run_workflow(sim)

        analyses = {}
        for name, analysis_overrides in ANALYSES.items():
            acfg = RunConfig(**{**overrides, **analysis_overrides})
            acfg.validate()
            analyses[name] = SQUIPAnalysis(
                prod_result=sim.production_md,
                sqw_params=_sqw_params(acfg),
                analyze_params=_analyze_params(acfg),
            )
            point.with_subdirectory(name).run_workflow(analyses[name])

        if {"all", "solute"} <= set(analyses):
            # A runner object runs one workflow, so take a fresh one for the
            # same subtree (the task names do not overlap with SQUIPSimulation).
            runner.with_subdirectory(cfg.run_id).run_workflow(SQUIPRow(
                system=sim.prepare_system,
                npt_result=sim.npt_equilibrate,
                prod_result=sim.production_md,
                all_sqw=analyses["all"].compute_sqw,
                solute_sqw=analyses["solute"].compute_sqw,
                all_result=analyses["all"].analyze_results,
                solute_result=analyses["solute"].analyze_results,
                params=_analyze_params(cfg),
            ))
