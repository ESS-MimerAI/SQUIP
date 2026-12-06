"""TaskBlaster workflow for the SQUIP benchmark series.

Layout (one subtree per state point, one sub-subtree per analysis variant)::

    tree/<tag>/prepare_system
    tree/<tag>/energy_minimize
    tree/<tag>/nvt_equilibrate
    tree/<tag>/npt_equilibrate
    tree/<tag>/production_md
    tree/<tag>/<analysis>/compute_sqw
    tree/<tag>/<analysis>/analyze_results

with ``<tag>`` e.g. ``glycine_amber99sb_tip4pew_300K`` and ``<analysis>`` a key
of ``ANALYSES``. All analysis variants of a state point read the same
production trajectory, so adding a selection never repeats the MD.

Usage (from this directory, in the 'squip' conda environment)::

    ./tb.sh init tasks            # first time only
    ./tb.sh workflow workflow.py  # (re-)register after editing the lists below
    ./tb.sh run tree              # or: ./tb.sh run tree/<tag>
    ./tb.sh ls

Edit ``STATE_POINTS`` and ``ANALYSES`` to define the series. Each task receives
only the parameters its output depends on, so e.g. changing a q-setting
conflicts only the analysis tasks. Thread count and disk budget are not task
inputs; set them in the worker's environment (SQUIP_NTOMP,
SQUIP_DISK_BUDGET_GB — see tasks.py). See running/DESIGN.md.
"""

from dataclasses import asdict

import taskblaster as tb

from pipeline import PEPTIDE_SELECTION, STAGE_PARAMS, RunConfig

# ---------------------------------------------------------------------------
# The series. Each entry overrides RunConfig defaults for one state point.
# ---------------------------------------------------------------------------

STATE_POINTS = [
    {},  # glycine / amber99sb / tip4pew / 300 K, 10 ns (RunConfig defaults)
    # {"temperature": 350.0},
    # {"water_model": "tip3p"},
]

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


def workflow(runner):
    seen = set()
    for overrides in STATE_POINTS:
        cfg = RunConfig(**overrides)
        cfg.validate()
        if cfg.tag in seen:
            raise ValueError(f"duplicate state point '{cfg.tag}' in STATE_POINTS")
        seen.add(cfg.tag)

        point = runner.with_subdirectory(cfg.tag)
        sim = SQUIPSimulation(
            prepare_params=_sim_params(cfg, "prepare_system"),
            em_params=_sim_params(cfg, "energy_minimize"),
            nvt_params=_sim_params(cfg, "nvt_equilibrate"),
            npt_params=_sim_params(cfg, "npt_equilibrate"),
            prod_params=_sim_params(cfg, "production_md"),
        )
        point.run_workflow(sim)

        for name, analysis_overrides in ANALYSES.items():
            acfg = RunConfig(**{**overrides, **analysis_overrides})
            acfg.validate()
            point.with_subdirectory(name).run_workflow(SQUIPAnalysis(
                prod_result=sim.production_md,
                sqw_params=_sqw_params(acfg),
                analyze_params=_analyze_params(acfg),
            ))
