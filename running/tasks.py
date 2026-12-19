"""TaskBlaster task functions for the SQUIP benchmark pipeline.

Thin wrappers around running/pipeline.py — the pipeline module is the single
source of truth. Each task runs in its own TaskBlaster task directory (the CWD)
and returns a dict of absolute paths that downstream tasks consume.

Each task receives only the parameters its output depends on (see
``workflow.py``), so changing one setting conflicts only the tasks it affects.
Settings that do not change the science are NOT task inputs; they come from the
worker's environment:

    SQUIP_NTOMP            OpenMP threads for mdrun      (default: RunConfig.ntomp)
    SQUIP_DISK_BUDGET_GB   production disk budget in GB  (default: RunConfig.disk_budget_gb)

The project root is taken from this file's location. The TaskBlaster repository
must point at this module: ``.taskblaster/pymodule`` = ``tasks``.
"""

import logging
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import pipeline

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s [%(name)s] %(message)s",
)


def tb_init_repo(root, read_only=False):
    from taskblaster.repository import Repository
    return Repository(root, read_only=read_only)


def _cfg(params):
    p = dict(params)
    if "SQUIP_NTOMP" in os.environ:
        p["ntomp"] = int(os.environ["SQUIP_NTOMP"])
    if "SQUIP_DISK_BUDGET_GB" in os.environ:
        p["disk_budget_gb"] = float(os.environ["SQUIP_DISK_BUDGET_GB"])
    return pipeline.RunConfig(**p)


def prepare_system(params):
    return pipeline.prepare_system(_cfg(params), os.getcwd())


def energy_minimize(system, params):
    return pipeline.energy_minimize(_cfg(params), os.getcwd(), system)


def nvt_equilibrate(em_result, params):
    return pipeline.nvt_equilibrate(_cfg(params), os.getcwd(), em_result)


def npt_equilibrate(nvt_result, params):
    return pipeline.npt_equilibrate(_cfg(params), os.getcwd(), nvt_result)


def production_md(npt_result, system, params):
    return pipeline.production_md(_cfg(params), os.getcwd(),
                                  npt_result, system["n_atoms"])


def compute_sqw(prod_result, params):
    return pipeline.compute_sqw(_cfg(params), os.getcwd(), prod_result)


def analyze_results(sqw_result, params):
    return pipeline.analyze_results(_cfg(params), os.getcwd(), sqw_result)


def species(all_sqw, solute_sqw, params):
    return pipeline.species_stage(_cfg(params), os.getcwd(), all_sqw, solute_sqw)


def row_check(all_result, solute_result, species_result, params):
    return pipeline.row_check_stage(_cfg(params), os.getcwd(), all_result,
                                    solute_result, species_result)


def export_hdf5(system, npt_result, prod_result, all_sqw, solute_sqw, all_result,
                solute_result, species_result, row_check_result, params):
    return pipeline.export_hdf5_stage(
        _cfg(params), os.getcwd(), system, npt_result, prod_result, all_sqw, solute_sqw,
        all_result, solute_result, species_result, row_check_result)
