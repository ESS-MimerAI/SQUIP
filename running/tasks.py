"""TaskBlaster task functions for the SQUIP benchmark pipeline.

Thin wrappers around running/pipeline.py — the pipeline module is the single
source of truth. Each task runs in its own TaskBlaster task directory (the CWD)
and returns a dict of absolute paths that downstream tasks consume.

Every task receives the *full* ``params`` dict so that ``results.json`` records
the configuration actually used (not dataclass defaults). The TaskBlaster
repository must point at this module: ``.taskblaster/pymodule`` = ``tasks``.
"""

import logging
import os
import sys
from pathlib import Path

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
    p["project_root"] = Path(p["project_root"])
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
