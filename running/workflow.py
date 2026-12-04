"""TaskBlaster workflow for the SQUIP benchmark pipeline.

First benchmark point: glycine zwitterion / AMBER99SB-ILDN / TIP4P-Ew / 300 K.
NVT production at the mean NPT box, 10 ns with frames every 100 fs, ending in
S(q,w) and the diffusion coefficient D (H-only and number-weighted total).

Usage (from this directory, in the 'squip' conda environment)::

    ./tb.sh init tasks            # first time only
    ./tb.sh workflow workflow.py
    ./tb.sh run .
    ./tb.sh ls

The full configuration is carried in a single ``params`` dict (built from
RunConfig defaults) so every task — including analyze_results — sees the actual
settings. Override values in ``workflow()`` below. See running/DESIGN.md.
"""

from dataclasses import asdict
from pathlib import Path

import taskblaster as tb

from pipeline import RunConfig


@tb.workflow
class SQUIPBenchmark:
    params = tb.var()

    @tb.task
    def prepare_system(self):
        """pdb2gmx -> insert-molecules -> solvate -> genion neutralisation check."""
        return tb.node("prepare_system", params=self.params)

    @tb.task
    def energy_minimize(self):
        """Steepest-descent minimisation (Fmax < 1000 kJ/mol/nm)."""
        return tb.node("energy_minimize", system=self.prepare_system, params=self.params)

    @tb.task
    def nvt_equilibrate(self):
        """100 ps NVT at the target temperature."""
        return tb.node("nvt_equilibrate", em_result=self.energy_minimize, params=self.params)

    @tb.task
    def npt_equilibrate(self):
        """200 ps NPT (C-rescale) at the target temperature, 1 bar -> mean box."""
        return tb.node("npt_equilibrate", nvt_result=self.nvt_equilibrate, params=self.params)

    @tb.task
    def production_md(self):
        """Scale to mean box, brief NVT re-equil, disk-guarded NVT production."""
        return tb.node("production_md", npt_result=self.npt_equilibrate,
                       system=self.prepare_system, params=self.params)

    @tb.task
    def compute_sqw(self):
        """Dynasor S(q,w) / F(q,t) on the constant-cell trajectory."""
        return tb.node("compute_sqw", prod_result=self.production_md, params=self.params)

    @tb.task
    def analyze_results(self):
        """Validation, Gamma(q), D (H-only + total), error, cross-checks, plots."""
        return tb.node("analyze_results", sqw_result=self.compute_sqw, params=self.params)


def workflow(runner):
    project_root = str(Path(__file__).resolve().parent.parent)
    params = asdict(RunConfig(project_root=Path(project_root)))
    params["project_root"] = project_root
    # Override defaults here if needed, e.g.:
    # params.update(prod_ns=2.0, ntomp=4, selection="not resname SOL")
    runner.run_workflow(SQUIPBenchmark(params=params))
