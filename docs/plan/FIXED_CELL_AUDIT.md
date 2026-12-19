# Fixed-cell audit

Date: 2026-12-17. Deliverable E5 of `docs/INITIAL_COLLAB_PLAN.md`, answering
finding F7. Status: draft for sign-off by the audit owner.

## Summary

- **The protocol under audit is no longer used.** No number in dataset v0
  comes from a trajectory whose box was rewritten after the simulation.
- **Decision: change the protocol, and the change is already made.** All
  production runs are now true constant-volume (NVT) simulations at the mean
  box of a preceding NPT run.
- **No comparison run was made.** The plan asked for F_incoh(Q,t) from a
  rewritten-box NPT trajectory against a true fixed-cell run. That comparison
  would measure the error of a protocol that produced none of the delivered
  data, so it was dropped. SEAIF has been notified.
- **What this note gives instead** is the evidence that each delivered
  trajectory is at the intended state point, and two sensitivity checks on
  the reference system.

## 1. The original concern (F7)

Dynasor needs one constant cell, because the Q vectors are built from the
reciprocal lattice. The first workflow ran production in NPT, where the box
fluctuates, and then made the cell constant after the fact
(`fix_box_trajectory` in `workflow/taskblaster/tasks.py`):

- `gmx trjconv -box` wrote the same box into every frame;
- the box used was that of the first frame, not the mean;
- the atomic coordinates were not rescaled to match.

Three things were unverified:

1. The Q vectors are commensurate with the written box, not with the box each
   frame was simulated in.
2. Unwrapping across periodic boundaries with the written box puts a small
   error into each boundary crossing.
3. The barostat rescales coordinates at every step, which adds a
   non-diffusive component to every displacement.

For scale: in the 1 ns NPT run of the Ala-Gly system the box length
fluctuates by 0.008 nm (0.15%) around 5.326 nm. These effects are therefore
expected to be small, but this is an estimate, not a measurement, and the
first-frame box can sit one or two such fluctuations away from the mean.

## 2. The protocol used for dataset v0

Implemented in `running/pipeline.py` and used for all eight rows and for the
runs made through TaskBlaster:

1. **NPT equilibration, 1 ns** (C-rescale barostat, 1 bar, τ_p = 1 ps). The
   mean box is taken over the second half.
2. **Rescale to the mean box.** The final NPT configuration is scaled
   affinely to the mean box, keeping its velocities.
3. **NVT re-equilibration, 20 ps**, at that box.
4. **NVT production, 10 ns**, V-rescale thermostat (τ = 0.5 ps), no pressure
   coupling, frames every 0.1 ps.

Consequences for the three concerns:

- The cell is constant during the simulation, so the Q vectors are exact for
  every frame and unwrapping is exact.
- No barostat acts during production, so no rescaling enters the
  displacements.
- What remains is the usual question for any NVT run: is the fixed volume the
  equilibrium one? Section 3 answers it for each run.

## 3. Evidence that each run is at the intended state point

Every run must pass these gates or the pipeline stops before analysis:

| Gate | Criterion |
|---|---|
| NPT box converged | Mean box of the two halves of the NPT run (first 100 ps left out) agree within 0.004 nm, the change equivalent to about 50 bar |
| Production box | Equal to the mean NPT box within 0.001 nm |
| Trajectory complete | Clean finish and the expected frame count |
| Temperature | Second-half mean within 5 K of target |
| Pressure | Full-run mean within 50 bar of 1 bar (or 4 standard errors, if larger) |

The NPT gate was first a limit on the fitted box drift (0.01 nm/ns). That
test gave false alarms from slow box fluctuations and was replaced on
2026-12-19 by the comparison of half-means. Applied to the saved NPT
trajectories of 23 runs, including every dataset row, the half-mean
difference has a root-mean-square of 0.0011 nm and a maximum of 0.0029 nm, so
all rows pass the present gate. The drift is still recorded for information.

Measured values (10 ns production; pressure with its standard error):

| Run | Box (nm) | NPT drift (nm/ns) | Mean T (K) | Mean P (bar) |
|---|---|---|---|---|
| 1 Glycine, AMBER, 300 K | 5.2980 | −0.0006 | 300.15 | −1.8 ± 5.9 |
| 2 Glycine, AMBER, 350 K | 5.3479 | −0.0032 | 349.94 | 1.2 ± 6.4 |
| 3 Glycine, CHARMM, 300 K | 5.2783 | −0.0032 | 299.99 | 9.8 ± 6.1 |
| 4 Glycine, CHARMM, 350 K | 5.3650 | −0.0033 | 350.13 | 6.0 ± 6.4 |
| 5 Gly-Gly, AMBER, 300 K | 5.3269 | 0.0060 | 300.06 | 7.2 ± 6.8 |
| 6 Gly-Gly, AMBER, 350 K | 5.3614 | 0.0013 | 349.86 | −1.5 ± 6.7 |
| 7 Gly-Gly, CHARMM, 300 K | 5.2642 | 0.0069 | 300.19 | 16.1 ± 6.5 |
| 8 Gly-Gly, CHARMM, 350 K | 5.3483 | 0.0086 | 349.80 | 3.8 ± 6.4 |
| Ala-Gly, AMBER, 300 K (TaskBlaster) | 5.3264 | 0.0031 | 300.03 | 18.4 ± 6.7 |

All mean temperatures are within 0.2 K of target and all mean pressures
within 20 bar of 1 bar. The same values are stored in each row's HDF5 file
under `/metadata/md`.

## 4. Sensitivity checks on the reference system

Reference: glycine, AMBER99SB-ILDN / TIP4P-Ew, 300 K (point 1). D in
10⁻⁹ m²/s with block standard errors; details in `DATASETS_RUNS.md` sections
10 and 11.

**Is D sensitive to a small error in the fixed volume?** An earlier run of the
same system, made with a shorter NPT equilibration, ended at −37 bar instead
of −1.8 bar:

| Quantity | −37 bar | −1.8 bar (point 1) |
|---|---|---|
| Water O (MSD) | 2.413 ± 0.007 | 2.411 ± 0.008 |
| Glycine centre of mass (MSD) | 0.927 ± 0.009 | 0.928 ± 0.009 |

A 35 bar offset has no visible effect. The largest offset in the table of
section 3 is 17 bar, so the residual error in the fixed volume does not
affect D at the precision of the dataset.

**Is D sensitive to the integration timestep?** Point 1 repeated at 1 fs in
the same box:

| Quantity | 2 fs | 1 fs | Change |
|---|---|---|---|
| Water H (spectral) | 2.399 ± 0.008 | 2.423 ± 0.006 | +1.0% |
| Water O (MSD) | 2.411 ± 0.008 | 2.428 ± 0.007 | +0.7% |
| Solute H (spectral) | 1.50 ± 0.02 | 1.50 ± 0.02 | −0.1% |
| Glycine centre of mass (MSD) | 0.928 ± 0.009 | 0.944 ± 0.009 | +1.8% |

The effect is at most about 1% for water and is not resolved at 10 ns (about
two combined standard errors).

## 5. What this note does not show

- **The size of the error of the old rewritten-box protocol.** It was not
  measured. Any result produced with `workflow/taskblaster/` before the
  change should be treated as unaudited and is not part of dataset v0.
- **That an NVT thermostat leaves the dynamics untouched.** V-rescale with
  τ = 0.5 ps is a global, weak-coupling thermostat and is generally taken to
  perturb diffusion little; no NVE comparison was run.
- **Finite-size effects.** D values are for the simulated box and carry no
  finite-size correction (about 7% for point 1).

## 6. Decision

Keep the current protocol: NVT production at the mean box of a 1 ns NPT run,
with the gates of section 3. The rewritten-box step in
`workflow/taskblaster/tasks.py` should not be used for dataset rows.
