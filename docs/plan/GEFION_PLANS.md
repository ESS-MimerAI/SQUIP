# Plans for the Gefion node

Written 2026-12-22. Status: proposal, nothing has been run or benchmarked on Gefion yet.

## What we have

- One Gefion node with 8 NVIDIA H100 GPUs.
- Storage that is, for our purposes, not a constraint.
- Not yet known: how many node-hours and until when; whether jobs run
  through Slurm with containers or with modules.

## How to use the node

The best use is throughput, not bigger single runs. Our boxes are small
(about 5.3 nm), so one simulation will not scale across GPUs, but eight can
run side by side, one per GPU.

The speed-up over the workstation (12 CPU cores, GROMACS 2024.4 CPU-only) is
an expectation to confirm in the first hour on the node, not a measured
number.

## What to run, in order of value to the dataset

1. **Replicates for every state point.**
   The Gly-Gly 350 K repeat showed that our block errors understate
   run-to-run scatter (about 1% for water/total, 3-5% for the solute).
   Five seeds per point would give real error bars and settle whether
   Gly-Ala and Ala-Gly differ, which is currently not established.

2. **A proper grid instead of two temperatures.**
   For example 280-350 K in 10 K steps for glycine, Gly-Gly, Ala-Gly,
   Gly-Ala and Ala-Ala. This gives activation energies per species.
   With CHARMM27/TIP3P alongside AMBER/TIP4P-Ew, all rows would come
   through TaskBlaster in one format.

3. **More peptides.**
   Leucine is already written up in `ADD_LEUCINE.md`. The leucine
   dipeptides and a few tripeptides extend the composition trend beyond
   "number of alanines".

4. **Box-size series.**
   Three box sizes at one or two state points give the finite-size
   correction for D, and the larger boxes reach lower Q. On the workstation
   this was too expensive.

5. **Concentration series.**
   The 50 molecules per box may change. 10, 25, 50 and 100 molecules at
   fixed box size would cover it.

6. **Longer runs (50-100 ns)** at a few points, mainly to tighten the
   solute numbers.

7. **MACE or another machine-learned potential** as a stretch goal.
   GPUs make this feasible for the first time, but it is a separate setup
   effort and much slower per nanosecond.

Recommended start: items 1 and 2. They turn the current 18 rows into a
dataset with defensible uncertainties. Then items 3 and 4.

## What has to be done before production

- **GROMACS GPU build on Gefion.**
  The pipeline currently calls our CPU-only binary. The path to `gmx` and
  the `mdrun` GPU flags need to become configurable. Whether TIP4P-Ew
  virtual sites work with the full GPU update path in their GROMACS version
  needs checking.

- **Qualification run.**
  Repeat Gly-Gly 300 K on a GPU and require agreement with the existing
  rows within error bars, as was done for the TaskBlaster route
  (`FULL_RUN_DESIGN.md`, section 12).

- **Analysis throughput.**
  Dynasor runs on CPU and will become the bottleneck once MD is fast. The
  node's CPU cores have to be shared among the eight analyses.

- **Glycine through TaskBlaster.**
  `running/squip_run.py` still refuses single residues, so that extension
  is needed for the grid.

- **One worker per GPU.**
  A small change to how runs are launched. The disk guard that was still
  open matters less with Gefion's storage.

## Open questions

- Node-hours available and the end date of the allocation.
- Job system on Gefion: Slurm with containers, or modules.
- Which results come back to the workstation: the HDF5 rows only, or the
  trajectories as well.
