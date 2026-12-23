# Dataset runs: the eight state points

Plan for producing the eight state points that Project 1 needs
(`docs/MEETING_2_POINTS.md` point 5, `docs/INITIAL_COLLAB_PLAN.md` steps E3–E6,
dates in `docs/PROJECT1_GANTT.md`).

Written 2026-12-08. Nothing beyond the route tests of step 1 is started without
an explicit go-ahead.

## 1. What has to be delivered

| Delivery | Due | Content | Status on 2026-12-08 |
|---|---|---|---|
| 1 | 4 Dec | Extraction code and tests | Code exists, 13 tests pass; this week's changes are uncommitted on `script_updates2` |
| 2 | 11 Dec | Corrected D for all eight state points: D total, D solute-H, D water-H, in m²/s, pre-fix values alongside | 2 of 8 points run |
| 3a | 18 Dec | Block-averaged error bars on Γ(q) and D | Not in the pipeline |
| 3b | 18 Dec | Dataset specification v0 and `squip_dataset_v0.h5` | Not started |
| 3c | 18 Dec | Fixed-cell audit on one reference system | Note written 2026-12-17: `docs/plan/FIXED_CELL_AUDIT.md` (protocol changed to true NVT; no rewritten-box comparison run) |

"Corrected" means the (2π)² fix in the D extraction (commit `394c4e8`), not a
finite-size correction.

## 2. The state points

All: 50 solute molecules in a 5.4 nm box (about 0.53 M), 10 ns NVT production
at the mean NPT box, 2 fs timestep, a frame every 100 fs.

| # | Molecule | Force field | Water | T (K) | Status | Pipeline arguments | Seed |
|---|---|---|---|---|---|---|---|
| 1 | Glycine | AMBER99SB-ILDN | TIP4P-Ew | 300 | Done (10 ns, rerun 2026-12-10) | `--reproducible` | 20261203 |
| 2 | Glycine | AMBER99SB-ILDN | TIP4P-Ew | 350 | Done (10 ns) | `--temperature 350` | 20261203 |
| 3 | Glycine | CHARMM27 | TIP3P | 300 | Done (10 ns) | `--forcefield charmm27` | 20261303 |
| 4 | Glycine | CHARMM27 | TIP3P | 350 | Done (10 ns) | `--forcefield charmm27 --temperature 350` | 20261304 |
| 5 | Gly-Gly | AMBER99SB-ILDN | TIP4P-Ew | 300 | Done (10 ns) | `--sequence GG` | 20261305 |
| 6 | Gly-Gly | AMBER99SB-ILDN | TIP4P-Ew | 350 | Done (10 ns) | `--sequence GG --temperature 350` | 20261306 |
| 7 | Gly-Gly | CHARMM27 | TIP3P | 300 | Done (10 ns) | `--sequence GG --forcefield charmm27` | 20261307 |
| 8 | Gly-Gly | CHARMM27 | TIP3P | 350 | Done (10 ns) | `--sequence GG --forcefield charmm27 --temperature 350` | 20261308 |

Points 1 and 2 share one seed (20261203); points 3–8 have one seed each. The
two are different temperatures, so the trajectories are independent in
practice. `DATASET_RUNS_REV.md` recommended keeping both and recording the
shared seed, and that is what was done.

**Point 1 lives in `running/runs/p1_glycine_amber99sb_300K_s20261203/`**
(updated 2026-12-10). The run the review names as the 300 K reference,
`running/runs/reprod10ns/`, was deleted from disk. It was regenerated on
2026-12-10 with the same seed and `--reproducible` (`mdrun -reprod`, 12
threads). The rerun reproduces the recorded values of the deleted run: mean NPT
box 5.29796 nm, box drift −0.0006 nm/ns, mean production pressure −1.8 bar,
single-origin water-oxygen MSD 2.517 × 10⁻⁹ m²/s. Only `reprod10ns.log` and
`reprod10ns_check.txt` remain of the original.

`running/runs/glycine_amber99sb_tip4pew_300K/` is an older 300 K run (4
December, before the 1 ns NPT stage and drift gate; box 5.3013 nm, mean
pressure −37 bar). It is **not** the point 1 row. It was re-analysed with the
current code and is kept only as a pressure-sensitivity comparison (section
10).

Point 2 is `running/runs/glycine_amber99sb_tip4pew_350K/`, re-analysed on
2026-12-10 with the section 9 code (`running/reanalyse_point.py`, stages 6–7
only; the earlier results are in `pre_change/` inside the run directory). All
eight rows now share one analysis version. Points 3–8 are in
`running/runs/p<N>_…_s<seed>/`; the full list is in section 10.

## 3. What the 350 K glycine run taught us

These findings shape the analysis and should go to SEAIF with the package.

- **Solute-H D is not a translational D.** For glycine at 350 K the hydrogen
  linewidth gives 3.35 × 10⁻⁵ cm²/s; the centre of mass gives 2.29 ± 0.01. Put
  through the identical spectral analysis, the centre of mass gives 2.13–2.17,
  so the excess is motion relative to the centre of mass (most likely
  rotation), growing with Q. Project 2 names the solute D as its first target;
  the dataset specification must say which quantity is stored.
- **Corrected 2026-12-08 after `DATASET_RUNS_REV.md`: the Q of each bin was
  mislabelled.** Dynasor labels a bin by its centre; the first non-empty bin is
  labelled 0.0861 Å⁻¹ but holds only vectors of 0.1175 Å⁻¹ (2π/L), which
  inflates D for that bin by 1.86. This, not the 60 ps window as first
  written here, is why that bin read about twice too high. Other low-Q bins
  were off by −6% to +10%. Fits now use the root-mean-square |q| of the vectors
  in each bin.
- **Corrected: 5.53 is all-H, not water.** At 350 K, with the actual Q per
  bin: total 5.42, all-H 5.58, solute-H 3.38, water-H 5.66 (10⁻⁹ m²/s).
  Water-H agrees with the water centre-of-mass MSD value (5.72) to about 1%.
  The glycine centre of mass through the spectral route gives 2.19 against
  2.29 from its MSD, about 4.5% low; cause not established.
- **The pipeline's built-in MSD cross-check is single-origin** and differed
  from the multi-origin, block-averaged value by 5–10%. Replace it before its
  numbers are delivered.
- **The ± in `results.json` is fit scatter**, not a statistical error.
- **The coherent S(q,ω) fails the (soft) non-negativity check** in every run so
  far. It does not affect D.
- **The fixed-cell question is partly pre-empted.** Production is already NVT
  at the mean NPT box, gated on box, temperature and pressure. The audit still
  needs one old-style rewritten-box trajectory for the comparison.

## 4. Known pipeline gaps that affect these runs

- **Run directory and stage cache ignore molecule count, box and seed in the
  directory name.** The default directory is `<molecule>_<ff>_<water>_<T>K`.
  Every run here therefore gets an explicit, unique `--run-dir`.
- **The second analysis overwrites `07_analyze_results/`.** The all-atom
  results are copied to `07_analyze_results_all/` before the solute analysis.
- **The `--dry-run` disk estimate can use a stale atom count** on an existing
  directory. Disk is checked independently (section 6).
- **Outputs are in cm²/s, and there is no water-H partial.** Water-H is the
  difference of the all-H and solute-H signals; both additions are
  analysis-only.

## 5. Steps

### Step 1 — route tests (1 ns each)

Three routes have never been run end to end on this machine. Each gets a 1 ns
production with both analyses, in its own directory with its own seed.

| Test | Route | Run directory (`running/runs/…`) | Seed |
|---|---|---|---|
| T1 | Glycine / CHARMM27 / TIP3P / 300 K | `test1ns_glycine_charmm27_300K` | 20261211 |
| T2 | Gly-Gly / AMBER / TIP4P-Ew / 300 K | `test1ns_GG_amber99sb_300K` | 20261212 |
| T3 | Gly-Gly / CHARMM27 / TIP3P / 300 K | `test1ns_GG_charmm27_300K` | 20261213 |

T1 and T2 run side by side, then T3. Expected: about 35–40 minutes per test
(1 ns NPT equilibration, 1 ns production, two analyses), about 1 GB each.

Pass criteria for each test:
- all seven stages finish; the production gates pass (run finished, box equals
  the mean NPT box, frame count, temperature within 5 K, pressure within
  tolerance);
- both hard analysis checks pass (F_incoh(q,0) normalisation, Q range);
- solute selection picks exactly the 50 solute molecules;
- D values are physically sensible (water in the 10⁻⁵ cm²/s range, solute
  below water; TIP3P is known to diffuse much faster than TIP4P-Ew);
- wall time and disk per nanosecond, measured for two concurrent runs.

A 1 ns D is a smoke test, not a result.

### Step 2 — decide on TaskBlaster for the full runs

TaskBlaster status: the workflow (`running/workflow.py`, `running/tasks.py`)
was verified end to end on tiny scratch systems, including that each state
point gets its own subtree and that the two analyses share one production
task. It has **not** been run on a real state point, has not been tested with
CHARMM or `--sequence`, and an interrupted production restart under
TaskBlaster is untested. There is currently no `running/tree`.

What TaskBlaster would add: one tree, both analyses stored side by side
without the copy step, conflict detection when parameters change.

What it lacks for these requirements, as it stands:
- no disk guard between tasks beyond the pipeline's own per-run check;
- a worker runs tasks one after another, so "analysis immediately after each
  run" needs the tasks ordered per state point, which I have not verified;
- a per-point seed has to be added to `STATE_POINTS`.

To qualify it: register one 1 ns point (for example T2's route) in a scratch
tree, run it with two workers, confirm task order, restart behaviour after a
kill, and that the outputs match the plain-script run of the same seed.

Fallback, already exercised: `running/run_point.sh`, the plain pipeline with
the disk guard, used for step 1.

Recommendation, pending the step 1 results: use `run_point.sh` for the six
production runs, because it is the path that has actually produced the two
finished points and it enforces the disk rule. Qualify TaskBlaster in parallel
for the peptide panel (eight more runs), where its bookkeeping pays off.

### Step 3 — production runs, two at a time

Six runs (points 3–8), 10 ns each, two side by side with 12 threads each.

| Pair | Points |
|---|---|
| A | 3 and 5 |
| B | 4 and 6 |
| C | 7 and 8 |

Expected from the 350 K glycine run (single job): about 2.5 h for the 10 ns
production, plus equilibration and about 50 minutes of analysis, roughly 4 h a
point. Whether two concurrent jobs each keep that speed is measured in step 1.
They do not: see section 8. The measured estimate is about 20 hours for the
three pairs.

### Step 4 — analysis immediately after each run

Each run's job does, in order and without waiting for other runs:
1. MD stages 1–5;
2. all-atom Dynasor S(q,ω), F(q,t), Γ(q), D total and D all-H, MSD
   cross-checks, plots → `07_analyze_results_all/`;
3. solute-only analysis (`--selection "moltype Protein*"`) on the same
   trajectory → `07_analyze_results/`.

Saved per run, as for the glycine runs:
- `06_compute_sqw/<tag>_sqw_{arrays,averaged,neutron,raw}.npz` and the
  `_solute` set;
- `results.json`, `fqt_decay.png`, `sqw_heatmap.png`, MSD curves in both
  analysis directories.

Follow-up analyses that are separate scripts today
(`plot_species_cut.py`, `com_spectral_check.py`) run after each point
finishes; they add the water-H partial, the multi-origin centre-of-mass D with
block errors, and the centre-of-mass spectral check.

### Step 5 — distinct seeds and directories

- One seed per run, listed in section 2; test runs use their own seeds.
- Run directory: `running/runs/p<N>_<molecule>_<ff>_<T>K_s<seed>`, for example
  `p3_glycine_charmm27_300K_s20261303`. Never the default directory.
- `run_point.sh` refuses to start if the directory already holds a run, unless
  resuming is explicitly requested.

## 6. Disk rule

Measured: the 10 ns, 19,972-atom trajectory is 6.8 GB; with analysis outputs
and the unwrapped-trajectory cache a finished point is about 7.5 GB. Free
space on 2026-12-08: 158 GB.

| Item | Size |
|---|---|
| One 10 ns point, reserved | 10 GB |
| Six points | 60 GB |
| One 1 ns test, reserved | 3 GB |
| Fixed reserve never touched | 20 GB |

Rule enforced by `running/run_point.sh` before anything is written: free space
must be at least this run's reservation, plus the full reservation of every
job still running, plus the 20 GB reserve. If not, the job refuses to start
and writes `FAILED … disk guard` to its status file. The check is serialised
with a lock, so two jobs launched together cannot both pass on the same space.
The pipeline's own check before production remains in place as a second gate.

Free space is also recorded in each run's log at start, and re-checked by hand
before each pair in step 3.

## 7. Analysis work that does not block the runs

Trajectories are cached, so these can be added while the MD runs and applied
to all eight points at the end:
- block-averaged Γ(q) and D (delivery 3a);
- water-H partial and m²/s in `results.json`;
- multi-origin MSD in place of the single-origin cross-check;
- the pre-fix D values for the comparison column (source not yet located).

## 8. Results of step 1 (route tests, 2026-12-08)

All three routes ran end to end: seven stages, production gates, both
analyses, both hard analysis checks, 50 solute molecules found.

| | T1 glycine / CHARMM27 | T2 Gly-Gly / AMBER | T3 Gly-Gly / CHARMM27 |
|---|---|---|---|
| Ran | alongside T2 | alongside T1 | alone |
| Atoms | 15,059 | 20,242 | 14,968 |
| Mean NPT box (nm) | 5.2805 | 5.3195 | 5.2615 |
| Density (kg/m³) | 1028 | 1037 | 1042 |
| Production T (K) | 300.20 | 300.05 | 299.87 |
| Production P (bar) | −16 ± 20 | −22 ± 23 | +39 ± 20 |
| Solute atom fraction | 0.0332 (500) | 0.0420 (850) | 0.0568 (850) |
| MD speed (ns/day) | 48–53 | 65 | 73 |
| Wall time, total | 66 min | 57 min | 47 min |
| Trajectory, 1 ns | 0.51 GB | 0.66 GB | 0.51 GB |
| Run directory | 709 MB | 867 MB | 704 MB |

D values from 1 ns (10⁻⁵ cm²/s; bin-centre Q, before the fixes of section 9;
smoke test only):

| | T1 | T2 | T3 |
|---|---|---|---|
| D total | 4.89 | 2.01 | 4.30 |
| D all-H | 5.08 | 2.10 | 4.55 |
| Water O, MSD (single origin) | 5.00 | 2.20 | 5.05 |
| D solute-H | 1.91 | 0.89 | 1.46 |
| Solute centre of mass, MSD (single origin) | 0.69 | 0.58 | 1.04 |

Reading:
- **Routes work.** CHARMM27 with TIP3P and the rdkit-built Gly-Gly both pass
  preparation, equilibration, gates and analysis. The solute selection finds
  exactly the solute atoms in every case (500 = 50 × 10, 850 = 50 × 17).
- **Water behaves as expected for each model:** about 5 × 10⁻⁵ cm²/s for
  CHARMM TIP3P against about 2.2 for TIP4P-Ew with Gly-Gly at 300 K.
- **Solute values from 1 ns are noise-limited** (50 molecules, single origin);
  the ordering between T1 and T3 carries no meaning.
- **Pressure** is within tolerance in all three but the 1 ns averages have a
  standard error of about 20 bar; the 10 ns runs will be about three times
  tighter.
- **The coherent S(q,ω) soft check fails in all three**, as in every run so far.

Timing consequences for the production runs:
- **Two jobs side by side each lose about a third of their speed**
  (AMBER: 104 ns/day alone at 350 K, 65 in a pair; CHARMM: 73 alone, 48–53 in
  a pair). A pair still delivers about 1.3 times the throughput of one job.
- **CHARMM27/TIP3P is slower per nanosecond than AMBER/TIP4P-Ew** on this
  machine despite having fewer atoms.
- **Revised estimate per 10 ns point, run in pairs:** MD (1 ns NPT + 10 ns
  production) about 4 h for AMBER and 5.3 h for CHARMM; analysis and follow-up
  about 1.3 h. So roughly 5.5 h (AMBER) and 6.5 h (CHARMM) per point, about
  6.5 h per pair, **about 20 hours for the three pairs**, not the 12–14 hours
  estimated before the tests.
- **Disk:** 5.1–6.6 GB of trajectory per 10 ns point; the 10 GB reservation
  per point holds.

## 9. Analysis changes made before the production runs (2026-12-08)

Following `DATASET_RUNS_REV.md`. None changes the MD.

1. **Actual Q per bin.** The arrays file now also holds `q_mean`, `q_rms` and
   `q_count` per bin next to Dynasor's bin-centre `q_norms`. Every fit uses
   `q_rms`. `results.json` reports the fitted Q as `q_per_angstrom` and the
   label as `q_bin_centre_per_angstrom`.
2. **Block-wise Dynasor.** One set of q-vectors; the trajectory is split into
   `--n-blocks` (default 5) contiguous blocks; Dynasor runs once per block;
   the saved full-run result is the block average. Per-block incoherent
   F(q,t) are saved, and Γ(q) and D are refitted per block to give a block
   mean and standard error (`D_*_block_mean`, `D_*_block_sem`,
   `gamma_*_block_sem_meV`). Same total Dynasor cost as before.
3. **Species row.** When the solute analysis runs after the all-atom one, its
   `results.json` gains a `species` section with total, all-H, solute-H,
   water-H and solute-total, each with D, block mean and error, Γ(q) and decay
   rate in ps⁻¹. Water-H is all-H minus solute-H, subtracted before any
   normalisation, after checking that both analyses share q-vectors, bins,
   time grid, block layout and normalisation; if not, no subtraction is done
   and the reason is recorded. Every `*_cm2_s` value has a `*_m2_s` twin.
   The solute centre-of-mass D has its own fields and, like the water-oxygen
   value, is now a multi-origin block mean with a standard error.
4. **Wrapper.** `run_point.sh` now runs MD, all-atom analysis, solute
   analysis, a row check and the two follow-up scripts as separate phases and
   records each in the status file. The row check requires both hard checks in
   both analyses, the expected number of solute molecules, block errors, and a
   successful species subtraction.

Tests: 20 pass (7 new, in `tests/test_blocks_and_species.py`).

End-to-end check: the 1 ns Gly-Gly/AMBER test (T2) was re-analysed through the
new wrapper. All phases reported DONE; the compatibility checks passed; block
means agree with the full-run fits. Values in 10⁻⁹ m²/s (1 ns, 5 blocks of
200 ps, so indicative only): total 1.98 ± 0.03, all-H 2.08 ± 0.02, solute-H
0.90 ± 0.04, water-H 2.17 ± 0.02; water-oxygen MSD 2.25 ± 0.02; Gly-Gly centre
of mass MSD 0.56 ± 0.02. The pre-change results are kept in
`running/runs/test1ns_GG_amber99sb_300K/pre_change/`.

Known limitation: `com_spectral_check.py` no longer reproduces Dynasor's
stored F(q,t) to 10⁻³ (it differs by about 10⁻² on the 1 ns test), apparently
because Dynasor also uses the incomplete window at the end of each block. Its
conclusions do not depend on that, but the "implementation check" line it
prints is looser than before.

Not yet done from the review: block-length sensitivity, per-point validation
reports, the fixed-cell audit run, the pre-fix replay, and the dataset
specification and HDF5 builder. (The point 1 solute analysis was completed on
2026-12-10; see section 10.)

## 10. The eight-point diffusion table (2026-12-10)

Built by `running/build_d_table.py` from the saved `results.json` files;
nothing is recomputed. Full precision in SI units is in
`running/d_table.csv`; the rounded tables below are `running/d_table.md`.

D in 10⁻⁹ m²/s. Each value is the mean over five contiguous 2 ns blocks and
each ± is the standard error over those blocks. No finite-size correction is
applied.

| # | Molecule | Force field / water | T (K) | Total | All H | Water H | Solute H | Water O (MSD) | Solute COM (MSD) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | Glycine | AMBER99SB-ILDN / TIP4P-Ew | 300 | 2.306 ± 0.009 | 2.370 ± 0.009 | 2.399 ± 0.008 | 1.501 ± 0.019 | 2.411 ± 0.008 | 0.928 ± 0.009 |
| 2 | Glycine | AMBER99SB-ILDN / TIP4P-Ew | 350 | 5.411 ± 0.008 | 5.567 ± 0.008 | 5.640 ± 0.008 | 3.39 ± 0.02 | 5.724 ± 0.019 | 2.290 ± 0.012 |
| 3 | Glycine | CHARMM27 / TIP3P | 300 | 4.825 ± 0.006 | 5.012 ± 0.007 | 5.201 ± 0.007 | 1.80 ± 0.04 | 5.220 ± 0.017 | 1.52 ± 0.05 |
| 4 | Glycine | CHARMM27 / TIP3P | 350 | 8.35 ± 0.02 | 8.66 ± 0.02 | 8.956 ± 0.017 | 3.4 ± 0.1 | 9.271 ± 0.015 | 2.74 ± 0.05 |
| 5 | Gly-Gly | AMBER99SB-ILDN / TIP4P-Ew | 300 | 1.978 ± 0.003 | 2.076 ± 0.004 | 2.183 ± 0.005 | 0.83 ± 0.01 | 2.256 ± 0.009 | 0.526 ± 0.006 |
| 6 | Gly-Gly | AMBER99SB-ILDN / TIP4P-Ew | 350 | 4.806 ± 0.007 | 5.039 ± 0.007 | 5.279 ± 0.007 | 2.09 ± 0.03 | 5.384 ± 0.005 | 1.36 ± 0.04 |
| 7 | Gly-Gly | CHARMM27 / TIP3P | 300 | 4.267 ± 0.016 | 4.530 ± 0.014 | 4.892 ± 0.011 | 1.30 ± 0.04 | 4.933 ± 0.013 | 0.93 ± 0.02 |
| 8 | Gly-Gly | CHARMM27 / TIP3P | 350 | 7.465 ± 0.013 | 7.905 ± 0.015 | 8.50 ± 0.02 | 2.27 ± 0.05 | 8.884 ± 0.011 | 1.79 ± 0.05 |

- **Total, All H, Water H, Solute H** come from the incoherent linewidth:
  F_incoh(q,t) fitted between 0.1 and 30 ps, Γ against Q² for Q < 1.0 Å⁻¹,
  using the root-mean-square |q| of each bin. Water H is all-H minus solute-H
  before normalisation.
- **Water O (MSD)** and **Solute COM (MSD)** are independent multi-origin
  Einstein estimates from unwrapped positions, for comparison.
- **Solute H is not a translational diffusion coefficient.** It exceeds the
  centre-of-mass value in every row (by 18–62%) because it includes motion
  relative to the centre of mass (section 3).
- **Water H is below water-O MSD in every row**: by 0.4–0.8% for points 1, 3
  and 7 (within about two combined standard errors) and by 1.5–4.5% for points
  2, 4, 5, 6 and 8 (4 to 16 combined standard errors). The gap does not simply follow D or
  temperature: point 5, the slowest system, shows 3.3%, more than point 6
  (the same system at 350 K, 2.0%). Cause not established.
- **Pre-fix values are not included yet** (postponed): the column from
  replaying the pre-`394c4e8` extractor on these trajectories.

Run conditions:

| # | Run directory | Seed | Box (nm) | Mean T (K) | Mean P (bar) | Hard checks |
|---|---|---|---|---|---|---|
| 1 | `running/runs/p1_glycine_amber99sb_300K_s20261203` | 20261203 | 5.2980 | 300.15 | -1.8 ± 5.9 | pass |
| 2 | `running/runs/glycine_amber99sb_tip4pew_350K` | 20261203 | 5.3479 | 349.94 | 1.2 ± 6.4 | pass |
| 3 | `running/runs/p3_glycine_charmm27_300K_s20261303` | 20261303 | 5.2783 | 299.99 | 9.8 ± 6.1 | pass |
| 4 | `running/runs/p4_glycine_charmm27_350K_s20261304` | 20261304 | 5.3650 | 350.13 | 6.0 ± 6.4 | pass |
| 5 | `running/runs/p5_GG_amber99sb_300K_s20261305` | 20261305 | 5.3269 | 300.06 | 7.2 ± 6.8 | pass |
| 6 | `running/runs/p6_GG_amber99sb_350K_s20261306` | 20261306 | 5.3614 | 349.86 | -1.5 ± 6.7 | pass |
| 7 | `running/runs/p7_GG_charmm27_300K_s20261307` | 20261307 | 5.2642 | 300.19 | 16.1 ± 6.5 | pass |
| 8 | `running/runs/p8_GG_charmm27_350K_s20261308` | 20261308 | 5.3483 | 349.80 | 3.8 ± 6.4 | pass |

All eight: 50 solute molecules, 100,001 frames, GROMACS 2024.4, Dynasor 2.4,
analysis at commit `015aa3a` plus uncommitted changes (`git_dirty: true`;
the block, species and actual-Q changes of section 9). Hard checks are the
F_incoh(q,0) normalisation and Q-range coverage, in both the all-atom and
solute analyses. The soft check that the coherent S(q,ω) is mostly
non-negative fails in all eight.

Pressure sensitivity: the older 300 K glycine/AMBER run at −37 bar gives
water-O MSD 2.413 ± 0.007 and solute COM 0.927 ± 0.009, against 2.411 ± 0.008
and 0.928 ± 0.009 for point 1 at −1.8 bar. A 35 bar offset has no visible
effect on D at this precision.

MSD estimator: the single-origin water-O value for point 1 is 2.517, the
multi-origin block mean 2.411, on the same trajectory. The table uses the
block mean; 2.517 (quoted in `running/QUICK_D_ANALYSIS.md` and
`reprod10ns_check.txt`) should not be carried forward as a reference.

## 11. Timestep test: point 1 at 1 fs (2026-12-11)

Run: `running/runs/audit_p1_dt1fs_glycine_amber99sb_300K_s20261203/`, launched
with `--temperature 300 --reproducible --dt-fs 1` and the point 1 seed.
`--dt-fs` (added to `pipeline.py` for this test) changes the production stage
only; equilibration stays at 2 fs. The run therefore has the same box as
point 1 (5.29796 nm) and the same 100,001 frames at 100 fs, so the production
timestep is the only difference.

D in 10⁻⁹ m²/s, block standard error over five 2 ns blocks:

| Quantity | 2 fs (point 1) | 1 fs | Change | In combined standard errors |
|---|---|---|---|---|
| Total (spectral) | 2.306 ± 0.009 | 2.328 ± 0.007 | +1.0% | 2.1 |
| All H | 2.370 ± 0.009 | 2.394 ± 0.007 | +1.0% | 2.2 |
| Water H | 2.399 ± 0.008 | 2.423 ± 0.006 | +1.0% | 2.4 |
| Solute H | 1.50 ± 0.02 | 1.50 ± 0.02 | −0.1% | 0.1 |
| Water O (MSD) | 2.411 ± 0.008 | 2.428 ± 0.007 | +0.7% | 1.6 |
| Glycine COM (MSD) | 0.928 ± 0.009 | 0.944 ± 0.009 | +1.8% | 1.3 |

| Condition | 2 fs | 1 fs |
|---|---|---|
| Mean temperature (K) | 300.15 | 300.05 |
| Mean pressure (bar) | −1.8 ± 5.9 | 17.2 ± 4.3 |

Hard checks pass for the 1 fs run; the coherent non-negativity soft check
fails, as in all other runs.

- **Any timestep effect on D is about 1% or smaller.** Water diffuses about 1%
  faster at 1 fs by both estimators, but at roughly two standard errors this is
  suggestive, not established. One pair of 10 ns runs cannot separate a 1%
  shift from noise.
- **Pressure shifts by about 19 bar at the same box** (2.6 combined standard
  errors). The comparison in section 10 shows a pressure offset of that size
  does not move D.
- **The water-H versus water-O gap is not a timestep effect.** It is 0.5% at
  2 fs and 0.2% at 1 fs, both within errors.
- **Solute values do not move** beyond their errors.

Conclusion: 2 fs is adequate for this dataset. The possible 1% effect is
smaller than the finite-size correction (about 7% for point 1), than the
spectral-versus-MSD gap in several rows (up to 4.5%), and far smaller than the
difference between water models (about a factor of two). For the fixed-cell
audit: "timestep effect at most about 1%, not resolved at 10 ns".

Not done: a 20 ns run of point 1. The analysis uses 60 ps windows and a
0.1–30 ps fit, so a longer run adds averaging only; the five blocks of point 1
show no trend. A longer run would matter if the correlation window were
lengthened to resolve the narrow solute line at low Q.

## 12. Solute clustering (2026-12-10)

Script: `running/cluster_check.py`; output in `running/runs/cluster_check.log`
and `cluster_check.{npz,png}` in each run directory. Two solute molecules are
in contact when any pair of their heavy atoms is within 3.5 Å (minimum
image); clusters are the connected groups. Sampled every 10 ps. "Mean cluster
size" is the size of the cluster a randomly chosen molecule sits in.

The check was prompted by point 6 (Gly-Gly/AMBER, 350 K), the only run whose
solute centre-of-mass D changes monotonically over the five blocks:

| Block | Mean cluster size | Monomer fraction | Gly-Gly COM D (10⁻⁹ m²/s) |
|---|---|---|---|
| 1 | 2.73 | 0.39 | 1.484 |
| 2 | 2.43 | 0.44 | 1.389 |
| 3 | 2.42 | 0.43 | 1.319 |
| 4 | 2.61 | 0.40 | 1.291 |
| 5 | 2.84 | 0.40 | 1.295 |

Clustering is flat while D falls 13%, so it does not explain the trend in
point 6. That trend is either noise from 50 molecules or something this
contact measure does not capture; extending the run to 20 ns would settle it.

All eight runs:

| System | Mean cluster size, AMBER | Mean cluster size, CHARMM27 | Largest cluster seen (of 50), AMBER / CHARMM27 |
|---|---|---|---|
| Glycine 300 K | 1.34 | 2.53 | 9 / 12 |
| Glycine 350 K | 1.35 | 2.57 | 7 / 16 |
| Gly-Gly 300 K | 3.17 | 5.63 | 18 / 25 |
| Gly-Gly 350 K | 2.61 | 5.21 | 15 / 31 |

- **CHARMM27 solutes aggregate about twice as much as AMBER ones.** In
  Gly-Gly/CHARMM27 a single cluster briefly holds 25–31 of the 50 molecules.
  This is a force-field difference in the state of the solute and belongs in
  the dataset description.
- **Solute D follows clustering block by block.** In seven of the eight runs,
  blocks with larger clusters have lower centre-of-mass D (pooled correlation
  of the relative block deviations −0.69 over 40 blocks; point 6 is the
  exception, at +0.03). Part of the block-to-block scatter in solute D
  therefore comes from slow cluster fluctuations, which is where longer runs
  would help, Gly-Gly/CHARMM27 most of all.
- **No runaway aggregation.** No run shows steady growth of cluster size over
  10 ns.

## 13. Ala-Gly through TaskBlaster and a repeat run (2026-12-17)

Ala-Gly, AMBER99SB-ILDN / TIP4P-Ew, 300 K, 50 molecules, 10 ns, was run twice
through the TaskBlaster route (`running/squip_run.py Ala-Gly 300`, and the
same with `--replicate 1`). The two runs differ in seed only, which changes
the initial packing, the velocities and the thermostat noise. Both pass the
hard checks. The qualification of the TaskBlaster route itself is in
`FULL_RUN_DESIGN.md` section 12.

| | Run 1 | Replicate |
|---|---|---|
| Run identity | `AG_amber99sb_tip4pew_300K_n50_L5.4nm_s29332870` | `AG_amber99sb_tip4pew_300K_n50_L5.4nm_s88328630` |
| Waters / atoms | 4816 / 20264 | 4799 / 20196 |
| Box (nm) | 5.3264 | 5.3203 |
| NPT density (kg/m³) | 1034.0 | 1034.0 |
| Concentration (mol/L) | 0.549 | 0.551 |
| NPT box drift (nm/ns) | 0.0031 ± 0.0046 | −0.0031 ± 0.0039 |
| Production mean T (K) | 300.03 | 299.81 |
| Production mean P (bar) | 18.4 ± 6.7 | 3.5 |

Result files: `running/results/<run identity>.h5`.

D in 10⁻⁹ m²/s, block standard error over five 2 ns blocks:

| Quantity | Run 1 | Replicate | Difference | In combined standard errors |
|---|---|---|---|---|
| Total | 1.815 ± 0.007 | 1.814 ± 0.009 | −0.1% | −0.1 |
| All H | 1.908 ± 0.007 | 1.906 ± 0.009 | −0.1% | −0.1 |
| Water H | 2.058 ± 0.008 | 2.054 ± 0.008 | −0.2% | −0.3 |
| Solute H | 0.707 ± 0.013 | 0.719 ± 0.010 | +1.8% | +0.8 |
| Water O (MSD) | 2.135 ± 0.004 | 2.140 ± 0.004 | +0.2% | +0.9 |
| Solute COM (MSD) | 0.467 ± 0.007 | 0.454 ± 0.013 | −2.9% | −0.9 |

Reading:

- **Every quantity agrees within one combined standard error.** This is the
  first test of the block errors against an independent run; on this one
  pair they are consistent with the run-to-run scatter.
- **Water quantities repeat to about 0.2%.**
- **Solute quantities scatter by 2–3% between runs.** A difference between
  two peptides, each run once for 10 ns, has to exceed roughly 4–5% in
  centre-of-mass D or 3–4% in solute-H D to be distinguishable from this
  scatter.
- **The system size is not fixed by the request.** A different seed packs the
  50 molecules differently, so the number of waters differs (17 here, 0.35%)
  and so does the box (0.006 nm). The density is the same and the
  concentration differs by 0.3%. The same variation applies between any two
  peptides.
- One pair is a weak test of error bars. It shows no problem; it does not
  establish their coverage.

Next: Gly-Ala, the sequence isomer of Ala-Gly (same formula and mass, methyl
group at the other end), started 2026-12-17 as
`GA_amber99sb_tip4pew_300K_n50_L5.4nm_s80466593`. It is a different molecule,
so identical results are not expected; the question is whether the two
isomers can be told apart at 10 ns given the scatter above.

### Gly-Ala against Ala-Gly (2026-12-17)

Gly-Ala finished with the hard checks passing: 4825 waters, 20300 atoms, box
5.3265 nm, NPT density 1035.5 kg/m³, 0.549 mol/L, NPT drift
−0.0026 ± 0.0046 nm/ns, production 299.99 K and −8.0 ± 6.3 bar. Result file:
`running/results/GA_amber99sb_tip4pew_300K_n50_L5.4nm_s80466593.h5`.

D in 10⁻⁹ m²/s. "Ala-Gly pooled" is the mean of the two Ala-Gly runs with the
propagated block error.

| Quantity | Ala-Gly pooled | Gly-Ala | Difference | In combined standard errors |
|---|---|---|---|---|
| Total | 1.814 ± 0.006 | 1.826 ± 0.006 | +0.7% | +1.5 |
| All H | 1.907 ± 0.006 | 1.922 ± 0.006 | +0.8% | +1.9 |
| Water H | 2.056 ± 0.005 | 2.059 ± 0.005 | +0.2% | +0.5 |
| Solute H | 0.713 ± 0.008 | 0.736 ± 0.008 | +3.2% | +2.0 |
| Water O (MSD) | 2.138 ± 0.003 | 2.151 ± 0.008 | +0.6% | +1.6 |
| Solute COM (MSD) | 0.461 ± 0.007 | 0.473 ± 0.013 | +2.7% | +0.8 |

- **The two isomers are not resolved at 10 ns.** No quantity differs by more
  than two combined standard errors.
- **Gly-Ala is higher in every column**, most in solute H (+3.2%, 2.0
  standard errors). That is a hint, not a result: the solute differences are
  the same size as the scatter between the two Ala-Gly runs (1.8% and 2.9%).
- **Water is the same within 0.2–0.6%.**
- To settle a 3% solute difference at three standard errors would need about
  twice the present statistics on each side, for example a second Gly-Ala run
  and a third Ala-Gly run, or 20 ns runs.

### Ala-Ala and the Gly/Ala dipeptide series (2026-12-18)

Ala-Ala finished with the hard checks passing: 4770 waters, 20230 atoms, box
5.3244 nm, NPT density 1033.7 kg/m³, 0.550 mol/L, NPT drift
0.0033 ± 0.0044 nm/ns, production 300.06 K and −5.9 ± 6.8 bar. Result file:
`running/results/AA_amber99sb_tip4pew_300K_n50_L5.4nm_s56181154.h5`.

All four dipeptides, AMBER99SB-ILDN / TIP4P-Ew, 300 K, 50 molecules, 10 ns.
D in 10⁻⁹ m²/s; Ala-Gly is the mean of its two runs; Gly-Gly is point 5.

| Quantity | Gly-Gly | Ala-Gly | Gly-Ala | Ala-Ala | Ala-Ala vs Ala-Gly |
|---|---|---|---|---|---|
| Total | 1.978 ± 0.003 | 1.814 ± 0.006 | 1.826 ± 0.006 | 1.666 ± 0.004 | −8.2% |
| All H | 2.076 ± 0.004 | 1.907 ± 0.006 | 1.922 ± 0.006 | 1.756 ± 0.004 | −7.9% |
| Water H | 2.183 ± 0.005 | 2.056 ± 0.005 | 2.059 ± 0.005 | 1.933 ± 0.003 | −6.0% |
| Solute H | 0.835 ± 0.010 | 0.713 ± 0.008 | 0.736 ± 0.008 | 0.640 ± 0.007 | −10.3% |
| Water O (MSD) | 2.256 ± 0.009 | 2.138 ± 0.003 | 2.151 ± 0.008 | 2.046 ± 0.009 | −4.3% |
| Solute COM (MSD) | 0.526 ± 0.006 | 0.461 ± 0.007 | 0.473 ± 0.013 | 0.414 ± 0.009 | −10.3% |

- **Each added methyl group slows everything, and the steps are resolved.**
  Ala-Ala differs from Ala-Gly by 4 standard errors in solute COM, 7 in
  solute H and 9 or more in the water quantities; from Gly-Gly by 10 or more
  in every column.
- **The two steps are of similar size.** Solute COM falls by 12% from Gly-Gly
  to Ala-Gly and by 10% from Ala-Gly to Ala-Ala; water H by 6% each time.
- **Composition is resolved, sequence order is not** (previous subsection).
- The number of waters differs between systems (4770 to 4870) because the box
  is fixed at 5.4 nm before equilibration, so part of the water slowdown
  reflects a higher solute volume fraction, not only the chemistry.

### The dipeptide series at 350 K (2026-12-18)

Ala-Gly, Gly-Ala and Ala-Ala, AMBER99SB-ILDN / TIP4P-Ew, 350 K, 50 molecules,
10 ns, one run each through TaskBlaster. All pass the hard checks.

| | Ala-Gly | Gly-Ala | Ala-Ala |
|---|---|---|---|
| Run identity (`…_amber99sb_tip4pew_350K_n50_L5.4nm_…`) | `AG…s88743364` | `GA…s42271673` | `AA…s51013733` |
| Waters | 4792 | 4797 | 4772 |
| Box (nm) | 5.3682 | 5.3654 | 5.3758 |
| NPT density (kg/m³) | 1005.3 | 1007.6 | 1004.6 |
| NPT box drift (nm/ns) | −0.0022 ± 0.0053 | 0.0117 ± 0.0050 | 0.0003 ± 0.0047 |
| Production mean T (K) | 349.89 | 350.05 | 350.24 |
| Production mean P (bar) | −1.5 ± 6.7 | −2.0 ± 7.0 | −8.7 ± 6.8 |

D in 10⁻⁹ m²/s, block standard error; Gly-Gly is point 6:

| Quantity | Gly-Gly | Ala-Gly | Gly-Ala | Ala-Ala | Gly-Ala vs Ala-Gly |
|---|---|---|---|---|---|
| Total | 4.806 ± 0.007 | 4.467 ± 0.011 | 4.537 ± 0.003 | 4.238 ± 0.012 | +1.6% (6.4σ) |
| All H | 5.039 ± 0.007 | 4.698 ± 0.011 | 4.777 ± 0.003 | 4.478 ± 0.011 | +1.7% (6.9σ) |
| Water H | 5.279 ± 0.007 | 5.056 ± 0.010 | 5.102 ± 0.005 | 4.932 ± 0.006 | +0.9% (4.0σ) |
| Solute H | 2.09 ± 0.03 | 1.741 ± 0.009 | 1.86 ± 0.02 | 1.56 ± 0.02 | +6.6% (4.8σ) |
| Water O (MSD) | 5.384 ± 0.005 | 5.216 ± 0.013 | 5.229 ± 0.015 | 5.078 ± 0.011 | +0.2% (0.7σ) |
| Solute COM (MSD) | 1.36 ± 0.04 | 1.15 ± 0.03 | 1.19 ± 0.01 | 1.07 ± 0.03 | +3.7% (1.5σ) |

Ratio D(350 K) / D(300 K):

| Quantity | Gly-Gly | Ala-Gly | Gly-Ala | Ala-Ala |
|---|---|---|---|---|
| Water H | 2.42 | 2.46 | 2.48 | 2.55 |
| Solute H | 2.51 | 2.44 | 2.52 | 2.44 |
| Solute COM (MSD) | 2.58 | 2.50 | 2.52 | 2.59 |

- **The composition ordering holds at 350 K**: Gly-Gly fastest, Ala-Ala
  slowest, in every column. Ala-Ala is below both isomers by 3 standard
  errors or more everywhere.
- **Water differences shrink with temperature.** Water H falls 6% per added
  methyl group at 300 K and 2.5–4% at 350 K. The solute-H step stays at
  10–17%.
- **Gly-Ala is above Ala-Gly again, and here nominally resolved** in the
  spectral quantities (4 to 7 standard errors; solute H +6.6%). The sign
  matches 300 K. Two cautions: the two MSD estimates do not confirm it
  (0.7 and 1.5 standard errors), and there is no replicate at 350 K, so
  whether block errors as small as 0.003 cover the run-to-run scatter is
  untested. Read it as likely, not established.
- **Gly-Ala needed two attempts.** The first NPT run failed the drift gate
  (0.0166 ± 0.0043 nm/ns, 3.9σ), although its first-half and second-half mean
  boxes agree within 0.0007 nm; the files are in
  `running/runs/GA_350K_failed_npt/`. The same request was run again and
  passed at 0.0117 ± 0.0050. Both mean boxes are 5.3653–5.3654 nm. The drift
  estimate is evidently sensitive to slow box fluctuations and its
  uncertainty is too optimistic; the gate should be revisited.

### Gly-Gly repeated through TaskBlaster (2026-12-19)

Points 5 and 6 (Gly-Gly, AMBER, 300 K and 350 K) were made with the direct
script and are not in `running/tree/`. Both were repeated through TaskBlaster
with new seeds, so the old and new rows are independent runs. Both pass the
hard checks.

| | 300 K original (point 5) | 300 K repeat | 350 K original (point 6) | 350 K repeat |
|---|---|---|---|---|
| Seed | 20261305 | 12339023 | 20261306 | 45957469 |
| Waters | 4870 | 4848 | 4830 | 4854 |
| Box (nm) | 5.3269 | 5.3188 | 5.3614 | 5.3694 |
| NPT density (kg/m³) | 1036.4 | 1036.7 | 1008.9 | 1008.8 |
| Production mean T (K) | 300.06 | 300.20 | 349.86 | 349.93 |
| Production mean P (bar) | 7.2 ± 6.8 | 16.9 ± 6.5 | −1.5 ± 6.7 | 2.7 ± 6.7 |

D in 10⁻⁹ m²/s; difference of the repeat from the original, in percent and in
combined block standard errors:

| Quantity | 300 K original | 300 K repeat | Difference | 350 K original | 350 K repeat | Difference |
|---|---|---|---|---|---|---|
| Total | 1.978 ± 0.003 | 1.980 ± 0.011 | +0.1% (0.2σ) | 4.806 ± 0.007 | 4.760 ± 0.009 | −1.0% (4.0σ) |
| All H | 2.076 ± 0.004 | 2.079 ± 0.011 | +0.2% (0.3σ) | 5.039 ± 0.007 | 4.995 ± 0.007 | −0.9% (4.4σ) |
| Water H | 2.183 ± 0.005 | 2.185 ± 0.011 | +0.1% (0.1σ) | 5.279 ± 0.007 | 5.242 ± 0.004 | −0.7% (4.8σ) |
| Solute H | 0.835 ± 0.010 | 0.851 ± 0.013 | +2.0% (1.0σ) | 2.09 ± 0.03 | 2.02 ± 0.04 | −3.5% (1.4σ) |
| Water O (MSD) | 2.256 ± 0.009 | 2.252 ± 0.006 | −0.2% (0.4σ) | 5.384 ± 0.005 | 5.375 ± 0.012 | −0.2% (0.7σ) |
| Solute COM (MSD) | 0.526 ± 0.006 | 0.517 ± 0.006 | −1.9% (1.1σ) | 1.36 ± 0.04 | 1.29 ± 0.03 | −5.0% (1.5σ) |

- **300 K repeats within errors**, as Ala-Gly did: water to 0.2%, solute to
  2%.
- **350 K does not, for the spectral water and total values.** The repeat is
  0.7–1.0% lower, which is 4 to 5 block standard errors. The water-O MSD
  values agree (0.2%). So at 350 K the block errors of the spectral D
  understate the run-to-run scatter by a factor of about four; a realistic
  uncertainty is about 1% for total and water D and 3–5% for the solute.
- **Consequence for the isomers at 350 K.** The Gly-Ala excess over Ala-Gly
  (+1.6% total, +0.9% water H, +6.6% solute H) is of the same order as this
  scatter. It is not established.
- **Consequence for the composition series.** The steps between Gly-Gly,
  Ala-Gly and Ala-Ala at 350 K (5–7% in total D, 10–17% in solute H) remain
  well outside the scatter.
- The cause of the 350 K discrepancy is not identified. The two systems
  differ by 24 waters (0.5%) and 0.008 nm in box; the repeat has more water
  and is slower, which is the opposite of a simple concentration effect.

### GROMACS 2026.4 version check (2026-12-23)

GROMACS was updated from 2024.4 to 2026.4 (`/opt/gromacs-2026.4`, CPU only,
thread-MPI, AVX-512, as before; 2024.4 remains at `/opt/gromacs`). The
pipeline uses whichever `gmx` is on the path, so new runs use 2026.4. To
check that the version does not shift the results, Gly-Gly at 300 K was run
once more with 2026.4: `python running/squip_run.py Gly-Gly 300 --replicate 1`,
run `GG_amber99sb_tip4pew_300K_n50_L5.4nm_s40473947`, 10 ns, through
TaskBlaster. All gates passed and the row check is complete.

D in 10⁻⁹ m²/s; the last column compares the 2026.4 run with the mean of the
two 2024.4 runs, in percent and in combined block standard errors:

| Quantity | 2024.4, s20261305 | 2024.4, s12339023 | 2026.4, s40473947 | 2026.4 vs 2024.4 mean |
|---|---|---|---|---|
| Total | 1.978 ± 0.003 | 1.980 ± 0.011 | 1.988 ± 0.007 | +0.5% (1.0σ) |
| All H | 2.076 ± 0.004 | 2.079 ± 0.011 | 2.085 ± 0.007 | +0.3% (0.8σ) |
| Water H | 2.183 ± 0.005 | 2.185 ± 0.011 | 2.188 ± 0.007 | +0.2% (0.5σ) |
| Solute H | 0.835 ± 0.010 | 0.851 ± 0.013 | 0.860 ± 0.016 | +2.1% (1.0σ) |
| Water O (MSD) | 2.256 ± 0.009 | 2.252 ± 0.006 | 2.242 ± 0.006 | −0.5% (1.4σ) |
| Solute COM (MSD) | 0.526 ± 0.006 | 0.517 ± 0.006 | 0.529 ± 0.016 | +1.4% (0.4σ) |

| | 2024.4, s20261305 | 2024.4, s12339023 | 2026.4, s40473947 |
|---|---|---|---|
| Waters | 4870 | 4848 | 4857 |
| Production box (nm) | 5.3269 | 5.3188 | 5.3218 |
| NPT density (kg/m³) | not stored | 1036.70 | 1036.68 |
| Production mean T (K) | 300.06 | 300.20 | 300.04 |
| Production mean P (bar) | 7.2 ± 6.8 | 16.9 ± 6.5 | 19.3 ± 6.3 |

- **No shift from the version change.** Every D is within 1.4 block standard
  errors of the 2024.4 mean, and within the 300 K run-to-run scatter already
  seen (water about 0.2–0.5%, solute 2–3%).
- **Spectra.** The neutron-weighted incoherent S(Q,ω) differs from the mean
  of the two 2024.4 runs by 0.9% rms (bins above 10⁻³ of the maximum); the
  two 2024.4 runs differ from each other by 1.5%. Γ(Q) differs by at most
  3.9%, against 7.0% between the 2024.4 runs.
- **Settings.** The expanded parameter files (`mdout.mdp`) of the NPT and
  production steps are identical between versions apart from the seeds and
  four options new in 2026, all inactive (`nnpot-active`, `fmm-backend`,
  `init-lambda-counts`, `init-wl-histogram-counts`).
- **Force-field files.** `amber99sb-ildn.ff` differs only in the order of one
  bond line in two residue entries and a citation comment; `charmm27.ff` only
  in nucleic-acid dihedrals; the water models are identical.
- NPT half-mean box difference −0.0002 nm (limit 0.004 nm).
- The run shared the machine with another job and made 71 ns/day, against
  about 100 ns/day on the idle machine. This does not affect the result.

Decision: the existing 2024.4 rows are kept and nothing else is rerun. Each
row records its GROMACS version (`/metadata/md` attribute `engine`). The run
is kept as a third Gly-Gly 300 K replicate and is row 18 of
`squip_dataset_v0.h5`.
