# Full run under TaskBlaster: peptide + temperature in, one HDF5 file out

Status: design agreed and implemented on 2026-12-15, except where section 11
says otherwise. The TaskBlaster route has been registered but has **not yet
run any MD**; the qualification runs of section 9 are still to do.

## 1. Goal

One command takes a peptide and a temperature and runs the whole chain under
TaskBlaster:

    running/squip_run.py "Ala-Gly" 300

and ends with one file,

    running/results/AG_amber99sb_tip4pew_300K_n50_L5.4nm_s<seed>.h5

holding D, Γ(Q), S(Q,ω), F(Q,t) and the metadata needed to say exactly how the
numbers were made. Force field and water are fixed to AMBER99SB-ILDN and
TIP4P-Ew unless overridden.

## 2. What exists and what is missing

Exists and is used as it is:

- `running/pipeline.py`: the seven stage functions (build, minimise, NVT, NPT,
  gated NVT production, Dynasor, analysis). Peptides of two or more standard
  residues are built from a one-letter sequence through rdkit with AMBER
  zwitterionic termini. Gly-Gly has been run this way four times.
- `running/tasks.py`, `running/workflow.py`, `running/tb.sh`: thin TaskBlaster
  wrappers around those same functions, one subtree per state point, with the
  all-atom and solute analyses sharing one trajectory.
- Block errors, actual-Q fits, the species split and the m²/s values
  (`DATASETS_RUNS.md` section 9).

Missing, and the subject of this design:

| Gap | Consequence today |
|---|---|
| The TaskBlaster route has never been run on a real state point | All eight dataset rows came from `run_point.sh`; the wrappers are untested beyond import |
| State points are a hard-coded list in `workflow.py` | No way to say "Ala-Gly, 300 K" from the command line |
| The run tag omits seed, molecule count and box | Two runs differing only in seed collide |
| The species split finds the all-atom arrays by looking for a sibling file in the same directory | Under TaskBlaster the two analyses live in different task directories, so the water-H and solute-H row would silently be absent |
| `scripts/sqw/export_hdf5.py` mislabels units and writes empty metadata (finding F6) | No usable HDF5 output |
| Disk guard, row check and follow-up checks live only in `run_point.sh` | Not applied under TaskBlaster |

The older TaskBlaster code in `workflow/taskblaster/` (the subject of PR #8)
is a separate implementation with its own copy of the stage logic. This design
builds on the `running/` wrappers, because they call the tested pipeline
functions directly, and does not touch `workflow/taskblaster/`.

## 3. User interface

    running/squip_run.py <peptide> <temperature_K> [options]

| Argument | Meaning | Default |
|---|---|---|
| `<peptide>` | `Ala-Gly`, `AG` or `ala-gly`; normalised to one-letter `AG` | required |
| `<temperature_K>` | thermostat set point | required |
| `--nmol` | solute molecules | 50 |
| `--box-nm` | initial box edge | 5.4 |
| `--prod-ns` | production length | 10 |
| `--seed` | random seed | derived, see below |
| `--forcefield`, `--water-model` | override the fixed choice | `amber99sb`, `tip4pew` |
| `--register-only` | write the request and register tasks, do not start a worker | off |

What the command does:

1. Validates the request (section 4) and writes it to
   `running/requests/<run_id>.json`. The request files are the campaign
   definition; they replace the `STATE_POINTS` list.
2. Registers the workflow: `./tb.sh workflow workflow.py`. `workflow.py` reads
   every file in `running/requests/` and creates one subtree per request.
3. Starts one worker on that subtree: `./tb.sh run tree/<run_id>`.
4. Prints the path of the HDF5 file, or the failed task and its log.

Steps 2 and 3 are ordinary TaskBlaster commands, so a run can also be
registered here and executed later, or by a worker on another machine.

**Run identity.** `run_id = <SEQ>_<ff>_<water>_<T>K_n<nmol>_L<box>nm_s<seed>`,
for example `AG_amber99sb_tip4pew_300K_n50_L5.4nm_s29332870`. Seed, molecule
count and box are part of the name, so replicates and runs at another
concentration never collide. The shorter tag used for file prefixes inside a
run (`AG_amber99sb_tip4pew_300K`) is unchanged, so the existing run
directories and scripts keep working. The default seed is a
stable hash of (sequence, force field, water, temperature, replicate index),
so the same request always gives the same seed and a different state point
never shares one.

## 4. What is accepted as a peptide

Checked before anything runs, with a clear message on refusal:

- **Two or more standard residues.** Single amino acids need a hand-made
  zwitterion residue (only glycine has one; see `ADD_LEUCINE.md`).
- **Neutral side chains only, in the first version.** Asp, Glu, Lys, Arg and
  His give a net charge. The build would add counter-ions, which changes the
  system and the scattering, and that case has not been tested. Refuse it
  until it has.
- **Termini are zwitterionic** (NH₃⁺ / COO⁻), as for Gly-Gly.
- **The force field must have the terminal residues** (`NALA`, `CGLY`, …);
  the build already fails loudly if `pdb2gmx` cannot type the peptide.

Not checked, and stated in the metadata instead: solubility. 50 molecules in
a 5.4 nm box is about 0.53 M; the Gly-Gly runs show clusters of up to 18
molecules at this concentration with AMBER (`DATASETS_RUNS.md` section 12).
A more hydrophobic dipeptide may aggregate more.

## 5. Task graph

One subtree per request:

    tree/<run_id>/
        prepare_system
        energy_minimize
        nvt_equilibrate
        npt_equilibrate
        production_md
        all/compute_sqw
        all/analyze_results
        solute/compute_sqw
        solute/analyze_results
        species            <- new
        row_check          <- new
        export_hdf5        <- new

| Task | Inputs | Output | Change needed |
|---|---|---|---|
| `prepare_system` … `production_md` | as now | trajectory, run files, thermodynamic gates | none |
| `all/…`, `solute/…` | production result | S(Q,ω), F(Q,t), Γ(Q), D for that selection | none |
| `species` | both `compute_sqw` results | total, all-H, water-H, solute-H partials with block errors | `species_partials()` exists; call it with both array paths passed explicitly instead of the sibling-file lookup |
| `row_check` | both `analyze_results`, `species` | pass, or a failed task naming the reason | move the check from `run_point.sh` into a function |
| `export_hdf5` | production result, both analyses, `species`, `row_check` | the HDF5 file | new builder (section 6) |

Properties this gives:

- **MD runs once.** Both analyses read the same trajectory.
- **Re-fitting is cheap.** Changing a fit range invalidates `analyze_results`,
  `species`, `row_check` and `export_hdf5` only, not Dynasor and not the MD.
- **A failed gate stops the chain.** The box, frame-count, temperature and
  pressure gates raise inside `production_md`; the task fails and nothing
  downstream runs. `export_hdf5` cannot run unless `row_check` passed, so a
  file on disk means a complete, checked row.
- **Restart.** An interrupted production resumes from its checkpoint when the
  task is run again (already how `production_md` behaves).

The follow-up figures (`plot_species_cut.py`, `com_spectral_check.py`,
`cluster_check.py`) are not part of the graph in the first version. They can
be added as optional leaf tasks that do not block `export_hdf5`.

## 6. The HDF5 file

One file per run. Arrays carry a `units` attribute; nothing relies on a name
to convey a unit. Conventions follow the review: Q is angular wavevector in
Å⁻¹, decay rates are in ps⁻¹ and kept apart from energy half-widths in meV, D
is in m²/s.

    /                               attrs: schema_version, run_id, created_utc
    /metadata
        request/                    sequence, residue names, T, nmol, box, prod_ns, seed
        system/                     n_atoms, n_solute, n_water, concentration_M,
                                    force field, water model, topology sha256
        md/                         dt_fs, frame_fs, n_frames, thermostat, constraints,
                                    box_nm (fixed), box_drift_nm_per_ns,
                                    mean_T_K, mean_P_bar, sem_P_bar, reproducible
        analysis/                   window_ps, n_blocks, block_ps, q_max, n_q_bins,
                                    q definition, fit_range_ps, q_max_fit, weighting,
                                    uncertainty method
        provenance/                 git commit, git_dirty, GROMACS, Dynasor, MDAnalysis,
                                    numpy, taskblaster versions; host; start/end times;
                                    TaskBlaster task names; trajectory path and sha256
        checks/                     each hard and soft check, value and pass/fail
    /axes
        q                (nq)       rms |q| per bin, Å⁻¹
        q_bin_centre     (nq)
        q_count          (nq)       q-vectors per bin
        time             (nt)       ps
        energy           (nw)       meV
    /sqw                            selection = all atoms
        unweighted/                 partials summed, divided by the atom count
            S_incoh, S_coh   (nq, nw)   fs
            F_incoh, F_coh   (nq, nt)   dimensionless
        neutron_weighted/           Dynasor neutron scattering lengths applied
            S_incoh, S_coh   (nq, nw)   fm² fs
            F_incoh, F_coh   (nq, nt)   fm²
    /partials/<species>             total, all_H, water_H, solute_H, solute_total
        F_incoh          (nq, nt)
        F_incoh_blocks   (nb, nq, nt)
        gamma_meV        (nq)       HWHM
        gamma_sem_meV    (nq)       block standard error
        decay_rate_per_ps (nq)
        in_fit           (nq)       bool: bin used in the D fit
        D_m2_s, D_sem_m2_s, D_blocks_m2_s (nb)
    /msd
        water_O/         D_m2_s, D_sem_m2_s, D_blocks_m2_s, msd(t)
        solute_com/      D_m2_s, D_sem_m2_s, D_blocks_m2_s, msd(t)
    /summary                        attrs only: the headline scalars, for quick reading

The multi-row file has the same content under `/rows/<run_id>/…` plus
`/index`, one array per summary field in row order.

Decisions built into this layout:

- **Solute-H is labelled as what it is.** Its `observable` attribute reads
  "incoherent linewidth of solute hydrogens; includes motion relative to the
  centre of mass", and the translational value is `/msd/solute_com`. In all
  eight dataset rows the two differ by 18–62%.
- **No finite-size correction is applied to stored values.** If a viscosity is
  supplied, the Yeh–Hummer term is stored as a separate, labelled number.
- **The trajectory is not in the file.** Its path and checksum are. A 10 ns
  trajectory is 5–7 GB; the HDF5 file is about 5 MB.
- **Per-run files, one schema.** The multi-row `squip_dataset_v0.h5` due on 18
  December becomes a concatenation of these files, so the builder is written
  once. The field list above is therefore also a first draft of the dataset
  specification and should be reviewed as such.

The builder replaces `scripts/sqw/export_hdf5.py`. It reads only the saved
arrays and `results.json` files, so it can also be run on the eight existing
run directories without TaskBlaster.

## 7. Resources and safeguards

- **Threads.** `SQUIP_NTOMP` in the worker environment (default 12). One
  worker per machine unless thread pinning is added; two unpinned jobs each
  lose about a third of their speed here.
- **Disk.** `production_md` already refuses to start if the estimated
  trajectory does not fit the budget (`SQUIP_DISK_BUDGET_GB`). The reservation
  logic of `run_point.sh`, which stops two simultaneous launches from both
  passing on the same free space, has no equivalent under TaskBlaster and
  needs porting if more than one worker runs at once.
- **Expected time** for one AMBER dipeptide run alone on this workstation:
  about 2.5 h of MD and 1.5 h of analysis, so roughly 4 h from command to
  HDF5 file. This is taken from the Gly-Gly runs, not measured for Ala-Gly.

## 8. Code changes, in order

1. `pipeline.py`: add a run identity with seed, molecule count and box; add
   a sequence normaliser (`Ala-Gly` → `AG`) and the charged-residue refusal;
   expose `species_partials` and the row check as stage functions with
   explicit inputs.
2. `tasks.py`: wrappers for `species`, `row_check`, `export_hdf5`.
3. `workflow.py`: read `running/requests/*.json`; add the three tasks.
4. `scripts/sqw/build_hdf5.py`: the builder; retire `export_hdf5.py`.
5. `running/squip_run.py`: the entry command.
6. Tests: sequence normalisation and refusals; the builder against a small
   synthetic run directory (units, shapes, required attributes); a round trip
   of the D values from `results.json` to the file.

The run tag and file prefixes are left as they were; only the new run
identity carries the extra fields.

## 9. Qualification before it is trusted

The TaskBlaster route has not produced a result yet, so it is qualified
against the route that has:

1. **Gly-Gly, AMBER, 300 K, 1 ns, through TaskBlaster**, with the seed of the
   existing 1 ns test and `--reproducible`. Compare box, pressure and D with
   `running/runs/test1ns_GG_amber99sb_300K`. With the same binary and thread
   count the trajectories should be identical; at minimum the D values must
   agree within their block errors.
2. **Interrupt and resume** the production task once, and confirm the frame
   count and results are unchanged.
3. **Change a fit range** and confirm only the analysis tasks re-run.
4. **Build HDF5 files for the eight existing rows** and check them against
   `running/d_table.csv`.
5. **Ala-Gly, 300 K, 1 ns** end to end, then the 10 ns run.

To be confirmed during step 1, because I have not exercised them in
TaskBlaster 0.3.0: that a workflow script may read request files at
registration time, that re-registering after adding a request leaves finished
tasks untouched, and how a failed task is best reported back to the entry
command.

## 10. Decisions (agreed 2026-12-15)

| Question | Decision |
|---|---|
| Charged residues | Refused in version 1 |
| Concentration for new peptides | 50 molecules in a 5.4 nm box to start with. Both are request options (`--nmol`, `--box-nm`) and part of the run identity, so a later change of concentration needs no code change and cannot collide with existing runs |
| One file per run, or one campaign file | One per run, with the multi-row file built from the per-run files |

Still open:

| Question | Proposal |
|---|---|
| Follow-up figures as tasks | Optional leaves, added after qualification |
| Both TaskBlaster implementations in the repo | Keep `workflow/taskblaster/` untouched for now; decide on retiring it once this route is qualified |
| Does `run_point.sh` stay | Yes, until the qualification runs pass; then it becomes redundant |
| `scripts/sqw/export_hdf5.py` | Superseded by `build_hdf5.py` but still in the repository; delete once nobody depends on it |

## 11. Implementation status (2026-12-15)

Done and tested (38 tests pass, 18 of them new in `tests/test_full_run.py`):

| Piece | Where |
|---|---|
| Sequence normaliser and refusals, stable default seed, run identity | `running/pipeline.py` (`normalise_sequence`, `default_seed`, `RunConfig.run_id`) |
| Species split, row check and export as stages with explicit inputs | `running/pipeline.py` (`species_stage`, `row_check_stage`, `export_hdf5_stage`) |
| TaskBlaster tasks and workflow, request files | `running/tasks.py`, `running/workflow.py`, `running/requests/` |
| Entry command | `running/squip_run.py` |
| HDF5 builder, per run and multi-row | `scripts/sqw/build_hdf5.py` |
| The eight dataset rows as HDF5 | `running/build_dataset.py` → `running/results/<run_id>.h5` and `running/results/squip_dataset_v0.h5` |

Checked without running MD:

- **Registration works.** `squip_run.py "Ala-Gly" 300 --register-only` creates
  the twelve tasks with the expected dependencies; registering again leaves
  them untouched ("have: 12"). The request is in `running/requests/`.
- **The three new stages work on a finished run.** Fed the saved results of
  point 5 (Gly-Gly/AMBER/300 K), the species stage reproduces the stored
  species values exactly, the row check passes, and the export writes the
  file. The row check names each problem when given a broken row.
- **The eight HDF5 rows agree with `running/d_table.csv`** to the last digit
  (qualification step 4).

Found while building it:

- A TaskBlaster runner object runs only one workflow, so the species, check
  and export tasks are registered through a second runner on the same
  subtree.
- `STATE_POINTS` in `workflow.py` used to contain the default glycine point,
  which would have been registered on every run of the command. It is now
  empty; state points come from the request files.
- `running/tb.sh` was not executable; it is now.
- The stored S(Q,ω) arrays are not neutron-weighted, as the first draft of
  section 6 said. The file now holds both the unweighted and the
  neutron-weighted functions, each labelled.

Not done:

- Qualification by running MD: done on 2026-12-16 for steps 1 and 5, see
  section 12. Steps 2 and 3 are still open.
- The disk reservation logic for several simultaneous workers.
- The follow-up figures as tasks.
- Interpretation notes: `ALA`, `GLY` and other three-letter strings are read
  as one residue name, so a tripeptide whose one-letter code spells a residue
  name (for example Ala-Leu-Ala) must be written with hyphens.

## 12. Qualification results (2026-12-16)

Driver: `running/runs/qualify_then_AG.sh`; comparison: `running/qualify_tb.py`;
log and status: `running/runs/tb_qualification.{log,status}`.

### Step 1: Gly-Gly, AMBER, 300 K, 1 ns through TaskBlaster — passed

Run `GG_amber99sb_tip4pew_300K_n50_L5.4nm_s20261212`, compared with
`running/runs/test1ns_GG_amber99sb_300K` (same seed). All twelve tasks ran
under a TaskBlaster worker and the HDF5 file was written with every expected
group; the hard checks pass.

The reference was not made with `-reprod`, so the run was not either, and the
comparison is statistical, not bit-for-bit as section 9 first proposed. The
pass criteria, fixed before the run, were: box within 0.01 nm, and total,
all-H, water-H and water-O diffusion within 4 combined block standard errors.

| D (10⁻⁹ m²/s) | TaskBlaster | Reference | Difference / σ |
|---|---|---|---|
| Total | 1.948 ± 0.032 | 1.983 ± 0.025 | −0.9 |
| All H | 2.046 ± 0.033 | 2.076 ± 0.024 | −0.7 |
| Water H | 2.156 ± 0.033 | 2.175 ± 0.022 | −0.5 |
| Water O (MSD) | 2.239 ± 0.010 | 2.254 ± 0.020 | −0.7 |
| Solute H (not gating) | 0.788 ± 0.029 | 0.902 ± 0.043 | −2.2 |
| Solute COM (MSD, not gating) | 0.520 ± 0.031 | 0.561 ± 0.015 | −1.2 |

Box: 5.3197 nm against 5.3195 nm. Production pressure: 41.8 bar against
−21.6 bar; the two differ by about 0.0002 nm in box length and 1 ns is short
for a pressure average, so this was not a criterion.

### Step 5: Ala-Gly, 300 K, 10 ns — done

The 1 ns Ala-Gly run of step 5 was skipped; the 10 ns run was started
directly after step 1 passed.

- **First attempt failed at the NPT gate.** The box drift over the second half
  of the 1 ns NPT run was 0.0115 nm/ns against a limit of 0.01. The slope
  uncertainty, allowing for correlated frames, is 0.006 nm/ns, so this was
  1.9σ from zero and the 100 ps window means showed no trend. A fixed limit
  of 0.01 is about 1.6σ of the estimator and rejects roughly one converged
  run in ten.
- **Gate changed (agreed 2026-12-16).** `npt_equilibrate` now fails only if
  the drift is above 0.01 nm/ns and more than 3σ from zero
  (`pipeline.box_drift`, `NPT_DRIFT_MAX`, `NPT_DRIFT_NSIGMA`). The NPT length
  is unchanged at 1 ns. The eight earlier rows all had drifts below 0.01 and
  are unaffected.
- **Second attempt completed** in 3 h 43 min (production 2 h 27 min,
  full-system S(Q,ω) 48 min). NPT drift 0.0031 ± 0.0046 nm/ns, box 5.3264 nm,
  production 300.03 K and 18.4 ± 6.7 bar, hard checks pass. Run directory
  6.7 GB.

Result: `running/results/AG_amber99sb_tip4pew_300K_n50_L5.4nm_s29332870.h5`.

| D (10⁻⁹ m²/s) | Ala-Gly 300 K | Gly-Gly 300 K (point 5) |
|---|---|---|
| Total | 1.815 ± 0.007 | 1.978 ± 0.003 |
| All H | 1.908 ± 0.007 | 2.076 ± 0.004 |
| Water H | 2.058 ± 0.008 | 2.183 ± 0.005 |
| Solute H | 0.707 ± 0.013 | 0.83 ± 0.01 |
| Water O (MSD) | 2.135 ± 0.004 | 2.256 ± 0.009 |
| Solute COM (MSD) | 0.467 ± 0.007 | 0.526 ± 0.006 |

### What the runs confirmed about TaskBlaster 0.3.0

- A workflow script may read request files at registration time.
- Registering a second request leaves the finished tasks of the first
  untouched.
- A failed task is reported with its exception, its descendants are
  cancelled, and the entry command exits non-zero without writing a file.
- Recovery is `tb unrun <failed task> --force` followed by the same
  `squip_run.py` command. Unrunning deletes the failed task's output, so the
  NPT step was repeated; finished upstream tasks were kept.

### Still open

- Step 2, interrupt and resume of the production task.
- Step 3, a changed fit range re-running only the analysis tasks.
- Disk reservation with several workers.
- Both result files record `git_dirty: true`; nothing has been committed
  since `015aa3a`.

## 13. NPT convergence gate replaced (2026-12-19)

The drift gate of section 12 misfired a second time (Gly-Ala 350 K:
0.0166 ± 0.0043 nm/ns, 3.9σ, although the mean boxes of the two attempts were
5.3653 and 5.3654 nm). A slope fitted over 500 ps is dominated by box
fluctuations lasting a few hundred picoseconds, and the uncertainty estimate
does not capture them.

The gate is now a comparison of means (agreed 2026-12-19):

- leave out the first 100 ps of the 1 ns NPT run and split the rest in two;
- fail if the two half-means differ by more than 0.004 nm
  (`pipeline.box_half_mean_difference`, `NPT_SKIP_PS`, `NPT_HALF_MEAN_MAX_NM`).

The limit is the box change equivalent to about 50 bar for a 5.3 nm aqueous
box, the same tolerance as the production pressure gate. It cannot usefully be
tighter: each half-mean is known to about 0.001 nm from 1 ns.

Checked on the saved NPT trajectories of 23 runs (all dataset rows, the 1 ns
tests and the failed Gly-Ala attempt): root-mean-square difference 0.0011 nm,
maximum 0.0029 nm (the Gly-Ala 350 K retry), so every run passes. The failed
Gly-Ala attempt gives 0.0017 nm.

Unchanged: NPT length (1 ns), the mean box taken over the second half, and the
production gates. The fitted drift and its uncertainty are still logged and
stored (`box_drift_nm_per_ns_npt`), together with the new
`box_half_mean_difference_nm_npt`; rows written before this date do not have
the latter.

A system-size note: the limit is in nm for the present box. For a box of very
different size it should be scaled with the box length.

