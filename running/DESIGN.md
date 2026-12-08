# SQUIP Benchmark Run Protocol — Design Document

**Scope:** first point of the initial benchmark series — zwitterionic glycine,
AMBER99SB-ILDN (local `amber99sb-ildn.ff` with the custom `ZGLY` residue),
TIP4P-Ew water, 300 K — from starting PDB to `S(q,ω)` and the diffusion
coefficient `D`.

**Contract:** inputs = (temperature, water model, force field, peptide);
outputs = `S(q,ω)` / `F(q,t)` arrays (`.npz`) and `D` (in `results.json`).

The current runner supports CHARMM27 with modified TIP3P, neutralized peptide sequences, and diffusion analysis from saved trajectories or scattering arrays. The implementation and examples are in the [active benchmark guide](../docs/guide/RUNNING.md#active-benchmark-runner). The measurements and extension proposals below describe the original glycine benchmark.

**Revision:** this version incorporates the review in `DESIGN_ANALYSIS_CC.md`.
The two blocking problems it found (Dynasor cost, stage-8 gates) and the
correctness/robustness items are fixed; production is now **NVT at the mean NPT
box** (user decision). See [Changes from the review](#changes-from-the-review).
A second review (`REVIEW.md`) found the defects fixed in §12.7–12.9 and the
stale or wrong statements corrected throughout this version.

---

## 1. Files

| File | Role |
|------|------|
| `pipeline.py` | Single source of truth: 7 stage functions + plain-Python CLI with per-stage resume, disk guards, checkpoint restart. |
| `tasks.py` | TaskBlaster task functions — thin wrappers; each receives only the params its output depends on. Threads / disk budget come from `SQUIP_NTOMP` / `SQUIP_DISK_BUDGET_GB`. |
| `workflow.py` | TaskBlaster series definition: `STATE_POINTS` × `ANALYSES`, workflows `SQUIPSimulation` (5 tasks) and `SQUIPAnalysis` (2 tasks). |
| `collect_results.py` | Gathers every `results.json` under `runs/` and `tree/` into one table / CSV. |
| `refit_d.py` | Re-fits D from the Γ(q) tables in existing `results.json` files, with and without the q = 0 bin (§12.7). |
| `tb.sh` | Runs the `tb` CLI with this directory on `PYTHONPATH` (flat layout). |
| `prod.sh` | The TaskBlaster command sequence used on the workstation. |
| `constraints.txt` | pip constraint pinning `dynasor==2.4`. |
| `.gitignore` | Keeps `runs/`, `tree/`, `.taskblaster/`, `__pycache__/` out of git. |
| `DESIGN.md` | This document. |
| `DESIGN_ANALYSIS_CC.md` | The external review (kept for reference). |
| `REVIEW.md` | The second review of this document and the scripts. |

The validated analysis code in `scripts/sqw/` is **imported, not duplicated**.
One repository file outside `running/` was modified:
`scripts/sqw/extract_linewidths.py` (`fit_diffusion_coefficient` now excludes
the q = 0 bin, §12.7).

---

## 2. Environment

Conda environment `squip` (created; none of the existing envs had the packages):

```bash
conda create -n squip python=3.12 -y
conda activate squip
pip install -r requirements.txt -c running/constraints.txt taskblaster pytest
```

Verified: GROMACS 2024.4 (CPU-only), MDAnalysis 2.11.0, dynasor 2.4,
taskblaster 0.3.0, numpy 2.5.5, scipy 1.18.1.

**Why dynasor 2.4:** PyPI 1.x is the legacy `dsf` package (wrong API); 2.1/2.2
crash in `get_spherical_qpoints` (internal `np.isclose` tolerance); 2.5 requires
`traj.has_positions`/`has_velocities` that the repo wrapper lacks. 2.4 is the
newest release passing the planted-truth gate unchanged. Upgrading to 2.5 is a
~4-line wrapper patch; re-run the gate afterwards. `requirements.txt` is
unpinned — always install with `-c running/constraints.txt`.

---

## 3. Parameters and rationale

| Parameter | Value | Rationale |
|-----------|-------|-----------|
| Peptide / ff / water / T | glycine zw / AMBER99SB-ILDN / TIP4P-Ew / 300 K | First benchmark point. |
| System | 50 copies, 5.4 nm cubic, **19,972 atoms** (500 solute + 4868 TIP4P-Ew × 4), ≈ 0.56 M | Measured from the actual solvated system. The "~20,700" in PLAYGROUND/RUNNING was a rough estimate; `solvate` packs 4868 waters in this box, giving 19,972. |
| Integration dt | 2 fs | h-bond LINCS, no HMR; 4 fs risks drift. "Large step" = sparse *output*. |
| Production | **10 ns NVT** at the mean NPT box | User choice. NVT gives an exactly constant cell for Dynasor, no barostat in the dynamics, and no conditioning copies. |
| Frame spacing | 100 fs (`nstxout-compressed = 50`) | Nyquist ≈ 20.7 meV. **Aliasing caveat below.** |
| NPT equilibration | **1 ns**, **C-rescale** barostat + drift gate | C-rescale is robust right after NVT (Parrinello–Rahman rings). 200 ps left the box drifting (productions at −47…+32 bar); 1 ns + a |dL/dt| < 0.01 nm/ns convergence gate gives a reliable mean box (§12.10). Mean box over the 2nd half. |
| Dynasor window | 60 ps = 600 frames | Characteristic resolution ~2π/W ≈ 0.069 meV; **grid spacing** π/(W·dt) ≈ 0.034 meV (both stated; they are different quantities). |
| Dynasor window step | **= window_size (non-overlapping)** | ~166 windows. The incoherent kernel is O(windows×lags×atoms×q); overlapping windows multiply its cost. Exposed as `--window-step`. |
| q-points | q_max 2.5 Å⁻¹, **≤ 500 points**, 30 bins | ~17 points/bin. Cost is linear in q-points; 5000 was the dominant cost. Exposed as `--max-q-points`. |
| mdrun | `-ntmpi 1 -ntomp 12`, seed 20261203; opt-in `--reproducible` → `-reprod` | The seed drives `insert-molecules`, `gen_seed` and per-stage `ld-seed` (§12.9). `ld-seed` alone gives reproducibility *in distribution*; for **bitwise** repeatability add `--reproducible` (`mdrun -reprod`, fixed thread count — **not** `-ntomp 1`, which costs ~10× and adds nothing to the guarantee). See §12.10. |
| Disk budget | 40 GB | NVT writes one trajectory: ≈ 7.2 GB (no 4× conditioning peak). |

### Dynasor cost (measured, not estimated)

The incoherent part is recomputed inside `calc_corr` for **every (window, lag)
pair** (`dynasor/correlation_functions.py`), so its cost is
`windows × lags × atoms × q-points`; the coherent part is `frames × atoms × q`.
Micro-benchmark of the `calc_rho_q` kernel at 15,680 atoms (under load ≈ 27).
15,680 is the non-virtual atom count of the earlier ~20,740-atom estimate; the
real system has 15,104, so these figures are ~4% high. The measured 1 ns slice
(§8) supersedes them.

| Config | Incoherent | Coherent |
|--------|-----------|----------|
| 5000 q, 1657 overlapping windows (original) | ≈ 64 h | ≈ 6.5 h |
| **500 q, 166 non-overlapping windows (now)** | **≈ 0.8 h** | **≈ 0.8 h** |

*Correction to the review:* its formula `1657×601×15680×5000` is **7.8e13**, not
7.8e16 — the original config is ~2.7 days, not "12 years". The conclusion
(infeasible as originally configured) stands, and the fix is the same. An idle
machine is several× faster. **Time a 1 ns slice before committing to 10 ns.**

A single call with non-overlapping windows gives ~166 windows for *both* parts
(adequate: the coherent correlation is collective and well averaged over atoms).
Reducing `--window-step` buys more coherent windows at linear incoherent cost.

### Disk arithmetic (≈ 120–190 GB free)

3.6 bytes/atom/frame empirical; 100,001 frames × 19,972 atoms ≈ **7.2 GB**,
single trajectory (NVT → no whole/centre/fixed copies). Plus ≲ 1 GB small files.
(The 1 ns slice trajectory measured 0.68 GB, consistent.)

### Compute estimate

58–101 ns/day CPU-only → 10 ns ≈ 2.4–4.1 h MD on an idle machine (longer under
load), plus ≈ 47 min Dynasor (extrapolated from the measured 1 ns slice, §8; the
micro-benchmark above gave ~1.6 h under load). EM + equilibration ≈ 15–25 min.

### Aliasing (not just band-limiting)

With no anti-alias filter, spectral weight above the 20.7 meV Nyquist limit
**folds back** into 0–20.7 meV (an 80 meV libration lands near 3 meV). The
time-domain D fit is unaffected; the `S(q,ω)` wings are affected, increasingly at
high q (rough estimate: tens of percent at q = 2.5 Å⁻¹, a few percent below
1 Å⁻¹). If `S(q,ω)` is a deliverable in its own right, sample one reference point
at 20–30 fs. State this next to any published spectra.

---

## 4. Stage-by-stage protocol

MDPs are generated in-code (parameterised by T/length/cadence), mirroring
`inputs/mdp/*.mdp` minus the obsolete `ns_type`. `grompp -maxwarn 0` everywhere
except the ions step (`-maxwarn 1`). Every MD stage sets `ld-seed = seed + k`
(k = 0 NVT, 1 NPT, 2 re-equil, 3 production), so thermostat and barostat noise
follow from the recorded seed and no two stages share a noise stream (§12.9).

### Stage 1 — `prepare_system`
Copy `amber99sb-ildn.ff/` **and `residuetypes.dat`** (ZGLY) into the stage dir.
`pdb2gmx -ff amber99sb-ildn -water select -ignh` (water index parsed from
`watermodels.dat`; gmx 2024 has no `tip4pew` enum). `insert-molecules -nmol 50
-seed <seed>`; **parse "Added N molecules" and raise if N < nmol** (concentration
is part of the state point). `solvate -cs <map>`; rewrite ff/posre includes to the
**stage-local copy** (absolute), so a resumed run is insulated from later repo ff
edits. Neutralisation check via `grompp` + `gmx select resname SOL` + `genion
-neutral`. **Gate:** inserted count == nmol; charge status logged.

### Stage 2 — `energy_minimize`
steep, 50,000 steps, emtol 1000. **Gate (hard):** `em.log` contains
`"converged to Fmax <"` — *not* the bare `"Steepest Descents converged"`, which
also matches the machine-precision **failure** message.

### Stage 3 — `nvt_equilibrate`
100 ps, V-rescale τ_T 0.1, `gen_vel yes` at T with recorded seed.
**Gate (hard):** mean T over last 50 ps within **±2 K** (SEM ≈ 0.3 K; ±10 K could
never fail and was not a real test).

### Stage 4 — `npt_equilibrate`
**1 ns**, **C-rescale** τ_p 1.0, 1 bar, from NVT checkpoint. **Gate (soft):** mean
density (2nd half) 950–1060 kg/m³. Computes the **mean box over the 2nd half** →
`mean_box_nm`. **Gate (hard):** box-drift convergence — |dL/dt| over the 2nd half
< 0.01 nm/ns, else raise (a drifting box means the mean is not the equilibrium
box; §12.10). Records `box_drift_nm_per_ns`.

### Stage 5 — `production_md` (NVT, disk-guarded, restartable)
Disk preflight (raw must fit budget + free + 5 GB margin). Scale the final NPT
frame **affinely to the mean box**, brief 20 ps NVT re-equil, then **NVT
production** (`pcoupl = no`, V-rescale τ_T 0.5, `gen_vel no`). The re-equil
grompp uses `-c scaled.gro` **without `-t`** (a checkpoint box would override the
scaled box — bug §12.6); the gro carries positions, velocities and the mean box.
**Fail-fast box check:** immediately after the production grompp, assert
`prod.tpr` box == `mean_box_nm` (atol 1e-3 nm) *before* mdrun, so a wrong box is
caught in seconds, not after hours.
**Restart:** a fresh run first writes `prod_inputs.json` (production params incl.
seed, mean box, SHA-256 of `npt.gro` and `topol.top`). Continue with `mdrun -cpi`
only if `prod.cpt` is **incomplete** (frame count < expected) **and**
`prod_inputs.json` matches the current inputs. A complete checkpoint (§12.2) or
different/unrecorded inputs (§12.8) trigger a fresh run that deletes the old
`prod.*`.
**Post-production gate (hard):** `prod.log` contains "Finished mdrun on rank";
frame count ≈ nsteps/nstxout + 1; mean T (2nd half) within ±5 K; `prod.tpr` box ==
mean box; **full-run mean pressure within 1 ± 50 bar**. The box + pressure checks
catch a wrong-density state point (e.g. the −76 and −205 bar bugs) that completion
/ frame-count / temperature alone would miss — essential for unattended
TaskBlaster runs. (The pressure mean is well-determined: SEM ≈ 2 bar at 10 ns, so
±50 bar does not false-trip on a correct run.)

### Stage 6 — `compute_sqw`
Dynasor reads `prod.xtc` **directly** (constant NVT cell — no conditioning).
Element groups exclude virtual M/MW sites; `GROMACSTrajectory` wrapper;
`compute_and_save_sqw` with window 600 / step 600, ≤ 500 q-points, 30 bins,
`calculate_incoherent=True`, neutron weighting. The per-type **`Fqt_incoh_H`** is
appended to the arrays npz (the repo helper discards it). Records
`f_incoh_t0_expected = N_selected / N_total` (dynasor normalises by `traj.n_atoms`,
which includes the excluded virtual sites). **Gate (hard):** window < frames.
Outputs `{prefix}_sqw_{raw,averaged,neutron,arrays}.npz`; prefix includes water
model and a selection tag: none for all atoms, `_solute` for `not resname SOL`,
and `_sel` for **any** other selection. In the plain-Python runner two custom
selections therefore overwrite each other's npz, and `07_analyze_results/` and
`manifest.json` hold only the latest selection. Run each selection in its own
`--run-dir`, or use the TaskBlaster `ANALYSES` layout (one subdirectory per
analysis), where variants do not collide.

### Stage 7 — `analyze_results`
1. `validate_sqw` report + checks:
   - **hard:** `F_incoh(q,0)` matches `N_selected/N_total` (±5% rel) — *not* ≈ 1
     (it is 0.756 for TIP4P-Ew, 1.0 for 3-site, lower for 5-site); q-range covers
     QENS (min < 0.3, max > 2.0 Å⁻¹), evaluated on q > 1e-6 Å⁻¹ so the q = 0
     bin cannot satisfy it trivially.
   - **soft:** S_coh/S_incoh mostly non-negative (`min > −0.01×max` per bin).
     S(q,ω) is the FFT of a truncated, noisy F(q,t), so negative lobes are
     expected (repo STEP3.md allows them; the planted-truth output itself has
     minima −2.25/−0.94). Recorded, not fatal.
2. Γ(q) from single-exponential fits of F_incoh(q,t) over 0.1–30 ps, for **both**
   the number-weighted total and **H-only** (`Fqt_incoh_H`).
3. D from Γ = ħ D q² (1e-6 < q < 1 Å⁻¹), **q never divided by 2π** (the historical
   (2π)² bug; planted-truth positive controls guard it). The lower bound removes
   dynasor's q = 0 bin, whose centre can round to ~+1e-17 and whose Γ is 0
   (§12.7). D error from the polyfit covariance (fit scatter only — *not* a full
   statistical block error).
4. **Yeh–Hummer** finite-size correction reported (ξ = 2.837297, η ≈ 0.7 mPa·s
   assumed; ≈ +0.17e-5 cm²/s for 5.4 nm at 300 K). Keep box size fixed across the
   series.
5. Independent **Einstein-MSD cross-check** of D for water oxygen, computed with
   MDAnalysis (PBC-unwrapped OW positions, D = slope/6 over the 2nd half).
   `gmx msd` was avoided: GROMACS 2024.4 rejects any `trestart` on the xtc's
   float32 dt and crashes with some `-dt`/`-trestart` combos. Advisory; never
   blocks D.
6. Plots + **`results.json` written BEFORE any hard gate raises**, so a failed
   check never discards D. Records full config, both D values + errors, Γ tables,
   fit metadata (q cutoff, time window, weighting, error method), checks,
   Yeh–Hummer, MSD, seeds.
**Gate (hard, after writing):** F₀ + q-range checks pass; D_total finite (≥ 3 q-points).

---

## 5. Directory layouts

### Plain Python
```
running/runs/glycine_amber99sb_tip4pew_300K/
├── config.json, manifest.json, run.log
├── 01_prepare_system/ … 04_npt_equilibrate/
├── 05_production_md/      # prod.tpr/.xtc/.edr/.cpt, prod.mdrun.out
├── 06_compute_sqw/        # *_sqw_*.npz
└── 07_analyze_results/    # results.json, plots
```

### TaskBlaster
```
running/.taskblaster/                    # ./tb.sh init tasks  (pymodule = tasks)
running/tree/<tag>/prepare_system … production_md     # one subtree per state point
running/tree/<tag>/<analysis>/compute_sqw
running/tree/<tag>/<analysis>/analyze_results         # results.json, plots
```
`<tag>` = e.g. `glycine_amber99sb_tip4pew_300K`; `<analysis>` = a key of
`ANALYSES` in `workflow.py` (`all`, `solute`). Every analysis of a state point
depends on the same `production_md`, so a new selection never repeats the MD.

---

## 6. How to run

### Plain Python
```bash
conda activate squip
cd /home/piotr/projects/SQUIP
python running/pipeline.py --dry-run
python running/pipeline.py                 # 10 ns NVT, defaults above
```
Overrides: `--ntomp 4`, `--prod-ns 1` (timing slice), `--selection "not resname SOL"`
(solute D), `--window-step N`, `--max-q-points N`, `--seed N`, `--run-dir PATH`.

- **Per-stage resume:** `manifest.json` stores each stage's result *and the config
  subset it depends on*. A stage is cached only if its outputs exist **and** its
  params match. Changing `--ntomp`/`--disk-budget-gb` invalidates nothing;
  changing `--selection`/`--window-ps`/q-settings re-runs only stages 6–7 (the MD
  is reused); changing `--temperature`/`--prod-ns` re-runs from the affected stage
  down (with the default run-dir a new temperature is a new directory, since the
  tag includes T). A re-run production never continues a checkpoint made from
  other inputs (§12.8). `--force` re-runs everything.
- **Code changes are not detected** (§12.5): to re-run only the analysis after an
  analysis-code change, delete `07_analyze_results/results.json`; the next run
  re-runs stage 7 alone. Exception: run-dirs created before the §12.9 change
  re-run from stage 4 instead (their manifest lacks `seed` for stages 4–5); for
  those, use `refit_d.py` to re-fit D.
- **Monitor:** `tail -f running/runs/*/05_production_md/prod.mdrun.out`, `df -h .`.
- **Outputs:** `07_analyze_results/results.json` (D), `06_compute_sqw/*.npz`, plots.

### TaskBlaster
```bash
conda activate squip
cd running
./tb.sh init tasks                       # first time only
./tb.sh workflow workflow.py             # (re-)register after editing the lists
SQUIP_NTOMP=12 nohup ./tb.sh run tree > tb_run.log 2>&1 &    # one detached worker
./tb.sh ls
python collect_results.py --csv summary.csv
```
- **Defining the series:** edit `STATE_POINTS` (RunConfig overrides per point) and
  `ANALYSES` (selection / q-settings) in `workflow.py`, then re-register.
- **Task inputs are per-stage subsets** (`STAGE_PARAMS`), so a changed q-setting
  or selection conflicts only that analysis' two tasks; a changed temperature
  conflicts from `nvt_equilibrate` down. `ntomp` and the disk budget are not
  inputs (environment variables), so changing them conflicts nothing.
- **One worker runs tasks serially.** Run a second worker only on an otherwise
  idle machine, and not while two productions could start together: the disk
  preflight is per task and does not reserve space.
- **Recovery:** `./tb.sh unrun tree/<tag>/production_md --force` resets that task
  and everything downstream. `unrun` keeps the files, so an *interrupted*
  production continues from `prod.cpt` if `prod_inputs.json` still matches; after
  an upstream change it does not match and production starts fresh, so no hand
  deletion is needed (§12.8).
- **Unattended safety:** production fails hard if the `prod.tpr` box differs
  from the mean NPT box or the full-run mean pressure is outside
  1 ± max(50 bar, 4×SEM).
- `results.json` records git commit and GROMACS/dynasor/MDAnalysis versions
  (`provenance`). `running/` is untracked, so the commit does not yet identify
  the pipeline code itself — commit `running/` before the series.

---

## 7. What D measures (interpretation)

`Fqt_incoh` in the arrays npz is the **number-weighted** sum over H/O/C/N (the
neutron-weighted sample is a separate file). Hydrogen is ~66% of selected atoms
by number and water ~97%, so the total D is water-dominated either way. For a
QENS-style observable the **H-only** fit (`D_H`) is the cleaner quantity; both are
reported. With `--selection "not resname SOL"` the fit measures the solute.
Expect water D ≈ 2–2.5e-5 cm²/s (TIP4P-Ew, 300 K), solute D order 1e-5. Keep the
selection consistent across benchmark points. For comparing state points, D needs
a proper error bar (block-average over 4–5 trajectory blocks or replicas with
recorded seeds) — the reported polyfit error is fit scatter only; see roadmap.

---

## 8. Validation status

Verified on this machine:
- `squip` env; all imports OK.
- **Repo test suite 9/9** with dynasor 2.4 (incl. the planted-truth diffusion gate).
- `--dry-run`: NVT, 7 stages, 7.19 GB single trajectory (19,972 atoms).
- TaskBlaster registration: 7 tasks, correct dependencies.
- **End-to-end miniature smoke run** (2.6 nm, 6 glycine, 50 ps NVT, 4 threads):
  stages 1–7 complete; hard gates pass; F₀ = 0.7566 matches expected;
  **D_total = 2.11e-5, D_H = 2.17e-5 cm²/s** (correct TIP4P-Ew magnitude,
  consistent with the review's smoke value); Yeh–Hummer and fit error recorded;
  per-stage resume exercised. The soft negative-lobe check flags the tiny-system
  S_coh (min −34) without blocking, as designed.

**Measured 1 ns timing slice** (full 5.4 nm / 50-glycine system, idle machine,
12 threads, `running/runs/slice1ns/`):

| Stage | Wall time |
|-------|-----------|
| NVT 100 ps | 85 s |
| NPT 200 ps | 168 s |
| Production (20 ps re-equil + 1 ns NVT + gate) | 14 min 23 s (≈ 104 ns/day) |
| **Dynasor (stage 6, 10001 frames, 500 q, 16 windows)** | **4 min 42 s** |
| Analyze | ~12 s (incl. MSD cross-check) |

Extrapolation to 10 ns: MD ≈ 2.4 h, **Dynasor ≈ 47 min** (cost ×10 in both frames
and windows). Mean NPT box ≈ 5.298 nm; production mean T = 300.31 K, full-run
pressure **−0.7 bar** (≈ 1 bar within the ±159 bar noise). These are the numbers
after the §12.1/12.2 fixes (the first slice ran at a wrong box, −76 bar). The
slice still predates the §12.6 fix: its production box came from `npt.cpt` (the
last NPT frame), which happened to be close to the mean, so the box is right
only approximately.

Diffusion coefficients (1 ns slice, water-dominated observable). These predate
the q = 0 fix (§12.7): if the fit included the q = 0 bin, the values shift. Run
`python running/refit_d.py` on the slice's `results.json` files to measure it.

| Quantity | Value (cm²/s) |
|----------|---------------|
| D_total (number-weighted) | 2.269e-5 |
| D_H (hydrogen only) | 2.332e-5 |
| D_total + Yeh–Hummer | 2.437e-5 (corr. +1.68e-6) |
| **Independent MSD (water O)** | **2.360e-5** |

All consistent at ~2.3–2.4e-5 cm²/s, the expected TIP4P-Ew water self-diffusion
at 300 K — the scattering route is independently validated. 12 q-points enter the
q < 1 Å⁻¹ fit. Only 11 bins lie in 0 < q < 1 Å⁻¹ (spacing ≈ 0.086 Å⁻¹), so the
12th is most likely the q = 0 bin (§12.7). F₀ = 0.756 matches N_sel/N_total;
hard gates pass. (The soft S_coh negative-lobe check still flags small negatives
at 1 ns — non-blocking.)

**10 ns production:** run once (§12.6: first attempt at −205 bar, then re-run at
the correct box), but its results are not recorded in this document. It
predates the §12.7–12.9 fixes: its D needs re-fitting with `refit_d.py` (a
plain resume of that run-dir would re-run from NPT, §12.9), and its MD was run
without `ld-seed`.
The 1 ns check of the fixed code (`--prod-ns 1` in a fresh `--run-dir`) is the
next step.

---

## 9. Known limitations

1. **Aliasing** at 100 fs (§3) — S(q,ω) wings affected; D fit unaffected.
2. **Single-exponential Γ fit** over 0.1–30 ps is an effective long-time
   description; lowest-q points decay barely within the window (D fit uses q < 1).
3. **D error** is fit scatter, not a full statistical block error (roadmap).
4. **Yeh–Hummer** uses an assumed η ≈ 0.7 mPa·s; report it, keep box fixed.
5. **MSD cross-check** is water-O only (the relevant comparison for the
   water-dominated D); a solute MSD would need per-molecule COM unwrapping.
6. **dynasor pinned 2.4**; `requirements.txt` unpinned.
7. **10 ns** gives usable but not publication-tight statistics; extend in a fresh
   run-dir if needed (disk still fits).
8. Only glycine/amber99sb wired up; others raise `NotImplementedError`.

## 10. Extension to the remaining benchmark points

Corrected facts (the previous DESIGN had several wrong claims):
- **350 K:** `--temperature 350` works now. `tag` uses `:g` so 298.15 ≠ 298. The
  0.1–30 ps fit window and 60 ps Dynasor window suit 300–350 K; below ~280 K scale
  them with the expected D. For an Arrhenius series the D error bar is mandatory.
- **Water models:** GROMACS ships only `spc216.gro`, `tip4p.gro`, `tip5p.gro`.
  `SOLVATE_CS` now maps all 3-site models (tip3p/spc/spce) → `spc216`, and
  tip5p → tip5p, so they work. TIP4P/2005 and OPC need an `.itp` in the ff +
  a `watermodels.dat` line. The F₀ normalisation differs by site count (handled
  generally). Water model is in the output prefix.
- **Peptides:** stock `NGLY`+`CGLY` cover di- and longer peptides (the ff is *not*
  glycine-specific; only single amino acids need a custom zwitterion residue).
  `glygly_zw_amber.pdb` does **not** exist; `inputs/structures/glygly_zw.pdb` has
  interleaved residues and fails pdb2gmx as-is (needs reordering; its H are the
  neutral form, hidden by `-ignh`). Structures can be built with rdkit
  `Chem.MolFromSequence`. Other single amino acids need a published zwitterion
  charge set (ZGLY's CA charge −0.118 is a hand fix, not a published set).
- **CHARMM27** ships with GROMACS (`/opt/gromacs/share/gromacs/top/charmm27.ff`);
  the real work is its nonbonded block (force-switch 1.0–1.2 nm, no DispCorr),
  CHARMM TIP3P, and terminus selection — `_MDP_COMMON` is AMBER-specific today.
- **Charged peptides** are the first real use of `genion`; ion element assignment
  (the `name[0]` fallback would mislabel NA/CL if the TPR lacks elements) and the
  `[ molecules ]` rewrite need testing.

### Roadmap for the series (not built yet — out of scope for the first point)
1. A **system registry** (ff / water / solute tables) replacing the `if` branches
   and hard-coded `amber99sb-ildn` strings.
2. **Three cached layers** build → simulate → analyse, so one trajectory serves
   many selections/q-settings (the per-stage resume here is a step toward this).
3. A **campaign file** (YAML/JSON) of state points; in TaskBlaster,
   `runner.with_subdirectory(tag)` gives one subtree per point.
4. A **collector** gathering every `results.json` into one table (D, error, git
   commit, GROMACS/dynasor versions, seeds).
5. A **disk policy**: NVT footprint ≈ 7.5 GB/point → ~14 points fit in ~110 GB;
   larger matrices need trajectories deleted after analysis (keep tpr/cpt/edr/npz).
6. **Rigorous D errors**: block-average over trajectory blocks or replicas.

---

## Changes from the review

| Review item | Action |
|-------------|--------|
| §3.1 Dynasor cost (blocking) | Fixed: ≤500 q-points, non-overlapping windows, `--window-step` exposed. Measured ~0.8 h+0.8 h. Corrected the review's 7.8e16→7.8e13 exponent. |
| §3.2 stage-8 gates (blocking) | Fixed: F₀ vs N_sel/N_total; relative soft negatives; results.json before raise. |
| §4.1 EM gate | Match "converged to Fmax <". |
| §4.2/4.3 conditioning / NPT | NVT at mean NPT box (user choice); stage 6 conditioning removed; C-rescale NPT equil. |
| §4.4 D observable | Fit H-only + total; fit metadata, residual D error, Yeh–Hummer, independent MDAnalysis MSD cross-check (gmx msd dropped — crashes on this xtc). |
| §4.5 aliasing | Documented as aliasing, not just band-limiting. |
| §4.6 small items | maxwarn 0; NVT ±2 K; insert-count error; seeds recorded; includes→copy; grid-vs-resolution clarified. |
| §5 robustness | -cpi restart + post-prod gate; per-stage config resume; water+selection prefix; full params to tasks; logging in tasks.py; dry-run no mkdir. `sample_raw` kept (~0.1 GB at 500 q). |
| §6 wrong claims | All corrected in §10 (solvate libraries, charmm27, NGLY/CGLY, glygly pdb). |
| §7 series architecture | Water fix done; registry/campaign/collector documented as roadmap (out of scope for first point). |

---

## 11. Solute self-diffusion quick test (1 ns, `--selection "not resname SOL"`)

Run on the **same 1 ns trajectory** (per-stage resume reused stages 1–5; only
Dynasor + analysis re-ran). Selection = the 50 glycine zwitterions (500 atoms);
F₀ = N_sel/N_total = 0.0250 (gate PASS). Dynasor on 500 atoms took ~28 s (vs
4 min 42 s all-atom — cost is linear in atom count). Outputs:
`running/runs/slice1ns/06_compute_sqw/glycine_amber99sb_tip4pew_300K_solute_*.npz`
and `07_analyze_results/results.json` (all-atom analysis preserved in
`07_analyze_results_allatom/`).

| Quantity | cm²/s | Note |
|----------|-------|------|
| D_total (solute atoms, number-weighted) | 1.174e-5 | scattering, 12 q-points |
| D_H (solute hydrogens) | 1.440e-5 | scattering |
| D_total + Yeh–Hummer | 1.342e-5 | corr. +1.68e-6 |
| **Independent solute COM MSD** | **0.746e-5** | Einstein MSD/6, 2nd-half fit |
| COM MSD + Yeh–Hummer | ≈ 0.914e-5 | finite-size corrected |

(Values on the trajectory after the §12.1/12.2 fixes; see §8 for the §12.6
caveat. The scattering values predate the q = 0 fix (§12.7) and may shift
slightly; the COM MSD is unaffected. The COM MSD has noticeable statistical
scatter at 1 ns / 50 molecules — an earlier realisation gave 0.85e-5; both are
order 1e-5.)

COM MSD method (independent of Dynasor): unwrap the solute *atoms* by
accumulating minimum-image displacements, form the mass-weighted centre of mass
of each residue from the unwrapped atoms, then D = slope(⟨|R_com(t)−R_com(0)|²⟩)/6
over the second half. (Computing COM from *wrapped* atoms gives spurious
boundary jumps and a ~10× inflated D — unwrap atoms first.)

### Analysis

- **The COM MSD (≈0.75e-5, finite-size corrected ≈0.91e-5) is the true glycine
  self-diffusion.** It is the right order for glycine in water (accepted
  infinite-dilution ≈1.0–1.1e-5 cm²/s at ~298 K), somewhat reduced by 0.5 M
  crowding and 1 ns statistics. This is the quick-test answer for the solute.
- **The atom-scattering D overestimates the COM value**: D_total +57%, D_H +93%.
  Cause: glycine is flexible — NH₃⁺ rotation, CH₂ librations and backbone motion
  occur on ps timescales and add fast decay to F_incoh(q,t). The single-exponential
  fit over 0.1–30 ps mixes these internal motions with COM diffusion, inflating
  the effective D. D_H is worst because hydrogens carry the fastest internal motion.
- **Why water validated but solute does not:** water is rigid (SETTLE), so its H
  atoms move only by COM translation, libration and whole-molecule rotation.
  Librations decorrelate below 0.1 ps, before the fit window starts. Rotational
  diffusion is slower (ps) and does fall inside the 0.1–30 ps window, but at
  q < 1 Å⁻¹ it carries little weight: with H about 0.6 Å from the COM, about 90%
  or more of the signal is unaffected by rotation (≈ j₀²(qb)). Hence scattering
  D_H (2.332e-5) ≈ water-O MSD (2.360e-5). Glycine's internal motions (NH₃⁺
  rotation, backbone) are larger in amplitude relative to the length scale
  probed and span the fit window, so there is no such separation.
- **Implication for the series:** the default atom-scattering D is a clean *water*
  observable but **not** a clean solute self-diffusion. For solute D, use the COM
  MSD, or fit only the long-time tail of F_incoh (t ≳ 10–20 ps, where internal
  motion has decorrelated) / the q→0 limit. Treat the atom-scattering solute D as
  an internal-motion-contaminated upper bound.
- **Cross-check gap:** the pipeline's MSD cross-check is water-O only, so for a
  solute run it does *not* validate D (it still reports water). The solute COM MSD
  above was computed separately; extending `_msd_cross_check` to solute COM is a
  recommended follow-up (roadmap).
- **Statistics:** 1 ns / 16 windows / 12 q-points (likely 11 real + the q = 0
  bin, §12.7); the COM MSD averages 50
  molecules over 500 ps. The 10 ns run will tighten both. The soft S_coh
  negative-lobe check flags small negatives (non-blocking), as at 1 ns all-atom.

---

## 12. Defects found in the 1 ns slice (audit) and fixes

An audit of the first slice (pressure / energy drift / atom count) found two
code bugs and one likely-benign effect (§12.1–12.5); the slice was re-run after
them. §12.6 was found on the 10 ns run. §12.7–12.9 come from the second review
(`REVIEW.md`); the numbers in §8/§11 predate them.

### 12.1 "Mean NPT box" was the last-frame box (FIXED)
`npt_equilibrate` built the mean box with
`np.array([u.trajectory[i].dimensions[:3] for i in ...])`. MDAnalysis reuses one
`Timestep` buffer, so `dimensions[:3]` is a **view**; every element aliased to the
last frame, and the "mean" equalled the last-frame box (5.3071 nm) instead of the
true 2nd-half mean (≈5.298 nm). Production then ran ≈0.5% too large in volume
((5.3071/5.298)³ − 1 = 0.52%) at **−76 bar** instead of ≈1 bar. **Fix:** `.copy()`
each frame's dimensions. **Validated (partly):** re-run production box 5.2979 nm,
full-run pressure **−0.7 bar**. This re-run still had the §12.6 bug, so its box
came from `npt.cpt` and only happened to match the mean; the fix itself is
correct, but this run did not test it in isolation. The fail-fast `_assert_box`
check now covers it. (The same view-aliasing pattern was checked elsewhere; the
MSD loop is safe.)

### 12.2 `--force` re-run silently reused the old production (FIXED)
The restart branch `if prod.cpt.exists(): mdrun -cpi` fired even for a *complete*
checkpoint, so a forced re-run "continued" the finished old run (old box) instead
of regenerating — pressure/drift/D came back byte-identical. **Fix:** continue
with `-cpi` only when the checkpoint is **incomplete** (frame count < expected);
otherwise clear old `prod.*`/`#prod.*` and run fresh. A `force` flag is passed
from the orchestrator. **Validated:** the next `--force` re-run truly regenerated
production (D shifted, pressure corrected).

### 12.3 Conserved-energy drift — probably benign, cause not established
Drift = 13.8 kJ/mol/ps total = **6.9e-4 kJ/mol/ps/atom**, perfectly linear from
t=0. The repo NVE test uses the *same* `comm-mode Linear / nstcomm 100` but drifts
only ~0.13 kJ/mol/ps.

An earlier version of this section blamed V-rescale for "injecting random COM
momentum" that COM removal then dissipates. That mechanism is wrong: V-rescale
multiplies every velocity in the coupling group by the same factor λ, so total
momentum is multiplied by λ and zero stays zero. The cause of the difference
from the NVE test is therefore open.

Why it is still probably harmless: 6.9e-4 kJ/mol/ps per atom is about 7× below
GROMACS's default `verlet-buffer-tolerance` (0.005 kJ/mol/ps per atom, the
pair-list error GROMACS itself accepts); temperature is stable (300.31 K); and the
drift is unchanged at the correct box. To settle it, run a short NVE continuation
from the production state and/or a short NVT with `comm-mode = None`, and compare
drifts. Until then, do not claim `comm-mode = None` would remove it.

### 12.4 Atom count
Actual **19,972** (500 solute + 4868 waters × 4); "~20,700" was an unmeasured doc
estimate. Corrected in §3.

### 12.5 Resume caveat
Per-stage caching keys on config **params**, not upstream **results**. After a
code change that alters a cached stage's output (e.g. the box fix), re-run with
`--force` (or `tb unrun <stage> --force`); a plain resume would reuse the stale
cached result. Standard for result-caching workflows, but stated explicitly.

### 12.6 Checkpoint box overrode the scaled box (FIXED — caught on the 10 ns run)
The first full 10 ns run came out at **−205 bar**: although `scaled.gro` was
correctly at the mean box (5.30129 nm), the re-equilibration
`grompp -c scaled.gro -t npt.cpt` took the **box from the checkpoint** (the NPT
last frame, 5.31428 nm), overriding the gro. GROMACS continuation (`-t`) supplies
the box, so the affine scaling was undone. The 1 ns slice had passed only because
its last frame happened to ≈ mean. **Fix:** drop `-t npt.cpt` from the
re-equilibration grompp; `scaled.gro` carries positions, velocities and the mean
box (`gen_vel=no` reads the gro velocities). **Validated:** re-equilibration and
production tpr now at 5.30129 nm; the 10 ns production was re-run at the correct
box (equilibration reused). Lesson: never pass a checkpoint whose box differs
from the intended scaled box; verify the production box, not just the gro.

### 12.7 The q = 0 bin could enter the D fit (FIXED — effect on old results not yet measured)
dynasor's `get_spherical_qpoints` keeps the Γ point (`q_min = 0`, `>=`), and
`get_spherically_averaged_sample_binned` centres the first bin on min|q| = 0. The
centre is computed as `0.5 * (edges[0] + edges[1])`, which rounds to a tiny
positive value (~1e-17) for about 60% of realistic q_max values (checked against
the 52.98 Å lattice). It then passes the old `q > 0` filter. F_s(q = 0, t) is
constant, so its fitted Γ is 0, and the bin adds a fake (0, 0) point to a linear
fit whose intercept is otherwise free. The reported "12 q-points" (only 11 real
bins lie below 1 Å⁻¹) indicates this happened in the 1 ns slice.
**Fix:** `_fit_D` and the repo's `fit_diffusion_coefficient` require
q > `Q_ZERO_TOL` = 1e-6 Å⁻¹ (real q starts at 2π/L ≈ 0.12 Å⁻¹); the q-range gate
ignores the bin too; `results.json` records `q_min_fit_per_angstrom`.
**To measure the effect on existing results:** `python running/refit_d.py <run dir>`
(uses the Γ tables already in `results.json`). Expect 11 instead of 12 points.

### 12.8 Production could continue a checkpoint from other inputs (FIXED)
Production resumed with `-cpi` whenever `prod.cpt` was incomplete, without
checking what it had been made from. Two consequences:
- `--prod-ns 1` then `--prod-ns 10` in the same run-dir: the 1 ns checkpoint
  counted as "incomplete", mdrun continued the old 1 ns `prod.tpr`, and the
  frame-count gate failed.
- An interrupted production followed by a re-run with a new `--seed`, `--nmol`
  or `--box-nm` (stages 1–4 regenerated) would have silently continued the
  **old** system's trajectory and passed every gate.

**Fix:** a fresh production writes `prod_inputs.json` before mdrun: production
params (incl. seed), mean box, and SHA-256 of `npt.gro` and `topol.top`. `-cpi` is
used only if that file matches the current inputs and the run is incomplete;
otherwise production starts fresh. Productions started before this fix have no
`prod_inputs.json`, so an interrupted one of them restarts from scratch (logged),
which is safe.

### 12.9 Thermostat/barostat noise was not seeded (FIXED)
`ld-seed` was never set, so GROMACS drew a random seed for the V-rescale and
C-rescale noise in every run; `cfg.seed` reached only `insert-molecules` and
`gen_seed`. Consistent with this, the mean NPT box differed between the 1 ns
slice (≈5.298 nm) and the 10 ns run (5.30129 nm) despite the same seed.
**Fix:** every MD stage sets `ld-seed = seed + k` (§4), and `seed` is now in
`STAGE_PARAMS` for `npt_equilibrate` and `production_md` too. That is needed for
TaskBlaster, whose tasks receive only their `STAGE_PARAMS` keys. Without it, a
state point with a non-default seed would have run NPT and production with the
default seed.
**Side effect:** `manifest.json` files and TaskBlaster task inputs created before
this change record no seed for those two stages. A plain-Python resume of an old
run-dir therefore re-runs from stage 4; registered TaskBlaster tasks from stage 4
on show as conflicts. Use a fresh run-dir / tree for runs with the fixed code.

### 12.10 NPT convergence restored; opt-in bitwise reproducibility (2026-12-05)

**NPT length.** Independent edits had reverted NPT to 200 ps (no drift gate).
Two same-seed 1 ns confirmations then gave mean boxes 5.2966 / 5.2986 nm and
pressures **+32 / +9.5 bar** (the earlier 10 ns gave −47 bar): 200 ps does not
converge the box, so the mean box — and the production pressure — varies by
tens of bar between realizations. **Restored:** NPT = 1 ns plus the hard
box-drift gate (|dL/dt| < 0.01 nm/ns over the 2nd half), so a drifting box is
rejected before production and the mean box is reliable (~1 bar).

**Bitwise reproducibility — measured.** `ld-seed` (§12.9) is honored but only
makes runs reproducible *in distribution*. Direct tests (two NPT from the same
NVT state, same `ld-seed`):
- ntomp 4: mean boxes differ ~0.002 nm (chaotic).
- ntomp 1, **no** `-reprod`: still not bitwise — frame 0 identical, then chaotic
  divergence (mean boxes differ ~0.003 nm). Source: mdrun's run-to-run tuning
  (dynamic load balancing, PME tuning, nstlist tuning), not the seed.
- ntomp 1 **with** `mdrun -reprod`: **bitwise identical** (same xtc MD5).

**Flag added:** `RunConfig.reproducible` / `--reproducible` appends `-reprod` to
every `mdrun`, keeping the configured `-ntmpi 1 -ntomp N`. **`-ntomp 1` is not
used**: `-reprod` already disables the run-to-run tuning, and GROMACS's guarantee
is identical output for the same binary, hardware, rank/thread count and inputs
— single-threading adds nothing to that guarantee and costs ~10× in speed.
`reproducible` is in `STAGE_PARAMS` for the MD stages (it changes the trajectory
bits), so toggling it re-runs MD; it flows through TaskBlaster per-stage params.
For bitwise-reproducible benchmarks use `--reproducible` with a fixed `--ntomp`.


