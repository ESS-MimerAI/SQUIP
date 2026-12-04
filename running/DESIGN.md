# SQUIP Benchmark Run Protocol — Design Document

**Scope:** first point of the initial benchmark series — zwitterionic glycine,
AMBER99SB-ILDN (local `amber99sb-ildn.ff` with the custom `ZGLY` residue),
TIP4P-Ew water, 300 K — from starting PDB to `S(q,ω)` and the diffusion
coefficient `D`.

**Contract:** inputs = (temperature, water model, force field, peptide);
outputs = `S(q,ω)` / `F(q,t)` arrays (`.npz`) and `D` (in `results.json`).

**Revision:** this version incorporates the review in `DESIGN_ANALYSIS_CC.md`.
The two blocking problems it found (Dynasor cost, stage-8 gates) and the
correctness/robustness items are fixed; production is now **NVT at the mean NPT
box** (user decision). See [Changes from the review](#changes-from-the-review).

---

## 1. Files

| File | Role |
|------|------|
| `pipeline.py` | Single source of truth: 7 stage functions + plain-Python CLI with per-stage resume, disk guards, checkpoint restart. |
| `tasks.py` | TaskBlaster task functions — thin wrappers; each receives only the params its output depends on. Threads / disk budget come from `SQUIP_NTOMP` / `SQUIP_DISK_BUDGET_GB`. |
| `workflow.py` | TaskBlaster series definition: `STATE_POINTS` × `ANALYSES`, workflows `SQUIPSimulation` (5 tasks) and `SQUIPAnalysis` (2 tasks). |
| `collect_results.py` | Gathers every `results.json` under `runs/` and `tree/` into one table / CSV. |
| `tb.sh` | Runs the `tb` CLI with this directory on `PYTHONPATH` (flat layout). |
| `constraints.txt` | pip constraint pinning `dynasor==2.4`. |
| `.gitignore` | Keeps `runs/`, `tree/`, `.taskblaster/`, `__pycache__/` out of git. |
| `DESIGN.md` | This document. |
| `DESIGN_ANALYSIS_CC.md` | The external review (kept for reference). |

The validated analysis code in `scripts/sqw/` is **imported, not duplicated**.
No repository file outside `running/` was modified.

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
| NPT equilibration | 200 ps, **C-rescale** barostat | C-rescale is robust right after NVT (Parrinello–Rahman rings); mean box taken over the 2nd half. |
| Dynasor window | 60 ps = 600 frames | Characteristic resolution ~2π/W ≈ 0.069 meV; **grid spacing** π/(W·dt) ≈ 0.034 meV (both stated; they are different quantities). |
| Dynasor window step | **= window_size (non-overlapping)** | ~166 windows. The incoherent kernel is O(windows×lags×atoms×q); overlapping windows multiply its cost. Exposed as `--window-step`. |
| q-points | q_max 2.5 Å⁻¹, **≤ 500 points**, 30 bins | ~17 points/bin. Cost is linear in q-points; 5000 was the dominant cost. Exposed as `--max-q-points`. |
| mdrun | `-ntmpi 1 -ntomp 12`, seed 20261203 | User thread choice; seed recorded for reproducibility. |
| Disk budget | 40 GB | NVT writes one trajectory: ≈ 7.45 GB (no 4× conditioning peak). |

### Dynasor cost (measured, not estimated)

The incoherent part is recomputed inside `calc_corr` for **every (window, lag)
pair** (`dynasor/correlation_functions.py`), so its cost is
`windows × lags × atoms × q-points`; the coherent part is `frames × atoms × q`.
Micro-benchmark of the `calc_rho_q` kernel at 15,680 atoms (under load ≈ 27):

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
load), plus ~1.6 h Dynasor. EM + equilibration ≈ 15–25 min.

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
except the ions step (`-maxwarn 1`).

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
200 ps, **C-rescale** τ_p 1.0, 1 bar, from NVT checkpoint. **Gate (soft):** mean
density (2nd half) 950–1060 kg/m³. Computes the **mean box over the 2nd half** of
the NPT trajectory → `mean_box_nm`.

### Stage 5 — `production_md` (NVT, disk-guarded, restartable)
Disk preflight (raw must fit budget + free + 5 GB margin). Scale the final NPT
frame **affinely to the mean box**, brief 20 ps NVT re-equil, then **NVT
production** (`pcoupl = no`, V-rescale τ_T 0.5, `gen_vel no`). The re-equil
grompp uses `-c scaled.gro` **without `-t`** (a checkpoint box would override the
scaled box — bug §12.6); the gro carries positions, velocities and the mean box.
**Fail-fast box check:** immediately after the production grompp, assert
`prod.tpr` box == `mean_box_nm` (atol 1e-3 nm) *before* mdrun, so a wrong box is
caught in seconds, not after hours.
**Restart:** continue with `mdrun -cpi` only if `prod.cpt` is **incomplete**
(frame count < expected); a complete checkpoint triggers a fresh run (§12.2).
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
model and a selection tag so variants never collide.

### Stage 7 — `analyze_results`
1. `validate_sqw` report + checks:
   - **hard:** `F_incoh(q,0)` matches `N_selected/N_total` (±5% rel) — *not* ≈ 1
     (it is 0.756 for TIP4P-Ew, 1.0 for 3-site, lower for 5-site); q-range covers
     QENS (min < 0.3, max > 2.0 Å⁻¹).
   - **soft:** S_coh/S_incoh mostly non-negative (`min > −0.01×max` per bin).
     S(q,ω) is the FFT of a truncated, noisy F(q,t), so negative lobes are
     expected (repo STEP3.md allows them; the planted-truth output itself has
     minima −2.25/−0.94). Recorded, not fatal.
2. Γ(q) from single-exponential fits of F_incoh(q,t) over 0.1–30 ps, for **both**
   the number-weighted total and **H-only** (`Fqt_incoh_H`).
3. D from Γ = ħ D q² (0 < q < 1 Å⁻¹), **q never divided by 2π** (the historical
   (2π)² bug; planted-truth positive controls guard it). D error from the polyfit
   covariance (fit scatter only — *not* a full statistical block error).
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
  down. `--force` re-runs everything.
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
  production continues from `prod.cpt`; after an upstream change delete
  `prod.*` in that directory by hand first.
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
- `--dry-run`: NVT, 7 stages, 7.45 GB single trajectory.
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
pressure **−0.7 bar** (≈ 1 bar within the ±159 bar noise). These are the
**post-fix** numbers (see §12 — the first slice ran at a wrong box, −76 bar).

Diffusion coefficients (1 ns slice, water-dominated observable, correct box):

| Quantity | Value (cm²/s) |
|----------|---------------|
| D_total (number-weighted) | 2.269e-5 |
| D_H (hydrogen only) | 2.332e-5 |
| D_total + Yeh–Hummer | 2.437e-5 (corr. +1.68e-6) |
| **Independent MSD (water O)** | **2.360e-5** |

All consistent at ~2.3–2.4e-5 cm²/s, the expected TIP4P-Ew water self-diffusion
at 300 K — the scattering route is independently validated. 12 q-points enter the
q < 1 Å⁻¹ fit; F₀ = 0.756 matches N_sel/N_total; hard gates pass. (The soft
S_coh negative-lobe check still flags small negatives at 1 ns — non-blocking.)

**Not done:** the full 10 ns production run. Launch when ready
(`python running/pipeline.py`, default 10 ns).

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

(Post-fix values on the correct-box trajectory, §12. The COM MSD has noticeable
statistical scatter at 1 ns / 50 molecules — an earlier realisation gave 0.85e-5;
both are order 1e-5.)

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
- **Why water validated but solute does not:** water is rigid (h-bond constraints);
  its librations decorrelate below 0.1 ps, so the 0.1–30 ps window captures pure
  COM diffusion — scattering D_H (2.35e-5) ≈ water-O MSD (2.39e-5). The flexible
  solute has no such separation of timescales within the fit window.
- **Implication for the series:** the default atom-scattering D is a clean *water*
  observable but **not** a clean solute self-diffusion. For solute D, use the COM
  MSD, or fit only the long-time tail of F_incoh (t ≳ 10–20 ps, where internal
  motion has decorrelated) / the q→0 limit. Treat the atom-scattering solute D as
  an internal-motion-contaminated upper bound.
- **Cross-check gap:** the pipeline's MSD cross-check is water-O only, so for a
  solute run it does *not* validate D (it still reports water). The solute COM MSD
  above was computed separately; extending `_msd_cross_check` to solute COM is a
  recommended follow-up (roadmap).
- **Statistics:** 1 ns / 16 windows / 12 q-points; the COM MSD averages 50
  molecules over 500 ps. The 10 ns run will tighten both. The soft S_coh
  negative-lobe check flags small negatives (non-blocking), as at 1 ns all-atom.

---

## 12. Defects found in the 1 ns slice (audit) and fixes

An audit of the first slice (pressure / energy drift / atom count) found two
code bugs and one benign effect. All resolved; the slice was re-run and the
numbers in §8/§11 are post-fix.

### 12.1 "Mean NPT box" was the last-frame box (FIXED)
`npt_equilibrate` built the mean box with
`np.array([u.trajectory[i].dimensions[:3] for i in ...])`. MDAnalysis reuses one
`Timestep` buffer, so `dimensions[:3]` is a **view**; every element aliased to the
last frame, and the "mean" equalled the last-frame box (5.3071 nm) instead of the
true 2nd-half mean (≈5.298 nm). Production then ran +0.43% too large in volume at
**−76 bar** instead of ≈1 bar. **Fix:** `.copy()` each frame's dimensions.
**Validated:** re-run production box 5.2979 nm, full-run pressure **−0.7 bar**.
(The same view-aliasing pattern was checked elsewhere; the MSD loop is safe.)

### 12.2 `--force` re-run silently reused the old production (FIXED)
The restart branch `if prod.cpt.exists(): mdrun -cpi` fired even for a *complete*
checkpoint, so a forced re-run "continued" the finished old run (old box) instead
of regenerating — pressure/drift/D came back byte-identical. **Fix:** continue
with `-cpi` only when the checkpoint is **incomplete** (frame count < expected);
otherwise clear old `prod.*`/`#prod.*` and run fresh. A `force` flag is passed
from the orchestrator. **Validated:** the next `--force` re-run truly regenerated
production (D shifted, pressure corrected).

### 12.3 Conserved-energy drift — benign, not a defect
Drift = 13.8 kJ/mol/ps total = **6.9e-4 kJ/mol/ps/atom**, perfectly linear from
t=0. The repo NVE test uses the *same* `comm-mode Linear / nstcomm 100` but drifts
only ~0.13 kJ/mol/ps. The difference is the thermostat: V-rescale continuously
injects random COM momentum, which Linear COM removal dissipates every 0.2 ps
(theoretical max (3/2)kT/0.2 ps ≈ 18.7 kJ/mol/ps; observed 13.8 with τ_T=0.5 ps).
The thermostat replenishes it → steady conserved-energy drift. Temperature is
stable (300.31 K) and the drift is unchanged at the correct box, so this is
**bookkeeping, not integration heating**. `comm-mode = None` would remove it if a
strictly conserved quantity is desired (COM removal is standard for diffusion).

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


