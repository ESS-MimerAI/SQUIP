# Review of `running/DESIGN.md` and the `running/` scripts

**Reviewed:** `DESIGN.md`, `pipeline.py`, `tasks.py`, `workflow.py`, `tb.sh`, `constraints.txt`.

**Checked against:** the repo helpers in `scripts/sqw/`, the repo MDPs in `inputs/mdp/`, and the dynasor 2.4 source from PyPI.

**Status (follow-up):** steps 1–3 of section 5 are done in the code and in
DESIGN.md (§12.7–12.9 there), not yet run. The scripts were also updated
independently after this review: TaskBlaster tasks now receive per-stage
parameter subsets, which resolves the TaskBlaster bullet in 4.5. Items 4.4, the
rest of 4.5, and step 4 of section 5 are still open.

**Not done:** nothing was re-run. `running/runs/` is not in this checkout, so the measured numbers in DESIGN.md (timings, D values, pressures) could not be reproduced. They are checked only for internal consistency.

---

## 1. Scope

The scope is right for a first benchmark point: one fixed system (glycine zwitterion, AMBER99SB-ILDN, TIP4P-Ew, 300 K) taken from PDB to S(q,ω) and D, with the series machinery left on the roadmap. Two caveats:

- **The "Contract" line promises more than the code delivers.** It says the inputs are (temperature, water model, force field, peptide), but only temperature and the water model can change. Any other molecule or force field raises `NotImplementedError` (§9.8 admits this).
- **The document has grown into three things at once:** a design spec (§1–7, 9–10), a lab notebook (§8, §11), and a defect log (§12 plus the "Changes from the review" table). That mix is why it now contradicts itself in places (section 3 below). Suggestion: split it into `DESIGN.md` (stable design) and `RESULTS.md` / `CHANGELOG.md` (measurements and fixes).

---

## 2. Claims verified as correct

- **Dynasor cost model.** In `dynasor/correlation_functions.py`, `calc_corr` calls `calc_rho_q(xi - x0, q_points)` for every (window, lag) pair, so the incoherent cost really is windows × lags × atoms × q. The correction of the review's estimate (7.8e13, not 7.8e16) is right.
- **F₀ normalisation.** Dynasor divides by `traj.n_atoms`, which in `GROMACSTrajectory` is the whole universe, virtual M sites included. So F₀ = 15104 / 19972 = 0.756.
- **Numbers that check out:**
  - Nyquist frequency 20.7 meV at 100 fs.
  - Frequency grid spacing π/(N·dt), as in dynasor's `psd_from_acf` (even extension, no window function).
  - An 80 meV mode aliases to about 3 meV.
  - About 166 non-overlapping windows over 100,001 frames.
  - 19,972 atoms = 500 solute + 4 × 4868 water.
  - Hydrogen is 66% and water 97% of the selected (non-virtual) atoms.
  - Yeh–Hummer correction +1.68e-6 cm²/s at L = 5.3 nm and η = 0.7 mPa·s.
  - The +57% and +93% ratios in §11.
  - 2.4–4.1 h of MD at 58–101 ns/day.
- **Gate and fix details:**
  - The EM success string `"converged to Fmax <"` does not match either failure message.
  - `grompp -t cpt` takes the box from the checkpoint (§12.6).
  - `.copy()` is needed for MDAnalysis `dimensions` (§12.1).
  - `-water select` with the index parsed from `watermodels.dat` is needed because GROMACS 2024 has no `tip4pew` value for `-water`.
- **Stated literature magnitudes** for water D (TIP4P-Ew) and glycine D at infinite dilution are in the right range.

---

## 3. Incorrect or inconsistent claims in DESIGN.md

1. **The 10 ns run status contradicts itself.** §8 says the full 10 ns production is "Not done". §12.6 says it was run, caught the −205 bar bug, and was re-run at the correct box. No 10 ns results are reported anywhere.

2. **Stale numbers that disagree with the measured ones:**
   - "≈ 7.45 GB" (§3 Disk budget row; §8 dry-run line) is the old 20,700-atom estimate. §3's own arithmetic gives 7.2 GB, and that is what `--dry-run` prints with the default 19,972 atoms.
   - "~1.6 h Dynasor" (§3 Compute estimate) contradicts the measured ≈ 47 min (§8).
   - The micro-benchmark's "15,680 atoms" is 0.756 × 20,740, again the old atom count. The real system has 15,104 non-virtual atoms.
   - §11 quotes "scattering D_H (2.35e-5) ≈ water-O MSD (2.39e-5)", but the post-fix §8 table gives 2.332e-5 and 2.360e-5.
   - §12.1 says "+0.43% too large in volume", but (5.3071 / 5.298)³ − 1 = 0.52%.

3. **The §12.3 explanation of the energy drift is wrong.** V-rescale scales every velocity in the coupling group by the same factor λ. Total momentum is multiplied by λ, so zero total momentum stays zero, and the thermostat cannot "inject random COM momentum". The conclusion that the drift is benign is still plausible: 6.9e-4 kJ/mol/ps per atom is about 7× below GROMACS's default `verlet-buffer-tolerance` (0.005 kJ/mol/ps per atom). But the mechanism needs testing, not asserting, and so does "comm-mode = None would remove it". For example, run a short NVE continuation from the production state, or compare runs with and without COM removal.

4. **§11's reason why water validates is oversimplified.** Water hydrogens do not only librate (under 0.1 ps); they also rotate diffusively on a ps timescale, which falls inside the 0.1–30 ps fit window. The effect on D is small at q < 1 Å⁻¹ only because, with the H about 0.6 Å from the water's centre of mass, about 90% or more of the signal there is not affected by rotation (≈ j₀²(qb)). The good agreement between D_H and the MSD supports this, but the stated reason should be corrected.

5. **"Variants never collide" (Stage 6) isn't true.** `RunConfig.prefix` gives every non-default selection other than `not resname SOL` the same `_sel` tag, so two custom selections overwrite each other's npz files. `results.json` and `manifest.json` are overwritten whatever the selection. §11 notes that the all-atom results had to be moved by hand to `07_analyze_results_allatom/`.

6. **"Seed recorded for reproducibility" is overstated.** The seed reaches only `insert-molecules` and `gen_seed`. `ld-seed` is never set, so the V-rescale and C-rescale random terms get a new random seed on every run. That fits the mean NPT box changing from 5.298 nm (1 ns slice) to 5.30129 nm (10 ns run) despite the same seed and configuration.

7. **§12.1's "validated" result was confounded.** It was measured before the §12.6 fix, so the slice's production box came from `npt.cpt` (the last NPT frame) and only happened to be close to the mean. §12.6 concedes this, but §8 still presents the slice as running "at the correct box".

8. **Files listed in §1 are missing.** `.gitignore` and `DESIGN_ANALYSIS_CC.md` are not in this checkout, and the whole `running/` folder is untracked in git. If it is committed without the `.gitignore`, `runs/` (gigabytes of trajectories) would go in too.

---

## 4. Script bugs, most important first

### 4.1 The q≈0 bin probably enters the D fit — `pipeline.py`, `_fit_D`

```python
valid = np.isfinite(q) & np.isfinite(g) & (q > 0) & (q < q_max_fit)
```

How it happens:

- `get_spherical_qpoints` uses `q_min = 0.0` and keeps points with `|q| >= q_min`, so the Γ point (q = 0) is included and never pruned.
- `_get_bin_average` places the first bin centre at `min|q| = 0`, computed as `0.5 * (edges[0] + edges[1])`. Floating-point rounding makes that centre a tiny positive number (about 1e-17) for about 60% of realistic q_max values (checked by sweeping the q_max values of the actual 52.98 Å lattice). It then passes `q > 0`.
- F_s(q = 0, t) is constant, so the single-exponential fit returns Γ ≈ 0. That adds a fake (q² ≈ 0, Γ = 0) point to a linear fit whose intercept is otherwise free, pulling the line towards the origin and biasing the slope.

Evidence: with bin spacing q_max / 29 ≈ 0.086 Å⁻¹, bins 1–11 lie below 1 Å⁻¹, which gives 11 fit points. DESIGN.md reports **12** for both the all-atom and the solute runs, which points to the q = 0 bin being included.

To confirm: check `q_per_angstrom[0]` and `gamma_total_meV[0]` in `results.json`. A value near 1e-17 with Γ ≈ 0 confirms it.

Fix: require `q > 0.5 * 2π/L` (or `q > 1e-6`). The repo's `scripts/sqw/extract_linewidths.py::fit_diffusion_coefficient` uses the same filter and needs the same fix.

### 4.2 A restarted production can continue a stale or mismatched run — `pipeline.py`, `production_md` and `run_all`

`run_all` passes `force=True` to `production_md` only for an explicit `--force`. When the stage re-runs because its own parameters changed or an upstream stage re-ran, it gets `force=False`. Any existing `prod.cpt` with fewer frames than now expected is then treated as "incomplete" and continued with `mdrun -cpi`, using the **old** `prod.tpr`.

- `--prod-ns 1` and then `--prod-ns 10` in the same run directory: the 1 ns checkpoint is "incomplete" against 100,001 expected frames. `mdrun -cpi` continues a run that has already finished, and the frame-count gate fails. That contradicts §6, which says changing `--prod-ns` re-runs from the affected stage.
- Worse: an interrupted production followed by a re-run with a new `--seed`, `--nmol` or `--box-nm` regenerates stages 1–4 and then **silently continues the old system's trajectory**. The gate passes, because frame count and temperature are both fine.

Fix: only resume with `-cpi` when stages 1–4 were cached in this invocation and the production parameters match. Write those parameters to the stage directory before `mdrun` starts, and compare them on restart.

### 4.3 Thermostat and barostat noise is not seeded — `_nvt_mdp`, `_npt_mdp`, `_prod_mdp`

Add `ld-seed = {seed}` to all three. Multi-threaded `mdrun` is still not guaranteed to be bitwise reproducible, but this makes runs repeatable in distribution and makes the recorded seed meaningful.

### 4.4 The validation checks are fragile when a q-bin is empty — `analyze_results`

Dynasor sets empty q-bins to NaN.

- `np.allclose(Fqt_incoh[:, 0], f0_expected, rtol=0.05)` returns `False` if any row is NaN, so an empty bin would fail the **hard** F₀ gate.
- `rel_neg` uses `np.nanmax` / `np.nanmin` per row. An all-NaN row yields NaN, and the comparison is `False`, so the soft checks always fail.

This doesn't happen at the current settings (every bin is populated), but it could with a smaller `--max-q-points` or more `--num-q-bins`. Mask NaN rows before checking.

Related: the `min(q) < 0.3` half of the q-range gate always passes because of the q = 0 bin (see 4.1).

### 4.5 Minor

- `RunConfig.keep_intermediates` is never used.
- The `msd_check` field comment still says "gmx msd" (the cross-check now uses MDAnalysis).
- `estimate_footprint` returns `(raw, raw)`, a leftover from the conditioning-copy design.
- In TaskBlaster mode, the full `params` dict goes to every task, so changing `ntomp` changes the inputs of all 7 tasks, including the MD. The invalidation rules in DESIGN.md §6 hold only for the plain-Python runner. State this, or pass each task only the parameters it depends on.
- Yeh–Hummer uses an assumed pure-water η (0.7 mPa·s) for a ~0.5 M glycine solution. Cite a source for the TIP4P-Ew value, and note that the solution viscosity is somewhat higher. `D_H` gets no Yeh–Hummer correction (only `D_total` does).
- DESIGN.md §6 hard-codes `cd /home/piotr/projects/SQUIP`, a machine-specific path.

### 4.6 Files with no issues found

`tasks.py`, `workflow.py`, `tb.sh` and `constraints.txt` look correct. Their function signatures and keyword arguments match `pipeline.py` and the `scripts/sqw/` helpers, and the `Fqt_incoh_H` lookup works because dynasor's `Sample` stores each correlation function as an attribute.

---

## 5. Suggested next steps

1. Fix 4.1 in both `pipeline.py` and `scripts/sqw/extract_linewidths.py`. Then re-fit the existing 1 ns `results.json` data to measure how much D changes.
2. Fix 4.2 and 4.3 before launching the next full 10 ns run.
3. Update DESIGN.md: 10 ns status, stale numbers, §12.3 mechanism, §11 water argument, selection-collision claim, reproducibility wording.
4. Restore `.gitignore` before committing `running/`.
