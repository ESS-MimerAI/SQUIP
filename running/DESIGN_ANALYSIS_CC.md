# Review of `running/` — design analysis

Reviewed: `DESIGN.md`, `pipeline.py`, `tasks.py`, `workflow.py`, `tb.sh`,
`constraints.txt`, plus the imported `scripts/sqw/*` and the dynasor 2.4 source.
Date: 2026-12-03.

## 1. Verdict

The structure is sound: one module of stage functions, two thin orchestrators,
generated MDP files, validated analysis code imported rather than copied.
Stages 1–7 run end to end.

**As configured, the default run cannot finish.** Two problems block it, and
both only appear after the 10 ns of MD has been spent:

1. The Dynasor stage would take days, not minutes (§3.1).
2. The stage-8 validation gates fail deterministically on a correct result (§3.2).

Extension to other temperatures is nearly free. Other water models and other
peptides need real work, and two of the "already works" claims in `DESIGN.md` §9
are wrong (§6).

## 2. How this was checked

`DESIGN.md` states that no GROMACS run had been done. I ran the actual
`pipeline.py` on a miniature system in a scratch directory (nothing in the repo
was modified):

```
python running/pipeline.py --box-nm 2.6 --nmol 6 --prod-ns 0.05 --window-ps 5 \
    --ntomp 4 --max-q-points 300 --num-q-bins 15 --run-dir <scratch>/smoke
```

6 glycine + 558 TIP4P-Ew, 2,292 atoms, 50 ps production, 2 min 19 s wall.
Stages 1–7 completed; stage 8 raised. I then re-ran the analysis by hand on that
trajectory, benchmarked the Dynasor kernel at production sizes, and tested the
§9 extension claims directly with `gmx`.

Limits of this evidence: the box is 2.6 nm, not 5.4 nm, and the trajectory is
50 ps. The machine was at load ≈ 27 on 24 cores throughout, so timings are
pessimistic by a small factor. No 5.4 nm run was done.

## 3. Blocking problems

### 3.1 Dynasor cost is underestimated by about three orders of magnitude

`DESIGN.md` §3: "Dynasor stage: minutes (100k frames × 5000 q-points)".

In dynasor 2.4 the incoherent part is computed inside `calc_corr` as
`calc_rho_q(xi - x0, q_points)` for every (window, time lag) pair. Its cost is
therefore

```
windows × lags × atoms × q-points
= 1657 × 601 × 15,680 × ~5000 ≈ 7.8e13 terms
```

Measured kernel rate at exactly this size (15,680 atoms × 5000 q):
2.1e8 terms/s with 12 numba threads, 9.2e7 with 4.

| Part | Terms | Time at 2.1e8 terms/s |
|------|-------|-----------------------|
| Incoherent, as configured | 7.8e13 | ≈ 4 days |
| Coherent (once per frame) | 7.8e12 | ≈ 10 hours |

An idle machine might be several times faster; that does not change the
conclusion. (Corrected 2026-12-04: the first version of this review gave 7.8e16
terms and "12 years", an arithmetic error of 1000×.) The smoke run is consistent with this model (2.6e9 terms in ≈ 16 s).

The planted-truth gate did not catch this because it uses a tiny system.

What makes it feasible:

| Change | Effect |
|--------|--------|
| `window_step = window_size` (166 windows instead of 1657) | 10× on incoherent |
| ~500 q-points instead of 5000 | 10× on both parts |
| Both together | incoherent ≈ 1 h, coherent ≈ 1 h |
| Incoherent on a random subset of atoms (e.g. 2,000 H) | a further ~8× |

Recommendation: call Dynasor twice. Use many windows for the coherent part,
where an extra window costs almost nothing, and few windows and few q-points for
the incoherent part. Expose `window_step` in `RunConfig` (it is hard-coded to
`window_size // 10`). Re-run the planted-truth gate with whatever parameters are
chosen, and time a 1 ns slice before committing to 10 ns.

### 3.2 Stage-8 hard gates reject a correct result

Smoke-run output:

```
Check sqw_coh_non_negative: FAIL      (min S_coh   = -4.57)
Check sqw_incoh_non_negative: FAIL    (min S_incoh = -0.74)
Check f_incoh_t0_near_1: FAIL         (F_incoh(q,0) = 0.7565 for every q)
RuntimeError: S(q,w) validation failed
```

- **`f_incoh_t0_near_1`** — dynasor normalises by `traj.n_atoms`, and
  `GROMACSTrajectory.n_atoms` is the full universe including the TIP4P virtual
  sites that `build_element_groups` excludes. So F_incoh(q,0) = N_selected / N_total.
  For the production system that is 15,680 / 20,740 = 0.756, outside the ±0.1
  tolerance. With `--selection "not resname SOL"` it would be ≈ 0.024.
  This fails for every 4- or 5-site water model and for every selection.
  Fix: compare against `sum(particle_counts) / n_atoms`, or normalise first.
- **Non-negativity at −1e-6** — S(q,ω) here is the Fourier transform of a
  truncated, noisy F(q,t), not a periodogram, so negative lobes are expected.
  The repo's own planted-truth output (`tests/test_output/test_sqw_arrays.npz`)
  has minima of −2.25 and −0.94, and `docs/guide/STEP3.md` says small negatives
  are acceptable. Fix: make the tolerance relative, e.g. `min > -0.01 × max`
  per q-bin, or demote it to a warning.

With the gates bypassed, the same smoke trajectory gives D = 2.1e-5 cm²/s, which
is the right magnitude for TIP4P-Ew. The Dynasor → Γ(q) → D chain itself works
on real GROMACS output.

Because the gate raises before `results.json` is written, a failed check
currently discards D entirely. Checks should be recorded in `results.json` and
the stage should fail afterwards.

## 4. Correctness

### 4.1 The energy-minimisation gate does not test what it claims

The gate looks for the substring `"Steepest Descents converged"`. GROMACS prints
two different messages (both strings confirmed in `libgromacs.so`):

```
Steepest Descents converged to Fmax < 1000 in N steps          ← success
Steepest Descents converged to machine precision in N steps,   ← failure
but did not reach the requested Fmax < 1000.
```

Both contain the substring, so the failure case passes. Match
`converged to Fmax <` instead.

### 4.2 Trajectory conditioning makes the result worse, not better

Dynasor evaluates exp(i q·r) on q-points commensurate with the cell. For such q
the result is unchanged by shifting any atom by a box vector. Making molecules
whole, wrapping by molecule and `-ur compact` therefore do nothing for Dynasor.
What stage 6 does change:

- `trjconv -center` with group System shifts every atom by the centre of the
  bounding box of all atoms, and that box moves from frame to frame. Measured in
  the smoke run: a rigid shift with frame-to-frame standard deviation
  0.20–0.27 Å per axis. A time-dependent rigid shift multiplies F(q,t>0) by a
  spurious factor.
- `-box` relabels the cell and re-wraps by the first-frame box length instead of
  the instantaneous one.

Dynasor on raw `prod.xtc` against `prod_nvt_fixed.xtc`, same smoke trajectory:

| q (Å⁻¹) | F_incoh(0.1 ps)/F(0) raw | fixed | Γ raw (meV) | Γ fixed (meV) |
|---------|--------------------------|-------|-------------|---------------|
| 0.36 | 0.993 | 0.989 | 0.0225 | 0.0232 |
| 0.89 | 0.963 | 0.945 | 0.114 | 0.120 |
| 1.60 | 0.879 | 0.823 | 0.380 | 0.430 |
| 2.49 | 0.746 | 0.646 | 1.050 | 1.265 |

D from q < 1 Å⁻¹: 2.13e-5 (raw) against 2.24e-5 cm²/s (fixed), a 5 % shift.
Minimum S_incoh went from −0.13 to −6.4.

The small box exaggerates both effects. My estimate is that in the 5.4 nm box
the centring jitter drops to roughly 0.05 Å and the effect to about 1 % at
q = 2.5 Å⁻¹, but that is an estimate, not a measurement. Either way the stage
costs 3× the trajectory in disk and I/O and buys nothing. The raw trajectory is
not exact under NPT either; see §4.3.

### 4.3 NPT production onto a fixed cell

`GROMACSTrajectory` reads the cell from frame 0 and never again. The first
production frame is the last frame of a 100 ps Parrinello–Rahman equilibration,
so it is one sample from an oscillating box. In the smoke run the first-frame
box was 25.820 Å against a mean of 25.756 Å (σ = 0.136 Å). Fluctuations will be
about three times smaller in the 5.4 nm box.

Recommended: run production in **NVT at the mean NPT box**.

1. NPT equilibration, longer than 100 ps and with C-rescale (Parrinello–Rahman
   straight after NVT rings).
2. Average the box over the second half, scale the final frame to it.
3. Short NVT re-equilibration, then NVT production.

Dynasor then reads `prod.xtc` directly. Stage 6 disappears, peak disk falls from
4× raw (29.8 GB) to 1× (7.45 GB), and the barostat is out of the dynamics.
This departs from `prod_300K_compact.mdp`, so it is your call whether
comparability with the earlier NPT runs matters more.

If NPT must stay: drop `-center`, and rescale positions affinely to the
reference cell inside the wrapper (`positions * cell0 / ts.dimensions`) instead
of using `trjconv -box`.

### 4.4 What the fitted D actually measures

- `Fqt_incoh` in `*_sqw_arrays.npz` is the number-weighted sum over H, O, C and N.
  The neutron-weighted sample is written to a separate file and is not used for
  the fit. `DESIGN.md` §7 ("incoherent scattering is dominated by water
  hydrogens") describes the neutron-weighted quantity, not the fitted one.
  For water the long-time D is the same, so the number comes out right, but for
  a QENS comparison the fit should use `Fqt_incoh_H`, which dynasor already
  returns per type and the wrapper discards.
- No uncertainty is reported. For comparing state points D needs an error bar:
  block-average over 4–5 trajectory blocks, or use replicas with recorded seeds.
- No independent cross-check. `gmx msd` on the same trajectory is cheap and
  would validate the scattering route on real data.
- Finite-size effect. The Yeh–Hummer correction for a 5.4 nm box is roughly
  +0.17e-5 cm²/s (about 7 %, assuming η ≈ 0.7 mPa·s). Report it, and keep the
  box size fixed across the series.
- The Γ = ħDq² fit to q < 1 Å⁻¹ is unweighted with a free intercept, and
  `q_max_fit` and the 0.1–30 ps window are not recorded in `results.json`.
  Water is expected to fall below q² as q approaches 1 Å⁻¹; check the
  sensitivity to the cutoff on the first real run.

### 4.5 S(q,ω) at 100 fs sampling is aliased, not merely band-limited

`DESIGN.md` says librations above 10 meV are "undersampled". With no
anti-alias filter, spectral weight above the 20.7 meV Nyquist limit folds back
into 0–20.7 meV; an 80 meV libration lands near 3 meV. The time-domain fit for D
is unaffected. The S(q,ω) arrays are affected in the wings, increasingly at high
q. My rough estimate is tens of percent of the wing intensity at q = 2.5 Å⁻¹ and
a few percent below 1 Å⁻¹. If S(q,ω) is a deliverable in its own right, state
this next to it, or sample at 20–30 fs for at least one reference point.

### 4.6 Smaller items

- The frequency grid spacing is π/(window·dt) = 0.034 meV, not 0.069 meV.
  The wrapper log and `DESIGN.md` use 2π/T; dynasor's own log shows the smaller
  value.
- `-maxwarn 1` on EM, NVT and NPT grompp hides one arbitrary warning. Only the
  `ions.tpr` step has a reason for it. Production already uses 0.
- The NVT gate of ±10 K cannot fail with V-rescale. The standard error of the
  mean over 50 ps is about 0.3 K; ±2 K would be a real test.
- If `insert-molecules` places fewer than `nmol` molecules, it is only a warning.
  Concentration is part of the state point; this should be an error.
- `gen_seed = -1` and the `insert-molecules` seed are not recorded, so a run
  cannot be reproduced.
- The topology includes point at the repo's `amber99sb-ildn.ff`, not at the copy
  made in the stage directory. The copy is unused after pdb2gmx, and a later
  edit to the repo force field silently changes what a resumed run uses.

## 5. Robustness

| Issue | Consequence | Fix |
|-------|-------------|-----|
| No checkpoint restart. Production always starts with a fresh `grompp` + `mdrun`. | A crash at hour 3 loses everything. GROMACS also keeps the old output as `#prod.xtc.1#`, which the disk guard does not count. | If `prod.cpt` exists, run `mdrun -cpi prod.cpt`. |
| No gate after production. | `mdrun` exits 0 after SIGTERM, leaving a truncated trajectory that is recorded as complete. | Check the final step in `prod.log`, the frame count, and mean T and density from `prod.edr`. `scripts/trajectory_validation/` already has this and is not called. |
| The config check compares the whole `RunConfig`. | `--ntomp 4` on resume is rejected, although `DESIGN.md` recommends exactly that. `--selection` needs a new run directory, which repeats the 10 ns MD; `--force` also repeats it. | Hash only the parameters each stage depends on, as `workflow.py` already does. |
| Output names ignore selection and water model (`glycine_amber99sb_300K_*`). | Results from different selections or water models overwrite or collide. | Put both in the prefix. |
| `tasks.py` rebuilds a partial `RunConfig` per task. | In the TaskBlaster path `results.json` records default values for `selection`, `window_ps`, `prod_ns` and others, whatever was actually used. | Pass the full config to `analyze_results`. |
| Logging is configured only in `run_all`. | In the TaskBlaster path the charge, temperature and density messages are dropped. | Configure logging in `tasks.py`. |
| `sample_raw` is always written. | Roughly 0.7 GB per run at 5000 q-points. | Make it optional. |
| `--dry-run` creates the run directory. | `running/runs/glycine_amber99sb_tip4pew_300K/` exists and is empty. | Create it after the dry-run return. |

The disk guard, the per-stage manifest, the parsed insert count, strict grompp
on production and the streamed `mdrun` log are all good and worked in the test.

## 6. Statements in `DESIGN.md` that are wrong

| Section | Statement | Finding |
|---------|-----------|---------|
| §3 | "Dynasor stage: minutes" | Days as configured (§3.1). |
| §3 | Energy resolution 0.069 meV | Grid spacing is 0.034 meV (§4.6). |
| §4 stage 2 | Gate requires convergence | Also passes on the machine-precision failure (§4.1). |
| §7 | Validated without compute | Stage 8 was never exercised with virtual sites (§3.2). |
| §7 | D is dominated by water H through scattering weight | The fit is number-weighted (§4.4). |
| §8.2 | Librations "undersampled" | Aliased into the QENS window (§4.5). |
| §9 | "`--water-model tip3p\|spce` already works" | Fails. `gmx solvate -cs tip3p` and `-cs spc` both stop with "Library file not found". GROMACS ships only `spc216.gro`, `tip4p.gro`, `tip5p.gro`. Only `tip4p` and `tip4pew` work today. |
| §9 | "`glygly_zw_amber.pdb` exists" | It does not. Only `glycine_zw_amber.pdb` has that suffix. |
| §9 | Gly-Gly needs a "ZGLY-GLY residue definition"; the ff is "glycine-specific" | Not so. Stock `NGLY` + `CGLY` cover any peptide of two or more residues. Only single amino acids need a custom zwitterion residue. |
| §9 | CHARMM27 "needs the force-field directory" | It ships with GROMACS (`/opt/gromacs/share/gromacs/top/charmm27.ff`). The real work is elsewhere (§7.3). |

Also, `inputs/structures/glygly_zw.pdb` fails in `pdb2gmx` as it stands:
its atoms are interleaved between residues 1 and 2, so it is parsed as 8
residues and stops with "Atom OXT in residue GLY 2 was not found". It needs
reordering. Its hydrogens are those of the neutral form, which `-ignh` hides.

## 7. Can the workflow be extended?

Yes. The stage chain, disk guard and analysis are independent of the system.
What is system-specific is concentrated in `prepare_system` and `_MDP_COMMON`.
Fix §3 first; every extension inherits those two blockers.

### 7.1 Temperatures — works now

`--temperature 350` is enough. Things to adjust:

- `tag` uses `int(T)`, so 298.15 K and 298 K collide.
- The fit window (0.1–30 ps) and the 60 ps Dynasor window are tuned for 300 K.
  They are fine at 350 K. Below about 280 K the decay at low q is too slow for
  them; scale both with the expected D.
- The density gate (950–1060 kg/m³) is soft and tightens near 350 K with a
  3-site water. Use a per-model, per-temperature expectation, or just record it.
- For an Arrhenius series the error bar on D (§4.4) is not optional.

### 7.2 Water models — small code change

- Map all 3-site models to `spc216` in `SOLVATE_CS`. That makes TIP3P, SPC and
  SPC/E work.
- TIP5P: add `"tip5p": "tip5p"`. Virtual sites are already excluded through the
  mass test in `build_element_groups` (the `""` element for `MW` in the TPR
  confirmed that path works).
- TIP4P/2005 and OPC are the models usually chosen for water dynamics. Neither
  is in the local force field. Each needs an `.itp` in `amber99sb-ildn.ff/` and
  a line in `watermodels.dat`.
- The F_incoh(0) normalisation (§3.2) differs by model: 1.0 for 3-site, 0.756
  for 4-site, lower for 5-site. The fix there must be general.
- Put the water model in the output prefix.

### 7.3 Peptides — the real work

| Case | What is needed |
|------|----------------|
| Di- and longer peptides, neutral side chains | A correctly ordered PDB and a `molecule → structure` lookup. No force-field change. |
| Other single amino acids (AMBER) | One custom zwitterion residue each. `ZGLY` was built by merging `NGLY` and `CGLY` and adjusting the CA charge to −0.118 to reach zero. That is a hand fix, not a published charge set; for a benchmark series a published zwitterion parameter set would be easier to defend. |
| Charged peptides | First real use of the `genion` path. Untested: element assignment for ions (the fallback `name[0]` would turn `NA` into N and `CL` into C if the TPR has no element), the `[ molecules ]` rewrite, neutralise-only against added salt. |
| CHARMM27 | Its own nonbonded block (force-switch 1.0–1.2 nm, no dispersion correction), the CHARMM TIP3P variant, and terminus selection in `pdb2gmx`. `_MDP_COMMON` is AMBER-specific today. |
| Larger or flexible peptides | 50 copies in 5.4 nm will not always fit, and 0.5 M may aggregate. Size the box from a target concentration. 10 ns will not sample conformations, so D of the solute needs longer runs or replicas. |

The default all-atom selection measures water. For a peptide series the
solute-only selection is the observable of interest, which makes the
"new selection repeats the MD" problem (§5) the first thing to fix.

Structures could come from `rdkit` (already in `requirements.txt`):
`Chem.MolFromSequence` gives correctly named and ordered residues.

### 7.4 Structure needed for a series

1. **A system registry instead of `if` branches.** Three small tables:
   force field (directory, pdb2gmx name, nonbonded MDP block, allowed waters),
   water (pdb2gmx key, solvate file, site count), solute (structure source,
   expected charge, copies or concentration). `SUPPORTED_*` and the hard-coded
   `amber99sb-ildn` strings go away.
2. **Three layers with separate caches:** build → simulate → analyse. One
   trajectory then serves any number of selections and q-settings.
3. **A campaign file** (YAML or JSON) listing state points, expanded into runs.
   In TaskBlaster, `runner.with_subdirectory(tag)` exists in 0.3.0 and gives one
   subtree per state point from the current workflow class.
4. **A collector** that gathers every `results.json` into one table with D, its
   error, git commit, GROMACS and dynasor versions, and seeds.
5. **A disk policy.** Free space is about 111 GB. Today's steady footprint is
   14.9 GB per point, so 7 points fit. With NVT production and no stage 6 it is
   7.5 GB, so 14 fit. A 2 × 3 × 3 matrix of 18 points needs trajectories deleted
   after the analysis is verified (keep `tpr`, `cpt`, `edr`, `npz`).
6. **A compute budget.** Per point: 2.4–4.1 h MD on an idle machine plus about
   2 h Dynasor after the §3.1 changes. Eighteen points is roughly four to five
   days sequential.

## 8. Suggested order of work

1. Fix the stage-8 gates and the EM gate (§3.2, §4.1). Small edits.
2. Re-parameterise Dynasor and time it on a 1 ns slice (§3.1).
3. Add `-cpi` restart and a post-production gate (§5).
4. Decide NVT against NPT production; drop `-center` in either case (§4.2, §4.3).
5. Per-stage config hashing, so analysis variants reuse the trajectory (§5).
6. Fit on `Fqt_incoh_H`, add block-averaged error and an MSD cross-check (§4.4).
7. Run the first glycine / TIP4P-Ew / 300 K point and compare with the smoke
   numbers here.
8. Then the registry, the 3-site water fix and the campaign layer (§7).

The smoke run is in
`/tmp/claude-1000/s/604581153555/scratchpad/smoke` (about 16 MB; the scratchpad
is cleared on reboot).
