# Week 3 dataset run review

**Decision as of 8 December 2026:** Keep the two existing glycine/AMBER trajectories. Release Pair A for 10 ns production once the glycine/CHARMM27 and Gly-Gly/AMBER route tests (T1 and T2) pass production and both scattering analyses. Release the Gly-Gly/CHARMM27 pair after T3 passes. The eight-state-point matrix matches the agreed scope. The remaining work for Week 3 is to turn each trajectory into a validated dataset row. [Run plan](DATASETS_RUNS.md) · [Week 3 deliverables](docs/MEETING_2_POINTS.md#L16)

The review used saved manifests, logs, and scattering arrays. All 13 tests passed. No MD or Dynasor jobs were launched for the review.

## Readiness by route

| State points | Evidence at review | Decision |
|---|---|---|
| 1–2: glycine, AMBER99SB-ILDN/TIP4P-Ew, 300 and 350 K | Both 10 ns trajectories have 100,001 frames. Mean production pressures were −1.8 bar at 300 K and +1.2 bar at 350 K. The 300 K reference is `running/runs/reprod10ns/`. | Retain both, record the shared seed, and complete the missing 300 K solute analysis on the saved trajectory. The two temperatures are distinct conditions. |
| 3–6: glycine/CHARMM27 and Gly-Gly/AMBER | T1 and T2 passed the NPT box-drift checks and reached production at the intended boxes. Their manifests had yet to record completed production or analysis. | Confirm production completion, both selections’ hard analysis checks, and recovery of all 50 solute molecules before releasing these routes. |
| 7–8: Gly-Gly/CHARMM27 | Preparation has regression coverage. No T3 run directory or completed end-to-end result was present at inspection. | Complete T3 through both analyses before starting this pair. |

Use the plain runner for these six production points and qualify TaskBlaster separately. Free disk space at review covered the stated reservations. Treat the 12–14 hour estimate as provisional until T1 and T2 provide measured concurrent timings. The wrapper writes `DONE` after the solute scattering analysis. Step 4 also promises species-resolved and COM spectral checks, which the wrapper does not invoke. Track production, follow-up analysis, and dataset-row acceptance separately. [Production wrapper](running/run_point.sh#L62) · [Planned follow-up analyses](DATASETS_RUNS.md#L158)

## Corrections for the December 11 diffusion table

### Distinguish all-H from water-H

Refitting the saved 350 K glycine arrays with the existing fit reproduced the following values. They provide a regression case for the exporter before the Q convention is updated.

| Observable | D (10⁻⁹ m²/s) |
|---|---:|
| Total, number-weighted real atoms | 5.377 |
| All hydrogen | 5.532 |
| Solute hydrogen | 3.346 |
| Water hydrogen | 5.607 |

Section 3 quotes 5.53 as water. That value belongs to all hydrogen. The two saved analyses use identical Q vectors and time grids and share the same normalization. Subtract the solute-H incoherent correlation function from the all-H function **before** normalizing each partial to unity or fitting its linewidth. Fit the resulting water-H function. Check grid and normalization compatibility on every row. Export total, solute-H, and water-H D in m²/s as agreed. Give molecular COM diffusion a separate field so a downstream user can select the translational observable explicitly. [Species subtraction](running/plot_species_cut.py#L180) · [E3 table definition](docs/INITIAL_COLLAB_PLAN.md#L90)

### Use the Q values represented in each bin

For glycine at 350 K, the first nonzero bin is labeled **0.0861 Å⁻¹**, but every vector in it has magnitude **0.11749 Å⁻¹**, equal to 2π/L for that production cell. Using the bin center as Q in D = Γ/(ℏQ²) inflates the apparent D **for that bin** by a factor of (0.11749/0.0861)² ≈ **1.86**. This accounts for much of the apparent twofold excess before considering the 60 ps window. Use the actual Q² for a single shell and a documented average of the contributing Q² values for a mixed bin. Refit the saved data, then test sensitivity to the lowest bin and the time window before choosing a cutoff for all eight rows. [Original low-Q interpretation](DATASETS_RUNS.md#L59)

For the pre-fix comparison column, use archived values where available. If they must be reconstructed, run the historical extractor on the same inputs and label the result as a replay. The old Q conversion changed which bins passed the fit cutoff as well as rescaling the slope. A multiplication of current D values by (2π)² cannot recover that change in fit membership. [Fix identified in the run plan](DATASETS_RUNS.md#L20)

## Acceptance criteria for December 18

| Deliverable | Evidence to hand over |
|---|---|
| Trajectory validation | A report for each of the eight state points, with a pass or an explained exception, linked to the trajectory and analysis used for its row. |
| Block uncertainties | Split each trajectory into contiguous time blocks. Recompute the partials, fit Γ(Q) and D in each block, and report block means, standard errors, and sensitivity to block length. The existing COM-MSD block errors describe a different estimator. The spectral fit covariance describes fit scatter. |
| Fixed-cell audit | Select one reference system and agree the acceptance tolerance before inspecting the comparison. Compare incoherent F(Q,t) for rewritten-box NPT and true fixed-cell NVT with matched Q, time sampling, selections, and fit windows. The saved 300 K NPT cadence is 2 ps and the production cadence is 0.1 ps. Use a comparison interval both can resolve, or obtain matched-cadence data. Deliver the audit note and a decision on the protocol. |
| Specification and HDF5 | Deliver the v0 specification and an eight-row HDF5 file. Distinguish angular Q in Å⁻¹, decay rate in ps⁻¹, energy HWHM in meV, and D in m²/s. Record the observable, selection, fit range, uncertainty method, provenance, quality flags, and molecule-grouped split rule. |

Start the audit early because its outcome can affect acceptance of all eight rows. While routes are being qualified, use the existing 350 K glycine data to produce one complete example row with corrected labels, Q values, units, and block errors. This gives SEAIF a concrete row to review while the remaining trajectories are generated. [E2–E6 acceptance criteria](docs/INITIAL_COLLAB_PLAN.md#L77) · [Delivery dates](docs/PROJECT1_GANTT.md)
