# Review of the free L-leucine extension

Reviewed on 2026-12-07 against the active SQUIP runner and GROMACS 2024.4.

**Revise the AMBER topology before production.** The proposed residue builds, solvates, and minimizes, but omits all three leucine-specific ILDN side-chain torsion terms. The plan applies to **free L-leucine**. Peptides containing leucine already use the sequence path: both Gly–Leu (`--sequence GL`) and Leu–Gly (`--sequence LG`) completed system preparation with AMBER99SB-ILDN and CHARMM27. [Original plan](ADD_LEUCINE.md)

## What the scratch builds established

| System | Result |
|---|---|
| Free leucine, AMBER99SB-ILDN | With the proposed `ZLEU` entries, the runner prepared, solvated, and minimized two molecules. Each had 22 atoms, a mass of 131.174 u, and effectively zero net charge. The `moltype Protein*` selection found both molecules. |
| Free leucine, CHARMM27 | With the same heavy-atom coordinates labeled `LEU`, the runner prepared, solvated, and minimized two molecules. GROMACS built three ammonium hydrogens and two carboxylate oxygens. The compiled topology used water hydrogen type `HT`, as expected for CHARMM-modified TIP3P. This resolves the terminal-patch question in section 8 for the installed GROMACS version. |

These checks used temporary files. Verification of free leucine ended at minimization. Production dynamics, scattering, and diffusion still require a benchmark.

## Corrections to the implementation plan

1. **Restore the ILDN side-chain correction.** Section 2.1 goes directly from bonds to impropers. Both `NLEU` and `CLEU` specify three proper dihedrals on `C–CA–CB–CG`. The topology generated from the proposed residue contained zero named `torsion_LEU_*` entries, even though minimization passed. Copy the three terms into a `[ dihedrals ]` block in `ZLEU`. Add a regression test that checks the generated topology and verifies all three multiplicities and coefficients after preprocessing. This matters for side-chain motions that contribute to hydrogen scattering. [Terminal residue definitions](amber99sb-ildn.ff/aminoacids.rtp#L2642) · [ILDN coefficients](amber99sb-ildn.ff/ffbonded.itp#L546)

2. **Treat the AMBER charges as provisional.** The arithmetic in section 2.1 is correct. Moving −0.1518 e onto Cα brings the molecular charge to zero. Following the `ZGLY` construction establishes consistency between the two recipes, but leaves the local charge distribution unvalidated. For quantitative AMBER comparisons, document a compatible free-zwitterion charge source or derivation and a solution-phase validation target. [Proposed charge assignment](ADD_LEUCINE.md#L38)

3. **Correct the GROMACS reproduction command.** The section 6 command with `-water tip4pew` fails on the installed 2024.4 binary with `Invalid value: tip4pew`. The runner successfully uses `-water select` and supplies the index of `tip4pew` from the selected force field’s `watermodels.dat`. Document that invocation so another user can reproduce the build. [Water selection in the runner](running/pipeline.py#L555)

4. **Distinguish directory collisions from cache invalidation.** Molecule count and box size are preparation inputs. Changing either reruns preparation and the downstream stages in the same default directory, replacing the earlier run. Editing the input PDB or force-field files in place is a separate issue because their contents are absent from the preparation cache key. Use a fresh directory for each topology revision. The dry run uses a previous atom count or the glycine fallback of 19,972 atoms for its disk estimate. It also displays `box_nm` when `--concentration` determines a different effective box. [Stage inputs](running/pipeline.py#L192) · [Dry-run estimate](running/pipeline.py#L1217) · [Downstream invalidation](running/pipeline.py#L1246)

## What the diffusion benchmark needs

**Concentration and aggregation.** Fifty molecules in a 5.4 nm cubic starting box gives 0.527 mol/L. A measured salt-free L-leucine solubility at 298.2 K is 21.544 g per kg of water, or about 0.164 mol/kg of water. The measurement supports the room-temperature concern in section 5. For the proposed 350 K run, use a temperature-appropriate comparison, distinguish molality from molarity, and report the achieved molarity from the equilibrated box. Track a solute contact or cluster-size time series across independent runs. Visual inspection of a 1 ns trajectory cannot establish that the solution remains homogeneous. [Experimental solubility, Table 2](https://doi.org/10.1021/acs.jced.2c00148)

**The diffusion observable.** Use molecular center-of-mass (COM) MSD for leucine translational self-diffusion. Report solute-hydrogen linewidth estimates separately, with sensitivity to the fit interval and low-\(Q\) range, and estimate uncertainty from blocks or replicas. Leucine’s two methyl groups motivate measuring internal-motion contributions. Their presence does not establish that the bias in a fitted linewidth must equal or exceed the roughly 55% reported for glycine. The two existing hard scattering gates check normalization and \(Q\) coverage. Neither tests convergence of the translational diffusion coefficient. [Molecular COM estimator](running/pipeline.py#L1010) · [Scattering gates](running/pipeline.py#L1071)

**Analysis from saved MD.** Replace the copy-and-overwrite instructions in section 7 with the standalone analysis command below. Supply the completed run and a new output directory. This selects the solute for scattering and includes the molecular MSD comparison. [Saved-run analysis](running/refit_d.py#L59)

```bash
python running/refit_d.py RUN_DIR --selection 'moltype Protein*' --with-msd --output NEW_DIR
```

The optional `com_spectral_check.py` needs more than a plot-label update for general peptide use. It groups atoms by residue index. That yields a molecular COM for free leucine but separate residue centers for `GL` or `LG`. Use topology molecule numbers, as the main estimator does. The helper also constructs scattering filenames from the run-directory basename, so a custom name such as `leucine_test` breaks lookup. Read the recorded artifact paths or accept an explicit scattering input. [Grouping in the spectral check](running/com_spectral_check.py#L44) · [Filename lookup](running/com_spectral_check.py#L107)

## Recommended order

1. Use CHARMM27 with its modified TIP3P water as the first free-leucine integration benchmark. Exercise the full path through solute scattering and molecular COM MSD.
2. Restore and test the AMBER ILDN torsions. Resolve the charge provenance before drawing quantitative conclusions from an AMBER comparison.
3. Compare the force fields at a documented temperature and concentration, with aggregation diagnostics and diffusion uncertainty. Keep regression coverage for both free leucine and one leucine-containing dipeptide so the single-residue and sequence paths are both exercised.
