# Quick D Analysis — corrected 10 ns run

**System:** glycine zwitterion / AMBER99SB-ILDN / TIP4P-Ew / 300 K, 50 molecules,
19,972 atoms, NVT production at the mean NPT box.
**Run:** `running/runs/glycine_amber99sb_tip4pew_300K/` (10 ns, 100 fs frames,
seed 20261203). **Date:** 2026-12-04.

## Verified results

| Quantity | Value |
|---|---|
| **D_total** (number-weighted) | **2.290e-5 ± 1.3e-7 cm²/s** |
| **D_H** (hydrogen-only) | **2.354e-5 ± 1.3e-7 cm²/s** |
| D_total + Yeh–Hummer | 2.458e-5 cm²/s |
| Independent water-O MSD | 2.434e-5 cm²/s |

(D errors are polyfit covariance — fit scatter only, not a full statistical
block error. 11 q-points enter the q < 1 Å⁻¹ Fickian fit.)

## Box — verified ✓

`prod.tpr` = **5.30129 nm**, exactly equal to the mean NPT box (atol 1e-3 nm).
The three box bugs (view-aliasing mean; stale-checkpoint `--force` reuse;
checkpoint box overriding the scaled gro) are fixed; production ran at the
intended mean box.

## Pressure — verified, but −47 ± 5.6 bar

Full-run mean **−46.8 bar** (2nd-half −42.5 bar); 1-ns block means −69…−32 bar,
SEM 5.6 bar. It passes the ±50 bar gate but is *significantly* negative, not
noise.

**Cause:** the 200 ps NPT equilibration had not converged — the box was still
contracting at **−0.024 nm/ns** (1st-half 5.30300 → 2nd-half 5.30129 nm). The
"mean box" is therefore ~0.07% too large in L (~0.2% in volume) → −47 bar. This
is an NPT-equilibration-length issue, distinct from the (fixed) box bugs. The
1 ns slice had passed (−0.7 bar) only because its NPT realization happened to
converge closer.

## Assessment

D is internally consistent — scattering ≈ MSD ≈ 2.3–2.4e-5 cm²/s, the expected
TIP4P-Ew water self-diffusion at 300 K — and the box is correct. The −47 bar
means the density is ~0.2% low, biasing D upward by roughly ~0.5%: small, but
not a clean 1-bar state point.

**Protocol fix (already in code, for future runs):** NPT equilibration extended
to 1 ns, plus a hard box-drift convergence gate (|dL/dt| < 0.01 nm/ns over the
2nd half) that would have rejected this drifting box before production.

**Options:** re-run with the converged NPT for a ~1-bar benchmark (~3.5 h,
detached; re-runs NPT → production → analysis), or accept the current
D = 2.29e-5 cm²/s with the −47 bar caveat documented here.

## Notes

- This is the **water-dominated** observable (default all-atom / H selection).
  For the glycine self-diffusion, use the solute COM MSD (~0.9e-5 cm²/s
  finite-size corrected); atom-scattering overestimates it via internal motion
  (see DESIGN.md §11).
- Conserved-energy drift ~7e-4 kJ/mol/ps/atom is benign thermostat + COM-removal
  bookkeeping (T stable at 300.3 K), not integration heating (DESIGN.md §12.3).

---

## Update 2026-12-06: final reproducible 10 ns at ~1 bar

The 1 ns NPT + drift-convergence gate and `--reproducible` (`mdrun -reprod`,
fixed `-ntomp 12`) were added, and a fresh 10 ns run completed
(`running/runs/reprod10ns/`, report `reprod10ns_check.txt`):

| Quantity | Value |
|---|---|
| Mean NPT box | 5.29796 nm (drift −0.0006 nm/ns → converged) |
| Production box | 5.29796 nm (== mean ✓) |
| **Pressure** | **−1.8 bar** full-run (−1.1 2nd-half; 1-ns blocks −35…+28, SEM 6.2 bar) → **~1 bar ✓** |
| D_total | 2.282e-5 ± 1.4e-7 cm²/s |
| D_H | 2.346e-5 cm²/s |
| D_total + Yeh–Hummer | 2.450e-5 cm²/s |
| Independent water-O MSD | 2.517e-5 cm²/s |

This supersedes the −47 bar run above: the longer NPT converges the box, so the
state point is now a clean ~1 bar. D is unchanged within uncertainty (~2.28e-5),
confirming the earlier −47 bar bias on D was small (~0.5%). Hard gates pass; the
soft S_coh negative-lobe flag is non-blocking. Trajectory is bitwise-reproducible
given the same binary/hardware/thread count/inputs (ld-seed + `-reprod`).
