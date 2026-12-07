#!/usr/bin/env python3
"""Species-resolved validation figure for one finished pipeline run.

Left panel:  linear-energy cut of S_incoh(Q, E) through E = 0 at one Q, for
             water H, solute H and their sum, on one absolute normalisation
             (integral over E = N_H(species) / N_atoms(system)).
Right panel: species-resolved quasielastic half width Gamma against Q^2, with
             the lines Gamma = hbar * D * Q^2 predicted from each species'
             centre-of-mass MSD (no adjustable parameter).

    python running/plot_species_cut.py running/runs/glycine_amber99sb_tip4pew_350K

Needs both analyses of the run (all atoms and ``--selection "moltype Protein*"``)
in 06_compute_sqw/. Water H is obtained as (all H) - (solute H): both
F_incoh_H arrays are normalised by the total number of atoms. The COM MSD is
multi-origin; D is the mean over independent blocks, +/- the standard error.
The MSD curves are cached in <run>/07_analyze_results_all/com_msd.npz.
"""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "scripts" / "sqw"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pipeline import HBAR_MEV_PS, PEPTIDE_SELECTION, _fit_gamma

HBAR_MEV_FS = HBAR_MEV_PS * 1000.0
A2_PS_TO_CM2_S = 1e-4


# --------------------------------------------------------------------------
# S(q, E) from F(q, t): same transform as dynasor (checked to 1e-13 against
# the stored Sqw_incoh), then converted to 1/meV with integral = F(q, 0).
# --------------------------------------------------------------------------

def sqe_from_fqt(fqt, time_fs, omega_rad_fs):
    dt = time_fs[1] - time_fs[0]
    s_w = dt * (2.0 * fqt @ np.cos(np.outer(time_fs, omega_rad_fs)) - fqt[:, :1])
    return s_w / (2.0 * np.pi * HBAR_MEV_FS)


def hwhm(energy, spectrum):
    """Half width at half maximum of a one-sided spectrum (first crossing)."""
    below = np.nonzero(spectrum < 0.5 * spectrum[0])[0]
    if spectrum[0] <= 0 or below.size == 0 or below[0] == 0:
        return np.nan
    j = below[0]
    return float(np.interp(0.5 * spectrum[0], [spectrum[j], spectrum[j - 1]],
                           [energy[j], energy[j - 1]]))


# --------------------------------------------------------------------------
# Centre-of-mass MSD, multi-origin, with block errors
# --------------------------------------------------------------------------

def _msd_fft(x):
    """Multi-origin MSD of x[frame, particle, 3], averaged over particles."""
    n = x.shape[0]
    f = np.fft.rfft(x, n=2 * n, axis=0)
    acf = np.fft.irfft(f * f.conj(), axis=0)[:n].sum(axis=2)
    norm = (n - np.arange(n))[:, None]
    s2 = acf / norm
    d = (x ** 2).sum(axis=2)
    d = np.concatenate([d, np.zeros((1, d.shape[1]))])
    q = 2.0 * d.sum(axis=0)
    s1 = np.empty_like(s2)
    for m in range(n):
        q = q - d[m - 1] - d[n - m]
        s1[m] = q / (n - m)
    return (s1 - 2.0 * s2).mean(axis=1)


def _block_d(com, dt_ps, n_blocks, fit_ps):
    """D (cm^2/s) per block from a linear fit of the block MSD over fit_ps."""
    out = []
    for block in np.array_split(com, n_blocks):
        msd = _msd_fft(block.astype(np.float64))
        t = np.arange(len(msd)) * dt_ps
        m = (t >= fit_ps[0]) & (t <= fit_ps[1])
        out.append(np.polyfit(t[m], msd[m], 1)[0] / 6.0 * A2_PS_TO_CM2_S)
    return np.array(out)


def com_msd(run, cache, water_stride=10, n_blocks=5, fit_ps=(20.0, 200.0)):
    if cache.exists():
        return dict(np.load(cache))
    import MDAnalysis as mda
    prod = run / "05_production_md"
    u = mda.Universe(str(prod / "prod.tpr"), str(prod / "prod.xtc"))
    atoms = u.atoms
    solute = u.select_atoms(PEPTIDE_SELECTION)
    is_solute_res = np.zeros(len(u.residues), bool)
    is_solute_res[np.unique(solute.resindices)] = True
    water_res = np.array([r.ix for r in u.residues
                          if not is_solute_res[r.ix] and len(r.atoms) >= 3])
    res = atoms.resindices
    mass = atoms.masses
    mres = np.bincount(res, weights=mass)
    n_frames = len(u.trajectory)
    dt_ps = u.trajectory.dt

    sol_idx = np.nonzero(is_solute_res)[0]
    com_sol = np.zeros((n_frames, len(sol_idx), 3), np.float32)
    com_wat = np.zeros(((n_frames - 1) // water_stride + 1, len(water_res), 3), np.float32)
    disp = np.zeros((len(atoms), 3))
    prev = None
    for i, ts in enumerate(u.trajectory):
        cur = atoms.positions.astype(np.float64)
        if prev is not None:
            delta = cur - prev
            box = ts.dimensions[:3]
            disp += delta - box * np.rint(delta / box)
        prev = cur
        com = np.column_stack([np.bincount(res, weights=mass * disp[:, k]) / mres
                               for k in range(3)])
        com_sol[i] = com[sol_idx]
        if i % water_stride == 0:
            com_wat[i // water_stride] = com[water_res]
        if i % 20000 == 0:
            print(f"  COM trajectory: frame {i}/{n_frames}", flush=True)

    d_sol = _block_d(com_sol, dt_ps, n_blocks, fit_ps)
    d_wat = _block_d(com_wat, dt_ps * water_stride, n_blocks, fit_ps)
    result = {
        "D_solute_blocks": d_sol, "D_water_blocks": d_wat,
        "n_solute": len(sol_idx), "n_water": len(water_res),
        "fit_ps": np.array(fit_ps), "n_blocks": n_blocks,
        "msd_solute": _msd_fft(com_sol[::10].astype(np.float64)),
        "msd_water": _msd_fft(com_wat[:, ::8].astype(np.float64)),
        "msd_dt_ps": dt_ps * 10,
    }
    np.savez(cache, **result)
    return result


# --------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run", type=Path, help="pipeline run directory")
    p.add_argument("--q", type=float, default=0.52, help="Q of the energy cut (1/Angstrom)")
    p.add_argument("--e-max", type=float, default=0.6, help="half range of the cut (meV)")
    p.add_argument("--q2-max", type=float, default=4.0, help="Q^2 range of the width plot")
    p.add_argument("--fit-ps", type=float, nargs=2, default=(0.1, 30.0),
                   help="F(q,t) single-exponential fit window (pipeline default)")
    p.add_argument("--out", type=Path, default=None)
    a = p.parse_args()

    run = a.run.resolve()
    tag = run.name
    sqw = run / "06_compute_sqw"
    all_ = np.load(sqw / f"{tag}_sqw_arrays.npz")
    sol = np.load(sqw / f"{tag}_solute_sqw_arrays.npz")
    outdir = run / "07_analyze_results_all"
    out = a.out or outdir / "species_validation.png"

    q = all_["q_norms"]
    t = all_["time_fs"]
    w = all_["omega_rad_per_fs"]
    e = all_["omega_meV"]
    f = {"sum": all_["Fqt_incoh_H"], "solute": sol["Fqt_incoh_H"]}
    f["water"] = f["sum"] - f["solute"]
    s = {k: sqe_from_fqt(v, t, w) for k, v in f.items()}

    msd = com_msd(run, outdir / "com_msd.npz")
    d_com = {k: (msd[f"D_{k}_blocks"].mean(),
                 msd[f"D_{k}_blocks"].std(ddof=1) / np.sqrt(len(msd[f"D_{k}_blocks"])))
             for k in ("water", "solute")}

    gamma = {k: _fit_gamma(q, t, v, tuple(a.fit_ps)) for k, v in f.items()}
    width = {k: np.array([hwhm(e, row) for row in v]) for k, v in s.items()}

    style = {"water": ("tab:blue", "water H"), "solute": ("tab:red", "glycine H"),
             "sum": ("k", "sum (all H)")}
    iq = int(np.nanargmin(np.abs(q - a.q)))
    n_ratio = f["water"][iq, 0] / f["solute"][iq, 0]

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=150)

    # ---- left: energy cut through E = 0 ----
    m = e <= a.e_max
    ee = np.concatenate([-e[m][:0:-1], e[m]])
    fine = np.linspace(-a.e_max, a.e_max, 801)

    def sym(row):
        return np.concatenate([row[m][:0:-1], row[m]])

    for k in ("sum", "water", "solute"):
        c, label = style[k]
        ax.plot(ee, sym(s[k][iq]), "-", color=c, lw=1.6, marker="o", ms=2.5, label=label)
    ax.plot(ee, n_ratio * sym(s["solute"][iq]), "--", color="tab:red", lw=1.2,
            label=f"glycine H x {n_ratio:.1f} (per-H scale of water)")
    for k in ("water", "solute"):
        g = HBAR_MEV_PS * d_com[k][0] / A2_PS_TO_CM2_S * q[iq] ** 2
        scale = n_ratio if k == "solute" else 1.0
        ax.plot(fine, scale * f[k][iq, 0] / np.pi * g / (fine ** 2 + g ** 2), ":",
                color=style[k][0], lw=1.3)
    ax.plot([], [], ":", color="gray", label="Lorentzian, Gamma = hbar D_COM Q^2 (no fit)")
    ax.set_xlim(-a.e_max, a.e_max)
    ax.set_ylim(0, None)
    ax.set_xlabel("E = hbar*omega (meV)")
    ax.set_ylabel("S_incoh(Q, E)  (1/meV per atom of the system)")
    ax.set_title(f"{tag}: Q = {q[iq]:.2f} 1/Angstrom")
    ax.legend(fontsize=7, loc="upper right")
    ax.grid(alpha=0.25)

    # ---- right: Gamma vs Q^2 ----
    q2 = q ** 2
    sel = (q > 1e-6) & (q2 <= a.q2_max)
    x = np.linspace(0, a.q2_max, 50)
    for k in ("sum", "water", "solute"):
        c, label = style[k]
        ax2.plot(q2[sel], gamma[k][sel], "o", color=c, ms=4.5,
                 label=f"{label}: F(Q,t) exponential fit")
        ax2.plot(q2[sel], width[k][sel], "s", mfc="none", color=c, ms=5, alpha=0.6,
                 label=f"{label}: HWHM of S(Q,E)")
    for k in ("water", "solute"):
        c = style[k][0]
        d, err = d_com[k]
        slope = HBAR_MEV_PS * d / A2_PS_TO_CM2_S
        dslope = HBAR_MEV_PS * err / A2_PS_TO_CM2_S
        ax2.plot(x, slope * x, "-", color=c, lw=1.2,
                 label=f"hbar D_COM Q^2, D = ({d*1e5:.2f} +/- {err*1e5:.2f})e-5 cm2/s")
        ax2.fill_between(x, (slope - dslope) * x, (slope + dslope) * x, color=c, alpha=0.2)
    ax2.set_xlim(0, a.q2_max)
    ax2.set_ylim(0, None)
    ax2.set_xlabel("Q^2 (1/Angstrom^2)")
    ax2.set_ylabel("Gamma (meV, HWHM)")
    ax2.set_title("Species-resolved width vs COM-MSD prediction")
    ax2.legend(fontsize=7.5)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"Wrote {out}")

    print(f"\nCOM MSD ({int(msd['n_blocks'])} blocks, fit {msd['fit_ps'][0]:g}-"
          f"{msd['fit_ps'][1]:g} ps):")
    for k in ("water", "solute"):
        print(f"  {k:6s} D = {d_com[k][0]:.3e} +/- {d_com[k][1]:.3e} cm^2/s   blocks:",
              " ".join(f"{v*1e5:.2f}" for v in msd[f"D_{k}_blocks"]))
    print("\n   Q    Q^2   | Gamma_fit/(hbar D_COM Q^2):  water  glycine | HWHM ratio: water  glycine")
    for i in np.nonzero(sel)[0]:
        pred = {k: HBAR_MEV_PS * d_com[k][0] / A2_PS_TO_CM2_S * q2[i] for k in d_com}
        print(f"  {q[i]:.3f} {q2[i]:.3f} |  {gamma['water'][i]/pred['water']:.3f}   "
              f"{gamma['solute'][i]/pred['solute']:.3f}  |  "
              f"{width['water'][i]/pred['water']:.3f}   {width['solute'][i]/pred['solute']:.3f}")


if __name__ == "__main__":
    main()
