#!/usr/bin/env python3
"""Put the solute centre of mass through the same spectral analysis as the atoms.

Computes the self intermediate scattering function of the solute molecular
centres of mass, F_s^COM(Q,t), with the SAME q-vectors, time windows (one
origin per window, as dynasor), spherical binning, transform, single-exponential
fit, HWHM extraction and Gamma = hbar D Q^2 fit that the pipeline applies to
the atoms. The implementation is checked by recomputing the solute-H F(Q,t)
and comparing it with the array dynasor stored.

    python running/com_spectral_check.py running/runs/glycine_amber99sb_tip4pew_350K

Needs the solute analysis (``--selection "moltype Protein*"``) in 06_compute_sqw.
Writes com_spectral_check.png / .npz into <run>/07_analyze_results/.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "scripts" / "sqw"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pipeline import (HBAR_MEV_PS, PEPTIDE_SELECTION, _block_d, _fit_D, _fit_gamma,
                      q_fit_values)
from plot_species_cut import A2_PS_TO_CM2_S, hwhm, sqe_from_fqt


def unwrapped(run, cache):
    """Unwrapped solute COM and solute-H trajectories (Angstrom)."""
    if cache.exists():
        d = np.load(cache)
        return d["com"], d["h"], float(d["dt_ps"])
    import MDAnalysis as mda
    prod = run / "05_production_md"
    u = mda.Universe(str(prod / "prod.tpr"), str(prod / "prod.xtc"))
    sol = u.select_atoms(PEPTIDE_SELECTION)
    # Topology molecules, not residues: a dipeptide is two residues.
    _, group = np.unique(sol.molnums, return_inverse=True)
    mass = sol.masses
    mtot = np.bincount(group, weights=mass)
    is_h = np.array([n.upper().startswith("H") for n in sol.names]) & (mass < 1.5)
    n = len(u.trajectory)
    com = np.zeros((n, len(mtot), 3), np.float32)
    h = np.zeros((n, int(is_h.sum()), 3), np.float32)
    disp = np.zeros((len(sol), 3))
    prev = None
    for i, ts in enumerate(u.trajectory):
        cur = sol.positions.astype(np.float64)
        if prev is not None:
            delta = cur - prev
            box = ts.dimensions[:3]
            disp += delta - box * np.rint(delta / box)
        prev = cur
        com[i] = np.column_stack([np.bincount(group, weights=mass * disp[:, k]) / mtot
                                  for k in range(3)])
        h[i] = disp[is_h]
        if i % 20000 == 0:
            print(f"  reading frame {i}/{n}", flush=True)
    np.savez(cache, com=com, h=h, dt_ps=u.trajectory.dt)
    return com, h, float(u.trajectory.dt)


def fs_windowed(x, q_points, window, step, origins_per_window=1, blocks=None):
    """F_s(q,t) per q-vector, normalised to 1, dynasor windowing.

    origins_per_window=1 reproduces dynasor (first frame of each window is the
    only time origin). Larger values add evenly spaced origins for statistics.
    blocks=(n_blocks, block_frames) restarts the windows at each time block,
    as the block-wise Dynasor run of the pipeline does.
    """
    n = x.shape[0]
    stride = max(1, step // origins_per_window)
    if blocks and blocks[0] > 1 and blocks[1]:
        starts = np.concatenate([k * blocks[1] + np.arange(0, blocks[1] - window + 1, stride)
                                 for k in range(blocks[0])])
    else:
        starts = np.arange(0, n - window, stride)
    out = np.zeros((len(q_points), window + 1))
    qt = q_points.T.astype(np.float32)
    for s in starts:
        d = x[s:s + window + 1] - x[s]                      # (t, particle, 3)
        out += np.cos(d @ qt).mean(axis=1).T
    return out / len(starts), len(starts)


def bin_q(q_points, data, q_centres):
    """Average over q-vectors into the pipeline's |q| bins (nearest centre)."""
    norms = np.linalg.norm(q_points, axis=1)
    idx = np.argmin(np.abs(norms[:, None] - q_centres[None, :]), axis=1)
    out = np.full((len(q_centres), data.shape[1]), np.nan)
    for b in range(len(q_centres)):
        if np.any(idx == b):
            out[b] = data[idx == b].mean(axis=0)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run", type=Path)
    p.add_argument("--cache", type=Path, default=None,
                   help="where to keep the unwrapped trajectories (default: run dir)")
    p.add_argument("--origins", type=int, default=20,
                   help="time origins per window for the high-statistics variant")
    a = p.parse_args()

    run = a.run.resolve()
    outdir = run / "07_analyze_results"
    meta = json.loads((outdir / "results.json").read_text())
    if not meta["config"].get("selection"):
        sys.exit("07_analyze_results/ does not hold a solute-only analysis")
    cfg = meta["config"]
    name = cfg.get("sequence") or cfg.get("molecule")
    tag = f"{name} / {cfg.get('forcefield')} / {cfg.get('water_model')} / {cfg.get('temperature'):g} K"
    arrays_path = Path(meta["arrays_npz"])
    arr = np.load(arrays_path)
    raw = np.load(str(arrays_path).replace("_sqw_arrays.npz", "_sqw_raw.npz"), allow_pickle=True)
    q_points = raw["data_dict"].item()["q_points"]
    hist = raw["metadata"].item()["history"][0]
    window, step = hist["window_size"], hist["window_step"]
    q_c, t, w, e = arr["q_norms"], arr["time_fs"], arr["omega_rad_per_fs"], arr["omega_meV"]
    # q_c: Dynasor's bin centres (used only to assign q-vectors to bins);
    # q: the rms |q| actually represented in each bin (used in every fit).
    q, _ = q_fit_values(arrays_path, arr)
    # Dynasor ran per time block: reproduce its window origins exactly.
    sqw_meta = meta.get("sqw", {})
    n_blocks, block_frames = sqw_meta.get("n_blocks", 1), sqw_meta.get("block_frames")
    com, h, dt_ps = unwrapped(run, a.cache or outdir / "solute_unwrapped.npz")

    f = {}
    f["H, dynasor"] = arr["Fqt_incoh_H"] / arr["Fqt_incoh_H"][:, :1]
    fh, nwin = fs_windowed(h, q_points, window, step, blocks=(n_blocks, block_frames))
    f["H, this script"] = bin_q(q_points, fh, q_c)
    f["COM, same windows"] = bin_q(q_points, fs_windowed(com, q_points, window, step, blocks=(n_blocks, block_frames))[0], q_c)
    f[f"COM, {a.origins} origins/window"] = bin_q(
        q_points, fs_windowed(com, q_points, window, step, a.origins, blocks=(n_blocks, block_frames))[0], q_c)
    f[f"H, {a.origins} origins/window"] = bin_q(
        q_points, fs_windowed(h, q_points, window, step, a.origins, blocks=(n_blocks, block_frames))[0], q_c)

    check = np.nanmax(np.abs(f["H, this script"] - f["H, dynasor"]))
    print(f"\n{nwin} windows of {window} frames. Implementation check, "
          f"max |F_H(this) - F_H(dynasor)| = {check:.2e}")

    d_blocks = _block_d(com, dt_ps, 5)
    d_msd, d_msd_err = d_blocks.mean(), d_blocks.std(ddof=1) / np.sqrt(5)
    print(f"COM MSD: D = {d_msd*1e5:.3f} +/- {d_msd_err*1e5:.3f} e-5 cm^2/s\n")

    gamma = {k: _fit_gamma(q, t, v) for k, v in f.items()}
    width = {k: np.array([hwhm(e, row) for row in sqe_from_fqt(np.nan_to_num(v), t, w)])
             for k, v in f.items()}
    print(f"{'estimator':26s} {'D(Gamma fit), q<1':>20s} {'same, q>=0.17':>16s} "
          f"{'D(HWHM), 0.4<q<1':>18s}")
    for k in f:
        d1, e1, _ = _fit_D(q, gamma[k])
        d2, e2, _ = _fit_D(q, gamma[k], q_min_fit=0.1)
        d3, e3, _ = _fit_D(q, width[k], q_min_fit=0.4)
        print(f"{k:26s} {d1*1e5:10.3f} +/- {e1*1e5:.3f} {d2*1e5:9.3f} +/- {e2*1e5:.3f} "
              f"{d3*1e5:10.3f} +/- {e3*1e5:.3f}")

    pred = HBAR_MEV_PS * d_msd / A2_PS_TO_CM2_S * q ** 2
    kc, kh = f"COM, {a.origins} origins/window", f"H, {a.origins} origins/window"
    print("\n   Q     Gamma/(hbar D_MSD Q^2):  COM(same win)  COM(multi)   H(multi)")
    for i in np.nonzero((q > 1e-6) & (q < 2.05))[0]:
        print(f"  {q[i]:.3f}                         {gamma['COM, same windows'][i]/pred[i]:8.3f}"
              f"     {gamma[kc][i]/pred[i]:8.3f}   {gamma[kh][i]/pred[i]:8.3f}")

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 5), dpi=150)
    sel = (q > 1e-6) & (q ** 2 <= 4.0)
    q2 = q ** 2
    ax.plot(q2[sel], gamma[kh][sel], "o", color="tab:red", label=f"{name} H atoms")
    ax.plot(q2[sel], gamma[kc][sel], "o", color="tab:green", label=f"{name} COM")
    ax.plot(q2[sel], gamma["COM, same windows"][sel], "x", color="tab:green", alpha=0.6,
            label=f"{name} COM, one origin per window (as dynasor)")
    x = np.linspace(0, 4, 50)
    slope = HBAR_MEV_PS * d_msd / A2_PS_TO_CM2_S
    ax.plot(x, slope * x, "-", color="k", lw=1.2,
            label=f"hbar D Q^2, D_MSD(COM) = {d_msd*1e5:.2f}e-5 cm2/s")
    ax.set_xlabel("Q^2 (1/Angstrom^2)")
    ax.set_ylabel("Gamma from F(Q,t) exponential fit (meV)")
    ax.set_title(f"{tag}: COM through the atomic pipeline")
    ax.set_xlim(0, 4); ax.set_ylim(0, None); ax.grid(alpha=0.25); ax.legend(fontsize=8)

    tp = t / 1000.0
    for q_target, c in zip((0.52, 1.03, 1.46), ("tab:blue", "tab:orange", "tab:purple")):
        i = int(np.nanargmin(np.abs(q - q_target)))
        ax2.semilogy(tp, f[kh][i], "-", color=c, lw=1.3, label=f"H, Q = {q[i]:.2f}")
        ax2.semilogy(tp, f[kc][i], "--", color=c, lw=1.3, label=f"COM, Q = {q[i]:.2f}")
        ax2.semilogy(tp, np.exp(-slope * q[i] ** 2 / HBAR_MEV_PS * tp), ":", color=c, lw=1)
    ax2.plot([], [], ":", color="gray", label="exp(-D_MSD Q^2 t)")
    ax2.set_xlim(0, 30); ax2.set_ylim(1e-3, 1.2)
    ax2.set_xlabel("t (ps)"); ax2.set_ylabel("F_s(Q,t) / F_s(Q,0)")
    ax2.set_title(f"{name}: H vs COM"); ax2.grid(alpha=0.25); ax2.legend(fontsize=7.5)
    fig.tight_layout()
    out = outdir / "com_spectral_check.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    np.savez(outdir / "com_spectral_check.npz", q=q, time_fs=t,
             **{k.replace(" ", "_").replace(",", "").replace("/", "_per_"): v
                for k, v in f.items()})
    print(f"\nWrote {out}")


if __name__ == "__main__":
    main()
