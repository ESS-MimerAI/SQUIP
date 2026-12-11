"""Q-per-bin statistics, block-wise Dynasor, species partials and unit twins.

Covers the analysis changes made for the dataset runs (DATASETS_RUNS.md):

1. the diffusion fit uses the |q| actually represented in each bin;
2. Dynasor run per time block gives the same full-run result plus block data;
3. water-H is all-H minus solute-H, subtracted before normalisation;
4. every cm^2/s value gets an m^2/s twin in results.json.
"""
import os
import sys

import numpy as np
import pytest
import MDAnalysis as mda

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts", "sqw"))
sys.path.insert(0, os.path.join(HERE, "..", "running"))
sys.path.insert(0, HERE)

import pipeline  # noqa: E402
from build_element_groups import build_element_groups  # noqa: E402
from compute_sqw import bin_q_statistics, compute_and_save_sqw  # noqa: E402
from gromacs_trajectory import GROMACSTrajectory  # noqa: E402
from dynasor.qpoints import get_spherical_qpoints  # noqa: E402
from test_planted_truth_diffusion import (  # noqa: E402
    D_PLANTED_A2_PER_FS, D_PLANTED_CM2_PER_S, write_brownian_trajectory)

HBAR = pipeline.HBAR_MEV_PS


def test_bin_statistics_use_the_q_vectors_in_the_bin():
    box = 53.4793
    q_points = get_spherical_qpoints(np.eye(3) * box, q_max=2.5, max_points=500)
    centre, q_mean, q_rms, count = bin_q_statistics(q_points, 30)
    assert count.sum() == len(q_points)
    assert count[0] == 1 and q_rms[0] == 0.0           # the q = 0 vector
    # First non-empty shell of a cubic cell is 2*pi/L, well off the bin centre.
    assert count[1] == 6
    assert q_rms[1] == pytest.approx(2 * np.pi / box, rel=1e-6)
    assert centre[1] == pytest.approx(0.0861, abs=2e-4)
    assert (q_rms[1] / centre[1]) ** 2 == pytest.approx(1.86, abs=0.01)
    filled = count > 0
    assert np.all(q_rms[filled] >= q_mean[filled] - 1e-12)


def _synthetic_arrays(path, d_cm2, fraction, n_blocks=4, noise=0.0, seed=0, h_fraction=None):
    """Arrays file with F(q,t) = fraction * exp(-D q_rms^2 t), bins labelled off-centre."""
    rng = np.random.default_rng(seed)
    # Production geometry: the first non-empty bin holds only |q| = 2*pi/L.
    q_points = get_spherical_qpoints(np.eye(3) * 53.4793, q_max=2.5, max_points=500)
    centre, q_mean, q_rms, count = bin_q_statistics(q_points, 30)
    t_fs = np.arange(0, 30001, 100.0)
    rate = d_cm2 * 1e4 * np.nan_to_num(q_rms) ** 2          # 1/ps
    base = np.exp(-rate[:, None] * t_fs[None, :] / 1000.0)
    base[count == 0] = np.nan

    def with_blocks(frac):
        blocks = np.array([frac * base * (1 + noise * rng.standard_normal(base.shape))
                           for _ in range(n_blocks)])
        return blocks.mean(axis=0), blocks

    f, fb = with_blocks(fraction)
    fh, fhb = with_blocks(fraction if h_fraction is None else h_fraction)
    np.savez(path, q_norms=centre, q_mean=q_mean, q_rms=q_rms, q_count=count,
             time_fs=t_fs, Fqt_incoh=f, Fqt_incoh_blocks=fb,
             Fqt_incoh_H=fh, Fqt_incoh_H_blocks=fhb)
    return centre, q_rms


def test_fit_uses_actual_q_and_reports_block_errors(tmp_path):
    d_true = 2.0e-5
    path = tmp_path / "x_sqw_arrays.npz"
    centre, q_rms = _synthetic_arrays(path, d_true, 1.0, noise=0.01)
    data = np.load(path)
    q_fit, definition = pipeline.q_fit_values(path, data)
    assert "rms" in definition
    np.testing.assert_allclose(q_fit, q_rms, equal_nan=True)

    fit = pipeline._fit_partial(q_fit, data["time_fs"], data["Fqt_incoh"],
                                data["Fqt_incoh_blocks"], (0.1, 30.0), 1.0)
    assert fit["D_cm2_s"] == pytest.approx(d_true, rel=0.01)
    assert fit["n_blocks"] == 4
    assert fit["D_block_mean_cm2_s"] == pytest.approx(d_true, rel=0.01)
    assert 0 < fit["D_block_sem_cm2_s"] < 0.02 * d_true
    assert fit["gamma_block_sem_meV"].shape == centre.shape
    np.testing.assert_allclose(fit["decay_rate_per_ps"] * HBAR, fit["gamma_meV"])

    # The same data fitted against the bin-centre labels is measurably biased
    # in the lowest bin: this is the error the q_rms fit removes.
    gamma = fit["gamma_meV"]
    first = np.flatnonzero(np.isfinite(q_rms) & (q_rms > 0))[0]
    d_centre_bin = gamma[first] / HBAR / centre[first] ** 2 * 1e-4
    d_actual_bin = gamma[first] / HBAR / q_rms[first] ** 2 * 1e-4
    assert d_actual_bin == pytest.approx(d_true, rel=0.02)
    assert d_centre_bin / d_true == pytest.approx(1.86, abs=0.05)


def test_water_h_is_subtracted_before_normalisation(tmp_path):
    d_water, d_solute = 5.0e-5, 2.0e-5
    f_water, f_solute = 0.48, 0.02
    q_points = get_spherical_qpoints(np.eye(3) * 40.0, q_max=1.5, max_points=400)
    centre, q_mean, q_rms, count = bin_q_statistics(q_points, 16)
    t_fs = np.arange(0, 30001, 100.0)

    def decay(d):
        f = np.exp(-(d * 1e4 * np.nan_to_num(q_rms) ** 2)[:, None] * t_fs[None, :] / 1000.0)
        f[count == 0] = np.nan
        return f

    water_h, solute_h = f_water * decay(d_water), f_solute * decay(d_solute)
    common = dict(q_norms=centre, q_mean=q_mean, q_rms=q_rms, q_count=count, time_fs=t_fs)

    def blocks(f):
        return np.array([f, f, f])

    all_path = tmp_path / "s_sqw_arrays.npz"
    sol_path = tmp_path / "s_solute_sqw_arrays.npz"
    all_h = water_h + solute_h
    np.savez(all_path, **common, Fqt_incoh=all_h * 1.5, Fqt_incoh_blocks=blocks(all_h * 1.5),
             Fqt_incoh_H=all_h, Fqt_incoh_H_blocks=blocks(all_h))
    np.savez(sol_path, **common, Fqt_incoh=solute_h * 2, Fqt_incoh_blocks=blocks(solute_h * 2),
             Fqt_incoh_H=solute_h, Fqt_incoh_H_blocks=blocks(solute_h))

    sp = pipeline.species_partials(all_path, sol_path, (0.1, 30.0), 1.0)
    assert "error" not in sp
    assert all(sp["compatibility"].values())
    assert sp["water_H"]["D_cm2_s"] == pytest.approx(d_water, rel=1e-3)
    assert sp["solute_H"]["D_cm2_s"] == pytest.approx(d_solute, rel=1e-3)
    assert sp["water_H"]["f_q_t0"] == pytest.approx(f_water, rel=1e-6)
    # All-H is a mixture: it must lie between the two and not equal water-H.
    assert d_solute < sp["all_H"]["D_cm2_s"] < sp["water_H"]["D_cm2_s"]

    # A different time grid in one file must block the subtraction.
    bad = dict(np.load(sol_path))
    bad["time_fs"] = bad["time_fs"] * 2
    bad_path = tmp_path / "bad_solute_sqw_arrays.npz"
    np.savez(bad_path, **bad)
    refused = pipeline.species_partials(all_path, bad_path, (0.1, 30.0), 1.0)
    assert "error" in refused and refused["compatibility"]["same_time_fs"] is False


def test_sibling_lookup_only_for_the_solute_selection(tmp_path):
    (tmp_path / "t_sqw_arrays.npz").write_bytes(b"")
    sol = tmp_path / "t_solute_sqw_arrays.npz"
    sol.write_bytes(b"")
    cfg = pipeline.RunConfig(selection=pipeline.PEPTIDE_SELECTION)
    assert pipeline._sibling_all_atom_arrays(cfg, str(sol)) == tmp_path / "t_sqw_arrays.npz"
    assert pipeline._sibling_all_atom_arrays(pipeline.RunConfig(), str(sol)) is None


def test_jsonable_adds_m2_s_twins_and_drops_nan():
    out = pipeline._jsonable({
        "D_total_cm2_s": 2.0e-5, "D_blocks_cm2_s": np.array([1e-5, np.nan]),
        "D_missing_cm2_s": None, "D_total_m2_s": 9.0,
        "nested": {"D_cm2_s": np.float64(3e-5), "gamma_meV": np.array([0.1, np.nan])},
    })
    assert out["D_total_m2_s"] == 9.0                      # an existing twin is kept
    assert out["D_blocks_m2_s"] == [pytest.approx(1e-9), None]
    assert "D_missing_m2_s" not in out
    assert out["nested"]["D_m2_s"] == pytest.approx(3e-9)
    assert out["nested"]["gamma_meV"] == [0.1, None]


def test_block_msd_recovers_planted_d():
    rng = np.random.default_rng(3)
    d_a2_ps, dt_ps = 0.2, 0.1                              # 2e-5 cm^2/s
    steps = rng.normal(0, np.sqrt(2 * d_a2_ps * dt_ps), size=(5000, 200, 3))
    disp = np.cumsum(steps, axis=0)
    out = pipeline._block_msd_summary(disp, dt_ps, 5, d_single_origin=1.0)
    assert out["n_blocks"] == 5 and len(out["D_blocks_cm2_s"]) == 5
    assert out["D_cm2_s"] == pytest.approx(2.0e-5, rel=0.1)
    assert out["D_sem_cm2_s"] > 0
    short = pipeline._block_msd_summary(disp[:6], dt_ps, 5, d_single_origin=1.0)
    assert short["D_cm2_s"] == 1.0 and "too short" in short["method"]


def test_blockwise_dynasor_matches_one_pass(tmp_path):
    """Block-wise Dynasor: block mean == saved full result; D recovered."""
    n_frames, window, n_blocks = 1201, 300, 2
    gro, xtc = str(tmp_path / "b.gro"), str(tmp_path / "b.xtc")
    write_brownian_trajectory(gro, xtc, D_PLANTED_A2_PER_FS, 300, 40.0, 100.0, n_frames, 7)
    u = mda.Universe(gro, xtc)
    groups = build_element_groups(u)
    u.trajectory.close()
    block_len = (n_frames - 1) // n_blocks

    def traj(start=0, stop=None):
        return GROMACSTrajectory(topology=gro, trajectory=xtc, atomic_indices=groups,
                                 frame_start=start, frame_stop=stop)

    kw = dict(q_max=1.2, max_q_points=200, window_size=window, window_step=window,
              num_q_bins=12)
    blocks = [traj(k * block_len, (k + 1) * block_len + 1) for k in range(n_blocks)]
    _, blocked = compute_and_save_sqw(traj(), 100.0, "blk", str(tmp_path / "blk"),
                                      block_trajs=blocks, **kw)
    _, single = compute_and_save_sqw(traj(), 100.0, "one", str(tmp_path / "one"), **kw)
    b, s = np.load(blocked), np.load(single)

    assert b["Fqt_incoh_blocks"].shape == (n_blocks,) + b["Fqt_incoh"].shape
    assert "Fqt_incoh_H" in b and "Fqt_incoh_H_blocks" in b and "q_rms" in b
    np.testing.assert_allclose(b["Fqt_incoh_blocks"].mean(axis=0), b["Fqt_incoh"],
                               atol=1e-12, equal_nan=True)
    np.testing.assert_allclose(b["q_rms"], s["q_rms"], equal_nan=True)
    # Same windows in both runs here (block length is a multiple of the window).
    np.testing.assert_allclose(b["Fqt_incoh"], s["Fqt_incoh"], atol=1e-6, equal_nan=True)

    q_fit, _ = pipeline.q_fit_values(blocked, b)
    fit = pipeline._fit_partial(q_fit, b["time_fs"], b["Fqt_incoh"], b["Fqt_incoh_blocks"],
                                (0.1, 30.0), 1.0)
    assert fit["D_cm2_s"] == pytest.approx(D_PLANTED_CM2_PER_S, rel=0.10)
    assert fit["n_blocks"] == n_blocks and np.isfinite(fit["D_block_sem_cm2_s"])
