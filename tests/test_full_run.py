"""Request parsing, run identity, row check and the HDF5 builder (FULL_RUN_DESIGN.md)."""
import json
import os
import sys

import h5py
import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts", "sqw"))
sys.path.insert(0, os.path.join(HERE, "..", "running"))
sys.path.insert(0, HERE)

import pipeline  # noqa: E402
from build_hdf5 import SPECIES, build_dataset, build_run_file  # noqa: E402
from test_blocks_and_species import _synthetic_arrays  # noqa: E402


@pytest.mark.parametrize("text", ["Ala-Gly", "ala-gly", "ALA GLY", "AG", "ag", "Ala_Gly"])
def test_sequence_spellings_normalise_to_one_letter(text):
    assert pipeline.normalise_sequence(text) == "AG"


@pytest.mark.parametrize("text, reason", [
    ("Gly", "single amino acid"), ("G", "single amino acid"),
    ("Ala-Lys", "charged"), ("DG", "charged"), ("AX", "unknown"), ("Foo-Gly", "unknown"),
])
def test_unsupported_peptides_are_refused(text, reason):
    with pytest.raises(ValueError, match=reason):
        pipeline.normalise_sequence(text)


def test_seed_is_stable_and_differs_between_state_points():
    a = pipeline.default_seed("AG", "amber99sb", "tip4pew", 300)
    assert a == pipeline.default_seed("AG", "amber99sb", "tip4pew", 300.0)
    assert a == 29332870                      # fixed: must not change between machines
    others = {pipeline.default_seed("AG", "amber99sb", "tip4pew", 350),
              pipeline.default_seed("GA", "amber99sb", "tip4pew", 300),
              pipeline.default_seed("AG", "amber99sb", "tip4pew", 300, replicate=1)}
    assert a not in others and len(others) == 3


def test_run_id_separates_seed_molecule_count_and_box():
    base = pipeline.RunConfig(sequence="AG", seed=1)
    ids = {base.run_id,
           pipeline.RunConfig(sequence="AG", seed=2).run_id,
           pipeline.RunConfig(sequence="AG", seed=1, nmol=25).run_id,
           pipeline.RunConfig(sequence="AG", seed=1, box_nm=4.0).run_id}
    assert len(ids) == 4
    assert base.run_id == "AG_amber99sb_tip4pew_300K_n50_L5.4nm_s1"
    assert base.tag == "AG_amber99sb_tip4pew_300K"      # file prefixes are unchanged


def _results(cfg, arrays, n_mol=50):
    """The parts of results.json that the row check and the builder read."""
    data = np.load(arrays)
    return {
        "config": {"molecule": cfg.molecule, "sequence": cfg.sequence,
                   "forcefield": cfg.forcefield, "water_model": cfg.water_model,
                   "temperature": cfg.temperature, "nmol": cfg.nmol, "box_nm": cfg.box_nm,
                   "prod_ns": cfg.prod_ns, "seed": cfg.seed, "dt_fs": cfg.dt_fs,
                   "frame_fs": cfg.frame_fs, "window_ps": cfg.window_ps, "q_max": cfg.q_max,
                   "num_q_bins": cfg.num_q_bins, "max_q_points": cfg.max_q_points,
                   "reproducible": False},
        "n_blocks": 4,
        "q_per_angstrom": [None if not np.isfinite(v) else float(v) for v in data["q_rms"]],
        "fit": {"q_max_fit_per_angstrom": 1.0, "q_min_fit_per_angstrom": 1e-6,
                "fit_range_ps": [0.1, 30.0], "weighting": "unweighted, free intercept",
                "q_definition": "rms |q| of the q-vectors in each bin"},
        "checks": {"f_incoh_t0_matches_norm": True, "q_range_covers_qens": True,
                   "sqw_coh_mostly_non_negative": False, "sqw_incoh_mostly_non_negative": True},
        "msd_cross_check": {"water_O": {"D_m2_s": 2.4e-9, "D_sem_m2_s": 1e-11,
                                        "D_blocks_m2_s": [2.4e-9] * 4, "n_molecules": 4800}},
        "solute_com_msd": {"D_m2_s": 9e-10, "D_sem_m2_s": 1e-11,
                           "D_blocks_m2_s": [9e-10] * 4, "n_molecules": n_mol},
        "sqw": {"box_nm": 5.3, "n_atoms_total": 15000, "n_frames": 100001,
                "block_frames": 20000, "window_step": 600},
        "provenance": {"git_commit": "abc", "git_dirty": False, "gromacs": "2024.4",
                       "dynasor": "2.4"},
        "water_topology": "tip4pew",
    }


def _run_inputs(tmp_path):
    """Two synthetic analyses (all atoms, solute) plus their species split."""
    cfg = pipeline.RunConfig(sequence="AG", seed=7)
    paths = {}
    for name, d, frac, h in (("all", 2.4e-5, 1.0, 0.66), ("solute", 0.9e-5, 0.05, 0.02)):
        p = tmp_path / f"AG{'_solute' if name == 'solute' else ''}_sqw_arrays.npz"
        _synthetic_arrays(p, d, frac, n_blocks=4, h_fraction=h)
        data = dict(np.load(p))
        shape = data["Fqt_incoh"].shape
        data.update(omega_meV=np.linspace(0, 20, shape[1]), Sqw_incoh=np.ones(shape),
                    Sqw_coh=np.ones(shape), Fqt_coh=np.ones(shape))
        np.savez(p, **data)
        paths[name] = p
    species = pipeline._jsonable(pipeline.species_partials(
        paths["all"], paths["solute"], (0.1, 30.0), 1.0))
    assert "error" not in species, species
    return cfg, paths, species


def test_row_check_accepts_a_complete_row_and_names_each_problem(tmp_path):
    cfg, paths, species = _run_inputs(tmp_path)
    good_all, good_sol = _results(cfg, paths["all"]), _results(cfg, paths["solute"])
    assert pipeline.row_problems(good_all, good_sol, species) == []

    bad = _results(cfg, paths["solute"], n_mol=49)
    bad["checks"]["q_range_covers_qens"] = False
    bad["n_blocks"] = 1
    problems = pipeline.row_problems(good_all, bad, {"error": "incompatible"})
    text = "; ".join(problems)
    assert len(problems) == 4
    for expected in ("q_range_covers_qens", "49 solute molecules", "no block errors",
                     "incompatible"):
        assert expected in text


def test_run_file_has_units_values_and_metadata(tmp_path):
    cfg, paths, species = _run_inputs(tmp_path)
    out = build_run_file(
        tmp_path / "run.h5", run_id=cfg.run_id,
        all_results=_results(cfg, paths["all"]), solute_results=_results(cfg, paths["solute"]),
        species=species, all_arrays=paths["all"], solute_arrays=paths["solute"],
        prod={"box_nm": [5.3, 5.3, 5.3], "mean_T_K": 300.1, "mean_P_bar": 1.0,
              "sem_P_bar": 6.0, "n_frames": 100001})
    a, s = np.load(paths["all"]), np.load(paths["solute"])
    with h5py.File(out, "r") as f:
        assert f.attrs["run_id"] == cfg.run_id
        assert f["axes/q"].attrs["units"] == "1/Angstrom"
        assert f["axes/time"].attrs["units"] == "ps" and f["axes/time"][-1] == 30.0
        assert f["axes/energy"].attrs["units"] == "meV"
        np.testing.assert_allclose(f["axes/q"][:], a["q_rms"], equal_nan=True)
        for name in SPECIES:
            g = f["partials"][name]
            assert g["gamma"].attrs["units"] == "meV"
            assert g["decay_rate"].attrs["units"] == "1/ps"
            assert g["D_blocks"].attrs["units"] == "m^2/s"
            assert g.attrs["D_m2_s"] == species[name]["D_block_mean_m2_s"]
            assert g.attrs["D_m2_s"] == pytest.approx(g["D_blocks"][:].mean())
            assert g["in_fit"][:].sum() == species[name]["n_q_points_fit"]
            assert g["F_incoh_blocks"].shape[0] == 4
        assert "not a translational" in f["partials/solute_H"].attrs["observable"].lower()
        # water-H is the difference of the stored all-H and solute-H functions
        np.testing.assert_allclose(f["partials/water_H/F_incoh"][:],
                                   a["Fqt_incoh_H"] - s["Fqt_incoh_H"], equal_nan=True)
        # D in m^2/s: the planted all-atom value is 2.4e-5 cm^2/s
        assert f["summary"].attrs["D_total_m2_s"] == pytest.approx(2.4e-9, rel=0.01)
        assert f["summary"].attrs["D_solute_com_msd_m2_s"] == 9e-10
        md = f["metadata/md"].attrs
        assert md["box_nm"] == 5.3 and md["n_frames"] == 100001
        assert f["metadata/request"].attrs["seed"] == 7
        assert f["metadata/system"].attrs["concentration_mol_per_L"] == pytest.approx(
            50 / 6.02214076e23 / (5.3e-8) ** 3)
        assert not f["metadata/checks/all_atoms"].attrs["sqw_coh_mostly_non_negative"]
        assert f["metadata/provenance"].attrs["trajectory_file"] == "not recorded"


def test_dataset_file_holds_every_row_and_an_index(tmp_path):
    files = []
    for seed in (7, 8):
        cfg, paths, species = _run_inputs(tmp_path)
        cfg = pipeline.RunConfig(sequence="AG", seed=seed)
        files.append(build_run_file(
            tmp_path / f"{seed}.h5", run_id=cfg.run_id,
            all_results=_results(cfg, paths["all"]),
            solute_results=_results(cfg, paths["solute"]), species=species,
            all_arrays=paths["all"], solute_arrays=paths["solute"]))
    out = build_dataset(tmp_path / "dataset.h5", files)
    with h5py.File(out, "r") as f:
        assert f.attrs["n_rows"] == 2 and len(f["rows"]) == 2
        ids = [v.decode() for v in f["index/run_id"][:]]
        assert ids == [pipeline.RunConfig(sequence="AG", seed=s).run_id for s in (7, 8)]
        assert f["index/D_water_H_m2_s"].attrs["units"] == "m^2/s"
        row = f["rows"][ids[1]]
        assert row["metadata/request"].attrs["seed"] == 8
        assert row["partials/water_H/gamma"].shape == (30,)
    with pytest.raises(ValueError, match="duplicate run_id"):
        build_dataset(tmp_path / "dup.h5", [files[0], files[0]])


def test_workflow_reads_request_files(tmp_path, monkeypatch):
    pytest.importorskip("taskblaster")
    import workflow
    (tmp_path / "b.json").write_text(json.dumps({"sequence": "AG", "seed": 2}))
    (tmp_path / "a.json").write_text(json.dumps({"sequence": "GG", "temperature": 350.0}))
    monkeypatch.setattr(workflow, "REQUESTS_DIR", tmp_path)
    assert workflow._requests() == [{"sequence": "GG", "temperature": 350.0},
                                    {"sequence": "AG", "seed": 2}]


def test_npt_box_convergence_gate():
    """A flat box with a slow fluctuation passes; a still-equilibrating box fails."""
    rng = np.random.default_rng(1)
    t = np.arange(0.0, 1001.0, 2.0)
    noise = 0.008 * rng.standard_normal(len(t))
    slow = 0.003 * np.sin(2 * np.pi * (t - 500.0) / 700.0)   # looks like drift over 500 ps
    flat = 5.33 + noise + slow
    assert abs(pipeline.box_half_mean_difference(t, flat)) < pipeline.NPT_HALF_MEAN_MAX_NM
    relaxing = 5.33 + noise + 0.03 * np.exp(-t / 400.0)
    assert abs(pipeline.box_half_mean_difference(t, relaxing)) > pipeline.NPT_HALF_MEAN_MAX_NM
    # the first skip_ps are left out
    spike = flat.copy()
    spike[t < 100.0] += 1.0
    assert pipeline.box_half_mean_difference(t, spike) == pipeline.box_half_mean_difference(t, flat)
    drift, sigma = pipeline.box_drift(t[t >= 500], flat[t >= 500])
    assert sigma > 0
