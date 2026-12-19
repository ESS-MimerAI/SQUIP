#!/usr/bin/env python3
"""Build the SQUIP HDF5 files: one per run, and a multi-row dataset from them.

    # one run directory made by running/run_point.sh or running/pipeline.py
    python scripts/sqw/build_hdf5.py run <run_dir> [-o out.h5]

    # several per-run files -> one dataset file
    python scripts/sqw/build_hdf5.py dataset <out.h5> <run1.h5> <run2.h5> ...

Nothing is recomputed: every number comes from the saved arrays and
results.json files. Layout and conventions: FULL_RUN_DESIGN.md section 6.

Conventions
    q            angular wavevector, 1/Angstrom (rms |q| of the vectors in a bin)
    time         ps
    energy       hbar*omega, meV
    gamma        half width at half maximum of the Lorentzian, meV
    decay rate   1/ps (gamma / hbar); kept apart from gamma
    D            m^2/s; block mean, with the standard error over time blocks
"""

import argparse
import hashlib
import json
import socket
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np

SCHEMA_VERSION = "0.1"
SPECIES = ("total", "all_H", "water_H", "solute_H", "solute_total")
OBSERVABLE = {
    "total": "incoherent linewidth, all atoms, number-weighted",
    "all_H": "incoherent linewidth, all hydrogens",
    "water_H": "incoherent linewidth, water hydrogens (all-H minus solute-H F(q,t), "
               "subtracted before normalisation)",
    "solute_H": "incoherent linewidth, solute hydrogens; includes motion relative to the "
                "molecular centre of mass, so it is NOT a translational diffusion "
                "coefficient (see /msd/solute_com)",
    "solute_total": "incoherent linewidth, all solute atoms, number-weighted; includes "
                    "motion relative to the centre of mass",
}
AVOGADRO = 6.02214076e23


def _arr(x):
    """JSON list (None for NaN, possibly nested) or array -> float ndarray."""
    if x is None:
        return None

    def fix(v):
        if isinstance(v, (list, tuple)):
            return [fix(w) for w in v]
        return np.nan if v is None else v
    return np.asarray(fix(x) if isinstance(x, (list, tuple)) else x, dtype=float)


def _sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def _put(group, name, data, units=None, **attrs):
    data = np.asarray(data)
    kw = {"compression": "gzip", "shuffle": True} if data.ndim >= 2 else {}
    ds = group.create_dataset(name, data=data, **kw)
    if units is not None:
        ds.attrs["units"] = units
    for k, v in attrs.items():
        ds.attrs[k] = v
    return ds


def _attrs(group, mapping):
    for k, v in mapping.items():
        if v is None:
            v = "not recorded"
        elif isinstance(v, (dict, list, tuple)):
            v = json.dumps(v)
        elif isinstance(v, Path):
            v = str(v)
        group.attrs[k] = v


def _load_json(x):
    return x if isinstance(x, dict) else json.loads(Path(x).read_text())


def _msd_curve(path, stride=10):
    try:
        a = np.loadtxt(path, comments=("#", "@"))
    except (OSError, ValueError):
        return None
    return a[::stride]


def build_run_file(out_path, *, run_id, all_results, solute_results, species,
                   all_arrays, solute_arrays, neutron_npz=None,
                   prepare=None, npt=None, prod=None, msd_dir=None,
                   hash_trajectory=True, extra=None):
    """Write one run to ``out_path``. Returns the path.

    all_results / solute_results / species: dicts or paths to the JSON files.
    prepare / npt / prod: the stage result dicts (manifest entries).
    msd_dir: directory of the all-atom analysis (holds the MSD curves), optional.
    """
    allr, solr, sp = _load_json(all_results), _load_json(solute_results), _load_json(species)
    prepare, npt, prod = prepare or {}, npt or {}, prod or {}
    if "error" in sp:
        raise ValueError(f"species split failed: {sp['error']}")
    a, s = np.load(all_arrays), np.load(solute_arrays)
    cfg, fit, prov = allr["config"], allr["fit"], allr["provenance"]
    sqw_meta = allr["sqw"]

    q = _arr(allr["q_per_angstrom"])
    if not np.allclose(a["q_rms"], q, equal_nan=True):
        raise ValueError("results.json and the arrays file disagree on q")
    time_ps = a["time_fs"] / 1000.0
    n_blocks = int(allr["n_blocks"])
    box_nm = float(prod.get("box_nm", [sqw_meta["box_nm"]])[0])
    n_water = (allr.get("msd_cross_check", {}).get("water_O") or {}).get("n_molecules")
    conc = cfg["nmol"] / AVOGADRO / (box_nm * 1e-8) ** 3  # mol per litre

    f_partials = {
        "total": (a["Fqt_incoh"], a["Fqt_incoh_blocks"]),
        "all_H": (a["Fqt_incoh_H"], a["Fqt_incoh_H_blocks"]),
        "solute_H": (s["Fqt_incoh_H"], s["Fqt_incoh_H_blocks"]),
        "water_H": (a["Fqt_incoh_H"] - s["Fqt_incoh_H"],
                    a["Fqt_incoh_H_blocks"] - s["Fqt_incoh_H_blocks"]),
        "solute_total": (s["Fqt_incoh"], s["Fqt_incoh_blocks"]),
    }

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(out_path, "w") as f:
        _attrs(f, {"schema": "SQUIP run file", "schema_version": SCHEMA_VERSION,
                   "run_id": run_id,
                   "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")})

        meta = f.create_group("metadata")
        _attrs(meta.create_group("request"), {
            "solute": cfg.get("sequence") or cfg["molecule"],
            "sequence": cfg.get("sequence", ""), "molecule": cfg["molecule"],
            "forcefield": cfg["forcefield"], "water_model": cfg["water_model"],
            "water_topology": allr.get("water_topology"),
            "temperature_K": cfg["temperature"], "n_solute": cfg["nmol"],
            "initial_box_nm": cfg["box_nm"], "prod_ns": cfg["prod_ns"], "seed": cfg["seed"]})
        _attrs(meta.create_group("system"), {
            "n_atoms_topology": prepare.get("n_atoms"),
            "n_atoms_scattering": sqw_meta.get("n_atoms_total"),
            "n_solute": cfg["nmol"], "n_water": n_water,
            "concentration_mol_per_L": conc,
            "density_kg_m3_npt": npt.get("density"),
            "topology_file": prod.get("top"),
            "topology_sha256": _sha256(prod["top"]) if prod.get("top") else None})
        _attrs(meta.create_group("md"), {
            "engine": f"GROMACS {prov.get('gromacs')}",
            "dt_fs": cfg["dt_fs"], "frame_fs": cfg["frame_fs"],
            "n_frames": prod.get("n_frames", sqw_meta.get("n_frames")),
            "ensemble": "NVT (V-rescale, tau 0.5 ps) at the mean box of a 1 ns NPT run",
            "constraints": "h-bonds (LINCS); rigid water",
            "box_nm": box_nm, "box_drift_nm_per_ns_npt": npt.get("box_drift_nm_per_ns"),
            "box_half_mean_difference_nm_npt": npt.get("box_half_mean_difference_nm"),
            "mean_T_K": prod.get("mean_T_K"), "mean_P_bar": prod.get("mean_P_bar"),
            "sem_P_bar": prod.get("sem_P_bar"),
            "reproducible_mdrun": bool(cfg.get("reproducible", False))})
        _attrs(meta.create_group("analysis"), {
            "correlation_window_ps": cfg["window_ps"],
            "window_step_frames": sqw_meta.get("window_step"),
            "n_blocks": n_blocks,
            "block_ps": sqw_meta.get("block_frames", 0) * cfg["frame_fs"] / 1000.0,
            "q_max_per_angstrom": cfg["q_max"], "n_q_bins": cfg["num_q_bins"],
            "max_q_points": cfg["max_q_points"],
            "q_definition": fit["q_definition"],
            "fit_model": "F_incoh(q,t) = A exp(-t/tau), gamma = hbar/tau; "
                         "gamma = hbar D q^2 with free intercept",
            "fit_range_ps": fit["fit_range_ps"],
            "q_max_fit_per_angstrom": fit["q_max_fit_per_angstrom"],
            "weighting": fit["weighting"],
            "D_value": "mean of the D fitted in each contiguous time block",
            "D_uncertainty": "standard error over the time blocks",
            "finite_size_correction": "none applied to stored values",
            "f_normalisation": "F(q,t) partials are divided by the total number of "
                               "scattering atoms, so F_incoh(q,0) is a number fraction"})
        traj = prod.get("xtc") or sqw_meta.get("xtc")
        _attrs(meta.create_group("provenance"), {
            **{k: prov.get(k) for k in ("git_commit", "git_dirty", "gromacs", "dynasor",
                                        "MDAnalysis", "numpy", "scipy")},
            "h5py": h5py.__version__, "built_on_host": socket.gethostname(),
            "trajectory_file": traj,
            "trajectory_sha256": (_sha256(traj) if hash_trajectory and traj
                                  and Path(traj).is_file() else None),
            "all_atom_arrays": str(all_arrays), "solute_arrays": str(solute_arrays),
            **(extra or {})})
        checks = meta.create_group("checks")
        for name, r in (("all_atoms", allr), ("solute", solr)):
            _attrs(checks.create_group(name), r["checks"])
        _attrs(checks, {"hard_checks": ["f_incoh_t0_matches_norm", "q_range_covers_qens"],
                        "species_compatibility": sp.get("compatibility", {})})

        axes = f.create_group("axes")
        _put(axes, "q", q, "1/Angstrom", definition=fit["q_definition"])
        _put(axes, "q_bin_centre", a["q_norms"], "1/Angstrom")
        _put(axes, "q_count", a["q_count"], "q-vectors per bin")
        _put(axes, "time", time_ps, "ps")
        _put(axes, "energy", a["omega_meV"], "meV", definition="hbar*omega")

        g = f.create_group("sqw")
        g.attrs["selection"] = "all atoms"
        g.attrs["axes"] = "(q, energy) for S, (q, time) for F"
        u = g.create_group("unweighted")
        u.attrs["weighting"] = ("sum over atom types of the partial functions, divided by the "
                                "total number of atoms; no scattering lengths")
        for key, name in (("Sqw_incoh", "S_incoh"), ("Sqw_coh", "S_coh")):
            _put(u, name, a[key], "fs", definition="time Fourier transform of F(q,t), dt in fs")
        for key, name in (("Fqt_incoh", "F_incoh"), ("Fqt_coh", "F_coh")):
            _put(u, name, a[key], "dimensionless")
        if neutron_npz and Path(neutron_npz).is_file():
            from dynasor.sample import read_sample_from_npz
            ns = read_sample_from_npz(str(neutron_npz))
            if np.allclose(ns.q_norms, a["q_norms"], equal_nan=True):
                n = g.create_group("neutron_weighted")
                n.attrs["weighting"] = ("partials weighted with neutron scattering lengths "
                                        f"(dynasor {prov.get('dynasor')} "
                                        "NeutronScatteringLengths, natural abundance)")
                _put(n, "S_incoh", ns.Sqw_incoh, "fm^2 fs")
                _put(n, "S_coh", ns.Sqw_coh, "fm^2 fs")
                _put(n, "F_incoh", ns.Fqt_incoh, "fm^2")
                _put(n, "F_coh", ns.Fqt_coh, "fm^2")

        parts = f.create_group("partials")
        q_max_fit = fit["q_max_fit_per_angstrom"]
        for name in SPECIES:
            p, grp = sp[name], parts.create_group(name)
            grp.attrs["observable"] = OBSERVABLE[name]
            gamma = _arr(p["gamma_meV"])
            fq, fqb = f_partials[name]
            _put(grp, "F_incoh", fq, "dimensionless")
            _put(grp, "F_incoh_blocks", fqb, "dimensionless", axes="(block, q, time)")
            _put(grp, "gamma", gamma, "meV", definition="HWHM, full-run fit")
            _put(grp, "gamma_sem", _arr(p["gamma_block_sem_meV"]), "meV",
                 definition="standard error over time blocks")
            _put(grp, "decay_rate", _arr(p["decay_rate_per_ps"]), "1/ps")
            _put(grp, "in_fit", np.isfinite(gamma) & (q > fit["q_min_fit_per_angstrom"])
                 & (q < q_max_fit), definition="bin used in the D fit")
            _put(grp, "D_blocks", _arr(p["D_blocks_m2_s"]), "m^2/s")
            _attrs(grp, {"D_m2_s": p["D_block_mean_m2_s"], "D_sem_m2_s": p["D_block_sem_m2_s"],
                         "D_full_run_fit_m2_s": p["D_m2_s"],
                         "D_fit_scatter_m2_s": p["D_fit_scatter_m2_s"],
                         "n_q_points_fit": p["n_q_points_fit"], "f_q_t0": p["f_q_t0"]})

        msd = f.create_group("msd")
        msd.attrs["method"] = ("multi-origin Einstein MSD/6 per contiguous time block, "
                               "unwrapped positions; mean and standard error over blocks")
        for name, m, xvg, obs in (
                ("water_O", allr["msd_cross_check"].get("water_O", {}), "msd_water_O.xvg",
                 "water oxygen"),
                ("solute_com", allr.get("solute_com_msd", {}), "msd_solute_com.xvg",
                 "solute molecular centre of mass")):
            if not m or "D_m2_s" not in m:
                continue
            grp = msd.create_group(name)
            _attrs(grp, {"observable": obs, "D_m2_s": m["D_m2_s"], "D_sem_m2_s": m["D_sem_m2_s"],
                         "n_molecules": m.get("n_molecules"),
                         "D_single_origin_m2_s": m.get("D_single_origin_m2_s")})
            _put(grp, "D_blocks", _arr(m["D_blocks_m2_s"]), "m^2/s")
            curve = _msd_curve(Path(msd_dir) / xvg) if msd_dir else None
            if curve is not None:
                _put(grp, "msd_time", curve[:, 0], "ps")
                _put(grp, "msd", curve[:, 1], "Angstrom^2",
                     definition="single-origin curve, for inspection only")

        summ = f.create_group("summary")
        _attrs(summ, {"run_id": run_id, "solute": cfg.get("sequence") or cfg["molecule"],
                      "forcefield": cfg["forcefield"], "water_model": cfg["water_model"],
                      "temperature_K": cfg["temperature"], "n_solute": cfg["nmol"],
                      "box_nm": box_nm, "concentration_mol_per_L": conc,
                      "seed": cfg["seed"], "mean_T_K": prod.get("mean_T_K"),
                      "mean_P_bar": prod.get("mean_P_bar"),
                      "hard_checks_pass": all(r["checks"][k] for r in (allr, solr)
                                              for k in ("f_incoh_t0_matches_norm",
                                                        "q_range_covers_qens"))})
        for name in SPECIES[:4]:
            summ.attrs[f"D_{name}_m2_s"] = sp[name]["D_block_mean_m2_s"]
            summ.attrs[f"D_{name}_sem_m2_s"] = sp[name]["D_block_sem_m2_s"]
        for name in ("water_O", "solute_com"):
            if name in msd:
                summ.attrs[f"D_{name}_msd_m2_s"] = msd[name].attrs["D_m2_s"]
                summ.attrs[f"D_{name}_msd_sem_m2_s"] = msd[name].attrs["D_sem_m2_s"]
    return str(out_path)


def build_from_run_dir(run_dir, out_path=None, run_id=None, hash_trajectory=True):
    """A run directory in the plain layout (run_point.sh / reanalyse_point.py)."""
    run = Path(run_dir).resolve()
    all_dir, sol_dir = run / "07_analyze_results_all", run / "07_analyze_results"
    solr = json.loads((sol_dir / "results.json").read_text())
    allr = json.loads((all_dir / "results.json").read_text())
    if not solr.get("species"):
        raise ValueError(f"{run}: the solute analysis has no species section")
    sol_arrays = Path(solr["arrays_npz"])
    all_arrays = sol_arrays.with_name(sol_arrays.name.replace("_solute_sqw_arrays", "_sqw_arrays"))
    stages = json.loads((run / "manifest.json").read_text())["stages"]
    cfg = allr["config"]
    if run_id is None:
        label = cfg.get("sequence") or cfg["molecule"]
        run_id = (f"{label}_{cfg['forcefield']}_{cfg['water_model']}_{cfg['temperature']:g}K"
                  f"_n{cfg['nmol']}_L{cfg['box_nm']:g}nm_s{cfg['seed']}")
    out_path = out_path or run / f"{run_id}.h5"
    return build_run_file(
        out_path, run_id=run_id, all_results=allr, solute_results=solr,
        species=solr["species"], all_arrays=all_arrays, solute_arrays=sol_arrays,
        neutron_npz=str(all_arrays).replace("_sqw_arrays.npz", "_sqw_neutron.npz"),
        prepare=stages["prepare_system"]["result"], npt=stages["npt_equilibrate"]["result"],
        prod=stages["production_md"]["result"], hash_trajectory=hash_trajectory,
        msd_dir=all_dir, extra={"run_directory": str(run)})


def build_dataset(out_path, run_files):
    """Several per-run files -> one file: /rows/<run_id> (full copies) and /index."""
    cols = {}
    with h5py.File(out_path, "w") as out:
        _attrs(out, {"schema": "SQUIP dataset", "schema_version": SCHEMA_VERSION,
                     "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                     "n_rows": len(run_files)})
        rows = out.create_group("rows")
        for path in run_files:
            with h5py.File(path, "r") as src:
                rid = src.attrs["run_id"]
                if rid in rows:
                    raise ValueError(f"duplicate run_id {rid}")
                grp = rows.create_group(rid)
                for k, v in src.attrs.items():
                    grp.attrs[k] = v
                for name in src:
                    src.copy(name, grp)
                for k, v in src["summary"].attrs.items():
                    cols.setdefault(k, []).append(v)
        index = out.create_group("index")
        index.attrs["description"] = "one entry per row, same order as the run_id column"
        for k, values in cols.items():
            if len(values) != len(run_files):
                continue
            if isinstance(values[0], str):
                index.create_dataset(k, data=np.array(values, dtype=h5py.string_dtype()))
            else:
                ds = index.create_dataset(k, data=np.array(values))
                if k.endswith("_m2_s"):
                    ds.attrs["units"] = "m^2/s"
    return str(out_path)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="one run directory -> one file")
    r.add_argument("run_dir")
    r.add_argument("-o", "--output")
    r.add_argument("--run-id")
    r.add_argument("--no-trajectory-hash", action="store_true")
    d = sub.add_parser("dataset", help="per-run files -> one dataset file")
    d.add_argument("output")
    d.add_argument("run_files", nargs="+")
    a = p.parse_args()
    if a.cmd == "run":
        print(build_from_run_dir(a.run_dir, a.output, a.run_id, not a.no_trajectory_hash))
    else:
        print(build_dataset(a.output, a.run_files))


if __name__ == "__main__":
    main()
