"""Regression cases for force-field selection and whole-peptide diffusion."""
import shutil
import sys
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "running"))
import pipeline


@pytest.mark.skipif(not shutil.which("gmx"), reason="requires GROMACS topology tools")
@pytest.mark.parametrize("ff,sequence,ion_count,water_h", [
    ("amber99sb", "AK", 2, "HW"),
    ("charmm27", "GG", 0, "HT"),
    ("charmm27", "AK", 2, "HT"),
])
def test_preparation_and_molecular_msd(tmp_path, ff, sequence, ion_count, water_h):
    cfg = pipeline.RunConfig(sequence=sequence, forcefield=ff, water_model="tip3p",
                             nmol=2, box_nm=3.0, ntomp=1)
    system = pipeline.prepare_system(cfg, tmp_path)
    (tmp_path / "em.mdp").write_text(pipeline._em_mdp(ff))
    pipeline._run_gmx(["grompp", "-f", "em.mdp", "-c", system["gro"], "-p", system["top"],
                       "-o", "em.tpr", "-maxwarn", "0"], cwd=tmp_path)
    tpr = str(tmp_path / "em.tpr")
    u = mda.Universe(tpr, system["gro"])
    peptide = u.select_atoms(pipeline.PEPTIDE_SELECTION)
    assert len(peptide.residues) == 4
    assert len(np.unique(peptide.molnums)) == 2
    assert abs(u.atoms.charges.sum()) < 1e-4
    assert peptide.charges.sum() == pytest.approx(ion_count, abs=1e-4)
    assert len(u.select_atoms("resname CL")) == ion_count
    assert set(u.select_atoms("name HW1").types) == {water_h}

    # Opposite internal displacements of the two residues cancel at the
    # molecular COM. Water and ions translate independently. Wrap every atom.
    positions = u.atoms.positions.copy()
    positions[:, 0] += 12.0
    speeds = np.full(len(u.atoms), 2.)
    for mol in np.unique(peptide.molnums):
        a, b = peptide[peptide.molnums == mol].residues
        speeds[a.atoms.indices] = 1.5
        speeds[b.atoms.indices] = 1.0 - 0.5 * a.atoms.masses.sum() / b.atoms.masses.sum()
    xtc = str(tmp_path / "sample.xtc")
    with mda.Writer(xtc, n_atoms=len(u.atoms)) as writer:
        for i in range(6):
            frame = positions.copy()
            frame[:, 0] += speeds * i
            u.atoms.positions = frame % u.dimensions[:3]
            u.trajectory.ts.time = i
            writer.write(u)
    prod = {"tpr": tpr, "xtc": xtc}
    result = pipeline._solute_com_msd(cfg, prod, tmp_path)
    assert result["n_molecules"] == 2
    msd = np.loadtxt(tmp_path / "msd_solute_com.xvg")[:, 1]
    np.testing.assert_allclose(msd, np.arange(6)**2, atol=0.025)
    cfg.nmol = 4
    with pytest.raises(ValueError, match="found 2"):
        pipeline._solute_com_msd(cfg, prod, tmp_path)


def test_state_point_viscosity_and_fit_parameters():
    cfg = pipeline.RunConfig(temperature=350)
    assert pipeline._viscosity(cfg) == (None, None)
    cfg.viscosity_mpa_s = 0.8
    with pytest.raises(ValueError, match="source"):
        cfg.validate()
    cfg.viscosity_source = "test measurement"
    cfg.validate()
    assert pipeline._viscosity(cfg) == (0.8, "test measurement")
    assert pipeline._yeh_hummer(350, 5, 0.8) == pytest.approx(
        2 * pipeline._yeh_hummer(350, 5, 1.6))
    with pytest.raises(ValueError, match="unsupported pair"):
        pipeline.RunConfig(forcefield="charmm27", water_model="tip4pew").validate()
