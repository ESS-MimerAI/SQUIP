#!/usr/bin/env python
"""Solute clustering over time on a finished production trajectory.

    python running/cluster_check.py <run_dir> [<run_dir> ...]

Two solute molecules are "in contact" when any pair of their heavy atoms is
closer than CONTACT_A (minimum image). Clusters are the connected components
of the contact graph. Sampled every STRIDE_PS; reported per contiguous block
(same five blocks as the diffusion analysis) so a trend can be set beside the
block values of the solute centre-of-mass D.

Writes <run_dir>/cluster_check.npz and <run_dir>/cluster_check.png.
"""
import json
import sys
from pathlib import Path

import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

CONTACT_A = 3.5
STRIDE_PS = 10.0
N_BLOCKS = 5
SELECTION = "moltype Protein* and not element H"


def analyse(run):
    run = Path(run)
    prod = run / "05_production_md"
    u = mda.Universe(str(prod / "prod.tpr"), str(prod / "prod.xtc"))
    heavy = u.select_atoms(SELECTION)
    _, mol = np.unique(heavy.molnums, return_inverse=True)
    n_mol = mol.max() + 1
    stride = int(round(STRIDE_PS / u.trajectory.dt))
    t, n_contacts, frac_mono, largest, mean_size = [], [], [], [], []
    for ts in u.trajectory[::stride]:
        pairs = capped_distance(heavy.positions, heavy.positions, CONTACT_A,
                                box=ts.dimensions, return_distances=False)
        a, b = mol[pairs[:, 0]], mol[pairs[:, 1]]
        keep = a < b
        edges = np.unique(np.stack([a[keep], b[keep]], axis=1), axis=0)
        graph = coo_matrix((np.ones(len(edges)), (edges[:, 0], edges[:, 1])),
                           shape=(n_mol, n_mol))
        _, labels = connected_components(graph, directed=False)
        sizes = np.bincount(labels)
        t.append(ts.time / 1000.0)
        n_contacts.append(len(edges))
        frac_mono.append(np.sum(sizes == 1) / n_mol)
        largest.append(sizes.max())
        # size of the cluster a randomly chosen molecule sits in
        mean_size.append(np.sum(sizes.astype(float) ** 2) / n_mol)
    out = {k: np.array(v) for k, v in dict(
        t_ns=t, n_contacts=n_contacts, frac_monomer=frac_mono,
        largest_cluster=largest, mean_cluster_size=mean_size).items()}
    np.savez(run / "cluster_check.npz", n_mol=n_mol, contact_A=CONTACT_A, **out)

    edges_t = np.linspace(0, out["t_ns"][-1], N_BLOCKS + 1)
    block = np.clip(np.digitize(out["t_ns"], edges_t) - 1, 0, N_BLOCKS - 1)
    print(f"\n{run.name}: {n_mol} molecules, {len(t)} frames, contact < {CONTACT_A} A")
    try:
        r = json.loads((run / "07_analyze_results_all" / "results.json").read_text())
        dcom = np.array(r["solute_com_msd"]["D_blocks_m2_s"]) * 1e9
    except Exception:
        dcom = np.full(N_BLOCKS, np.nan)
    print("  block  contacts  monomer_frac  largest  mean_cluster  D_com(1e-9)")
    for k in range(N_BLOCKS):
        m = block == k
        print(f"  {k + 1:5d}  {out['n_contacts'][m].mean():8.2f}  {out['frac_monomer'][m].mean():12.3f}"
              f"  {out['largest_cluster'][m].mean():7.2f}  {out['mean_cluster_size'][m].mean():12.3f}"
              f"  {dcom[k]:11.3f}")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(7, 7), sharex=True)
    for a_, key, lab in zip(ax, ("frac_monomer", "mean_cluster_size", "largest_cluster"),
                            ("monomer fraction", "mean cluster size", "largest cluster")):
        a_.plot(out["t_ns"], out[key], lw=0.6, color="0.6")
        w = 50
        if len(t) > w:
            a_.plot(out["t_ns"][w - 1:], np.convolve(out[key], np.ones(w) / w, "valid"),
                    lw=1.5, color="C0")
        a_.set_ylabel(lab)
    ax[-1].set_xlabel("time (ns)")
    ax[0].set_title(f"{run.name}: solute contacts < {CONTACT_A} Å (0.5 ns running mean)")
    fig.tight_layout()
    fig.savefig(run / "cluster_check.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    for d in sys.argv[1:]:
        analyse(d)
