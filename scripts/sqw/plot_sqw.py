#!/usr/bin/env python3
"""Plot S(q,w) and F(q,t) diagnostics."""

import argparse
import numpy as np
import matplotlib.pyplot as plt

RADIANS_PER_FS_TO_MEV = 0.6582119514


def _load_sqw_arrays(npz_path):
    data = np.load(npz_path, allow_pickle=True)
    files = set(data.files)

    # dynasor output sometimes stores results in a nested dict under 'data_dict'
    nested = None
    if "data_dict" in files:
        raw = data["data_dict"]
        if isinstance(raw, np.ndarray) and raw.shape == ():
            raw = raw.item()
        if isinstance(raw, dict):
            nested = raw

    def fallback(names, required=True):
        if nested is not None:
            for name in names:
                if name in nested:
                    return nested[name]
        for name in names:
            if name in files:
                return data[name]
        if required:
            raise KeyError(
                f"Missing required array. expected one of {names}, got {sorted(files)} in {npz_path}"
            )
        return None

    q_norms = fallback(["q_norms", "q_norm", "q", "q_values"])
    time_fs = fallback(["time_fs", "time", "t"])

    omega_meV = None
    omega_source = None
    for name in ["omega_meV", "omega", "omega_rad_per_fs"]:
        if nested is not None and name in nested:
            omega_source = name
            omega_meV = nested[name]
            break
        if name in files:
            omega_source = name
            omega_meV = data[name]
            break

    if omega_source is None:
        raise KeyError(
            f"Missing required omega array (omega_meV / omega / omega_rad_per_fs). available keys: {sorted(files)}"
        )

    if omega_source == "omega_rad_per_fs":
        omega_meV = omega_meV * RADIANS_PER_FS_TO_MEV

    sqw_incoh = fallback([
        "Sqw_incoh",
        "sqw_incoh",
        "S(q,w)_incoh",
        "S_incoh",
        "Sqw_incoherent",
    ], required=False)

    fqt_incoh = fallback([
        "Fqt_incoh",
        "fqt_incoh",
        "F_incoh",
        "Fqt_incoherent",
    ], required=False)

    return {
        "q_norms": q_norms,
        "time_fs": time_fs,
        "omega_meV": omega_meV,
        "sqw_incoh": sqw_incoh,
        "fqt_incoh": fqt_incoh,
    }


def plot_sqw_heatmap(npz_path, title, output_path, energy_max=5.0, decades=4.0):
    """Two views of S_incoh(Q, E) for E >= 0.

    Left: intensity on a logarithmic colour scale spanning `decades` below the
    maximum. On a linear scale the map looks empty, because the quasielastic
    peak at low Q is orders of magnitude higher than everything else.
    Right: each Q column divided by its own maximum, linear colour scale, which
    shows how the line broadens with Q.

    The Q = 0 bin is left out: it holds no dynamics (F(0, t) is constant).
    """
    from matplotlib.colors import LogNorm

    arrays = _load_sqw_arrays(npz_path)
    q_norms = np.asarray(arrays["q_norms"], dtype=float)
    omega_meV = np.asarray(arrays["omega_meV"], dtype=float)
    sqw_incoh = np.asarray(arrays["sqw_incoh"]).real

    mask_w = (omega_meV >= 0) & (omega_meV <= energy_max)
    mask_q = np.isfinite(q_norms) & (q_norms > 1e-6)
    q = q_norms[mask_q]
    energy = omega_meV[mask_w]
    s = sqw_incoh[np.ix_(mask_q, mask_w)]

    positive = s[s > 0]
    vmax = float(positive.max()) if positive.size else 1.0
    vmin = vmax / 10.0 ** decades
    s_log = np.clip(s, vmin, None)          # noise and small negatives -> floor

    peak = s.max(axis=1, keepdims=True)
    s_norm = np.divide(s, peak, out=np.zeros_like(s), where=peak > 0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8), dpi=150, sharey=True)

    im1 = ax1.pcolormesh(q, energy, s_log.T, cmap="inferno",
                         norm=LogNorm(vmin=vmin, vmax=vmax), shading="nearest")
    ax1.set_title("log intensity")
    fig.colorbar(im1, ax=ax1, label="S_incoh(Q, E)  (arb. units)")

    im2 = ax2.pcolormesh(q, energy, s_norm.T, cmap="inferno",
                         vmin=0.0, vmax=1.0, shading="nearest")
    ax2.contour(q, energy, s_norm.T, levels=[0.5], colors="white", linewidths=1.0)
    ax2.set_title("each Q normalised to its peak (white line: half maximum)")
    fig.colorbar(im2, ax=ax2, label="S_incoh(Q, E) / S_incoh(Q, 0)")

    for ax in (ax1, ax2):
        ax.set_xlabel("Q (1/Angstrom)")
        ax.set_ylim(0.0, energy_max)
    ax1.set_ylabel("E = hbar*omega (meV)")
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_fqt_decay(npz_path, title, output_path, q_targets=None):
    if q_targets is None:
        q_targets = [0.5, 1.0, 1.5]

    arrays = _load_sqw_arrays(npz_path)
    q_norms = arrays["q_norms"]
    time_fs = arrays["time_fs"]
    fqt_incoh = arrays["fqt_incoh"]

    if fqt_incoh is None:
        raise KeyError(
            f"Could not find Fqt_incoh in NPZ file {npz_path}. available keys: {sorted(set(np.load(npz_path).files))}"
        )

    time_ps = time_fs / 1000.0

    fig, ax = plt.subplots(figsize=(7, 5), dpi=150)

    for q_target in q_targets:
        idx = np.nanargmin(np.abs(q_norms - q_target))
        if np.isnan(q_norms[idx]):
            continue
        label = f"|q| = {q_norms[idx]:.2f} rad/Angstrom"
        ax.plot(time_ps, fqt_incoh[idx, :].real, label=label, alpha=0.8)

    ax.set_xlabel("Time (ps)")
    ax.set_ylabel("F_incoh(q,t)")
    ax.set_title(title)
    ax.set_xlim([0, 30])
    ax.set_yscale("log")
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Plot S(q,w) diagnostics")
    parser.add_argument(
        "npz",
        help="Path to _sqw_arrays.npz (recommended) or _sqw_averaged.npz with compatible keys",
    )
    parser.add_argument("--out", required=True, help="Output PNG")
    parser.add_argument("--type", choices=["heatmap", "fqt"], default="heatmap")
    args = parser.parse_args()

    title = f"{args.type} plot: {args.npz}"

    if args.type == "heatmap":
        plot_sqw_heatmap(args.npz, title, args.out)
    else:
        plot_fqt_decay(args.npz, title, args.out)


if __name__ == "__main__":
    main()
