#!/usr/bin/env python3
"""
Host-side analysis of the dielectric-discrimination exports (NumPy only):

    python src/pomaar/simulator/dielectric-discrimination/analyze.py DD_Pec DD_Plastic ... \
        [--tag r300] [--reference DD_Pec]

Per export (monostatic quad Tx -> Rx_0, scattered solution) it forms S[rx, tx] per frequency
and the Hann-windowed range profiles of the four channels, and finds the front-face echo (the
first co-pol peak within 20 dB of the strongest). Products, all target-agnostic:

* `front`: the complex peak of each channel at the front-face echo: the level re the
  reference export's front echo (VV), Z_DR = |S_HH|^2/|S_VV|^2, the co-pol phase
  angle(S_HH S_VV*), the cross-pol ratio |S_HV|^2/|S_co|^2 and the Pauli fractions |a|^2, |b|^2,
  |c|^2 over the span, coherently and from powers alone (H, V, +-45 deg states,
  `power_only_pauli_powers`);
* `late`: the peak energy of each co-pol channel behind the front echo (front + 10 cm, clear
  of the window's sidelobes, up to the `--late-end` offset, before the end-cap rims), relative
  to the front echo's peak energy, and its range offset;
* `band`: Z_DR and co-pol phase per frequency of the ungated response, as min/mean/max.

Writes <results>/<tag>/: profiles.png (VV and HH profiles of every export), spectra.png
(Z_DR and co-pol phase against frequency, ungated and front-gated), summary.csv.
"""

import argparse
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import EXPORTS_DIR, RESULTS_DIR  # noqa: E402

from pomaar.simulator.polarimetry_processor import (  # noqa: E402
    diagonal_basis_matrix,
    pauli_vector,
    power_only_pauli_powers,
    to_scattering_matrices,
)

C0 = 299_792_458.0
N_FFT = 16384


def load(stem):
    data = np.load(EXPORTS_DIR / f"{stem}.npz")
    s = to_scattering_matrices(data["s"], list(data["expressions"]))[0]  # (n_freq, 2, 2)
    return s, data["frequencies_hz"], json.loads(str(data["metadata"]))


def profiles(s, frequencies):
    """Range profiles (n_range, 2, 2) of S[f, rx, tx]; AEDT's e^{+jwt}: delay = e^{-jw tau}."""
    window = np.hanning(len(frequencies))[:, None, None]
    profile = np.fft.ifft(s * window, N_FFT, axis=0) / window.sum()
    df = frequencies[1] - frequencies[0]
    ranges = np.arange(N_FFT) * C0 / (2 * df * N_FFT)
    # the IFFT's first bin refers to the band start: phase at a delay is that of f_start
    return ranges, profile


def gate_spectrum(s, frequencies, ranges, centre, half_width):
    """S[f] gated in range to centre +- half_width (rectangular gate on the windowed profile)."""
    window = np.hanning(len(frequencies))[:, None, None]
    profile = np.fft.ifft(s * window, N_FFT, axis=0)
    mask = (np.abs(ranges - centre) <= half_width)[:, None, None]
    gated = np.fft.fft(profile * mask, axis=0)[: len(frequencies)]
    with np.errstate(invalid="ignore", divide="ignore"):
        return gated / np.where(window > 1e-3, window, np.nan)


def pauli_fractions(matrix):
    k = pauli_vector(matrix, bistatic=False)
    powers = np.abs(k) ** 2
    return powers / powers.sum(axis=-1, keepdims=True)


def power_only_fractions(matrix):
    hv = np.abs(matrix) ** 2
    diagonal = np.abs(diagonal_basis_matrix(matrix)) ** 2
    powers = power_only_pauli_powers(hv, diagonal, cross_pol="both")
    return powers / hv.sum(axis=(-2, -1))[..., None]


def db(x):
    return 10 * np.log10(np.abs(x) + 1e-300)


def analyse(stem, late_end):
    s, frequencies, metadata = load(stem)
    ranges, profile = profiles(s, frequencies)
    co = np.abs(profile[:, 0, 0]) ** 2 + np.abs(profile[:, 1, 1]) ** 2
    # the front-face echo: the first co-pol peak within 20 dB of the strongest (internal echoes
    # of low-loss dielectrics can exceed it)
    first = int(np.argmax(co > co.max() / 100))
    near = slice(first, first + int(0.03 / (ranges[1] - ranges[0])))
    peak = first + int(np.argmax(co[near]))
    front = profile[peak]
    late = (ranges > ranges[peak] + 0.1) & (ranges < ranges[peak] + late_end)
    late_energy = (np.abs(profile[late]) ** 2).max(axis=0) if late.any() else np.zeros((2, 2))
    return {
        "stem": stem,
        "s": s,
        "frequencies": frequencies,
        "ranges": ranges,
        "profile": profile,
        "front_range": ranges[peak],
        "front": front,
        "late_peak": late_energy,
        "late_range": ranges[late][np.argmax(np.abs(profile[late, 1, 1]))] if late.any() else 0,
        "metadata": metadata,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("stems", nargs="+")
    parser.add_argument("--tag", default="r300")
    parser.add_argument("--reference", default=None, help="Level reference (default: first)")
    parser.add_argument("--late-end", type=float, default=0.9, help="Late window end (m)")
    parser.add_argument("--xlim", type=float, nargs=2, default=None)
    args = parser.parse_args(argv)

    out = RESULTS_DIR / args.tag
    out.mkdir(parents=True, exist_ok=True)
    results = [analyse(stem, args.late_end) for stem in args.stems]
    reference = next(r for r in results if r["stem"] == (args.reference or args.stems[0]))
    ref_level = np.abs(reference["front"][1, 1]) ** 2

    header = (
        "export,front_range_m,front_vv_re_ref_db,front_hh_re_ref_db,front_zdr_db,"
        "front_copol_phase_deg,front_xpol_db,front_pauli_a,front_pauli_b,front_pauli_c,"
        "front_po_pauli_a,front_po_pauli_b,front_po_pauli_c,late_vv_re_front_db,"
        "late_hh_re_front_db,late_vv_range_offset_m,band_zdr_db_min,band_zdr_db_mean,"
        "band_zdr_db_max,band_phase_deg_min,band_phase_deg_max"
    )
    rows = [header]
    for r in results:
        f = r["front"]
        coh = pauli_fractions(f)
        po = power_only_fractions(f)
        zdr_band = db(r["s"][:, 0, 0]) - db(r["s"][:, 1, 1])
        phase_band = np.degrees(np.angle(r["s"][:, 0, 0] * np.conj(r["s"][:, 1, 1])))
        front_co = np.abs(f[0, 0]) ** 2 + np.abs(f[1, 1]) ** 2
        xpol = (np.abs(f[0, 1]) ** 2 + np.abs(f[1, 0]) ** 2) / front_co
        rows.append(
            ",".join(
                [r["stem"], f"{r['front_range']:.3f}"]
                + [
                    f"{x:.3f}"
                    for x in (
                        db(np.abs(f[1, 1]) ** 2 / ref_level),
                        db(np.abs(f[0, 0]) ** 2 / ref_level),
                        db(np.abs(f[0, 0]) ** 2 / np.abs(f[1, 1]) ** 2),
                        np.degrees(np.angle(f[0, 0] * np.conj(f[1, 1]))),
                        db(xpol),
                        *coh,
                        *po,
                        db(r["late_peak"][1, 1] / np.abs(f[1, 1]) ** 2),
                        db(r["late_peak"][0, 0] / np.abs(f[0, 0]) ** 2),
                        r["late_range"] - r["front_range"],
                        zdr_band.min(),
                        zdr_band.mean(),
                        zdr_band.max(),
                        phase_band.min(),
                        phase_band.max(),
                    )
                ]
            )
        )
    (out / "summary.csv").write_text("\n".join(rows) + "\n")
    print("\n".join(rows))

    # range profiles
    fig, axes = plt.subplots(len(results), 1, figsize=(9, 2.1 * len(results) + 0.6), sharex=True)
    axes = np.atleast_1d(axes)
    ref_peak = np.abs(reference["profile"][:, 1, 1]).max()
    for ax, r in zip(axes, results):
        for (i, j), label in (((1, 1), "VV"), ((0, 0), "HH"), ((0, 1), "HV")):
            ax.plot(
                r["ranges"],
                20 * np.log10(np.abs(r["profile"][:, i, j]) / ref_peak + 1e-15),
                lw=0.9,
                label=label,
            )
        ax.set(ylim=(-90, 5), ylabel="dB re ref.")
        ax.set_title(r["stem"], fontsize=9)
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=7, ncol=3)
    axes[-1].set(
        xlabel="Range (m)",
        xlim=args.xlim or (reference["front_range"] - 0.5, reference["front_range"] + 2.0),
    )
    fig.tight_layout()
    fig.savefig(out / "profiles.png", dpi=150)
    plt.close(fig)

    # Z_DR and co-pol phase against frequency, ungated and front-gated
    fig, axes = plt.subplots(2, 2, figsize=(11, 6), sharex=True)
    for r in results:
        fghz = r["frequencies"] / 1e9
        gated = gate_spectrum(r["s"], r["frequencies"], r["ranges"], r["front_range"], 0.05)
        for col, spec in enumerate((r["s"], gated)):
            axes[0, col].plot(fghz, db(spec[:, 0, 0]) - db(spec[:, 1, 1]), lw=0.9, label=r["stem"])
            axes[1, col].plot(
                fghz, np.degrees(np.angle(spec[:, 0, 0] * np.conj(spec[:, 1, 1]))), lw=0.9
            )
    axes[0, 0].set_title("Ungated", fontsize=10)
    axes[0, 1].set_title("Front echo gated (±5 cm)", fontsize=10)
    for col in (0, 1):
        axes[0, col].set(ylabel="Z_DR = |S_HH|²/|S_VV|² (dB)")
        axes[1, col].set(ylabel="∠(S_HH S_VV*) (deg)", xlabel="Frequency (GHz)", ylim=(-180, 180))
        for row in (0, 1):
            axes[row, col].grid(alpha=0.3)
    axes[0, 0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "spectra.png", dpi=150)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
