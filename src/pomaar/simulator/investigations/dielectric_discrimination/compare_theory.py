#!/usr/bin/env python3
"""
SBR+ against the exact series solution (host side): the VV and HH range profiles of each export
next to those of the infinite cylinder of the same radius and material (`theory.py`), both
relative to their own PEC front echo and aligned at the front echo:

    python src/pomaar/simulator/investigations/dielectric_discrimination/compare_theory.py \
        DD_Polyethylene DD_Plastic ... --pec DD_Pec --radius 0.3 --tag r300

The series is 2D (infinite, far field) and SBR+ 3D (5 m long, 3 m away), so only levels
relative to PEC and delays relative to the front echo are compared; both use the same band
and window. Writes <results>/<tag>/theory_comparison.png and theory_comparison.csv (front level
re PEC, and the strongest echo in the late window per channel, SBR+ and series).
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from pomaar.simulator.investigations.dielectric_discrimination.analyze import (  # noqa: E402
    load,
    profiles,
)
from pomaar.simulator.investigations.dielectric_discrimination.common import (  # noqa: E402
    MATERIALS,
    RESULTS_DIR,
)
from pomaar.simulator.investigations.dielectric_discrimination.theory import (  # noqa: E402
    C0,
    complex_permittivity,
    cylinder_backscatter,
)

CHANNELS = (((1, 1), "VV"), ((0, 0), "HH"))


def case_of(stem):
    """'DD_WoodGreenR100' -> 'wood_green'."""
    for case in MATERIALS:
        if stem.startswith("DD_" + "".join(p.capitalize() for p in case.split("_"))):
            rest = stem[len("DD_" + "".join(p.capitalize() for p in case.split("_"))) :]
            if not rest or rest[0].isupper():
                return case
    raise ValueError(f"No material for '{stem}'")


def series_profiles(case, radius, frequencies, source_distance=None):
    props = MATERIALS[case]
    eps_c = None if props is None else complex_permittivity(*props)
    t_par, t_perp = cylinder_backscatter(eps_c, radius, frequencies, source_distance)
    # front face 0.1 m after zero delay; S[f, rx, tx] with HH = T_perp, VV = T_par
    shift = np.exp(-2j * 2 * np.pi * frequencies / C0 * (radius + 0.1))
    s = np.zeros((len(frequencies), 2, 2), dtype=complex)
    s[:, 0, 0], s[:, 1, 1] = t_perp * shift, t_par * shift
    ranges, profile = profiles(s, frequencies)
    return ranges - 0.1, profile


def late_peak(ranges, profile, start=0.1, end=0.9):
    late = (ranges > start) & (ranges < end)
    values = {}
    for (i, j), label in CHANNELS:
        k = np.argmax(np.abs(profile[late, i, j]))
        values[label] = (ranges[late][k], np.abs(profile[late, i, j][k]))
    return values


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("stems", nargs="+")
    parser.add_argument("--pec", required=True, help="PEC export of the same radius")
    parser.add_argument("--radius", type=float, required=True, help="Radius (m)")
    parser.add_argument("--tag", required=True)
    parser.add_argument("--late-end", type=float, default=0.9)
    parser.add_argument(
        "--source-distance",
        type=float,
        default=None,
        help="Radar distance from the axis (m) for a line-source series (default: plane wave)",
    )
    args = parser.parse_args(argv)

    out = RESULTS_DIR / args.tag
    out.mkdir(parents=True, exist_ok=True)
    s_pec, frequencies, _ = load(args.pec)
    r_pec, p_pec = profiles(s_pec, frequencies)
    front = r_pec[np.argmax(np.abs(p_pec[:, 1, 1]))]
    sbr_ref = np.abs(p_pec[:, 1, 1]).max()
    _, series_pec = series_profiles("pec", args.radius, frequencies, args.source_distance)
    series_ref = np.abs(series_pec[:, 1, 1]).max()

    rows = [
        "export,channel,sbr_front_re_pec_db,series_front_re_pec_db,sbr_late_re_front_db,"
        "series_late_re_front_db,sbr_late_offset_m,series_late_offset_m"
    ]
    fig, axes = plt.subplots(len(args.stems), 2, figsize=(12, 2.4 * len(args.stems) + 0.6))
    axes = np.atleast_2d(axes)
    for row, stem in enumerate(args.stems):
        case = case_of(stem)
        s, _, _ = load(stem)
        r_sbr, p_sbr = profiles(s, frequencies)
        r_sbr = r_sbr - front
        r_th, p_th = series_profiles(case, args.radius, frequencies, args.source_distance)
        late_sbr = late_peak(r_sbr, p_sbr, end=args.late_end)
        late_th = late_peak(r_th, p_th, end=args.late_end)
        for col, ((i, j), label) in enumerate(CHANNELS):
            ax = axes[row, col]
            ax.plot(
                r_sbr,
                20 * np.log10(np.abs(p_sbr[:, i, j]) / sbr_ref + 1e-15),
                lw=0.9,
                label="SBR+ (5 m cylinder at 3 m)",
            )
            ax.plot(
                r_th,
                20 * np.log10(np.abs(p_th[:, i, j]) / series_ref + 1e-15),
                lw=0.9,
                ls="--",
                label="exact series (infinite)",
            )
            ax.set(xlim=(-0.2, 1.2), ylim=(-90, 5))
            ax.set_title(f"{stem} {label}", fontsize=9)
            ax.grid(alpha=0.3)
            near = np.abs(r_sbr) < 0.03
            near_th = np.abs(r_th) < 0.03
            sbr_front = np.abs(p_sbr[near, i, j]).max()
            th_front = np.abs(p_th[near_th, i, j]).max()
            rows.append(
                f"{stem},{label},{20 * np.log10(sbr_front / sbr_ref):.2f},"
                f"{20 * np.log10(th_front / series_ref):.2f},"
                f"{20 * np.log10(late_sbr[label][1] / sbr_front):.2f},"
                f"{20 * np.log10(late_th[label][1] / th_front):.2f},"
                f"{late_sbr[label][0]:.3f},{late_th[label][0]:.3f}"
            )
        axes[row, 0].set(ylabel="dB re PEC front")
    axes[0, 0].legend(fontsize=7)
    for ax in axes[-1]:
        ax.set(xlabel="Range behind the front echo (m)")
    fig.suptitle(f"Radius {args.radius * 1e3:.0f} mm: SBR+ vs exact series", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "theory_comparison.png", dpi=150)
    plt.close(fig)
    (out / "theory_comparison.csv").write_text("\n".join(rows) + "\n")
    print("\n".join(rows))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
