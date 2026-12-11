#!/usr/bin/env python3
"""
Host-side analysis of the pole-on-ground scenes (`build_scene.py --ground-height`): the direct
echo of the pole (at the radar's height, range targetRange - targetRadius) and the pole-ground
double bounce (at the range of the pole's base, sqrt((targetRange - targetRadius)^2 + h^2)),
each read as the complex peak of every channel within +-1 cm of its geometric range:

    python src/pomaar/simulator/investigations/dielectric_discrimination/analyze_ground.py \
        DD_PecGroundPec DD_PecGroundAsphalt ... --reference DD_Pec [--height 0.5] [--tag ground]

Per echo: HH and VV level re the reference export's front echo (VV), Z_DR = |S_HH|^2/|S_VV|^2,
angle(S_HH S_VV*), cross-pol |S_HV|^2/|S_co|^2 and the Pauli fractions. Writes
<results>/<tag>/ground_summary.csv and ground_profiles.png (HH and VV range profiles).
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from pomaar.simulator.investigations.dielectric_discrimination.analyze import (  # noqa: E402
    db,
    load,
    pauli_fractions,
    profiles,
)
from pomaar.simulator.investigations.dielectric_discrimination.common import (  # noqa: E402
    RESULTS_DIR,
)


def echo(ranges, profile, at, half_width=0.01):
    """Complex S (2x2) at the co-pol peak within at +- half_width, and its range."""
    near = np.flatnonzero(np.abs(ranges - at) <= half_width)
    co = np.abs(profile[near, 0, 0]) ** 2 + np.abs(profile[near, 1, 1]) ** 2
    k = near[np.argmax(co)]
    return profile[k], ranges[k]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("stems", nargs="+")
    parser.add_argument("--reference", required=True, help="Pole without ground (level ref.)")
    parser.add_argument("--front", type=float, default=2.7, help="Pole front range (m)")
    parser.add_argument("--height", type=float, default=0.5, help="Radar height (m)")
    parser.add_argument("--tag", default="ground")
    args = parser.parse_args(argv)

    out = RESULTS_DIR / args.tag
    out.mkdir(parents=True, exist_ok=True)
    s_ref, frequencies, _ = load(args.reference)
    r_ref, p_ref = profiles(s_ref, frequencies)
    ref_level = np.abs(echo(r_ref, p_ref, args.front)[0][1, 1]) ** 2
    geometric = {"direct": args.front, "double": float(np.hypot(args.front, args.height))}

    rows = [
        "export,echo,range_m,vv_re_ref_db,hh_re_ref_db,zdr_db,copol_phase_deg,xpol_db,"
        "pauli_a,pauli_b,pauli_c"
    ]
    fig, axes = plt.subplots(len(args.stems), 1, figsize=(9, 2.3 * len(args.stems) + 0.6))
    axes = np.atleast_1d(axes)
    for ax, stem in zip(axes, args.stems):
        s, _, _ = load(stem)
        ranges, profile = profiles(s, frequencies)
        for name, at in geometric.items():
            m, found = echo(ranges, profile, at)
            co = np.abs(m[0, 0]) ** 2 + np.abs(m[1, 1]) ** 2
            xpol = (np.abs(m[0, 1]) ** 2 + np.abs(m[1, 0]) ** 2) / co
            rows.append(
                ",".join(
                    [stem, name, f"{found:.3f}"]
                    + [
                        f"{x:.3f}"
                        for x in (
                            db(np.abs(m[1, 1]) ** 2 / ref_level),
                            db(np.abs(m[0, 0]) ** 2 / ref_level),
                            db(np.abs(m[0, 0]) ** 2 / np.abs(m[1, 1]) ** 2),
                            np.degrees(np.angle(m[0, 0] * np.conj(m[1, 1]))),
                            db(xpol),
                            *pauli_fractions(m),
                        )
                    ]
                )
            )
        ref_peak = np.sqrt(ref_level)
        for (i, j), label in (((1, 1), "VV"), ((0, 0), "HH"), ((0, 1), "HV")):
            ax.plot(ranges, 20 * np.log10(np.abs(profile[:, i, j]) / ref_peak + 1e-15),
                    lw=0.9, label=label)  # fmt: skip
        ax.set(ylim=(-80, 10), xlim=(1.4, 4.6), ylabel=f"dB re {args.reference}")
        ax.set_title(stem, fontsize=9)
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=7, ncol=3)
    axes[-1].set(xlabel="Range (m)")
    fig.tight_layout()
    fig.savefig(out / "ground_profiles.png", dpi=150)
    plt.close(fig)
    (out / "ground_summary.csv").write_text("\n".join(rows) + "\n")
    print("\n".join(rows))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
