#!/usr/bin/env python3
"""
Theory references of the dielectric-discrimination investigation (pure NumPy/SciPy, no AEDT):

* `fresnel(eps, theta)`: reflection coefficients of a planar interface (air -> eps) for E
  perpendicular to the plane of incidence (s, TE) and in it (p, TM), in the backscatter
  alignment convention in which both are -1 for PEC at normal incidence;
* `cylinder_backscatter(eps, radius, f)`: the exact (eigenfunction series) monostatic
  backscatter of an infinite circular cylinder at normal incidence, for E along the axis (TM_z,
  V for a vertical pole) and E across it (TE_z, H), PEC for eps=None, in the same convention;
* `go_echoes(eps, radius)`: the geometrical-optics echoes of the central ray: the front-face
  reflection and the internal back-wall echo (range offset 2a Re(n) behind the front face,
  amplitude T T' Gamma' e^{-2 alpha 2a} relative to the incident wave).

    python src/pomaar/simulator/dielectric-discrimination/theory.py [--radius 0.3]

writes <results>/theory_r<radius mm>/: fresnel.png (|Gamma_s|, |Gamma_p| and the phase of
Gamma_p/Gamma_s against the incidence angle), series_spectra.png and series_profiles.png (the
exact cylinder backscatter per material: level re PEC, HH/VV ratio and phase, range profiles)
and theory.csv.
"""

import argparse
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
from scipy import special

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import MATERIALS, RESULTS_DIR  # noqa: E402

C0 = 299_792_458.0


def complex_permittivity(eps, tand):
    """AEDT's e^{+jwt} convention: eps (1 - j tan d)."""
    return eps * (1 - 1j * tand)


def refractive_index(eps_c):
    """Square root with Im(n) <= 0 (e^{+jwt}: decaying e^{-jk n x})."""
    n = np.sqrt(np.asarray(eps_c, dtype=complex))
    return np.where(n.imag > 0, -n, n)


def fresnel(eps_c, theta):
    """
    (Gamma_s, Gamma_p) for incidence angle `theta` (rad) from air onto eps_c, both in the
    backscatter alignment (BSA) of the reflected field, so that PEC gives (-1, -1) at normal
    incidence and a dielectric gives the same value for both at normal incidence.
    """
    cos_i = np.cos(theta)
    root = np.sqrt(eps_c - np.sin(theta) ** 2 + 0j)
    gamma_s = (cos_i - root) / (cos_i + root)
    # textbook r_p = (eps cos - root)/(eps cos + root) refers E_p to its own (k x s) basis, which
    # flips the sign at normal incidence relative to r_s; minus it is the BSA value
    gamma_p = -(eps_c * cos_i - root) / (eps_c * cos_i + root)
    return gamma_s, gamma_p


def _log_derivative(order, z):
    """J_n'(z) / J_n(z) from exponentially scaled Bessel functions (stable for lossy z)."""
    return (special.jve(order - 1, z) - special.jve(order + 1, z)) / (2 * special.jve(order, z))


def cylinder_backscatter(eps_c, radius, frequencies, source_distance=None):
    """
    Exact monostatic backscatter of an infinite circular cylinder (axis along z, normal
    incidence), as the 2D far-field amplitudes (T_par, T_perp) per frequency:
    E_s = E_i sqrt(2j / (pi k rho)) e^{-jk rho} T, with T_par for E along the axis (TM_z) and
    T_perp for E across it (TE_z), both in BSA so that a large PEC cylinder gives
    T_par = T_perp. `eps_c=None` is PEC. Echo width: 4 |T|^2 / k.
    With `source_distance` (m, from the axis), the incident wave is that of a co-located line
    source and receiver at that distance (a cylindrical wave, the horizontal-plane curvature of
    a radar's wave), by the addition theorem: mode n is weighted by (H_n(k rho0) / H_0(k rho0))^2
    instead of (-1)^n, with the phase still referred to the axis.
    """
    frequencies = np.atleast_1d(frequencies)
    t_par = np.zeros(frequencies.size, dtype=complex)
    t_perp = np.zeros(frequencies.size, dtype=complex)
    for i, f in enumerate(frequencies):
        k0 = 2 * np.pi * f / C0
        x0 = k0 * radius
        orders = np.arange(-int(x0 + 4 * x0 ** (1 / 3) + 15), int(x0 + 4 * x0 ** (1 / 3) + 16))
        j0, dj0 = special.jv(orders, x0), special.jvp(orders, x0)
        h0, dh0 = special.hankel2(orders, x0), special.h2vp(orders, x0)
        if eps_c is None:
            a = -j0 / h0
            c = -dj0 / dh0
        else:
            n = refractive_index(eps_c)
            d = _log_derivative(orders, n * x0)
            a = (n * j0 * d - dj0) / (dh0 - n * h0 * d)
            c = (j0 * d / n - dj0) / (dh0 - h0 * d / n)
        if source_distance is None:
            sign = (-1.0) ** np.abs(orders)
        else:
            x_src = k0 * source_distance
            sign = (special.hankel2(orders, x_src) / special.hankel2(0, x_src)) ** 2
        t_par[i] = np.sum(a * sign)
        # the backscattered E of TE_z is -eta H_z along the radar's fixed basis vector
        t_perp[i] = -np.sum(c * sign)
    return t_par, t_perp


def go_echoes(eps_c, radius):
    """
    Central-ray GO echoes of a dielectric cylinder: front reflection Gamma, and the internal
    back-wall echo T T' Gamma' exp(-2j k0 n 2a) relative to it in power (dB) at the centre
    frequency, its range offset 2a Re(n) behind the front face; polarization-independent.
    """
    n = refractive_index(eps_c)
    gamma = (1 - n) / (1 + n)
    transmission = (1 - gamma**2) * (-gamma)
    k0 = 2 * np.pi * 79e9 / C0
    attenuation = np.exp(2 * k0 * n.imag * 2 * radius)
    return {
        "gamma_db": 20 * np.log10(abs(gamma)),
        "back_wall_re_front_db": 20 * np.log10(abs(transmission) * attenuation / abs(gamma)),
        "back_wall_offset_m": 2 * radius * n.real,
    }


def range_profile(spectrum, frequencies, n_fft=8192):
    """Hann-windowed IFFT (AEDT e^{+jwt}: delay = e^{-jw tau}); returns (range m, profile)."""
    window = np.hanning(spectrum.size)
    profile = np.fft.ifft(spectrum * window, n_fft) / window.sum()
    df = frequencies[1] - frequencies[0]
    ranges = np.arange(n_fft) * C0 / (2 * df * n_fft)
    return ranges, profile


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--radius", type=float, default=0.3, help="Cylinder radius (m)")
    parser.add_argument("--start", type=float, default=73e9)
    parser.add_argument("--stop", type=float, default=85e9)
    parser.add_argument("--step", type=float, default=20e6)
    args = parser.parse_args(argv)

    out = RESULTS_DIR / f"theory_r{args.radius * 1e3:.0f}"
    out.mkdir(parents=True, exist_ok=True)
    frequencies = np.arange(args.start, args.stop + args.step / 2, args.step)
    dielectrics = {k: v for k, v in MATERIALS.items() if v is not None}

    # Fresnel against the incidence angle
    theta = np.radians(np.linspace(0, 89.9, 400))
    fig, (ax_mag, ax_phase) = plt.subplots(1, 2, figsize=(11, 4))
    for name, (eps, tand) in dielectrics.items():
        gs, gp = fresnel(complex_permittivity(eps, tand), theta)
        (line,) = ax_mag.plot(np.degrees(theta), 20 * np.log10(abs(gs)), label=f"{name} s (H⊥)")
        ax_mag.plot(np.degrees(theta), 20 * np.log10(abs(gp)), "--", color=line.get_color())
        ax_phase.plot(np.degrees(theta), np.degrees(np.angle(gp / gs)), label=name)
    ax_mag.set(xlabel="Incidence angle (deg)", ylabel="|Γ| (dB)", ylim=(-50, 0))
    ax_mag.set_title("Fresnel: solid s, dashed p", fontsize=10)
    ax_phase.set(xlabel="Incidence angle (deg)", ylabel="∠(Γ_p Γ_s*) (deg)", ylim=(-180, 180))
    ax_mag.legend(fontsize=7)
    ax_phase.legend(fontsize=7)
    for ax in (ax_mag, ax_phase):
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out / "fresnel.png", dpi=150)
    plt.close(fig)

    # exact cylinder series
    rows = [
        "material,eps,tand,gamma0_db,level_re_pec_db,zdr_db_mean,zdr_db_min,zdr_db_max,"
        "copol_phase_deg_mean,back_wall_re_front_db,back_wall_offset_m"
    ]
    t_pec = cylinder_backscatter(None, args.radius, frequencies)
    fig, axes = plt.subplots(3, 1, figsize=(9, 9), sharex=True)
    fig_p, ax_p = plt.subplots(len(MATERIALS), 1, figsize=(9, 2.2 * len(MATERIALS)), sharex=True)
    for row, (name, props) in enumerate(MATERIALS.items()):
        eps_c = None if props is None else complex_permittivity(*props)
        t_par, t_perp = (
            t_pec if props is None else cylinder_backscatter(eps_c, args.radius, frequencies)
        )
        level = 20 * np.log10(abs(t_par) / abs(t_pec[0]))
        zdr = 20 * np.log10(abs(t_perp) / abs(t_par))  # HH / VV (vertical cylinder)
        phase = np.degrees(np.angle(t_perp * np.conj(t_par)))
        axes[0].plot(frequencies / 1e9, level, label=name)
        axes[1].plot(frequencies / 1e9, zdr, label=name)
        axes[2].plot(frequencies / 1e9, phase, label=name)
        # the series phase refers to the axis: move the front face to 0.1 m
        shift = np.exp(-2j * 2 * np.pi * frequencies / C0 * (args.radius + 0.1))
        pec_peak = abs(range_profile(t_pec[0] * shift, frequencies)[1]).max()
        for t, label in ((t_par, "VV (E ∥ axis)"), (t_perp, "HH (E ⊥ axis)")):
            r, p = range_profile(t * shift, frequencies)
            ax_p[row].plot(r, 20 * np.log10(abs(p) / pec_peak + 1e-12), label=label)
        ax_p[row].set(ylabel="dB re PEC", ylim=(-70, 5), xlim=(0, 2.5))
        ax_p[row].set_title(name, fontsize=9)
        ax_p[row].grid(alpha=0.3)
        echoes = (
            go_echoes(eps_c, args.radius)
            if props
            else {"gamma_db": 0, "back_wall_re_front_db": np.nan, "back_wall_offset_m": np.nan}
        )
        eps, tand = props or (np.inf, 0)
        rows.append(
            f"{name},{eps},{tand},{echoes['gamma_db']:.2f},{level.mean():.2f},{zdr.mean():.3f},"
            f"{zdr.min():.3f},{zdr.max():.3f},{phase.mean():.2f},"
            f"{echoes['back_wall_re_front_db']:.2f},{echoes['back_wall_offset_m']:.3f}"
        )
    axes[0].set(ylabel="VV level re PEC (dB)")
    axes[1].set(ylabel="HH/VV (dB)")
    axes[2].set(ylabel="∠(S_HH S_VV*) (deg)", xlabel="Frequency (GHz)", ylim=(-180, 180))
    axes[0].legend(fontsize=7, ncol=3)
    axes[0].set_title(
        f"Infinite cylinder, radius {args.radius * 1e3:.0f} mm, exact series, monostatic",
        fontsize=10,
    )
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out / "series_spectra.png", dpi=150)
    ax_p[0].legend(fontsize=7)
    ax_p[-1].set(xlabel="Range behind a point 0.1 m in front of the cylinder (m)")
    fig_p.tight_layout()
    fig_p.savefig(out / "series_profiles.png", dpi=150)
    plt.close("all")
    (out / "theory.csv").write_text("\n".join(rows) + "\n")
    print("\n".join(rows))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
