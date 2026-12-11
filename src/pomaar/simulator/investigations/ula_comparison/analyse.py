#!/usr/bin/env python3
"""
Comparison figures and tables of the ULA layouts (host side, NumPy only):

    python src/pomaar/simulator/investigations/ula_comparison/analyse.py [--skip-maps]

For every export (target, layout, azimuth; targetRange swept) of the single-polarized array:

* per channel at f0 = 9.4 GHz: the Tx–Rx baseline |d| and bistatic angle β, |S| relative to the
  strongest channel, the phase of S relative to the far-field (virtual-array) model and its
  residual relative to the exact two-way path (`channels`), with the exact geometric part
  −k0 (L_exact − L_far) split off (checked against the measured phase to 0.5 deg);
* azimuth cuts at the range of the strongest band-coherent response along the target azimuth
  (`focus_range`), at f0 and coherent over the band, by far-field beamforming (the virtual-array
  model) and by back-projection (exact two-way paths), with uniform or Taylor (−35 dB) weights,
  and their
  metrics (`channels.cut_metrics`): mismatch loss, bias, −3 dB width, peak sidelobe level. The
  cut figures show the beampattern normalized to its peak;
* range–azimuth images (far-field model, Taylor weights over the channels, Hann over the band).

Outputs in <results> (`project.RESULTS_DIR`): metrics.csv, channels.csv and the figures.
Figures show measured quantities only, with no thresholds or reference curves; the reading is
in the README and the log.
"""

import argparse
import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import MultipleLocator  # noqa: E402
import numpy as np  # noqa: E402

from pomaar.simulator.investigations.ula_comparison import channels as ch  # noqa: E402
from pomaar.simulator.investigations.ula_comparison.project import (  # noqa: E402
    EXPORTS_DIR,
    RESULTS_DIR,
)
from pomaar.simulator.tools.values import aedt_value  # noqa: E402

F0 = 9.4e9
# label, design, roll (dihedral only)
TARGETS = (
    ("sphere", "Sphere, r = 100 mm", "ULASphere", None),
    ("trihedral", "Trihedral, a = 300 mm", "ULATrihedral", None),
    ("dihedral0", "Dihedral 300 mm, roll 0° (seam horizontal)", "ULADihedral", 0),
    ("dihedral90", "Dihedral 300 mm, roll 90° (seam vertical)", "ULADihedral", 90),
)
# key, label, colour (reference palette slots 1-3), line style (secondary encoding)
LAYOUTS = (
    ("inline", "inline", "#2a78d6", "-"),
    ("stacked2", r"stacked, $h = 2\lambda$", "#eb6834", "--"),
    ("stacked6", r"stacked, $h = 6\lambda$", "#1baf7a", ":"),
)
AZIMUTHS = (0, 20)
# path model (`channels.PATH_MODELS`): file and CSV tag, label
PROCESSING = {
    "far": ("far", "far-field beamforming (virtual array)"),
    "exact": ("backprojection", "back-projection (exact two-way paths)"),
}
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#d9d8d4"
AZIMUTH_GRID = np.arange(-90.0, 90.0 + 1e-9, 0.05)
# in-array positions in units of the design's centre wavelength (9.4 GHz)
VIRTUAL_LABEL = r"virtual position $\mathbf{t} + \mathbf{r}$, $y$ ($\lambda$ at 9.4 GHz)"

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titlesize": 10.5,
        "axes.titlelocation": "left",
        "axes.labelsize": 9.5,
        "legend.fontsize": 9,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.edgecolor": GRID,
        "axes.labelcolor": MUTED,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "lines.linewidth": 1.6,
        "savefig.dpi": 160,
        "savefig.facecolor": "white",
    }
)


def export_stem(design, layout, azimuth, roll):
    return f"{design}_{layout}_az{azimuth}" + ("" if roll is None else f"_roll{roll}")


_exports = {}


def export(design, layout, azimuth, roll):
    stem = export_stem(design, layout, azimuth, roll)
    if stem not in _exports:
        _exports[stem] = ch.load(EXPORTS_DIR / f"{stem}.npz")
    return _exports[stem]


def ranges_of(e):
    """Target range (m) per variation, from the exported target positions."""
    return np.linalg.norm(e.targets, axis=1)


def wavelength_m(e):
    """The design's centreWavelength (m), the unit of in-array positions in the figures."""
    return aedt_value(e.nominal["centreWavelength"])


def wrap(deg):
    return (np.asarray(deg) + 180.0) % 360.0 - 180.0


def channel_products(e, variation):
    """
    Per-channel quantities at f0 in virtual order (dict of flat arrays). The far-field phase
    error is the exact geometric part −k0 (L_exact − L_far) plus the target's residual against
    the exact path, both without a common constant; their sum is checked against the measured
    arg(S e^{+jk0 L_far}).
    """
    s, tx, rx = ch.channel_matrix(e, variation)
    i0 = int(np.argmin(np.abs(e.frequencies - F0)))
    k0 = 2 * np.pi * e.frequencies[i0] / ch.C0
    p = e.targets[variation]
    exact, far = ch.exact_paths(tx, rx, p), ch.far_field_paths(tx, rx, p)
    residual = s[i0] * np.exp(1j * k0 * exact)
    target_deg = np.degrees(np.angle(residual * np.conj(residual.sum())))
    geometric_deg = -np.degrees(k0 * (exact - far))
    error_deg = geometric_deg + target_deg
    error_deg -= np.mean(error_deg)
    measured = s[i0] * np.exp(1j * k0 * far)
    mismatch = wrap(np.degrees(np.angle(measured)) - error_deg)
    mismatch = wrap(mismatch - np.degrees(np.angle(np.exp(1j * np.radians(mismatch)).mean())))
    if np.max(np.abs(mismatch)) > 0.5:
        raise RuntimeError(f"Phase decomposition off by {np.max(np.abs(mismatch)):.2f} deg")
    order = ch.virtual_order(tx, rx)
    amplitude = 20 * np.log10(np.abs(s[i0]))
    virtual_y = (tx[:, None, 1] + rx[None, :, 1]).ravel()[order]
    baseline = np.linalg.norm(rx[None] - tx[:, None], axis=-1).ravel()[order]
    return {
        "virtual_y_mm": 1e3 * virtual_y,
        "virtual_y_wl": virtual_y / wavelength_m(e),
        "baseline_mm": 1e3 * baseline,
        "baseline_wl": baseline / wavelength_m(e),
        "beta_deg": ch.bistatic_angles(tx, rx, p).ravel()[order],
        "amplitude_db": (amplitude - amplitude.max()).ravel()[order],
        "error_far_deg": error_deg.ravel()[order],
        "geometric_deg": (geometric_deg - geometric_deg.mean()).ravel()[order],
        "target_deg": target_deg.ravel()[order],
    }


def focus_range(e, variation, model, window):
    """
    The range (m) of the strongest band-coherent response along the target's azimuth, within
    ±0.4 m of TargetCS: the range a radar's range processing would pick. It differs from
    targetRange where the target does not scatter from its CS origin (the sphere's front
    surface lies r = 100 mm closer).
    """
    s, tx, rx = ch.channel_matrix(e, variation)
    target = e.targets[variation]
    rng = np.linalg.norm(target)
    azimuth = np.degrees(np.arctan2(target[1], target[0]))
    ranges = rng + np.arange(-0.4, 0.4 + 1e-9, 0.0025)
    points = np.concatenate([ch.azimuth_points(r, azimuth, z=target[2]) for r in ranges])
    weights = ch.channel_weights(tx, rx, window)
    response = ch.beamform(s, e.frequencies, tx, rx, points, model, weights)
    return float(ranges[np.argmax(np.abs(response))])


def azimuth_cut(e, variation, model, window, band, rng):
    """Azimuth cut at range `rng` (m), at f0 or coherent over the band."""
    s, tx, rx = ch.channel_matrix(e, variation)
    if band:
        frequencies = e.frequencies
    else:
        i0 = int(np.argmin(np.abs(e.frequencies - F0)))
        frequencies, s = e.frequencies[i0 : i0 + 1], s[i0 : i0 + 1]
    points = ch.azimuth_points(rng, AZIMUTH_GRID, z=e.targets[variation][2])
    weights = ch.channel_weights(tx, rx, window)
    return ch.beamform(s, frequencies, tx, rx, points, model, weights)


def cases():
    for key, label, design, roll in TARGETS:
        for layout, *_ in LAYOUTS:
            for azimuth in AZIMUTHS:
                yield key, label, design, roll, layout, azimuth


# ---------------------------------------------------------------- tables


def tables(out):
    metrics, channel_rows, cuts = [], [], {}
    for key, _, design, roll, layout, azimuth in cases():
        e = export(design, layout, azimuth, roll)
        for variation, rng in enumerate(ranges_of(e)):
            case = {
                "target": key,
                "layout": layout,
                "azimuth_deg": azimuth,
                "range_m": round(rng, 3),
            }
            c = channel_products(e, variation)
            channel_rows.append(
                {
                    **case,
                    "baseline_max_mm": c["baseline_mm"].max(),
                    "beta_max_deg": c["beta_deg"].max(),
                    "amplitude_spread_db": -c["amplitude_db"].min(),
                    "error_far_pp_deg": np.ptp(c["error_far_deg"]),
                    "error_far_rms_deg": np.std(c["error_far_deg"]),
                    "geometric_rms_deg": np.std(c["geometric_deg"]),
                    "target_residual_rms_deg": np.std(c["target_deg"]),
                    "target_residual_pp_deg": np.ptp(c["target_deg"]),
                }
            )
            for model in ("far", "exact"):
                for window in (None, "taylor35"):
                    focus = focus_range(e, variation, model, window)
                    for band in (False, True):
                        cut = azimuth_cut(e, variation, model, window, band, focus)
                        cuts[(key, layout, azimuth, variation, model, window, band)] = cut
                        metrics.append(
                            {
                                **case,
                                "processing": PROCESSING[model][0],
                                "weights": window or "uniform",
                                "frequencies": "band" if band else "f0",
                                "focus_range_m": focus,
                                **ch.cut_metrics(AZIMUTH_GRID, cut, azimuth),
                            }
                        )
        print(f"  {export_stem(design, layout, azimuth, roll)}")
    for name, rows in (("metrics.csv", metrics), ("channels.csv", channel_rows)):
        with open(out / name, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            for row in rows:
                writer.writerow(
                    {k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in row.items()}
                )
    return metrics, channel_rows, cuts


# ---------------------------------------------------------------- figures


def legend_handles():
    return [
        plt.Line2D([], [], color=colour, ls=style, label=label)
        for _, label, colour, style in LAYOUTS
    ]


def figure_layouts(out):
    """Element positions of the three layouts and the Tx–Rx baseline per virtual channel."""
    fig, axes = plt.subplots(
        2, 2, figsize=(11, 6.2), constrained_layout=True, gridspec_kw={"height_ratios": [1, 1]}
    )
    positions = axes[0, 0]
    for offset, (layout, label, colour, _) in enumerate(LAYOUTS):
        e = export("ULASphere", layout, 0, None)
        wl = wavelength_m(e)
        for site, xyz in e.elements.items():
            marker = "^" if site.startswith("Tx") else "o"
            positions.plot(xyz[1] / wl, xyz[2] / wl - 8 * offset, marker, color=colour, ms=7, mew=0)
        positions.text(-7.2, -8 * offset, label, color=INK, fontsize=9, ha="right", va="center")
    positions.set_xlabel(r"$y$ ($\lambda$)")
    positions.set_ylabel(r"$z$ ($\lambda$), layouts offset by 8$\lambda$")
    positions.set_title("(a) Element positions (▲ Tx, ● Rx; x = 0)")
    positions.set_xlim(-14, 12.5)

    virtual = axes[0, 1]
    for offset, (layout, _, colour, _) in enumerate(LAYOUTS):
        c = channel_products(export("ULASphere", layout, 0, None), 0)
        virtual.plot(c["virtual_y_wl"], np.full(32, -offset), "s", color=colour, ms=5, mew=0)
    virtual.set_xlabel(VIRTUAL_LABEL)
    virtual.set_yticks([])
    virtual.set_title("(b) Virtual array t + r, the same in all three layouts")

    baseline = axes[1, 0]
    for layout, label, colour, style in LAYOUTS:
        c = channel_products(export("ULASphere", layout, 0, None), 0)
        baseline.plot(c["virtual_y_wl"], c["baseline_wl"], style, color=colour, marker=".")
    baseline.set_xlabel(VIRTUAL_LABEL)
    baseline.set_ylabel(r"Tx–Rx baseline $|\mathbf{r} - \mathbf{t}|$ ($\lambda$)")
    baseline.set_title("(c) Tx–Rx baseline per virtual channel")
    baseline.legend(handles=legend_handles(), loc="upper left")

    angle = axes[1, 1]
    for layout, label, colour, style in LAYOUTS:
        e = export("ULASphere", layout, 0, None)
        for variation, rng in enumerate(ranges_of(e)):
            c = channel_products(e, variation)
            angle.plot(c["virtual_y_wl"], c["beta_deg"], style, color=colour, lw=1.2)
            if layout == "inline":
                peak = int(np.argmax(c["beta_deg"]))
                angle.annotate(
                    f"{rng:.0f} m",
                    (c["virtual_y_wl"][peak], c["beta_deg"][peak]),
                    textcoords="offset points",
                    xytext=(-6, 2),
                    ha="right",
                    fontsize=8.5,
                    color=MUTED,
                    va="center",
                )
    angle.set_xlabel(VIRTUAL_LABEL)
    angle.set_ylabel(r"bistatic angle $\beta$ (deg)")
    angle.set_title("(d) Bistatic angle per channel, target on boresight at 3, 5, 7 m")
    angle.legend(handles=legend_handles(), loc="upper left")
    fig.savefig(out / "layouts.png")
    plt.close(fig)


def figure_channels(out, quantity, ylabel, name, title, targets=TARGETS):
    """One quantity per channel at f0: rows ranges, columns targets, azimuth 0."""
    e0 = export(targets[0][2], "inline", 0, targets[0][3])
    ranges = ranges_of(e0)
    fig, axes = plt.subplots(
        len(ranges),
        len(targets),
        figsize=(3.6 * len(targets), 2.5 * len(ranges)),
        constrained_layout=True,
        sharex=True,
        sharey=True,  # one scale for all targets and ranges: small variations look small
        squeeze=False,
    )
    for column, (_, label, design, roll) in enumerate(targets):
        for row, rng in enumerate(ranges):
            ax = axes[row, column]
            for layout, _, colour, style in LAYOUTS:
                c = channel_products(export(design, layout, 0, roll), row)
                ax.plot(c["virtual_y_wl"], c[quantity], style, color=colour, marker=".", ms=4)
            ax.set_title(f"{label}\nat {rng:.0f} m" if row == 0 else f"at {rng:.0f} m", fontsize=9)
            if column == 0:
                ax.set_ylabel(ylabel)
            ax.xaxis.set_major_locator(MultipleLocator(2))
            if row == len(ranges) - 1:
                ax.set_xlabel(VIRTUAL_LABEL)
    axes[0, -1].legend(handles=legend_handles(), loc="best", fontsize=8)
    fig.suptitle(f"{title} (9.4 GHz, target on boresight)", color=INK, fontsize=11)
    fig.savefig(out / name)
    plt.close(fig)


def figure_cuts(out, cuts, model, key, label, band=True, window="taylor35"):
    _, _, design, roll = next(t for t in TARGETS if t[0] == key)
    e = export(design, "inline", 0, roll)
    ranges = ranges_of(e)
    fig, axes = plt.subplots(
        len(ranges), len(AZIMUTHS), figsize=(11, 2.6 * len(ranges)), constrained_layout=True,
        sharex=True, sharey=True, squeeze=False,
    )  # fmt: skip
    for row, rng in enumerate(ranges):
        for column, azimuth in enumerate(AZIMUTHS):
            ax = axes[row, column]
            for layout, _, colour, style in LAYOUTS:
                cut = np.abs(cuts[(key, layout, azimuth, row, model, window, band)])
                ax.plot(AZIMUTH_GRID, 20 * np.log10(cut / cut.max()), style, color=colour, lw=1.3)
            ax.set_title(f"target at {rng:.0f} m, azimuth {azimuth}°", fontsize=9.5)
            ax.set_ylim(-50, 1)
            ax.set_xlim(-90, 90)
            if column == 0:
                ax.set_ylabel("beampattern (dB re peak)")
            if row == len(ranges) - 1:
                ax.set_xlabel("azimuth (deg)")
    axes[0, -1].legend(handles=legend_handles(), loc="upper right", fontsize=8)
    tag, model_text = PROCESSING[model]
    weights = "Taylor −35 dB" if window else "uniform"
    frequencies = "coherent over 7.4–11.4 GHz at the peak range" if band else "9.4 GHz"
    fig.suptitle(
        f"{label}: azimuth cut, {model_text}\n{weights}, {frequencies}",
        color=INK,
        fontsize=10.5,
    )
    fig.savefig(out / f"azimuth_cuts_{tag}_{key}.png")
    plt.close(fig)


METRIC_ROWS = (
    ("mismatch_loss_db", ("uniform", "f0"), "mismatch loss (dB)\nuniform, 9.4 GHz"),
    ("psl_db", ("taylor35", "band"), "peak sidelobe (dB re peak)\nTaylor, band"),
    ("bias_deg", ("uniform", "band"), "peak − target azimuth (deg)\nuniform, band"),
)


def metric_values(metrics, metric, weights, frequencies, **case):
    """(ranges, values) of one metric, in the order of the rows (one per range)."""
    selected = [
        m
        for m in metrics
        if m["weights"] == weights
        and m["frequencies"] == frequencies
        and all(m[k] == v for k, v in case.items())
    ]
    return [m["range_m"] for m in selected], [round(m[metric], 3) + 0.0 for m in selected]


def figure_metrics(out, metrics, model):
    """
    Metrics against range, one row per metric on one scale for all targets and for both
    processing types (`metrics_vs_range_far.png` and `_backprojection.png` share it).
    """
    tag, model_text = PROCESSING[model]
    fig, axes = plt.subplots(
        len(METRIC_ROWS), len(TARGETS), figsize=(3.6 * len(TARGETS), 2.6 * len(METRIC_ROWS)),
        constrained_layout=True, sharex=True, sharey="row", squeeze=False,
    )  # fmt: skip
    for row, (metric, (weights, frequencies), ylabel) in enumerate(METRIC_ROWS):
        _, every = metric_values(metrics, metric, weights, frequencies)
        low, high = min(every), max(every)
        pad = max(0.05 * (high - low), 0.05)
        axes[row, 0].set_ylim(low - pad, high + pad)
        axes[row, 0].set_ylabel(ylabel, fontsize=8.5)
        for column, (key, label, *_) in enumerate(TARGETS):
            ax = axes[row, column]
            for layout, _, colour, style in LAYOUTS:
                for azimuth, marker in zip(AZIMUTHS, ("o", "s")):
                    x, y = metric_values(
                        metrics, metric, weights, frequencies,
                        target=key, layout=layout, azimuth_deg=azimuth, processing=tag,
                    )  # fmt: skip
                    ax.plot(
                        x, y, style, color=colour, marker=marker, ms=5,
                        mfc="white" if azimuth else colour,
                    )  # fmt: skip
            if row == 0:
                ax.set_title(label, fontsize=9)
            if row == len(METRIC_ROWS) - 1:
                ax.set_xlabel("target range (m)")
    handles = legend_handles() + [
        plt.Line2D([], [], color=MUTED, marker="o", ls="", label="azimuth 0°"),
        plt.Line2D([], [], color=MUTED, marker="s", mfc="white", ls="", label="azimuth 20°"),
    ]
    fig.legend(handles=handles, loc="outside lower center", ncol=5, fontsize=8.5)
    fig.suptitle(f"Beamforming metrics against range, {model_text}", color=INK)
    fig.savefig(out / f"metrics_vs_range_{tag}.png")
    plt.close(fig)


def figure_maps(out, azimuth=0, variation=0):
    """Range–azimuth images (far-field model, Taylor over channels, Hann over the band)."""
    layouts = LAYOUTS[:2]
    fig, axes = plt.subplots(
        len(TARGETS), len(layouts), figsize=(10, 2.9 * len(TARGETS)), constrained_layout=True,
        squeeze=False,
    )  # fmt: skip
    azimuths = np.arange(-60.0, 60.0 + 1e-9, 0.5)
    for row, (key, label, design, roll) in enumerate(TARGETS):
        for column, (layout, layout_label, *_) in enumerate(layouts):
            e = export(design, layout, azimuth, roll)
            s, tx, rx = ch.channel_matrix(e, variation)
            rng = np.linalg.norm(e.targets[variation])
            ranges = np.arange(rng - 0.6, rng + 0.6 + 1e-9, 0.01)
            rr, aa = np.meshgrid(ranges, azimuths, indexing="ij")
            points = np.stack(
                [rr * np.cos(np.radians(aa)), rr * np.sin(np.radians(aa)), np.zeros_like(rr)], -1
            ).reshape(-1, 3)
            weights = ch.channel_weights(tx, rx, "taylor35")
            hann = np.hanning(len(e.frequencies))[:, None, None]
            image = ch.beamform(s * hann, e.frequencies, tx, rx, points, "far", weights)
            image = 20 * np.log10(np.abs(image.reshape(rr.shape)))
            ax = axes[row, column]
            mesh = ax.pcolormesh(
                azimuths, ranges, image - image.max(), vmin=-40, vmax=0, cmap="Greys_r",
                shading="nearest", rasterized=True,
            )  # fmt: skip
            ax.grid(False)
            ax.set_title(f"{label}, {layout_label}", fontsize=9)
            if column == 0:
                ax.set_ylabel("range (m)")
            if row == len(TARGETS) - 1:
                ax.set_xlabel("azimuth (deg)")
    fig.colorbar(mesh, ax=axes, shrink=0.5, label="dB re image peak")
    fig.suptitle(
        f"Range–azimuth images, far-field processing, target at {rng:.0f} m\n"
        "(Taylor −35 dB over the channels, Hann over 7.4–11.4 GHz)",
        color=INK,
    )
    fig.savefig(out / f"range_azimuth_{rng:.0f}m.png")
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--skip-maps", action="store_true")
    args = parser.parse_args(argv)
    out = RESULTS_DIR
    out.mkdir(parents=True, exist_ok=True)
    print("Tables...")
    metrics, _, cuts = tables(out)
    print("Figures...")
    figure_layouts(out)
    figure_channels(
        out, "amplitude_db", r"$|S|$ (dB re strongest)", "channel_amplitude.png",
        "Channel amplitude",
    )  # fmt: skip
    figure_channels(
        out, "error_far_deg", "phase re far-field model (deg)", "channel_phase_far.png",
        "Channel phase relative to the far-field (virtual-array) model of the beamforming",
    )  # fmt: skip
    figure_channels(
        out, "target_deg", "phase re exact path (deg)",
        "channel_phase_backprojection.png",
        "Channel phase relative to the back-projection model (exact two-way path): the target's "
        "own part",
    )  # fmt: skip
    for key, label, *_ in TARGETS:
        for model in ("far", "exact"):
            figure_cuts(out, cuts, model, key, label)
    for model in ("far", "exact"):
        figure_metrics(out, metrics, model)
    if not args.skip_maps:
        figure_maps(out)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
