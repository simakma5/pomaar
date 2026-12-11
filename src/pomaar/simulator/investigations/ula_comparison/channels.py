"""
Host-side core of the ULA comparison (pure NumPy): the exports as single-polarized MIMO channel
matrices, the two-way path models and the beamformers.

Conventions:

* S follows AEDT's e^{+jωt}: a two-way path L delays the channel by e^{-jkL} (bistaticity T3:
  every antenna's phase follows its own position). A beamformer therefore applies e^{+jkL}.
* Positions and directions are in the ISO scene frame (x boresight, y left, z up, m). The
  azimuth θ runs from +x towards +y (H), û(θ) = (cos θ, sin θ, 0).
* Channel (i, j) is Tx i and Rx j; its virtual position is v = t_i + r_j (one-way convention)
  and its Tx–Rx baseline d = r_j − t_i.
* Path models of a scatterer at p, at range R = |p| along û from the origin (the virtual
  array's centre):
  * exact: L = |t − p| + |r − p|; beamforming with it is (frequency-domain) back-projection;
  * far field (the virtual-array model): L = 2R − û·(t + r).

  Their difference is (|t⊥|² + |r⊥|²)/(2R) to second order, i.e. |v⊥|²/(4R), the virtual
  array's own Fresnel term (the same in both layouts), plus |d⊥|²/(4R), the error of the
  phase-centre approximation (it depends on the layout).
"""

from dataclasses import dataclass
import json
import re

import numpy as np
from scipy.signal.windows import taylor

from pomaar.simulator.array_templates import parse_port, s_parameter_ports

C0 = 299_792_458.0


@dataclass
class Export:
    """One .npz export: S (variation, channel, frequency) and the scene geometry."""

    s: np.ndarray
    frequencies: np.ndarray
    sweep_values: np.ndarray
    metadata: dict
    channels: list  # per expression: (rx site, tx site)
    elements: dict  # site -> [x, y, z] (m)
    targets: np.ndarray  # (variation, 3) m

    @property
    def nominal(self):
        return self.metadata["nominal_variables"]


def load(path):
    """An export of the single-polarized array (one beam per element; refuses anything else)."""
    data = np.load(path)
    metadata = json.loads(str(data["metadata"]))
    channels, polarizations = [], set()
    for expression in data["expressions"]:
        rx, tx = s_parameter_ports(str(expression))
        (_, rx_pol, rx_site), (_, tx_pol, tx_site) = parse_port(rx), parse_port(tx)
        polarizations |= {rx_pol, tx_pol}
        channels.append((rx_site, tx_site))
    if len(polarizations) != 1 or len(set(channels)) != len(channels):
        raise ValueError(f"{path}: not one beam per element ({sorted(polarizations)}).")
    return Export(
        s=data["s"],
        frequencies=data["frequencies_hz"],
        sweep_values=data["sweep_values"],
        metadata=metadata,
        channels=channels,
        elements={k: np.asarray(v) for k, v in metadata["elements_m"].items()},
        targets=np.asarray(metadata["target_m"]),
    )


def _sites(export, role):
    sites = {site for site in export.elements if site.startswith(role)}
    return sorted(sites, key=lambda s: int(re.sub(r"\D", "", s)))


def channel_matrix(export, variation=0):
    """(S (frequency, tx, rx), tx positions (tx, 3), rx positions (rx, 3))."""
    tx_sites, rx_sites = _sites(export, "Tx"), _sites(export, "Rx")
    s = np.full((len(export.frequencies), len(tx_sites), len(rx_sites)), np.nan, complex)
    for index, (rx_site, tx_site) in enumerate(export.channels):
        s[:, tx_sites.index(tx_site), rx_sites.index(rx_site)] = export.s[variation, index]
    if np.isnan(s).any():
        raise ValueError("Tx/Rx channels missing.")
    tx = np.array([export.elements[site] for site in tx_sites])
    rx = np.array([export.elements[site] for site in rx_sites])
    return s, tx, rx


def exact_paths(tx, rx, points):
    """|t − p| + |r − p| (..., tx, rx) for points (..., 3)."""
    points = np.asarray(points, float)[..., None, None, :]
    return np.linalg.norm(tx[:, None, :] - points, axis=-1) + np.linalg.norm(
        rx[None, :, :] - points, axis=-1
    )


def far_field_paths(tx, rx, points):
    """2|p| − û·(t + r) (..., tx, rx), û = p/|p|: the virtual-array (plane-wave) model."""
    points = np.asarray(points, float)
    r = np.linalg.norm(points, axis=-1)
    u = points / r[..., None]
    v = tx[:, None, :] + rx[None, :, :]
    return 2 * r[..., None, None] - np.einsum("...k,ijk->...ij", u, v)


PATH_MODELS = {"far": far_field_paths, "exact": exact_paths}


def bistatic_angles(tx, rx, point):
    """Bistatic angle (deg) at `point` of every Tx–Rx pair (tx, rx)."""
    a = tx - point
    b = rx - point
    a = a / np.linalg.norm(a, axis=-1, keepdims=True)
    b = b / np.linalg.norm(b, axis=-1, keepdims=True)
    return np.degrees(np.arccos(np.clip(np.einsum("ik,jk->ij", a, b), -1, 1)))


def virtual_order(tx, rx):
    """Flat (tx, rx) channel indices sorted along the virtual array's y (t + r)."""
    v = (tx[:, None, 1] + rx[None, :, 1]).ravel()
    return np.argsort(v, kind="stable")


def channel_weights(tx, rx, window=None):
    """
    Spatial weights (tx, rx) of the virtual array: uniform (`None`) or a Taylor window
    ('taylor35': n̄ = 5, −35 dB) over the channels in virtual order.
    """
    n = len(tx) * len(rx)
    if window is None:
        flat = np.ones(n)
    elif window == "taylor35":
        flat = np.empty(n)
        flat[virtual_order(tx, rx)] = taylor(n, nbar=5, sll=35, norm=False)
    else:
        raise ValueError(f"Unknown window '{window}'.")
    return flat.reshape(len(tx), len(rx))


def azimuth_points(rng, azimuth_deg, z=0.0):
    """Points (len(azimuth), 3) at range `rng` (m) in the plane z."""
    az = np.radians(np.atleast_1d(azimuth_deg))
    return np.stack([rng * np.cos(az), rng * np.sin(az), np.full_like(az, z)], axis=-1)


def beamform(s, frequencies, tx, rx, points, model="far", weights=None, chunk=256):
    """
    Matched-filter response at `points` (n, 3), coherent over the given frequencies,
    normalized to the largest value the weighted sum can reach:

        B(p) = Σ_f Σ_ij w_ij S_ij(f) e^{+j k_f L_ij(p)} / Σ_f Σ_ij w_ij |S_ij(f)|,

    with L the `model` path ('far' or 'exact'). |B| = 1 only if every channel's phase matches
    the model at p, so −20 log10 max|B| is the mismatch loss of the model (the amplitude taper
    excluded). The beampattern is |B| / max |B|.
    """
    weights = np.ones(tx.shape[0:1] + rx.shape[0:1]) if weights is None else weights
    k = 2 * np.pi * np.asarray(frequencies) / C0
    ws = s * weights[None]
    norm = np.sum(np.abs(ws))
    paths = PATH_MODELS[model]
    out = np.empty(len(points), complex)
    for start in range(0, len(points), chunk):
        lengths = paths(tx, rx, points[start : start + chunk])  # (n, tx, rx)
        phase = np.exp(1j * k[None, :, None, None] * lengths[:, None])  # (n, f, tx, rx)
        out[start : start + chunk] = np.einsum("nfij,fij->n", phase, ws)
    return out / norm


def cut_metrics(azimuth_deg, response, true_azimuth_deg):
    """
    Metrics of an azimuth cut B(θ) (`beamform`): the mismatch loss −20 log10 max|B| (dB), the
    peak azimuth and its bias (deg), the −3 dB width (deg), and the peak sidelobe level relative
    to the peak (dB), outside the main lobe bounded by the first minima on either side of it.
    """
    power = 20 * np.log10(np.abs(response))
    peak = int(np.argmax(power))
    left = peak
    while left > 0 and power[left - 1] < power[left]:
        left -= 1
    right = peak
    while right < len(power) - 1 and power[right + 1] < power[right]:
        right += 1
    outside = np.r_[power[:left], power[right + 1 :]]
    above = np.flatnonzero(power >= power[peak] - 3.0)
    lobe = above[(above >= left) & (above <= right)]
    return {
        "mismatch_loss_db": float(-power[peak]),
        "peak_azimuth_deg": float(azimuth_deg[peak]),
        "bias_deg": float(azimuth_deg[peak] - true_azimuth_deg),
        "width_3db_deg": float(azimuth_deg[lobe[-1]] - azimuth_deg[lobe[0]]),
        "psl_db": float(outside.max() - power[peak]) if outside.size else float("nan"),
    }
