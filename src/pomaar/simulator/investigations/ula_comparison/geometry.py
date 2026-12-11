"""
Element positions of the ULA scene (pure NumPy; metres, ISO 8855 scene frame: x boresight,
y left, z up), as `build_designs` parametrizes them:

* Tx k (k = 1 ... countTx): y = -(1 - stacked) B/2 - (countTx-1) spacingTx/2 + (k-1) spacingTx,
  z = -stacked h/2;
* Rx k (k = 1 ... countRx): y = (1 - stacked) B/2 - (countRx-1) spacingRx/2 + (k-1) spacingRx,
  z = stacked h/2;

with B = baselineInline = (countTx-1) spacingTx/2 + gapTxRxAzimuth + (countRx-1) spacingRx/2
and h = gapTxRxElevation. Both sites of an element (V and H beam) share its CS.
"""

import numpy as np

from pomaar.simulator.tools.values import aedt_value


def element_positions(variables):
    """
    {'Tx1': [x, y, z], ..., 'Rx1': ...} (m) for evaluated design variables (AEDT values such as
    '15.9465mm', or floats in m).
    """
    v = {name: aedt_value(text) for name, text in variables.items()}
    n_tx, n_rx = int(round(v["countTx"])), int(round(v["countRx"]))
    s_tx, s_rx = v["spacingTx"], v["spacingRx"]
    stacked = v["layoutStacked"]
    baseline = (n_tx - 1) * s_tx / 2 + v["gapTxRxAzimuth"] + (n_rx - 1) * s_rx / 2
    height = v["gapTxRxElevation"]
    positions = {}
    for role, count, spacing, sign in (("Tx", n_tx, s_tx, -1), ("Rx", n_rx, s_rx, 1)):
        for k in range(count):
            y = sign * (1 - stacked) * baseline / 2 - (count - 1) * spacing / 2 + k * spacing
            positions[f"{role}{k + 1}"] = [0.0, y, sign * stacked * height / 2]
    return positions


def target_position(variables):
    """TargetCS origin (m): targetRange along (targetAzimuth, targetElevation) from the origin."""
    r = aedt_value(variables["targetRange"])
    az = np.radians(aedt_value(variables["targetAzimuth"]))
    el = np.radians(aedt_value(variables["targetElevation"]))
    return [r * np.cos(el) * np.cos(az), r * np.cos(el) * np.sin(az), r * np.sin(el)]
