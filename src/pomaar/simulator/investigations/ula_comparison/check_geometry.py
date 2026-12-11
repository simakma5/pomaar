#!/usr/bin/env python3
"""
Checks the element positions of a ULA design against `geometry.element_positions`: for each
layout, every beam footprint's bounding-box centre as AEDT places it (`GetObjectBoundingBox`).
The design's nominal layout variables are restored afterwards.

    ansys-vnc exec python src/pomaar/simulator/investigations/ula_comparison/check_geometry.py \
        [--design ula_comparison]
"""

import argparse

import numpy as np

from pomaar.simulator.investigations.ula_comparison.geometry import element_positions
from pomaar.simulator.investigations.ula_comparison.project import PROJECT_PATH, TEMPLATE_DESIGN
from pomaar.simulator.tools.session import open_project, release

LAYOUTS = (("0", "2*centreWavelength"), ("1", "2*centreWavelength"), ("1", "4*centreWavelength"))
VARIABLES = (
    "countTx",
    "countRx",
    "spacingTx",
    "spacingRx",
    "gapTxRxAzimuth",
    "gapTxRxElevation",
    "layoutStacked",
)


def footprint_centres(app):
    """{'Tx1H': [x, y, z], ...} (m) of every beam footprint '<site>H_Footprint'."""
    centres = {}
    for name in app.modeler.oeditor.GetObjectsInGroup("Non Model"):
        if name.endswith("_Footprint"):
            box = [float(c) for c in app.modeler.oeditor.GetObjectBoundingBox(name)]
            centres[name[: -len("_Footprint")]] = [
                (lo + hi) / 2e3 for lo, hi in zip(box[:3], box[3:])
            ]
    return centres


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--design", default=TEMPLATE_DESIGN)
    args = parser.parse_args(argv)

    desktop, app = open_project(args.design, PROJECT_PATH)
    nominal = {
        n: app.variable_manager.variables[n].expression
        for n in ("layoutStacked", "gapTxRxElevation")
    }
    worst = 0.0
    try:
        for stacked, height in LAYOUTS:
            app["layoutStacked"], app["gapTxRxElevation"] = stacked, height
            evaluated = {n: app.variable_manager.variables[n].evaluated_value for n in VARIABLES}
            expected = element_positions(evaluated)
            centres = footprint_centres(app)
            if len(centres) != len(expected):
                raise RuntimeError(f"{len(centres)} footprints for {len(expected)} elements")
            error = max(
                np.max(np.abs(np.subtract(c, expected[name[:-1]]))) for name, c in centres.items()
            )
            worst = max(worst, error)
            print(
                f"layoutStacked {stacked}, gapTxRxElevation {height}: max |AEDT - formula| "
                f"{error * 1e6:.3f} um over {len(centres)} beams"
            )
            for name in ("Tx1H", "Tx8H", "Rx1H", "Rx4H"):
                print(f"  {name}: " + ", ".join(f"{c * 1e3:8.2f}" for c in centres[name]) + " mm")
    finally:
        for name, expression in nominal.items():
            app[name] = expression
        app.save_project()
        release(desktop)
    print("PASS" if worst < 1e-6 else f"FAIL: {worst * 1e3:.3f} mm")


if __name__ == "__main__":
    main()
