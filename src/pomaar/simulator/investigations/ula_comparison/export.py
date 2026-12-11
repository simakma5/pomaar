#!/usr/bin/env python3
"""
Exports the scattered solution of a ULA design to <exports>/<name>.npz, over one swept variable
(targetRange by default) with the other variables set by --set, optionally solving the nominal
variation first:

    ansys-vnc exec python src/pomaar/simulator/investigations/ula_comparison/export.py \
        ULATrihedral --name ULATrihedral_inline_az0 \
        --set layoutStacked=0 gapTxRxElevation=63.786mm targetAzimuth=0deg

    ansys-vnc exec python .../export.py ULASphere --name t1_sphere --nominal-solve \
        --sweep-variable none [--ray-density 8]

Besides `export_sbr_parametric_sweep`'s content, the metadata carries the scene in the ISO
frame (m): `elements_m` {'Tx1': [x, y, z], ...}, the beam footprints' positions as AEDT places
them for the set layout (checked against `geometry.element_positions` to 1 um), and
`target_m` per variation (`geometry.target_position`).
"""

import argparse
import json
import time

import numpy as np

from pomaar.simulator.hfss_array_builder import SolveFailedError
from pomaar.simulator.investigations.ula_comparison.check_geometry import (
    VARIABLES,
    footprint_centres,
)
from pomaar.simulator.investigations.ula_comparison.geometry import (
    element_positions,
    target_position,
)
from pomaar.simulator.investigations.ula_comparison.project import EXPORTS_DIR, PROJECT_PATH
from pomaar.simulator.sbr_results import export_sbr_parametric_sweep, scattered_solution
from pomaar.simulator.tools.session import open_project, release


def scene_elements(app):
    """{'Tx1': [x, y, z], ...} (m) from the footprints, checked against the formula."""
    evaluated = {n: app.variable_manager.variables[n].evaluated_value for n in VARIABLES}
    expected = element_positions(evaluated)
    elements = {}
    for beam, centre in footprint_centres(app).items():
        site = beam[:-1]
        if np.max(np.abs(np.subtract(centre, expected[site]))) > 1e-6:
            raise RuntimeError(f"{beam} sits at {centre}, the formula says {expected[site]}.")
        elements.setdefault(site, centre)
    return elements


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("design")
    parser.add_argument("--name", required=True, help="Export name (no extension)")
    parser.add_argument("--set", nargs="*", default=[], metavar="VAR=VALUE")
    parser.add_argument("--sweep-variable", default="targetRange", help="'none': nominal only")
    parser.add_argument("--nominal-solve", action="store_true", help="Solve the nominal first")
    parser.add_argument("--ray-density", type=float, default=None, help="Change the setup's")
    args = parser.parse_args(argv)
    sweep_variable = None if args.sweep_variable == "none" else args.sweep_variable

    desktop, app = open_project(args.design, PROJECT_PATH)
    try:
        for assignment in args.set:
            name, setting = assignment.split("=", 1)
            app[name] = setting
        setup_name = scattered_solution(app).split(" : ")[0]
        if args.ray_density is not None:
            setup = app.get_setup(setup_name)
            setup.props["RayDensityPerWavelength"] = args.ray_density
            setup.update()
            print(f"Ray density {args.ray_density} per wavelength")
        app.save_project()
        if args.nominal_solve:
            start = time.time()
            if not app.analyze_setup(setup_name):
                raise SolveFailedError(f"'{setup_name}' failed; see AEDT's message window.")
            print(f"Solved the nominal variation in {time.time() - start:.0f} s")
            app.save_project()
        elements = scene_elements(app)

        EXPORTS_DIR.mkdir(parents=True, exist_ok=True)
        path = EXPORTS_DIR / f"{args.name}.npz"
        export_sbr_parametric_sweep(app, str(path), sweep_variable=sweep_variable)
        data = dict(np.load(path))
        metadata = json.loads(str(data["metadata"]))
        nominal = dict(metadata["nominal_variables"])
        targets = []
        for sweep_value in data["sweep_values"]:
            variables = dict(nominal)
            if sweep_variable:
                unit = "meter" if sweep_variable == "targetRange" else "deg"
                variables[sweep_variable] = f"{sweep_value}{unit}"
            targets.append(target_position(variables))
        # PyAEDT returns swept values without a unit; targetRange is taken in metres
        ranges = np.linalg.norm(targets, axis=1)
        if not np.all((ranges > 0.5) & (ranges < 50)):
            raise RuntimeError(f"Target ranges {ranges} m: is the sweep unit metres?")
        print(f"  sweep values {list(data['sweep_values'])}, target ranges {list(ranges)} m")
        metadata.update(frame="ISO 8855 (x boresight)", elements_m=elements, target_m=targets)
        data["metadata"] = json.dumps(metadata)
        np.savez(path, **data)
        print(f"  + {len(elements)} element positions, {len(targets)} target positions")
    finally:
        release(desktop)


if __name__ == "__main__":
    main()
