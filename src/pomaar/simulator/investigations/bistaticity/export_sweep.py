#!/usr/bin/env python3
"""
Exports the solved `bistaticAngle` sweep of an investigation design once per combination of the
other swept variables (rxAim, targetRoll, ...), which are set as nominal values first:

    ansys-vnc exec python src/pomaar/simulator/investigations/bistaticity/export_sweep.py \
        MultiRxDihedral \
        --fixed rxAim 0 1 --fixed targetRoll 0deg 45deg

Each export (<exports>/<design>_<var><value>...npz) carries the scene geometry in its
metadata, in the ISO frame of the scene (x boresight, y left, z up), per variation:
`positions_m` {port: [[x, y, z], ...]} and `target_m` [[x, y, z], ...] (see `scene_geometry`).
"""

import argparse
import itertools
import json
import re

import numpy as np

from pomaar.simulator.array_templates import parse_port
from pomaar.simulator.investigations.bistaticity.project import EXPORTS_DIR, PROJECT_PATH
from pomaar.simulator.sbr_results import export_sbr_parametric_sweep
from pomaar.simulator.tools.session import add_project_argument, open_project, release
from pomaar.simulator.tools.values import aedt_value


def pair_geometry(port, variables):
    """
    Phase-centre position (m, ISO frame) of a port of `build_scene --layout pairs`: base
    b = 2 targetRange tan(pairAngle / 2), gap g = gapRatio b; split pairs A (V) and B (H),
    co-located reference pair R.
    """
    role, _, key = parse_port(port)
    base = (
        2
        * aedt_value(variables["targetRange"])
        * np.tan(np.radians(aedt_value(variables["pairAngle"])) / 2)
    )
    gap = aedt_value(variables["gapRatio"]) * base
    y = {
        ("Tx", "A"): gap / 2 + base,
        ("Rx", "A"): gap / 2,
        ("Tx", "B"): -gap / 2,
        ("Rx", "B"): -gap / 2 - base,
        ("Tx", "R"): base / 2,
        ("Rx", "R"): -base / 2,
    }[(role, key.strip("_").split("_")[1])]
    return [0.0, y, 0.0]


def scene_geometry(port, variables):
    """
    Phase-centre position (m, ISO frame) of a port of `build_scene`'s scene: the Tx site at the
    origin, Rx site k at y = targetRange tan(k bistaticAngle), H at z = +spacingHV/2 and V at
    -spacingHV/2 (the split-pair layout: `pair_geometry`).
    """
    if "pairAngle" in variables:
        return pair_geometry(port, variables)
    role, pol, key = parse_port(port)
    k = int(key.strip("_").split("_")[1]) if role == "Rx" else 0
    y = aedt_value(variables["targetRange"]) * np.tan(
        np.radians(k * aedt_value(variables["bistaticAngle"]))
    )
    z = (0.5 if pol == "H" else -0.5) * aedt_value(variables["spacingHV"])
    return [0.0, y, z]


def target_position(variables):
    """TargetCS origin (m, ISO frame): range, azimuth from +x towards +y, elevation."""
    r = aedt_value(variables["targetRange"])
    az, el = (
        np.radians(aedt_value(variables["targetAzimuth"])),
        np.radians(aedt_value(variables["targetElevation"])),
    )
    return [r * np.cos(el) * np.cos(az), r * np.cos(el) * np.sin(az), r * np.sin(el)]


def attach_geometry(path, ports):
    data = dict(np.load(path))
    metadata = json.loads(str(data["metadata"]))
    nominal = dict(metadata["nominal_variables"])
    positions = {port: [] for port in ports}
    targets = []
    for angle in data["sweep_values"]:
        variables = {**nominal, metadata["sweep_variable"]: f"{angle}deg"}
        for port in ports:
            positions[port].append(scene_geometry(port, variables))
        targets.append(target_position(variables))
    metadata.update(frame="ISO 8855 (x boresight)", positions_m=positions, target_m=targets)
    data["metadata"] = json.dumps(metadata)
    np.savez(path, **data)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("design")
    parser.add_argument("--fixed", nargs="+", action="append", default=[], metavar="VAR VALUES")
    parser.add_argument("--sweep-variable", default="bistaticAngle")
    add_project_argument(parser, PROJECT_PATH)
    args = parser.parse_args(argv)

    names = [f[0] for f in args.fixed]
    combinations = list(itertools.product(*[f[1:] for f in args.fixed])) or [()]
    desktop, app = open_project(args.design, args.project)
    try:
        for combination in combinations:
            for name, setting in zip(names, combination):
                app[name] = setting
            app.save_project()
            label = "_".join(
                f"{name}{re.sub(r'[^0-9.]', '', setting)}"
                for name, setting in zip(names, combination)
            )
            path = EXPORTS_DIR / f"{args.design}{'_' + label if label else ''}.npz"
            _, _, _, expressions = export_sbr_parametric_sweep(
                app, str(path), sweep_variable=args.sweep_variable
            )
            ports = sorted({p for e in expressions for p in re.findall(r"[\w:]+", e)[1:]})
            attach_geometry(path, ports)
            print(f"  + geometry of {len(ports)} ports")
    finally:
        release(desktop)


if __name__ == "__main__":
    main()
