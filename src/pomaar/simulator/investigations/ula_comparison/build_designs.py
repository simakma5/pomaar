#!/usr/bin/env python3
"""
Layout parametrization of the ULA template and the per-target designs built from it.

    # once: the layout switch in the user's design (idempotent)
    ansys-vnc exec python src/pomaar/simulator/investigations/ula_comparison/build_designs.py \
        --fix-template
    # one design per target, a replica of the template plus TargetCS and the target
    ansys-vnc exec python src/pomaar/simulator/investigations/ula_comparison/build_designs.py \
        --build ULATrihedral --target trihedral --size 300mm [--range 5m] [--overwrite]

Layout (`--fix-template`): `layoutStacked` = 0 puts the Tx and Rx arrays side by side along y,
their centroids `baselineInline` = (countTx-1) spacingTx/2 + gapTxRxAzimuth + (countRx-1)
spacingRx/2 apart, so that gapTxRxAzimuth separates the last Tx from the first Rx (inline).
`layoutStacked` = 1 centres both arrays on y = 0 and puts the Tx row at z = -gapTxRxElevation/2
and the Rx row at +gapTxRxElevation/2 (stacked). In both layouts the virtual array t + r is the
same 32-element ULA centred on the origin, which is where TargetCS measures range and azimuth
from.

Replica (`--build`): the template's variables (as expressions), coordinate systems and setup,
the beams and Tx/Rx pairs of `complete_beams`, and TargetCS and the canonical target as
`sbr_simulator` builds them (x boresight; targetSize is the sphere radius, the dihedral's face
edge or the trihedral's corner edge).
"""

import argparse

from pomaar.simulator.frequency_sweeps import setup_sweeps
from pomaar.simulator.hfss_array_builder import saved_setups
from pomaar.simulator.investigations.ula_comparison.complete_beams import (
    add_missing_beams,
    assign_tx_rx,
)
from pomaar.simulator.investigations.ula_comparison.project import PROJECT_PATH, TEMPLATE_DESIGN
from pomaar.simulator.sbr_simulator import SbrSimulationManager
from pomaar.simulator.tools.sbr_scene import create_relative_cs, create_sbr_setup, replace_design
from pomaar.simulator.tools.session import open_project, release

LAYOUT_VARIABLES = (
    ("layoutStacked", "0"),
    ("baselineInline", "(countTx-1)*spacingTx/2+gapTxRxAzimuth+(countRx-1)*spacingRx/2"),
    ("gapTxRxElevation", "2*centreWavelength"),
)
ARRAY_CS_ORIGINS = {
    "TxArrayCS": (
        "0mm",
        "-(1-layoutStacked)*baselineInline/2",
        "-layoutStacked*gapTxRxElevation/2",
    ),
    "RxArrayCS": (
        "0mm",
        "(1-layoutStacked)*baselineInline/2",
        "layoutStacked*gapTxRxElevation/2",
    ),
}
TARGETS = ("sphere", "dihedral", "trihedral")


def fix_template(app):
    """Sets the layout variables and the array CS origins of the template (idempotent)."""
    for name, expression in LAYOUT_VARIABLES:
        app[name] = expression
        print(f"  {name} = {expression}")
    for cs, (x, y, z) in ARRAY_CS_ORIGINS.items():
        app.modeler.oeditor.ChangeProperty(
            [
                "NAME:AllTabs",
                [
                    "NAME:Geometry3DCSTab",
                    ["NAME:PropServers", cs],
                    ["NAME:ChangedProps", ["NAME:Origin", "X:=", x, "Y:=", y, "Z:=", z]],
                ],
            ]
        )
        print(f"  {cs} origin ({x}, {y}, {z})")


def template_variables(app):
    """[(name, expression)] of the template's design variables, in AEDT's order."""
    expressions = {n: v.expression for n, v in app.variable_manager.design_variables.items()}
    order = [n for n in app.odesign.GetVariables() if n in expressions]
    return [(n, expressions[n]) for n in order + sorted(set(expressions) - set(order))]


def template_coordinate_systems(app):
    """
    [(name, reference, origin, (phi, theta, psi))] of the template's relative CSs, every CS
    after its reference.
    """
    systems = {}
    for cs in app.modeler.coordinate_systems:
        if cs.props.get("Mode") != "Euler Angle ZYZ":
            raise ValueError(f"CS '{cs.name}' is not an Euler ZYZ CS ({cs.props.get('Mode')}).")
        origin = [cs.props[f"Origin{axis}"] for axis in "XYZ"]
        angles = (cs.props["Phi"], cs.props["Theta"], cs.props["Psi"])
        systems[cs.name] = (cs.ref_cs, origin, angles)
    ordered, placed = [], {"Global"}
    while len(ordered) < len(systems):
        ready = [n for n, s in systems.items() if n not in placed and s[0] in placed]
        if not ready:
            raise ValueError(f"Unresolvable CS references: {set(systems) - placed}")
        for name in ready:
            ordered.append((name, *systems[name]))
            placed.add(name)
    return ordered


def build(desktop, template, args):
    variables = template_variables(template)
    systems = template_coordinate_systems(template)
    (setup,) = saved_setups(template).values()
    (sweep,) = setup_sweeps(setup).values()
    template, app = replace_design(desktop, template, args.build, args.overwrite, TEMPLATE_DESIGN)

    for name, expression in variables:
        app[name] = expression
    print(f"Variables: {', '.join(n for n, _ in variables)}")
    for name, reference, origin, angles in systems:
        create_relative_cs(app, name, origin, angles, reference)
    print(f"CSs: {', '.join(s[0] for s in systems)}")
    beams = add_missing_beams(app)
    tx, rx = assign_tx_rx(app)
    print(f"{len(beams)} beams; {len(tx)} Tx ports -> {len(rx)} Rx ports each")

    manager = SbrSimulationManager(
        str(app.project_file), TEMPLATE_DESIGN, args.build, boresight="x"
    )
    manager.sbr_app = app
    manager.create_coordinate_systems(
        target_range=args.range,
        target_azimuth=args.azimuth,
        target_roll=args.roll,
        create_antenna_cs=False,
    )
    manager.create_target(target_type=args.target, size=args.size)
    solution = create_sbr_setup(
        app,
        sweep["RangeStart"],
        sweep["RangeEnd"],
        sweep["RangeStep"],
        setup["RayDensityPerWavelength"],
        setup["MaxNumberOfBounces"],
    )
    app.modeler.set_working_coordinate_system("Global")
    app.save_project()
    print(f"Built '{args.build}': {args.target}, targetSize {args.size}; setup '{solution}'")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--fix-template", action="store_true")
    action.add_argument("--build", metavar="DESIGN", help="Name of the SBR+ design to create")
    parser.add_argument("--target", choices=TARGETS, default="trihedral")
    parser.add_argument("--size", default="300mm", help="targetSize (default: 300mm)")
    parser.add_argument("--range", default="5m", help="targetRange (default: 5m)")
    parser.add_argument("--azimuth", default="0deg", help="targetAzimuth (default: 0deg)")
    parser.add_argument("--roll", default="0deg", help="targetRoll (default: 0deg)")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args(argv)

    desktop, template = open_project(TEMPLATE_DESIGN, PROJECT_PATH)
    try:
        if args.fix_template:
            fix_template(template)
            template.save_project()
        else:
            build(desktop, template, args)
    finally:
        release(desktop)


if __name__ == "__main__":
    main()
