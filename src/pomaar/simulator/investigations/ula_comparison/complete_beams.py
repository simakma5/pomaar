#!/usr/bin/env python3
"""
Completes the antenna set of the single-polarized ULA scene: one parametric beam in every
element CS `Tx<k>CS`, `Rx<k>CS` that has none yet, then every Tx port transmits to every Rx
port. `--remove V` first deletes the beams of that polarization (the scenes had a V and an H beam
per element until 2026-11-12).

    ansys-vnc exec python src/pomaar/simulator/investigations/ula_comparison/complete_beams.py \
        [--design ula_comparison] [--remove V] [--only Tx2CS ...] [--no-tx-rx]

The beams copy the form of the user's GUI-made `Tx1H`: component `<site>H` (AEDT names the
instance `<site>H1` and its port `<site>H1_p1`, which `parse_port` reads as (role, 'H', site)),
linearly polarized along y, size 0.1 mm, 50 ohm, far-field representation, and the beam widths
(`beamWidthV` in the vertical plane, `beamWidthH` in the horizontal one) as
component-local design parameters `beamWidthV`/`beamWidthH` mapped to the design variables
of the same name, and a fresh definition identifier. (PyAEDT's `create_sbr_antenna` would write
the expressions straight into the definition, without that mapping.)
"""

import argparse
import re
import uuid

from pomaar.simulator.array_templates import parse_port
from pomaar.simulator.investigations.ula_comparison.project import PROJECT_PATH, TEMPLATE_DESIGN
from pomaar.simulator.tools import sbr_scene
from pomaar.simulator.tools.session import open_project, release

# the array is single-polarized: one beam per element, its E field along y (AEDT: Horizontal)
POLARIZATION, POLARIZATION_NAME = "H", "Horizontal"
BEAM_WIDTHS = ("beamWidthV", "beamWidthH")
SITE_CS = re.compile(r"^((?:Tx|Rx)\d+)CS$")


def parametric_beam_arguments(name, cs, polarization, defaults):
    """InsertNativeComponent arguments of one parametric beam in the GUI's form."""
    local_variables = ["NAME:LocalVariables"]
    for variable in BEAM_WIDTHS:
        local_variables += ["VariableProp:=", [variable, "D", "", defaults[variable]]]
    return [
        "NAME:InsertNativeComponentData",
        "TargetCS:=", cs,
        "SubmodelDefinitionName:=", name,
        ["NAME:ComponentPriorityLists"],
        "NextUniqueID:=", 0,
        "MoveBackwards:=", False,
        "DatasetType:=", "ComponentDatasetType",
        ["NAME:DatasetDefinitions"],
        [
            "NAME:BasicComponentInfo",
            "ComponentName:=", name,
            "Company:=", "",
            "Company URL:=", "",
            "Model Number:=", "",
            "Help URL:=", "",
            "Version:=", "1.0",
            "Notes:=", "",
            "IconType:=", "Parametric Beam",
        ],
        ["NAME:GeometryDefinitionParameters", ["NAME:VariableOrders"]],
        ["NAME:DesignDefinitionParameters", local_variables, ["NAME:VariableOrders"]],
        ["NAME:MaterialDefinitionParameters", ["NAME:VariableOrders"]],
        "DefReferenceCSID:=", 1,
        "MapInstanceParameters:=", "DesignVariable",
        "UniqueDefinitionIdentifier:=", str(uuid.uuid4()),
        "OriginFilePath:=", "",
        "IsLocal:=", False,
        "ChecksumString:=", "",
        "ChecksumHistory:=", [],
        "VersionHistory:=", [],
        [
            "NAME:NativeComponentDefinitionProvider",
            "Type:=", "Parametric Beam",
            "Unit:=", "mm",
            "Version:=", 0,
            "Is Parametric Array:=", False,
            "Size:=", "0.1mm",
            "MatchedPortImpedance:=", "50ohm",
            "Polarization:=", polarization,
            "Representation:=", "Far Field",
            "Vertical BeamWidth:=", "beamWidthV",
            "Horizontal BeamWidth:=", "beamWidthH",
        ],
        [
            "NAME:InstanceParameters",
            "GeometryParameters:=", "",
            "MaterialParameters:=", "",
            "DesignParameters:=", " ".join(f"{v}='{v}'" for v in BEAM_WIDTHS),
        ],
    ]  # fmt: skip


def site_key(site):
    """Tx before Rx, then by index: ('Tx', 2) < ('Tx', 10) < ('Rx', 1)."""
    return (site[:2] != "Tx", int(site[2:]))


def remove_beams(app, polarization):
    """Deletes every beam of `polarization` ('V' or 'H'); returns the deleted instances."""
    instances = [
        port.removesuffix("_p1")
        for port in sbr_scene.sbr_ports(app)
        if (parsed := parse_port(port)) and parsed[1] == polarization
    ]
    if instances:
        app.modeler.oeditor.Delete(["NAME:Selections", "Selections:=", ",".join(instances)])
    return instances


def add_missing_beams(app, only=None):
    """Creates the beam of every element CS without one; returns the new components."""
    sites = sorted(
        (m[1] for cs in app.modeler.coordinate_systems if (m := SITE_CS.match(cs.name))),
        key=site_key,
    )
    existing = set(sbr_scene.sbr_ports(app))
    defaults = {v: app.variable_manager.variables[v].expression for v in BEAM_WIDTHS}
    created = []
    for site in sites:
        if only and f"{site}CS" not in only:
            continue
        name = f"{site}{POLARIZATION}"
        if f"{name}1_p1" in existing:
            continue
        instance = app.modeler.oeditor.InsertNativeComponent(
            parametric_beam_arguments(name, f"{site}CS", POLARIZATION_NAME, defaults)
        )
        app.modeler.set_working_coordinate_system("Global")
        print(f"  {instance} ({POLARIZATION_NAME}) in {site}CS")
        created.append(instance)
    return created


def assign_tx_rx(app):
    """Every Tx port transmits to every Rx port, ordered by site."""
    return sbr_scene.assign_tx_rx(app, lambda port: site_key(parse_port(port)[2]))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--design", default=TEMPLATE_DESIGN)
    parser.add_argument("--remove", choices=("V", "H"), default=None, help="Delete these beams")
    parser.add_argument("--only", nargs="+", default=None, metavar="CS", help="Only these CSs")
    parser.add_argument("--no-tx-rx", action="store_true", help="Leave the Tx/Rx pairs alone")
    args = parser.parse_args(argv)

    desktop, app = open_project(args.design, PROJECT_PATH)
    try:
        app.modeler.set_working_coordinate_system("Global")
        if args.remove:
            removed = remove_beams(app, args.remove)
            print(f"Deleted {len(removed)} {args.remove} beams: {removed}")
        created = add_missing_beams(app, args.only)
        print(f"Created {len(created)} beams.")
        if not args.no_tx_rx:
            tx, rx = assign_tx_rx(app)
            print(f"Tx/Rx: {len(tx)} Tx ports -> {len(rx)} Rx ports each")
            print(f"  Tx {tx}\n  Rx {rx}")
        app.save_project()
    finally:
        release(desktop)


if __name__ == "__main__":
    main()
