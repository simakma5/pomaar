"""
Building blocks of hand-built SBR+ scenes in an existing project (native AEDT calls; see the
CLAUDE.md pitfalls), shared by the investigations:

* `replace_design`: a new, empty SBR+ design, replacing one of the same name;
* `create_relative_cs`, `create_parametric_beam`: a CS (Euler ZYZ) and an ideal parametric-beam
  antenna in it, whose beam widths are the design variables `verticalBeamWidth` and
  `horizontalBeamWidth` written into the definition;
* `create_ladder_antennas`: the multi-receiver ladder of the bistaticity study (one Tx site,
  Rx sites at the bistatic angles k bistaticAngle of a boresight target);
* `sbr_ports`, `assign_tx_rx`: every Tx port transmits to every Rx port;
* `create_sbr_setup`: an SBR+ setup with one linear frequency sweep;
* `set_initial_mesh`: the surface-approximation slider and the mesh options.
"""

import sys

from ansys.aedt.core import Hfss

from pomaar.simulator.array_templates import parse_port
from pomaar.simulator.frequency_sweeps import native_sweep_arguments
from pomaar.simulator.sbr_simulator import _euler_zyz_cs_args
from pomaar.simulator.tools.session import reopen_project

POLARIZATIONS = {"H": "Horizontal", "V": "Vertical"}


def replace_design(desktop, app, name, overwrite, keep_design):
    """
    (Re)creates the SBR+ design `name` in the project of `app` with native calls; returns
    (an app for `keep_design`, the new design's app). An existing design is replaced only with
    `overwrite`: it is renamed and deleted, and the project reopened before the name is used
    again (AEDT keeps a deleted design's result files open; `reopen_project`).
    """
    oproject = app.oproject
    if name in oproject.GetTopDesignList():
        if not overwrite:
            sys.exit(f"[ERROR] Design '{name}' exists; pass --overwrite to rebuild it.")
        retired = f"{name}Deleted"
        oproject.GetDesign(name).RenameDesignInstance(name, retired)
        oproject.DeleteDesign(retired)
        print(f"Deleted the existing design '{name}'; reopening the project...")
        app = reopen_project(desktop, app, keep_design)
        oproject = app.oproject
    oproject.InsertDesign("HFSS", name, "SBR+", "")
    if name not in oproject.GetTopDesignList():
        raise RuntimeError(f"AEDT did not create design '{name}'.")
    new = Hfss(project=app.project_name, design=name, new_desktop=False, close_on_exit=False)
    new.modeler.model_units = "mm"
    return app, new


def create_relative_cs(app, name, origin, angles, reference="Global"):
    """A relative CS `name` in `reference` (origin [x, y, z], Euler ZYZ angles); Global works."""
    app.modeler.set_working_coordinate_system(reference)
    app.modeler.oeditor.CreateRelativeCS(
        _euler_zyz_cs_args(origin, angles), ["NAME:Attributes", "Name:=", name]
    )
    app.modeler.set_working_coordinate_system("Global")


def create_parametric_beam(app, name, cs, polarization):
    """An SBR+ parametric beam (`polarization` 'H' or 'V') in `cs`; returns its instance name."""
    antenna = app.create_sbr_antenna(
        app.SbrAntennas.ParametricBeam,
        target_cs=cs,
        parameters={
            "Size": "0.1mm",
            "Polarization": POLARIZATIONS[polarization],
            "Vertical BeamWidth": "verticalBeamWidth",
            "Horizontal BeamWidth": "horizontalBeamWidth",
        },
        name=name,
    )
    return antenna.name


def ladder_site_names(rx_count):
    return ["Tx"] + [f"Rx_{k}" for k in range(rx_count)]


def create_ladder_antennas(app, rx_count):
    """
    Dual-polarized parametric-beam sites of the multi-receiver ladder; returns
    {site: {pol: instance}}. Tx at the origin, Rx_0 co-located with it (monostatic) and Rx_k at
    y = targetRange tan(k bistaticAngle), turned by yaw -rxAim k bistaticAngle; H at
    z = +spacingHV/2 and V at -spacingHV/2 in every site. Needs those design variables.
    """
    sites = {}
    for k, site in enumerate(ladder_site_names(rx_count)):
        index = k - 1  # Rx index; -1 for the Tx site
        y = "0mm" if index <= 0 else f"targetRange*tan({index}*bistaticAngle)"
        yaw = "0deg" if index <= 0 else f"-rxAim*{index}*bistaticAngle"
        sites[site] = {}
        for pol, z in (("H", "spacingHV/2"), ("V", "-spacingHV/2")):
            cs = f"{site}_{pol}_CS"
            create_relative_cs(app, cs, ["0mm", y, z], [yaw, "0deg", "0deg"])
            sites[site][pol] = create_parametric_beam(app, f"{site}_{pol}", cs, pol)
    return sites


def sbr_ports(app):
    """The design's antenna ports without PyAEDT's mode suffix (':1')."""
    # SetSBRTxRxSettings silently ignores ports given with the suffix
    return [name.split(":")[0] for name in app.excitation_names]


def assign_tx_rx(app, key=None):
    """
    Every Tx port transmits to every Rx port (roles from `parse_port`), in AEDT's port order or
    sorted by `key(port)`; returns (tx ports, rx ports).
    """
    ports = sbr_ports(app)
    parsed = {port: parse_port(port) for port in ports}
    if unknown := [port for port, p in parsed.items() if p is None]:
        raise ValueError(f"Cannot tell Tx/Rx and H/V from {unknown}.")
    if key is not None:
        ports = sorted(ports, key=key)
    tx = [p for p in ports if parsed[p][0] == "Tx"]
    rx = [p for p in ports if parsed[p][0] == "Rx"]
    # 'Rx Antennas' is one comma-separated string; a Python list leaves the matrix empty
    args = ["NAME:SBRTxRxSettings"]
    for index, port in enumerate(tx):
        args.append(
            [f"NAME:Tx/Rx List {index}", "Tx Antenna:=", port, "Rx Antennas:=", ",".join(rx)]
        )
    app.oboundary.SetSBRTxRxSettings(args)
    return tx, rx


def create_sbr_setup(app, start, stop, step, ray_density, max_bounces):
    """
    An SBR+ setup (PTD + UTD, no far fields) with one linear sweep; returns '<setup> : <sweep>'
    as AEDT named them.
    """
    ranges = [{"RangeType": "LinearStep", "RangeStart": start, "RangeEnd": stop, "RangeStep": step}]
    analysis = app.oanalysis
    existing = set(analysis.GetSetups())
    analysis.InsertSetup(
        "HfssDriven",
        [
            "NAME:Setup",
            "IsEnabled:=", True,
            ["NAME:MeshLink", "ImportMesh:=", False],
            "IsSbrRangeDoppler:=", False,
            "RayDensityPerWavelength:=", ray_density,
            "MaxNumberOfBounces:=", max_bounces,
            "RadiationSetup:=", "",
            "PTDUTDSimulationSettings:=", "PTD Correction + UTD Rays",
            ["NAME:Sweeps", native_sweep_arguments("Sweep", ranges)],
            "ComputeFarFields:=", False,
        ],
    )  # fmt: skip
    setup = sorted(set(analysis.GetSetups()) - existing)[0]
    return f"{setup} : {list(analysis.GetSweeps(setup))[0]}"


def set_initial_mesh(app, slider, curvilinear=False, tolerant=True):
    """
    The initial (SBR+ surface) mesh: the surface-approximation slider (1 coarse ... 10 fine)
    decides how finely curved targets are faceted. `tolerant=False` gives the conformal mesh
    on which SBR+ traces dielectric volumes.
    """
    app.odesign.GetModule("MeshSetup").InitialMeshSettings(
        [
            "NAME:MeshSettings",
            [
                "NAME:GlobalSurfApproximation",
                "CurvedSurfaceApproxChoice:=", "UseSlider",
                "SliderMeshSettings:=", slider,
            ],
            ["NAME:GlobalCurvilinear", "Apply:=", curvilinear],
            ["NAME:GlobalModelRes", "UseAutoLength:=", True],
            "MeshMethod:=", "Auto",
            "UseTolerantSBRMesh:=", tolerant,
            "UseDynamicMeshing:=", False,
            "DynamicSurfaceResolution:=", False,
            "UseFlexMeshingForTAUvolumeMesh:=", False,
            "UseAlternativeMeshMethodsAsFallBack:=", True,
            "AllowPhiForLayeredGeometry:=", True,
        ]
    )  # fmt: skip
