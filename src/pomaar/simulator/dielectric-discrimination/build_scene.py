#!/usr/bin/env python3
"""
Builds a dielectric-discrimination scene as a new SBR+ design `DD_<case>` of the project
(x boresight, ISO 8855: x forward, y left, z up; H along y, V along z):

* a dual-polarized Tx site and `--rx-count` dual-polarized Rx sites of parametric beams, built
  by the bistaticity investigation's `create_antennas` (Rx_0 co-located with Tx: monostatic;
  Rx_k at the bistatic angle k bistaticAngle as seen from a boresight target);
* a vertical circular cylinder (radius targetRadius, height targetHeight) centred on TargetCS,
  i.e. on boresight at targetRange, its axis along V;
* the target material `MATERIALS[case]` (common.py): PEC, or a solid dielectric volume whose
  interior SBR+ traces with Snell's law; `sweep` takes the project variables $ddEps and $ddTand.
  With `--coating` the material is instead a one-sided Layered Impedance boundary of one
  infinitely thick layer on a PEC cylinder: a half-space that reflects with the material's
  Fresnel coefficients and transmits nothing (no internal echo, no ray splitting, PEC cost);
  exact for lossy materials whose internal echo the loss removes anyway (wood, concrete);
* with `--ground-height h`: a ground h below the antennas, x from 1.5 m to targetRange + 1.5 m,
  2.4 m wide, with the cylinder standing on it (its base on the ground, height targetHeight),
  which adds the cylinder-ground dihedral (double bounce at the base's range) to the scene.
  `--ground-model slab`: a 100 mm dielectric slab volume (`GROUNDS`; rays split in it, so it
  is slow); `sheet`: a sheet with a hole under the cylinder, PEC or a one-sided half-space
  coating of the `GROUNDS` material (the Ansys road example's asphalt model);
* a conformal surface mesh (SBR+ traces dielectric volumes only on conformal meshes) and the
  reference design's SBR+ setup (73-85 GHz in 20 MHz steps, 4 rays per wavelength, 5 bounces,
  PTD + UTD).

    ansys-vnc exec python src/pomaar/simulator/dielectric-discrimination/build_scene.py pec \
        [--radius 300mm] [--height 5000mm] [--range 3m] [--rx-count 1] [--overwrite]
"""

import argparse
from pathlib import Path
import sys

from ansys.aedt.core import Hfss
from ansys.aedt.core.generic.constants import Plane

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import GROUNDS, MATERIALS, PROJECT_PATH, REFERENCE_DESIGN, design_name  # noqa: E402

from pomaar.simulator.investigation.build_scene import (  # noqa: E402
    assign_tx_rx,
    create_antennas,
    create_setup,
)
from pomaar.simulator.investigation.project import open_project, release, reopen_project  # noqa: E402
from pomaar.simulator.sbr_simulator import TARGET_CS, SbrSimulationManager  # noqa: E402

SWEEP_MATERIAL = "dd_sweep"


def replace_design(desktop, project_app, name, overwrite):
    """(Re)creates the SBR+ design `name` (see the bistaticity `build_scene.replace_design`)."""
    oproject = project_app.oproject
    if name in oproject.GetTopDesignList():
        if not overwrite:
            sys.exit(f"[ERROR] Design '{name}' exists; pass --overwrite to rebuild it.")
        retired = f"{name}Deleted"
        oproject.GetDesign(name).RenameDesignInstance(name, retired)
        oproject.DeleteDesign(retired)
        print(f"Deleted the existing design '{name}'; reopening the project...")
        project_app = reopen_project(desktop, project_app, REFERENCE_DESIGN)
        oproject = project_app.oproject
    oproject.InsertDesign("HFSS", name, "SBR+", "")
    if name not in oproject.GetTopDesignList():
        raise RuntimeError(f"AEDT did not create design '{name}'.")
    app = Hfss(
        project=project_app.project_name, design=name, new_desktop=False, close_on_exit=False
    )
    app.modeler.model_units = "mm"
    return app


def target_material(app, case, table=MATERIALS):
    """The AEDT material name of `case`, created (or updated) as a project material."""
    if case == "sweep":
        existing = app.variable_manager.project_variable_names
        for variable, value in (("$ddEps", "2.5"), ("$ddTand", "0.005")):
            if variable not in existing:
                app[variable] = value
        name, properties = SWEEP_MATERIAL, ("$ddEps", "$ddTand")
    elif table[case] is None:
        return "pec"
    else:
        name, properties = f"dd_{case}", table[case]
    material = app.materials.exists_material(name) or app.materials.add_material(name)
    material.permittivity = properties[0]
    material.dielectric_loss_tangent = properties[1]
    material.conductivity = 0
    return name


def set_mesh(app, slider):
    """Conformal SBR+ surface mesh (no tolerant mesh: required for dielectric volumes)."""
    app.odesign.GetModule("MeshSetup").InitialMeshSettings(
        [
            "NAME:MeshSettings",
            [
                "NAME:GlobalSurfApproximation",
                "CurvedSurfaceApproxChoice:=", "UseSlider",
                "SliderMeshSettings:=", slider,
            ],
            ["NAME:GlobalCurvilinear", "Apply:=", False],
            ["NAME:GlobalModelRes", "UseAutoLength:=", True],
            "MeshMethod:=", "Auto",
            "UseTolerantSBRMesh:=", False,
            "UseDynamicMeshing:=", False,
            "DynamicSurfaceResolution:=", False,
            "UseFlexMeshingForTAUvolumeMesh:=", False,
            "UseAlternativeMeshMethodsAsFallBack:=", True,
            "AllowPhiForLayeredGeometry:=", True,
        ]
    )  # fmt: skip


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("case", choices=list(MATERIALS) + ["sweep"])
    parser.add_argument("--design", default=None, help="Design name (default: DD_<Case>)")
    parser.add_argument("--radius", default="300mm", help="targetRadius (default: 300mm)")
    parser.add_argument("--height", default="5000mm", help="targetHeight (default: 5000mm)")
    parser.add_argument("--range", default="3m", help="targetRange (default: 3m)")
    parser.add_argument("--rx-count", type=int, default=1, help="Rx sites (default: 1)")
    parser.add_argument("--bistatic-angle", default="10deg", help="bistaticAngle (Rx_1, ...)")
    parser.add_argument("--beam-width", default="60deg", help="Both beam widths (default: 60deg)")
    parser.add_argument("--start", default="73GHz")
    parser.add_argument("--stop", default="85GHz")
    parser.add_argument("--step", default="0.02GHz")
    parser.add_argument("--ray-density", type=float, default=4)
    parser.add_argument("--max-bounces", type=int, default=5)
    parser.add_argument("--mesh-slider", type=int, default=5, help="1 (coarse) ... 10 (fine)")
    parser.add_argument("--ground-height", default=None, help="Radar height above a ground slab")
    parser.add_argument("--ground", choices=list(GROUNDS), default="asphalt")
    parser.add_argument("--ground-model", choices=("slab", "sheet"), default="slab")
    parser.add_argument(
        "--coating",
        action="store_true",
        help="Target material as a one-sided half-space coating on a PEC cylinder",
    )
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--project", type=Path, default=PROJECT_PATH)
    args = parser.parse_args(argv)

    name = args.design or design_name(args.case)
    if args.coating and MATERIALS.get(args.case) is None:
        sys.exit("[ERROR] --coating needs a dielectric material.")
    desktop, reference = open_project(REFERENCE_DESIGN, args.project)
    try:
        app = replace_design(desktop, reference, name, args.overwrite)
        for variable, value in (
            ("verticalBeamWidth", args.beam_width),
            ("horizontalBeamWidth", args.beam_width),
            ("spacingHV", "0mm"),
            ("bistaticAngle", args.bistatic_angle),
            ("rxAim", "1"),
            ("targetRadius", args.radius),
            ("targetHeight", args.height),
        ):
            app[variable] = value

        manager = SbrSimulationManager(str(app.project_file), REFERENCE_DESIGN, name, boresight="x")
        manager.sbr_app = app
        manager.create_coordinate_systems(target_range=args.range, create_antenna_cs=False)

        material = target_material(app, args.case)
        coating, material = (material, "pec") if args.coating else (None, material)
        modeler = app.modeler
        if args.ground_height is None:
            modeler.set_working_coordinate_system(TARGET_CS)
            # TargetCS: local z away from the radar, x along H, so local y is the vertical (V)
            target = modeler.create_cylinder(
                "Y",
                ["0mm", "-targetHeight/2", "0mm"],
                "targetRadius",
                "targetHeight",
                num_sides=0,
                name="Target",
                material=material,
            )
        else:
            app["groundHeight"] = args.ground_height
            modeler.set_working_coordinate_system("Global")
            target = modeler.create_cylinder(
                "Z",
                ["targetRange", "0mm", "-groundHeight"],
                "targetRadius",
                "targetHeight",
                num_sides=0,
                name="Target",
                material=material,
            )
            ground_material = target_material(app, args.ground, GROUNDS)
            if args.ground_model == "slab":
                ground = modeler.create_box(
                    ["1500mm", "-1200mm", "-groundHeight-100mm"],
                    ["targetRange", "2400mm", "100mm"],
                    name="Ground",
                    material=ground_material,
                )
            else:
                ground = modeler.create_rectangle(
                    Plane.XY,
                    ["1500mm", "-1200mm", "-groundHeight"],
                    ["targetRange", "2400mm"],
                    name="Ground",
                )
                # a hole under the cylinder, so that no two faces overlap
                modeler.subtract(ground.name, target.name, keep_originals=True)
                if ground_material == "pec":
                    app.assign_perfect_e(ground.name, name="GroundPerfectE")
                else:
                    app.assign_layered_impedance(
                        ground.name,
                        is_two_side=False,
                        material=ground_material,
                        thickness=["Infinite"],  # a list: PyAEDT takes a bare string as 8 layers
                        name="GroundHalfSpace",
                    )
            print(
                f"Ground {args.ground_model} '{ground.name}' ({ground_material}) at -groundHeight"
            )
        modeler.set_working_coordinate_system("Global")
        if target is None or target.material_name.lower() != material.lower():
            raise RuntimeError(f"Target not created with material '{material}'.")
        if coating:
            app.assign_layered_impedance(
                target.name,
                is_two_side=False,
                material=coating,
                thickness=["Infinite"],  # a list: PyAEDT takes a bare string as 8 layers
                name="TargetHalfSpace",
            )
            material = f"{coating} (half-space coating on PEC)"

        sites = create_antennas(app, args.rx_count)
        tx, rx = assign_tx_rx(app)
        solution = create_setup(
            app, args.start, args.stop, args.step, args.ray_density, args.max_bounces
        )
        set_mesh(app, args.mesh_slider)
        modeler.set_working_coordinate_system("Global")
        app.save_project()
        print(f"Built '{name}': target material '{material}', sites {sites}")
        print(f"Tx {tx} -> Rx {rx}; setup '{solution}'; mesh slider {args.mesh_slider}")
    finally:
        release(desktop)


if __name__ == "__main__":
    main()
