#!/usr/bin/env python3
"""
Builds a multi-receiver bistaticity scene as a new SBR+ design of the investigation project
(x boresight, ISO 8855: x forward, y left, z up; H along y, V along z):

* one dual-polarized Tx site at the origin and `--rx-count` dual-polarized Rx sites, all
  parametric beams (`verticalBeamWidth` x `horizontalBeamWidth`);
* Rx site k at y_k = targetRange tan(k bistaticAngle), so that a boresight target sees it at
  the bistatic angle k bistaticAngle (k = 0: monostatic, co-located with the Tx site);
* each Rx turned by yaw -rxAim k bistaticAngle (rxAim = 1: aimed at a boresight target,
  0: on boresight like a real array);
* H at z = +spacingHV/2 and V at z = -spacingHV/2 in every site;
* TargetCS and the canonical target as `sbr_simulator` builds them (or a thin PEC strip along
  H for the polarization-label check, or a square PEC plate of edge targetSize facing the
  radar), and an SBR+ setup like the original design's.

    ansys-vnc exec python src/pomaar/simulator/investigations/bistaticity/build_scene.py \
        MultiRxTrihedral \
        --target trihedral [--rx-count 3] [--bistatic-angle 1deg] [--overwrite]

`--layout pairs` builds the split-pair scene for the differential reflectivity instead: four
single-polarized antennas on the y axis in the order TxV, RxV, (gap), TxH, RxH,

    TxV at y = g/2 + b,  RxV at g/2,  TxH at -g/2,  RxH at -g/2 - b,

with the pair base b = 2 targetRange tan(pairAngle / 2) and the gap g = gapRatio b, so that VV
and HH are each measured by one pair of base b (bistatic angle about pairAngle) whose bisectors
lie (b + g) / targetRange apart. The VV pair is the mirror image of the HH pair about the x-z
plane, so both have the same path length and the same beam gains for a boresight target. A
co-located dual-polarized reference pair of the same base (Tx_R at y = b/2, Rx_R at -b/2)
measures the full matrix with its bisector on boresight. All antennas look along boresight.
"""

import argparse

from ansys.aedt.core.generic.constants import Plane

from pomaar.simulator.investigations.bistaticity.project import PROJECT_PATH
from pomaar.simulator.sbr_simulator import TARGET_CS, TARGET_TYPES, SbrSimulationManager
from pomaar.simulator.tools.sbr_scene import (
    assign_tx_rx,
    create_ladder_antennas,
    create_parametric_beam,
    create_relative_cs,
    create_sbr_setup,
    replace_design,
)
from pomaar.simulator.tools.session import add_project_argument, open_project, release

TARGETS = tuple(t for t in TARGET_TYPES if t != "none") + ("strip", "plate", "none")
REFERENCE_DESIGN = "BistaticityAnalysis"


def create_strip(app, length="targetSize", width="0.5mm", name="TargetStrip"):
    """
    A PEC rectangle in TargetCS, centred, along its local x axis (H at zero roll) and facing
    the radar: a thin strip by default, a square plate with width = length.
    """
    modeler = app.modeler
    modeler.set_working_coordinate_system(TARGET_CS)
    strip = modeler.create_rectangle(
        Plane.XY, [f"-{length}/2", f"-({width})/2", "0mm"], [length, width], name=name
    )
    modeler.set_working_coordinate_system("Global")
    app.assign_perfect_e(strip.name, name=f"{name}PerfectE")


def create_pair_antennas(app):
    """
    The split pairs (Tx_A_V, Rx_A_V; Tx_B_H, Rx_B_H) and the co-located reference pair (Tx_R
    and Rx_R, H and V each) of `--layout pairs`, all on boresight; returns {instance: y}.
    """
    base = "(2*targetRange*tan(pairAngle/2))"
    gap = f"(gapRatio*{base})"
    placements = {
        "Tx_A_V": f"{gap}/2+{base}",
        "Rx_A_V": f"{gap}/2",
        "Tx_B_H": f"-{gap}/2",
        "Rx_B_H": f"-{gap}/2-{base}",
        "Tx_R_H": f"{base}/2",
        "Tx_R_V": f"{base}/2",
        "Rx_R_H": f"-{base}/2",
        "Rx_R_V": f"-{base}/2",
    }
    for name, y in placements.items():
        cs = f"{name}_CS"
        create_relative_cs(app, cs, ["0mm", y, "0mm"], ["0deg", "0deg", "0deg"])
        create_parametric_beam(app, name, cs, name[-1])
    return placements


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("design", help="Name of the SBR+ design to create")
    parser.add_argument("--target", choices=TARGETS, default="trihedral")
    parser.add_argument("--size", default="40mm", help="Target size (sbr_simulator's meaning)")
    parser.add_argument("--range", default="4m", help="targetRange (default: 4m)")
    parser.add_argument("--roll", default="0deg", help="targetRoll (default: 0deg)")
    parser.add_argument(
        "--layout",
        choices=("ladder", "pairs"),
        default="ladder",
        help="Receiver ladder (default) or the split pairs for the differential reflectivity",
    )
    parser.add_argument("--rx-count", type=int, default=3, help="Rx sites (default: 3)")
    parser.add_argument("--pair-angle", default="1deg", help="pairAngle (pairs; default: 1deg)")
    parser.add_argument("--gap-ratio", default="0", help="gapRatio (pairs; default: 0)")
    parser.add_argument("--bistatic-angle", default="1deg", help="bistaticAngle (default: 1deg)")
    parser.add_argument("--rx-aim", type=int, choices=(0, 1), default=1, help="rxAim (default: 1)")
    parser.add_argument("--spacing-hv", default="0mm", help="spacingHV (default: 0mm, dual-pol)")
    parser.add_argument("--beam-width", default="60deg", help="Both beam widths (default: 60deg)")
    parser.add_argument("--start", default="74GHz")
    parser.add_argument("--stop", default="84GHz")
    parser.add_argument("--step", default="0.01GHz")
    parser.add_argument("--ray-density", type=float, default=4)
    parser.add_argument("--max-bounces", type=int, default=5)
    parser.add_argument("--overwrite", action="store_true")
    add_project_argument(parser, PROJECT_PATH)
    args = parser.parse_args(argv)

    desktop, reference = open_project(REFERENCE_DESIGN, args.project)
    try:
        _, app = replace_design(desktop, reference, args.design, args.overwrite, REFERENCE_DESIGN)
        if args.layout == "pairs":
            variables = (("pairAngle", args.pair_angle), ("gapRatio", args.gap_ratio))
        else:
            variables = (
                ("spacingHV", args.spacing_hv),
                ("bistaticAngle", args.bistatic_angle),
                ("rxAim", str(args.rx_aim)),
            )
        variables = (
            ("verticalBeamWidth", args.beam_width),
            ("horizontalBeamWidth", args.beam_width),
        ) + variables
        for name, value in variables:
            app[name] = value

        manager = SbrSimulationManager(
            str(app.project_file), REFERENCE_DESIGN, args.design, boresight="x"
        )
        manager.sbr_app = app
        manager.create_coordinate_systems(
            target_range=args.range, target_roll=args.roll, create_antenna_cs=False
        )
        if args.target in ("strip", "plate"):
            app["targetSize"] = args.size
            if args.target == "strip":
                create_strip(app)
            else:
                create_strip(app, width="targetSize", name="TargetPlate")
        else:
            manager.create_target(target_type=args.target, size=args.size)

        if args.layout == "pairs":
            sites = create_pair_antennas(app)
        else:
            sites = create_ladder_antennas(app, args.rx_count)
        tx, rx = assign_tx_rx(app)
        solution = create_sbr_setup(
            app, args.start, args.stop, args.step, args.ray_density, args.max_bounces
        )
        app.modeler.set_working_coordinate_system("Global")
        app.save_project()
        print(f"Built '{args.design}': sites {sites}")
        print(f"Tx {tx} -> Rx {rx}; setup '{solution}'")
    finally:
        release(desktop)


if __name__ == "__main__":
    main()
