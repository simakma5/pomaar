#!/usr/bin/env python3
"""
Sets the initial (SBR+ surface) mesh settings of a design: the surface-approximation slider
(1 coarse ... 10 fine) and curvilinear elements, which decide how finely curved targets such as
a sphere are faceted (`sbr_scene.set_initial_mesh`, tolerant SBR+ mesh):

    ansys-vnc exec python src/pomaar/simulator/tools/mesh.py MultiRxSphere \
        --project ~/Projects/AEDT/<folder>/<project>.aedt --slider 10 [--curvilinear]
"""

import argparse

from pomaar.simulator.tools.sbr_scene import set_initial_mesh
from pomaar.simulator.tools.session import add_project_argument, open_project, release


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("design")
    parser.add_argument("--slider", type=int, default=5, help="1 (coarse) ... 10 (fine)")
    parser.add_argument("--curvilinear", action="store_true")
    add_project_argument(parser)
    args = parser.parse_args(argv)

    desktop, app = open_project(args.design, args.project)
    try:
        set_initial_mesh(app, args.slider, curvilinear=args.curvilinear)
        app.save_project()
        print(f"{args.design}: slider {args.slider}, curvilinear {args.curvilinear}")
    finally:
        release(desktop)


if __name__ == "__main__":
    main()
