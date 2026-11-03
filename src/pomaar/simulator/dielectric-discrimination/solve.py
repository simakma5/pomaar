#!/usr/bin/env python3
"""
Solves designs of the dielectric-discrimination project one after the other (nominal setup, or
an existing Optimetrics setup) and exports each scattered solution to <exports>/<export>.npz
(default export name: the design name; with `--parametric`, the sweep variable is exported):

    ansys-vnc exec python src/pomaar/simulator/dielectric-discrimination/solve.py \
        DD_Pec DD_Plastic [--set targetRadius=100mm ...] [--suffix _r100] \
        [--parametric NAME --sweep-variable VAR]

`--no-solve` only exports. Solve times go to stdout and to <exports>/solve_times.csv. After a long
solve this process's gRPC connection fails (Save, GetSetups: "Failed to execute gRPC AEDT
command"), while a new process works, so each solved design is saved and exported by a new
`solve.py --no-solve` process.
"""

import argparse
from datetime import datetime
from pathlib import Path
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import EXPORTS_DIR, PROJECT_PATH  # noqa: E402

from pomaar.simulator.hfss_array_builder import SolveFailedError  # noqa: E402
from pomaar.simulator.investigation.project import open_project, release  # noqa: E402
from pomaar.simulator.sbr_results import (  # noqa: E402
    export_sbr_parametric_sweep,
    scattered_solution,
)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("designs", nargs="+")
    parser.add_argument("--set", nargs="*", default=[], metavar="VAR=VALUE")
    parser.add_argument("--suffix", default="", help="Appended to each export name")
    parser.add_argument("--parametric", default=None, help="Optimetrics setup to solve instead")
    parser.add_argument("--sweep-variable", default=None)
    parser.add_argument("--no-solve", action="store_true", help="Only export")
    parser.add_argument("--save", action="store_true", help="Save the project before exporting")
    parser.add_argument("--project", type=Path, default=PROJECT_PATH)
    args = parser.parse_args(argv)

    EXPORTS_DIR.mkdir(parents=True, exist_ok=True)
    for design in args.designs:
        solved = False
        desktop, app = open_project(design, args.project)
        try:
            for assignment in args.set:
                name, value = assignment.split("=", 1)
                app[name] = value
                print(f"{design}: {name} = {app[name]}")
            setup = scattered_solution(app).split(" : ")[0]
            if not args.no_solve:
                start = time.time()
                if not app.analyze_setup(args.parametric or setup):
                    messages = desktop.odesktop.GetMessages(app.project_name, design, 0)
                    raise SolveFailedError(f"{design} failed: {list(messages)[-5:]}")
                minutes = (time.time() - start) / 60
                print(f"Solved {design} in {minutes:.1f} min")
                with open(EXPORTS_DIR / "solve_times.csv", "a") as log:
                    log.write(
                        f"{datetime.now():%Y-%m-%d %H:%M},{design}{args.suffix},"
                        f"{' '.join(args.set)},{minutes:.2f}\n"
                    )
                solved = True
            elif args.save:
                try:
                    app.save_project()
                except Exception as error:  # a failed save must not lose the export
                    print(f"[WARNING] Saving {design} failed ({error}); exporting anyway")
            if not solved:
                export_sbr_parametric_sweep(
                    app,
                    str(EXPORTS_DIR / f"{design}{args.suffix}.npz"),
                    sweep_variable=args.sweep_variable,
                )
        finally:
            try:
                release(desktop)
            except Exception as error:
                print(f"[WARNING] Releasing the session after {design} failed ({error})")
        if solved:
            export = [sys.executable, __file__, design, "--no-solve", "--save"]
            export += ["--suffix", args.suffix, "--project", str(args.project)]
            if args.sweep_variable:
                export += ["--sweep-variable", args.sweep_variable]
            subprocess.run(export, check=True)


if __name__ == "__main__":
    main()
