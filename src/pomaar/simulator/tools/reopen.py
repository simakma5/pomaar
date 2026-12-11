#!/usr/bin/env python3
"""
Saves, closes and reopens a project in the GUI session, which releases AEDT's handles on the
result files of deleted designs (`session.reopen_project`):

    ansys-vnc exec python src/pomaar/simulator/tools/reopen.py \
        --project ~/Projects/AEDT/<folder>/<project>.aedt [--design NAME]
"""

import argparse

from pomaar.simulator.tools.session import (
    add_project_argument,
    open_project,
    release,
    reopen_project,
)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--design", default=None, help="An existing design (default: active)")
    add_project_argument(parser)
    args = parser.parse_args(argv)

    desktop, app = open_project(args.design, args.project)
    try:
        app = reopen_project(desktop, app, args.design)
        print("Reopened; designs:", list(app.oproject.GetTopDesignList()))
    finally:
        release(desktop)


if __name__ == "__main__":
    main()
