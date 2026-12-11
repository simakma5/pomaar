"""
Attaching to the live AEDT GUI session and opening a project there, for every script that works
on an existing AEDT project (the investigations, the validation harness, the tools here):

* `open_project(design, project)`: (desktop, app) for an existing design of `project`, opened
  in the GUI if needed, refusing a same-named project open from another folder;
* `reopen_project(desktop, app, design)`: save, close and reopen, which releases AEDT's handles
  on deleted designs' result files (see the CLAUDE.md pitfalls);
* `release(desktop)`: let go of the session, AEDT and its projects stay open;
* `add_project_argument(parser, default)`: the scripts' `--project` (required without a
  default).
"""

from pathlib import Path

from ansys.aedt.core import Hfss

from pomaar.simulator.hfss_array_builder import connect_live_session, require_designs


def add_project_argument(parser, default=None):
    """`--project PATH`; required unless a default project is given."""
    parser.add_argument(
        "--project",
        type=Path,
        default=default,
        required=default is None,
        help="AEDT project" + (f" (default: {default})" if default else ""),
    )


def open_project(design, project):
    """
    Attaches to the GUI session, opens `project` there if needed and returns (desktop, app) for
    `design` (an existing design; None for the active one).
    """
    project = Path(project).expanduser().resolve()
    if not project.is_file():
        raise FileNotFoundError(f"No AEDT project at {project}.")
    desktop = connect_live_session()
    if project.stem not in desktop.project_list:
        print(f"Opening {project} in the GUI session...")
        desktop.odesktop.OpenProject(str(project))
    if design is not None:
        require_designs(desktop, project.stem, [design])
    app = Hfss(project=project.stem, design=design, new_desktop=False, close_on_exit=False)
    opened = Path(app.project_path) / f"{app.project_name}.aedt"
    if opened.resolve() != project:
        raise RuntimeError(f"'{project.stem}' is open from {opened}, not from {project}.")
    return desktop, app


def reopen_project(desktop, app, design=None):
    """
    Saves, closes and reopens the project of `app`, which releases AEDT's handles on the result
    files of deleted designs (a design re-created under a deleted design's name otherwise meets
    a modal 'file ... is in use' dialog on save); returns a fresh app for `design`.
    """
    name, path = app.project_name, Path(app.project_path) / f"{app.project_name}.aedt"
    desktop.odesktop.SetActiveProject(name).Save()
    desktop.odesktop.CloseProject(name)
    desktop.odesktop.OpenProject(str(path))
    return Hfss(project=name, design=design, new_desktop=False, close_on_exit=False)


def release(desktop):
    """Releases the session connection; AEDT and its projects stay open."""
    desktop.release_desktop(close_projects=False, close_on_exit=False)
