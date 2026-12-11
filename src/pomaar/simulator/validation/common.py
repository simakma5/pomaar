"""
Guard of the pipeline validation: scripts attach to the live AEDT GUI session and open only the
validation copy of the project
(~/Projects/AEDT/mimo-polarimetry-validation/mimo_polarimetry_validation.aedt), never the
original. The harness's logs and exports go to data/interim/validation/ (`VALIDATION_DIR`).
The generic tools (`pomaar.simulator.tools`, e.g. `sweep.py`) take it as `--project PROJECT_PATH`.
"""

from pomaar.config import AEDT_PROJECTS_DIR, INTERIM_DATA_DIR
from pomaar.simulator.tools.session import open_project, release

VALIDATION_DIR = INTERIM_DATA_DIR / "validation"
PROJECT_NAME = "mimo_polarimetry_validation"
PROJECT_PATH = AEDT_PROJECTS_DIR / "mimo-polarimetry-validation" / f"{PROJECT_NAME}.aedt"
ORIGINALS = [AEDT_PROJECTS_DIR / "mimo-polarimetry/mimo_polarimetry.aedt"]

__all__ = ["PROJECT_PATH", "VALIDATION_DIR", "open_validation", "release"]


def open_validation(design=None):
    """(desktop, app) for `design` of the validation project, opened in the GUI if needed."""
    if any(PROJECT_PATH.resolve() == o.resolve() for o in ORIGINALS):
        raise RuntimeError("The validation path points at an original project.")
    return open_project(design, PROJECT_PATH)
