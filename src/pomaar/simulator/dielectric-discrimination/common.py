"""
Shared definitions of the dielectric-discrimination investigation: the AEDT project, the data
folders and the target materials.

* `PROJECT_PATH`: ~/Projects/AEDT/dielectric-discrimination/dielectric_discrimination.aedt.
  `Cylinder` is the user's reference scene; the investigation builds its own designs
  `DD_<case>` next to it (`build_scene.py`) and never edits `Cylinder`.
* `EXPORTS_DIR`: data/interim/dielectric_discrimination, the .npz exports and run logs.
* `RESULTS_DIR`: data/processed/dielectric_discrimination, figures and CSVs.
* `MATERIALS`: the target materials and `GROUNDS` the ground slabs at 77 GHz as SBR+ takes them
  (homogeneous, isotropic, zero conductivity, frequency-independent loss tangent); `None` is
  PEC. The values and their
  sources are discussed in investigation_log.md ("Materials").
"""

from pathlib import Path

from pomaar.config import INTERIM_DATA_DIR, PROCESSED_DATA_DIR

PROJECT_PATH = (
    Path.home() / "Projects/AEDT/dielectric-discrimination/dielectric_discrimination.aedt"
)
REFERENCE_DESIGN = "Cylinder"
EXPORTS_DIR = INTERIM_DATA_DIR / "dielectric_discrimination"
RESULTS_DIR = PROCESSED_DATA_DIR / "dielectric_discrimination"

# name: (relative permittivity, dielectric loss tangent); None = PEC
MATERIALS = {
    "pec": None,
    "plastic": (2.5, 0.005),  # PVC/ABS-like bollard or pipe
    "polyethylene": (2.3, 0.0005),  # low-loss HDPE: the transparent extreme
    "wood_dry": (2.0, 0.05),  # seasoned wood (post, pole)
    "wood_green": (6.0, 0.4),  # living trunk, moist sapwood
    "concrete": (5.5, 0.1),  # concrete pole
}

# ground slabs under the cylinder (build_scene --ground-height)
GROUNDS = {
    "pec": None,
    "asphalt": (3.2, 0.02),  # dry asphalt road surface
}


def design_name(case):
    """'wood_dry' -> 'DD_WoodDry'."""
    return "DD_" + "".join(part.capitalize() for part in case.split("_"))
