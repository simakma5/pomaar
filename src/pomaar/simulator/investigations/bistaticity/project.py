"""
The AEDT project of the bistaticity investigation and the folders of its products.

* `PROJECT_PATH`: the parametric-beam scenes,
  ~/Projects/AEDT/bistaticity-parametric-beams/bistaticity_parametric_beams.aedt (the reference
  scene `BistaticityAnalysis` and the investigation's designs). The AEDT-side scripts attach to
  the live GUI session through `tools.session.open_project`, which opens the project there if
  needed; their `--project` takes another.
* <exports>, `EXPORTS_DIR`: data/interim/bistaticity/parametric_beams, the .npz exports and,
  in logs/, the run logs.
* <results>, `RESULTS_DIR`: data/processed/bistaticity/parametric_beams, the summaries, the
  split pairs, the scaling and the receiver-aiming check; the per-export analyses
  (`bistaticity_analysis --per-receiver`) go to its per_export/ (`ANALYSIS_DIR`).

The scenes use idealized parametric beams (no embedded patterns, no antenna cross-pol), hence
the parametric_beams layer next to the full-wave cluster results in data/*/bistaticity/.
"""

from pomaar.config import AEDT_PROJECTS_DIR, INTERIM_DATA_DIR, PROCESSED_DATA_DIR

PROJECT_PATH = AEDT_PROJECTS_DIR / "bistaticity-parametric-beams/bistaticity_parametric_beams.aedt"
EXPORTS_DIR = INTERIM_DATA_DIR / "bistaticity" / "parametric_beams"
RESULTS_DIR = PROCESSED_DATA_DIR / "bistaticity" / "parametric_beams"
ANALYSIS_DIR = RESULTS_DIR / "per_export"
