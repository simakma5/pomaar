"""
The AEDT project of the ULA layout comparison and the folders of its products.

* `PROJECT_PATH`: ~/Projects/AEDT/ula_comparison/ula_comparison.aedt, the user's SBR+ scene
  `TEMPLATE_DESIGN` (8 Tx at spacingTx, 4 Rx at spacingRx = countTx spacingTx, parametric
  beams) and the investigation's designs.
* <exports>, `EXPORTS_DIR`: data/interim/ula_comparison, the .npz exports and, in logs/, the
  run logs.
* <results>, `RESULTS_DIR`: data/processed/ula_comparison, figures and CSVs.

The AEDT-side scripts attach to the live GUI session through `tools.session.open_project` and
`release`.
"""

from pomaar.config import AEDT_PROJECTS_DIR, INTERIM_DATA_DIR, PROCESSED_DATA_DIR

PROJECT_PATH = AEDT_PROJECTS_DIR / "ula_comparison/ula_comparison.aedt"
TEMPLATE_DESIGN = "ula_comparison"
EXPORTS_DIR = INTERIM_DATA_DIR / "ula_comparison"
RESULTS_DIR = PROCESSED_DATA_DIR / "ula_comparison"
